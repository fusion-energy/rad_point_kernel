"""Build-up factor computation and interpolation.

Quantity naming convention for compute_buildup. Particle is part of the
quantity string so a result dict's keys never depend on which Source produced
them.

    flux-neutron                Neutron flux  (requires neutron source)
    flux-photon                 Photon flux   (requires photon source)
    dose-AP-neutron             Neutron dose at AP geometry (neutron source)
    dose-AP-photon              Photon dose at AP geometry  (photon source)
    dose-AP-coupled-photon      Secondary-photon dose at AP (neutron source)
    dose-AP-total               Neutron + secondary-photon dose at AP. Accepted
                                as input shorthand (expands to both halves) and
                                auto-added to the output. The buildup factor
                                uses the neutron PK as reference. Same rule
                                applies to PA, RLAT, LLAT, ROT, ISO.

Older versions (<2.0) used `flux` and `dose-{geo}` and inferred the particle
from the source. Those names are now rejected with an error pointing to the
explicit replacement. See `tools/migrate_cache.py` to upgrade cached JSON.
"""

import math
import tempfile
import warnings

import numpy as np

from rad_point_kernel_core import (
    BuildupFit,
    BuildupResult,
    InterpolationResult,
    calculate_dose,
    calculate_flux,
)

VALID_DOSE_GEOMETRIES = {"AP", "PA", "RLAT", "LLAT", "ROT", "ISO"}
_VALID_PARTICLES = ("neutron", "photon")


def _parse_quantity(q):
    """Parse a quantity string. Particle is part of the string itself.

    Returns ``(measure, geometry, particle, is_coupled)``:
        measure    -- "flux" or "dose"
        geometry   -- "AP" / "PA" / etc. for dose; None for flux
        particle   -- the tally particle ("neutron" or "photon")
        is_coupled -- True only for `dose-{geo}-coupled-photon`

    Raises ``ValueError`` on bare `flux` / `dose-{geo}` (without a particle
    suffix) with a hint at the new explicit form.
    """
    if q == "flux" or (
        q.startswith("dose-")
        and "-" not in q[5:]
        and q[5:] in VALID_DOSE_GEOMETRIES
    ):
        raise ValueError(
            f"quantity '{q}' is missing a particle: write '{q}-neutron' for "
            f"neutron sources or '{q}-photon' for photon sources (and "
            f"'{q}-coupled-photon' for secondary photons from a neutron "
            f"source). See tools/migrate_cache.py to upgrade old caches."
        )

    is_coupled = q.endswith("-coupled-photon")
    if is_coupled:
        base = q[: -len("-coupled-photon")]
        # `dose-{geo}-coupled-photon` is the only coupled form; tally particle
        # is photon, source must be neutron (validated against the Source by
        # the caller).
        if not base.startswith("dose-"):
            raise ValueError(
                f"Invalid quantity '{q}': only `dose-{{geo}}-coupled-photon` "
                f"is supported."
            )
        geo = base[5:]
        if geo not in VALID_DOSE_GEOMETRIES:
            raise ValueError(
                f"Invalid quantity '{q}': geometry must be one of "
                f"{sorted(VALID_DOSE_GEOMETRIES)}"
            )
        return ("dose", geo, "photon", True)

    # Explicit `-neutron` or `-photon` suffix
    for p in _VALID_PARTICLES:
        suffix = f"-{p}"
        if q.endswith(suffix):
            base = q[: -len(suffix)]
            if base == "flux":
                return ("flux", None, p, False)
            if base.startswith("dose-"):
                geo = base[5:]
                if geo not in VALID_DOSE_GEOMETRIES:
                    raise ValueError(
                        f"Invalid quantity '{q}': geometry must be one of "
                        f"{sorted(VALID_DOSE_GEOMETRIES)}"
                    )
                return ("dose", geo, p, False)
            raise ValueError(
                f"Invalid quantity '{q}': must be 'flux-{{particle}}' or "
                f"'dose-{{geometry}}-{{particle}}'."
            )

    raise ValueError(
        f"Invalid quantity '{q}': must be 'flux-{{particle}}', "
        f"'dose-{{geometry}}-{{particle}}', 'dose-{{geometry}}-coupled-photon', "
        f"or 'dose-{{geometry}}-total'."
    )


def _check_quantity_against_source(parsed, source, q_name):
    """Reject quantities whose particle is incompatible with the source."""
    measure, _, particle, is_coupled = parsed
    if is_coupled:
        if source.particle != "neutron":
            raise ValueError(
                f"'{q_name}' requires a neutron source (secondary photons come "
                f"from neutron transport); got source.particle={source.particle!r}."
            )
        return
    if particle != source.particle:
        raise ValueError(
            f"'{q_name}' requires a {particle} source; got "
            f"source.particle={source.particle!r}."
        )


def _expand_total_requests(quantities, source):
    """Expand 'dose-{geo}-total' shorthand into the two halves it implies:
    'dose-{geo}-neutron' and 'dose-{geo}-coupled-photon'. The auto-synth on
    the output side fills the total key back in, so the user can request and
    read the same string. Order-preserving and dedup'd.
    """
    if isinstance(quantities, str):
        quantities = [quantities]
    out = []
    seen = set()

    def add(q):
        if q not in seen:
            seen.add(q)
            out.append(q)

    for q in quantities:
        if q.startswith("dose-") and q.endswith("-total"):
            geo = q[len("dose-") : -len("-total")]
            if geo not in VALID_DOSE_GEOMETRIES:
                raise ValueError(
                    f"Invalid quantity '{q}': geometry must be one of "
                    f"{sorted(VALID_DOSE_GEOMETRIES)}"
                )
            if source.particle != "neutron":
                raise ValueError(
                    f"'{q}' requires a neutron source; got {source.particle!r}. "
                    f"Photon sources don't produce secondary photons in this tool."
                )
            add(f"dose-{geo}-neutron")
            add(f"dose-{geo}-coupled-photon")
        else:
            add(q)
    return out


def compute_buildup(
    geometries,
    source,
    quantities,
    particles_per_batch=10_000,
    batches=10,
    max_batches=100,
    trigger_rel_err=0.05,
    cross_sections=None,
    use_weight_windows=True,
    max_history_splits=100,
):
    """Run OpenMC MC on a list of geometries and compute build-up factors.

    Args:
        geometries: List of layer lists, each defining a shield geometry
            (Layer thicknesses in cm). All-void geometries use the exact
            point-kernel solution with zero statistical uncertainty.
        source: Source object with particle type and energy (eV).
        quantities: Required. List of quantity strings. Particle is part
            of the name. Examples: "flux-neutron", "dose-AP-neutron",
            "dose-AP-coupled-photon", "dose-AP-photon".
            "dose-{geo}-total" is accepted as a shorthand for both halves
            (requires a neutron source); the result still carries all
            three keys. When both halves are present in the result a
            "dose-{geo}-total" entry is auto-synthesized (sum of the two
            doses; buildup factor uses the neutron PK as reference).
        particles_per_batch: Particles per batch (default 10,000).
        batches: Minimum number of batches before the trigger can stop the
            run early (default 10). Gives the tally enough statistics to
            evaluate the relative-error trigger reliably.
        max_batches: Safety cap on number of batches (default 100).
        trigger_rel_err: Target relative error on tallies (default 0.05).
        cross_sections: Path to cross_sections.xml or directory containing it.
            Restored to its previous value when this call returns.

    Returns:
        List of BuildupResult, one per geometry. MC flux and dose are returned
        per source particle. With `result.scale(strength)`, particles/s gives
        Sv/s, particles/hr gives Sv/hr, and particles/shot gives Sv/shot.
        For a rate in particles/s, use `result.scale(rate * 3600)` for Sv/hr.
    """
    quantities = _expand_total_requests(quantities, source)
    if not quantities:
        raise ValueError("compute_buildup: 'quantities' must be non-empty")

    geometries = list(geometries)
    if not geometries:
        raise ValueError("compute_buildup: 'geometries' must be non-empty")
    for i, layers in enumerate(geometries):
        if not layers:
            raise ValueError(
                f"compute_buildup: geometries[{i}] has no layers - need at "
                f"least one Layer to define an outer surface."
            )
        geometries[i] = [layer for layer in layers if layer.thickness != 0]
        total_thickness = sum(layer.thickness for layer in geometries[i])
        if total_thickness <= 0:
            raise ValueError(
                f"compute_buildup: geometries[{i}] has zero or negative total "
                f"thickness ({total_thickness} cm); detector surface would be "
                f"at the origin."
            )

    # Parse quantities and validate against source particle.
    parsed = []
    for q in quantities:
        p = _parse_quantity(q)
        _check_quantity_against_source(p, source, q)
        parsed.append((q, p))

    # Determine transport mode
    needs_coupled = any(p[3] for _, p in parsed)

    sentinel = object()
    prev_xs = sentinel
    if cross_sections is not None:
        import openmc
        from pathlib import Path
        path = Path(cross_sections).expanduser()
        if path.is_dir():
            path = path / "cross_sections.xml"
        prev_xs = openmc.config.get("cross_sections", sentinel)
        openmc.config["cross_sections"] = str(path)

    results = []
    try:
        for layers in geometries:
            result = BuildupResult()

            # Optical thickness from PK
            pk_flux = calculate_flux(layers=layers, source=source)
            result.optical_thickness = pk_flux.optical_thickness

            mc_data = None
            if any(layer.has_material for layer in layers):
                mc_data = _run_mc(
                    layers, source, needs_coupled,
                    parsed, particles_per_batch, batches, max_batches, trigger_rel_err,
                    use_weight_windows=use_weight_windows,
                    max_history_splits=max_history_splits,
                )
            _populate_result(result, layers, source, parsed, mc_data)
            result.synthesize_dose_totals()
            results.append(result)
    finally:
        if cross_sections is not None:
            import openmc
            if prev_xs is sentinel:
                openmc.config.pop("cross_sections", None)
            else:
                openmc.config["cross_sections"] = prev_xs

    return results


def _run_mc(layers, source, coupled, quantities, particles_per_batch, batches, max_batches, trigger_rel_err,
            *, use_weight_windows=True, max_history_splits=100):
    """Run a single MC simulation. Returns dict: quantity_name -> (mean, std_dev)."""
    import openmc

    if np.lib.NumpyVersion(openmc.__version__) < "0.16.0":
        raise RuntimeError(
            f"compute_buildup requires OpenMC 0.16.0 or newer for scalar surface "
            f"flux tallies (found {openmc.__version__}). Upgrade both the OpenMC "
            "Python package and executable."
        )

    source_energy = source.energy  # float or list of (energy, weight) tuples

    # Materials
    omc_materials = []
    layer_mats = []
    for layer in layers:
        mat = layer.material
        if mat is not None:
            omc_mat = openmc.Material()
            omc_mat.add_components(mat.nuclide_mass_fractions(), percent_type="wo")
            omc_mat.set_density("g/cm3", mat.density)
            omc_materials.append(omc_mat)
            layer_mats.append(omc_mat)
        else:
            layer_mats.append(None)

    # Geometry
    r = 0.0
    radii = []
    for layer in layers:
        r += layer.thickness
        radii.append(r)
    outer_radius = radii[-1]
    surface_area = 4.0 * math.pi * outer_radius ** 2

    spheres = []
    for i, radius in enumerate(radii):
        btype = "vacuum" if i == len(radii) - 1 else "transmission"
        spheres.append(openmc.Sphere(r=radius, boundary_type=btype))

    cells = []
    for i in range(len(layers)):
        if i == 0:
            region = -spheres[0]
        else:
            region = +spheres[i - 1] & -spheres[i]
        cells.append(openmc.Cell(region=region, fill=layer_mats[i]))

    omc_geometry = openmc.Geometry(openmc.Universe(cells=cells))

    # Source
    omc_source = openmc.IndependentSource()
    omc_source.space = openmc.stats.Point((0, 0, 0))
    omc_source.angle = openmc.stats.Isotropic()
    omc_source.particle = source.particle

    if isinstance(source_energy, (list, tuple)):
        energies = [e for e, _ in source_energy]
        weights = [w for _, w in source_energy]
        omc_source.energy = openmc.stats.Discrete(energies, weights)
    else:
        omc_source.energy = openmc.stats.Discrete([source_energy], [1.0])

    # Settings
    settings = openmc.Settings()
    settings.run_mode = "fixed source"
    settings.particles = particles_per_batch
    settings.batches = batches
    settings.source = [omc_source]
    if coupled:
        settings.photon_transport = True
    settings.trigger_active = True
    settings.trigger_max_batches = max_batches
    settings.trigger_batch_interval = 5

    # Weight-window generation — driven by the user's tally quantities.
    if use_weight_windows:
        from .weight_windows import build_weight_windows
        ww_list = build_weight_windows(
            layers, source,
            quantities=[q for q, _ in quantities],
        )
        if ww_list:
            settings.weight_windows = ww_list
            settings.max_history_splits = max_history_splits

    # Tallies
    surface_filter = openmc.SurfaceFilter([spheres[-1]])
    particle_filters = {}
    tallies_obj = openmc.Tallies()
    tally_map = {}

    for q_name, (measure, geo, tally_particle, _is_coupled) in quantities:
        if tally_particle not in particle_filters:
            particle_filters[tally_particle] = openmc.ParticleFilter([tally_particle])
        particle_filter = particle_filters[tally_particle]

        if measure == "flux":
            tally = openmc.Tally(name=q_name)
            tally.filters = [surface_filter, particle_filter]
            tally.scores = ["flux"]
            tally.triggers.append(openmc.Trigger("rel_err", trigger_rel_err))
        else:
            energy, coeffs = openmc.data.dose_coefficients(tally_particle, geo)
            tally = openmc.Tally(name=q_name)
            tally.filters = [
                surface_filter, particle_filter,
                openmc.EnergyFunctionFilter(energy, coeffs, interpolation="log-log"),
            ]
            tally.scores = ["flux"]
            tally.triggers.append(openmc.Trigger("rel_err", trigger_rel_err))

        tallies_obj.append(tally)
        tally_map[q_name] = tally

    # Run
    model = openmc.Model(
        geometry=omc_geometry,
        materials=openmc.Materials(omc_materials),
        settings=settings,
        tallies=tallies_obj,
    )

    mc_data = {}
    with tempfile.TemporaryDirectory() as tmpdir:
        model.run(cwd=tmpdir, output=False, apply_tally_results=True)

        for q_name, tally in tally_map.items():
            mean = tally.mean.flatten()[0]
            std = tally.std_dev.flatten()[0]

            _, (measure, _geo, _particle, _coupled) = next(
                (qn, p) for qn, p in quantities if qn == q_name
            )

            if measure == "flux":
                mc_data[q_name] = (mean / surface_area, std / surface_area)
            else:
                # Dose tally with EnergyFunctionFilter is in pSv*cm^2 per
                # source particle integrated over the surface; convert to Sv
                # per source particle and divide out the surface area to get
                # the per-cm^2 dose. No time factor: scale(strength) sets the
                # time unit at the call site.
                mc_data[q_name] = (
                    mean / surface_area * 1e-12,
                    std / surface_area * 1e-12,
                )

    return mc_data


def _populate_result(result, layers, source, quantities, mc_data):
    """Use the exact PK result for a pure void (mc_data is None)."""
    for q_name, (measure, geo, _particle, coupled) in quantities:
        pk_val = 0.0
        if not coupled:
            if measure == "flux":
                pk_val = calculate_flux(layers=layers, source=source).flux
            else:
                pk_val = calculate_dose(layers=layers, source=source, geometry=geo).dose
            result.pk[q_name] = pk_val

        mc_val, mc_std = (pk_val, 0.0) if mc_data is None else mc_data[q_name]
        result.mc[q_name] = mc_val
        result.mc_std_dev[q_name] = mc_std
        if pk_val > 0:
            result.buildup[q_name] = mc_val / pk_val

        if mc_data is not None and mc_val == 0.0:
            thicknesses = [layer.thickness for layer in layers]
            warnings.warn(
                f"MC tally '{q_name}' returned 0 for geometry with "
                f"layer thicknesses {thicknesses} cm - not enough particles "
                f"penetrated the shield. Increase particles_per_batch or "
                f"max_batches, or use variance reduction. Build-up factor "
                f"from this result will be unreliable.",
                UserWarning,
                stacklevel=2,
            )
