"""Monte Carlo integration tests.

These tests require OpenMC and the OPENMC_CROSS_SECTIONS environment variable
pointing at an ENDF/B-VIII.1 (or compatible) cross_sections.xml. They are
skipped automatically when either is missing.
"""

import os

import pytest

import rad_point_kernel as rpk


openmc = pytest.importorskip("openmc")

if not os.environ.get("OPENMC_CROSS_SECTIONS"):
    pytest.skip(
        "OPENMC_CROSS_SECTIONS not set; skipping MC tests",
        allow_module_level=True,
    )


@pytest.fixture(scope="module")
def iron():
    return rpk.Material(composition={"Fe": 1.0}, density=7.874)


@pytest.mark.parametrize("configured", [True, False])
@pytest.mark.parametrize("quantity", ["invalid", "flux-neutron"])
def test_invalid_quantity_preserves_cross_sections(tmp_path, monkeypatch, configured, quantity):
    if not configured:
        monkeypatch.delitem(openmc.config, "cross_sections")
    previous = openmc.config.get("cross_sections")
    previous_env = os.environ.get("OPENMC_CROSS_SECTIONS")
    override = tmp_path / "cross_sections.xml"
    override.touch()

    with pytest.raises(ValueError):
        rpk.compute_buildup(
            [[rpk.Layer(1)]], rpk.Source("photon", 1e6), [quantity],
            cross_sections=override,
        )

    assert openmc.config.get("cross_sections") == previous
    assert os.environ.get("OPENMC_CROSS_SECTIONS") == previous_env


def test_old_openmc_version_only_blocks_transport(iron, monkeypatch):
    monkeypatch.setattr(openmc, "__version__", "0.15.2")
    source = rpk.Source("photon", 1e6)
    with pytest.raises(RuntimeError, match=r"OpenMC 0\.16\.0.*surface flux.*0\.15\.2"):
        rpk.compute_buildup([[rpk.Layer(5, iron)]], source, ["flux-photon"])

    void = rpk.compute_buildup([[rpk.Layer(5)]], source, ["flux-photon"])[0]
    assert void.buildup["flux-photon"] == 1.0


def test_compute_buildup_single_geometry(iron):
    layers = [rpk.Layer(thickness=5, material=iron)]
    source = rpk.Source(particle="photon", energy=1e6)

    results = rpk.compute_buildup(
        geometries=[layers],
        source=source,
        quantities=["dose-AP-photon"],
        particles_per_batch=2_000,
        max_batches=20,
        trigger_rel_err=0.1,
    )

    assert len(results) == 1
    r = results[0]
    assert r.buildup["dose-AP-photon"] > 1.0
    assert r.mc["dose-AP-photon"] > 0.0
    assert r.pk["dose-AP-photon"] > 0.0
    assert r.mc_std_dev["dose-AP-photon"] >= 0.0


def test_zero_width_layers_do_not_change_geometry(iron):
    inner = rpk.Layer(1, iron)
    outer = rpk.Layer(1)
    empty = rpk.Layer(0, iron)
    geometries = [
        [inner, outer],
        [empty, inner, outer],
        [inner, empty, outer],
        [inner, outer, empty],
    ]
    results = rpk.compute_buildup(
        geometries, rpk.Source("photon", 1e6), ["flux-photon"],
        particles_per_batch=100, batches=5, max_batches=5,
    )

    assert len(results) == len(geometries)
    assert [len(layers) for layers in geometries] == [2, 3, 3, 3]
    for result in results[1:]:
        assert result.mc == pytest.approx(results[0].mc)
        assert result.pk == pytest.approx(results[0].pk)


def test_zero_total_thickness_still_rejected(iron):
    with pytest.raises(ValueError, match="zero or negative total thickness"):
        rpk.compute_buildup(
            [[rpk.Layer(0, iron), rpk.Layer(0)]], rpk.Source("photon", 1e6), ["flux-photon"]
        )


def test_compute_buildup_multiple_geometries(iron):
    thicknesses = [5, 10]
    geometries = [[rpk.Layer(thickness=t, material=iron)] for t in thicknesses]
    source = rpk.Source(particle="photon", energy=1e6)

    results = rpk.compute_buildup(
        geometries=geometries,
        source=source,
        quantities=["dose-AP-photon"],
        particles_per_batch=2_000,
        max_batches=20,
        trigger_rel_err=0.1,
    )

    assert len(results) == len(thicknesses)
    buildups = [r.buildup["dose-AP-photon"] for r in results]
    # Thicker shield should produce a larger build-up factor for photons.
    assert buildups[1] > buildups[0]


def test_buildup_result_applied_to_calculate_dose(iron):
    layers = [rpk.Layer(thickness=10, material=iron)]
    source = rpk.Source(particle="photon", energy=1e6)

    results = rpk.compute_buildup(
        geometries=[layers],
        source=source,
        quantities=["dose-AP-photon"],
        particles_per_batch=2_000,
        max_batches=20,
        trigger_rel_err=0.1,
    )
    r = results[0]

    corrected = rpk.calculate_dose(
        layers=layers,
        source=source,
        geometry="AP",
        buildup=r,
    ).scale(strength=1e12)
    uncollided = rpk.calculate_dose(
        layers=layers,
        source=source,
        geometry="AP",
    ).scale(strength=1e12)

    assert corrected.dose > uncollided.dose
    assert corrected.buildup_factor == pytest.approx(r.buildup["dose-AP-photon"])


@pytest.mark.parametrize("particle, energy", [
    ("neutron", 0.0625),
    ("neutron", 1e6),
    ("photon", 12.5e3),
])
def test_dose_response_matches_point_kernel_in_dilute_iron(particle, energy):
    dilute_iron = rpk.Material({"Fe": 1.0}, density=1e-12)
    quantity = f"dose-AP-{particle}"
    result = rpk.compute_buildup(
        [[rpk.Layer(10, dilute_iron)]], rpk.Source(particle, energy), [quantity],
        particles_per_batch=500, batches=5, max_batches=5,
    )[0]

    assert result.buildup[quantity] == pytest.approx(1.0, rel=1e-6)


def test_compute_buildup_synthesizes_dose_total(iron):
    """Requesting dose-AP-neutron + dose-AP-coupled-photon for a neutron source
    must auto-add a dose-AP-total quantity that equals the sum of the two doses."""
    layers = [rpk.Layer(thickness=5, material=iron)]
    source = rpk.Source(particle="neutron", energy=14.06e6)

    results = rpk.compute_buildup(
        geometries=[layers],
        source=source,
        quantities=["dose-AP-neutron", "dose-AP-coupled-photon"],
        particles_per_batch=2_000,
        max_batches=20,
        trigger_rel_err=0.1,
    )

    r = results[0]
    assert "dose-AP-total" in r.mc
    assert "dose-AP-total" in r.mc_std_dev
    assert r.mc["dose-AP-total"] == pytest.approx(
        r.mc["dose-AP-neutron"] + r.mc["dose-AP-coupled-photon"], rel=1e-12
    )
    # Variance combines in quadrature.
    expected_std = (
        r.mc_std_dev["dose-AP-neutron"] ** 2
        + r.mc_std_dev["dose-AP-coupled-photon"] ** 2
    ) ** 0.5
    assert r.mc_std_dev["dose-AP-total"] == pytest.approx(expected_std, rel=1e-12)
    # Buildup uses neutron PK as reference.
    assert r.pk["dose-AP-total"] == pytest.approx(r.pk["dose-AP-neutron"])
    assert r.buildup["dose-AP-total"] == pytest.approx(
        r.mc["dose-AP-total"] / r.pk["dose-AP-neutron"], rel=1e-12
    )


def test_void_and_material_in_one_batch(iron):
    void, shield = rpk.compute_buildup(
        [[rpk.Layer(10)], [rpk.Layer(5, iron)]], rpk.Source("photon", 1e6),
        ["flux-photon"], particles_per_batch=500, batches=5, max_batches=5,
    )

    assert void.buildup["flux-photon"] == 1.0
    assert void.mc_std_dev["flux-photon"] == 0.0
    assert shield.optical_thickness > 0
    assert shield.mc_std_dev["flux-photon"] > 0


def test_compute_buildup_accepts_total_dose_shorthand(iron):
    """quantities=['dose-AP-total'] is shorthand for both halves; the result
    must carry all three keys (neutron, coupled-photon, total)."""
    layers = [rpk.Layer(thickness=5, material=iron)]
    source = rpk.Source(particle="neutron", energy=14.06e6)

    results = rpk.compute_buildup(
        geometries=[layers],
        source=source,
        quantities=["dose-AP-total"],
        particles_per_batch=2_000,
        max_batches=20,
        trigger_rel_err=0.1,
    )

    r = results[0]
    assert "dose-AP-neutron" in r.mc
    assert "dose-AP-coupled-photon" in r.mc
    assert "dose-AP-total" in r.mc
    assert r.mc["dose-AP-total"] == pytest.approx(
        r.mc["dose-AP-neutron"] + r.mc["dose-AP-coupled-photon"], rel=1e-12
    )


def test_surface_flux_matches_thin_shell_track_length(iron):
    """Reference: track length / volume in a 5 to 5.0001 cm void shell (#32)."""
    result = rpk.compute_buildup(
        [[rpk.Layer(5, iron)]], rpk.Source("photon", 1e6),
        ["flux-photon", "dose-AP-photon"], particles_per_batch=10_000,
        batches=10, max_batches=10, use_weight_windows=False,
    )[0]

    assert result.mc["flux-photon"] == pytest.approx(1.56224e-3, rel=0.04, abs=0)
    assert result.mc["dose-AP-photon"] == pytest.approx(4.23304e-15, rel=0.04, abs=0)


def test_radial_surface_flux_matches_point_kernel():
    dilute_iron = rpk.Material({"Fe": 1.0}, density=1e-12)
    result = rpk.compute_buildup(
        [[rpk.Layer(5, dilute_iron)]], rpk.Source("photon", 1e6),
        ["flux-photon", "dose-AP-photon"], particles_per_batch=100,
        batches=5, max_batches=5,
    )[0]

    for quantity in ("flux-photon", "dose-AP-photon"):
        assert result.mc[quantity] == pytest.approx(result.pk[quantity], rel=1e-8, abs=0)
