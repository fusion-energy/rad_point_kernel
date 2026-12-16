"""Compare removal transmission with Bellamy et al. (2026), Table 1.

Reference TVLs and compositions adapted from M Bellamy et al., "To BPE or not
to BPE: neutron tenth-value layers in polyethylene with variable boron content
for LINAC shielding", J. Radiol. Prot. 46 011514, https://doi.org/10.1088/1361-6498/ae490e
(CC BY 4.0, https://creativecommons.org/licenses/by/4.0/).

Each row gives energy in MeV followed by (TVL1, TVLe) in cm for 0%, 5% and
30% boron by mass. MCNP6 scores outgoing slab current including scatter;
calculate_transmission evaluates exponential removal along the normal path.
"""

import csv
import math
import sys

import rad_point_kernel as rpk


REFERENCE = [
    (2.5e-8, (5.05, 7.09), (0.71, 0.63), (0.13, 0.12)),
    (2.0e-7, (6.25, 7.14), (1.26, 0.99), (0.31, 0.47)),
    (5.0e-6, (7.16, 7.09), (2.25, 1.58), (1.02, 0.91)),
    (1.0e-5, (7.28, 7.18), (2.42, 1.69), (1.29, 1.01)),
    (1.0e-4, (7.57, 7.22), (3.00, 1.99), (1.98, 1.48)),
    (1.0e-3, (7.83, 7.18), (3.50, 2.27), (2.69, 1.82)),
    (1.0e-2, (8.14, 7.10), (4.01, 2.49), (3.35, 2.17)),
    (0.1, (9.08, 7.29), (5.03, 2.97), (4.47, 2.83)),
    (0.5, (11.5, 7.58), (7.43, 4.52), (6.90, 4.46)),
    (1.0, (13.7, 9.29), (9.63, 6.19), (9.32, 6.23)),
    (2.0, (17.2, 11.2), (13.2, 9.56), (12.6, 9.17)),
    (4.0, (21.6, 13.1), (17.3, 12.2), (16.8, 12.2)),
    (8.0, (29.5, 19.9), (25.1, 18.4), (23.9, 17.1)),
    (12.0, (38.1, 26.0), (33.1, 23.7), (30.2, 22.2)),
    (16.0, (42.9, 30.1), (37.6, 27.2), (33.8, 24.9)),
    (20.0, (49.7, 34.9), (43.7, 31.4), (38.9, 28.1)),
]


def materials():
    """Use section 2.1 mass percentages and a 20:80 boron isotope atom ratio."""
    boron = rpk.Material({"B10": 20, "B11": 80}, density=2.34, fraction="atom")
    shares = boron.nuclide_mass_fractions()
    shields = {}
    for percent, density, hydrogen, carbon in (
        (0, 0.93, 14.37, 85.63),
        (5, 1.04, 13.65, 81.35),
        (30, 1.28, 10.05, 59.94),
    ):
        composition = {"H1": hydrogen, "C12": carbon}
        if percent:
            composition.update({nuclide: percent * share for nuclide, share in shares.items()})
        shields[percent] = rpk.Material(composition, density, fraction="mass")
    return shields


def main():
    shields = materials()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow([
        "energy_MeV", "boron_wt_pct", "mcnp_tvl1_cm", "mcnp_tvle_cm",
        "removal_tvl_cm", "removal_at_tvl1", "removal_at_tvl1_plus_tvle",
    ])
    for energy_mev, pure, five, thirty in REFERENCE:
        source = rpk.Source("neutron", energy_mev * 1e6)
        for percent, (first, equilibrium) in ((0, pure), (5, five), (30, thirty)):
            material = shields[percent]
            at_tenth = rpk.calculate_transmission([rpk.Layer(first, material)], source)
            at_hundredth = rpk.calculate_transmission(
                [rpk.Layer(first + equilibrium, material)], source
            )
            if not 0 < at_hundredth < at_tenth < 1:
                raise ValueError(f"Invalid transmission at {energy_mev} MeV, {percent}% B")
            removal_tvl = -first / math.log10(at_tenth)
            writer.writerow([
                energy_mev, percent, first, equilibrium, removal_tvl, at_tenth, at_hundredth,
            ])


if __name__ == "__main__":
    main()