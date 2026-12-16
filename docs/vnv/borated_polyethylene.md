# Neutron transmission in borated polyethylene

How closely does a single removal coefficient reproduce the transmission of
neutrons through a polyethylene slab? [Bellamy et al. (2026)](https://doi.org/10.1088/1361-6498/ae490e)
report MCNP6 results for 16 energies from 0.025 eV to 20 MeV and three boron
mass fractions. The authors cross-checked the results with PHITS.

## What is compared

The paper uses a normally incident pencil beam and counts all neutrons leaving
the far side of an infinite slab, including scattered neutrons. Its first
tenth-value layer (TVL1) reduces that current to 10%. Adding the equilibrium
layer (TVLe) brings it to 1%.

`calculate_transmission` instead evaluates removal along the normal path.
For a single energy and material, its exponential law gives the same thickness
for every factor of ten. The script reports that thickness and the calculated
fractions at both published depths. It does not use spherical buildup factors.
The difference between the models is not a test failure or a measurement of
experimental accuracy.

## Example at 1 MeV

| Boron by mass | MCNP6 TVL1 (cm) | MCNP6 TVLe (cm) | Removal TVL (cm) | Removal at TVL1 | Removal at TVL1 + TVLe |
|---|---:|---:|---:|---:|---:|
| 0% | 13.7 | 9.29 | 10.69 | 5.23% | 0.71% |
| 5% | 9.63 | 6.19 | 9.95 | 10.78% | 2.57% |
| 30% | 9.32 | 6.23 | 10.20 | 12.19% | 2.99% |

For 5% boron the first thickness is close to the published value, but the
removal model predicts 2.57% transmission at the reported 1% depth. Agreement
at a single thickness does not establish agreement deeper in the slab.

## Reproduce the comparison

```bash
python verification_and_validation/borated_polyethylene.py
```

The script prints 48 CSV rows and needs no Monte Carlo installation. It uses
the densities and rounded mass percentages in section 2.1, treats the specified
20:80 boron isotope ratio as atom fractions, and uses the Table 1 values. At
0.025 eV and 30% boron, Table 1 gives 0.13 cm for TVL1 while the conclusion
gives 0.17 cm. The comparison consistently uses the table.

Reference data adapted from M Bellamy et al., [*To BPE or not to BPE: neutron
tenth-value layers in polyethylene with variable boron content for LINAC
shielding*](https://doi.org/10.1088/1361-6498/ae490e), J. Radiol. Prot. 46
011514 (2026), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).