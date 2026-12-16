## Rad Point Kernel

Rad Point Kernel is a point-kernel neutron and photon shielding calculator designed for fast radiation shielding analysis and engineering estimates. ⚛️📊

⚡ Quickly estimate:

- Transmission fractions 📉
- Particle flux ⚛️
- Effective dose ☢️

The software supports single-layer and multi-layer shielding simulations, enabling rapid evaluation of shielding configurations.

🧠 Advanced features include:

- Monte Carlo build-up factor corrections for improved accuracy
- Analytical fits (Shin-Ishii, Power x saturator, thin-plate-spline RBF) for build-up factor interpolation and extrapolation

These tools allow engineers and researchers to perform fast and reliable radiation shielding assessments. 🚀

### Installation

```bash
pip install rad_point_kernel
```

Requires Python 3.10 or newer. Monte Carlo build-up factors also need [OpenMC](https://fusion-energy.github.io/rad_point_kernel/guide/installation/).

### Quick start

Photon transmission and dose rate for a Co-60 source behind 10 cm of iron:

```python
import rad_point_kernel as rpk

iron = rpk.Material(composition={"Fe": 1.0}, density=7.874)
layers = [
    rpk.Layer(thickness=100),               # 1 m void
    rpk.Layer(thickness=10, material=iron),  # 10 cm iron
]
source = rpk.Source(particle="photon", energy=[(1.173e6, 1.0), (1.333e6, 1.0)])  # Co-60

transmission = rpk.calculate_transmission(layers=layers, source=source)
result = rpk.calculate_dose(layers=layers, source=source, geometry="AP")
dose_rate = result.scale(strength=1e12 * 3600).dose  # 1e12 photons/s, in Sv/hr

print(f"Transmission: {transmission:.3g}")  # Transmission: 0.0152
print(f"Dose rate: {dose_rate:.3g} Sv/hr")  # Dose rate: 0.00193 Sv/hr
```

Results are per source particle until scaled, and exclude build-up unless a build-up model is passed.

📚 Documentation (installation, usage, and theory) is available at:
**https://fusion-energy.github.io/rad_point_kernel**
