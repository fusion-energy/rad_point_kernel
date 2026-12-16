# Installation

## Basic install

```bash
pip install rad_point_kernel
```

Rad Point Kernel requires Python 3.10 or newer.

This gives you everything for point-kernel calculations, build-up factor fitting (Shin-Ishii double-exponential in 1D, thin-plate-spline RBF for multi-layer), and plotting.

## OpenMC for Monte Carlo build-up factors

!!! warning "Linux and macOS only"
    OpenMC is currently available for Linux and macOS; there are no supported Windows builds. Rad Point Kernel itself works on Windows, but the Monte Carlo build-up features require OpenMC.

Monte Carlo build-up calculations require OpenMC 0.16.0 or newer for scalar surface flux tallies. Install OpenMC separately:

**Pre-built wheels (easiest):**

```bash
python -m pip install --upgrade --extra-index-url https://shimwell.github.io/wheels openmc
```

If you see an unexpected `components` keyword error in an older example, check
both `python -c "import openmc; print(openmc.__version__)"` and `openmc --version`.
The Python package and executable must both support surface flux tallies.

**Or follow the official guide:**

See the [OpenMC installation guide](https://docs.openmc.org/en/stable/usersguide/install.html).

## OpenMC cross sections

OpenMC needs nuclear cross section data. If you don't already have it, one easy way to download ENDF/B-VIII.1 is:

```bash
python -m pip install openmc_data
download_endf -r b8.1
```

Other options and pre-packaged libraries are listed on [openmc.org](https://openmc.org/data/#endf-b-viii-1).

Once the data is on disk, point OpenMC at it one of two ways:

**Environment variable:**

Replace "/path/to/cross_sections.xml" with your actual path to where your cross_section.xml is located.

```bash
export OPENMC_CROSS_SECTIONS=/path/to/cross_sections.xml
```

**Pass the path directly:**

```python
results = rpk.compute_buildup(
    geometries=[layers],
    source=source,
    quantities=["dose-AP-photon"],
    cross_sections="/path/to/cross_sections.xml",
)
```
