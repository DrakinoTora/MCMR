# MCMR (Monte Carlo Multi-Region)

MCMR is a 2D Monte Carlo neutron transport code with a C++17 tracking engine, wrapped for Python with
pybind11 and scikit-build-core. It simulates scattering, absorption, fission and leakage in geometries
built from rectangular regions and true circles (exact line-circle intersection, not rasterised), with
vacuum or reflective boundaries per side.

Two physics modes:

- **`mode="group"`**: multi-group transport with fission-source (power) iteration and a k estimate per
  generation. Cross sections are either your own (`MaterialLibrary`) or the bundled **SRAC 2006
  library** (`SracLibrary`: ENDF/B-VII.0, 107 groups, 412 isotopes plus bound-scattering and metastable
  variants, any temperature, prepared the way SRAC's PIJ prepares them).
- **`mode="continuous"`**: continuous-energy transport (Watt fission spectrum births, interpolated
  cross sections) for the bundled elements `Be`, `C`, `Fe` and `Pb`.

Results (tallies, standard errors, k per generation, trajectories) are saved to XML and plotted with
`ResultsPlotter`.

## Contents

- [Prerequisites](#prerequisites)
- [Installation](#installation)
- [Quick start](#quick-start)
- [User guide](#user-guide)
  - [1. Geometry](#1-geometry)
  - [2. Running a simulation](#2-running-a-simulation)
  - [3. Continuous-energy mode](#3-continuous-energy-mode)
  - [4. Multi-group mode with your own data](#4-multi-group-mode-with-your-own-data)
  - [5. Isotope mixtures](#5-isotope-mixtures)
  - [6. The SRAC library](#6-the-srac-library)
  - [7. Results and plotting](#7-results-and-plotting)
  - [8. Saving and loading](#8-saving-and-loading)
- [Demos](#demos)
- [Troubleshooting](#troubleshooting)
- [Repository layout](#repository-layout)

## Prerequisites

- C++ compiler with C++17 support (GCC or Clang)
- CMake 3.15 or newer
- Python 3.8 or newer, with pip

On Ubuntu/Debian:

```bash
sudo apt update
sudo apt install build-essential cmake python3-dev python3-pip
```

## Installation

**1. Clone the repository**

```bash
git clone https://github.com/DrakinoTora/MCMR.git
cd MCMR
```

**2. Install the Python dependencies**

```bash
pip install scikit-build-core pybind11 pandas beautifulsoup4 matplotlib numpy
```

**3. Install the SRAC cross-section library**

The SRAC library (about 220 MB) is not stored in git. This command downloads `srac_raw.zip` (66 MB)
from the link recorded in `data/srac/srac_library.lock`, checks it against that file, and builds the
MCMR files in `data/srac/library/` (about 15 s; needs only Python 3 and numpy):

```bash
python3 tools/srac/setup_srac_library.py
```

If the automatic download fails, download `srac_raw.zip` in a browser from the link the script prints,
then run `python3 tools/srac/setup_srac_library.py --raw-zip ~/Downloads/srac_raw.zip`. On a computer
with SRAC installed, `--pds <SRACLIB-EDF70>/pds` builds the library from there instead. Details:
[`data/srac/README.md`](data/srac/README.md).

**4. Build and install MCMR**

```bash
pip install .
```

The SRAC library is installed together with the package. If step 3 was skipped, the build stops and
says so; to build MCMR without the library, use `pip install . -C cmake.define.MCMR_INSTALL_SRAC=OFF`.

**5. Check the installation**

Run this outside the repository folder, so that Python imports the installed package and not the
`mcmr/` source folder:

```bash
cd ~ && python3 -c "import mcmr; print(mcmr.__all__); print(mcmr.SracLibrary())"
```

Expected output:

```plaintext
['Tally', 'Simulation', 'SimulationMG', 'ResultsPlotter', 'World', 'Geometry', 'GroupMaterial', 'GroupIsotope', 'MaterialLibrary', 'SracLibrary', 'load_all_materials', 'load_cross_section']
SracLibrary('.../mcmr/data/srac/library', 412 isotopes, 434 entries with variants, T = 293.15-2100 K tabulated)
```

After `git pull`, re-run steps 3 and 4 if `tools/srac/` or `data/srac/srac_library.lock` changed
(`python3 tools/srac/setup_srac_library.py --force`, then `pip install .`).

## Quick start

A UO2 pin cell (the SRAC `Test` benchmark geometry) with the SRAC library, infinite lattice:

```python
import numpy as np
import mcmr

lib = mcmr.SracLibrary()

pitch = 1.265
c = pitch / 2
geom = mcmr.Geometry(pitch, pitch, default_material="water",
                     bc_top="reflective", bc_bot="reflective",
                     bc_left="reflective", bc_right="reflective")

# atom densities in atoms/(barn cm); temperature in K; bound thermal scattering per isotope
geom.add_mixture("fuel",  {"U235": 1.5122e-3, "U238": 2.1477e-2, "O16": 4.5945e-2}, T=900)
geom.add_mixture("clad",  {"Zr": 4.3107e-2}, T=600)
geom.add_mixture("water", {"H1": 4.4148e-2, "O16": 2.2074e-2}, T=600, bound={"H1": "H2O"})

geom.add_circle(c, c, 0.476, material="clad", source=0)
geom.add_circle(c, c, 0.412, material="fuel", source=1)   # drawn on top of the cladding

world = geom.build()
sim = world.run(N=5000, mode="group", group_materials=lib, n_gen=60, seed=1)

k = np.array(sim.get_tally().k_estimate[10:])            # skip the first 10 generations
print(f"k-inf = {k.mean():.4f} +/- {k.std(ddof=1) / np.sqrt(len(k)):.4f}")
```

The result is about 0.95. SRAC PIJ gives 1.42 for this cell because it applies resonance
self-shielding, which this library does not (see [Limitations](#limitations-of-the-srac-library)).

## User guide

### 1. Geometry

A simulation world is a `World`. Build it from arrays, or with the `Geometry` builder; both give the
same object.

**From arrays.** `x_grid` and `y_grid` are the interior grid lines; `material_matrix` and `sources`
have one entry per cell. Row 0 is the **top** row (highest y), column 0 is the left column (x = 0).
A source value is the relative weight of neutron births in that cell (0 = no births).

```python
w = mcmr.World(x_world=60, y_world=40, x_grid=[20, 40], y_grid=[20],
               material_matrix=[["C",  "Fe", "C"],
                                ["Be", "Pb", "Be"]],
               sources=[[0, 0, 0],
                        [0, 1, 0]],
               bc_left="reflective")              # each side: "vacuum" (default) or "reflective"
w.add_circle(x=30, y=30, r=5, material="Fe", source=0)
```

`add_circle()` places a true circle on top of the grid; circles added later are drawn on top of earlier
ones. `add_circles(radius_matrix, material_matrix, source_matrix=None)` adds one circle centred in each
grid cell (radius 0 = no circle).

**With the builder.** Regions are rectangles in world coordinates, applied in call order (later ones
overwrite earlier ones); the grid is derived from them.

```python
g = mcmr.Geometry(100, 50, default_material="C", bc_top="vacuum")
g.add_region(40, 0, 60, 50, material="Fe")       # x1, y1, x2, y2
g.fill_col(20, 30, material="Pb")                 # horizontal strip y = 20..30, full width
g.add_region(45, 20, 55, 30, source=1)            # only change the source
w = g.build()
```

`fill_row(x1, x2, ...)` is the vertical strip counterpart. `Geometry` also has `add_circle()` and
`add_mixture()`, forwarded to the `World` by `build()`.

Material names are element symbols or English names (`U`, `Fe`, `uranium`, `hydrogen`). Any other
name (`"fuel"`, `"water"`) must be a mixture defined with `add_mixture()` (group mode).

### 2. Running a simulation

```python
sim = world.run(N, mode="group", group_materials=lib, n_gen=60, n_inactive=10, k=1.0, seed=1,
                resolution=50, max_save=10, std_error=True)
tally = sim.get_tally()
```

| Argument | Meaning |
|---|---|
| `N` | neutrons per generation (group mode) or in total (continuous mode) |
| `mode` | `"continuous"` (default) or `"group"` |
| `group_materials` | group mode: a `MaterialLibrary` or a `SracLibrary` |
| `n_gen` | group mode: number of generations. Generation 2 onwards is resampled from the previous fission bank, keeping N fixed |
| `n_inactive` | group mode: number of inactive generations (default 0). They run normally and their k is recorded, but none of their scores are kept: tallies, standard errors, `n_histories`, leakage and (n,2n) counts cover the active generations only. `0 <= n_inactive < n_gen` |
| `k` | group mode: initial k; each fission samples nu/k neutrons, and k is updated every generation |
| `seed` | integer for reproducible runs; the seed used is always in `tally.seed` |
| `resolution` | tally grid laid over the world: one number or `(nx, ny)`; default one cell per world unit |
| `max_save` | number of neutron trajectories kept for plotting |
| `std_error` | compute the standard error of every tally cell (default `True`) |

Useful fields of `tally`: `k_estimate` and `k_used` (one value per generation), `seed`,
`n_histories`, `leak_top`/`leak_bottom`/`leak_left`/`leak_right`, the region tallies `flux_tally`,
`fission_tally`, `absorp_tally`, `fission_rate_tally`, `absorp_rate_tally` (flat, row-major over a
`tally_nx` by `tally_ny` grid) and their standard errors (`..._se`, `..._se_total`), and `n_inactive`.
The first generations are not converged yet (the fission source is still settling): set `n_inactive`
so the tallies leave them out, and average `k_estimate[n_inactive:]` for k (`k_estimate` keeps every
generation). With the same seed the neutrons do not depend on `n_inactive`, so the active tallies equal
the full-run tallies minus those of the first `n_inactive` generations.

### 3. Continuous-energy mode

Uses the bundled continuous-energy data for `Be`, `C`, `Fe` and `Pb`; neutrons are born from a Watt
fission spectrum. There is no fission and there are no generations, so `n_gen` and `k` must stay at
their defaults.

```python
sim = w.run(N=200, max_save=10, seed=7)           # w from the array example above
t = sim.get_tally()
print(t.leak_top, t.leak_bottom, t.leak_left, t.leak_right)
```

### 4. Multi-group mode with your own data

Give each material its group cross sections (macroscopic, 1/cm) in a `MaterialLibrary`. Group 0 is the
highest energy. `chi_fission` is the fission spectrum; row g of `chi_scatter` gives where a neutron
scattering out of group g goes (rows are normalised by the engine). Absorption is
`sigma_t - sigma_s - sigma_f - sigma_n2n`.

(n,2n) is a reaction of its own, given with `sigma_n2n` (reaction cross section, per group) and
`chi_n2n` (same layout as `chi_scatter`; each of the two outgoing neutrons draws its group from row g).
At a collision the engine picks scatter, (n,2n), capture or fission in proportion to their cross
sections. After an (n,2n) the neutron carries on as the first outgoing neutron and the second goes to
a secondary bank, which is emptied (transported, in the same history and generation) before the next
source particle starts. `get_tally().n2n_events` counts the reactions; `n2n_rate` is the track-length
estimate of the same number. Both arguments are optional: without them there is no (n,2n), and results
are identical to earlier versions for the same seed.

```python
mlib = mcmr.MaterialLibrary()
mlib.add_material("U", sigma_t=[0.30, 0.90], sigma_s=[0.25, 0.70], sigma_f=[0.01, 0.12],
                  nu=[2.5, 2.43], chi_fission=[1.0, 0.0],
                  chi_scatter=[[0.95, 0.05],
                               [0.00, 1.00]])
mlib.add_material("H", sigma_t=[0.60, 2.00], sigma_s=[0.59, 1.98],
                  chi_scatter=[[0.80, 0.20],
                               [0.00, 1.00]])
mlib.export("materials.xml")                        # and MaterialLibrary.load("materials.xml")

w = mcmr.World(10, 10, [3, 7], [3, 7],
               [["H", "H", "H"], ["H", "U", "H"], ["H", "H", "H"]],
               [[0, 0, 0], [0, 1, 0], [0, 0, 0]],
               bc_top="reflective", bc_bot="reflective", bc_left="reflective", bc_right="reflective")
sim = w.run(N=500, mode="group", group_materials=mlib, n_gen=20, seed=3)
```

### 5. Isotope mixtures

A material can be a mixture of isotopes with their own atom densities (atoms/(barn cm), absolute, not
normalised). The microscopic group data (barn) of each isotope goes in the library with
`add_isotope()`:

```python
ilib = mcmr.MaterialLibrary()
ilib.add_isotope("U235", sigma_t=[7.0, 700.0], sigma_s=[5.5, 15.0], sigma_f=[1.2, 580.0],
                 nu=[2.45, 2.42], chi_fission=[1.0, 0.0])
ilib.add_isotope("C", sigma_t=[4.7, 4.9], sigma_s=[4.69, 4.896],
                 chi_scatter=[[0.9, 0.1], [0.0, 1.0]])

w = mcmr.World(20, 20, [], [], [["fuel"]], [[1]],
               bc_top="reflective", bc_bot="reflective", bc_left="reflective", bc_right="reflective")
w.add_mixture("fuel", {"U235": 1e-4, "C": 0.08})
sim = w.run(N=500, mode="group", group_materials=ilib, n_gen=10, seed=2)
```

The distance to collision uses Sigma_t = sum_i N_i sigma_t,i. At a collision the isotope is chosen with
probability N_i sigma_t,i / Sigma_t, then the reaction, scattering matrix, nu and chi are that
isotope's. Isotope names: `U235`, `U-235`, `u235`, or an element symbol for the natural element (`F`).

### 6. The SRAC library

`mcmr.SracLibrary()` gives access to the installed SRAC 2006 public library: 434 entries (412 isotopes
and their variants), 107 groups (62 fast + 45 thermal, boundary 1.8554 eV). Pass it as
`group_materials`; every material must then be a mixture with a temperature:

```python
lib = mcmr.SracLibrary()          # or SracLibrary(path), or set MCMR_SRAC_DIR; strict=True, see below
world.add_mixture("water", {"H1": 4.4148e-2, "O16": 2.2074e-2}, T=600, bound={"H1": "H2O"})
sim = world.run(N=5000, mode="group", group_materials=lib, n_gen=60)
```

Only the isotopes, temperatures and variants a world uses are read. The same isotope may have
different temperatures in different mixtures.

**Variants** (`bound={isotope: variant}`): bound thermal scattering `H2O`, `D2O`, `ZrH`,
`polyethylene`, `benzene`, `graphite`, `Be-metal`, `BeO`, `UO2`, and the metastable state `m`
(`Am242`, `Am244`, `Pm148`, `Te127`, `Te129`, `Ag110`, `Co58`). Isotopes not listed are free atoms.

**Inspecting the library**

```python
lib.isotopes("U")                   # ['U232', 'U233', ...]
lib.variants("H1")                  # [None, 'H2O', 'ZrH', 'benzene', 'polyethylene']
lib.temperature_grid("H1", "H2O")   # tabulated temperatures (K) of H in water
lib.info("O16", 900)["thermal"]     # 'lagrange 700/800/1000 K'
iso = lib.isotope("U235", T=900)    # GroupIsotope: sigma_t, sigma_s, sigma_f, nu, chi_fission, chi_scatter
lib.load({"U235": 900, "H1": (600, "H2O")}).export("u235_h2o.xml")   # as a MaterialLibrary
lib.group_energy_bounds_eV          # 108 group boundaries, decreasing
```

**Temperature.** The thermal groups follow SRAC's own rules (routines MACRTR and MACRIN of the SRAC
source), so the cross sections equal those PIJ prepares:

| Situation | What is used |
|---|---|
| T within 0.1 K of a tabulated temperature | that data |
| between tabulated temperatures | quadratic Lagrange in T on three consecutive points (SRAC's choice of points), with SRAC's logarithmic interpolation of small elements and linear interpolation of zero elements; linear when only two points exist |
| outside the tabulated range | the end point, with a warning (below the range only if more than 1 K below); `SracLibrary(strict=True)` raises instead |
| isotope tabulated at one temperature (128 entries, mostly fission products) | that data at every temperature, no warning |

Checked against SRAC's own output for a UO2 pin cell (fuel 900 K, cladding and water 600 K): the
thermal scattering matrices and cross sections agree to about 1e-6 (float32 precision).

#### Limitations of the SRAC library

- **Infinite dilution.** No resonance self-shielding (SRAC applies Bondarenko tables or PEACO) and no
  thermal self-shielding. For the UO2 pin cell this gives k-inf of about 0.95 against 1.42 from PIJ;
  almost all of the difference comes from U-238 resonance absorption. The data needed to compute
  self-shielding (f-tables, point-wise PMCROSS data) is kept in `data/srac/library/raw/`.
- **Fast groups are temperature independent** (293 K): no Doppler effect, which SRAC takes from the
  f-tables and PEACO.
- **(n,2n)** is its own reaction (two neutrons out, see section 4); the outgoing groups of the two
  neutrons are drawn independently from the same row of SRAC's (n,2n) matrix (no energy correlation).
- **Scattering is isotropic** in the laboratory frame (P0, no transport correction), and particle
  directions are 2D; PIJ uses a transport correction and 3D directions.

More on the data, its verification and the files: [`data/srac/README.md`](data/srac/README.md).

### 7. Results and plotting

```python
sim.export_xml("result.xml")
world.export("world.xml")

p = mcmr.ResultsPlotter("result.xml")
p.plot_k_generations()                                 # k per generation (skip defaults to n_inactive)
p.plot_flux_heatmap(world_xml="world.xml")             # group=g for one group
p.plot_fission_rate_heatmap(world_xml="world.xml")
p.plot_absorption_rate_heatmap(world_xml="world.xml")
p.plot_se_heatmap(tally="flux", relative=True, world_xml="world.xml")
se = p.get_standard_error("flux", relative=True)       # numpy array, row 0 = bottom
p.plot_trajectories(world_xml="world.xml")             # saved neutron paths (max_save)
```

Also available: `plot_fission_heatmap()` and `plot_absorption_heatmap()` (event counts). The standard
error of a cell is SE = sqrt((m2 - m1^2)/(n - 1)) from per-history moments.

### 8. Saving and loading

| Object | Save | Load |
|---|---|---|
| world (geometry, mixtures with T and bound) | `world.export("world.xml")` | `mcmr.World.load("world.xml")` |
| group cross sections | `lib.export("materials.xml")` | `mcmr.MaterialLibrary.load("materials.xml")` |
| results | `sim.export_xml("result.xml")` | `mcmr.ResultsPlotter("result.xml")` |

A loaded world can be run again with `.run()`.

## Demos

| Folder | Content |
|---|---|
| `demo/SRAC pincell/` | UO2 pin cell with the SRAC library: data inspection, k, flux maps, temperature and bound-scattering cases |
| `demo/MG isotope mix/` | multi-group isotope mixtures with user data |
| `demo/MG manual/` | multi-group materials defined by hand |
| `demo/CE manual/`, `demo/CE geometry/` | continuous-energy mode, arrays and builder |
| `demo/benchmark/` | benchmarks against OpenMC |

## Troubleshooting

| Message | Cause and fix |
|---|---|
| `SRAC library not found in data/srac/library` during `pip install .` | the library is not installed: `python3 tools/srac/setup_srac_library.py`, then `pip install .` |
| `ModuleNotFoundError: No module named 'mcmr._mcmr_cpp'` | Python imported the `mcmr/` source folder: run from another folder, or reinstall with `pip install .` |
| `SRAC library not found` when creating `SracLibrary()` | install the library (above) and reinstall mcmr, or pass `SracLibrary(path)` / set `MCMR_SRAC_DIR` |
| `older SRAC library layout` | `python3 tools/srac/setup_srac_library.py --force`, then `pip install .` |
| `content ... does NOT match srac_library.lock` | the archive is a different SRAC library than the repository expects; get `srac_raw.zip` from the link in the lock |
| `download failed` or `returned a web page` | download `srac_raw.zip` in a browser and use `--raw-zip` |
| `Material 'fuel' unknown` | a free name needs `add_mixture()`; plain materials must be element names |
| warning `outside the SRAC temperature range` | the temperature is beyond the tabulated data of that isotope; the end point is used (as SRAC does) |

## Repository layout

```
mcmr/               Python package (World, Geometry, MaterialLibrary, SracLibrary, ResultsPlotter)
src/, include/      C++ engine and pybind11 bindings
data/               continuous-energy data; data/srac/ SRAC library (installed by the setup script)
tools/srac/         SRAC library tools: setup, extraction, PDS reader
demo/               notebooks and examples
```
