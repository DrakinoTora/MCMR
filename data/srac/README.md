# SRAC cross-section library for MCMR

The complete SRAC 2006 public library (`SRACLIB-EDF70`, ENDF/B-VII.0): the fixed data that SRAC reads
on every run, extracted for MCMR (multi-group mode, 107 groups). No results of SRAC runs are included.

**This data is not stored in git** (about 220 MB). Each computer installs it once with a single
command, before `pip install .`.

## Installing the data (after cloning)

```bash
git clone https://github.com/DrakinoTora/MCMR.git
cd MCMR
python3 tools/srac/setup_srac_library.py      # download 66 MB + build the MCMR files (~15 s)
pip install .                                 # MCMR package, installed together with the library
```

What `setup_srac_library.py` does:

1. downloads `srac_raw.zip` (66 MB) from the link recorded in `data/srac/srac_library.lock`;
2. checks the file's sha256 and the content fingerprint of every SRAC member against the lock, so
   every computer uses exactly the same library;
3. stores the archives in `data/srac/library/raw/`, then builds `data/srac/library/mcmr/` from them.

Only Python 3 and numpy are needed (MCMR does not have to be installed yet).

Other ways:

| Situation | Command |
|---|---|
| Automatic download fails (network, Google Drive warning page) | download `srac_raw.zip` in a browser from the link in the lock, then `python3 tools/srac/setup_srac_library.py --raw-zip ~/Downloads/srac_raw.zip` |
| SRAC is installed on this computer | `python3 tools/srac/setup_srac_library.py --pds ~/SRACW/SRACLIB-EDF70/pds` (standard locations and the env variable `SRACLIB_PDS` are detected automatically) |
| Check the state of the library | `python3 tools/srac/setup_srac_library.py --check` |
| Reinstall | `python3 tools/srac/setup_srac_library.py --force` |

**Library built by an older version of the scripts** (format 2, without `sigma_n2n`/`chi_n2n`):
run `python3 tools/srac/setup_srac_library.py` again. It sees the old layout and rebuilds `mcmr/` from
`raw/` (no download, about 15 s); then `pip install .` again. `SracLibrary` refuses an old layout.

If `pip install .` runs before the data is installed, the build stops with a message telling you to
run the setup. MCMR without the SRAC library: `pip install . -C cmake.define.MCMR_INSTALL_SRAC=OFF`.

## Folder contents (after setup)

```
data/srac/
├── README.md                  (git)
├── srac_library.lock          (git)  content fingerprint + download link + sha256 of the archive
└── library/                   (ignored by git)
    ├── index.json             nuclides, SRAC ids, tabulated temperatures, files, other data available
    ├── mcmr/<nuclide>/T<temperature>K.xml   MCMR MaterialLibrary format, 107 groups, barn   (156 MB)
    └── raw/pfast.npz, pthml.npz, pmcrs.npz   the three SRAC PDS files, lossless          (63 MB)
```

`pip install .` installs `index.json` and `mcmr/` into the package; `raw/` stays in the repository.

### `mcmr/`: data for MCMR

434 entries (free atoms, bound states, metastable states), 3,149 files: one file per temperature that
SRAC tabulates for that nuclide (no interpolation). Each file is an ordinary MCMR library:

```python
lib = mcmr.MaterialLibrary.load("data/srac/library/mcmr/U235/T0600.00K.xml")
```

| PTHERMAL temperature grid | Entries |
|---|---|
| 293.15; 400; 500; 600; 700; 800; 1000; 1200; 1600; 2100 K | 280 |
| 293.15 K only (mostly fission products) | 128 |
| other grids (bound states, e.g. H in H2O: 293.6-800 K) | 26 |

Names: `U235`, `Pu239`, ...; natural elements by symbol (`Zr`, `Fe`); D = `H2`, T = `H3`. Variants in
the folder name: `H1_H2O`, `H1_polyethylene`, `H1_benzene`, `H1_ZrH`, `H2_D2O`, `Be9_Be-metal`,
`Be9_BeO`, `C12_graphite`, `O16_BeO`, `O16_UO2`, `U238_UO2`, `Zr90_ZrH` ... `Zr96_ZrH`, metastable
`Am242_m`, `Am244_m`, `Pm148_m`, `Te127_m`, `Te129_m`, `Ag110_m`, `Co58_m`.

Content of each isotope (107 groups = PFAST 1-62 + PTHERMAL 4-48, boundary 1.8554 eV; group 0 = highest energy):
- infinite dilution: **self-shielding factor tables are not applied**;
- `sigma_t` = total = capture + fission + elastic + inelastic + (n,2n);
- `sigma_s` = elastic + inelastic = total - capture - fission - `sigma_n2n` (MCMR's implicit absorption = capture);
- `chi_scatter` = elastic P0 + inelastic (rows = group before the scatter); thermal groups use the
  PTHERMAL P0 matrix;
- `sigma_n2n` = (n,2n) reaction cross section = row sum of SRAC's (n,2n) matrix / 2 (SRAC stores
  neutron production, 2 per reaction); `chi_n2n` = that matrix (rows = group before the reaction).
  Only for the 330 entries that have (n,2n) data, fast groups only. MCMR transports both outgoing
  neutrons (secondary bank);
- `nu`, `chi_fission`: PFAST in the fast groups, PTHERMAL (member Z) in the thermal groups.

No MCMR file is made for (still present in `raw/`): carbon in benzene (SRAC has no thermal matrix for
it), and the two pseudo fission products of the burnup chains (XZ50, XZ99).

Normally these files are used through `mcmr.SracLibrary`, which picks the isotope, variant and
temperature each mixture asks for and handles temperatures between and beyond the tabulated ones the
way SRAC's PIJ does (see the main README, section "The SRAC library"):

```python
lib = mcmr.SracLibrary()
world.add_mixture("water", {"H1": 4.4148e-2, "O16": 2.2074e-2}, T=600, bound={"H1": "H2O"})
world.run(N=5000, mode="group", group_materials=lib, n_gen=60)
```

Each file also holds a `<capture>` element (not part of the MCMR schema; `MaterialLibrary.load`
ignores it), which `SracLibrary` needs to interpolate in temperature exactly as SRAC does.

### `raw/`: all SRAC data

All 3,185 members of the three PDS files, word for word (byte-identical to the original files). Read
them with `tools/srac/srac_pds.py`, without an SRAC installation:

```python
import sys; sys.path.insert(0, "tools/srac")
from srac_pds import PDS, fast_ftable, thermal_xs, mcross_nuclide
pf = PDS("data/srac/library/raw/pfast.npz")
```

| Data | Function | Count |
|---|---|---|
| Fast cross sections, 74 groups; inelastic/(n,2n)/P0/P1 matrices | `fast_xs` | 418 |
| Fast Bondarenko self-shielding factors (sigma0 x temperature x group) | `fast_ftable` | 414 |
| Fast elastic P2-P5 matrices | `fast_legendre` | 8 |
| Delayed-neutron data (6 families) | `delayed` | 25 |
| Resolved resonance parameters (U-238, Th-232, Pu-238, Pu-240) | `resonance` | 4 |
| Thermal data, 48 groups per temperature: P0 (K), P1-P5 | `thermal_xs(pt, id, "K"/"P"/...)` | 437 / 434 |
| Thermal nu; thermal capture/fission self-shielding factors | `thermal_nu`, `thermal_ftable` | 58; 91 / 31 |
| PMCROSS point-wise cross sections (1e-5-1004 eV, 293 K) | `mcross_nuclide` | 93 |
| Group structures, weighting spectra, pseudo fission source | `fastlib`, `thermal_lib`, `fissyild` | - |

The R member (resonance parameters) holds 8 words where the manual lists 6; the two undocumented
words are kept as `unknown`.

## Verification

- The `raw/` archives are byte-identical to the original PDS files; all MCMR files are built from
  them, and the result is identical on every computer (checked through `srac_library.lock`).
- All 3,149 files pass the validation of `mcmr.MaterialLibrary.load`.
- Temperature interpolation (`SracLibrary`) against SRAC's own output for the UO2 pin cell (fuel 900 K,
  interpolated from 700/800/1000 K; cladding and water 600 K): thermal scattering matrices and cross
  sections agree to about 1e-6 (float32 precision).
- Against SRAC output (UO2 pin cell): Sigma_t and Sigma_a of water (600 K) and Zr in the thermal groups
  agree to ~1e-7; scattering transfer from fast to thermal groups agrees to 0.1-1%.
- Row balance of the transfer matrix vs `sigma_s`: median 5e-6; a few nuclides (As74 2%, some metastable
  states) are inconsistent in the SRAC data itself; their reaction rates stay exact because `sigma_s`
  is taken from the total.

**Important:** without resonance self-shielding, k-inf of the UO2 pin cell with this library is about 0.95,
while SRAC PIJ gives 1.42. Almost all of the difference comes from the fuel resonances (U-238 capture at
6.67 eV is about 20x SRAC's self-shielded value). The data needed to compute self-shielding (f-tables,
PMCROSS) is available in `raw/`.

## For maintainers: updating the archive or the link

On a computer that already has the library installed:

```bash
python3 tools/srac/setup_srac_library.py --pack          # -> srac_raw.zip (ignored by git)
# upload srac_raw.zip to Google Drive; share the FILE: "Anyone with the link" -> Viewer
python3 tools/srac/setup_srac_library.py --write-lock \
        --url "https://drive.google.com/file/d/<ID>/view?usp=sharing" --zip srac_raw.zip
git add data/srac/srac_library.lock && git commit -m "Update SRAC library link" && git push
```

Use a **file** link, not a folder link: a Google Drive folder cannot be downloaded by a script. An
archive made on any computer is accepted as long as its content is the same (the content fingerprint
does not depend on the zip file). Rebuilding from an SRAC installation:
`python3 tools/srac/extract_srac_public.py --pds <SRACLIB-EDF70>/pds --out data/srac/library`.

Licence: SRAC and its library are distributed by JAEA under their own terms, while the MCMR repository
is public; check those terms before sharing `srac_raw.zip` publicly.
