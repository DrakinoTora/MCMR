# Data tampang lintang SRAC untuk MCMR (mode multigrup, 107 grup)

Dua jenis data, keduanya dalam format `MaterialLibrary` XML MCMR (dibaca `MaterialLibrary.load`, mesin tidak diubah):

| Folder | Isi | Berubah antar model? |
|---|---|---|
| `library/` | **Pustaka publik SRAC** (PFAST + PTHERMAL, ENDF/B-VII.0): data mikroskopik (barn) per nuklida, 409 nuklida + 25 varian, pada 293,15 / 600 / 900 K | Tidak -- sekali buat, dipakai untuk semua geometri dan campuran |
| `pincell/` | Tampang lintang **makroskopik efektif** hasil run SRAC (MACROWRK), sudah di-self-shield | Ya -- khusus pin cell UO2 ini |

## 1. Pustaka publik (`library/`)

```python
import mcmr
lib = mcmr.MaterialLibrary.load("data/srac/library/T0600.0K/isotopes.xml")   # semua isotop, 600 K
world.add_mixture("water", {"H1": 4.4148e-2, "O16": 2.2074e-2})              # atom/(barn cm)
world.run(N=20000, mode="group", group_materials=lib, ...)
```

Suhu dan varian per material (hamburan termal terikat, keadaan metastabil) memakai `mcmr.SracLibrary`:

```python
lib = mcmr.SracLibrary()          # atau SracLibrary("path/ke/library"), atau env MCMR_SRAC_DIR
lib.temperatures; lib.isotopes("U"); lib.variants("H1")

world.add_mixture("fuel",  {"U235": 1.5122e-3, "U238": 2.1477e-2, "O16": 4.5945e-2}, T=900)
world.add_mixture("water", {"H1": 4.4148e-2, "O16": 2.2074e-2}, T=600, bound={"H1": "H2O"})
world.run(N=20000, mode="group", group_materials=lib, ...)    # hanya isotop yang dipakai yang dibaca
```

- `T` wajib dan harus salah satu suhu yang tersedia (toleransi 0,5 K); tidak ada interpolasi saat run.
- Isotop yang tidak disebut di `bound` adalah atom bebas. Metastabil: `bound={"Am242": "m"}`.
- Semua material harus berupa campuran (`add_mixture`).
- `T` hanya mengubah grup termal; grup cepat tetap data 293 K.
- Pustaka ikut `pip install`. Tanpa pustaka: `pip install . -C cmake.define.MCMR_INSTALL_SRAC=OFF`.

Demo: `demo/SRAC pincell/srac_pincell.ipynb`.

Isi folder:
- `T0293.1K/`, `T0600.0K/`, `T0900.0K/`: `isotopes.xml` (409 isotop atom bebas) dan `variants/` (25 file).
  Varian: H1 dalam H2O, polietilena, benzena, ZrH; H2 (D) dalam D2O; Be9 logam/BeO; C12 grafit; O16 dalam BeO/UO2;
  U238 dalam UO2; Zr90-96 dalam ZrH; metastabil Am242m, Am244m, Pm148m, Te127m, Te129m, Ag110m, Co58m.
- `index.json`: nama MCMR -> ID SRAC, massa, grid suhu termal, cara interpolasi, residu neraca per nuklida, batas energi.
- Suhu lain: `python tools/srac/build_srac_library.py --pds <SRACLIB-EDF70>/pds --out data/srac/library --temps 293.15 600 900 1200`
  (sekitar 19 MB per suhu, sekitar 1 detik per suhu).

Penamaan: `U235`, `Pu239`, ...; unsur alami dengan simbol saja (`Zr`, `Fe`); D = `H2`, T = `H3`.
Dilewati: XZ50/XZ99 (produk fisi semu rantai burnup) dan C pada benzena (SRAC tidak punya matriks termalnya).

Isi tiap isotop:
- grup cepat 1-62: PFAST pengenceran tak hingga (sigma_inf, 293 K). **f-table self-shielding tidak diterapkan.**
- grup termal 63-107: PTHERMAL pada suhu T, interpolasi Lagrange 3 titik terdekat (skema SRAC; diklem di ujung grid;
  130 nuklida hanya ditabulasi pada 293 K). Entri hampir nol yang menjadi negatif karena interpolasi dinolkan (maks 3e-7 relatif).
- `sigma_s = sigma_t - capture - fission` (absorpsi implisit MCMR = tangkapan, persis).
- matriks P0 = elastik + inelastik + (n,2n)/2 (tanpa multiplisitas; laju (n,2n) dipertahankan).

Verifikasi terhadap SRAC (pin cell R1/R3):
- Rentang termal: Sigma_t dan Sigma_a air (600 K) dan Zr cocok dengan MACROWRK SRAC hingga ~1e-7.
- Neraca baris matriks vs sigma_s: median 5e-6; beberapa nuklida (As74 2%, beberapa metastabil) memang tidak konsisten di data SRAC.
- Rentang cepat/resonansi **berbeda** dari SRAC karena self-shielding tidak diterapkan: Sigma_a bahan bakar pada grup 57
  (resonansi U-238 6,67 eV) sekitar 20x nilai SRAC; Zr hingga 78%; air sekitar 1% (O16).

**Dampak pada k-inf pin cell (MCMR, N=20000, 90 generasi aktif):**

| Data | k |
|---|---|
| SRAC PIJ (R1, PEACO) | 1,4186 |
| MCMR, semua material dari MACROWRK R1 | 1,4087 +/- 0,0008 |
| MCMR, bahan bakar MACROWRK R1 + kelongsong & air dari pustaka publik | 1,4067 +/- 0,0007 |
| MCMR, semua dari pustaka publik (O16 600 K) | **0,9547 +/- 0,0009** |
| idem, O16 900 K | 0,9573 +/- 0,0008 |

Kesimpulan: pustaka publik terkonversi dengan benar (kelongsong dan air praktis sama dengan data olahan SRAC),
tetapi tanpa self-shielding resonansi bahan bakar k turun sekitar 0,45. Untuk mencocokkan PIJ, bahan bakar harus
memakai tampang lintang yang sudah di-self-shield (bagian 2), atau self-shielding perlu dihitung sendiri.

## 2. Tampang lintang efektif pin cell (`pincell/`)

Data di folder ini diambil dari keluaran SRAC 2006 (PIJ), dikonversi ke format `MaterialLibrary`
MCMR, dan **dibaca MCMR tanpa perubahan kode mesin** (2D, hamburan isotropik, tanpa multiplisitas).

```python
import mcmr
lib = mcmr.MaterialLibrary.load("data/srac/pincell/R1_peaco/materials.xml")
world.run(N=20000, mode="group", group_materials=lib, ...)
```
Demo lengkap: `demo/SRAC pincell/srac_pincell.py`.

### Isi

| Folder | Sumber SRAC | Resonansi |
|---|---|---|
| `pincell/R1_peaco/` | run R1 (`srac_input/R1.ps1`) | PEACO (`IC5=2`) -- acuan |
| `pincell/R3_nr/`    | run R3 (`srac_input/R3.ps1`) | Bondarenko NR (`IC5=0`) |

Tiap folder: `materials.xml` (pustaka MCMR), `meta.json` (batas energi 107 grup, asal member, catatan konversi).

Pin cell UO2 (benchmark `Test.ps1`): sel persegi pitch 1,265 cm, batas cermin; bahan bakar r = 0,412 cm
(900 K), kelongsong r = 0,476 cm (600 K), moderator (600 K).

| Label MCMR | Material SRAC | Member MACROWRK | Isi |
|---|---|---|---|
| `U`  | UO2 (U-235 1,5122e-3; U-238 2,1477e-2; O-16 4,5945e-2 /barn-cm) | `FUELA01x` | tampang lintang efektif **sudah di-self-shield** SRAC |
| `Zr` | Zr alami (4,3107e-2) | `CLADA02x` | idem |
| `H`  | H2O (H terikat 4,4148e-2; O-16 2,2074e-2) | `MODEA03x` | idem |

Label (`U`, `Zr`, `H`) hanya nama material agar dikenali MCMR; seluruh angkanya dari SRAC.
Urutan grup: grup 0 = energi tertinggi (10 MeV), 107 grup = 62 cepat + 45 termal (cutoff 1,8554 eV).

### Keputusan konversi (karena mesin MCMR tidak diubah)

1. **Hamburan P0 tanpa koreksi transport (komponen `p=4`).** Versi SRAC yang dipakai PIJ (`p=2`, koreksi
   transport) tidak bisa dipakai: diagonal hamburannya negatif (air: 96 dari 107 grup), dan MCMR menolak nilai negatif.
   Akibatnya MCMR memakai hamburan isotropik tak terkoreksi, sedangkan PIJ memakai pendekatan transport.
2. **(n,2n) = hamburan 1-ke-1.** Matriks hamburan SRAC memuat produksi x2; di sini dipakai matriks reaksi
   (`S - M`). Neutron tambahan hilang: dari neraca fluks SRAC, kontribusinya **+0,0024 pada k** (k tanpa
   n,2n = 1,41620 vs 1,41859 untuk R1).
3. **Laju interaksi SRAC dijaga persis:** `sigma_s = Sigma_t - Sigma_a`, sehingga absorpsi implisit MCMR =
   `Sigma_a - Sigma_f` (tangkapan) sama dengan SRAC. Matriks hanya menentukan grup tujuan (baris dinormalkan).
4. **R3 grup 57 (6,48-8,32 eV, resonansi U-238 6,67 eV):** data NR tidak konsisten (Sigma_a hampir sama dengan Sigma_t
   sementara transfer ke bawah lebih besar dari sisa hamburan -> diagonal negatif). Baris itu dikoreksi
   (`--fix-negative scale`: entri negatif dinolkan, sisanya diskala; Sigma_t dan Sigma_a tetap). Tercatat di `meta.json`.
   R1 tidak punya koreksi apa pun.

### Verifikasi

```
python tools/srac/verify_conversion.py data/srac/pincell/R1_peaco --macrowrk <folder SRAC>/MACROWRK
```
Memuat XML dengan `MaterialLibrary.load` MCMR lalu membandingkan dengan MACROWRK: sigma_t, nu*sigma_f, chi,
tangkapan implisit cocok hingga ~1e-9; distribusi hamburan hingga ~4e-6 (residu float32 internal SRAC).

Regenerasi:
```
python tools/srac/convert_macrowrk.py --macrowrk <folder SRAC>/MACROWRK \
   --material U=FUELA01 --material Zr=CLADA02 --material H=MODEA03 --out data/srac/pincell/R1_peaco
```
(tambahkan `--fix-negative scale` untuk R3). Butuh `mcmr` terpasang agar XML ditulis oleh `MaterialLibrary.export`.

### Hasil acuan (k-inf pin cell)

| Pustaka | k PIJ (SRAC, CEL2) | k MCMR (demo, N=20000, 110 gen aktif, 2 seed) |
|---|---|---|
| R1 PEACO | 1,4186 | 1,4087 (1,40912; 1,40831; galat statistik ~0,0008 per run) |
| R3 NR    | 1,4298 | 1,4184 (1,41805; 1,41883) |

Selisih MCMR - PIJ: -0,0099 (R1) dan -0,0114 (R3). Efek penggantian PEACO -> NR: PIJ +0,0112, MCMR +0,0097.
Selisih ini **bukan** selisih pustaka (datanya identik); penyebab yang diketahui: (n,2n) 1-ke-1 (-0,0024, terukur),
hamburan isotropik tanpa koreksi transport, arah partikel 2D (PIJ: 3D), dan diskretisasi spasial PIJ
(flat-flux per anulus). Kontribusi masing-masing selain (n,2n) belum dipisahkan.
