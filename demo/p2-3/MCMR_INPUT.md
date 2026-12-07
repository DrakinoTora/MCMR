# VERA Problem 2A untuk MCMR: data, material, geometri, keluaran pembanding

Semua data berasal dari Run A SRAC (`work/A`, self-shielding PEACO pada 565 K) dan
disusun persis seperti model PIJ Run B (`work/B`). Struktur energinya 107 grup:
62 grup cepat (10 MeV – 1,8554 eV) dan 45 grup termal. Indeks grup 0 adalah energi tertinggi.

## 1. Berkas yang dikirim

| Berkas | Isi |
|---|---|
| `vera2a_isotopes.xml` | 54 isotop (`<isotope>`, mikroskopik, barn), dibaca dengan `MaterialLibrary.load()` |
| `vera2a_isotopes_mixtures.json` | 10 mixture: nama → {isotop: densitas atom}, dalam atom/(barn·cm) |
| `vera2a_isotopes_report.json` | asal data tiap isotop dan koreksi pembulatan |
| `MCMR_INPUT.md` | dokumen ini (geometri dan peta kelas) |
| `work/B/summary.json`, `work/B/pin_fission.csv` | hasil referensi PIJ, kernel planar |
| `work/B_bickley/…` | hasil PIJ, kernel Bickley 3D (pembanding efek arah) |

Contoh pemakaian:

```python
lib = MaterialLibrary.load("vera2a_isotopes.xml")
mix = json.load(open("vera2a_isotopes_mixtures.json"))["mixtures"]
for name, comp in mix.items():
    world.add_mixture(name, comp)      # tanpa T dan bound: datanya sudah pada 565 K, H1 sudah terikat (H2O)
world.run(..., mode="group", group_materials=lib)
```

## 2. Nama isotop (nomor massa semu)

Satu nama isotop di MCMR hanya memegang satu set data. Karena itu, isotop yang
shielding-nya berbeda antar material diberi nomor massa semu:

| Nama | Isotop sebenarnya | Dipakai di |
|---|---|---|
| `U1c4`, `U1c5`, `U1c6`, `U1c8` | U234, U235, U236, U238 bahan bakar kelas c = 1..7 (contoh kelas 1: U114 U115 U116 U118) | FUELc |
| `O116` | O16 di UO2 | FUEL1–7 (shielding O16 sama untuk ketujuh kelas) |
| `O16` | O16 di air | MOD |
| nama asli | He4; Cr50/52/53/54; Fe54/56/57/58; Zr90/91/92/94/96; Sn (alam); Hf174/176/177/178/179/180; H1 (terikat H2O); B10, B11 | GAP, ZRY4, MOD |

## 3. Konvensi data (sama dengan `tools/srac/srac_to_mcmr.py`)

- `sigma_t` adalah total. `sigma_s` = elastik + inelastik (tanpa (n,2n)) = jumlah baris `chi_scatter`.
- `sigma_n2n` adalah tampang lintang **reaksi**. `chi_n2n` adalah matriks produksi (baris = grup sebelum).
- Absorpsi implisit: σt − σs − σf − σn2n = capture.
- Up-scatter termal ke atas batas 1,8554 eV masuk ke grup indeks 61 (g62), sama seperti di SRAC.
- Sumber shielding:
  - U: MICREF per kelas (PEACO + tabel-f).
  - Nuklida lain: tabel-f (BMIC) di grup cepat, serta capture termal Hf-177.
  - Hamburan termal U-235 tidak ter-shielding (sama dengan SRAC).
- Penjumlahan Σᵢ Nᵢσᵢ mereproduksi Σ makroskopik SRAC sampai ≤ 3×10⁻⁶
  (lihat `verify_isotopes.py`). Ada **satu perbedaan yang disengaja**: di g38–62
  (rentang PEACO) PEACO menghitung ulang removal elastik makroskopik. Akibatnya
  pembagian "tetap di grup / turun grup" berbeda 1–4 % dari Σt, sementara jumlah barisnya
  sama. Efeknya pada k∞ bahan bakar saja sekitar +2 pcm, dan secara total (bersama χ per isotop) +5 pcm.

## 4. Geometri (2D, satuan cm)

Assembly 17×17 tak hingga: kotak **21,50 × 21,50**, dengan **keempat sisi reflektif** (cermin).
Model PIJ menghitung satu kuadran (0 ≤ x, y ≤ 10,75) dengan cermin di keempat sisi. Model ini
setara dengan assembly penuh bersisi reflektif. MCMR boleh memakai assembly penuh atau kuadran.

- Pusat pin (assembly penuh, titik asal di pusat assembly): x = (kolom − 9) × 1,26,
  y = (9 − baris) × 1,26, dengan baris/kolom 1..17 dan baris 1 di atas.
- Celah antar-assembly 0,04 cm (setengah dari 0,08) berisi air dan menyatu dengan sel tepi.
  Di luar lingkaran, seluruh kotak diisi `MOD`.

| Batang | Jari-jari (cm), dari dalam ke luar | Material |
|---|---|---|
| Pin bahan bakar | 0,4096 / 0,418 / 0,475 | FUELc / GAP / ZRY4 |
| Guide tube (GT, 24 buah) | 0,561 / 0,602 | MOD / ZRY4 |
| Instrument tube (IT, pusat) | 0,559 / 0,605 | MOD / ZRY4 |

Di sekeliling semua batang ada `MOD`.

### Peta kelas bahan bakar (FUELc) dan tabung, baris 1 di atas

Kelas ditentukan oleh lingkungan pin: berapa tabung yang bersebelahan sisi, berapa yang
berseberangan diagonal, dan apakah pin berada di tepi assembly. Pin dengan lingkungan sama
diberi satu material. Jumlah: F1 20, F2 76, F3 4, F4 84, F5 16, F6 60, F7 4 (total 264); GT 24; IT 1.

```
 F7  F6  F6  F6  F6  F6  F6  F6  F6  F6  F6  F6  F6  F6  F6  F6  F7
 F6  F1  F1  F1  F2  F4  F2  F2  F4  F2  F2  F4  F2  F1  F1  F1  F6
 F6  F1  F2  F4  F5  GT  F4  F4  GT  F4  F4  GT  F5  F4  F2  F1  F6
 F6  F1  F4  GT  F5  F4  F2  F2  F4  F2  F2  F4  F5  GT  F4  F1  F6
 F6  F2  F5  F5  F3  F4  F2  F2  F4  F2  F2  F4  F3  F5  F5  F2  F6
 F6  F4  GT  F4  F4  GT  F4  F4  GT  F4  F4  GT  F4  F4  GT  F4  F6
 F6  F2  F4  F2  F2  F4  F2  F2  F4  F2  F2  F4  F2  F2  F4  F2  F6
 F6  F2  F4  F2  F2  F4  F2  F2  F4  F2  F2  F4  F2  F2  F4  F2  F6
 F6  F4  GT  F4  F4  GT  F4  F4  IT  F4  F4  GT  F4  F4  GT  F4  F6
 F6  F2  F4  F2  F2  F4  F2  F2  F4  F2  F2  F4  F2  F2  F4  F2  F6
 F6  F2  F4  F2  F2  F4  F2  F2  F4  F2  F2  F4  F2  F2  F4  F2  F6
 F6  F4  GT  F4  F4  GT  F4  F4  GT  F4  F4  GT  F4  F4  GT  F4  F6
 F6  F2  F5  F5  F3  F4  F2  F2  F4  F2  F2  F4  F3  F5  F5  F2  F6
 F6  F1  F4  GT  F5  F4  F2  F2  F4  F2  F2  F4  F5  GT  F4  F1  F6
 F6  F1  F2  F4  F5  GT  F4  F4  GT  F4  F4  GT  F5  F4  F2  F1  F6
 F6  F1  F1  F1  F2  F4  F2  F2  F4  F2  F2  F4  F2  F1  F1  F1  F6
 F7  F6  F6  F6  F6  F6  F6  F6  F6  F6  F6  F6  F6  F6  F6  F6  F7
```

## 5. Simulasi MCMR (disepakati)

Gunakan 100.000 neutron per generasi, 200 generasi inaktif, dan 500 generasi aktif. Arah neutron planar.

## 6. Keluaran pembanding (format sama dengan PIJ)

- **k∞** ± σ.
- **Laju fisi per pin**, dalam satuan **fisi per neutron sumber** untuk satu generasi seluruh assembly:
  jumlah fisi di pellet pin itu (tinggi 1 cm, pellet penuh) dibagi jumlah neutron sumber dalam generasi tersebut.
  Jumlah di 264 pin = k/ν̄. PIJ planar memberi 0,48079.
- CSV `baris,kolom,laju_fisi,laju_fisi_relatif,sigma` dengan baris/kolom 1..17 (baris 1 di atas)
  dan `laju_fisi_relatif` = pin / rata-rata 264 pin.
- Dari CSV itu dihitung laju fisi rata-rata dan laju fisi maksimum (nilai dan posisinya).

Referensi PIJ:

| | Planar (utama) | Bickley 3D |
|---|---|---|
| k∞ | 1,18255 | 1,17908 |
| laju fisi rata-rata per pin | 1,8212×10⁻³ | – |
| maks / rata-rata | 1,0389 (baris 4, kolom 5 dan posisi simetrinya) | 1,0468 |
| min / rata-rata | 0,9467 | 0,9428 |
