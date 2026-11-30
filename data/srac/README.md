# Pustaka tampang lintang SRAC untuk MCMR

Seluruh pustaka publik SRAC 2006 (`SRACLIB-EDF70`, ENDF/B-VII.0): data tetap yang dibaca SRAC pada
setiap run, diekstrak untuk MCMR (mode multigrup, 107 grup). Tidak ada data hasil run SRAC di sini.

**Data ini tidak disimpan di git** (sekitar 220 MB). Setiap komputer memasangnya sekali dengan satu
perintah, sebelum `pip install .`.

## Memasang data (setelah clone)

```bash
git clone https://github.com/DrakinoTora/MCMR.git
cd MCMR
python3 tools/srac/setup_srac_library.py      # unduh 66 MB + bangun file MCMR (~15 detik)
pip install .                                 # paket MCMR, ikut membawa pustaka
```

Yang dilakukan `setup_srac_library.py`:

1. mengunduh `srac_raw.zip` (66 MB) dari tautan yang tercatat di `data/srac/srac_library.lock`;
2. mencocokkan sha256 file dan sidik isi setiap member SRAC dengan lock -- jadi semua komputer
   memakai pustaka yang persis sama;
3. menyimpan arsip ke `data/srac/library/raw/`, lalu membangun `data/srac/library/mcmr/` darinya.

Hanya butuh Python 3 dan numpy (MCMR belum perlu terpasang).

Cara lain:

| Situasi | Perintah |
|---|---|
| Unduhan otomatis gagal (jaringan, halaman peringatan Google Drive) | unduh `srac_raw.zip` lewat browser dari tautan di lock, lalu `python3 tools/srac/setup_srac_library.py --raw-zip ~/Downloads/srac_raw.zip` |
| SRAC terpasang di komputer ini | `python3 tools/srac/setup_srac_library.py --pds ~/SRACW/SRACLIB-EDF70/pds` (lokasi standar dan env `SRACLIB_PDS` dideteksi otomatis) |
| Cek keadaan pustaka | `python3 tools/srac/setup_srac_library.py --check` |
| Pasang ulang | `python3 tools/srac/setup_srac_library.py --force` |

Jika `pip install .` dijalankan sebelum data dipasang, build berhenti dengan pesan yang menyuruh
menjalankan setup. MCMR tanpa pustaka SRAC: `pip install . -C cmake.define.MCMR_INSTALL_SRAC=OFF`.

## Isi folder (setelah setup)

```
data/srac/
├── README.md                  (git)
├── srac_library.lock          (git)  sidik isi pustaka + tautan unduhan + sha256 arsip
└── library/                   (diabaikan git)
    ├── index.json             daftar nuklida, ID SRAC, suhu tabulasi, file, data lain yang tersedia
    ├── mcmr/<nuklida>/T<suhu>K.xml   format MaterialLibrary MCMR, 107 grup, barn   (156 MB)
    └── raw/pfast.npz, pthml.npz, pmcrs.npz   ketiga PDS SRAC, lossless          (63 MB)
```

`pip install .` memasang `index.json` dan `mcmr/` ke dalam paket; `raw/` tetap di repo.

### `mcmr/`: data untuk MCMR

434 entri (atom bebas, keadaan terikat, metastabil), 3.149 file: satu file per suhu yang ditabulasi
SRAC untuk nuklida itu (tanpa interpolasi). Tiap file adalah pustaka MCMR biasa:

```python
lib = mcmr.MaterialLibrary.load("data/srac/library/mcmr/U235/T0600.00K.xml")
```

| Grid suhu PTHERMAL | Entri |
|---|---|
| 293,15; 400; 500; 600; 700; 800; 1000; 1200; 1600; 2100 K | 280 |
| 293,15 K saja (sebagian besar produk fisi) | 128 |
| grid lain (keadaan terikat, mis. H dalam H2O: 293,6-800 K) | 26 |

Nama: `U235`, `Pu239`, ...; unsur alami dengan simbol (`Zr`, `Fe`); D = `H2`, T = `H3`. Varian di nama
folder: `H1_H2O`, `H1_polyethylene`, `H1_benzene`, `H1_ZrH`, `H2_D2O`, `Be9_Be-metal`, `Be9_BeO`,
`C12_graphite`, `O16_BeO`, `O16_UO2`, `U238_UO2`, `Zr90_ZrH` ... `Zr96_ZrH`, metastabil `Am242_m`,
`Am244_m`, `Pm148_m`, `Te127_m`, `Te129_m`, `Ag110_m`, `Co58_m`.

Isi tiap isotop (107 grup = PFAST 1-62 + PTHERMAL 4-48, batas 1,8554 eV; grup 0 = energi tertinggi):
- pengenceran tak hingga: **f-table self-shielding tidak diterapkan**;
- `sigma_t` = total; `sigma_s` = total - tangkapan - fisi (absorpsi implisit MCMR = tangkapan);
- `chi_scatter` = P0 elastik + inelastik + (n,2n)/2 (baris = grup sebelum hamburan; (n,2n) sebagai
  hamburan 1-ke-1 karena MCMR tanpa multiplisitas); grup termal memakai matriks P0 PTHERMAL;
- `nu`, `chi_fission`: PFAST di grup cepat, PTHERMAL (member Z) di grup termal.

Tidak dibuat file MCMR (tetap ada di `raw/`): C dalam benzena (SRAC tidak punya matriks termalnya),
dan dua produk fisi semu rantai burnup (XZ50, XZ99).

> `mcmr.SracLibrary` masih membaca tata letak lama (per suhu) dan belum diperbarui untuk tata letak
> ini; sementara itu, baca file `mcmr/` dengan `MaterialLibrary.load` seperti di atas.

### `raw/`: seluruh data SRAC

Semua 3.185 member ketiga PDS, kata demi kata (identik byte-per-byte dengan file asli). Dibaca dengan
`tools/srac/srac_pds.py`, tanpa instalasi SRAC:

```python
import sys; sys.path.insert(0, "tools/srac")
from srac_pds import PDS, fast_ftable, thermal_xs, mcross_nuclide
pf = PDS("data/srac/library/raw/pfast.npz")
```

| Data | Fungsi | Jumlah |
|---|---|---|
| Tampang lintang cepat 74 grup, matriks inelastik/(n,2n)/P0/P1 | `fast_xs` | 418 |
| f-table Bondarenko cepat (sigma0 x suhu x grup) | `fast_ftable` | 414 |
| Matriks elastik P2-P5 cepat | `fast_legendre` | 8 |
| Data neutron tunda (6 kelompok) | `delayed` | 25 |
| Parameter resonansi teresolusi (U-238, Th-232, Pu-238, Pu-240) | `resonance` | 4 |
| Data termal 48 grup per suhu: P0 (K), P1-P5 | `thermal_xs(pt, id, "K"/"P"/...)` | 437 / 434 |
| nu termal; f-table termal tangkapan/fisi | `thermal_nu`, `thermal_ftable` | 58; 91 / 31 |
| Tampang lintang titik-demi-titik PMCROSS (1e-5-1004 eV, 293 K) | `mcross_nuclide` | 93 |
| Struktur grup, spektrum bobot, sumber fisi semu | `fastlib`, `thermal_lib`, `fissyild` | - |

Member R (parameter resonansi) berisi 8 kata, manual menyebut 6; dua kata yang tidak terdokumentasi
disimpan sebagai `unknown`.

## Verifikasi

- Arsip `raw/` identik byte-per-byte dengan file PDS asli; semua file MCMR dibangun dari arsip itu,
  dan hasilnya identik di setiap komputer (dicek lewat `srac_library.lock`).
- Semua 3.149 file lolos validasi `mcmr.MaterialLibrary.load`.
- Terhadap keluaran SRAC (pin cell UO2): Sigma_t dan Sigma_a air (600 K) dan Zr di grup termal cocok
  hingga ~1e-7; transfer hamburan dari grup cepat ke termal cocok hingga 0,1-1%.
- Neraca baris matriks vs `sigma_s`: median 5e-6; beberapa nuklida (As74 2%, beberapa metastabil) memang
  tidak konsisten di data SRAC; laju reaksinya tetap persis karena `sigma_s` diambil dari total.

**Penting:** tanpa self-shielding resonansi, k-inf pin cell UO2 dengan pustaka ini sekitar 0,95, sedangkan
SRAC PIJ 1,42. Selisihnya hampir seluruhnya dari resonansi bahan bakar (tangkapan U-238 pada 6,67 eV
sekitar 20x nilai SRAC yang sudah di-self-shield). Data untuk menghitung self-shielding (f-table,
PMCROSS) tersedia di `raw/`.

## Untuk pengelola: memperbarui arsip atau tautan

Di komputer yang sudah memasang pustaka:

```bash
python3 tools/srac/setup_srac_library.py --pack          # -> srac_raw.zip (diabaikan git)
# unggah srac_raw.zip ke Google Drive; bagikan FILE-nya: "Siapa saja yang memiliki link" -> Pelihat
python3 tools/srac/setup_srac_library.py --write-lock \
        --url "https://drive.google.com/file/d/<ID>/view?usp=sharing" --zip srac_raw.zip
git add data/srac/srac_library.lock && git commit -m "Perbarui tautan pustaka SRAC" && git push
```

Gunakan tautan **file**, bukan tautan folder: folder Google Drive tidak bisa diunduh oleh skrip.
Arsip dari komputer mana pun diterima selama isinya sama (sidik isi tidak bergantung pada file zip).
Membangun ulang dari instalasi SRAC: `python3 tools/srac/extract_srac_public.py --pds <SRACLIB-EDF70>/pds --out data/srac/library`.

Lisensi: SRAC dan pustakanya didistribusikan JAEA dengan ketentuan sendiri, sedangkan repo MCMR publik;
periksa ketentuan itu sebelum membagikan `srac_raw.zip` secara publik.
