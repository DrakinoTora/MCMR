#!/usr/bin/env python3
"""
convert_macrowrk.py -- ubah tampang lintang makroskopik SRAC (MACROWRK, 107 grup) menjadi
pustaka grup MCMR (XML MaterialLibrary) yang langsung bisa dibaca MCMR TANPA mengubah mesinnya.

Contoh:
  python tools/srac/convert_macrowrk.py --macrowrk <folder>/MACROWRK \
      --material U=FUELA01 --material Zr=CLADA02 --material H=MODEA03 \
      --out data/srac/pincell/R1_peaco --note "SRAC PIJ+PEACO, pin cell UO2"

  --material LABEL=PREFIX : LABEL = nama material di MCMR (harus simbol/nama unsur, mis. U, Zr, H),
                            PREFIX = 7 karakter pertama member MACROWRK (mmmm + e + b + f).

Keputusan konversi (mesin MCMR: hamburan isotropik 2D, tanpa multiplisitas):
  * Hamburan memakai komponen p=4 (P0 TANPA koreksi transport). Versi p=2 (koreksi transport SRAC)
    tidak bisa dipakai: diagonalnya negatif (air: 96 dari 107 grup) dan MCMR menolak nilai negatif.
  * (n,2n): matriks hamburan SRAC sudah memuat produksi x2. Di sini dipakai matriks reaksi
    (S - M), yaitu (n,2n) diperlakukan sebagai hamburan 1-ke-1. Neutron tambahan hilang
    (k lebih rendah sekitar 0,0024 pada pin cell UO2 -- lihat README).
  * sigma_s = jumlah baris matriks reaksi; absorpsi implisit MCMR = Sigma_a(SRAC) - Sigma_f = tangkapan.
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from macrowrk import read_cont, read_macro  # noqa: E402


def r9(a):
    """Bulatkan ke 9 angka signifikan (cukup untuk float32 SRAC) agar XML ringkas."""
    return np.array([float(f"{v:.9g}") for v in np.ravel(a)]).reshape(np.shape(a))


def convert_material(macro_dir, prefix, ng, fix_negative="error"):
    p4 = read_macro(os.path.join(macro_dir, prefix + "4"), ng)
    mpath = os.path.join(macro_dir, prefix + "M")
    n2n = read_macro(mpath, ng)["S"] if os.path.exists(mpath) else np.zeros((ng, ng))

    S_rx = p4["S"] - n2n                    # matriks hamburan "reaksi" (satu neutron keluar)
    tol = 1e-9 * max(S_rx.max(), 1e-30)
    fixed_rows = []
    for g in np.where((S_rx < -tol).any(axis=1))[0]:
        if fix_negative == "error":
            raise ValueError(
                f"{prefix}: grup {g + 1} memuat hamburan negatif ({S_rx[g].min():.3e}); "
                "ini terjadi pada data NR (f-table). Pakai --fix-negative scale untuk menanganinya.")
        target = max(p4["sigt"][g] - p4["siga"][g], 0.0)   # sigma_s = Sigma_t - Sigma_a (neraca SRAC), dijaga
        pos = np.clip(S_rx[g], 0.0, None)
        factor = target / pos.sum() if pos.sum() > 0 else 0.0
        S_rx[g] = pos * factor
        fixed_rows.append(dict(group=int(g + 1), min_entry=float(pos.sum() and S_rx[g].min()), scale_factor=float(factor)))
    S_rx = np.clip(S_rx, 0.0, None)

    sigma_t = p4["sigt"].copy()
    sigma_f = p4["sigf"].copy()
    # Laju hamburan = Sigma_t - Sigma_a (SRAC), sehingga absorpsi implisit MCMR = Sigma_a - Sigma_f
    # (tangkapan) tepat sama dengan SRAC. Matriks S_rx hanya menentukan GRUP TUJUAN (baris dinormalkan).
    sigma_s = np.clip(sigma_t - p4["siga"], 0.0, None)
    balance_resid = float(np.max(np.abs(S_rx.sum(axis=1) - sigma_s) / sigma_t))   # residu float32 internal SRAC
    over = sigma_s + sigma_f - sigma_t
    fix = over > 0
    max_fix = float(np.max(over[fix] / sigma_t[fix])) if fix.any() else 0.0
    sigma_s = np.where(fix, sigma_t - sigma_f, sigma_s)
    for g in np.where((sigma_s > 0) & (S_rx.sum(axis=1) <= 0))[0]:
        raise ValueError(f"{prefix}: grup {g + 1} punya sigma_s>0 tetapi baris hamburan kosong")
    nu = np.divide(p4["nusigf"], sigma_f, out=np.zeros(ng), where=sigma_f > 0)
    chi = p4["chi"] if p4["chi"].sum() > 0 else None

    n2n_rs = n2n.sum(axis=1)
    return dict(
        sigma_t=r9(sigma_t), sigma_s=r9(sigma_s), sigma_f=r9(sigma_f), nu=r9(nu),
        chi_fission=None if chi is None else r9(chi), chi_scatter=r9(S_rx),
        info=dict(
            prefix=prefix,
            fissile=bool(sigma_f.max() > 0),
            n2n_groups=int((n2n_rs > 0).sum()),
            n2n_over_total_scatter=float(n2n_rs.sum() / max(S_rx.sum(), 1e-30)),
            sigma_s_adjusted_groups=int(fix.sum()),
            sigma_s_adjust_max_rel=max_fix,
            srac_balance_residual_rel=balance_resid,
            p4_negative_entries=int((p4["S"] < 0).sum()),
            negative_rows_rescaled=fixed_rows,
        ),
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--macrowrk", required=True, help="folder MACROWRK hasil SRAC")
    ap.add_argument("--material", action="append", required=True, metavar="LABEL=PREFIX")
    ap.add_argument("--out", required=True, help="folder keluaran (materials.xml + meta.json)")
    ap.add_argument("--cont", default="CONTA002", help="member batas energi (default CONTA002)")
    ap.add_argument("--fix-negative", choices=["error", "scale"], default="error",
                    help="baris hamburan bernilai negatif: error (default) atau scale = nolkan entri negatif "
                         "dan skala sisanya sehingga Sigma_t dan Sigma_a SRAC tetap")
    ap.add_argument("--note", default="", help="catatan asal-usul untuk meta.json")
    a = ap.parse_args()

    try:
        import mcmr
    except ImportError:
        sys.exit("mcmr belum terpasang (pip install .). Diperlukan agar XML ditulis oleh MaterialLibrary.export.")

    cont = read_cont(os.path.join(a.macrowrk, a.cont))
    ng = cont["ng"]
    lib = mcmr.MaterialLibrary()
    infos = {}
    for spec in a.material:
        label, _, prefix = spec.partition("=")
        if len(prefix) != 7:
            sys.exit(f"--material {spec}: PREFIX harus 7 karakter (mis. FUELA01)")
        m = convert_material(a.macrowrk, prefix, ng, a.fix_negative)
        lib.add_material(
            label, m["sigma_t"].tolist(), m["sigma_s"].tolist(), m["sigma_f"].tolist(), m["nu"].tolist(),
            None if m["chi_fission"] is None else m["chi_fission"].tolist(),
            m["chi_scatter"].tolist(),
        )
        infos[label] = m["info"]

    os.makedirs(a.out, exist_ok=True)
    xml = os.path.join(a.out, "materials.xml")
    lib.export(xml)
    meta = dict(
        source="SRAC 2006 / PIJ, MACROWRK komponen p=4 (P0 tanpa koreksi transport)",
        note=a.note, n_groups=ng,
        group_order="grup 0 = energi tertinggi (10 MeV); baris chi_scatter = grup sebelum hamburan",
        group_energy_bounds_eV=cont["E"].tolist(),
        n2n_treatment="matriks reaksi (S - M): (n,2n) sebagai hamburan 1-ke-1 (tanpa multiplisitas)",
        materials=infos,
    )
    with open(os.path.join(a.out, "meta.json"), "w") as f:
        json.dump(meta, f, indent=1)
    print(f"tertulis: {xml}  ({ng} grup, {len(infos)} material)")
    for k, v in infos.items():
        print(f"  {k:3s} <- {v['prefix']}: n2n di {v['n2n_groups']} grup "
              f"({100 * v['n2n_over_total_scatter']:.3f}% hamburan), penyesuaian sigma_s: "
              f"{v['sigma_s_adjusted_groups']} grup (maks {v['sigma_s_adjust_max_rel']:.1e})"
              + (f", baris dikoreksi: {[r['group'] for r in v['negative_rows_rescaled']]}" if v['negative_rows_rescaled'] else ""))


if __name__ == "__main__":
    main()
