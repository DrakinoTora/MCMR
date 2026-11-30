#!/usr/bin/env python3
"""
verify_conversion.py -- cek bahwa pustaka MCMR hasil konversi memuat data yang sama dengan MACROWRK SRAC.

  python tools/srac/verify_conversion.py data/srac/pincell/R1_peaco --macrowrk <folder>/MACROWRK

Memuat materials.xml dengan mcmr.MaterialLibrary.load (validasi MCMR sendiri ikut berjalan), lalu
membandingkan: sigma_t, nu*sigma_f, chi_fission, tangkapan implisit (= Sigma_a - Sigma_f SRAC) dan
distribusi hamburan (sigma_s x baris ternormalisasi = matriks reaksi S - M).
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from macrowrk import read_macro  # noqa: E402


def rel(a, b):
    m = np.abs(b) > 1e-30
    return float(np.max(np.abs(a - b)[m] / np.abs(b)[m])) if m.any() else 0.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("libdir")
    ap.add_argument("--macrowrk", required=True)
    ap.add_argument("--tol", type=float, default=2e-7, help="toleransi relatif (default 2e-7)")
    ap.add_argument("--tol-dist", type=float, default=2e-5,
                    help="toleransi distribusi hamburan (residu neraca float32 SRAC sendiri ~5e-6)")
    a = ap.parse_args()

    import mcmr
    lib = mcmr.MaterialLibrary.load(os.path.join(a.libdir, "materials.xml"))
    meta = json.load(open(os.path.join(a.libdir, "meta.json")))
    ng = meta["n_groups"]
    print(f"{a.libdir}: {len(lib.materials)} material, {lib.n_groups} grup")
    ok_all = True
    for label, info in meta["materials"].items():
        gm = lib[label]
        pre = info["prefix"]
        p4 = read_macro(os.path.join(a.macrowrk, pre + "4"), ng)
        mp = os.path.join(a.macrowrk, pre + "M")
        n2n = read_macro(mp, ng)["S"] if os.path.exists(mp) else np.zeros((ng, ng))
        S_rx = p4["S"] - n2n
        st, ss, sf, nu = (np.array(x) for x in (gm.sigma_t, gm.sigma_s, gm.sigma_f, gm.nu))
        res = {
            "sigma_t": rel(st, p4["sigt"]),
            "nu*sigma_f": rel(nu * sf, p4["nusigf"]),
            "tangkapan implisit": float(np.max(np.abs((st - ss - sf) - (p4["siga"] - p4["sigf"])) / st)),
        }
        if gm.chi_fission is not None:
            c = np.array(gm.chi_fission)
            res["chi_fission"] = rel(c / c.sum(), p4["chi"] / p4["chi"].sum())
        C = np.array(gm.chi_scatter)
        rows = C.sum(axis=1, keepdims=True)
        D = ss[:, None] * np.divide(C, rows, out=np.zeros_like(C), where=rows > 0)
        scale = np.abs(S_rx).max(axis=1)
        resc = [r["group"] - 1 for r in info.get("negative_rows_rescaled", [])]
        keep = np.array([g for g in range(ng) if g not in resc and scale[g] > 0], int)
        res["distribusi hamburan"] = float(np.max(np.abs(D[keep] - S_rx[keep]).max(axis=1) / scale[keep]))
        bad = {k: v for k, v in res.items() if v > (a.tol_dist if k == "distribusi hamburan" else a.tol)}
        ok_all &= not bad
        print(f"  {label:3s} <- {pre}:  " + "  ".join(f"{k}={v:.1e}" for k, v in res.items())
              + ("   [OK]" if not bad else f"   [GAGAL: {list(bad)}]")
              + (f"   (baris dikecualikan, dikoreksi: {[g + 1 for g in resc]})" if resc else ""))
    sys.exit(0 if ok_all else 1)


if __name__ == "__main__":
    main()
