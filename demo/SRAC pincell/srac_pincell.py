#!/usr/bin/env python3
"""
Pin cell UO2 (geometri dan data dari SRAC) di MCMR, mode multigrup 107 grup.

Pustaka : data/srac/pincell/<R1_peaco|R3_nr>/materials.xml  (hasil tools/srac/convert_macrowrk.py)
Geometri: sel persegi pitch 1,265 cm (setengah pitch 0,6325 = IGT=4 SRAC), batas reflektif;
          bahan bakar r = 0,412 cm ('U'), kelongsong r = 0,476 cm ('Zr'), sisanya moderator ('H').
          Label material hanya nama; datanya seluruhnya dari pustaka SRAC.

  python "demo/SRAC pincell/srac_pincell.py" --lib R1_peaco --N 20000 --gen 150 --skip 40
"""
import argparse
import os

import numpy as np
import mcmr

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
PITCH, R_FUEL, R_CLAD = 1.265, 0.412, 0.476


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lib", default="R1_peaco", help="subfolder di data/srac/pincell")
    ap.add_argument("--N", type=int, default=20000)
    ap.add_argument("--gen", type=int, default=150)
    ap.add_argument("--skip", type=int, default=40, help="generasi awal yang dibuang")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()

    lib = mcmr.MaterialLibrary.load(os.path.join(ROOT, "data", "srac", "pincell", a.lib, "materials.xml"))
    w = mcmr.World(x_world=PITCH, y_world=PITCH, x_grid=[], y_grid=[],
                   material_matrix=[["H"]], sources=[[0]],
                   bc_top="reflective", bc_bot="reflective", bc_left="reflective", bc_right="reflective")
    c = PITCH / 2
    w.add_circle(c, c, R_CLAD, "Zr", source=0)
    w.add_circle(c, c, R_FUEL, "U", source=1)       # lingkaran terakhir berada di atas

    sim = w.run(N=a.N, mode="group", group_materials=lib, n_gen=a.gen,
                max_save=0, resolution=1, k=1.0, seed=a.seed)
    k = np.array(sim.get_tally().k_estimate, float)[a.skip:]
    print(f"\n{a.lib}: k = {k.mean():.5f} +/- {k.std(ddof=1) / np.sqrt(len(k)):.5f}  "
          f"({len(k)} generasi aktif x {a.N} neutron; galat = std/sqrt(n), mengabaikan autokorelasi)")


if __name__ == "__main__":
    main()
