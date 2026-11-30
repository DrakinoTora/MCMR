#!/usr/bin/env python3
"""
Pin cell UO2 in MCMR using the converted SRAC PUBLIC library (data/srac/library): the materials
are defined as isotope mixtures with the same atom densities as the SRAC input (Test.ps1 / R1).

The public library is infinite dilution (no resonance self-shielding), so k is NOT expected to
equal SRAC PIJ; see data/srac/README.md.

  python "demo/SRAC pincell/srac_pincell_library.py" --N 20000 --gen 150 --skip 40
"""
import argparse
import os
import sys

import numpy as np
import mcmr

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "tools", "srac"))
from srac_library import load_srac  # noqa: E402

PITCH, R_FUEL, R_CLAD = 1.265, 0.412, 0.476


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--N", type=int, default=20000)
    ap.add_argument("--gen", type=int, default=150)
    ap.add_argument("--skip", type=int, default=40)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--o16-temp", type=float, default=600.0, help="O16 is shared by fuel and water")
    a = ap.parse_args()

    lib = load_srac(os.path.join(ROOT, "data", "srac", "library"), {
        "U235": 900, "U238": 900, "O16": a.o16_temp, "Zr": 600, "H1": (600, "H2O")})

    w = mcmr.World(x_world=PITCH, y_world=PITCH, x_grid=[], y_grid=[],
                   material_matrix=[["water"]], sources=[[0]],
                   bc_top="reflective", bc_bot="reflective", bc_left="reflective", bc_right="reflective")
    w.add_mixture("fuel", {"U235": 1.5122e-3, "U238": 2.1477e-2, "O16": 4.5945e-2})
    w.add_mixture("clad", {"Zr": 4.3107e-2})
    w.add_mixture("water", {"H1": 4.4148e-2, "O16": 2.2074e-2})
    c = PITCH / 2
    w.add_circle(c, c, R_CLAD, "clad", source=0)
    w.add_circle(c, c, R_FUEL, "fuel", source=1)

    sim = w.run(N=a.N, mode="group", group_materials=lib, n_gen=a.gen,
                max_save=0, resolution=1, k=1.0, seed=a.seed)
    k = np.array(sim.get_tally().k_estimate, float)[a.skip:]
    print(f"\nSRAC public library (infinite dilution): k = {k.mean():.5f} +/- "
          f"{k.std(ddof=1) / np.sqrt(len(k)):.5f}  ({len(k)} active generations x {a.N})")


if __name__ == "__main__":
    main()
