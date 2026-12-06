#!/usr/bin/env python3
"""
extract_srac_public.py -- extract the WHOLE SRAC 2006 public library (the fixed data that SRAC reads
on every run) into the MCMR repository.

    python tools/srac/extract_srac_public.py --pds C:/SRACW/SRACLIB-EDF70/pds --out data/srac/library
    python tools/srac/extract_srac_public.py --from-raw --out data/srac/library   # rebuild mcmr/ only

Usually called through setup_srac_library.py, which also handles a fresh clone.

Writes
  raw/pfast.npz, raw/pthml.npz, raw/pmcrs.npz
      Every member of the three PDS files, word for word (int32 view of the 4-byte words; the float32
      view is the same bytes). Lossless: checked against the original files. Read with srac_pds.PDS.
  mcmr/<nuclide>/T<temperature>K.xml
      MCMR multigroup isotope (107 groups, barn) for every nuclide and chemical state, at every
      temperature tabulated in PTHERMAL for it -- tabulated data only, no interpolation.
      Each file loads with mcmr.MaterialLibrary.load().
  index.json
      Names, SRAC ids, tabulated temperatures, file paths, what other data exists per nuclide
      (f-tables, P1-P5, delayed neutrons, resonance parameters, PMCROSS), group boundaries.
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from srac_pds import (PDS, fastlib, fast_control, thermal_control, thermal_lib,  # noqa: E402
                      words_from_bytes, mcross_control)
from srac_to_mcmr import NG, NGF, JT0, PSEUDO, build_isotope, entry_key, t_label, write_xml  # noqa: E402


def archive(src, dst):
    """All member files of one PDS -> npz {member: int32 words}; verify byte-exact round trip."""
    data = {}
    for m in sorted(os.listdir(src)):
        raw = open(os.path.join(src, m), "rb").read()
        iw, _ = words_from_bytes(raw, m)
        data[m] = iw
    np.savez_compressed(dst, **data)
    back = np.load(dst)
    for m, iw in data.items():
        w = back[m]
        rec = np.concatenate([[4 * (len(w) + 1), len(w)], w, [4 * (len(w) + 1)]]).astype("<i4").tobytes()
        if rec != open(os.path.join(src, m), "rb").read():
            raise RuntimeError(f"archive not lossless for member {m}")
    return len(data)


def archive_all(pds, out):
    """Step 1: PDS folders -> raw/<pds>.npz (lossless, verified)."""
    raw_dir = os.path.join(out, "raw")
    os.makedirs(raw_dir, exist_ok=True)
    counts = {}
    for p in ("pfast", "pthml", "pmcrs"):
        counts[p] = archive(os.path.join(pds, p), os.path.join(raw_dir, f"{p}.npz"))
        print(f"raw/{p}.npz: {counts[p]} members, byte-exact")
    return counts


def build_mcmr(out):
    """Step 2: raw/*.npz -> mcmr/<nuclide>/T<temperature>K.xml + index.json (reads the archives only)."""
    raw_dir, xml_dir = os.path.join(out, "raw"), os.path.join(out, "mcmr")
    os.makedirs(xml_dir, exist_ok=True)
    pf, pt, pm = (PDS(os.path.join(raw_dir, f"{p}.npz")) for p in ("pfast", "pthml", "pmcrs"))
    counts = {p: len(x.members()) for p, x in (("pfast", pf), ("pthml", pt), ("pmcrs", pm))}
    fl, th = fastlib(pf), thermal_lib(pt, "1")
    if not np.allclose(fl["E"][NGF - 3:75], th["E"][0:16], rtol=1e-6):
        sys.exit("fast/thermal overlap boundaries differ -- unexpected library")
    bounds = np.concatenate([fl["E"][:NGF + 1], th["E"][JT0 + 1:]])

    pm_ids = {m[1:4] for m in pm.members() if m[0] == "C" and m.endswith("0000")}
    idx = dict(
        format_version=3,
        source="SRAC 2006 public library SRACLIB-EDF70 (ENDF/B-VII.0): PFAST, PTHERMAL, PMCROSS",
        raw_members=counts,
        mcmr=dict(n_groups=NG, group_energy_bounds_eV=[float(x) for x in bounds],
                  structure="PFAST 1-62 + PTHERMAL 4-48 (cutoff 1.8554 eV); group 0 = highest energy",
                  contents="infinite dilution (no self-shielding); fast groups at 293 K; thermal at the "
                           "tabulated temperature; (n,2n) as its own reaction (sigma_n2n, chi_n2n); "
                           "sigma_s = total-capture-fission-n2n (elastic + inelastic)"),
        pmcross=mcross_control(pm),
        nuclides={}, skipped={})

    ids = sorted(m[1:5] for m in pt.members() if m[0] == "C" and m.endswith("000"))
    n_files = 0
    for zzmc in ids:
        zzm = zzmc[:3]
        fc = fast_control(pf, zzm)
        name, variant, key = entry_key(zzmc, fc["AMASS"])
        if name is None:
            idx["skipped"][zzmc] = PSEUDO[zzm] + " (no MCMR isotope name); kept in raw/"
            continue
        tc = thermal_control(pt, zzmc)
        temps = [float(T) for T in tc["TEMP"][:tc["NTEMPT"]]]
        os.makedirs(os.path.join(xml_dir, key), exist_ok=True)
        files, resid, has_n2n = {}, {}, False
        try:
            for it, T in enumerate(temps):
                d = build_isotope(pf, pt, zzmc, it)
                rel = f"mcmr/{key}/{t_label(T)}.xml"
                write_xml(os.path.join(out, rel), name, d)
                files[f"{T:.2f}"] = rel
                resid[f"{T:.2f}"] = d["info"]["balance_residual"]
                has_n2n = d["sigma_n2n"] is not None
                n_files += 1
        except ValueError as e:
            idx["skipped"][zzmc] = f"{e}; kept in raw/"
            os.rmdir(os.path.join(xml_dir, key)) if not os.listdir(os.path.join(xml_dir, key)) else None
            continue
        pn = [l for l, L in zip(range(1, 6), "PQSTU") if pt.has(f"{L}{zzmc}000")]
        idx["nuclides"][key] = dict(
            name=name, variant=variant, srac_fast=zzm, srac_thermal=zzmc, amass=fc["AMASS"],
            fissile=bool(fc["IFISS"]), n2n=has_n2n, temperatures_K=temps, files=files, balance_residual=resid,
            fast_ftable=bool(fc["IFS"]),
            fast_ftable_T=[float(x) for x in fc["TEMP"][:fc["NTEMPF"]]] if fc["IFS"] else [],
            thermal_ftable=[r for r in "CF" if pt.has(f"F{zzmc}00{r}")],
            thermal_legendre=pn,
            fast_legendre_P2_P5=[l for l, L in zip(range(2, 6), "QSTU") if pf.has(f"{L}{zzm}0000")],
            delayed=pf.has(f"Y{zzm}0000"), resonance_parameters=pf.has(f"R{zzm}0000"),
            pmcross=zzm in pm_ids)
    with open(os.path.join(out, "index.json"), "w") as fh:
        json.dump(idx, fh, indent=1)
    print(f"mcmr/: {len(idx['nuclides'])} nuclide entries, {n_files} XML files")
    print("skipped:", idx["skipped"])
    return idx


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--pds", help="SRACLIB-EDF70/pds (folders pfast, pthml, pmcrs)")
    src.add_argument("--from-raw", action="store_true", help="rebuild mcmr/ from the existing raw/ archives")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    if a.pds:
        archive_all(a.pds, a.out)
    build_mcmr(a.out)




if __name__ == "__main__":
    main()
