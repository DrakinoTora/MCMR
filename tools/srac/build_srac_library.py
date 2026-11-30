#!/usr/bin/env python3
"""
build_srac_library.py -- convert the SRAC public library (PDS pfast + pthml, ENDF/B-VII.0)
into MCMR multigroup isotope libraries (MaterialLibrary XML, microscopic data in barn).

The public library is the part of SRAC that never changes between runs. This tool reads it
once and writes, for each requested temperature, XML files that mcmr.MaterialLibrary.load()
reads directly (no new reader, no engine change).

    python tools/srac/build_srac_library.py --pds <SRACLIB-EDF70>/pds --out data/srac/library \
        --temps 293.6 600 900

Group structure: 107 groups = 62 fast (PFAST groups 1-62, 10 MeV-1.8554 eV)
                            + 45 thermal (PTHERMAL groups 4-48, 1.8554 eV-1e-5 eV),
identical to the SRAC input "62 45" used in Test.ps1 / R1-R3.

What each isotope entry contains (infinite dilution -- NO resonance self-shielding):
  fast groups 1-62   : PFAST sigma_inf at the library temperature (293 K); f-tables are NOT applied
  thermal groups     : PTHERMAL at temperature T, Lagrange 3-point interpolation between the three
                       nearest tabulated temperatures (same scheme as SRAC; clamped at the grid ends)
  sigma_t            : total (PFAST member "TR" holds the total; verified c+f+els+inel+n2n/2 = TR)
  sigma_s            : sigma_t - capture - fission  (so MCMR's implicit absorption = capture exactly)
  chi_scatter        : 107x107 P0 transfer (elastic + inelastic + (n,2n)/2) -- rows = group before
  (n,2n)             : treated as a 1-to-1 scatter (MCMR has no multiplicity); its rate is kept
  nu, chi_fission    : PFAST nu/chi in fast groups, PTHERMAL nu (Z member) in thermal groups
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from srac_pds import PDS, fast_control, fastlib, thermal_control, thermal_lib  # noqa: E402

NG, NGF, JT0 = 107, 62, 3          # total groups, fast groups used, first thermal-library index used (0-based)

# --- naming -------------------------------------------------------------------------------------
METASTABLE = {"AMM": "Am242", "AMT": "Am244", "PMM": "Pm148", "TE7": "Te127", "TE9": "Te129",
              "AG0": "Ag110", "CDM": "Cd115", "COM": "Co58"}
PSEUDO = {"Z50", "Z99"}            # pseudo fission products of the burnup chains (no physical nuclide)
STATE = {"0": None, "H": "H2O", "D": "D2O", "P": "polyethylene", "Q": "benzene", "Z": "ZrH",
         "B": "Be-metal", "E": "BeO", "C": "graphite", "W": "UO2"}


def mcmr_name(zzm, amass):
    """SRAC zzm tag -> name accepted by mcmr canonical_isotope_name (or None)."""
    tag, mch = zzm[:2], zzm[2]
    if zzm in PSEUDO:
        return None
    if tag == "D0":
        return "H2"
    if tag == "T0":
        return "H3"
    el = tag[0] if tag[1] == "0" else tag[0] + tag[1].lower()
    if zzm in METASTABLE:
        return METASTABLE[zzm]
    if mch == "N":
        return el                          # natural element
    return f"{el}{int(round(amass))}"


# --- data ---------------------------------------------------------------------------------------
def lagrange3(T, temps, blocks):
    temps = np.asarray(temps, float)
    if len(temps) == 1:
        return blocks[0], f"{temps[0]:g} K only"
    if T <= temps[0]:
        return blocks[0], f"clamped to {temps[0]:g} K"
    if T >= temps[-1]:
        return blocks[-1], f"clamped to {temps[-1]:g} K"
    hit = np.where(np.isclose(temps, T, atol=1e-3))[0]
    if hit.size:
        return blocks[hit[0]], "tabulated"
    if len(temps) == 2:
        w = (T - temps[0]) / (temps[1] - temps[0])
        return (1 - w) * blocks[0] + w * blocks[1], "linear (2 points)"
    idx = np.sort(np.argsort(np.abs(temps - T))[:3])
    x = temps[idx]
    out = 0.0
    for a in range(3):
        l = 1.0
        for b in range(3):
            if a != b:
                l *= (T - x[b]) / (x[a] - x[b])
        out = out + l * blocks[idx[a]]
    return out, "lagrange " + "/".join(f"{v:g}" for v in x)


def fast_block(pf, zzm):
    c = fast_control(pf, zzm)
    _, fw = pf.read(f"M{zzm}0000")
    fw = fw.astype(float)
    p, d = 0, {}

    def take(n):
        nonlocal p
        v = fw[p:p + n]
        p += n
        return v
    if c["ICAP"]:
        d["cap"] = take(74)
    if c["IFISS"]:
        d["fis"], d["nu"], d["chi"] = take(74), take(74), take(74)
    d["tot"], d["w"], d["el"] = take(74), take(74), take(74)
    mats, lost = {}, 0.0
    for i, nm in enumerate(["inel", "n2n", "P0", "P1"]):
        LA, LD, n = int(c["LA"][i]), int(c["LD"][i]), int(c["LTH"][i])
        v = take(n)
        M = np.zeros((74, NG))
        for g in range(LA):
            for j in range(LD + 1):
                val = v[g * (LD + 1) + j]
                if g + j < NG:
                    M[g, g + j] = val      # fast column 63..74 == global 63..74 (identical boundaries)
                elif nm != "P1":
                    lost += val
        mats[nm] = M
    if p != len(fw):
        raise ValueError(f"{zzm}: PFAST member length mismatch")
    return c, d, mats, lost


def thermal_block(pt, zzmc, T):
    c = thermal_control(pt, zzmc)
    nt = c["NTEMPT"]
    temps = c["TEMP"][:nt]
    _, fw = pt.read(f"K{zzmc}000")
    per = len(fw) // nt
    B = fw.astype(float).reshape(nt, per)
    blk, how = lagrange3(T, temps, list(B))
    if per == 48 * 52:
        S = blk[:48 * 48].reshape(48, 48)
        r = blk[48 * 48:].reshape(4, 48)
    elif per == 4 * 48:
        S, r = None, blk.reshape(4, 48)
    else:
        raise ValueError(f"{zzmc}: unexpected thermal block length {per}")
    nu = None
    if c["FISSILE"] and pt.has(f"Z{zzmc}000"):
        _, zf = pt.read(f"Z{zzmc}000")
        nu, _ = lagrange3(T, temps, list(zf.astype(float).reshape(nt, 48)))
    return dict(S=S, cap=r[1], tot=r[2], fis=r[3], nu=nu, how=how, temps=[float(t) for t in temps])


def build_isotope(pf, pt, zzmc, T):
    zzm = zzmc[:3]
    c, f, M, lost = fast_block(pf, zzm)
    th = thermal_block(pt, zzmc, T)
    if th["S"] is None:
        raise ValueError(f"{zzmc}: no thermal scattering matrix in PTHERMAL")
    tot, cap, fis = np.zeros(NG), np.zeros(NG), np.zeros(NG)
    nu, chi = np.zeros(NG), np.zeros(NG)
    S = np.zeros((NG, NG))
    gf = slice(0, NGF)
    tot[gf] = f["tot"][:NGF]
    cap[gf] = f.get("cap", np.zeros(74))[:NGF]
    if c["IFISS"]:
        fis[gf], nu[gf], chi[gf] = f["fis"][:NGF], f["nu"][:NGF], f["chi"][:NGF]
    S[:NGF] = M["P0"][:NGF] + M["inel"][:NGF] + 0.5 * M["n2n"][:NGF]
    gt = slice(NGF, NG)
    tj = slice(JT0, 48)
    tot[gt], cap[gt], fis[gt] = th["tot"][tj], th["cap"][tj], th["fis"][tj]
    if th["nu"] is not None:
        nu[gt] = th["nu"][tj]
    S[NGF:, NGF:] = th["S"][JT0:, JT0:]
    S[NGF:, NGF - JT0:NGF] = th["S"][JT0:, :JT0]   # up-scatter into thermal groups 1-3 = global 60-62
    # Lagrange interpolation in T can undershoot zero for near-zero entries; clip and record it
    neg = S < 0
    clipped = float(-S[neg].min() / S.max()) if neg.any() else 0.0
    S[neg] = 0.0
    cap = np.clip(cap, 0.0, None)
    sig_s = np.clip(tot - cap - fis, 0.0, None)
    rs = S.sum(axis=1)
    m = tot > 0
    balance = float(np.max(np.abs(rs - sig_s)[m] / tot[m]))
    for g in np.where((sig_s > 0) & (rs <= 0))[0]:
        raise ValueError(f"{zzmc}: group {g + 1} has sigma_s>0 but an empty scatter row")
    info = dict(srac_id=zzmc, amass=float(c["AMASS"]), fissile=bool(c["IFISS"]),
                thermal_T=th["how"], thermal_grid_K=th["temps"],
                balance_residual=balance, n2n=bool(M["n2n"].any()), interp_clip_rel=clipped,
                scatter_lost_below_107=float(lost))
    return dict(sigma_t=tot, sigma_s=sig_s, sigma_f=fis, nu=nu,
                chi_fission=chi if c["IFISS"] and chi.sum() > 0 else None,
                chi_scatter=S, info=info)


# --- XML ----------------------------------------------------------------------------------------
def fmt(v):
    v = float(v)
    return "0" if v == 0.0 else f"{v:.8g}"


def write_xml(path, entries):
    """Same schema as mcmr.MaterialLibrary.export (<isotope> elements); compact number formatting."""
    lines = ['<?xml version="1.0" encoding="UTF-8"?>', f'<mcmr_group_materials n_groups="{NG}">']
    for name, d in entries:
        lines.append(f'  <isotope name="{name}">')
        for key in ("sigma_t", "sigma_s", "sigma_f", "nu"):
            lines.append(f"    <{key}>{','.join(fmt(x) for x in d[key])}</{key}>")
        if d["chi_fission"] is not None:
            lines.append(f"    <chi_fission>{','.join(fmt(x) for x in d['chi_fission'])}</chi_fission>")
        lines.append("    <chi_scatter>")
        for row in d["chi_scatter"]:
            lines.append(f"      <row>{','.join(fmt(x) for x in row)}</row>")
        lines.append("    </chi_scatter>")
        lines.append("  </isotope>")
    lines.append("</mcmr_group_materials>")
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pds", required=True, help="folder SRACLIB-EDF70/pds (contains pfast, pthml)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--temps", type=float, nargs="+", required=True, help="temperatures in K")
    ap.add_argument("--only", nargs="*", help="restrict to these SRAC ids (zzmc, e.g. U050 H01H)")
    a = ap.parse_args()

    pf, pt = PDS(os.path.join(a.pds, "pfast")), PDS(os.path.join(a.pds, "pthml"))
    fl, th = fastlib(pf), thermal_lib(pt, "1")
    if not np.allclose(fl["E"][NGF - 3:75], th["E"][0:16], rtol=1e-6):
        sys.exit("fast/thermal overlap boundaries differ -- unexpected library")
    bounds = np.concatenate([fl["E"][:NGF + 1], th["E"][JT0 + 1:]])
    assert len(bounds) == NG + 1

    ids = sorted(m[1:5] for m in pt.members() if m[0] == "C" and m.endswith("000"))
    if a.only:
        ids = [i for i in ids if i in set(a.only)]
    index = dict(source="SRAC 2006 public library SRACLIB-EDF70 (ENDF/B-VII.0): pfast + pthml",
                 n_groups=NG, group_energy_bounds_eV=[float(x) for x in bounds],
                 group_order="group 0 = highest energy; chi_scatter rows = group before the scatter",
                 self_shielding="none (infinite dilution)", files={}, nuclides={}, skipped={})
    os.makedirs(a.out, exist_ok=True)
    for T in a.temps:
        tdir = os.path.join(a.out, f"T{T:06.1f}K")
        os.makedirs(os.path.join(tdir, "variants"), exist_ok=True)
        main_entries = []
        for zzmc in ids:
            zzm, state = zzmc[:3], STATE.get(zzmc[3], zzmc[3])
            amass = float(fast_control(pf, zzm)["AMASS"])
            name = mcmr_name(zzm, amass)
            if name is None:
                index["skipped"][zzmc] = "pseudo fission product (no physical nuclide)"
                continue
            try:
                d = build_isotope(pf, pt, zzmc, T)
            except ValueError as e:
                index["skipped"][zzmc] = str(e)
                continue
            variant = (zzm in METASTABLE) or (state is not None)
            tag = "m" if zzm in METASTABLE else None
            if state is not None:
                tag = state if tag is None else f"{tag}_{state}"
            if variant:
                fn = f"{name}_{tag}.xml"
                write_xml(os.path.join(tdir, "variants", fn), [(name, d)])
                rel = f"variants/{fn}"
            else:
                main_entries.append((name, d))
                rel = "isotopes.xml"
            key = name if not variant else f"{name}[{tag}]"
            nuc = index["nuclides"].setdefault(key, dict(name=name, variant=tag, srac_id=zzmc,
                                                         amass=amass, fissile=d["info"]["fissile"],
                                                         thermal_grid_K=d["info"]["thermal_grid_K"],
                                                         per_T={}))
            nuc["per_T"][f"{T:g}"] = dict(file=f"T{T:06.1f}K/{rel}", thermal=d["info"]["thermal_T"],
                                         balance_residual=d["info"]["balance_residual"],
                                         interp_clip_rel=d["info"]["interp_clip_rel"])
        names = [n for n, _ in main_entries]
        dup = {n for n in names if names.count(n) > 1}
        if dup:
            sys.exit(f"name collision in isotopes.xml: {sorted(dup)}")
        write_xml(os.path.join(tdir, "isotopes.xml"), main_entries)
        index["files"][f"{T:g}"] = f"T{T:06.1f}K/isotopes.xml"
        nvar = len(os.listdir(os.path.join(tdir, "variants")))
        print(f"T = {T:g} K: {len(main_entries)} isotopes in isotopes.xml, {nvar} variant files")
    with open(os.path.join(a.out, "index.json"), "w") as fh:
        json.dump(index, fh, indent=1)
    print("skipped:", index["skipped"])


if __name__ == "__main__":
    main()
