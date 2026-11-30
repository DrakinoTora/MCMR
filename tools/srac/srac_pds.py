"""
srac_pds.py -- reader for the SRAC 2006 public library (PDS files PFAST, PTHERMAL, PMCROSS).

Works on either source:
  * the original PDS folders (SRACLIB-EDF70/pds/pfast, .../pthml, .../pmcrs), one file per member;
  * the lossless archives written by extract_srac_public.py (data/srac/library/raw/<pds>.npz).

    from srac_pds import PDS, fast_xs, thermal_xs
    pf = PDS("data/srac/library/raw/pfast.npz")       # or PDS(".../pds/pfast")
    u8 = fast_xs(pf, "U08")                          # 74-group infinite-dilution data

Member layouts follow the SRAC manual (JAEA-Data/Code 2007-004), section 3.1, and the SRAC
source (umcros.f / umcred.f for PMCROSS). Each member is one Fortran unformatted record:
    [marker 4B][LNOW int32][LNOW 4-byte words][marker 4B]
A word is an int32 or a float32 depending on its position, so read() returns both views.

Indices below are 0-based unless a docstring says "group g" (1-based, as in SRAC).
"""
import os

import numpy as np

NGF_PUB, NGT_PUB = 74, 48          # public fast / thermal group counts


# ------------------------------------------------------------------ raw access
def read_member(path):
    """Return (int32 words, float32 words) of one PDS member file."""
    with open(path, "rb") as f:
        raw = f.read()
    return words_from_bytes(raw, path)


def words_from_bytes(raw, label="member"):
    m1 = int(np.frombuffer(raw[:4], "<i4")[0])
    body = raw[4:4 + m1]
    m2 = int(np.frombuffer(raw[4 + m1:8 + m1], "<i4")[0])
    if m1 != m2:
        raise ValueError(f"{label}: record markers differ ({m1} vs {m2})")
    lnow = int(np.frombuffer(body[:4], "<i4")[0])
    if lnow * 4 != m1 - 4:
        raise ValueError(f"{label}: LNOW={lnow} does not match the record length {m1}")
    w = np.frombuffer(body[4:], "<i4").copy()
    return w, w.view("<f4")


class PDS:
    """One PDS file: a folder of member files, or an .npz archive {member: int32 words}."""

    def __init__(self, source):
        self.source = source
        if str(source).endswith(".npz"):
            self._npz = np.load(source)
            self._names = sorted(self._npz.files)
        else:
            self._npz = None
            self._names = sorted(os.listdir(source))

    def members(self):
        return list(self._names)

    def has(self, name):
        if self._npz is not None:
            return name in self._npz.files
        return os.path.exists(os.path.join(self.source, name))

    def read(self, name):
        if self._npz is not None:
            w = np.asarray(self._npz[name], dtype="<i4")
            return w, w.view("<f4")
        return read_member(os.path.join(self.source, name))


def _chars(iw):
    return iw.astype("<i4").tobytes().decode("latin-1")


# ================================================================== PFAST
def fastlib(pf):
    """FASTLIB: group structure (NGF), weights W (asymptotic spectrum), boundaries E (eV)."""
    iw, fw = pf.read("FASTLIB")
    ngf = int(iw[0])
    return dict(NGF=ngf, NGF1=int(iw[1]), NGF2=int(iw[2]), NGF3=int(iw[3]),
                W=fw[4:4 + ngf].astype(float), E=fw[4 + ngf:5 + 2 * ngf].astype(float))


def fissyild(pf):
    """FISSYILD: pseudo fission-neutron yield (U-235) used as fixed source, NGF values."""
    return pf.read("FISSYILD")[1].astype(float)


def fast_control(pf, zzm):
    """Czzm0000 (42 words)."""
    iw, fw = pf.read(f"C{zzm}0000")
    if len(iw) != 42:
        raise ValueError(f"C{zzm}0000: expected 42 words, got {len(iw)}")
    return dict(
        ICAP=int(iw[0]), IFISS=int(iw[1]), IRP=int(iw[2]), LTOT=int(iw[3]),
        LTH=iw[4:8].astype(int), LA=iw[8:12].astype(int), LD=iw[12:16].astype(int),
        IFS=int(iw[16]), IFTR=int(iw[17]), IFC=int(iw[18]), IFF=int(iw[19]), IFE=int(iw[20]),
        IFER=int(iw[21]), NGMIN=int(iw[22]), NGMAX=int(iw[23]), NSIGF=int(iw[24]),
        NTEMPF=int(iw[25]), AMASS=float(fw[26]), SIGP=float(fw[27]), SIGC0=float(fw[28]),
        TEMP=fw[29:33].astype(float), SIG0=fw[33:41].astype(float), IPL=int(iw[41]),
    )


def _band(vec, LA, LD, ncol):
    """Band-stored transfer data -> dense [g_from, g_to]; row g holds g->g .. g->g+LD."""
    M = np.zeros((NGF_PUB, ncol))
    for g in range(LA):
        for j in range(LD + 1):
            if g + j < ncol:
                M[g, g + j] = vec[g * (LD + 1) + j]
    return M


def fast_xs(pf, zzm, ncol=NGF_PUB + 60):
    """Mzzm0000: infinite-dilution cross sections (barn) in the 74 public fast groups.

    Returns capture, fission, nu, chi (when present), total ("TR" member; it is the total),
    weight, elastic, and dense transfer matrices inelastic, n2n (neutron PRODUCTION, x2),
    elastic_P0, elastic_P1 (stored x(2l+1)=3), each [74, ncol] with column = group after
    (columns past 74 reach into the thermal range; ncol=134 keeps every stored entry)."""
    c = fast_control(pf, zzm)
    _, fw = pf.read(f"M{zzm}0000")
    fw = fw.astype(float)
    p, out = 0, dict(ctrl=c)

    def take(n):
        nonlocal p
        v = fw[p:p + n]
        p += n
        return v
    if c["ICAP"]:
        out["capture"] = take(NGF_PUB)
    if c["IFISS"]:
        out["fission"], out["nu"], out["chi"] = take(NGF_PUB), take(NGF_PUB), take(NGF_PUB)
    out["total"], out["weight"], out["elastic"] = take(NGF_PUB), take(NGF_PUB), take(NGF_PUB)
    for i, nm in enumerate(["inelastic", "n2n", "elastic_P0", "elastic_P1"]):
        out[nm] = _band(take(int(c["LTH"][i])), int(c["LA"][i]), int(c["LD"][i]), ncol)
    if p != len(fw):
        raise ValueError(f"M{zzm}0000: length mismatch ({p} vs {len(fw)})")
    return out


def fast_legendre(pf, zzm, l, ncol=NGF_PUB + 60):
    """Elastic P_l matrix for l = 2..5 (members Q, S, T, U), same band layout as P1."""
    letter = {2: "Q", 3: "S", 4: "T", 5: "U"}[l]
    name = f"{letter}{zzm}0000"
    if not pf.has(name):
        return None
    c = fast_control(pf, zzm)
    return _band(pf.read(name)[1].astype(float), int(c["LA"][3]), int(c["LD"][3]), ncol)


def fast_ftable(pf, zzm):
    """Fzzm0000: Bondarenko self-shielding factors.
    Returns {reaction: array[group, T, sigma0]} for transport, capture, fission, elastic,
    elastic_sd (whichever exist), plus 'weight' (collapsing weights), and the axes."""
    c = fast_control(pf, zzm)
    if not c["IFS"]:
        return None
    _, fw = pf.read(f"F{zzm}0000")
    names = [n for n, f in zip(["transport", "capture", "fission", "elastic", "elastic_sd"],
                               [c["IFTR"], c["IFC"], c["IFF"], c["IFE"], c["IFER"]]) if f]
    ng = c["NGMAX"] - c["NGMIN"] + 1
    arr = fw.astype(float).reshape(len(names) + 1, ng, c["NTEMPF"], c["NSIGF"])
    out = {n: arr[i] for i, n in enumerate(names)}
    out.update(weight=arr[-1], groups=(c["NGMIN"], c["NGMAX"]),
               T=c["TEMP"][:c["NTEMPF"]], sigma0=c["SIG0"][:c["NSIGF"]])
    return out


def delayed(pf, zzm):
    """Yzzm0000: delayed-neutron data (6 families)."""
    name = f"Y{zzm}0000"
    if not pf.has(name):
        return None
    _, fw = pf.read(name)
    fw = fw.astype(float)
    n = NGF_PUB
    return dict(E_thermal=fw[0], nu_total_thermal=fw[1], decay_const=fw[2:8], beta=fw[8:14],
                nu_delayed=fw[14:14 + n], nu_delayed_thermal=fw[14 + n],
                spectrum=fw[15 + n:15 + n + 6 * n].reshape(6, n))


def resonance(pf, zzm):
    """Rzzm0000 + Pzzm000l: resolved resonance parameters (only a few nuclides have them)."""
    if not pf.has(f"R{zzm}0000"):
        return None
    iw, fw = pf.read(f"R{zzm}0000")
    # The library stores 8 words; the manual lists 6 (NLS, SPI, AP, AWR, EL, EH). Words 5 and 8
    # are undocumented and kept as 'unknown' (e.g. U-238: AWR=236.006, EL=130.07, EH=4000 eV).
    nls = int(iw[0])
    out = dict(NLS=nls, SPI=float(fw[1]), AP=float(fw[2]), AWR=float(fw[3]),
               EL=float(fw[5]), EH=float(fw[6]), unknown=[float(fw[4]), float(fw[7])], l={})
    cols = ["ER", "AJ", "GT", "GN", "GG", "GF", "SIGZ", "SIGZP", "BETA", "ETA", "RII",
            "UT", "VT", "UF", "VF"]
    for l in range(nls):
        name = f"P{zzm}000{l}"
        if not pf.has(name):
            continue
        iw, fw = pf.read(name)
        nrs = int(iw[1])
        tab = fw[2:2 + 15 * nrs].astype(float).reshape(nrs, 15)
        out["l"][int(iw[0])] = {k: tab[:, i] for i, k in enumerate(cols)}
    return out


# ================================================================== PTHERMAL
def thermal_lib(pt, t="1"):
    """THERMALt: NGT, weights W (Maxwellian + 1/E), boundaries E (eV)."""
    iw, fw = pt.read(f"THERMAL{t}")
    ngt = int(iw[0])
    return dict(NGT=ngt, W=fw[1:1 + ngt].astype(float), E=fw[1 + ngt:2 + 2 * ngt].astype(float))


def thermal_control(pt, zzmc):
    """Czzmc000 (30 words)."""
    iw, fw = pt.read(f"C{zzmc}000")
    if len(iw) != 30:
        raise ValueError(f"C{zzmc}000: expected 30 words, got {len(iw)}")
    return dict(FISSILE=int(iw[0]), SCATT=int(iw[1]), SHIELD=int(iw[2]), NGMINT=int(iw[3]),
                NGMAXT=int(iw[4]), NSIGT=int(iw[5]), NTEMPT=int(iw[6]), WFLAG=int(iw[7]),
                TEMP=fw[8:20].astype(float), SIG0=fw[20:28].astype(float),
                XNU=float(fw[28]), LENGTH=int(iw[29]))


def thermal_temps(pt, zzmc):
    c = thermal_control(pt, zzmc)
    return c["TEMP"][:c["NTEMPT"]]


def thermal_xs(pt, zzmc, letter="K"):
    """K member (P0) or P/Q/S/T/U member (P1..P5), all tabulated temperatures.

    Returns dict with T (K), and per temperature arrays [nT, ...]:
      scatter [nT, g_from, g_to] (None if the nuclide has no matrix), upscatter, capture,
      total, fission  (capture/fission are zero in the P1..P5 members)."""
    c = thermal_control(pt, zzmc)
    nt = c["NTEMPT"]
    name = f"{letter}{zzmc}000"
    if not pt.has(name):
        return None
    _, fw = pt.read(name)
    per = len(fw) // nt
    B = fw.astype(float).reshape(nt, per)
    n = NGT_PUB
    if per == n * (n + 4):
        S, V = B[:, :n * n].reshape(nt, n, n), B[:, n * n:].reshape(nt, 4, n)
    elif per == 4 * n:
        S, V = None, B.reshape(nt, 4, n)
    else:
        raise ValueError(f"{name}: unexpected block length {per}")
    return dict(T=c["TEMP"][:nt], scatter=S, upscatter=V[:, 0], capture=V[:, 1],
                total=V[:, 2], fission=V[:, 3])


def thermal_nu(pt, zzmc):
    """Zzzmc000: nu per thermal group and temperature, [nT, 48] (None if absent)."""
    name = f"Z{zzmc}000"
    if not pt.has(name):
        return None
    nt = thermal_control(pt, zzmc)["NTEMPT"]
    return pt.read(name)[1].astype(float).reshape(nt, NGT_PUB)


def thermal_ftable(pt, zzmc, r):
    """Fzzmc00r (r='C' capture, 'F' fission): factors [group, T, sigma0] for groups NGMINT..NGMAXT."""
    name = f"F{zzmc}00{r}"
    if not pt.has(name):
        return None
    c = thermal_control(pt, zzmc)
    ng = c["NGMAXT"] - c["NGMINT"] + 1
    arr = pt.read(name)[1].astype(float).reshape(ng, c["NTEMPT"], c["NSIGT"])
    return dict(factor=arr, groups=(c["NGMINT"], c["NGMAXT"]),
                T=c["TEMP"][:c["NTEMPT"]], sigma0=c["SIG0"][:c["NSIGT"]])


# ================================================================== PMCROSS
def mcross_control(pm):
    """CONT0000: library title, energy range (eV), reference temperature, max points."""
    iw, fw = pm.read("CONT0000")
    return dict(title=_chars(iw[:10]).replace("\x00", "").strip(), ELOW=float(fw[10]), EHI=float(fw[11]),
                RFTEMP=float(fw[12]), NPMAX=int(iw[13]))


def mcross_nuclide(pm, zzm):
    """Czzm0000 control + point-wise cross sections {elastic, fission, capture: (E eV, sigma b)}."""
    name = f"C{zzm}0000"
    if not pm.has(name):
        return None
    iw, fw = pm.read(name)
    c = dict(ITAPE=int(iw[0]), MATNO=int(iw[1]), NPE=int(iw[2]), NPF=int(iw[3]), NPC=int(iw[4]),
             IZA=int(iw[5]), ISWUN=int(iw[6]), AM=float(fw[7]), ELOW=float(fw[8]), EHI=float(fw[9]),
             RFTEMP=float(fw[10]), QVALE=float(fw[11]), QVALF=float(fw[12]), QVALC=float(fw[13]),
             EULOW=float(fw[14]), EUHIGH=float(fw[15]))
    out = dict(ctrl=c)
    for r, key, npts in (("E", "elastic", c["NPE"]), ("F", "fission", c["NPF"]), ("C", "capture", c["NPC"])):
        m = f"F{zzm}{r}000"
        if npts > 0 and pm.has(m):
            v = pm.read(m)[1].astype(float)
            if len(v) != 2 * npts:
                raise ValueError(f"{m}: expected {2 * npts} words, got {len(v)}")
            out[key] = (v[:npts], v[npts:])        # umcred.f: energies first, then cross sections
    return out
