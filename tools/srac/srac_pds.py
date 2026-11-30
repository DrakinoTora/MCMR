"""
srac_pds.py -- pembaca member PDS SRAC (Fortran unformatted sequential, little-endian).

Satu member = satu file. Struktur (lihat src/read/pdsrd.f):
    [marker 4B][LNOW int32][LNOW kata 4-byte][marker 4B]
Kata dapat berupa int32 atau float32 tergantung posisi (mengikuti manual SRAC 3.1).
"""
import os
import numpy as np


def read_member(path):
    """Return raw 4-byte words of a PDS member as (int32 array, float32 array)."""
    with open(path, "rb") as f:
        raw = f.read()
    m1 = np.frombuffer(raw[:4], "<i4")[0]
    body = raw[4:4 + m1]
    m2 = np.frombuffer(raw[4 + m1:8 + m1], "<i4")[0]
    if m1 != m2:
        raise ValueError(f"{path}: record marker mismatch {m1} vs {m2}")
    lnow = int(np.frombuffer(body[:4], "<i4")[0])
    if lnow * 4 != m1 - 4:
        raise ValueError(f"{path}: LNOW={lnow} tidak cocok dengan panjang record {m1}")
    words = body[4:]
    return np.frombuffer(words, "<i4").copy(), np.frombuffer(words, "<f4").copy()


class PDS:
    def __init__(self, root):
        self.root = root

    def has(self, name):
        return os.path.exists(os.path.join(self.root, name))

    def members(self):
        return sorted(os.listdir(self.root))

    def read(self, name):
        return read_member(os.path.join(self.root, name))


# ---------------------------------------------------------------- PFAST ---
def fastlib(pfast):
    iw, fw = pfast.read("FASTLIB")
    ngf = int(iw[0])
    ngf1, ngf2, ngf3 = (int(x) for x in iw[1:4])
    W = fw[4:4 + ngf]
    E = fw[4 + ngf:4 + 2 * ngf + 1]
    assert len(iw) == 2 * ngf + 5
    return dict(NGF=ngf, NGF1=ngf1, NGF2=ngf2, NGF3=ngf3, W=W.astype(float), E=E.astype(float))


def fast_control(pfast, zzm):
    """Czzm0000 (42 kata)."""
    iw, fw = pfast.read(f"C{zzm}0000")
    assert len(iw) == 42, len(iw)
    c = dict(
        ICAP=iw[0], IFISS=iw[1], IRP=iw[2], LTOT=iw[3],
        LTH=iw[4:8], LA=iw[8:12], LD=iw[12:16],
        IFS=iw[16], IFTR=iw[17], IFC=iw[18], IFF=iw[19], IFE=iw[20], IFER=iw[21],
        NGMIN=iw[22], NGMAX=iw[23], NSIGF=iw[24], NTEMPF=iw[25],
        AMASS=float(fw[26]), SIGP=float(fw[27]), SIGC0=float(fw[28]),
        TEMP=fw[29:33].astype(float), SIG0=fw[33:41].astype(float), IPL=iw[41],
    )
    return {k: (int(v) if isinstance(v, (np.integer,)) else v) for k, v in c.items()}


def _unpack_scatter(vec, LA, LD, ngf):
    """Ubah vektor hamburan baris-demi-baris menjadi matriks penuh [g_from, g_to].
    Baris g (g=1..LA) berisi sigma(g->g) ... sigma(g->g+LD)."""
    M = np.zeros((ngf, ngf))
    if LA == 0:
        return M
    k = 0
    for g in range(LA):
        for j in range(LD + 1):
            if g + j < ngf:
                M[g, g + j] = vec[k]
            k += 1
    assert k == len(vec), (k, len(vec))
    return M


def fast_xs(pfast, zzm, ngf=74):
    """Tampang lintang mikroskopik pada pengenceran tak hingga (Mzzm0000), 74 grup cepat."""
    c = fast_control(pfast, zzm)
    iw, fw = pfast.read(f"M{zzm}0000")
    assert len(fw) == c["LTOT"], (len(fw), c["LTOT"])
    p = 0
    out = dict(ctrl=c)

    def take(n):
        nonlocal p
        v = fw[p:p + n].astype(float)
        p += n
        return v
    if c["ICAP"]:
        out["capture"] = take(ngf)
    if c["IFISS"]:
        out["fission"] = take(ngf)
        out["nu"] = take(ngf)
        out["chi"] = take(ngf)
    out["transport"] = take(ngf)
    out["weight"] = take(ngf)
    out["elastic"] = take(ngf)
    names = ["inelastic", "n2n", "elastic_P0", "elastic_P1"]
    for i, nm in enumerate(names):
        out[nm] = _unpack_scatter(take(int(c["LTH"][i])), int(c["LA"][i]), int(c["LD"][i]), ngf)
    assert p == len(fw)
    return out


# --------------------------------------------------------------- PTHERMAL ---
def thermal_lib(pth, t="1"):
    iw, fw = pth.read(f"THERMAL{t}")
    ngt = int(iw[0])
    W = fw[1:1 + ngt].astype(float)
    E = fw[1 + ngt:2 + 2 * ngt].astype(float)
    assert len(iw) == 2 * (ngt + 1)
    return dict(NGT=ngt, W=W, E=E)


def thermal_control(pth, zzmc):
    iw, fw = pth.read(f"C{zzmc}000")
    assert len(iw) == 30, len(iw)
    return dict(
        FISSILE=int(iw[0]), SCATT=int(iw[1]), SHIELD=int(iw[2]),
        NGMINT=int(iw[3]), NGMAXT=int(iw[4]), NSIGT=int(iw[5]), NTEMPT=int(iw[6]),
        WFLAG=int(iw[7]),
        TEMP=fw[8:20].astype(float), SIG0=fw[20:28].astype(float),
        XNU=float(fw[28]), LENGTH=int(iw[29]),
    )


def thermal_xs(pth, zzmc, ngt=48):
    """K-member: untuk tiap suhu: matriks hamburan P0 (g'->g), up-scatter, capture, total, fission."""
    c = thermal_control(pth, zzmc)
    iw, fw = pth.read(f"K{zzmc}000")
    nt = c["NTEMPT"]
    per = len(fw) // nt
    res = []
    for t in range(nt):
        blk = fw[t * per:(t + 1) * per].astype(float)
        if per == ngt * (ngt + 4):
            S = blk[:ngt * ngt].reshape(ngt, ngt)  # indeks (g, g') sesuai urutan baca Fortran
            r = blk[ngt * ngt:]
            d = dict(scatter_raw=S, upscatter=r[:ngt], capture=r[ngt:2 * ngt],
                     total=r[2 * ngt:3 * ngt], fission=r[3 * ngt:4 * ngt])
        elif per == 4 * ngt:
            r = blk
            d = dict(scatter_raw=None, upscatter=r[:ngt], capture=r[ngt:2 * ngt],
                     total=r[2 * ngt:3 * ngt], fission=r[3 * ngt:4 * ngt])
        else:
            raise ValueError(f"panjang tak terduga {per}")
        d["T"] = float(c["TEMP"][t])
        res.append(d)
    return dict(ctrl=c, T=res)


# ---------------------------------------------------------------- PMCROSS ---
def mcross_control(pm):
    return pm.read("CONT0000")


# ------------------------------------------------------------------ f-tables
def fast_ftable(pfast, zzm, ngf=74):
    """Faktor self-shielding Bondarenko: dict reaksi -> array [g, T, sigma0]."""
    c = fast_control(pfast, zzm)
    if not c["IFS"]:
        return None
    iw, fw = pfast.read(f"F{zzm}0000")
    nsig, nt = c["NSIGF"], c["NTEMPF"]
    g0, g1 = c["NGMIN"], c["NGMAX"]
    names = [n for n, f in zip(["transport", "capture", "fission", "elastic", "elastic_sd"],
                               [c["IFTR"], c["IFC"], c["IFF"], c["IFE"], c["IFER"]]) if f]
    arr = fw.astype(float).reshape(len(names) + 1, g1 - g0 + 1, nt, nsig)
    out = {n: arr[i] for i, n in enumerate(names)}
    out["_collapse_weight"] = arr[-1]
    out["_groups"] = (g0, g1)
    out["_T"] = c["TEMP"][:nt]
    out["_sig0"] = c["SIG0"][:nsig]
    return out
