"""macrowrk.py -- pembaca member MACROWRK/MACRO SRAC (manual SRAC 3.1.5).

Member 'mmmmebfp' (mis. MODEA034): tampang lintang makroskopik (1/cm) per grup.
  e = rentang energi (A = seluruh), b = langkah burnup, f = nomor X-region,
  p = komponen: 2 = P0 dengan koreksi transport, 3 = P1 (disimpan x3),
                4 = P0 TANPA koreksi transport, M = reaksi (n,2n).
Per grup: 10 kata (LSS, LGV, Sigma_nu?, Sigma_f, nuSigma_f, Sigma_t, chi, D1, D2, Sigma_a)
diikuti LGV nilai hamburan. Arah hamburan: BARIS = grup sumber, KOLOM = grup tujuan
(terverifikasi: Sigma_t - Sigma_a = jumlah baris, selisih ~1e-6).
"""
import numpy as np
from srac_pds import read_member

KEYS = ["sigv", "sigf", "nusigf", "sigt", "chi", "D1", "D2", "siga"]


def read_cont(path):
    """Member CONTeOOp: jumlah grup, lebar lethargy terbobot, batas energi (eV)."""
    iw, fw = read_member(path)
    ng = int(iw[0])
    return dict(ng=ng, W=fw[1:1 + ng].astype(float), E=fw[1 + ng:2 + 2 * ng].astype(float))


def read_macro(path, ng):
    iw, fw = read_member(path)
    p = 0
    d = {k: np.zeros(ng) for k in KEYS}
    S = np.zeros((ng, ng))
    lss = np.zeros(ng, int)
    lgv = np.zeros(ng, int)
    for g in range(ng):
        if p >= len(fw):        # member (n,2n) berhenti setelah grup terakhir yang berisi data
            break
        lss[g], lgv[g] = iw[p], iw[p + 1]
        for j, k in enumerate(KEYS):
            d[k][g] = fw[p + 2 + j]
        p += 10
        g1 = g - lss[g] + 1
        S[g, g1:g1 + lgv[g]] = fw[p:p + lgv[g]]
        p += lgv[g]
    if p != len(fw):
        raise ValueError(f"{path}: panjang member tidak cocok ({p} vs {len(fw)})")
    d["S"], d["LSS"], d["LGV"] = S, lss, lgv
    return d
