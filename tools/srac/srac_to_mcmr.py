"""
srac_to_mcmr.py -- turn SRAC public-library data of one nuclide at one TABULATED temperature into
an MCMR multigroup isotope (microscopic, barn) on the 107-group structure.

107 groups = PFAST groups 1-62 (10 MeV - 1.8554 eV) + PTHERMAL groups 4-48 (1.8554 eV - 1e-5 eV),
i.e. the SRAC input "62 45" (cutoff 1.8554 eV). PFAST groups 60-74 and PTHERMAL groups 1-15 share
the same boundaries, so a fast down-scatter column g' <= 74 is the same group in both structures.

Per isotope (infinite dilution; self-shielding factors are NOT applied):
  sigma_t      total (PFAST member "TR" is the total: c + f + elastic + inelastic + sigma_n2n)
  sigma_n2n    (n,2n) reaction cross section = row sum of the PFAST (n,2n) matrix / 2
               (SRAC stores that matrix as neutron PRODUCTION, i.e. 2 x the reaction)
  sigma_s      sigma_t - capture - fission - sigma_n2n = elastic + inelastic
               -> MCMR's implicit absorption equals capture exactly
  chi_scatter  P0 transfer [group before, group after] = elastic P0 + inelastic
  chi_n2n      the PFAST (n,2n) matrix [group before, group after]; MCMR normalizes each row and
               draws the group of EACH of the two outgoing neutrons from it independently
               (absent when the nuclide has no (n,2n) data)
  nu, chi_fission  fast: PFAST nu/chi; thermal: PTHERMAL nu (Z member); chi is zero below 1.86 eV
"""
import numpy as np

from srac_pds import fast_control, fast_xs, thermal_control, thermal_nu, thermal_xs

NG, NGF, JT0 = 107, 62, 3

METASTABLE = {"AMM": "Am242", "AMT": "Am244", "PMM": "Pm148", "TE7": "Te127", "TE9": "Te129",
              "AG0": "Ag110", "CDM": "Cd115", "COM": "Co58"}
PSEUDO = {"Z50": "pseudo fission product of burnup chain fp50", "Z99": "pseudo fission product"}
STATE = {"0": None, "H": "H2O", "D": "D2O", "P": "polyethylene", "Q": "benzene", "Z": "ZrH",
         "B": "Be-metal", "E": "BeO", "C": "graphite", "W": "UO2", "V": "UC"}


def mcmr_name(zzm, amass):
    """SRAC zzm tag -> isotope name accepted by mcmr (None for pseudo nuclides)."""
    if zzm in PSEUDO:
        return None
    tag, mch = zzm[:2], zzm[2]
    if tag == "D0":
        return "H2"
    if tag == "T0":
        return "H3"
    if zzm in METASTABLE:
        return METASTABLE[zzm]
    el = tag[0] if tag[1] == "0" else tag[0] + tag[1].lower()
    return el if mch == "N" else f"{el}{int(round(amass))}"


def entry_key(zzmc, amass):
    """Folder/key name: U235, Zr (natural), H1_H2O (bound), Am242_m (metastable); None if skipped."""
    zzm = zzmc[:3]
    name = mcmr_name(zzm, amass)
    if name is None:
        return None, None, None
    tags = []
    if zzm in METASTABLE:
        tags.append("m")
    state = STATE.get(zzmc[3], zzmc[3]) if zzmc[3] != "0" else None
    if state:
        tags.append(state)
    variant = "_".join(tags) or None
    return name, variant, name if variant is None else f"{name}_{variant}"


def build_isotope(pf, pt, zzmc, it):
    """Data for thermal temperature index `it` (0-based) of nuclide/state zzmc."""
    zzm = zzmc[:3]
    c = fast_control(pf, zzm)
    f = fast_xs(pf, zzm, ncol=NG)
    th = thermal_xs(pt, zzmc, "K")
    if th["scatter"] is None:
        raise ValueError(f"{zzmc}: no thermal scattering matrix in PTHERMAL")
    tot, cap, fis = np.zeros(NG), np.zeros(NG), np.zeros(NG)
    nu, chi = np.zeros(NG), np.zeros(NG)
    S = np.zeros((NG, NG))
    gf = slice(0, NGF)
    tot[gf] = f["total"][:NGF]
    cap[gf] = f.get("capture", np.zeros(74))[:NGF]
    if c["IFISS"]:
        fis[gf], nu[gf], chi[gf] = f["fission"][:NGF], f["nu"][:NGF], f["chi"][:NGF]
    S[:NGF] = f["elastic_P0"][:NGF] + f["inelastic"][:NGF]
    N2 = np.zeros((NG, NG))
    N2[:NGF] = f["n2n"][:NGF]                     # production matrix (2 neutrons per reaction)
    if (N2 < 0).any():
        raise ValueError(f"{zzmc}: negative (n,2n) transfer entries in tabulated data")
    n2n = 0.5 * N2.sum(axis=1)                    # reaction cross section, zero in thermal groups
    gt, tj = slice(NGF, NG), slice(JT0, 48)
    tot[gt], cap[gt], fis[gt] = th["total"][it][tj], th["capture"][it][tj], th["fission"][it][tj]
    tnu = thermal_nu(pt, zzmc)
    if tnu is not None:
        nu[gt] = tnu[it][tj]
    Sm = th["scatter"][it]
    S[NGF:, NGF:] = Sm[JT0:, JT0:]
    S[NGF:, NGF - JT0:NGF] = Sm[JT0:, :JT0]          # up-scatter into thermal groups 1-3 = groups 60-62
    cap = np.clip(cap, 0.0, None)
    sig_s = np.clip(tot - cap - fis - n2n, 0.0, None)
    rs = S.sum(axis=1)
    m = tot > 0
    for g in np.where((sig_s > 0) & (rs <= 0))[0]:
        raise ValueError(f"{zzmc}: group {g + 1} has sigma_s > 0 but an empty transfer row")
    info = dict(balance_residual=float(np.max(np.abs(rs - sig_s)[m] / tot[m])),
                negative_entries=int((S < 0).sum()))
    if (S < 0).any():
        raise ValueError(f"{zzmc}: negative transfer entries in tabulated data")
    has_n2n = bool((n2n > 0).any())
    return dict(sigma_t=tot, sigma_s=sig_s, sigma_f=fis, nu=nu, capture=cap,
                chi_fission=chi if c["IFISS"] and chi.sum() > 0 else None,
                chi_scatter=S, sigma_n2n=n2n if has_n2n else None, chi_n2n=N2 if has_n2n else None,
                info=info)


def _fmt(v):
    v = float(v)
    return "0" if v == 0.0 else f"{v:.9g}"


def write_xml(path, name, d):
    """One <isotope> in the schema of mcmr.MaterialLibrary.export; 9 significant digits keep
    the float32 SRAC values exact."""
    L = ['<?xml version="1.0" encoding="UTF-8"?>', f'<mcmr_group_materials n_groups="{NG}">',
         f'  <isotope name="{name}">']
    for key in ("sigma_t", "sigma_s", "sigma_f", "nu"):
        L.append(f"    <{key}>{','.join(_fmt(x) for x in d[key])}</{key}>")
    # <capture> is not part of the MCMR schema (MaterialLibrary.load ignores it); mcmr.SracLibrary
    # needs the exact capture to interpolate in temperature the way SRAC does.
    L.append(f"    <capture>{','.join(_fmt(x) for x in d['capture'])}</capture>")
    if d["chi_fission"] is not None:
        L.append(f"    <chi_fission>{','.join(_fmt(x) for x in d['chi_fission'])}</chi_fission>")
    L.append("    <chi_scatter>")
    L.extend(f"      <row>{','.join(_fmt(x) for x in row)}</row>" for row in d["chi_scatter"])
    L.append("    </chi_scatter>")
    if d.get("sigma_n2n") is not None:
        L.append(f"    <sigma_n2n>{','.join(_fmt(x) for x in d['sigma_n2n'])}</sigma_n2n>")
        L.append("    <chi_n2n>")
        L.extend(f"      <row>{','.join(_fmt(x) for x in row)}</row>" for row in d["chi_n2n"])
        L.append("    </chi_n2n>")
    L.append("  </isotope>")
    L.append("</mcmr_group_materials>")
    with open(path, "w") as fh:
        fh.write("\n".join(L) + "\n")


def t_label(T):
    return f"T{T:07.2f}K"          # e.g. T0293.15K, T0600.00K
