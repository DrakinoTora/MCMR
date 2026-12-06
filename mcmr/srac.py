"""SracLibrary -- the SRAC public library (ENDF/B-VII.0, 107 groups) for multi-group runs.

    lib = mcmr.SracLibrary()                      # finds the installed library
    world.add_mixture("fuel",  {"U235": .., "U238": .., "O16": ..}, T=900)
    world.add_mixture("water", {"H1": .., "O16": ..}, T=600, bound={"H1": "H2O"})
    world.run(N=5000, mode="group", n_gen=60, group_materials=lib)

The library is installed by tools/srac/setup_srac_library.py (data/srac/library: index.json and
mcmr/<isotope>/T<temperature>K.xml, one file per temperature tabulated by SRAC).

Temperature is handled the way SRAC's PIJ prepares its thermal cross sections (routines MACRTR and
MACRIN of the SRAC source), for the 45 thermal groups (107-group indices 62-106):

  * one tabulated temperature        -> that data at every temperature, no warning
  * T outside the tabulated range    -> the end point (clamped) with a warning, as SRAC does
                                        (below the range only if more than 1 K below); strict=True
                                        raises instead
  * two tabulated temperatures       -> linear interpolation
  * three or more                    -> a tabulated point if |T - T_i| < 0.1 K (exact match when
                                        there are only three); otherwise quadratic Lagrange in T on
                                        three consecutive points starting at the lowest index of the
                                        three nearest, with SRAC's corrections: elements < 5e-3 barn
                                        at the first point (and positive at all three) interpolated
                                        in ln(sigma); elements that are zero at the lower end of the
                                        interval holding T interpolated linearly in that interval
  * scattering rows                  -> renormalised to sigma_t - sigma_c - sigma_f (MCMR normalises
                                        chi_scatter rows, so sigma_s = sigma_t - sigma_c - sigma_f)

Up-scattering above the 1.8554 eV cutoff is one vector in SRAC; here it is spread over groups 60-62
in the proportions of the element-wise interpolated transfers, with SRAC's interpolated total.

The fast groups (0-61) are temperature independent: infinite dilution, no self-shielding and no
Doppler effect (in SRAC those come from the f-tables and PEACO). See data/srac/README.md.

(n,2n) is a reaction of its own (sigma_n2n, chi_n2n; fast groups only, so never interpolated):
sigma_s = elastic + inelastic = sigma_t - sigma_c - sigma_f - sigma_n2n.
"""
import json
import os
import re
import warnings
import xml.etree.ElementTree as ET

import numpy as np

from .group_material import GroupIsotope, MaterialLibrary, canonical_isotope_name

__all__ = ["SracLibrary"]

ENV_VAR = "MCMR_SRAC_DIR"
FORMAT_VERSION = 3
_NGF = 62                     # fast groups 0-61; thermal groups 62-106
_UP = slice(59, 62)           # up-scatter destinations above the cutoff (thermal library groups 1-3)
_SETUP = "python3 tools/srac/setup_srac_library.py"


def _default_directory():
    env = os.environ.get(ENV_VAR)
    if env:
        return env  # an explicit setting is never silently replaced by another folder
    package = os.path.dirname(os.path.abspath(__file__))
    candidates = [
        os.path.join(package, "data", "srac", "library"),                    # pip install
        os.path.join(os.path.dirname(package), "data", "srac", "library"),   # source checkout
        os.path.join(os.getcwd(), "data", "srac", "library"),
    ]
    for path in candidates:
        if os.path.isfile(os.path.join(path, "index.json")):
            return path
    raise FileNotFoundError(
        "SRAC library not found (it is not stored in git). Install it from the repository root with\n"
        f"    {_SETUP}\n"
        "then reinstall mcmr (pip install .), or pass SracLibrary(path), or set the environment variable "
        f"{ENV_VAR} to the folder that holds index.json. Looked in: {', '.join(candidates)}"
    )


# ---------------------------------------------------------------------- #
# SRAC temperature rules (MACRTR: choice of points; MACRIN: interpolation)
# ---------------------------------------------------------------------- #
def _select(T, temps):
    """Indices of the tabulated temperatures SRAC uses for T, and a description.
    Returns (indices, how); 1 index = take that point, 2 = linear, 3 = Lagrange."""
    n = len(temps)
    if n == 1:
        return [0], f"{temps[0]:g} K only (temperature independent)"
    if n == 2:
        if T <= temps[0]:
            return [0], "clamped" if T < temps[0] else "tabulated"
        if T >= temps[1]:
            return [1], "clamped" if T > temps[1] else "tabulated"
        return [0, 1], f"linear {temps[0]:g}/{temps[1]:g} K"
    if n == 3:
        if T <= temps[0]:
            return [0], "clamped" if T < temps[0] else "tabulated"
        if T == temps[1]:
            return [1], "tabulated"
        if T >= temps[2]:
            return [2], "clamped" if T > temps[2] else "tabulated"
        return [0, 1, 2], "lagrange " + "/".join(f"{t:g}" for t in temps) + " K"
    if T <= temps[0]:
        return [0], "clamped" if T < temps[0] else "tabulated"
    if T >= temps[-1]:
        return [n - 1], "clamped" if T > temps[-1] else "tabulated"
    # selection sort of the distances, exactly as written in MACRTR (ties resolved the same way)
    bb = [abs(T - t) for t in temps]
    order = list(range(n))
    for i in range(n - 1):
        small = bb[i]
        for j in range(i + 1, n):
            if bb[j] < small:
                bb[i], bb[j] = bb[j], small
                order[i], order[j] = order[j], order[i]
                small = bb[i]
    if bb[0] < 0.1:
        return [order[0]], "tabulated"
    ist = min(order[:3])
    ist = min(ist, n - 3)
    idx = [ist, ist + 1, ist + 2]
    return idx, "lagrange " + "/".join(f"{temps[i]:g}" for i in idx) + " K"


def _interpolate(T, pts, arrays, log_rule=True):
    """MACRIN applied element-wise. pts: the 2 or 3 temperatures, arrays: matching data arrays."""
    if len(pts) == 2:
        grad = (T - pts[0]) / (pts[1] - pts[0])
        return arrays[0] + grad * (arrays[1] - arrays[0])
    a, b, c = pts
    A, B, C = arrays
    ca = (T - b) * (T - c) / ((a - b) * (a - c))
    cb = (T - a) * (T - c) / ((b - a) * (b - c))
    cc = (T - a) * (T - b) / ((c - a) * (c - b))
    out = ca * A + cb * B + cc * C
    if log_rule:  # "K" members: small positive elements in ln(sigma)
        m = (A * B * C > 0.0) & (A < 5.0e-3)
        if m.any():
            out[m] = np.exp(ca * np.log(A[m]) + cb * np.log(B[m]) + cc * np.log(C[m]))
    if T <= b:    # elements that are zero at the lower end of the interval holding T
        m = np.abs(A) < 1.0e-30
        out[m] = A[m] + (T - a) / (b - a) * (B[m] - A[m])
    else:
        m = np.abs(B) < 1.0e-30
        out[m] = B[m] + (T - b) / (c - b) * (C[m] - B[m])
    return out


def _numbers(element, tag):
    el = element.find(tag)
    return None if el is None or not el.text else np.array([float(v) for v in el.text.split(",")])


def _n2n_args(d):
    """sigma_n2n / chi_n2n keyword arguments of GroupIsotope from one tabulated file."""
    if d["sigma_n2n"] is None:
        return {}
    return dict(sigma_n2n=d["sigma_n2n"].tolist(), chi_n2n=d["chi_n2n"].tolist())


class SracLibrary:
    """The SRAC library installed by tools/srac/setup_srac_library.py.

    path   : folder holding index.json. Default: $MCMR_SRAC_DIR if set, else the copy installed
             with mcmr, else data/srac/library of a source checkout.
    strict : True raises when a temperature is outside an isotope's tabulated range, instead of
             clamping it with a warning (SRAC's behaviour).

    An entry is identified by (isotope, variant). variant=None is the free atom; other variants are
    bound thermal scattering ("H2O", "ZrH", "graphite", ...) or the metastable state ("m").
    Any temperature can be asked for; see the module docstring for how it is obtained.
    """

    def __init__(self, path=None, strict=False):
        self.path = os.path.abspath(path if path is not None else _default_directory())
        self.strict = bool(strict)
        index_file = os.path.join(self.path, "index.json")
        if not os.path.isfile(index_file):
            raise FileNotFoundError(f"{self.path} is not a SRAC library folder (no index.json). Install it with {_SETUP}")
        with open(index_file, encoding="utf-8") as fh:
            self._index = json.load(fh)
        version = self._index.get("format_version", 1 if "mcmr" in self._index else 0)
        if version < FORMAT_VERSION:
            raise RuntimeError(
                f"{self.path} holds an older SRAC library layout (format {version}); this mcmr needs "
                f"format {FORMAT_VERSION}. Rebuild it from the repository root with  {_SETUP} --force  "
                "and reinstall mcmr (pip install .)."
            )
        self.n_groups = int(self._index["mcmr"]["n_groups"])
        self.group_energy_bounds_eV = list(self._index["mcmr"]["group_energy_bounds_eV"])
        self._nuclides = self._index["nuclides"]
        self._data = {}    # file -> dict of arrays (tabulated data)
        self._cache = {}   # (key, T) -> (GroupIsotope, how)

    def __repr__(self):
        return (f"SracLibrary({self.path!r}, {len(self.isotopes())} isotopes, "
                f"{len(self._nuclides)} entries with variants, T = {min(self.temperatures):g}-"
                f"{max(self.temperatures):g} K tabulated)")

    # ------------------------------------------------------------------ #
    # Search
    # ------------------------------------------------------------------ #
    @property
    def temperatures(self):
        """Every temperature (K) tabulated for at least one entry, ascending. The grid of one
        isotope is given by temperature_grid()."""
        return sorted({round(t, 2) for v in self._nuclides.values() for t in v["temperatures_K"]})

    def temperature_grid(self, isotope, variant=None):
        """Temperatures (K) SRAC tabulates for one isotope/variant (thermal data)."""
        return [round(t, 2) for t in self._entry(isotope, variant)[1]["temperatures_K"]]

    def isotopes(self, element=None):
        """Names of every isotope, ordered by mass number; element="U" limits the list to that
        element (including its natural entry, if there is one)."""
        names = {v["name"] for v in self._nuclides.values()}
        if element is not None:
            symbol = canonical_isotope_name(element)
            names = {n for n in names if re.fullmatch(rf"{symbol}\d*", n)}

        def order(name):
            symbol, mass = re.fullmatch(r"([A-Za-z]+)(\d*)", name).groups()
            return symbol, int(mass or 0)

        return sorted(names, key=order)

    def variants(self, isotope=None):
        """For one isotope: the list of its variants (None = free atom).
        Without argument: {isotope: [variant, ...]} of every isotope that has one."""
        found = {}
        for entry in self._nuclides.values():
            found.setdefault(entry["name"], []).append(entry["variant"])
        if isotope is None:
            return {n: sorted(v for v in vs if v) for n, vs in found.items() if any(vs)}
        name = canonical_isotope_name(isotope)
        if name not in found:
            raise ValueError(f"{name}: not in the SRAC library")
        return sorted(found[name], key=lambda v: (v is not None, v or ""))

    def __contains__(self, isotope):
        try:
            name = canonical_isotope_name(isotope)
        except ValueError:
            return False
        return any(v["name"] == name for v in self._nuclides.values())

    def _entry(self, isotope, variant):
        name = canonical_isotope_name(isotope)
        key = name if variant is None else f"{name}_{variant}"
        if key not in self._nuclides:
            if name not in self:
                raise ValueError(f"{name}: not in the SRAC library")
            options = ", ".join(repr(v) for v in self.variants(name))
            raise ValueError(f"{name}: no variant {variant!r} in the SRAC library (options: {options})")
        return name, self._nuclides[key], key

    def info(self, isotope, T, variant=None):
        """How an entry is obtained at temperature T: SRAC ids, mass, tabulated grid, and
        'thermal' (e.g. "tabulated", "lagrange 700/800/1000 K", "clamped to 800 K")."""
        name, entry, key = self._entry(isotope, variant)
        temps = entry["temperatures_K"]
        idx, how = _select(float(T), temps)
        if how == "clamped":
            how = f"clamped to {temps[idx[0]]:g} K (outside the tabulated range {temps[0]:g}-{temps[-1]:g} K)"
        elif how == "tabulated":
            how = f"tabulated {temps[idx[0]]:g} K"
        return dict(name=name, variant=variant, T=float(T), thermal=how, tabulated_K=[round(t, 2) for t in temps],
                    srac_id=entry["srac_thermal"], srac_fast=entry["srac_fast"], srac_thermal=entry["srac_thermal"],
                    amass=entry["amass"], fissile=entry["fissile"],
                    files=[entry["files"][f"{temps[i]:.2f}"] for i in idx])

    # ------------------------------------------------------------------ #
    # Load data
    # ------------------------------------------------------------------ #
    def _read(self, relative):
        if relative not in self._data:
            path = os.path.join(self.path, relative)
            if not os.path.isfile(path):
                raise FileNotFoundError(f"{path} is missing; reinstall the library with {_SETUP} --force")
            el = ET.parse(path).getroot().find("isotope")
            d = {t: _numbers(el, t) for t in ("sigma_t", "sigma_s", "sigma_f", "nu", "chi_fission", "capture")}
            if d["capture"] is None:
                raise RuntimeError(f"{relative} has no <capture>: rebuild the library with {_SETUP} --force")
            d["chi_scatter"] = np.array([[float(v) for v in r.text.split(",")] for r in el.find("chi_scatter")])
            d["sigma_n2n"] = _numbers(el, "sigma_n2n")       # None: no (n,2n) data for this nuclide
            n2 = el.find("chi_n2n")
            d["chi_n2n"] = None if n2 is None else np.array([[float(v) for v in r.text.split(",")] for r in n2])
            d["name"] = el.get("name")
            self._data[relative] = d
        return self._data[relative]

    def isotope(self, name, T, variant=None):
        """Microscopic (barn) group data of one entry at temperature T (K), as a GroupIsotope.
        The returned object is cached and shared: don't modify it."""
        name, entry, key = self._entry(name, variant)
        T = float(T)
        if not T > 0:
            raise ValueError(f"{name}: temperature must be positive, got {T}")
        cached = self._cache.get((key, T))
        if cached is not None:
            return cached
        temps = entry["temperatures_K"]
        idx, how = _select(T, temps)
        if how == "clamped":
            upper = T > temps[-1]
            message = (f"{key} at {T:g} K: outside the SRAC temperature range {temps[0]:g}-{temps[-1]:g} K; "
                       f"thermal data of {temps[idx[0]]:g} K used")
            if self.strict:
                raise ValueError(message + " (strict=True)")
            if upper or T < temps[0] - 1.0:      # SRAC warns below the range only beyond 1 K
                warnings.warn(message, stacklevel=2)
        data = [self._read(entry["files"][f"{temps[i]:.2f}"]) for i in idx]
        if len(data) == 1:
            d = data[0]
            iso = GroupIsotope(d["name"], d["sigma_t"].tolist(), d["sigma_s"].tolist(), d["sigma_f"].tolist(),
                               d["nu"].tolist(), chi_fission=None if d["chi_fission"] is None else d["chi_fission"].tolist(),
                               chi_scatter=d["chi_scatter"].tolist(), **_n2n_args(d))
        else:
            iso = self._interpolated(T, [temps[i] for i in idx], data)
        self._cache[(key, T)] = iso
        return iso

    def _interpolated(self, T, pts, data):
        th = slice(_NGF, self.n_groups)
        base = data[0]
        tot, cap, fis, nu = (_interpolate(T, pts, [d[k][th] for d in data]) for k in ("sigma_t", "capture", "sigma_f", "nu"))
        matrix = _interpolate(T, pts, [d["chi_scatter"][th, th] for d in data])
        up_cols = _interpolate(T, pts, [d["chi_scatter"][th, _UP] for d in data])
        up_sum = _interpolate(T, pts, [d["chi_scatter"][th, _UP].sum(axis=1) for d in data])
        # SRAC interpolates the up-scatter as one total; keep that total, split as element-wise
        np.clip(up_cols, 0.0, None, out=up_cols)
        split = up_cols.sum(axis=1)
        scale = np.divide(np.clip(up_sum, 0.0, None), split, out=np.zeros_like(split), where=split > 0)
        up_cols *= scale[:, None]
        np.clip(matrix, 0.0, None, out=matrix)

        sigma_t, sigma_f, nus = base["sigma_t"].copy(), base["sigma_f"].copy(), base["nu"].copy()
        sigma_s = base["sigma_s"].copy()
        chi = base["chi_scatter"].copy()
        sigma_t[th], sigma_f[th], nus[th] = tot, np.clip(fis, 0.0, None), np.clip(nu, 0.0, None)
        # SRAC renormalises each row to sigma_t - sigma_c - sigma_f; MCMR normalises the row itself
        # (n,2n) only exists in the fast groups, so the thermal rows need no n2n term
        sigma_s[th] = np.clip(tot - cap - fis, 0.0, None)
        n2n = base["sigma_n2n"] if base["sigma_n2n"] is not None else 0.0
        sigma_s = np.minimum(sigma_s, sigma_t - sigma_f - n2n)
        chi[th, th] = matrix
        chi[th, _UP] = up_cols
        empty = (chi[th].sum(axis=1) <= 0) & (sigma_s[th] > 0)
        if empty.any():
            raise ValueError(f"{base['name']} at {T:g} K: empty scattering row after interpolation")
        return GroupIsotope(base["name"], sigma_t.tolist(), sigma_s.tolist(), sigma_f.tolist(), nus.tolist(),
                            chi_fission=None if base["chi_fission"] is None else base["chi_fission"].tolist(),
                            chi_scatter=chi.tolist(), **_n2n_args(base))

    def load(self, isotopes, T=None, bound=None):
        """Return a MaterialLibrary holding only the requested isotopes, for inspecting or
        exporting data. One entry per isotope name.

            lib.load(["U235", "U238"], T=900)
            lib.load(["H1", "O16"], T=600, bound={"H1": "H2O"})
            lib.load({"U235": 900, "H1": (600, "H2O")})

        World.run() does NOT need this: pass the SracLibrary itself.
        """
        bound = {canonical_isotope_name(k): v for k, v in (bound or {}).items()}
        if isinstance(isotopes, dict):
            if T is not None or bound:
                raise ValueError("with a dict, give temperature and variant inside the dict")
            specs = [(n, *(s if isinstance(s, (tuple, list)) else (s, None))) for n, s in isotopes.items()]
        else:
            if T is None:
                raise ValueError("T is required")
            names = [canonical_isotope_name(n) for n in isotopes]
            unused = set(bound) - set(names)
            if unused:
                raise ValueError(f"bound lists isotope(s) not requested: {', '.join(sorted(unused))}")
            specs = [(n, T, bound.get(n)) for n in names]

        lib = MaterialLibrary()
        for name, temperature, variant in specs:
            iso = self.isotope(name, temperature, variant)
            if iso.name in lib.isotopes:
                raise ValueError(f"{iso.name} requested more than once")
            lib.add_isotope(iso.name, iso.sigma_t, iso.sigma_s, iso.sigma_f, iso.nu,
                            iso.chi_fission, iso.chi_scatter, iso.sigma_n2n, iso.chi_n2n)
        return lib
