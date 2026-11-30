"""SracLibrary -- read the converted SRAC public library (ENDF/B-VII.0, 107 groups).

    lib = mcmr.SracLibrary()                      # finds the installed library
    world.add_mixture("fuel",  {"U235": .., "U238": .., "O16": ..}, T=900)
    world.add_mixture("water", {"H1": .., "O16": ..}, T=600, bound={"H1": "H2O"})
    world.run(N=5000, mode="group", n_gen=60, group_materials=lib)

run() reads only the (isotope, temperature, variant) combinations the world uses.

The data are INFINITE DILUTION (no resonance self-shielding): see data/srac/README.md.
"""
import json
import os
import re
import warnings
import xml.etree.ElementTree as ET

from .group_material import GroupIsotope, MaterialLibrary, canonical_isotope_name

__all__ = ["SracLibrary"]

ENV_VAR = "MCMR_SRAC_DIR"
_T_TOLERANCE = 0.5  # K: T=293 or 293.6 both mean the library built at 293.15 K
_NAME_RE = re.compile(rb'<isotope name="([^"]+)">')
_END_TAG = b"</isotope>"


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
        "    python3 tools/srac/setup_srac_library.py\n"
        "then reinstall mcmr (pip install .), or pass SracLibrary(path), or set the environment variable "
        f"{ENV_VAR} to the folder that holds index.json. Looked in: {', '.join(candidates)}"
    )


def _parse_isotope(element):
    def numbers(tag):
        el = element.find(tag)
        return None if el is None else [float(v) for v in el.text.split(",")]

    matrix = element.find("chi_scatter")
    rows = None if matrix is None else [[float(v) for v in r.text.split(",")] for r in matrix.findall("row")]
    return GroupIsotope(
        element.get("name"), numbers("sigma_t"), numbers("sigma_s"), numbers("sigma_f"), numbers("nu"),
        chi_fission=numbers("chi_fission"), chi_scatter=rows,
    )


class SracLibrary:
    """Lazy access to a folder written by an older tools/srac/build_srac_library.py (per-temperature layout).

    path : folder holding index.json. Default: $MCMR_SRAC_DIR if set, else the
           copy installed with mcmr, else data/srac/library of a source checkout.

    An entry is identified by (isotope, temperature, variant). variant=None is
    the free atom; other variants are bound thermal scattering ("H2O", "ZrH",
    "graphite", ...) or the metastable state ("m"). Temperatures are NOT
    interpolated here: only the temperatures the folder was built at exist.
    """

    def __init__(self, path=None):
        self.path = os.path.abspath(path if path is not None else _default_directory())
        index_file = os.path.join(self.path, "index.json")
        if not os.path.isfile(index_file):
            raise FileNotFoundError(f"{self.path} is not a SRAC library folder (no index.json)")
        with open(index_file, encoding="utf-8") as fh:
            self._index = json.load(fh)
        if "n_groups" not in self._index and "mcmr" in self._index:
            raise RuntimeError(
                f"{self.path} holds the new SRAC library layout (mcmr/<isotope>/T<temperature>K.xml, "
                "installed by tools/srac/setup_srac_library.py). This version of SracLibrary still reads "
                "the previous per-temperature layout and has not been updated yet; use "
                "mcmr.MaterialLibrary.load('<library>/mcmr/<isotope>/T<temperature>K.xml') meanwhile."
            )
        self.n_groups = int(self._index["n_groups"])
        self.group_energy_bounds_eV = list(self._index["group_energy_bounds_eV"])
        self._temps = {float(t): t for t in self._index["files"]}
        self._files = {}  # file -> (bytes, {isotope name: (start, end)})
        self._cache = {}  # (file, isotope name) -> GroupIsotope

    def __repr__(self):
        temps = ", ".join(f"{t:g}" for t in self.temperatures)
        return f"SracLibrary({self.path!r}, {len(self.isotopes())} isotopes, T = {temps} K)"

    # ------------------------------------------------------------------ #
    # Search
    # ------------------------------------------------------------------ #
    @property
    def temperatures(self):
        """Temperatures (K) available in this folder, ascending."""
        return sorted(self._temps)

    def isotopes(self, element=None):
        """Names of every isotope, ordered by mass number; element="U" limits
        the list to that element (including its natural entry, if there is one)."""
        names = {v["name"] for v in self._index["nuclides"].values()}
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
        for entry in self._index["nuclides"].values():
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
        return any(v["name"] == name for v in self._index["nuclides"].values())

    def _temperature_key(self, T):
        best = min(self._temps, key=lambda t: abs(t - float(T)))
        if abs(best - float(T)) > _T_TOLERANCE:
            raise ValueError(
                f"no SRAC data at T = {float(T):g} K (available: {', '.join(f'{t:g}' for t in self.temperatures)}); "
                "only tabulated temperatures are available"
            )
        return self._temps[best]

    def _entry(self, isotope, variant):
        name = canonical_isotope_name(isotope)
        key = name if variant is None else f"{name}[{variant}]"
        if key not in self._index["nuclides"]:
            if name not in self:
                raise ValueError(f"{name}: not in the SRAC library")
            options = ", ".join(repr(v) for v in self.variants(name))
            raise ValueError(f"{name}: no variant {variant!r} in the SRAC library (options: {options})")
        return name, self._index["nuclides"][key]

    def info(self, isotope, T, variant=None):
        """Metadata of one entry: SRAC id, mass, how the thermal range was
        obtained at this temperature (e.g. "tabulated", "clamped to 800 K"), ..."""
        name, entry = self._entry(isotope, variant)
        t_key = self._temperature_key(T)
        data = dict(entry["per_T"][t_key])
        data.update(name=name, variant=variant, T=float(t_key), srac_id=entry["srac_id"],
                    amass=entry["amass"], fissile=entry["fissile"], thermal_grid_K=list(entry["thermal_grid_K"]))
        return data

    # ------------------------------------------------------------------ #
    # Load data
    # ------------------------------------------------------------------ #
    def _read(self, relative):
        """Read one XML file once and record where each isotope block lies, so
        that only the requested blocks are ever parsed."""
        if relative not in self._files:
            with open(os.path.join(self.path, relative), "rb") as fh:
                raw = fh.read()
            spans = {}
            for match in _NAME_RE.finditer(raw):
                end = raw.find(_END_TAG, match.end())
                if end < 0:
                    raise ValueError(f"{relative}: truncated file")
                spans[match.group(1).decode()] = (match.start(), end + len(_END_TAG))
            self._files[relative] = (raw, spans)
        return self._files[relative]

    def isotope(self, name, T, variant=None):
        """Microscopic (barn) group data of one entry, as a GroupIsotope.
        The returned object is cached and shared: don't modify it."""
        name, entry = self._entry(name, variant)
        t_key = self._temperature_key(T)
        record = entry["per_T"][t_key]
        thermal = record["thermal"]
        # nuclides tabulated at one temperature only are normal and not worth a warning each
        grid = entry["thermal_grid_K"]
        outside = not min(grid) - _T_TOLERANCE <= float(t_key) <= max(grid) + _T_TOLERANCE
        if len(grid) > 1 and outside:
            warnings.warn(
                f"{name}{'' if variant is None else f'[{variant}]'} at {float(t_key):g} K: "
                f"thermal data {thermal} (outside the SRAC temperature grid)",
                stacklevel=2,
            )
        relative = record["file"]
        if (relative, name) not in self._cache:
            raw, spans = self._read(relative)
            if name not in spans:
                raise ValueError(f"{relative}: no data for {name} (index.json and files disagree)")
            start, end = spans[name]
            self._cache[relative, name] = _parse_isotope(ET.fromstring(raw[start:end]))
        return self._cache[relative, name]

    def load(self, isotopes, T=None, bound=None):
        """Return a MaterialLibrary holding only the requested isotopes, for
        inspecting or exporting data. One entry per isotope name.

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
                            iso.chi_fission, iso.chi_scatter)
        return lib
