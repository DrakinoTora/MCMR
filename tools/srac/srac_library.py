"""
srac_library.py -- pick isotopes from the converted SRAC public library (data/srac/library).

The library files are ordinary mcmr.MaterialLibrary XML. For one temperature and free atoms,
no helper is needed:

    lib = mcmr.MaterialLibrary.load("data/srac/library/T0600.0K/isotopes.xml")

This helper only covers the cases one file cannot: isotopes at DIFFERENT temperatures in the
same run, and variants (bound thermal scattering such as H in H2O, metastable states):

    from srac_library import load_srac
    lib = load_srac("data/srac/library", {
        "U235": 900, "U238": 900,          # free atom at 900 K
        "O16": 600,
        "Zr": 600,                         # natural zirconium
        "H1": (600, "H2O"),                # H bound in light water
    })

MCMR keeps ONE entry per isotope name, so an isotope can appear at only one temperature and one
variant per run (e.g. O16 in fuel and in water share the same data).
"""
import json
import os

from mcmr import MaterialLibrary
from mcmr.group_material import canonical_isotope_name

_cache = {}


def _load(path):
    if path not in _cache:
        _cache[path] = MaterialLibrary.load(path)
    return _cache[path]


def available(libdir):
    """{temperature (K): file} prebuilt in libdir, and the list of variant keys."""
    idx = json.load(open(os.path.join(libdir, "index.json")))
    variants = sorted(k for k, v in idx["nuclides"].items() if v["variant"])
    return {float(t): f for t, f in idx["files"].items()}, variants


def load_srac(libdir, isotopes):
    """isotopes: {name: T} or {name: (T, variant)}; returns a MaterialLibrary with only these isotopes."""
    idx = json.load(open(os.path.join(libdir, "index.json")))
    temps = {float(t): t for t in idx["files"]}
    lib = MaterialLibrary()
    for raw, spec in isotopes.items():
        T, variant = (spec, None) if not isinstance(spec, (tuple, list)) else spec
        name = canonical_isotope_name(raw)
        match = [k for k in temps if abs(k - float(T)) < 1e-6]
        if not match:
            raise ValueError(f"{name}: no library built at {T} K (available: {sorted(temps)}); "
                             f"build it with tools/srac/build_srac_library.py --temps {T}")
        key = name if variant is None else f"{name}[{variant}]"
        if key not in idx["nuclides"]:
            opts = sorted(k for k in idx["nuclides"] if k.split("[")[0] == name)
            raise ValueError(f"{key}: not in the SRAC library (options for {name}: {opts})")
        rel = idx["nuclides"][key]["per_T"][temps[match[0]]]["file"]
        src = _load(os.path.join(libdir, rel)).isotopes[name]
        lib.add_isotope(name, src.sigma_t, src.sigma_s, src.sigma_f, src.nu, src.chi_fission, src.chi_scatter)
    return lib
