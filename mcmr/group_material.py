import math
import re
import xml.etree.ElementTree as ET
from ._mcmr_cpp import canonical_material_name

__all__ = ["GroupMaterial", "GroupIsotope", "MaterialLibrary", "canonical_isotope_name"]

_ISOTOPE_RE = re.compile(r"^([A-Za-z]+)[-_]?(\d{1,3})$")


def canonical_isotope_name(name):
    """Resolve an isotope name to its canonical spelling.

    Accepted: <element><mass number>, with an optional "-" or "_" between them
    and any letter case -- "U235", "U-235", "u235", "uranium-235" all give
    "U235". The element part is resolved through the same lookup as every
    other material name (canonical_material_name), so symbols and English
    names both work. A plain element ("U", "fluorine") is also accepted and
    means the NATURAL element; it resolves to its symbol ("U", "F").

    Anything else raises ValueError -- a typo fails here, early, instead of
    silently becoming a different nuclide.
    """
    if not isinstance(name, str):
        raise ValueError(f"isotope name must be a string, got {type(name).__name__}")
    text = name.strip()
    try:
        m = _ISOTOPE_RE.match(text)
        if m:
            mass_number = int(m.group(2))
            if not 1 <= mass_number <= 300:
                raise ValueError(f"mass number {mass_number} is out of range 1..300")
            return f"{canonical_material_name(m.group(1))}{mass_number}"
        return canonical_material_name(text)
    except ValueError as exc:
        raise ValueError(
            f"isotope name {name!r} not recognized ({exc}). Use <element><mass number> such as "
            "U235, U-235 or Li6, or a plain element such as Fe or F (the natural element)."
        ) from None


class GroupMaterial:
    """Multi-group (discretized energy) cross-section data for ONE material.

    `name` can be ANY chemical element, by symbol or English name, in any
    letter case -- "U", "u", "uranium", "Fe", "besi", "iron", etc. It is
    resolved to the element's canonical symbol (e.g. "U", "Fe") right here,
    through the SAME lookup the C++ engine uses internally
    (see get_material_info() in src/material.cpp, exposed to Python as
    canonical_material_name()). This is the single source of truth for
    aliases: nothing else in this file, or in World._run_group(), keeps its
    own copy of the alias table, so a GroupMaterial and the material_matrix
    cell it's meant for always line up in the end, no matter which spelling
    either one used.

    Every sigma here is MACROSCOPIC (units 1/length, e.g. cm^-1): it is used
    as-is for the distance to collision. For nuclide data that gets combined
    into mixtures (microscopic, in barn), see GroupIsotope.

    Number of groups (n_groups) is inferred from len(sigma_t) -- there is no
    separate "how many groups" parameter to keep in sync by hand.

        Fe = GroupMaterial(
            name="Fe",
            sigma_t=[0.5, 0.2, 0.1],
            sigma_s=[0.3, 0.1, 0.06],
            sigma_f=[0.001, 0.0005, 0.00001],   # optional, default 0 (no fission)
            nu=[2.7, 2.5, 2.3],                 # optional, default 0
            chi_fission=[0.8, 0.2, 0.0],        # optional, see below
            chi_scatter=[[0.6, 0.3, 0.1],       # optional, see below
                         [0.0, 0.7, 0.3],
                         [0.0, 0.0, 1.0]],
        )

    chi_fission is the fission spectrum: the probability that a neutron born
    from a fission in this material lands in each group. It has one entry per
    group and does NOT depend on the group of the neutron that caused the
    fission. It is normalized internally, so the entries only need to be
    non-negative with a positive sum -- [4, 1, 0] means exactly the same as
    [0.8, 0.2, 0.0]. Every child of a fission draws its own group from it.
    Left out (None or []), fission children inherit the group of the neutron
    that fissioned.

    chi_scatter is the scattering matrix: an n_groups x n_groups list of lists
    (or 2-D array) whose entry [i][j] is the probability that a neutron which
    scatters while in group i continues in group j. So the ROW is the group
    before the scatter and the COLUMN the group after it: the top row is what
    happens after a scatter out of group 0, the next row out of group 1, and so
    on. Every row is normalized on its own, so rows only need non-negative
    entries and a positive sum (different rows may have different totals).
    Nothing forces a direction: which entries are down- or up-scatter is
    decided entirely by the matrix. The row sums do NOT set how often a
    scatter happens -- that is still sigma_s[g]; the row only says where the
    neutron goes. A row of all zeros is accepted only for a group with
    sigma_s[g] == 0 (that group never scatters, so the row is never used).
    Left out (None or []), a scatter out of group g lands uniformly in groups
    0..g.

    sigma_n2n / chi_n2n describe the (n,2n) reaction, a reaction of its own
    (NOT part of sigma_s): one neutron in, two out. sigma_n2n[g] is the
    reaction cross section (counted once per reaction, not per neutron).
    chi_n2n has the same layout as chi_scatter (row = group before, column =
    group after, every row normalized on its own); the group of EACH of the
    two outgoing neutrons is drawn from row g independently, so a production
    matrix (2 x the reaction) and a normalized one mean the same thing. Both
    are optional; left out, sigma_n2n is zero (no (n,2n)). chi_n2n is required
    as soon as some sigma_n2n[g] > 0, and its row g must then have a positive
    sum.

    Absorption is implicit: sigma_a[g] = sigma_t[g] - sigma_s[g] - sigma_f[g] - sigma_n2n[g],
    for every group it must be >= 0 (sigma_s + sigma_f + sigma_n2n can't exceed sigma_t).
    """

    @staticmethod
    def _canonical_name(name):
        # hook: GroupIsotope overrides this with the isotope naming rules
        return canonical_material_name(name)

    def __init__(self, name, sigma_t, sigma_s, sigma_f=None, nu=None, chi_fission=None, chi_scatter=None,
                 sigma_n2n=None, chi_n2n=None):
        name = self._canonical_name(name)  # raises ValueError early if unknown
        sigma_t = list(sigma_t)
        sigma_s = list(sigma_s)
        n_groups = len(sigma_t)

        if n_groups == 0:
            raise ValueError(f"{name}: sigma_t can't be empty")
        if len(sigma_s) != n_groups:
            raise ValueError(f"{name}: sigma_s must have {n_groups} elements (same as sigma_t), got {len(sigma_s)}")

        sigma_f = list(sigma_f) if sigma_f is not None else [0.0] * n_groups
        nu = list(nu) if nu is not None else [0.0] * n_groups
        if len(sigma_f) != n_groups:
            raise ValueError(f"{name}: sigma_f must have {n_groups} elements, got {len(sigma_f)}")
        if len(nu) != n_groups:
            raise ValueError(f"{name}: nu must have {n_groups} elements, got {len(nu)}")

        # sigma_n2n: None / [] = no (n,2n). Kept as None (not zeros) so "absent" survives a round trip.
        if sigma_n2n is not None:
            sigma_n2n = [float(v) for v in sigma_n2n]
        if not sigma_n2n:
            sigma_n2n = None
        elif len(sigma_n2n) != n_groups:
            raise ValueError(f"{name}: sigma_n2n must have {n_groups} elements, got {len(sigma_n2n)}")
        n2n = sigma_n2n if sigma_n2n is not None else [0.0] * n_groups

        for g in range(n_groups):
            if sigma_t[g] < 0 or sigma_s[g] < 0 or sigma_f[g] < 0 or n2n[g] < 0:
                raise ValueError(f"{name}: sigma values can't be negative (group {g})")
            if not math.isfinite(n2n[g]):
                raise ValueError(f"{name}: sigma_n2n must be finite (group {g}: {n2n[g]})")
            if sigma_s[g] + sigma_f[g] + n2n[g] > sigma_t[g] * (1 + 1e-9) + 1e-12:
                raise ValueError(
                    f"{name}: sigma_s + sigma_f + sigma_n2n exceeds sigma_t at group {g} "
                    f"({sigma_s[g]} + {sigma_f[g]} + {n2n[g]} > {sigma_t[g]})"
                )
            if nu[g] < 0:
                raise ValueError(f"{name}: nu can't be negative (group {g})")

        # chi_fission: None / [] = not given (children keep the parent's group).
        # The raw weights are kept as the caller typed them (so save/load round-trips
        # exactly); normalization happens in the C++ engine.
        if chi_fission is not None:
            chi_fission = [float(c) for c in chi_fission]
        if not chi_fission:
            chi_fission = None
        else:
            if len(chi_fission) != n_groups:
                raise ValueError(f"{name}: chi_fission must have {n_groups} elements (one per group), got {len(chi_fission)}")
            for g, c in enumerate(chi_fission):
                if not math.isfinite(c) or c < 0:
                    raise ValueError(f"{name}: chi_fission must be finite and non-negative (group {g}: {c})")
            if sum(chi_fission) <= 0:
                raise ValueError(f"{name}: chi_fission must have a positive sum (can't normalize all zeros)")

        # chi_scatter: None / [] = not given (uniform over groups 0..g). Raw rows are kept as
        # typed (so save/load round-trips exactly); normalization happens in the C++ engine.
        if chi_scatter is not None:
            try:
                chi_scatter = [[float(v) for v in row] for row in chi_scatter]
            except TypeError:
                raise ValueError(
                    f"{name}: chi_scatter must be an n_groups x n_groups matrix (a list of lists), "
                    f"e.g. [[0.5, 0.5], [0.0, 1.0]] for 2 groups"
                ) from None
        if not chi_scatter:
            chi_scatter = None
        else:
            if len(chi_scatter) != n_groups:
                raise ValueError(
                    f"{name}: chi_scatter must have {n_groups} rows (one per group before the scatter), got {len(chi_scatter)}"
                )
            for i, row in enumerate(chi_scatter):
                if len(row) != n_groups:
                    raise ValueError(f"{name}: chi_scatter row {i} must have {n_groups} elements, got {len(row)}")
                for j, v in enumerate(row):
                    if not math.isfinite(v) or v < 0:
                        raise ValueError(f"{name}: chi_scatter must be finite and non-negative (row {i}, column {j}: {v})")
                if sum(row) <= 0 and sigma_s[i] > 0:
                    raise ValueError(
                        f"{name}: chi_scatter row {i} sums to zero, but sigma_s[{i}] = {sigma_s[i]} > 0 "
                        f"(a neutron scattering out of group {i} would have nowhere to go)"
                    )

        # chi_n2n: same shape rules as chi_scatter; needed only where sigma_n2n > 0
        if chi_n2n is not None:
            try:
                chi_n2n = [[float(v) for v in row] for row in chi_n2n]
            except TypeError:
                raise ValueError(f"{name}: chi_n2n must be an n_groups x n_groups matrix (a list of lists)") from None
        if not chi_n2n:
            chi_n2n = None
            if sigma_n2n is not None and any(v > 0 for v in sigma_n2n):
                raise ValueError(f"{name}: sigma_n2n > 0 needs chi_n2n (where the two outgoing neutrons go)")
        else:
            if len(chi_n2n) != n_groups:
                raise ValueError(f"{name}: chi_n2n must have {n_groups} rows (one per group before the reaction), "
                                 f"got {len(chi_n2n)}")
            for i, row in enumerate(chi_n2n):
                if len(row) != n_groups:
                    raise ValueError(f"{name}: chi_n2n row {i} must have {n_groups} elements, got {len(row)}")
                for j, v in enumerate(row):
                    if not math.isfinite(v) or v < 0:
                        raise ValueError(f"{name}: chi_n2n must be finite and non-negative (row {i}, column {j}: {v})")
                if sum(row) <= 0 and n2n[i] > 0:
                    raise ValueError(f"{name}: chi_n2n row {i} sums to zero, but sigma_n2n[{i}] = {n2n[i]} > 0")

        self.name = name
        self.sigma_t = sigma_t
        self.sigma_s = sigma_s
        self.sigma_f = sigma_f
        self.nu = nu
        self.chi_fission = chi_fission
        self.chi_scatter = chi_scatter
        self.sigma_n2n = sigma_n2n
        self.chi_n2n = chi_n2n
        self.n_groups = n_groups


class GroupIsotope(GroupMaterial):
    """Multi-group data of ONE nuclide (or natural element), MICROSCOPIC (barn).

    Same arguments, same validation and same meaning of chi_fission /
    chi_scatter / nu as GroupMaterial -- the only differences are the naming
    rules (see canonical_isotope_name: "U235", "U-235", "Li6", or a plain
    element such as "F") and the units: sigma_t / sigma_s / sigma_f are in
    BARN per atom. They only become usable cross sections once an isotope is
    placed in a mixture with an atom density:

        Sigma[1/cm] = N[atoms/(barn*cm)] * sigma[barn]

    (see World.add_mixture). nu and the chi_* weights are not scaled by
    density.
    """

    @staticmethod
    def _canonical_name(name):
        return canonical_isotope_name(name)


class MaterialLibrary:
    """Container for several GroupMaterial definitions, saved/loaded as ONE XML file.

        lib = MaterialLibrary()
        lib.add_material(name="Fe", sigma_t=[...], sigma_s=[...])
        lib.add_material(name="C",  sigma_t=[...], sigma_s=[...])
        lib.export("materials.xml")          # single file, every material inside

        lib2 = MaterialLibrary.load("materials.xml")

    Every material added must have the SAME number of groups as the ones
    already in the library (the whole system needs one consistent group
    structure) -- checked immediately in add_material(), not later at run().

    A library also holds ISOTOPES (microscopic data, barn), used by the
    mixtures a World defines with World.add_mixture():

        lib.add_isotope("U235", sigma_t=[...], sigma_s=[...], sigma_f=[...], nu=[...])
        lib.add_isotope("U238", sigma_t=[...], sigma_s=[...])

    Isotopes share the library's group structure with the materials, and are
    saved in the same XML file.
    """

    def __init__(self):
        self.materials = {}  # name -> GroupMaterial (macroscopic)
        self.isotopes = {}   # canonical isotope name -> GroupIsotope (microscopic, barn)
        self.n_groups = None

    def _check_groups(self, entry):
        if self.n_groups is None:
            self.n_groups = entry.n_groups
        elif entry.n_groups != self.n_groups:
            raise ValueError(
                f"'{entry.name}' has {entry.n_groups} groups, but this library already uses "
                f"{self.n_groups} groups -- every material and isotope must share the same group structure"
            )

    def add_isotope(self, name, sigma_t, sigma_s, sigma_f=None, nu=None, chi_fission=None, chi_scatter=None,
                    sigma_n2n=None, chi_n2n=None):
        """Add microscopic (barn) group data for one nuclide. See GroupIsotope."""
        gi = GroupIsotope(name, sigma_t, sigma_s, sigma_f, nu, chi_fission, chi_scatter, sigma_n2n, chi_n2n)
        self._check_groups(gi)
        self.isotopes[gi.name] = gi  # keyed by the CANONICAL name
        return self  # chainable

    def add_material(self, name, sigma_t, sigma_s, sigma_f=None, nu=None, chi_fission=None, chi_scatter=None,
                     sigma_n2n=None, chi_n2n=None):
        gm = GroupMaterial(name, sigma_t, sigma_s, sigma_f, nu, chi_fission, chi_scatter, sigma_n2n, chi_n2n)
        self._check_groups(gm)
        self.materials[gm.name] = gm  # keyed by the CANONICAL name, not necessarily what the caller typed
        return self  # chainable

    def __contains__(self, name):
        try:
            name = canonical_material_name(name)
        except ValueError:
            return False  # not a material MCMR recognizes at all -> definitely not in here
        return name in self.materials

    def __getitem__(self, name):
        return self.materials[canonical_material_name(name)]

    # ------------------------------------------------------------------ #
    # Save / load to XML -- one file holds every material
    # ------------------------------------------------------------------ #
    def export(self, filename):
        root = ET.Element("mcmr_group_materials")
        root.set("n_groups", str(self.n_groups or 0))

        # <material> = macroscopic data, <isotope> = microscopic (barn) data;
        # same child elements for both
        for tag, entries in (("material", self.materials), ("isotope", self.isotopes)):
            for gm in entries.values():
                m_el = ET.SubElement(root, tag)
                m_el.set("name", gm.name)
                ET.SubElement(m_el, "sigma_t").text = ",".join(map(str, gm.sigma_t))
                ET.SubElement(m_el, "sigma_s").text = ",".join(map(str, gm.sigma_s))
                ET.SubElement(m_el, "sigma_f").text = ",".join(map(str, gm.sigma_f))
                ET.SubElement(m_el, "nu").text = ",".join(map(str, gm.nu))
                if gm.chi_fission is not None:  # only written when given, so "absent" survives a round trip
                    ET.SubElement(m_el, "chi_fission").text = ",".join(map(str, gm.chi_fission))
                if gm.chi_scatter is not None:  # one <row> per group before the scatter (row 0 first)
                    cs_el = ET.SubElement(m_el, "chi_scatter")
                    for row in gm.chi_scatter:
                        ET.SubElement(cs_el, "row").text = ",".join(map(str, row))
                if gm.sigma_n2n is not None:  # only written when given (files without (n,2n) stay unchanged)
                    ET.SubElement(m_el, "sigma_n2n").text = ",".join(map(str, gm.sigma_n2n))
                if gm.chi_n2n is not None:
                    n2_el = ET.SubElement(m_el, "chi_n2n")
                    for row in gm.chi_n2n:
                        ET.SubElement(n2_el, "row").text = ",".join(map(str, row))

        tree = ET.ElementTree(root)
        ET.indent(tree, space="  ")
        tree.write(filename, xml_declaration=True, encoding="UTF-8")
        return filename

    @classmethod
    def load(cls, filename):
        tree = ET.parse(filename)
        root = tree.getroot()

        lib = cls()
        # files saved before isotopes existed simply have no <isotope> elements
        for m_el in list(root.findall("material")) + list(root.findall("isotope")):
            is_isotope = m_el.tag == "isotope"
            name = m_el.get("name")
            sigma_t = [float(v) for v in m_el.find("sigma_t").text.split(",") if v]
            sigma_s = [float(v) for v in m_el.find("sigma_s").text.split(",") if v]
            sf_el = m_el.find("sigma_f")
            nu_el = m_el.find("nu")
            sigma_f = [float(v) for v in sf_el.text.split(",") if v] if sf_el is not None and sf_el.text else None
            nu = [float(v) for v in nu_el.text.split(",") if v] if nu_el is not None and nu_el.text else None
            chi_el = m_el.find("chi_fission")  # optional: files saved before chi_fission existed have none
            chi_fission = [float(v) for v in chi_el.text.split(",") if v] if chi_el is not None and chi_el.text else None
            cs_el = m_el.find("chi_scatter")  # optional: files saved before chi_scatter existed have none
            chi_scatter = None
            if cs_el is not None:
                rows = [[float(v) for v in r.text.split(",") if v] for r in cs_el.findall("row") if r.text]
                chi_scatter = rows or None
            n2_el = m_el.find("sigma_n2n")  # optional: files saved before (n,2n) existed have none
            sigma_n2n = [float(v) for v in n2_el.text.split(",") if v] if n2_el is not None and n2_el.text else None
            cn_el = m_el.find("chi_n2n")
            chi_n2n = None
            if cn_el is not None:
                rows = [[float(v) for v in r.text.split(",") if v] for r in cn_el.findall("row") if r.text]
                chi_n2n = rows or None
            add = lib.add_isotope if is_isotope else lib.add_material
            add(name=name, sigma_t=sigma_t, sigma_s=sigma_s, sigma_f=sigma_f, nu=nu,
                chi_fission=chi_fission, chi_scatter=chi_scatter, sigma_n2n=sigma_n2n, chi_n2n=chi_n2n)

        return lib
