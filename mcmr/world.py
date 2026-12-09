import math
import numbers
import re
import xml.etree.ElementTree as ET

from .group_material import canonical_isotope_name
from .srac import SracLibrary

__all__ = ["World"]

_MIXTURE_NAME_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_-]*$")

# Densest ordinary matter is ~0.13-0.18 atoms/(barn*cm), so a TOTAL above this
# can only be a unit mistake (typically atoms/cm^3 typed where atoms/(barn*cm)
# is expected: multiply by 1e-24 to convert).
_MAX_TOTAL_ATOM_DENSITY = 1.0


def _validate_mixture(name, components, existing_names=()):
    """Validate one mixture definition and return its components with
    canonical isotope names ({"U235": 0.2, ...}, atoms/(barn*cm)).

    Shared by World.add_mixture and Geometry.add_mixture, so both reject
    exactly the same mistakes. `existing_names` are the mixture names already
    defined (names are case-insensitive).
    """
    from ._mcmr_cpp import canonical_material_name

    if not isinstance(name, str) or not _MIXTURE_NAME_RE.match(name):
        raise ValueError(
            f"invalid mixture name {name!r}: use letters, digits, '_' or '-', starting with a letter "
            "(no spaces or commas -- the name is stored in comma-separated XML rows)"
        )
    if name.lower() in {n.lower() for n in existing_names}:
        raise ValueError(f"mixture {name!r} is already defined (mixture names are case-insensitive)")

    # A mixture may take over an element's SYMBOL ("U" then replaces element U in
    # this world, whichever way a cell spells it) but not its other names:
    # "uranium" as a mixture name would shadow only that one spelling.
    try:
        symbol = canonical_material_name(name)
    except ValueError:
        symbol = None
    if symbol is not None and symbol.lower() != name.lower():
        raise ValueError(
            f"mixture name {name!r} is another spelling of the element {symbol}. "
            f"Use {symbol!r} (to replace that element in this world) or a different name."
        )

    if not isinstance(components, dict) or not components:
        raise ValueError(f"mixture {name!r} needs a non-empty dict of {{isotope: atom density}}")

    canonical = {}
    for isotope, density in components.items():
        key = canonical_isotope_name(isotope)
        if key in canonical:
            raise ValueError(f"mixture {name!r} lists isotope {key} more than once (e.g. 'U235' and 'U-235')")
        if isinstance(density, bool) or not isinstance(density, numbers.Real):
            raise ValueError(f"mixture {name!r}: density of {key} must be a number, got {density!r}")
        value = float(density)
        if not math.isfinite(value) or value <= 0:
            raise ValueError(f"mixture {name!r}: density of {key} must be a positive finite number, got {density!r}")
        canonical[key] = value

    total = sum(canonical.values())
    if total > _MAX_TOTAL_ATOM_DENSITY:
        raise ValueError(
            f"mixture {name!r}: total atom density {total:g} exceeds {_MAX_TOTAL_ATOM_DENSITY:g} "
            "atoms/(barn*cm), denser than any real material (uranium metal is ~0.048). "
            "Densities are in atoms/(barn*cm) = 1e24 atoms/cm^3: if yours are in atoms/cm^3, multiply by 1e-24."
        )
    return canonical


def _validate_conditions(name, components, T, bound):
    """Validate add_mixture()'s T / bound. `components` are the canonical ones.
    Returns {} for a mixture without conditions, else {"T": K, "bound": {isotope: variant}}.
    """
    if T is None:
        if bound:
            raise ValueError(f"mixture {name!r}: bound= needs a temperature, give T= as well")
        return {}
    if isinstance(T, bool) or not isinstance(T, numbers.Real) or not math.isfinite(T) or T <= 0:
        raise ValueError(f"mixture {name!r}: T must be a positive temperature in K, got {T!r}")
    if bound is not None and not isinstance(bound, dict):
        raise ValueError(f"mixture {name!r}: bound must be a dict {{isotope: variant}}, got {bound!r}")

    variants = {}
    for isotope, variant in (bound or {}).items():
        key = canonical_isotope_name(isotope)
        if key not in components:
            raise ValueError(f"mixture {name!r}: bound lists {key}, which is not one of its isotopes")
        if key in variants:
            raise ValueError(f"mixture {name!r}: bound lists isotope {key} more than once")
        if not isinstance(variant, str) or not variant:
            raise ValueError(f"mixture {name!r}: variant of {key} must be a non-empty string, got {variant!r}")
        variants[key] = variant
    return {"T": float(T), "bound": variants}


class World:
    """Single representation of a simulation world -- geometry, grid, materials, sources, boundary.

    This is the ONLY path, regardless of whether the world was defined manually
    (raw arrays) or via the Geometry builder:

        world = mcmr.World(x_world=50, y_world=50, x_grid=[...], y_grid=[...],
                            material_matrix=[...], sources=[...])
        world = geom.build()                    # from Geometry, the result is also a World

    From this point on, the path is identical:

        sim = world.run(N=5000)                 # run the simulation
        world.export("world.xml")               # save the world definition to XML
        world2 = mcmr.World.load("world.xml")    # read it back -> new World, can .run() again

    A world can also hold true circular regions, added on top of the rectangular
    grid via add_circle(). These are real circles in the physics engine (checked
    with an actual line-circle intersection, not a rasterized/pixelated approximation):

        world.add_circle(x=25, y=25, r=5, material="C", source=1)

    A material name used in material_matrix / circles can also be a MIXTURE of
    isotopes defined on this world (multi-group mode only, see add_mixture):

        world.add_mixture("fuel", {"U235": 0.2, "U238": 0.3})   # atoms/(barn*cm)
    """

    def __init__(self, x_world, y_world, x_grid, y_grid, material_matrix, sources,
                 bc_top="vacuum", bc_bot="vacuum", bc_left="vacuum", bc_right="vacuum"):
        ny = len(material_matrix)
        nx = len(material_matrix[0]) if ny else 0
        if any(len(row) != nx for row in material_matrix):
            raise ValueError("every row of material_matrix must have the same number of columns")
        if len(sources) != ny or any(len(row) != nx for row in sources):
            raise ValueError("sources must have the exact same shape as material_matrix")

        self.x_world = x_world
        self.y_world = y_world
        self.x_grid = list(x_grid)
        self.y_grid = list(y_grid)
        self.material_matrix = material_matrix
        self.sources = sources
        self.bc_top = bc_top
        self.bc_bot = bc_bot
        self.bc_left = bc_left
        self.bc_right = bc_right
        self.circles = []  # list of dict(cx, cy, r, material, source)
        self.mixtures = {}  # mixture name -> {canonical isotope name: atom density}
        self.mixture_conditions = {}  # mixture name -> {"T": K, "bound": {...}} (only if given)

    # ------------------------------------------------------------------ #
    # Mixtures -- several isotopes in one material
    # ------------------------------------------------------------------ #
    def add_mixture(self, name, components, T=None, bound=None):
        """Define a material made of several isotopes, to be used by name in
        material_matrix / circles (and Geometry regions). Multi-group mode only.

            world.add_mixture("fuel", {"U235": 0.2, "U238": 0.3})

        components : {isotope: atom density}, in atoms/(barn*cm)
                     (= 1e24 atoms/cm^3; uranium metal is ~0.048). The numbers
                     are ABSOLUTE densities, not fractions: they set the
                     macroscopic cross sections (Sigma = N * sigma), so they are
                     never normalized. Isotope names: "U235", "U-235", "u235",
                     or a plain element ("F" = natural fluorine).

        The microscopic (barn) group data of every isotope comes from the
        library passed to run(): a MaterialLibrary (lib.add_isotope(...)) or a
        SracLibrary (data read from disk).

        T     : temperature of this material in K. SracLibrary only (required
                there): the same isotope may have different temperatures in
                different materials.
        bound : {isotope: variant}, e.g. {"H1": "H2O"} or {"H1": "ZrH"}, for
                bound thermal scattering ("m" = metastable state). Isotopes not
                listed are free atoms. SracLibrary only.

            world.add_mixture("water", {"H1": 0.0441, "O16": 0.0221},
                              T=600, bound={"H1": "H2O"})

        How a collision in a mixture is resolved: the distance to collision
        uses the sum over isotopes, Sigma_t = sum_i N_i * sigma_t,i(g). When a
        collision happens, isotope i is chosen with probability
        N_i * sigma_t,i(g) / Sigma_t(g) (NOT N_i alone), and the reaction is
        then drawn from that isotope's own cross sections, scatter matrix and
        fission spectrum.

        A mixture may take over an element's symbol: after
        add_mixture("U", {...}), a cell written "U" (or "u", "uranium") means
        the mixture, not the element. Mixture names are case-insensitive, and
        a name can only be defined once.
        """
        canonical = _validate_mixture(name, components, self.mixtures)
        conditions = _validate_conditions(name, canonical, T, bound)
        self.mixtures[name] = canonical
        if conditions:
            self.mixture_conditions[name] = conditions
        return self  # chainable

    def _mixture_for(self, raw, lookup=None):
        """The mixture a material name used in this world refers to, or None when
        it is a plain material. Matches the name itself (case-insensitive), then
        the element symbol it spells (so "uranium" finds a mixture named "U")."""
        if not self.mixtures:
            return None
        if lookup is None:
            lookup = {n.lower(): n for n in self.mixtures}
        found = lookup.get(raw.lower())
        if found is None:
            from ._mcmr_cpp import canonical_material_name
            try:
                found = lookup.get(canonical_material_name(raw).lower())
            except ValueError:
                return None
        return found

    def _used_material_names(self):
        names = {name for row in self.material_matrix for name in row}
        names |= {c["material"] for c in self.circles}
        return names

    # ------------------------------------------------------------------ #
    # Circles -- true geometry, drawn on top of the rectangular grid
    # ------------------------------------------------------------------ #
    def add_circle(self, x, y, r, material, source=1):
        """Add a true circular region on top of this world.

        This is real circular geometry in the physics engine (an actual
        line-circle intersection is solved during transport) -- NOT a
        rasterized/pixelated approximation made of small rectangles.

        x, y     : center of the circle.
        r        : radius. Must fit entirely inside the world bounds, or a
                   ValueError is raised.
        material : material name for inside the circle.
        source   : neutron source weight for this circle (default 1). Use 0
                   if this circle should not emit any neutrons.

        Circles added later are drawn ON TOP of earlier circles wherever they
        overlap (painter's algorithm) -- same convention as Geometry regions.
        """
        if r <= 0:
            raise ValueError("circle radius must be positive")
        if not (0 <= x - r and x + r <= self.x_world and 0 <= y - r and y + r <= self.y_world):
            raise ValueError(
                f"circle at ({x}, {y}) with radius {r} goes outside world bounds "
                f"[0, {self.x_world}] x [0, {self.y_world}]"
            )
        if source < 0:
            raise ValueError("circle source can't be negative")

        self.circles.append({"cx": x, "cy": y, "r": r, "material": material, "source": source})
        return self  # chainable

    def add_circles(self, radius_matrix, material_matrix, source_matrix=None):
        """Add many circles at once, one per grid cell, using the SAME [row][col]
        convention as this world's own material_matrix/sources (row=0 = topmost,
        col=0 = leftmost). Each circle is automatically centered in the middle
        of its grid cell -- internally this just calls add_circle() per cell,
        same validation applies.

        radius_matrix   : must have the exact same shape as this world's
                           material_matrix. A cell value of 0 (or any falsy
                           value) means "no circle in this cell".
        material_matrix : material name for each active cell (ignored where
                           radius_matrix is 0).
        source_matrix   : neutron source weight for each active cell.
                           Optional -- defaults to 1 for every active cell.

        A circle's radius can't exceed half of its own cell's shortest side
        (otherwise it would stick out of the cell it's centered in) -- raises
        ValueError naming the offending [row][col] if it does.
        """
        ny = len(self.material_matrix)
        nx = len(self.material_matrix[0]) if ny else 0

        if len(radius_matrix) != ny or any(len(row) != nx for row in radius_matrix):
            raise ValueError("radius_matrix must have the exact same shape as this world's material_matrix")
        if len(material_matrix) != ny or any(len(row) != nx for row in material_matrix):
            raise ValueError("material_matrix must have the exact same shape as this world's material_matrix")
        if source_matrix is not None and (
            len(source_matrix) != ny or any(len(row) != nx for row in source_matrix)
        ):
            raise ValueError("source_matrix must have the exact same shape as this world's material_matrix")

        x_edges = [0.0] + list(self.x_grid) + [self.x_world]
        y_edges = [0.0] + list(self.y_grid) + [self.y_world]

        for row in range(ny):
            cy1, cy2 = y_edges[ny - 1 - row], y_edges[ny - row]  # row=0 -> topmost -> highest y
            cy = (cy1 + cy2) / 2
            cell_h = cy2 - cy1
            for col in range(nx):
                r = radius_matrix[row][col]
                if not r:
                    continue

                cx1, cx2 = x_edges[col], x_edges[col + 1]
                cx = (cx1 + cx2) / 2
                cell_w = cx2 - cx1

                max_r = min(cell_w, cell_h) / 2
                if r > max_r:
                    raise ValueError(
                        f"radius {r} at cell [row={row}][col={col}] exceeds half of its cell's "
                        f"shortest side ({max_r}) -- the circle would stick out of its own cell"
                    )

                source = source_matrix[row][col] if source_matrix is not None else 1
                self.add_circle(x=cx, y=cy, r=r, material=material_matrix[row][col], source=source)

        return self

    # ------------------------------------------------------------------ #
    # Run simulation
    # ------------------------------------------------------------------ #
    def run(self, N, max_save=10, mode="continuous", group_materials=None, n_gen=1, resolution=None, k=1.0, seed=None,
            std_error=True, n_inactive=0, tallies=None):
        """Run the Monte Carlo simulation for this world. Returns a Simulation
        (or SimulationMG) object, already .run().

        N        : number of neutron particles to simulate
        max_save : maximum number of neutron trajectories saved for plotting
        mode     : "continuous" (default, unchanged behavior -- Watt spectrum
                   birth + interpolated continuous cross sections) or "group"
                   (discretized energy -- see group_materials below).
        group_materials : required when mode="group". Either a mcmr.SracLibrary
                   (every material of the world must then be a mixture defined
                   with T=; only the isotopes used are read), or a
                   mcmr.MaterialLibrary
                   holding a mcmr.GroupMaterial for every material name used
                   in this world's material_matrix / circles -- except the names
                   defined with add_mixture(), whose isotopes need an entry in
                   the library's isotopes (add_isotope) instead.
        n_gen    : mode="group" only. Number of generations to cycle through
                   (power iteration / fission-source cycling): generation 1's
                   N particles are born from the source distribution as usual;
                   generation 2+'s N particles are resampled WITH REPLACEMENT
                   from the fission products the previous generation produced,
                   keeping the population size fixed at N every generation
                   regardless of whether the system is sub/super/critical.
                   Default 1 = a single generation -- any fission products are
                   left sitting in the bank, uncounted beyond the fission tally
                   (see below), never transported. Ignored (must stay 1) for
                   mode="continuous", which has no concept of generations.
        n_inactive : mode="group" only. Number of INACTIVE generations
                   (default 0 = every generation scores). The first n_inactive
                   generations run as usual (they converge the fission source;
                   their k is still in k_used / k_estimate and the XML) but
                   their scores are discarded: the region tallies and their
                   standard errors, n_histories, leakage, G_born / G_leak and
                   the (n,2n) counts cover generations n_inactive+1..n_gen
                   only. Must satisfy 0 <= n_inactive < n_gen. The random
                   sequence does not depend on it: the same seed gives the same
                   neutrons and k for any n_inactive. Recorded as
                   get_tally().n_inactive and <n_inactive> in the XML. Must
                   stay 0 for mode="continuous".
        k        : mode="group" only. Initial multiplication factor for
                   generation 1 (default 1.0). Every fission samples its
                   neutron count from nu/k instead of nu. After each generation
                   k is replaced by k * (fission bank size / N) measured in
                   that generation, and used for the next (converges to the
                   system's actual k). Each generation's k is
                   recorded in the results XML (<k_generations>), not printed.
                   Must stay 1.0 for mode="continuous" (no fission there).
        seed     : None (default) or a non-negative int < 2**64. With a fixed seed
                   the same world + same arguments reproduce EXACTLY the same
                   results (same build/platform) -- every random draw (birth
                   position, direction, Watt energy, collisions, fission
                   counts, generation resampling) comes from one generator
                   built from it. With None a fresh random seed is drawn; the
                   seed actually used is always available afterwards as
                   sim.get_tally().seed (and in the results XML), so any run
                   can be repeated by passing that value back as seed=.
        resolution : resolution of the RESULT's region-based tally grid -- a
                   grid laid independently over the whole world (NOT tied to
                   material_matrix/x_grid/y_grid at all). Every time a
                   neutron is absorbed or undergoes fission, the tally cell
                   it physically happened in gets +1 point (every cell starts
                   at 0); this replaces the old per-material absorp/fission
                   counters. Accepts either a single number (used for both
                   axes) or an (res_x, res_y) pair -- e.g. on a 50x50 world,
                   resolution=100 (or (100, 100)) makes a 100x100 tally grid,
                   i.e. each cell is 0.5x0.5. Default (None) = one tally cell
                   per world unit: e.g. a 60x50 world defaults to a 60x50
                   tally grid (1x1 cells). The resulting grid is available as
                   sim.get_tally().region_tally (flat, row-major -- reshape
                   using .tally_nx / .tally_ny) and is written to
                   <region_tally> in the results XML by export_xml().

        std_error : True (default) = also compute the standard error of every
                   region tally per cell, from per-history moments:
                   SE = sqrt((m2 - m1^2)/(n-1)), n = number of source histories,
                   m1 = mean score per history in the cell (= tally / n),
                   m2 = mean of the squared per-history score. Available as
                   sim.get_tally().flux_tally_se, .absorp_tally_se, ...,
                   .flux_tally_se_total (all groups), and in the results XML as
                   <..._se> blocks; plot with ResultsPlotter.plot_se_heatmap().
                   False = skip that bookkeeping for speed (all SE are 0).

        tallies  : which track-length tallies to score. None (default) = all of
                   them: ("flux", "fission_rate", "absorp_rate"). Give only the
                   ones you need, e.g. tallies=("fission_rate",) for pin powers:
                   the others are not computed at all, which saves time (a
                   segment that would score nothing -- e.g. Sigma_f = 0 in water
                   when only "fission_rate" is chosen -- skips the tally grid
                   walk). The chosen tallies and their standard errors are the
                   same as in a run with all tallies; the ones left out are empty
                   (size 0) in get_tally(), are not written to the XML, and the
                   ResultsPlotter says so if asked to plot them. A single name
                   ("fission_rate") is accepted as well; () = none of them. The
                   event counts (fission_tally, absorp_tally), leakage and k are
                   always scored. Recorded as get_tally().tallies and <tallies>
                   in the XML.

        [row][col] index convention for material_matrix / sources: row=0 is the
        TOPMOST row (highest y), col=0 is the LEFTMOST column (x=0) -- written
        naturally, like drawing a grid on paper.

        bc_top, bc_bot, bc_left, bc_right : "vacuum" (neutron dies/leaks) or
        "reflective" (neutron bounces back, energy unchanged).
        """
        if mode not in ("continuous", "group"):
            raise ValueError(f"mode must be 'continuous' or 'group', got {mode!r}")

        res_x, res_y = self._resolve_resolution(resolution)
        seed = self._validate_seed(seed)
        tallies = self._resolve_tallies(tallies)

        if not k > 0:
            raise ValueError(f"k must be positive, got {k!r}")

        if mode == "continuous":
            if k != 1.0:
                raise ValueError("k only applies to mode='group' (continuous has no fission)")
            if n_gen != 1:
                raise ValueError("n_gen only applies to mode='group' (continuous has no generations)")
            if n_inactive != 0:
                raise ValueError("n_inactive only applies to mode='group' (continuous has no generations)")
            return self._run_continuous(N, max_save, res_x, res_y, seed, std_error, tallies)
        if isinstance(n_inactive, bool) or not isinstance(n_inactive, int):
            raise TypeError(f"n_inactive must be an int, got {type(n_inactive).__name__}")
        if not 0 <= n_inactive < n_gen:
            raise ValueError(f"n_inactive must satisfy 0 <= n_inactive < n_gen, got n_inactive={n_inactive}, "
                             f"n_gen={n_gen}")
        return self._run_group(N, max_save, group_materials, n_gen, res_x, res_y, k, seed, std_error, n_inactive,
                               tallies)

    TALLY_NAMES = ("flux", "fission_rate", "absorp_rate")

    @classmethod
    def _resolve_tallies(cls, tallies):
        """run()'s `tallies` -> frozenset of names. None = all; a single str = that one."""
        if tallies is None:
            return frozenset(cls.TALLY_NAMES)
        if isinstance(tallies, str):
            tallies = (tallies,)
        try:
            names = list(tallies)
        except TypeError:
            raise TypeError(f"tallies must be None, a name or a list of names, got {type(tallies).__name__}")
        bad = [t for t in names if t not in cls.TALLY_NAMES]
        if bad:
            raise ValueError(f"unknown tally {bad[0]!r}; tallies can be any of {list(cls.TALLY_NAMES)}")
        return frozenset(names)

    @staticmethod
    def _set_tallies(sim, tallies):
        sim.set_tallies(flux="flux" in tallies, fission_rate="fission_rate" in tallies,
                        absorp_rate="absorp_rate" in tallies)

    @staticmethod
    def _validate_seed(seed):
        """None passes through (C++ draws a random seed); otherwise must be an
        int in [0, 2**64). bool/float are rejected rather than silently coerced."""
        if seed is None:
            return None
        if isinstance(seed, bool) or not isinstance(seed, int):
            raise TypeError(f"seed must be None or an int, got {type(seed).__name__}")
        if not 0 <= seed < 2 ** 64:
            raise ValueError(f"seed must be in [0, 2**64), got {seed}")
        return seed

    def _resolve_resolution(self, resolution):
        """Resolve run()'s `resolution` argument into a concrete (res_x, res_y)
        pair of positive ints. None -> one tally cell per world unit (i.e. the
        tally grid matches the world's own dimensions, rounded to the nearest int).
        """
        if resolution is None:
            res_x, res_y = round(self.x_world), round(self.y_world)
        elif isinstance(resolution, (tuple, list)):
            if len(resolution) != 2:
                raise ValueError("resolution must be a single number or an (res_x, res_y) pair")
            res_x, res_y = resolution
        else:
            res_x = res_y = resolution

        res_x, res_y = int(res_x), int(res_y)
        if res_x <= 0 or res_y <= 0:
            raise ValueError(f"resolution must be positive, got ({res_x}, {res_y})")
        return res_x, res_y

    def _run_continuous(self, N, max_save, res_x, res_y, seed=None, std_error=True, tallies=None):
        from ._mcmr_cpp import Simulation
        from .cross_section import load_all_materials

        # Without this check a cell named like a mixture would silently run as
        # the plain element of that name, ignoring the mixture's composition.
        lookup = {n.lower(): n for n in self.mixtures}
        used = sorted({m for m in (self._mixture_for(r, lookup) for r in self._used_material_names()) if m})
        if used:
            raise ValueError(
                f"mixtures ({', '.join(used)}) are only supported in mode='group'; "
                "mode='continuous' has no per-isotope data"
            )

        sim = Simulation(
            N=N, x_world=self.x_world, y_world=self.y_world,
            x_grid=self.x_grid, y_grid=self.y_grid,
            material_matrix=self.material_matrix, sources=self.sources,
            circle_cx=[c["cx"] for c in self.circles],
            circle_cy=[c["cy"] for c in self.circles],
            circle_r=[c["r"] for c in self.circles],
            circle_material=[c["material"] for c in self.circles],
            circle_source=[c["source"] for c in self.circles],
            max_history_save=max_save,
            tally_res_x=res_x, tally_res_y=res_y,
            bc_top=self.bc_top, bc_bot=self.bc_bot, bc_left=self.bc_left, bc_right=self.bc_right,
        )
        E_tot, Sig_tot, E_scat, Sig_scat = load_all_materials()
        sim.set_cross_sections(E_tot, Sig_tot, E_scat, Sig_scat)

        sim.set_std_error(bool(std_error))
        self._set_tallies(sim, self._resolve_tallies(tallies))
        sim.run(seed)
        return sim

    def _run_group(self, N, max_save, group_materials, n_gen, res_x, res_y, k=1.0, seed=None, std_error=True,
                   n_inactive=0, tallies=None):
        from ._mcmr_cpp import SimulationMG, canonical_material_name

        if group_materials is None:
            raise ValueError("mode='group' requires group_materials=<a MaterialLibrary or SracLibrary>")
        srac = isinstance(group_materials, SracLibrary)

        # Resolve every raw name actually used in this world (material_matrix + circles)
        # to the SAME canonical spelling the C++ engine keys its group data on
        # (via canonical_material_name(), a thin wrapper around get_material_info()).
        # This is what keeps material_matrix=[["fe"]] and
        # group_materials.add_material("Fe", ...) lined up even though they were
        # spelled differently -- and turns an unrecognized name into a clear
        # Python ValueError right here, instead of a std::map::at crash deep
        # inside the C++ transport loop once the simulation is already running.
        raw_names = self._used_material_names()

        # Names that refer to a mixture of this world are resolved FIRST (they may
        # even reuse an element's symbol); only the remaining names are elements.
        lookup = {n.lower(): n for n in self.mixtures}
        mixture_of = {}  # raw name -> mixture name, for the names that are mixtures
        for raw in raw_names:
            found = self._mixture_for(raw, lookup)
            if found is not None:
                mixture_of[raw] = found

        canonical_of = {}
        unknown = []
        for raw in raw_names:
            if raw in mixture_of:
                continue
            try:
                canonical_of[raw] = canonical_material_name(raw)
            except ValueError:
                unknown.append(raw)
        if unknown:
            raise ValueError(
                f"material_matrix/circles use unrecognized material name(s): {', '.join(sorted(unknown))} "
                "(use any element symbol or English name, e.g. U, Na, Fe, hydrogen, uranium)"
            )

        used_names = set(canonical_of.values())
        if srac and used_names:
            raise ValueError(
                f"SracLibrary holds isotope data only, but material(s) {', '.join(sorted(used_names))} "
                "are not mixtures: define each with add_mixture(name, {isotope: density}, T=...)"
            )
        missing = [n for n in used_names if n not in group_materials]
        if missing:
            raise ValueError(f"group_materials is missing data for: {', '.join(sorted(missing))}")

        sigma_t, sigma_s, sigma_f, nu, chi_fission, chi_scatter = {}, {}, {}, {}, {}, {}
        sigma_n2n, chi_n2n = {}, {}
        for name in used_names:
            gm = group_materials[name]
            sigma_t[name] = gm.sigma_t
            sigma_s[name] = gm.sigma_s
            sigma_f[name] = gm.sigma_f
            nu[name] = gm.nu
            if gm.chi_fission is not None:  # absent = children inherit the parent's group
                chi_fission[name] = gm.chi_fission
            if gm.chi_scatter is not None:  # absent = scatter lands uniformly in groups 0..g
                chi_scatter[name] = gm.chi_scatter
            if gm.sigma_n2n is not None:    # absent = no (n,2n)
                sigma_n2n[name] = gm.sigma_n2n
            if gm.chi_n2n is not None:
                chi_n2n[name] = gm.chi_n2n

        # Mixtures: each component becomes MACROSCOPIC data, N_i * sigma_i (barn *
        # atoms/(barn*cm) = 1/cm); nu and the chi_* weights are not scaled.
        used_mixtures = sorted(set(mixture_of.values()))
        mixtures_data = {}
        for mname in used_mixtures:
            components = self.mixtures[mname]
            isotope_data = self._isotope_data(mname, group_materials)
            data = {"names": [], "sigma_t": [], "sigma_s": [], "sigma_f": [], "nu": [],
                    "chi_fission": [], "chi_scatter": [], "sigma_n2n": [], "chi_n2n": []}
            for iso_name, density in components.items():
                iso = isotope_data[iso_name]
                data["names"].append(iso_name)
                data["sigma_t"].append([density * v for v in iso.sigma_t])
                data["sigma_s"].append([density * v for v in iso.sigma_s])
                data["sigma_f"].append([density * v for v in iso.sigma_f])
                data["nu"].append(list(iso.nu))
                data["chi_fission"].append(list(iso.chi_fission) if iso.chi_fission is not None else [])
                data["chi_scatter"].append([list(r) for r in iso.chi_scatter] if iso.chi_scatter is not None else [])
                # (n,2n): macroscopic like the other sigmas; the matrix is not scaled
                data["sigma_n2n"].append([density * v for v in iso.sigma_n2n] if iso.sigma_n2n is not None else [])
                data["chi_n2n"].append([list(r) for r in iso.chi_n2n] if iso.chi_n2n is not None else [])
            mixtures_data[mname] = data

        # Plain names go to C++ as typed (any alias): the constructor resolves them to the
        # same canonical symbols via get_material_info(), so they land on the sigma_t/...
        # keys above. A name that is a mixture is replaced by the mixture's name, which
        # is also passed as custom_materials so C++ doesn't look it up as an element.
        material_matrix = [[mixture_of.get(n, n) for n in row] for row in self.material_matrix]
        sim = SimulationMG(
            N=N, x_world=self.x_world, y_world=self.y_world,
            x_grid=self.x_grid, y_grid=self.y_grid,
            material_matrix=material_matrix, sources=self.sources,
            circle_cx=[c["cx"] for c in self.circles],
            circle_cy=[c["cy"] for c in self.circles],
            circle_r=[c["r"] for c in self.circles],
            circle_material=[mixture_of.get(c["material"], c["material"]) for c in self.circles],
            circle_source=[c["source"] for c in self.circles],
            max_history_save=max_save,
            tally_res_x=res_x, tally_res_y=res_y,
            bc_top=self.bc_top, bc_bot=self.bc_bot, bc_left=self.bc_left, bc_right=self.bc_right,
            custom_materials=used_mixtures,
        )
        sim.set_group_data(group_materials.n_groups, sigma_t, sigma_s, sigma_f, nu, chi_fission, chi_scatter,
                           sigma_n2n, chi_n2n)
        for mname, d in mixtures_data.items():
            sim.add_mixture(name=mname, component_names=d["names"], sigma_t=d["sigma_t"], sigma_s=d["sigma_s"],
                            sigma_f=d["sigma_f"], nu=d["nu"], chi_fission=d["chi_fission"],
                            chi_scatter=d["chi_scatter"], sigma_n2n=d["sigma_n2n"], chi_n2n=d["chi_n2n"])
        sim.set_std_error(bool(std_error))
        self._set_tallies(sim, self._resolve_tallies(tallies))
        sim.run(n_gen, k, seed, n_inactive)
        return sim

    def _isotope_data(self, mname, library):
        """{isotope: GroupIsotope} for one mixture, from either library type."""
        components = self.mixtures[mname]
        conditions = self.mixture_conditions.get(mname)

        if isinstance(library, SracLibrary):
            if conditions is None:
                raise ValueError(f"mixture {mname!r} has no temperature: use add_mixture(..., T=...)")
            data = {}
            for isotope in components:
                try:
                    data[isotope] = library.isotope(isotope, conditions["T"], conditions["bound"].get(isotope))
                except ValueError as exc:
                    raise ValueError(f"mixture {mname!r}: {exc}") from None
            return data

        # A MaterialLibrary has one entry per isotope name: running it anyway
        # would silently ignore the temperature / variant that was asked for.
        if conditions is not None:
            raise ValueError(
                f"mixture {mname!r} sets T/bound, which only a SracLibrary can honour "
                "(a MaterialLibrary has one data set per isotope)"
            )
        absent = [iso for iso in components if iso not in library.isotopes]
        if absent:
            raise ValueError(
                f"mixture {mname!r} needs microscopic data for isotope(s): {', '.join(absent)} "
                "(add them to group_materials with add_isotope())"
            )
        return {iso: library.isotopes[iso] for iso in components}

    # ------------------------------------------------------------------ #
    # Save / load to XML
    # ------------------------------------------------------------------ #
    def export(self, filename):
        """Save this world to an XML file (mcmr_world). Returns the filename written.

        This file is SEPARATE from the simulation results XML (mcmr_results.xml) -- 1 file = 1 piece of information.
        """
        root = ET.Element("mcmr_world")

        dims = ET.SubElement(root, "dimensions")
        dims.set("x_world", str(self.x_world))
        dims.set("y_world", str(self.y_world))

        grid_el = ET.SubElement(root, "grid")
        ET.SubElement(grid_el, "x_grid").text = ",".join(map(str, self.x_grid))
        ET.SubElement(grid_el, "y_grid").text = ",".join(map(str, self.y_grid))

        bc_el = ET.SubElement(root, "boundary")
        bc_el.set("top", self.bc_top)
        bc_el.set("bottom", self.bc_bot)
        bc_el.set("left", self.bc_left)
        bc_el.set("right", self.bc_right)

        mats_el = ET.SubElement(root, "materials")
        for i, row in enumerate(self.material_matrix):
            row_el = ET.SubElement(mats_el, "row")
            row_el.set("index", str(i))
            row_el.text = ",".join(row)

        src_el = ET.SubElement(root, "sources")
        for i, row in enumerate(self.sources):
            row_el = ET.SubElement(src_el, "row")
            row_el.set("index", str(i))
            row_el.text = ",".join(map(str, row))

        circles_el = ET.SubElement(root, "circles")
        for c in self.circles:
            c_el = ET.SubElement(circles_el, "circle")
            c_el.set("cx", str(c["cx"]))
            c_el.set("cy", str(c["cy"]))
            c_el.set("r", str(c["r"]))
            c_el.set("material", c["material"])
            c_el.set("source", str(c["source"]))

        mixtures_el = ET.SubElement(root, "mixtures")
        for mname, components in self.mixtures.items():
            m_el = ET.SubElement(mixtures_el, "mixture")
            m_el.set("name", mname)
            conditions = self.mixture_conditions.get(mname, {})
            if conditions:
                m_el.set("T", str(conditions["T"]))  # K
            for isotope, density in components.items():
                c_el = ET.SubElement(m_el, "component")
                c_el.set("isotope", isotope)
                c_el.set("density", str(density))  # atoms/(barn*cm)
                if isotope in conditions.get("bound", {}):
                    c_el.set("bound", conditions["bound"][isotope])

        tree = ET.ElementTree(root)
        ET.indent(tree, space="  ")
        tree.write(filename, xml_declaration=True, encoding="UTF-8")
        return filename

    @classmethod
    def load(cls, filename):
        """Read the XML file produced by World.export(), return a new World."""
        tree = ET.parse(filename)
        root = tree.getroot()

        dims = root.find("dimensions")
        x_world = float(dims.get("x_world"))
        y_world = float(dims.get("y_world"))

        grid_el = root.find("grid")
        x_grid = [float(v) for v in (grid_el.find("x_grid").text or "").split(",") if v]
        y_grid = [float(v) for v in (grid_el.find("y_grid").text or "").split(",") if v]

        bc_el = root.find("boundary")
        bc_top = bc_el.get("top", "vacuum")
        bc_bot = bc_el.get("bottom", "vacuum")
        bc_left = bc_el.get("left", "vacuum")
        bc_right = bc_el.get("right", "vacuum")

        material_matrix = [row.text.split(",") for row in root.find("materials").findall("row")]
        sources = [[float(v) for v in row.text.split(",")] for row in root.find("sources").findall("row")]

        world = cls(
            x_world=x_world, y_world=y_world,
            x_grid=x_grid, y_grid=y_grid,
            material_matrix=material_matrix, sources=sources,
            bc_top=bc_top, bc_bot=bc_bot, bc_left=bc_left, bc_right=bc_right,
        )

        circles_el = root.find("circles")
        if circles_el is not None:
            for c_el in circles_el.findall("circle"):
                world.add_circle(
                    x=float(c_el.get("cx")), y=float(c_el.get("cy")), r=float(c_el.get("r")),
                    material=c_el.get("material"), source=float(c_el.get("source")),
                )

        mixtures_el = root.find("mixtures")  # files saved before mixtures existed have none
        if mixtures_el is not None:
            for m_el in mixtures_el.findall("mixture"):
                components = m_el.findall("component")
                T = m_el.get("T")  # absent in files without temperature
                world.add_mixture(
                    m_el.get("name"),
                    {c.get("isotope"): float(c.get("density")) for c in components},
                    T=None if T is None else float(T),
                    bound={c.get("isotope"): c.get("bound") for c in components if c.get("bound")} or None,
                )

        return world
