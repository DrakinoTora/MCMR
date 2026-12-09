import itertools
import xml.etree.ElementTree as ET
import numpy as np

import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle

from .world import World

MATERIAL_COLORS = {
    "Fe": "#cfd8dc",
    "Pb": "#bcaaa4",
    "C":  "#90a4ae",
    "Be": "#c8e6c9", 
}
_FALLBACK_PALETTE = itertools.cycle(plt.get_cmap("Pastel1").colors)

TRAJECTORY_PALETTE = [
    "#e6194b", "#3cb44b", "#4363d8", "#f58231", "#911eb4",
    "#f032e6", "#008080", "#9a6324", "#800000", "#000075",
]


class ResultsPlotter:
    """Visualization of neutron trajectories from MCMR simulation results."""

    def __init__(self, xml_filename="mcmr_results.xml"):
        self.xml_filename = xml_filename
        self.tree = ET.parse(xml_filename)
        self.root = self.tree.getroot()

    def _material_color(self, name):
        if name not in MATERIAL_COLORS:
            MATERIAL_COLORS[name] = next(_FALLBACK_PALETTE)
        return MATERIAL_COLORS[name]

    def plot_trajectories(self, world_xml=None, x_world=None, y_world=None,
                           x_grid=None, y_grid=None, material_matrix=None, circles=None):
        """
        Option 1 (recommended) -- read the grid from the world XML file produced by
        World.export(), no need to retype any parameters:
            plotter.plot_trajectories(world_xml="world.xml")

        Option 2 (manual) -- pass the grid parameters directly. The grid parameters
        must be EXACTLY the same as those used in world.run():
            plotter.plot_trajectories(x_world=..., y_world=..., x_grid=..., y_grid=..., material_matrix=..., circles=...)

        material_matrix : material_matrix[row][col], row=0 is the TOPMOST row (highest y),
                           col=0 is the LEFTMOST column (x=0) -- same as writing a grid on paper.
        circles         : list of dict(cx, cy, r, material, ...), same shape as World.circles.
                           Drawn on top of the rectangular grid, same as the physics engine.
                           Only used in Option 2 -- Option 1 reads it from world_xml automatically.
        """
        if world_xml is not None:
            w = World.load(world_xml)
            x_world, y_world = w.x_world, w.y_world
            x_grid, y_grid = w.x_grid, w.y_grid
            material_matrix = w.material_matrix
            circles = w.circles
        elif None in (x_world, y_world, x_grid, y_grid, material_matrix):
            raise ValueError(
                "give world_xml=... (recommended) OR all of "
                "x_world, y_world, x_grid, y_grid, material_matrix manually"
            )
        circles = circles or []

        x_edges = [0.0] + list(x_grid) + [x_world]
        y_edges = [0.0] + list(y_grid) + [y_world]
        nx = len(x_edges) - 1
        ny = len(y_edges) - 1

        fig, ax = plt.subplots(figsize=(8, 7))

        # background (rectangular grid)
        drawn_materials = {}
        for row in range(ny):
            iy = ny - 1 - row
            for col in range(nx):
                ix = col
                mat = material_matrix[row][col]
                color = self._material_color(mat)
                ax.add_patch(Rectangle(
                    (x_edges[ix], y_edges[iy]),
                    x_edges[ix + 1] - x_edges[ix],
                    y_edges[iy + 1] - y_edges[iy],
                    facecolor=color, zorder=0,
                ))
                drawn_materials[mat] = color

        # circular regions -- drawn on top of the rectangular grid, same as the
        # physics engine (painter's algorithm: later circles override earlier ones)
        for c in circles:
            mat = c["material"]
            color = self._material_color(mat)
            ax.add_patch(Circle(
                (c["cx"], c["cy"]), c["r"],
                facecolor=color, edgecolor="black", linewidth=0.6, zorder=1,
            ))
            drawn_materials[mat] = color

        # neutron track
        histories = self.root.findall(".//particle_history")
        for idx, history in enumerate(histories):
            x_vals = list(map(float, history.find("x").text.split(",")))
            y_vals = list(map(float, history.find("y").text.split(",")))
            color = TRAJECTORY_PALETTE[idx % len(TRAJECTORY_PALETTE)]
            ax.plot(
                x_vals, y_vals, "-o", markersize=3, linewidth=1.6,
                color=color, alpha=0.95, zorder=2,
                path_effects=[pe.withStroke(linewidth=3, foreground="white")],
            )

        # legend
        legend_handles = [
            Rectangle((0, 0), 1, 1, facecolor=c, edgecolor="gray", label=m)
            for m, c in drawn_materials.items()
        ]
        ax.legend(handles=legend_handles, title="Material",
                  loc="upper left", bbox_to_anchor=(1.02, 1.0))

        ax.set_xlim(0, x_world)
        ax.set_ylim(0, y_world)
        ax.set_xlabel("X (cm)")
        ax.set_ylabel("Y (cm)")
        ax.set_title("neutron trajectory")
        ax.set_aspect("equal")
        plt.tight_layout()
        plt.show()
    
    _TRACK_TALLY_OF_TAG = {"flux_tally": "flux", "fission_rate_tally": "fission_rate",
                           "absorp_rate_tally": "absorp_rate"}

    def _require_tally(self, tag):
        """Raise a clear error when the run left this track-length tally out (run(tallies=...))."""
        name = self._TRACK_TALLY_OF_TAG.get(tag)
        el = self.root.find(".//summary/tallies")
        if name is None or el is None:
            return  # event-count tally, or an XML from before `tallies` existed (all were scored)
        scored = [t for t in (el.text or "").split(",") if t]
        if name not in scored:
            raise ValueError(f"this run did not compute the {name!r} tally (it was run with "
                             f"tallies={tuple(scored)}); rerun with world.run(..., tallies=(..., {name!r})) "
                             "or tallies=None for all of them.")

    def _region_heatmap(self, tag, title, cmap, world_xml=None, cbar_label="Event count", group=None):
        self._require_tally(tag)
        els = self.root.findall(f".//{tag}")
        if not els:
            raise ValueError(
                f"this results XML has no <{tag}> block -- it was produced by an "
                "older engine build that didn't have this tally; "
                "rerun the simulation with the current mcmr build."
            )
        if group is not None:
            available = [e.get("group") for e in els]
            els = [e for e in els if e.get("group") == str(group)]
            if not els:
                raise ValueError(f"<{tag}> has no group {group!r}; available groups: {available}")
            title = f"{title} (group {group})"
        elif len(els) > 1:
            title = f"{title} (all {len(els)} groups summed)"

        # all selected blocks share one grid; summing them gives the total over groups
        el = els[0]
        nx = int(el.get("nx"))
        ny = int(el.get("ny"))
        dx = float(el.get("dx"))
        dy = float(el.get("dy"))
        # <row index="0"> = BOTTOM row (y=0), same as imshow(origin="lower")
        # float so this works for both integer event counts and the
        # fractional-length flux_tally
        data = sum(self._read_grid(e) for e in els)

        self._draw_grid(data, nx, ny, dx, dy, title, cmap, cbar_label, world_xml,
                        zero_note=(f"[mcmr] Note: <{tag}> is entirely zero in this results XML -- "
                                   "either no such event occurred, or (for fission_tally on a "
                                   "continuous-mode run) the engine has no fission model at all "
                                   "in that mode, so it's expected to stay zero."))

    @staticmethod
    def _read_grid(el):
        """<row index="0"> = BOTTOM row (y=0), same as imshow(origin="lower")."""
        return np.array([[float(v) for v in row.text.split(",")] for row in el.findall("row")])

    def _draw_grid(self, data, nx, ny, dx, dy, title, cmap, cbar_label, world_xml=None, zero_note=None):
        x_world = nx * dx
        y_world = ny * dy

        fig, ax = plt.subplots(figsize=(8, 7))
        cm = plt.get_cmap(cmap).copy()
        cm.set_bad("lightgray")  # NaN cells (e.g. relative error where the tally is 0)
        im = ax.imshow(
            np.ma.masked_invalid(data), origin="lower", extent=[0, x_world, 0, y_world],
            cmap=cm, interpolation="nearest", zorder=0,
        )
        cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        cbar.set_label(cbar_label)

        if world_xml is not None:
            w = World.load(world_xml)
            x_edges = [0.0] + list(w.x_grid) + [w.x_world]
            y_edges = [0.0] + list(w.y_grid) + [w.y_world]
            for xe in x_edges:
                ax.axvline(xe, color="white", linewidth=0.5, alpha=0.4, zorder=1)
            for ye in y_edges:
                ax.axhline(ye, color="white", linewidth=0.5, alpha=0.4, zorder=1)
            for c in w.circles:
                ax.add_patch(Circle(
                    (c["cx"], c["cy"]), c["r"],
                    fill=False, edgecolor="white", linewidth=0.8, alpha=0.6, zorder=1,
                ))
            x_world, y_world = w.x_world, w.y_world

        if zero_note and np.nanmax(np.nan_to_num(data)) == 0:
            print(zero_note)

        ax.set_xlim(0, x_world)
        ax.set_ylim(0, y_world)
        ax.set_xlabel("X (cm)")
        ax.set_ylabel("Y (cm)")
        ax.set_title(title)
        ax.set_aspect("equal")
        plt.tight_layout()
        plt.show()

    def plot_fission_heatmap(self, world_xml=None):
        """Heatmap of where fission events happened (<fission_tally>).
        Group mode only; always all-zero for continuous mode.
        world_xml: optional, overlays grid lines + circle borders."""
        self._region_heatmap("fission_tally", "fission event heatmap", "hot", world_xml=world_xml)

    def plot_absorption_heatmap(self, world_xml=None):
        """Heatmap of where (non-fission) absorption happened (<absorp_tally>).
        Works for both continuous and group mode."""
        self._region_heatmap("absorp_tally", "absorption event heatmap", "viridis", world_xml=world_xml)

    def plot_flux_heatmap(self, world_xml=None, group=None):
        """Heatmap of the track-length flux (<flux_tally>): total path length
        neutrons travelled inside each cell (a cell crossed for 2 cm scores
        2.0, summed over every neutron/segment through it).
        group: None (default) = all groups summed (total flux); an int = only
        that energy group (0 = fastest). Continuous mode has a single group 0.
        world_xml: optional, overlays grid lines + circle borders."""
        self._region_heatmap("flux_tally", "track-length flux heatmap", "plasma",
                              world_xml=world_xml, cbar_label="Path length (cm)", group=group)

    def plot_fission_rate_heatmap(self, world_xml=None, group=None):
        """Heatmap of the fission reaction rate (<fission_rate_tally>): track
        length x Sigma_f of the material crossed, summed over every neutron
        passing through each cell. Scores wherever neutrons pass (not only
        where a fission happens), so it is smoother than plot_fission_heatmap.
        Group mode only (all-zero for continuous mode).
        group: None (default) = all groups summed; an int = only that group
        (0 = fastest). world_xml: optional, overlays grid lines + circle borders."""
        self._region_heatmap("fission_rate_tally", "fission rate heatmap (path length x Sigma_f)", "hot",
                              world_xml=world_xml, cbar_label="Path length x Sigma_f", group=group)

    def plot_absorption_rate_heatmap(self, world_xml=None, group=None):
        """Heatmap of the (non-fission) absorption reaction rate
        (<absorp_rate_tally>): track length x Sigma_a of the material crossed,
        summed over every neutron passing through each cell. Works for both
        modes; smoother than plot_absorption_heatmap.
        group: None (default) = all groups summed; an int = only that group
        (0 = fastest). world_xml: optional, overlays grid lines + circle borders."""
        self._region_heatmap("absorp_rate_tally", "absorption rate heatmap (path length x Sigma_a)", "viridis",
                              world_xml=world_xml, cbar_label="Path length x Sigma_a", group=group)

    _SE_TALLIES = {
        "fission":      ("fission_tally",      "fission event"),
        "absorp":       ("absorp_tally",       "absorption event"),
        "flux":         ("flux_tally",         "track-length flux"),
        "fission_rate": ("fission_rate_tally", "fission rate"),
        "absorp_rate":  ("absorp_rate_tally",  "absorption rate"),
    }

    def _select_se(self, tally, group):
        """Return (value_grid, se_grid, n, el, label) for one tally / group.
        value_grid = tally total in each cell (all groups summed for group=None),
        se_grid = SE of the MEAN per history for that same selection."""
        if tally not in self._SE_TALLIES:
            raise ValueError(f"tally must be one of {list(self._SE_TALLIES)}, got {tally!r}")
        tag, label = self._SE_TALLIES[tally]
        self._require_tally(tag)

        n_el = self.root.find(".//summary/n_histories")
        se_els = self.root.findall(f".//{tag}_se")
        if n_el is None or not se_els:
            raise ValueError(
                f"this results XML has no <{tag}_se> / <n_histories> -- it was produced by "
                "an engine build without standard errors; rerun the simulation with the current mcmr build."
            )
        n = int(n_el.text)
        se_flag = self.root.find(".//summary/std_error")
        if se_flag is not None and se_flag.text.strip() == "false":
            raise ValueError("this run was made with std_error=False, so no standard errors were "
                             "computed; rerun with world.run(..., std_error=True).")
        val_els = self.root.findall(f".//{tag}")

        grouped = se_els[0].get("group") is not None
        if not grouped:
            if group not in (None, 0):
                raise ValueError(f"<{tag}> has no energy groups; use group=None")
            return self._read_grid(val_els[0]), self._read_grid(se_els[0]), n, se_els[0], label

        groups = [e.get("group") for e in se_els]
        if group is None:
            want = "all" if "all" in groups else "0"   # single-group run: group 0 IS the total
            sel = [e for e in se_els if e.get("group") == want][0]
            value = sum(self._read_grid(e) for e in val_els)
            if want == "all":
                label = f"{label}, all groups"
        else:
            sel = [e for e in se_els if e.get("group") == str(group)]
            if not sel:
                raise ValueError(f"<{tag}_se> has no group {group!r}; available: {groups}")
            sel = sel[0]
            value = self._read_grid([e for e in val_els if e.get("group") == str(group)][0])
            label = f"{label}, group {group}"
        return value, self._read_grid(sel), n, sel, label

    def get_standard_error(self, tally="flux", group=None, relative=False):
        """Standard error grid (2D numpy array, row 0 = bottom, like the heatmaps).
        SE = sqrt((m2 - m1^2)/(n-1)), m1 = mean score per source history in the
        cell (= tally / n_histories), m2 = mean of the squared per-history score.
        tally   : "fission", "absorp", "flux", "fission_rate", "absorp_rate"
        group   : None = all groups summed (per-group tallies), or a group index
        relative: False -> SE of the mean per history (units: tally / history);
                  True  -> relative error SE/m1 (unit-free; NaN where the tally is 0).
                  Multiply the absolute SE by n_histories for the SE of the tally total."""
        value, se, n, _, _ = self._select_se(tally, group)
        if not relative:
            return se
        mean = value / n if n > 0 else value * np.nan
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(mean > 0, se / mean, np.nan)

    def plot_se_heatmap(self, tally="flux", group=None, relative=False, world_xml=None):
        """Heatmap of the standard error of a region tally, per cell.
        tally   : "fission", "absorp", "flux", "fission_rate", "absorp_rate"
        group   : None = all groups summed, or a group index (per-group tallies)
        relative: False = absolute SE of the mean per history,
                  True  = relative error SE/m1 (cells with no score shown gray).
        world_xml: optional, overlays grid lines + circle borders."""
        value, se, n, el, label = self._select_se(tally, group)
        data = self.get_standard_error(tally, group, relative)
        nx, ny = int(el.get("nx")), int(el.get("ny"))
        dx, dy = float(el.get("dx")), float(el.get("dy"))
        if relative:
            title, cbar = f"relative error ({label})", "SE / mean"
        else:
            title, cbar = f"standard error ({label})", "SE of mean per history"
        self._draw_grid(data, nx, ny, dx, dy, f"{title}  [n = {n}]", "magma", cbar, world_xml)

    def plot_k_generations(self, skip=None):
        """Plot k per generation (<k_generations>, group mode only).

        Draws k_estimate vs generation number, with a k = 1 (critical) reference
        line and the initial k the first generation divided nu by (k_used of
        generation 1) as a hollow marker at generation 0.

        skip : optional int. If given, the first `skip` generations are treated as
                inactive/warm-up and a dashed line shows the mean k_estimate of the
                remaining generations (with the mean +/- std in the legend).
                If omitted, the run's own n_inactive (<n_inactive> in the XML) is
                used when it is greater than 0.
        """
        el = self.root.find(".//k_generations")
        gens = el.findall("generation") if el is not None else []
        if not gens:
            print("[mcmr] Note: <k_generations> is empty or missing in this results XML "
                    "-- k is only recorded by group-mode runs, so there is nothing to plot.")
            return

        ids = [int(g.get("id")) for g in gens]
        k_used = [float(g.get("k_used")) for g in gens]
        k_est = [float(g.get("k_estimate")) for g in gens]

        if skip is None:
            n_inactive_el = self.root.find(".//summary/n_inactive")
            if n_inactive_el is not None and int(n_inactive_el.text) > 0:
                skip = int(n_inactive_el.text)

        fig, ax = plt.subplots(figsize=(8, 5))
        ax.axhline(1.0, color="gray", linestyle=":", linewidth=1.2)
        ax.plot(ids, k_est, "-o", markersize=4, linewidth=1.6, color="#4363d8")
        ax.plot([0], [k_used[0]], "o", markerfacecolor="none", color="#4363d8")

        if skip is not None and 0 <= skip < len(k_est):
            active = np.array(k_est[skip:])
            mean, std = active.mean(), active.std()
            ax.axhline(mean, color="#e6194b", linestyle="--", linewidth=1.2)
            ax.axvspan(0, skip + 0.5, color="gray", alpha=0.12, zorder=0)

        ax.set_xlim(left=-0.5)
        ax.set_xlabel("Generation")
        ax.set_ylabel("k")
        ax.set_title(f"k per generation (final k = {k_est[-1]:.4f})")
        ax.grid(alpha=0.3)
        ax.legend()
        plt.tight_layout()
        plt.show()