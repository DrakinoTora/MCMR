#include "region.hpp"
#include <algorithm>
#include <stdexcept>
#include <limits>
#include <cmath>

BoundaryType parse_boundary_type(const std::string& name) {
    std::string s = name;
    std::transform(s.begin(), s.end(), s.begin(), ::tolower);
    if (s == "reflective" || s == "reflect" || s == "reflecting")
        return BoundaryType::Reflective;
    if (s == "vacuum" || s == "vacum" || s.empty())
        return BoundaryType::Vacuum;
    throw std::invalid_argument("Boundary condition '" + name + "' unknown. Choose: vacuum, reflective");
}

Grid::Grid(double x_world, double y_world,
           const std::vector<double>& x_grid,
           const std::vector<double>& y_grid,
           const std::vector<std::vector<std::string>>& material_matrix,
           const std::string& bc_left,
           const std::string& bc_right,
           const std::string& bc_bottom,
           const std::string& bc_top,
           const std::vector<std::string>& custom_materials)
    : custom_materials_(custom_materials.begin(), custom_materials.end()) {

    x_edges.push_back(0.0);
    x_edges.insert(x_edges.end(), x_grid.begin(), x_grid.end());
    x_edges.push_back(x_world);

    y_edges.push_back(0.0);
    y_edges.insert(y_edges.end(), y_grid.begin(), y_grid.end());
    y_edges.push_back(y_world);

    if (!std::is_sorted(x_edges.begin(), x_edges.end()))
        throw std::invalid_argument("x_grid must be in ascending order 0 to x_world");
    if (!std::is_sorted(y_edges.begin(), y_edges.end()))
        throw std::invalid_argument("y_grid must be in ascending order 0 to y_world");

    int nx = static_cast<int>(x_edges.size()) - 1;
    int ny = static_cast<int>(y_edges.size()) - 1;

    // material_matrix[row][col] convention:
    if (static_cast<int>(material_matrix.size()) != ny)
        throw std::invalid_argument(
            "material_matrix row count (" + std::to_string(material_matrix.size()) +
            ") must be same as len(y_grid)+1 = " + std::to_string(ny));

    regions.assign(nx, std::vector<Region>(ny));
    for (int row = 0; row < ny; ++row) {
        if (static_cast<int>(material_matrix[row].size()) != nx)
            throw std::invalid_argument(
                "material_matrix row " + std::to_string(row) +
                " col count must be same as len(x_grid)+1 = " + std::to_string(nx));

        int iy = ny - 1 - row; // top row (row=0) -> highest iy
        for (int col = 0; col < nx; ++col) {
            int ix = col; // left col (col=0) -> ix=0

            Region r;
            r.x1 = x_edges[ix];
            r.x2 = x_edges[ix + 1];
            r.y1 = y_edges[iy];
            r.y2 = y_edges[iy + 1];
            r.material = resolve_material(material_matrix[row][col]);
            regions[ix][iy] = r;
        }
    }

    bc_left_   = parse_boundary_type(bc_left);
    bc_right_  = parse_boundary_type(bc_right);
    bc_bottom_ = parse_boundary_type(bc_bottom);
    bc_top_    = parse_boundary_type(bc_top);
}

MaterialInfo Grid::resolve_material(const std::string& name) const {
    if (custom_materials_.count(name)) {
        MaterialInfo m;
        m.symbol = name;
        m.mat_code = -1;
        m.A = 0.0;
        m.atom_density = 0.0;
        return m;
    }
    return get_material_info(name);
}

bool Grid::find_index(double x, double y, int& ix, int& iy) const {
    if (x < x_edges.front() || x > x_edges.back() ||
        y < y_edges.front() || y > y_edges.back()) {
        return false;
    }

    ix = static_cast<int>(std::upper_bound(x_edges.begin(), x_edges.end(), x) - x_edges.begin()) - 1;
    iy = static_cast<int>(std::upper_bound(y_edges.begin(), y_edges.end(), y) - y_edges.begin()) - 1;

    ix = std::clamp(ix, 0, static_cast<int>(regions.size()) - 1);
    iy = std::clamp(iy, 0, static_cast<int>(regions[0].size()) - 1);
    return true;
}

namespace {
// Cell index of v along one axis, as find_index() computes it (the largest i with
// edges[i] <= v, clamped to the last cell), trying `guess` and its neighbours
// before the binary search. A cell i "fits" when edges[i] <= v < edges[i + 1]
// (the last cell also takes v == its upper edge); for sorted edges the fitting
// cell is exactly the binary-search answer, so the result never differs.
int locate_axis(const std::vector<double>& edges, double v, int guess) {
    const int n = static_cast<int>(edges.size()) - 1;
    auto fits = [&](int i) {
        return i >= 0 && i < n && edges[i] <= v && (i == n - 1 || v < edges[i + 1]);
    };
    if (fits(guess)) return guess;
    if (fits(guess + 1)) return guess + 1;
    if (fits(guess - 1)) return guess - 1;
    const int i = static_cast<int>(std::upper_bound(edges.begin(), edges.end(), v) - edges.begin()) - 1;
    return std::clamp(i, 0, n - 1);
}
}  // namespace

bool Grid::relocate(double x, double y, int& ix, int& iy) const {
    if (x < x_edges.front() || x > x_edges.back() ||
        y < y_edges.front() || y > y_edges.back()) {
        return false;
    }
    ix = locate_axis(x_edges, x, ix);
    iy = locate_axis(y_edges, y, iy);
    return true;
}

double Grid::distance_to_boundary(double x, double y, double mu_x, double mu_y,
                                   int ix, int iy, Side& hit_side) const {
    const Region& r = regions[ix][iy];
    double d_min = std::numeric_limits<double>::infinity();
    const double eps = 1e-12;
    hit_side = Side::None;

    const int nx = static_cast<int>(regions.size());
    const int ny = static_cast<int>(regions[0].size());

    if (mu_x > eps) {
        double d = (r.x2 - x) / mu_x;
        if (d < d_min) { d_min = d; hit_side = (ix == nx - 1) ? Side::Right : Side::None; }
    } else if (mu_x < -eps) {
        double d = (r.x1 - x) / mu_x;
        if (d < d_min) { d_min = d; hit_side = (ix == 0) ? Side::Left : Side::None; }
    }

    if (mu_y > eps) {
        double d = (r.y2 - y) / mu_y;
        if (d < d_min) { d_min = d; hit_side = (iy == ny - 1) ? Side::Top : Side::None; }
    } else if (mu_y < -eps) {
        double d = (r.y1 - y) / mu_y;
        if (d < d_min) { d_min = d; hit_side = (iy == 0) ? Side::Bottom : Side::None; }
    }

    // true circle boundary check: solve |(x,y) + t*(mu_x,mu_y) - (cx,cy)|^2 = r^2
    // for t (quadratic line-circle intersection), NOT a nearest-point distance.
    // (mu_x, mu_y) is a unit vector, so the quadratic's "a" coefficient is exactly 1.
    const double circ_eps = 1e-9;
    auto check_circle = [&](const CircleRegion& c) {
        double dx = x - c.cx;
        double dy = y - c.cy;
        double b = 2.0 * (dx * mu_x + dy * mu_y);
        double cterm = dx * dx + dy * dy - c.r * c.r;
        double disc = b * b - 4.0 * cterm;
        if (disc < 0.0) return;  // ray never touches this circle

        double sq = std::sqrt(disc);
        double t1 = (-b - sq) / 2.0;  // nearer intersection along the ray
        double t2 = (-b + sq) / 2.0;  // farther intersection along the ray

        // a circle boundary crossing is a material change, never a world edge
        if (t1 > circ_eps && t1 < d_min) { d_min = t1; hit_side = Side::None; }
        if (t2 > circ_eps && t2 < d_min) { d_min = t2; hit_side = Side::None; }
    };

    if (circle_index_ready(x, y)) {
        // Walk the index cells along the ray (uniform-grid traversal) and check the
        // circles listed in each. Stop once the nearest event found so far lies
        // within the current cell: a crossing further on would come later. The
        // minimum is taken over the same circles' crossings as a full scan.
        const double x0 = x_edges.front(), y0 = y_edges.front();
        int i = std::clamp(static_cast<int>(std::floor((x - x0) / cidx_hx_)), 0, cidx_nx_ - 1);
        int j = std::clamp(static_cast<int>(std::floor((y - y0) / cidx_hy_)), 0, cidx_ny_ - 1);
        const int step_i = mu_x > 0.0 ? 1 : (mu_x < 0.0 ? -1 : 0);
        const int step_j = mu_y > 0.0 ? 1 : (mu_y < 0.0 ? -1 : 0);
        const double inf = std::numeric_limits<double>::infinity();
        while (true) {
            const int k = j * cidx_nx_ + i;
            for (int n = cidx_start_[k]; n < cidx_start_[k + 1]; ++n) check_circle(circles[cidx_items_[n]]);

            const double t_x = step_i > 0 ? (x0 + (i + 1) * cidx_hx_ - x) / mu_x
                             : step_i < 0 ? (x0 + i * cidx_hx_ - x) / mu_x : inf;
            const double t_y = step_j > 0 ? (y0 + (j + 1) * cidx_hy_ - y) / mu_y
                             : step_j < 0 ? (y0 + j * cidx_hy_ - y) / mu_y : inf;
            if (d_min <= std::min(t_x, t_y)) break;
            if (t_x <= t_y) i += step_i;
            if (t_y <= t_x) j += step_j;
            if (i < 0 || i >= cidx_nx_ || j < 0 || j >= cidx_ny_) break;
        }
    } else {
        for (const auto& c : circles) check_circle(c);
    }

    // World edge along the ray. If the nearest boundary is an interior one but the
    // world edge comes within kNudge after it, the kNudge step past the interior
    // boundary would carry the neutron out of the world (find_index then fails and
    // the neutron is lost outside, stepping kNudge forever). Report the world edge
    // instead: the interior region skipped is thinner than kNudge. The same rule
    // brings back a neutron that is already outside (d_world <= 0).
    if (hit_side == Side::None) {
        double d_world = std::numeric_limits<double>::infinity();
        Side world_side = Side::None;
        if (mu_x > eps)       { d_world = (x_edges.back() - x) / mu_x;  world_side = Side::Right; }
        else if (mu_x < -eps) { d_world = (x_edges.front() - x) / mu_x; world_side = Side::Left; }
        if (mu_y > eps) {
            double d = (y_edges.back() - y) / mu_y;
            if (d < d_world) { d_world = d; world_side = Side::Top; }
        } else if (mu_y < -eps) {
            double d = (y_edges.front() - y) / mu_y;
            if (d < d_world) { d_world = d; world_side = Side::Bottom; }
        }
        if (world_side != Side::None && d_world <= std::max(d_min, 0.0) + kNudge) {
            d_min = d_world;
            hit_side = world_side;
        }
    }

    if (d_min <= 0.0) {
        // Neutron is on or (by a rounding/nudge error) just past a boundary.
        // A WORLD edge must still be processed (reflect / leak), so keep hit_side and
        // report distance 0. Only an interior boundary or circle falls back to the tiny step.
        if (hit_side != Side::None) return 0.0;
        return kNudge;
    }
    return d_min;
}

void Grid::add_circle(double cx, double cy, double r, const std::string& material_name) {
    if (r <= 0.0)
        throw std::invalid_argument("circle radius must be positive");

    const double eps = 1e-9;
    if (cx - r < -eps || cx + r > world_max_x() + eps ||
        cy - r < -eps || cy + r > world_max_y() + eps) {
        throw std::invalid_argument(
            "circle centered at (" + std::to_string(cx) + ", " + std::to_string(cy) +
            ") with radius " + std::to_string(r) + " goes outside world bounds [0, " +
            std::to_string(world_max_x()) + "] x [0, " + std::to_string(world_max_y()) + "]");
    }

    CircleRegion c;
    c.cx = cx;
    c.cy = cy;
    c.r = r;
    c.material = resolve_material(material_name);
    circles.push_back(c);
}

void Grid::build_circle_index() {
    cidx_nx_ = cidx_ny_ = 0;
    cidx_hx_ = cidx_hy_ = 0.0;
    cidx_start_.clear();
    cidx_items_.clear();
    cidx_n_circles_ = 0;
    if (circles.empty()) return;

    const double x0 = x_edges.front(), y0 = y_edges.front();
    const double lx = x_edges.back() - x0, ly = y_edges.back() - y0;

    // cell size = median circle radius: each cell then touches only a few circles.
    // (Measured on VERA P2A, 842 circles: 0.5-1.0 x the median radius is ~25%
    // faster than 2x, and clearly faster than coarser cells.)
    std::vector<double> radii;
    radii.reserve(circles.size());
    for (const auto& c : circles) radii.push_back(c.r);
    std::nth_element(radii.begin(), radii.begin() + radii.size() / 2, radii.end());
    const double h = radii[radii.size() / 2];

    const int kMaxPerSide = 4096;
    const long long kMaxCells = 1LL << 20;
    auto cells_along = [&](double length) {
        return static_cast<int>(std::clamp(std::ceil(length / h), 1.0, static_cast<double>(kMaxPerSide)));
    };
    int nx = cells_along(lx), ny = cells_along(ly);
    while (static_cast<long long>(nx) * ny > kMaxCells) {
        nx = std::max(1, nx / 2);
        ny = std::max(1, ny / 2);
    }
    const double hx = lx / nx, hy = ly / ny;

    // a circle is listed in every cell it touches (cells grown by a small margin, so
    // rounding at cell edges can't hide a circle from a query near that edge)
    const double margin = 1e-9 * std::max(lx, ly);
    auto for_each_cell = [&](const CircleRegion& c, auto&& fn) {
        const int i0 = std::clamp(static_cast<int>(std::floor((c.cx - c.r - margin - x0) / hx)), 0, nx - 1);
        const int i1 = std::clamp(static_cast<int>(std::floor((c.cx + c.r + margin - x0) / hx)), 0, nx - 1);
        const int j0 = std::clamp(static_cast<int>(std::floor((c.cy - c.r - margin - y0) / hy)), 0, ny - 1);
        const int j1 = std::clamp(static_cast<int>(std::floor((c.cy + c.r + margin - y0) / hy)), 0, ny - 1);
        const double rr = (c.r + margin) * (c.r + margin);
        for (int j = j0; j <= j1; ++j) {
            const double ya = y0 + j * hy - margin, yb = y0 + (j + 1) * hy + margin;
            const double dy = c.cy < ya ? ya - c.cy : (c.cy > yb ? c.cy - yb : 0.0);
            for (int i = i0; i <= i1; ++i) {
                const double xa = x0 + i * hx - margin, xb = x0 + (i + 1) * hx + margin;
                const double dx = c.cx < xa ? xa - c.cx : (c.cx > xb ? c.cx - xb : 0.0);
                if (dx * dx + dy * dy <= rr) fn(j * nx + i);
            }
        }
    };

    std::vector<int> count(static_cast<std::size_t>(nx) * ny + 1, 0);
    for (const auto& c : circles) for_each_cell(c, [&](int k) { ++count[k + 1]; });
    for (std::size_t k = 1; k < count.size(); ++k) count[k] += count[k - 1];
    std::vector<int> items(count.back());
    std::vector<int> fill(count.begin(), count.end() - 1);
    for (int i = 0; i < static_cast<int>(circles.size()); ++i)
        for_each_cell(circles[i], [&](int k) { items[fill[k]++] = i; });  // ascending i per cell

    cidx_nx_ = nx;
    cidx_ny_ = ny;
    cidx_hx_ = hx;
    cidx_hy_ = hy;
    cidx_start_ = std::move(count);
    cidx_items_ = std::move(items);
    cidx_n_circles_ = circles.size();
}

bool Grid::circle_index_ready(double x, double y) const {
    // the index is used only when it matches the circles and the point is in the world
    return cidx_nx_ > 0 && cidx_n_circles_ == circles.size() &&
           x >= x_edges.front() && x <= x_edges.back() && y >= y_edges.front() && y <= y_edges.back();
}

const MaterialInfo& Grid::material_at(double x, double y, int ix, int iy) const {
    // check circles from last-registered to first -- later circles override earlier ones
    // wherever they overlap (painter's algorithm), same convention as region ops in Python.
    // With the index, only the circles touching the point's index cell are checked
    // (same order), which gives the same answer as checking all of them.
    if (circle_index_ready(x, y)) {
        const int i = std::clamp(static_cast<int>(std::floor((x - x_edges.front()) / cidx_hx_)), 0, cidx_nx_ - 1);
        const int j = std::clamp(static_cast<int>(std::floor((y - y_edges.front()) / cidx_hy_)), 0, cidx_ny_ - 1);
        const int k = j * cidx_nx_ + i;
        for (int n = cidx_start_[k + 1] - 1; n >= cidx_start_[k]; --n) {
            const CircleRegion& c = circles[cidx_items_[n]];
            double dx = x - c.cx;
            double dy = y - c.cy;
            if (dx * dx + dy * dy <= c.r * c.r) return c.material;
        }
        return regions[ix][iy].material;
    }
    for (int i = static_cast<int>(circles.size()) - 1; i >= 0; --i) {
        double dx = x - circles[i].cx;
        double dy = y - circles[i].cy;
        if (dx * dx + dy * dy <= circles[i].r * circles[i].r) {
            return circles[i].material;
        }
    }
    return regions[ix][iy].material;
}

BoundaryType Grid::bc_for_side(Side s) const {
    switch (s) {
        case Side::Left:   return bc_left_;
        case Side::Right:  return bc_right_;
        case Side::Bottom: return bc_bottom_;
        case Side::Top:    return bc_top_;
        default:           return BoundaryType::Vacuum;
    }
}