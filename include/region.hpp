#pragma once
#include "material.hpp"
#include <vector>
#include <string>
#include <set>

// region in grid: boundary + material
struct Region {
    double x1, y1, x2, y2;
    MaterialInfo material;
};

// true circular region overlaid on top of the rectangular grid -- NOT tied to
// any single grid cell, boundary is a real circle (checked via line-circle
// intersection), not an approximation
struct CircleRegion {
    double cx, cy, r;
    MaterialInfo material;
};

enum class BoundaryType { Vacuum, Reflective };
enum class Side { None, Left, Right, Bottom, Top };

// Step taken past an interior boundary (grid line or circle) after crossing it, so
// the neutron is clearly inside the next region. distance_to_boundary() never lets
// this step carry a neutron out of the world: a world edge closer than kNudge beyond
// the nearest interior boundary is reported as the boundary hit instead.
inline constexpr double kNudge = 1e-6;

BoundaryType parse_boundary_type(const std::string& name);

// Grid 2D
class Grid {
private:
    std::vector<double> x_edges;
    std::vector<double> y_edges;
    std::vector<std::vector<Region>> regions;
    std::vector<CircleRegion> circles;  // painter's algorithm: later entries override earlier ones

    BoundaryType bc_left_, bc_right_, bc_bottom_, bc_top_;

    // Material names that are NOT chemical elements but user-defined mixtures
    // (e.g. "fuel"). They bypass get_material_info() and resolve to a
    // MaterialInfo whose symbol is the name itself, mat_code = -1 (no
    // continuous-energy data) -- the multi-group engine keys its data on that
    // symbol. Matched EXACTLY (callers pass the canonical spelling).
    std::set<std::string> custom_materials_;
    MaterialInfo resolve_material(const std::string& name) const;

    // Circle index: a uniform grid over the world used ONLY to find which circles
    // can contain a point or be crossed by a ray, so material_at() and
    // distance_to_boundary() test a few circles instead of all of them. It is not a
    // transport boundary (no extra steps) and independent of x_grid / y_grid, so
    // results are the same as scanning every circle. Built by build_circle_index();
    // while it is missing or out of date (circles added later) every query falls
    // back to scanning all circles.
    int cidx_nx_ = 0, cidx_ny_ = 0;
    double cidx_hx_ = 0.0, cidx_hy_ = 0.0;
    std::vector<int> cidx_start_;   // circles of index cell k = j * cidx_nx_ + i are
    std::vector<int> cidx_items_;   // cidx_items_[cidx_start_[k] .. cidx_start_[k + 1]), ascending
    std::size_t cidx_n_circles_ = 0;
    bool circle_index_ready(double x, double y) const;

public:
    Grid(double x_world, double y_world,
         const std::vector<double>& x_grid,
         const std::vector<double>& y_grid,
         const std::vector<std::vector<std::string>>& material_matrix,
         const std::string& bc_left  = "vacuum",
         const std::string& bc_right = "vacuum",
         const std::string& bc_bottom = "vacuum",
         const std::string& bc_top   = "vacuum",
         const std::vector<std::string>& custom_materials = {});

    double world_max_x() const { return x_edges.back(); }
    double world_max_y() const { return y_edges.back(); }
    int nx() const { return static_cast<int>(regions.size()); }
    int ny() const { return regions.empty() ? 0 : static_cast<int>(regions[0].size()); }

    bool find_index(double x, double y, int& ix, int& iy) const;

    // Same result as find_index(), for a neutron that has just moved a little
    // from cell (ix, iy) (across a circle, a grid line or onto a world edge):
    // first checks that cell, then its neighbours, and only then searches the
    // edges. Most crossings are circle boundaries inside the same cell.
    // (ix, iy) must be a valid cell on entry; unchanged when it returns false.
    bool relocate(double x, double y, int& ix, int& iy) const;

    const Region& region_at(int ix, int iy) const { return regions[ix][iy]; }

    // register a true circular region; throws if it doesn't fit entirely inside the world
    void add_circle(double cx, double cy, double r, const std::string& material_name);
    int num_circles() const { return static_cast<int>(circles.size()); }

    // (re)build the circle index from the current circles; call after the last
    // add_circle(). Cell size = the median circle radius (at most 2^20 cells).
    void build_circle_index();

    // set MaterialInfo::mg_id of every cell and circle: id_of(symbol), -1 if unknown
    template <class IdOf>
    void assign_material_ids(IdOf&& id_of) {
        for (auto& column : regions)
            for (auto& r : column) r.material.mg_id = id_of(r.material.symbol);
        for (auto& c : circles) c.material.mg_id = id_of(c.material.symbol);
    }
    int circle_index_nx() const { return cidx_nx_; }
    int circle_index_ny() const { return cidx_ny_; }
    const CircleRegion& circle_at_index(int i) const { return circles[i]; }

    // actual material at a point, accounting for circles drawn on top of the grid cell
    const MaterialInfo& material_at(double x, double y, int ix, int iy) const;

    // distance to boundary; hit_side is set when the boundary hit is a world edge.
    // Also checks every circle for a line-circle intersection along (mu_x, mu_y) --
    // whichever event (rectangle edge or circle boundary) is closer wins. A world edge
    // reached within kNudge of the nearest interior boundary (e.g. a grid line meeting
    // the world edge), or a point already outside the world, gives the world edge, so
    // the caller reflects / leaks instead of nudging the neutron out of the world.
    double distance_to_boundary(double x, double y, double mu_x, double mu_y,
                                 int ix, int iy, Side& hit_side) const;

    BoundaryType bc_for_side(Side s) const;
};