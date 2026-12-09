#include "simulation_mg.hpp"
#include "physics.hpp"
#include "rng.hpp"
#include "exporter.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <random>
#include <iomanip>
#include <sstream>
#include <stdexcept>

#include <pybind11/pybind11.h>
namespace py = pybind11;

SimulationMG::SimulationMG(int N, double x_world, double y_world,
                        const std::vector<double>& x_grid,
                        const std::vector<double>& y_grid,
                        const std::vector<std::vector<std::string>>& material_matrix,
                        const std::vector<std::vector<double>>& sources,
                        const std::vector<double>& circle_cx,
                        const std::vector<double>& circle_cy,
                        const std::vector<double>& circle_r,
                        const std::vector<std::string>& circle_material,
                        const std::vector<double>& circle_source,
                        int max_save,
                        int tally_res_x_,
                        int tally_res_y_,
                        const std::string& bc_top,
                        const std::string& bc_bot,
                        const std::string& bc_left,
                        const std::string& bc_right,
                        const std::vector<std::string>& custom_materials)
    : N_particles(N),
      grid(x_world, y_world, x_grid, y_grid, material_matrix,
           bc_left, bc_right, bc_bot, bc_top, custom_materials),
      max_history_save(max_save),
      // 0 (unset) falls back to one tally cell per world unit -- e.g. a
      // 60x50 world defaults to a 60x50 tally grid (1x1 cells)
      tally_res_x(tally_res_x_ > 0 ? tally_res_x_ : std::max(1, static_cast<int>(std::lround(x_world)))),
      tally_res_y(tally_res_y_ > 0 ? tally_res_y_ : std::max(1, static_cast<int>(std::lround(y_world)))) {

    // -- geometry / source setup: identical logic to Simulation's constructor --
    int nx = grid.nx();
    int ny = grid.ny();
    n_grid_cells = nx * ny;

    if (static_cast<int>(sources.size()) != ny)
        throw std::invalid_argument(
            "sources row count (" + std::to_string(sources.size()) +
            ") must be same as len(y_grid)+1 = " + std::to_string(ny));

    int n_circles = static_cast<int>(circle_cx.size());
    if (static_cast<int>(circle_cy.size()) != n_circles ||
        static_cast<int>(circle_r.size()) != n_circles ||
        static_cast<int>(circle_material.size()) != n_circles ||
        static_cast<int>(circle_source.size()) != n_circles)
        throw std::invalid_argument(
            "circle_cx, circle_cy, circle_r, circle_material, circle_source must all have the same length");

    flat_source_weights.resize(n_grid_cells + n_circles);
    double total = 0.0;
    for (int row = 0; row < ny; ++row) {
        if (static_cast<int>(sources[row].size()) != nx)
            throw std::invalid_argument(
                "sources row " + std::to_string(row) +
                " col count must be same as len(x_grid)+1 = " + std::to_string(nx));

        int iy = ny - 1 - row;
        for (int col = 0; col < nx; ++col) {
            int ix = col;
            double w = sources[row][col];
            if (w < 0.0)
                throw std::invalid_argument("sources can't be negative value");
            flat_source_weights[ix * ny + iy] = w;
            total += w;
        }
    }

    for (int i = 0; i < n_circles; ++i) {
        if (circle_source[i] < 0.0)
            throw std::invalid_argument("circle source can't be negative value");
        grid.add_circle(circle_cx[i], circle_cy[i], circle_r[i], circle_material[i]);
        flat_source_weights[n_grid_cells + i] = circle_source[i];
        total += circle_source[i];
    }
    grid.build_circle_index();  // all circles are in: index them for fast lookups

    if (total <= 0.0)
        throw std::invalid_argument("sum of all sources (grid cells + circles) must be greater than 0");
}

SimulationMG::GroupComp SimulationMG::build_component(
    int n_groups_, const std::string& what,
    const std::vector<double>& st,
    const std::vector<double>& ss,
    const std::vector<double>& sf,
    const std::vector<double>& nu_m,
    const std::vector<double>& chi_f,
    const std::vector<std::vector<double>>& chi_s,
    const std::vector<double>& sn2n,
    const std::vector<std::vector<double>>& chi_n2n
) {
    if (static_cast<int>(st.size()) != n_groups_)
        throw std::invalid_argument("sigma_t for " + what + " must have exactly n_groups elements");
    if (static_cast<int>(ss.size()) != n_groups_)
        throw std::invalid_argument("sigma_s missing or wrong length for " + what);
    if (static_cast<int>(sf.size()) != n_groups_)
        throw std::invalid_argument("sigma_f wrong length for " + what);
    if (static_cast<int>(nu_m.size()) != n_groups_)
        throw std::invalid_argument("nu wrong length for " + what);
    // sigma_n2n is optional: empty = no (n,2n) (all zeros)
    if (!sn2n.empty() && static_cast<int>(sn2n.size()) != n_groups_)
        throw std::invalid_argument("sigma_n2n for " + what + " must have exactly n_groups elements");
    const std::vector<double> n2n = sn2n.empty() ? std::vector<double>(n_groups_, 0.0) : sn2n;

    for (int g = 0; g < n_groups_; ++g) {
        if (!std::isfinite(n2n[g]) || n2n[g] < 0.0)
            throw std::invalid_argument("sigma_n2n must be finite and non-negative at group " +
                                         std::to_string(g) + " for " + what);
        if (ss[g] + sf[g] + n2n[g] > st[g] * (1.0 + 1e-9) + 1e-12)
            throw std::invalid_argument("sigma_s + sigma_f + sigma_n2n exceeds sigma_t at group " +
                                         std::to_string(g) + " for " + what);
        if (nu_m[g] < 0.0)
            throw std::invalid_argument("nu can't be negative at group " + std::to_string(g) +
                                         " for " + what);
    }

    GroupComp comp;
    comp.sigma_t = st;
    comp.sigma_s = ss;
    comp.sigma_f = sf;
    comp.nu = nu_m;
    comp.sigma_n2n = n2n;

    // chi_fission is optional, but "absent" means something different from
    // zeros (inherit the parent's group), so only a component that really
    // gives a chi gets one
    if (!chi_f.empty()) {
        if (static_cast<int>(chi_f.size()) != n_groups_)
            throw std::invalid_argument("chi_fission for " + what + " must have exactly n_groups elements");
        double total = 0.0;
        for (int g = 0; g < n_groups_; ++g) {
            if (!std::isfinite(chi_f[g]) || chi_f[g] < 0.0)
                throw std::invalid_argument("chi_fission must be finite and non-negative, got " +
                                             std::to_string(chi_f[g]) + " at group " + std::to_string(g) +
                                             " for " + what);
            total += chi_f[g];
        }
        if (!(total > 0.0))
            throw std::invalid_argument("chi_fission for " + what +
                                         " must have a positive sum (can't normalize all zeros)");

        std::vector<double> cdf(n_groups_);
        double running = 0.0;
        for (int g = 0; g < n_groups_; ++g) {
            running += chi_f[g];
            cdf[g] = running / total;
        }
        cdf.back() = 1.0;  // kill any rounding gap, so a draw u < 1 always lands on a group
        comp.has_chi_f = true;
        comp.chi_cdf = std::move(cdf);
    }

    // same for chi_scatter: only a component that really gives a matrix gets one
    // ("absent" = the older uniform [0, g] rule), stored as one cdf per row
    if (!chi_s.empty()) {
        if (static_cast<int>(chi_s.size()) != n_groups_)
            throw std::invalid_argument("chi_scatter for " + what +
                                         " must have exactly n_groups rows (one per group before the scatter)");

        std::vector<std::vector<double>> cdf_rows(n_groups_);
        for (int g = 0; g < n_groups_; ++g) {
            const auto& row = chi_s[g];
            if (static_cast<int>(row.size()) != n_groups_)
                throw std::invalid_argument("chi_scatter row " + std::to_string(g) + " for " + what +
                                             " must have exactly n_groups elements");
            double total = 0.0;
            for (int j = 0; j < n_groups_; ++j) {
                if (!std::isfinite(row[j]) || row[j] < 0.0)
                    throw std::invalid_argument("chi_scatter must be finite and non-negative, got " +
                                                 std::to_string(row[j]) + " at row " + std::to_string(g) +
                                                 ", column " + std::to_string(j) + " for " + what);
                total += row[j];
            }

            std::vector<double> cdf(n_groups_);
            if (total > 0.0) {
                double running = 0.0;
                for (int j = 0; j < n_groups_; ++j) {
                    running += row[j];
                    cdf[j] = running / total;
                }
                cdf.back() = 1.0;  // kill any rounding gap, so a draw u < 1 always lands on a group
            } else {
                // nothing to normalize. Only fine if neutrons never scatter out of group g
                if (ss[g] > 0.0)
                    throw std::invalid_argument("chi_scatter row " + std::to_string(g) + " for " + what +
                                                 " sums to zero, but sigma_s[" + std::to_string(g) +
                                                 "] > 0 (a scattered neutron would have nowhere to go)");
                // never sampled; park a harmless "stay in group g" row
                for (int j = 0; j < n_groups_; ++j) cdf[j] = (j >= g) ? 1.0 : 0.0;
            }
            cdf_rows[g] = std::move(cdf);
        }
        comp.has_chi_s = true;
        comp.chi_scatter_cdf = std::move(cdf_rows);
    }

    // chi_n2n: same per-row cdf as chi_scatter. Required as soon as some
    // sigma_n2n > 0; a component without any (n,2n) needs (and keeps) none.
    bool any_n2n = false;
    for (int g = 0; g < n_groups_; ++g) any_n2n = any_n2n || n2n[g] > 0.0;
    if (any_n2n && chi_n2n.empty())
        throw std::invalid_argument("sigma_n2n > 0 for " + what +
                                     " needs chi_n2n (where the two outgoing neutrons go)");
    if (!chi_n2n.empty()) {
        if (static_cast<int>(chi_n2n.size()) != n_groups_)
            throw std::invalid_argument("chi_n2n for " + what + " must have exactly n_groups rows");
        std::vector<std::vector<double>> cdf_rows(n_groups_);
        for (int g = 0; g < n_groups_; ++g) {
            const auto& row = chi_n2n[g];
            if (static_cast<int>(row.size()) != n_groups_)
                throw std::invalid_argument("chi_n2n row " + std::to_string(g) + " for " + what +
                                             " must have exactly n_groups elements");
            double total = 0.0;
            for (int j = 0; j < n_groups_; ++j) {
                if (!std::isfinite(row[j]) || row[j] < 0.0)
                    throw std::invalid_argument("chi_n2n must be finite and non-negative, got " +
                                                 std::to_string(row[j]) + " at row " + std::to_string(g) +
                                                 ", column " + std::to_string(j) + " for " + what);
                total += row[j];
            }
            std::vector<double> cdf(n_groups_);
            if (total > 0.0) {
                double running = 0.0;
                for (int j = 0; j < n_groups_; ++j) {
                    running += row[j];
                    cdf[j] = running / total;
                }
                cdf.back() = 1.0;
            } else {
                if (n2n[g] > 0.0)
                    throw std::invalid_argument("chi_n2n row " + std::to_string(g) + " for " + what +
                                                 " sums to zero, but sigma_n2n[" + std::to_string(g) + "] > 0");
                for (int j = 0; j < n_groups_; ++j) cdf[j] = (j >= g) ? 1.0 : 0.0;  // never sampled
            }
            cdf_rows[g] = std::move(cdf);
        }
        comp.has_n2n = any_n2n;
        comp.chi_n2n_cdf = std::move(cdf_rows);
    }

    return comp;
}

void SimulationMG::set_group_data(
    int n_groups_,
    const std::map<std::string, std::vector<double>>& sigma_t_,
    const std::map<std::string, std::vector<double>>& sigma_s_,
    const std::map<std::string, std::vector<double>>& sigma_f_,
    const std::map<std::string, std::vector<double>>& nu_,
    const std::map<std::string, std::vector<double>>& chi_fission_,
    const std::map<std::string, std::vector<std::vector<double>>>& chi_scatter_,
    const std::map<std::string, std::vector<double>>& sigma_n2n_,
    const std::map<std::string, std::vector<std::vector<double>>>& chi_n2n_
) {
    if (n_groups_ <= 0)
        throw std::invalid_argument("n_groups must be positive");

    // Built into a local map and only swapped in once EVERY material validated,
    // so a failed call leaves any previous data intact.
    std::map<std::string, GroupMat> built;

    for (const auto& kv : sigma_t_) {
        const std::string& name = kv.first;
        const std::string what = "material '" + name + "'";

        // sigma_f and nu are optional per material: a material missing from those
        // maps gets zeros (no fission). sigma_s is mandatory: a missing one is
        // passed on as an empty vector, which build_component reports.
        const std::vector<double> none;
        const std::vector<double> zeros(n_groups_, 0.0);
        const auto ss_it = sigma_s_.find(name);
        const auto sf_it = sigma_f_.find(name);
        const auto nu_it = nu_.find(name);
        const auto cf_it = chi_fission_.find(name);
        const auto cs_it = chi_scatter_.find(name);
        const auto n2_it = sigma_n2n_.find(name);
        const auto cn_it = chi_n2n_.find(name);
        static const std::vector<std::vector<double>> no_matrix;

        GroupComp comp = build_component(
            n_groups_, what, kv.second,
            ss_it != sigma_s_.end() ? ss_it->second : none,
            sf_it != sigma_f_.end() ? sf_it->second : zeros,
            nu_it != nu_.end() ? nu_it->second : zeros,
            cf_it != chi_fission_.end() ? cf_it->second : none,
            cs_it != chi_scatter_.end() ? cs_it->second : no_matrix,
            n2_it != sigma_n2n_.end() ? n2_it->second : none,
            cn_it != chi_n2n_.end() ? cn_it->second : no_matrix);

        // a plain material is a mixture of ONE component: totals == the component
        GroupMat mat;
        mat.sigma_t = comp.sigma_t;
        mat.sigma_s = comp.sigma_s;
        mat.sigma_f = comp.sigma_f;
        mat.sigma_n2n = comp.sigma_n2n;
        mat.comps.push_back(std::move(comp));
        built[name] = std::move(mat);
    }

    n_groups = n_groups_;
    materials = std::move(built);
}

void SimulationMG::add_mixture(
    const std::string& name,
    const std::vector<std::string>& component_names,
    const std::vector<std::vector<double>>& sigma_t_,
    const std::vector<std::vector<double>>& sigma_s_,
    const std::vector<std::vector<double>>& sigma_f_,
    const std::vector<std::vector<double>>& nu_,
    const std::vector<std::vector<double>>& chi_fission_,
    const std::vector<std::vector<std::vector<double>>>& chi_scatter_,
    const std::vector<std::vector<double>>& sigma_n2n_,
    const std::vector<std::vector<std::vector<double>>>& chi_n2n_
) {
    if (n_groups <= 0)
        throw std::invalid_argument("set_group_data() must be called before add_mixture()");
    if (name.empty())
        throw std::invalid_argument("mixture name can't be empty");
    if (materials.count(name))
        throw std::invalid_argument("material '" + name + "' is already defined -- a mixture can't "
                                     "reuse the name of another material");

    const size_t n = component_names.size();
    if (n == 0)
        throw std::invalid_argument("mixture '" + name + "' needs at least one component");
    if (sigma_t_.size() != n || sigma_s_.size() != n || sigma_f_.size() != n || nu_.size() != n ||
        chi_fission_.size() != n || chi_scatter_.size() != n)
        throw std::invalid_argument("mixture '" + name + "': every per-component argument must have "
                                     "one entry per component (" + std::to_string(n) + ")");
    // the (n,2n) lists are optional as a whole: empty = no component has (n,2n)
    if ((!sigma_n2n_.empty() && sigma_n2n_.size() != n) || (!chi_n2n_.empty() && chi_n2n_.size() != n))
        throw std::invalid_argument("mixture '" + name + "': sigma_n2n / chi_n2n must be empty or have "
                                     "one entry per component (" + std::to_string(n) + ")");
    static const std::vector<double> no_vector;
    static const std::vector<std::vector<double>> no_matrix;

    GroupMat mat;
    mat.sigma_t.assign(n_groups, 0.0);
    mat.sigma_s.assign(n_groups, 0.0);
    mat.sigma_f.assign(n_groups, 0.0);
    mat.sigma_n2n.assign(n_groups, 0.0);

    for (size_t i = 0; i < n; ++i) {
        const std::string what = "component '" + component_names[i] + "' of mixture '" + name + "'";
        GroupComp comp = build_component(n_groups, what, sigma_t_[i], sigma_s_[i], sigma_f_[i],
                                         nu_[i], chi_fission_[i], chi_scatter_[i],
                                         sigma_n2n_.empty() ? no_vector : sigma_n2n_[i],
                                         chi_n2n_.empty() ? no_matrix : chi_n2n_[i]);
        for (int g = 0; g < n_groups; ++g) {
            mat.sigma_t[g] += comp.sigma_t[g];
            mat.sigma_s[g] += comp.sigma_s[g];
            mat.sigma_f[g] += comp.sigma_f[g];
            mat.sigma_n2n[g] += comp.sigma_n2n[g];
        }
        mat.comps.push_back(std::move(comp));
    }

    materials[name] = std::move(mat);
}

void SimulationMG::transport_one(double x, double y, double mu_x, double mu_y, int g, int ix, int iy,
                                 std::mt19937& gen,
                                 std::vector<double>* h_x, std::vector<double>* h_y) {
    std::uniform_real_distribution<double> dist_R(0.0, 1.0);
    std::uniform_real_distribution<double> dist_phi(0.0, 2.0 * M_PI);
    const bool save_history = (h_x != nullptr && h_y != nullptr);

    bool alive = true;
    // Guards against a medium with zero absorption/fission probability inside
    // an all-reflective enclosure, where a neutron can never leak or die and
    // this loop would otherwise never return (and, since it never reaches a
    // Python-visible frame, Ctrl-C could not interrupt it either).
    constexpr long long kMaxCollisions = 5'000'000;
    long long n_collisions = 0;
    while (alive) {
        if ((++n_collisions % 100'000) == 0) {
            if (PyErr_CheckSignals() != 0) throw py::error_already_set();
            if (n_collisions >= kMaxCollisions)
                throw std::runtime_error(
                    "transport_one: exceeded " + std::to_string(kMaxCollisions) +
                    " collisions for a single neutron. This usually means the medium has "
                    "zero absorption/fission probability in some group while all boundaries "
                    "are reflective, so the neutron can never leak or die. Check sigma_a "
                    "(sigma_t - sigma_s - sigma_f - sigma_n2n) and the geometry's boundary conditions.");
        }
        const MaterialInfo& cur_mat = grid.material_at(x, y, ix, iy);
        // by index (no string compare); a material without group data keeps
        // mg_id = -1 and is looked up by name, which reports it as before
        const GroupMat& mat = cur_mat.mg_id >= 0 ? *material_table[cur_mat.mg_id]
                                                 : materials.at(cur_mat.symbol);

        // TOTALS over the material's components: they set the distance to
        // collision and the flux / reaction-rate tallies of this segment
        double Sigma_t = mat.sigma_t[g];
        double Sigma_s = mat.sigma_s[g];
        double Sigma_f = mat.sigma_f[g];
        double Sigma_n2n = mat.sigma_n2n[g];
        double Sigma_a = Sigma_t - Sigma_s - Sigma_f - Sigma_n2n; // pure capture

        double R = dist_R(gen);
        double d_coll = -std::log(R) / Sigma_t;

        Side hit_side;
        double d_surf = grid.distance_to_boundary(x, y, mu_x, mu_y, ix, iy, hit_side);

        double d = std::min(d_coll, d_surf);
        double x_prev = x, y_prev = y;
        x += d * mu_x;
        y += d * mu_y;
        // Sigma_f / Sigma_a of THIS segment's material and group (a segment never
        // spans two materials); Sigma_a clamped so inconsistent data can't score negative
        results.add_flux_track(x_prev, y_prev, x, y, g, Sigma_f, std::max(0.0, Sigma_a));
        results.n2n_rate += d * Sigma_n2n;  // track-length estimate of the number of (n,2n) reactions

        if (d_coll >= d_surf) {
            if (hit_side != Side::None) {
                BoundaryType bc = grid.bc_for_side(hit_side);
                if (bc == BoundaryType::Vacuum) {
                    switch (hit_side) {
                        case Side::Left:   results.leak_left++;   break;
                        case Side::Right:  results.leak_right++;  break;
                        case Side::Bottom: results.leak_bottom++; break;
                        case Side::Top:    results.leak_top++;    break;
                        default: break;
                    }
                    results.G_leak.push_back(g);
                    alive = false;
                    break;
                } else {
                    if (hit_side == Side::Left || hit_side == Side::Right) mu_x = -mu_x;
                    else mu_y = -mu_y;
                    // the edge point may lie in another cell (an interior grid line
                    // within kNudge of the edge was passed on the way)
                    grid.relocate(x, y, ix, iy);
                    if (save_history) { h_x->push_back(x); h_y->push_back(y); }
                    continue;
                }
            }
            x += kNudge * mu_x;
            y += kNudge * mu_y;
            if (!grid.relocate(x, y, ix, iy)) {
                // safety net (distance_to_boundary should prevent this): never continue
                // from outside the world with a stale cell -- step back; the next
                // distance_to_boundary call returns the world edge
                x -= kNudge * mu_x;
                y -= kNudge * mu_y;
            }
            continue;
        }

        if (save_history) { h_x->push_back(x); h_y->push_back(y); }

        // Which nuclide was hit? Only a mixture needs a draw: nuclide i is chosen
        // with probability Sigma_t,i(g) / Sigma_t(g), by slicing [0, Sigma_t) into
        // one interval per component. A one-component material skips the draw
        // entirely (so it consumes exactly the random numbers it always did).
        const GroupComp* comp = &mat.comps[0];
        double Sigma_t_ev = Sigma_t, Sigma_s_ev = Sigma_s, Sigma_a_ev = Sigma_a, Sigma_n2n_ev = Sigma_n2n;
        if (mat.comps.size() > 1) {
            const double u = dist_R(gen) * Sigma_t;
            double acc = 0.0;
            size_t sel = 0, last_positive = 0;
            bool found = false;
            for (size_t i = 0; i < mat.comps.size(); ++i) {
                const double w = mat.comps[i].sigma_t[g];
                if (w > 0.0) last_positive = i;
                acc += w;
                if (u < acc) { sel = i; found = true; break; }
            }
            // u < Sigma_t, so only floating-point rounding of the running sum can
            // get here; fall back to the last nuclide that can collide at all
            if (!found) sel = last_positive;
            comp = &mat.comps[sel];
            Sigma_t_ev = comp->sigma_t[g];
            Sigma_s_ev = comp->sigma_s[g];
            Sigma_n2n_ev = comp->sigma_n2n[g];
            Sigma_a_ev = Sigma_t_ev - Sigma_s_ev - comp->sigma_f[g] - Sigma_n2n_ev;
        }

        // pick event by slicing [0, Sigma_t,i) into scatter / (n,2n) / capture / fission,
        // using the data of the nuclide that was hit. Without (n,2n) data Sigma_n2n_ev
        // is 0: the (n,2n) slice is empty and the draws are the same as before it existed.
        double P = dist_R(gen) * Sigma_t_ev;
        if (P < Sigma_s_ev) {
            // isotropic scatter. New group: row g of this material's chi_scatter if it has
            // one (a draw from that row's cdf -- any group is allowed), otherwise the
            // older rule, uniform in [0, g]
            double phi = dist_phi(gen);
            mu_x = std::cos(phi);
            mu_y = std::sin(phi);

            if (comp->has_chi_s) {
                const std::vector<double>& row_cdf = comp->chi_scatter_cdf[g];
                // first group whose cumulative probability exceeds u. Columns with
                // probability 0 repeat the previous cdf value, so they are never picked.
                double u = dist_R(gen);
                g = static_cast<int>(std::upper_bound(row_cdf.begin(), row_cdf.end(), u) - row_cdf.begin());
            } else {
                std::uniform_int_distribution<int> dist_newg(0, g);
                g = dist_newg(gen);
            }
        } else if (P < Sigma_s_ev + Sigma_n2n_ev) {
            // (n,2n): one neutron in, two out, both isotropic, each with its own group
            // drawn from row g of the hit nuclide's chi_n2n. This neutron carries on as
            // the first one; the second waits in secondary_bank (same history,
            // same generation -- transported once this neutron has died).
            results.n2n_events++;
            const std::vector<double>& row_cdf = comp->chi_n2n_cdf[g];
            double phi1 = dist_phi(gen);
            int g1 = static_cast<int>(std::upper_bound(row_cdf.begin(), row_cdf.end(), dist_R(gen)) - row_cdf.begin());
            double phi2 = dist_phi(gen);
            int g2 = static_cast<int>(std::upper_bound(row_cdf.begin(), row_cdf.end(), dist_R(gen)) - row_cdf.begin());
            secondary_bank.push_back({x, y, std::cos(phi2), std::sin(phi2), g2});
            mu_x = std::cos(phi1);
            mu_y = std::sin(phi1);
            g = g1;
        } else if (P < Sigma_s_ev + Sigma_n2n_ev + Sigma_a_ev) {
            alive = false;
            results.add_absorp_hit(x, y);
        } else {
            // fission: the parent dies here, its children go into the fission bank.
            // position = parent's position,
            // direction = a fresh isotropic direction for EACH child,
            // group = drawn for EACH child from the chi_fission of the nuclide that fissioned
            //         (independent of the parent's group g); if the nuclide
            //         has no chi_fission, the child just inherits g
            alive = false;
            results.add_fission_hit(x, y);

            const std::vector<double>* cdf = comp->has_chi_f ? &comp->chi_cdf : nullptr;

            int n_children = sample_fission_neutrons(comp->nu[g] / k_current, gen);
            for (int k = 0; k < n_children; ++k) {
                double child_phi = dist_phi(gen);
                int child_g = g;
                if (cdf) {
                    // first group whose cumulative probability exceeds u. Groups with
                    // chi == 0 repeat the previous cdf value, so they are never picked.
                    double u = dist_R(gen);
                    child_g = static_cast<int>(std::upper_bound(cdf->begin(), cdf->end(), u) - cdf->begin());
                }
                fission_bank.push_back({x, y, std::cos(child_phi), std::sin(child_phi), child_g});
            }
        }
    }
}

void SimulationMG::run(int n_gen, double k, std::optional<std::uint64_t> seed, int n_inactive) {
    if (n_groups <= 0)
        throw std::invalid_argument("set_group_data() must be called before run()");
    if (n_gen <= 0)
        throw std::invalid_argument("n_gen must be positive");
    if (n_inactive < 0 || n_inactive >= n_gen)
        throw std::invalid_argument("n_inactive must satisfy 0 <= n_inactive < n_gen (got n_inactive = " +
                                    std::to_string(n_inactive) + ", n_gen = " + std::to_string(n_gen) + ")");
    if (!(k > 0.0))
        throw std::invalid_argument("k must be positive");

    // number the materials and give every cell / circle its material's number, so
    // transport takes the data by index (materials may have changed since the last run)
    material_table.clear();
    std::map<std::string, int> material_id;
    for (const auto& kv : materials) {
        material_id[kv.first] = static_cast<int>(material_table.size());
        material_table.push_back(&kv.second);
    }
    grid.assign_material_ids([&](const std::string& symbol) {
        const auto it = material_id.find(symbol);
        return it == material_id.end() ? -1 : it->second;
    });

    auto start_time = std::chrono::high_resolution_clock::now();

    // Reset state left over from a PREVIOUS run() call on this same object --
    // both the Tally (so results don't silently accumulate across two runs)
    // and the fission bank (an interrupted earlier run() must not leak
    // neutrons into this one; fission_bank.clear() below already covered
    // that half, results = Tally{} covers the rest).
    results = Tally{};
    results.seed = resolve_seed(seed);
    results.n_inactive = n_inactive;
    results.init_region_tally(tally_res_x, tally_res_y, grid.world_max_x(), grid.world_max_y(), n_groups, std_error_enabled,
                              tally_flux, tally_fission_rate, tally_absorp_rate);

    // End of the inactive generations: throw away everything they scored by
    // starting a fresh Tally, keeping only what belongs to the whole run (seed,
    // k per generation, trajectories). Called once, before the first active
    // generation transports anything (and also if the chain dies out before
    // any active generation, so no inactive score is ever reported).
    bool inactive_discarded = (n_inactive == 0);
    auto discard_inactive_scores = [&]() {
        if (inactive_discarded) return;
        inactive_discarded = true;
        Tally fresh;
        fresh.seed = results.seed;
        fresh.n_inactive = results.n_inactive;
        fresh.k_used = std::move(results.k_used);
        fresh.k_estimate = std::move(results.k_estimate);
        fresh.x_history = std::move(results.x_history);
        fresh.y_history = std::move(results.y_history);
        fresh.history_generation = std::move(results.history_generation);
        fresh.init_region_tally(tally_res_x, tally_res_y, grid.world_max_x(), grid.world_max_y(), n_groups, std_error_enabled,
                              tally_flux, tally_fission_rate, tally_absorp_rate);
        results = std::move(fresh);
    };

    fission_bank.clear();
    secondary_bank.clear();
    k_current = k;

    std::mt19937 gen = make_rng(results.seed);
    std::uniform_real_distribution<double> dist_R(0.0, 1.0);
    std::uniform_real_distribution<double> dist_phi(0.0, 2.0 * M_PI);
    std::discrete_distribution<int> region_picker(flat_source_weights.begin(), flat_source_weights.end());
    std::uniform_int_distribution<int> dist_g0(0, n_groups - 1);

    py::print("====================================================");
    py::print(" MCMR Simulation Engine (multi-group)");
    py::print(" Particles / Generation :", N_particles);
    py::print(" Generations            :", n_gen);
    py::print(" Inactive Generations   :", n_inactive);
    py::print(" Number of Groups       :", n_groups);
    py::print(" Seed                   :", results.seed);
    py::print("====================================================");
    py::print("running...");
    py::module_::import("sys").attr("stdout").attr("flush")();

    const int ny = grid.ny();

    // Progress line: current generation + source particle in progress / N + current
    // fission bank size (children accumulated so far THIS generation). Throttled by
    // time (not by particle count) because a supercritical run can sit on one
    // neutron's collision chain for a while -- the bank size is what tells the
    // user something is still happening.
    auto last_print = std::chrono::steady_clock::now();
    auto print_progress = [&](int current, int gen_idx, bool force) {
        auto now = std::chrono::steady_clock::now();
        if (!force && now - last_print < std::chrono::milliseconds(100)) return;
        last_print = now;

        // lets Ctrl+C / "Interrupt kernel" stop a run that never ends
        if (PyErr_CheckSignals() != 0) throw py::error_already_set();

        int percent = N_particles > 0
            ? static_cast<int>(static_cast<long long>(current) * 100 / N_particles)
            : 100;

        std::stringstream ss;
        ss << "\rGen " << gen_idx << "/" << n_gen
           << (gen_idx <= n_inactive ? " (inactive)" : "")
           << " | Particle: [" << current << "/" << N_particles << "] (" << percent << "%)"
           << " | Fission bank: " << fission_bank.size() << "      ";  // trailing spaces wipe a longer old line

        py::print(ss.str(), py::arg("end") = "");
        py::module_::import("sys").attr("stdout").attr("flush")();
    };

    // this generation's population, transported one by one below. Generation 1:
    // sampled from the spatial/group source distribution. Generation >1: N_particles
    // draws WITH REPLACEMENT from the previous generation's fission_bank (a fixed
    // population size regardless of whether the system is sub/super/critical).
    std::vector<BankedNeutron> population;
    population.reserve(N_particles);

    int gen_idx = 1;
    for (; gen_idx <= n_gen; ++gen_idx) {
        population.clear();

        if (gen_idx == 1) {
            for (int i = 0; i < N_particles; ++i) {
                int flat_idx = region_picker(gen);
                double x, y;

                if (flat_idx < n_grid_cells) {
                    int gix = flat_idx / ny;
                    int giy = flat_idx % ny;
                    const Region& r = grid.region_at(gix, giy);
                    x = r.x1 + dist_R(gen) * (r.x2 - r.x1);
                    y = r.y1 + dist_R(gen) * (r.y2 - r.y1);
                } else {
                    const CircleRegion& c = grid.circle_at_index(flat_idx - n_grid_cells);
                    double u = dist_R(gen);
                    double theta = dist_phi(gen);
                    double rr = c.r * std::sqrt(u); // uniform over the disk area
                    x = c.cx + rr * std::cos(theta);
                    y = c.cy + rr * std::sin(theta);
                }

                double phi = dist_phi(gen);
                int g = dist_g0(gen); // group born uniformly
                population.push_back({x, y, std::cos(phi), std::sin(phi), g});
            }
        } else {
            if (fission_bank.empty()) {
                py::print("\nChain died out before generation", gen_idx,
                           "(no fissions in the previous generation) -- stopping early.");
                py::module_::import("sys").attr("stdout").attr("flush")();
                break;
            }
            std::uniform_int_distribution<size_t> dist_bank(0, fission_bank.size() - 1);
            for (int i = 0; i < N_particles; ++i) {
                const BankedNeutron& src = fission_bank[dist_bank(gen)]; // WITH replacement
                double phi = dist_phi(gen); // fresh isotropic direction for each draw
                population.push_back({src.x, src.y, std::cos(phi), std::sin(phi), src.g});
            }
        }

        // this generation's bank has now been fully folded into `population` (or,
        // for generation 1, was already empty) -- clear it so it only accumulates
        // THIS generation's fresh fission events from here on
        fission_bank.clear();

        // first active generation: drop the scores of the inactive ones
        if (gen_idx == n_inactive + 1) discard_inactive_scores();

        // the k this generation runs with (recorded in the XML, not printed)
        results.k_used.push_back(k_current);

        for (int p = 0; p < N_particles; ++p) {
            print_progress(p + 1, gen_idx, p == 0);

            bool save_history = p < max_history_save;
            std::vector<double> h_x, h_y;

            const BankedNeutron& sp = population[p];
            int ix, iy;
            grid.find_index(sp.x, sp.y, ix, iy);

            results.G_born.push_back(sp.g);
            if (save_history) { h_x.push_back(sp.x); h_y.push_back(sp.y); }

            transport_one(sp.x, sp.y, sp.mu_x, sp.mu_y, sp.g, ix, iy, gen,
                          save_history ? &h_x : nullptr,
                          save_history ? &h_y : nullptr);

            // trajectory saving resets every generation: the first max_history_save
            // particles OF EACH GENERATION get their own entry, tagged with gen_idx
            if (save_history) {
                results.x_history.push_back(h_x);
                results.y_history.push_back(h_y);
                results.history_generation.push_back(gen_idx);
            }

            // (n,2n) secondaries of THIS source particle: empty the bank before the
            // next source particle starts. A secondary may itself do (n,2n) and push
            // more; all of them belong to this history. A saved particle's
            // secondaries get their own trajectory entries (same generation tag).
            long long n_sec = 0;
            while (!secondary_bank.empty()) {
                const BankedNeutron sn = secondary_bank.back();
                secondary_bank.pop_back();
                if (++n_sec > 10'000'000)
                    throw std::runtime_error(
                        "more than 10,000,000 (n,2n) secondaries from one source neutron: the (n,2n) "
                        "data multiply without limit (check sigma_n2n against capture and leakage)");
                int sx, sy;
                grid.find_index(sn.x, sn.y, sx, sy);
                std::vector<double> s_x, s_y;
                if (save_history) { s_x.push_back(sn.x); s_y.push_back(sn.y); }
                transport_one(sn.x, sn.y, sn.mu_x, sn.mu_y, sn.g, sx, sy, gen,
                              save_history ? &s_x : nullptr,
                              save_history ? &s_y : nullptr);
                if (save_history) {
                    results.x_history.push_back(std::move(s_x));
                    results.y_history.push_back(std::move(s_y));
                    results.history_generation.push_back(gen_idx);
                }
            }

            results.end_history();  // one population member (+ its secondaries) = one history
        }

        print_progress(N_particles, gen_idx, true);

        // k estimate of this generation. The bank was produced with nu/k_used,
        // so bank/N alone measures k_true/k_used; multiplying by k_used undoes
        // the division and recovers k_true. (Using bank/N directly as the next k
        // makes k oscillate between k_true and ~1 instead of converging.)
        // It becomes the k the NEXT generation divides nu by.
        // (If the bank is empty the next iteration stops early before k_current
        // is ever used, so keep the old value instead of dividing by 0.)
        double k_est = k_current * static_cast<double>(fission_bank.size()) / N_particles;
        results.k_estimate.push_back(k_est);
        if (k_est > 0.0) k_current = k_est;
    }

    // the chain died out before any active generation: report no inactive scores
    if (!inactive_discarded) {
        py::print("Warning: the run stopped before the first active generation (n_inactive =",
                  n_inactive, ") -- the tallies are empty.");
        discard_inactive_scores();
    }

    auto end_time = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> diff = end_time - start_time;
    results.time_taken = diff.count();

    py::print("\n====================================================");
    std::stringstream ss_end;
    ss_end << " Simulation End in " << std::fixed << std::setprecision(4) << results.time_taken << " seconds.";
    py::print(ss_end.str());
    py::print("====================================================\n");
    py::module_::import("sys").attr("stdout").attr("flush")();

    // run() no longer writes to disk on its own -- call sim.export_xml("your_file.xml")
    // explicitly afterward if/when you actually want a file. See export_xml() below.
}

void SimulationMG::export_xml(const std::string& filename) {
    export_to_xml(results, filename);
}
