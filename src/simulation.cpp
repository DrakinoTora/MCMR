#include "simulation.hpp"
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

Simulation::Simulation(int N, double x_world, double y_world,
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
                        const std::string& bc_right)
    : N_particles(N),
      grid(x_world, y_world, x_grid, y_grid, material_matrix,
           bc_left, bc_right, bc_bot, bc_top),
      max_history_save(max_save),
      // 0 (unset) falls back to one tally cell per world unit -- e.g. a
      // 60x50 world defaults to a 60x50 tally grid (1x1 cells)
      tally_res_x(tally_res_x_ > 0 ? tally_res_x_ : std::max(1, static_cast<int>(std::lround(x_world)))),
      tally_res_y(tally_res_y_ > 0 ? tally_res_y_ : std::max(1, static_cast<int>(std::lround(y_world)))) {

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

    // register circles on the grid (true geometry, checked in Grid::add_circle) and
    // append their source weight right after the grid cells in the same weight pool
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

void Simulation::set_cross_sections(
    const std::map<int, std::vector<double>>& E_tot,
    const std::map<int, std::vector<double>>& Sig_tot,
    const std::map<int, std::vector<double>>& E_scat,
    const std::map<int, std::vector<double>>& Sig_scat
) {
    E_data_total = E_tot;
    Sig_data_total = Sig_tot;
    E_data_scatter = E_scat;
    Sig_data_scatter = Sig_scat;
}

void Simulation::run(std::optional<std::uint64_t> seed) {
    // Continuous-energy transport needs pointwise cross-section data for every
    // material present in the world. get_material_info() accepts any element
    // (for multi-group mode), but only Be/C/Fe/Pb have data files -- without
    // this check a material like U would only fail deep inside the transport
    // loop as an unhelpful "map::at" error, after the run had already started.
    auto require_data = [&](const MaterialInfo& m) {
        const int c = m.mat_code;
        if (!E_data_total.count(c) || !Sig_data_total.count(c) ||
            !E_data_scatter.count(c) || !Sig_data_scatter.count(c))
            throw std::invalid_argument(
                "Material '" + m.symbol + "' has no continuous-energy cross-section data "
                "(mode='continuous' only works for materials with data files in data/). "
                "Use mode='group' with a MaterialLibrary for this material.");
    };
    for (int ix = 0; ix < grid.nx(); ++ix)
        for (int iy = 0; iy < grid.ny(); ++iy)
            require_data(grid.region_at(ix, iy).material);
    for (int i = 0; i < grid.num_circles(); ++i)
        require_data(grid.circle_at_index(i).material);

    // Reset any state left over from a PREVIOUS run() call on this same object
    // (results, saved-history buffers) so calling run() twice doesn't silently
    // accumulate two runs' worth of particles into one Tally.
    results = Tally{};
    results.seed = resolve_seed(seed);
    results.init_region_tally(tally_res_x, tally_res_y, grid.world_max_x(), grid.world_max_y(), 1, std_error_enabled,
                              tally_flux, tally_fission_rate, tally_absorp_rate);

    py::print("====================================================");
    py::print("              MCMR Simulation Engine               ");
    py::print("====================================================");
    py::print(" Total Particle   :", N_particles);
    py::print(" Seed             :", results.seed);
    py::print("====================================================");
    py::print("running...");

    py::module_::import("sys").attr("stdout").attr("flush")();

    auto start_time = std::chrono::high_resolution_clock::now();

    std::mt19937 gen = make_rng(results.seed);
    std::uniform_real_distribution<double> dist_phi(0.0, 2.0 * M_PI);
    std::uniform_real_distribution<double> dist_R(0.0, 1.0);

    // born region
    std::discrete_distribution<int> region_picker(flat_source_weights.begin(), flat_source_weights.end());
    const int ny = grid.ny();

    int step_update = N_particles / 100;
    if (step_update < 1) step_update = 1;

    for (int i = 0; i < N_particles; ++i) {

        if ((i + 1) % step_update == 0 || i == N_particles - 1) {
            int current = i + 1;
            // Compute in long long: current*100 overflows a 32-bit int once
            // N_particles exceeds ~21.5 million (matches the fix already used in simulation_mg.cpp).
            int percent = static_cast<int>(static_cast<long long>(current) * 100 / N_particles);

            std::stringstream ss;
            ss << "\rProgress: [" << current << "/" << N_particles << "] (" << percent << "%)";

            py::print(ss.str(), py::arg("end") = "");
            py::module_::import("sys").attr("stdout").attr("flush")();
        }

        int flat_idx = region_picker(gen);
        double x, y;

        if (flat_idx < n_grid_cells) {
            // born inside a regular grid cell, uniform over its rectangle
            int gix = flat_idx / ny;
            int giy = flat_idx % ny;
            const Region& birth_region = grid.region_at(gix, giy);

            std::uniform_real_distribution<double> dist_bx(birth_region.x1, birth_region.x2);
            std::uniform_real_distribution<double> dist_by(birth_region.y1, birth_region.y2);
            x = dist_bx(gen);
            y = dist_by(gen);
        } else {
            // born inside a circle source, uniform over its disk:
            // r = R * sqrt(u), theta = uniform(0, 2*pi) -- keeps density uniform in area,
            // NOT uniform in r (a naive r = R*u would bunch points near the center)
            const CircleRegion& c = grid.circle_at_index(flat_idx - n_grid_cells);
            double u = dist_R(gen);
            double theta = dist_phi(gen);
            double rr = c.r * std::sqrt(u);
            x = c.cx + rr * std::cos(theta);
            y = c.cy + rr * std::sin(theta);
        }

        int ix, iy;
        grid.find_index(x, y, ix, iy);

        double phi = dist_phi(gen);
        double mu_x = std::cos(phi);
        double mu_y = std::sin(phi);
        double E = watt_sample_single(gen);

        results.E_born.push_back(E);

        std::vector<double> h_x, h_y;
        bool save_history = (i < max_history_save);
        if (save_history) {
            h_x.push_back(x);
            h_y.push_back(y);
        }

        bool alive = true;
        while (alive) {
            const MaterialInfo& cur_mat = grid.material_at(x, y, ix, iy);

            // Sigma_count returns the microscopic cross section sigma [barn] interpolated
            // from data. Convert to macroscopic Sigma [cm^-1] with the atomic number
            // density: Sigma = sigma[barn] * atom_density[atoms/cm^3] * 1e-24[cm^2/barn].
            const double barn_to_Sigma = cur_mat.atom_density * 1e-24;
            double Sigma_t = Sigma_count(E_data_total.at(cur_mat.mat_code), Sig_data_total.at(cur_mat.mat_code), E) * barn_to_Sigma;
            double Sigma_s = Sigma_count(E_data_scatter.at(cur_mat.mat_code), Sig_data_scatter.at(cur_mat.mat_code), E) * barn_to_Sigma;

            double R = dist_R(gen);
            double d_coll = -std::log(R) / Sigma_t;

            Side hit_side;
            double d_surf = grid.distance_to_boundary(x, y, mu_x, mu_y, ix, iy, hit_side);

            double d = std::min(d_coll, d_surf);
            double x_prev = x, y_prev = y;
            x += d * mu_x;
            y += d * mu_y;
            // continuous mode: no fission model (sigma_f = 0); absorption is whatever
            // is not scattering, same rule the collision below uses
            results.add_flux_track(x_prev, y_prev, x, y, 0, 0.0, std::max(0.0, Sigma_t - Sigma_s));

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
                        results.E_leak.push_back(E);
                        alive = false;
                        break;
                    } else {
                        if (hit_side == Side::Left || hit_side == Side::Right) {
                            mu_x = -mu_x;
                        } else {
                            mu_y = -mu_y;
                        }
                        // the edge point may lie in another cell (an interior grid line
                        // within kNudge of the edge was passed on the way)
                        grid.relocate(x, y, ix, iy);
                        if (save_history) {
                            h_x.push_back(x);
                            h_y.push_back(y);
                        }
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

            if (save_history) {
                h_x.push_back(x);
                h_y.push_back(y);
            }

            double P_scatter = Sigma_s / Sigma_t;
            double P = dist_R(gen);

            if (P < P_scatter) {
                // energy loss AND new direction both come from one CM-frame
                // scattering angle, relative to the incoming direction
                scatter_elastic(cur_mat.A, E, mu_x, mu_y, gen);
            } else {
                alive = false;
                results.add_absorp_hit(x, y);
            }
        }

        results.end_history();  // one source particle = one history (for tally standard errors)

        if (save_history) {
            results.x_history.push_back(h_x);
            results.y_history.push_back(h_y);
        }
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

void Simulation::export_xml(const std::string& filename) {
    export_to_xml(results, filename);
}