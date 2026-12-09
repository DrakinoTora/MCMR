#pragma once
#include "particle.hpp"
#include "region.hpp"
#include "material.hpp"
#include "tally.hpp"
#include <cstdint>
#include <optional>
#include <map>
#include <string>
#include <vector>

class Simulation {
private:
    int N_particles;
    Grid grid;
    int max_history_save;

    // weight probability born neutron -- indices [0, n_grid_cells) are grid cells,
    // indices [n_grid_cells, n_grid_cells + n_circles) are circle sources
    std::vector<double> flat_source_weights;
    int n_grid_cells = 0;

    std::map<int, std::vector<double>> E_data_total;
    std::map<int, std::vector<double>> Sig_data_total;
    std::map<int, std::vector<double>> E_data_scatter;
    std::map<int, std::vector<double>> Sig_data_scatter;

    // resolution of the region-based tally grid (see Tally::init_region_tally),
    // fixed at construction time, re-applied to `results` at the top of every run()
    int tally_res_x;
    int tally_res_y;
    bool std_error_enabled = true;  // per-history standard errors of the region tallies
    // track-length tallies scored in the next run() (see Tally::score_flux)
    bool tally_flux = true, tally_fission_rate = true, tally_absorp_rate = true;

    Tally results;

public:
    Simulation(int N, double x_world, double y_world,
           const std::vector<double>& x_grid,
           const std::vector<double>& y_grid,
           const std::vector<std::vector<std::string>>& material_matrix,
           const std::vector<std::vector<double>>& sources,
           const std::vector<double>& circle_cx = {},
           const std::vector<double>& circle_cy = {},
           const std::vector<double>& circle_r = {},
           const std::vector<std::string>& circle_material = {},
           const std::vector<double>& circle_source = {},
           int max_save = 10,
           int tally_res_x = 0,
           int tally_res_y = 0,
           const std::string& bc_top   = "vacuum",
           const std::string& bc_bot   = "vacuum",
           const std::string& bc_left  = "vacuum",
           const std::string& bc_right = "vacuum");

    void set_cross_sections(
        const std::map<int, std::vector<double>>& E_tot,
        const std::map<int, std::vector<double>>& Sig_tot,
        const std::map<int, std::vector<double>>& E_scat,
        const std::map<int, std::vector<double>>& Sig_scat
    );

    // seed: fixed 64-bit seed -> identical results every time (same build/platform).
    // Empty -> a random seed is drawn; it is recorded in get_tally().seed.
    // Turn the per-history standard-error bookkeeping on/off for the next run() (default on).
    void set_std_error(bool on) { std_error_enabled = on; }
    // Choose the track-length tallies of the next run() (default: all on).
    void set_tallies(bool flux, bool fission_rate, bool absorp_rate) {
        tally_flux = flux;
        tally_fission_rate = fission_rate;
        tally_absorp_rate = absorp_rate;
    }
    void run(std::optional<std::uint64_t> seed = std::nullopt);
    void export_xml(const std::string& filename = "mcmr_results.xml");

    Tally get_tally() const { return results; }
};