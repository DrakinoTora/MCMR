#pragma once
#include "region.hpp"
#include "material.hpp"
#include "tally.hpp"
#include <cstdint>
#include <map>
#include <optional>
#include <random>
#include <string>
#include <vector>

// Multi-group (discretized energy) transport, parallel to Simulation (continuous
// energy). Shares Grid/Region/CircleRegion/Tally as-is -- only the energy
// treatment differs:
//   - particle born: group sampled uniform over [0, n_groups)
//   - sigma_t / sigma_s / sigma_f: direct per-group lookup, no interpolation
//   - scatter: isotropic direction, new group sampled uniform over [0, g]
//     (down-scatter only -- group 0 = fastest, higher index = lower energy)
//     -- unless the material has a chi_scatter matrix: then the new group is
//     drawn from ROW g of it (row = group BEFORE the scatter, column = group
//     AFTER, so the top row is the distribution after scattering out of group
//     0). Every row is normalized on its own, and any direction is allowed
//     (the matrix decides what is down- or up-scatter).
//   - (n,2n): a reaction of its own (NOT part of sigma_s). The neutron that
//     reacted carries on as the FIRST outgoing neutron (fresh isotropic
//     direction, group drawn from row g of chi_n2n); the SECOND one (its own
//     isotropic direction, its own draw from the same row) is pushed into
//     secondary_bank. After each source particle, secondary_bank is emptied --
//     every secondary is transported to its death (and may add more) -- before
//     the next source particle starts, all within the SAME history and the
//     SAME generation (never into fission_bank: it is not a fission neutron and
//     is not divided by k). A material without sigma_n2n has none.
//   - event choice at a collision: [0, Sigma_t) is sliced into
//     scatter | (n,2n) | capture | fission, in that order, with
//     capture = Sigma_t - Sigma_s - Sigma_n2n - Sigma_f
//   - fission: the parent dies (tallied into the region tally, at its
//     position) and
//     sample_fission_neutrons(nu[g]) children are pushed into fission_bank:
//     same position as the parent, each with its own isotropic direction.
//     Each child's GROUP is sampled independently from the chi_fission of the
//     material the fission happened in (the spectrum of neutrons born from
//     fission; it does NOT depend on the group of the neutron that caused the
//     fission). chi_fission is normalized, so its weights need not sum to 1.
//     A material with no chi_fission keeps the older rule: child group = parent
//     group.
//
// MIXTURES (several nuclides in one material): a material is a list of
// COMPONENTS, each with its own macroscopic group data (N_i * sigma_i,
// precomputed by the caller). A plain material is simply a list of ONE.
//   - distance to collision uses the SUM over components (Sigma_t = sum_i Sigma_t,i)
//   - at a collision the nuclide i is chosen with probability
//     Sigma_t,i(g) / Sigma_t(g) -- NOT N_i alone: the nuclide must be sampled
//     with the same weight that built Sigma_t, otherwise reaction rates are
//     inconsistent with the collision distance
//   - the reaction (scatter / capture / fission) is then sliced from
//     [0, Sigma_t,i) using that nuclide's own data, and the scatter matrix /
//     chi_fission / nu used afterwards are that nuclide's too
//   - a one-component material draws NO extra random number, so worlds
//     without mixtures give exactly the same results (same seed) as before
//
// GENERATIONS (power iteration / fission-source cycling, standard technique
// for k-eigenvalue problems): run(n_gen) processes n_gen generations, each
// with a FIXED population of N_particles neutrons.
//   - Generation 1: population sampled from the user-specified spatial/group
//     source distribution (exactly like the single-generation run used to).
//   - Generation g>1: population is N_particles draws WITH REPLACEMENT from
//     the fission_bank accumulated during generation g-1 (a bank member can
//     be picked more than once, or not at all) -- each draw keeps the bank
//     entry's birth position and group, but gets its own fresh isotropic
//     direction. This keeps the simulated population size constant across
//     generations regardless of whether the system is sub/super/critical.
//   - Within a generation, a fission does NOT get transported immediately --
//     it only appends children to fission_bank. All N_particles of the
//     current generation are transported first; the bank then becomes next
//     generation's source, and is cleared once population is drawn from it.
//   - If a generation's bank turns out empty (the whole population died out:
//     no fission anywhere), run() stops early -- there's nothing to sample
//     the next generation's population from.
//   - Trajectory saving (max_history_save) resets every generation: the
//     first max_history_save particles OF EACH GENERATION get a
//     <particle_history> entry, tagged with that generation's number.
class SimulationMG {
private:
    // a neutron ready to be transported: either one of this generation's
    // sampled source particles, or (before being resampled into the next
    // generation's population) a fission product waiting in fission_bank.
    struct BankedNeutron {
        double x, y;
        double mu_x, mu_y;
        int g;
    };

    int N_particles;
    Grid grid;
    int max_history_save;
    int n_groups = 0;

    // resolution of the region-based tally grid (see Tally::init_region_tally),
    // fixed at construction time, re-applied to `results` at the top of every run()
    int tally_res_x;
    int tally_res_y;
    bool std_error_enabled = true;  // per-history standard errors of the region tallies
    // track-length tallies scored in the next run() (see Tally::score_flux)
    bool tally_flux = true, tally_fission_rate = true, tally_absorp_rate = true;

    std::vector<double> flat_source_weights;
    int n_grid_cells = 0;

    // Group data of ONE nuclide (or of a whole plain material). Every per-group
    // vector has n_groups elements. All sigma are MACROSCOPIC [1/length].
    struct GroupComp {
        std::vector<double> sigma_t, sigma_s, sigma_f, nu;
        std::vector<double> sigma_n2n;  // (n,2n) reaction; all zeros when not given

        // (n,2n) outgoing-group matrix, one CUMULATIVE normalized distribution per
        // row (same layout as chi_scatter_cdf); each of the two outgoing neutrons
        // draws its group from row g. has_n2n == false: sigma_n2n is all zero.
        bool has_n2n = false;
        std::vector<std::vector<double>> chi_n2n_cdf;

        // fission spectrum chi, stored as a CUMULATIVE normalized distribution
        // (cdf[g] = P(child group <= g), cdf.back() == 1) so a child's group is
        // one uniform draw + a binary search. has_chi_f == false: no chi_fission,
        // fission children inherit the parent's group.
        bool has_chi_f = false;
        std::vector<double> chi_cdf;

        // scatter matrix chi_scatter, stored as one CUMULATIVE normalized
        // distribution per ROW: chi_scatter_cdf[g][j] = P(group after scatter <= j |
        // group before scatter = g), last element of every row == 1.
        // has_chi_s == false: the older rule (uniform over [0, g]).
        bool has_chi_s = false;
        std::vector<std::vector<double>> chi_scatter_cdf;
    };

    // A material (keyed by symbol, e.g. "Fe", or by a mixture name, e.g. "fuel"):
    // one or more components plus their per-group TOTALS, which drive the
    // distance to collision and the flux / reaction-rate tallies.
    struct GroupMat {
        std::vector<GroupComp> comps;  // never empty
        std::vector<double> sigma_t, sigma_s, sigma_f, sigma_n2n;  // sums over comps
    };
    std::map<std::string, GroupMat> materials;
    // materials by MaterialInfo::mg_id (pointers into `materials`), rebuilt at the
    // start of every run(); transport_one() reads a step's data through it
    std::vector<const GroupMat*> material_table;

    // Validate one component's raw arrays and turn them into a GroupComp.
    // `what` completes the error messages ("... for <what>"), e.g. "material 'Fe'"
    // or "component 'U235' of mixture 'fuel'". chi_f / chi_s empty = not given.
    static GroupComp build_component(int n_groups_, const std::string& what,
                                     const std::vector<double>& st,
                                     const std::vector<double>& ss,
                                     const std::vector<double>& sf,
                                     const std::vector<double>& nu_m,
                                     const std::vector<double>& chi_f,
                                     const std::vector<std::vector<double>>& chi_s,
                                     const std::vector<double>& sn2n,
                                     const std::vector<std::vector<double>>& chi_n2n);

    // fission products accumulated during the CURRENT generation, to be
    // resampled (with replacement) into next generation's population. No
    // longer a FIFO -- cleared and rebuilt fresh every generation.
    std::vector<BankedNeutron> fission_bank;

    // second neutrons of (n,2n) reactions, waiting to be transported in the
    // CURRENT history (LIFO). Emptied after every source particle, before the
    // next one starts; never carried across histories or generations.
    std::vector<BankedNeutron> secondary_bank;

    Tally results;

    // k the CURRENT generation divides nu by (every fission samples
    // nu / k_current). run() sets it to its initial k for generation 1, then to
    // k_current * fission_bank.size() / N_particles at the end of each generation.
    double k_current = 1.0;

    // transport ONE neutron until it dies (leak / capture / fission). An
    // (n,2n) on the way pushes its second neutron into secondary_bank.
    // h_x / h_y: trajectory is recorded into them, pass nullptr to not record.
    void transport_one(double x, double y, double mu_x, double mu_y, int g, int ix, int iy,
                       std::mt19937& gen,
                       std::vector<double>* h_x, std::vector<double>* h_y);

public:
    SimulationMG(int N, double x_world, double y_world,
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
           const std::string& bc_right = "vacuum",
           // names in material_matrix / circle_material that are mixtures defined
           // with add_mixture() rather than chemical elements (matched exactly)
           const std::vector<std::string>& custom_materials = {});

    void set_group_data(
        int n_groups_,
        const std::map<std::string, std::vector<double>>& sigma_t_,
        const std::map<std::string, std::vector<double>>& sigma_s_,
        const std::map<std::string, std::vector<double>>& sigma_f_,
        const std::map<std::string, std::vector<double>>& nu_,
        // optional: material -> chi_fission weights (n_groups long, >= 0, sum > 0;
        // normalized here, so they need not sum to 1). A material missing from
        // this map (or mapped to an empty vector) has no chi: children inherit
        // the parent's group.
        const std::map<std::string, std::vector<double>>& chi_fission_ = {},
        // optional: material -> n_groups x n_groups matrix, row = group before the
        // scatter, column = group after. Each row is normalized separately (rows need
        // not sum to 1, and different rows may have different totals). A material
        // missing from this map (or mapped to an empty matrix) has no chi_scatter.
        // A row of all zeros is only accepted for a group with sigma_s == 0 (that
        // group never scatters, so the row is never used).
        const std::map<std::string, std::vector<std::vector<double>>>& chi_scatter_ = {},
        // optional: material -> (n,2n) reaction cross section (n_groups long, >= 0).
        // Missing = no (n,2n). sigma_s + sigma_f + sigma_n2n must not exceed sigma_t.
        const std::map<std::string, std::vector<double>>& sigma_n2n_ = {},
        // optional: material -> n_groups x n_groups (n,2n) matrix, same layout and
        // per-row normalization as chi_scatter; required where sigma_n2n > 0.
        const std::map<std::string, std::vector<std::vector<double>>>& chi_n2n_ = {}
    );

    // Define a MIXTURE material made of several components. Must be called AFTER
    // set_group_data() (it needs n_groups) and BEFORE run(). Every argument list
    // has one entry per component, in the same order:
    //   component_names : labels used only in error messages (e.g. "U235")
    //   sigma_t/s/f, nu : [component][n_groups], MACROSCOPIC (N_i * sigma_i,
    //                     already multiplied by the caller); nu is not scaled
    //   chi_fission     : [component][n_groups], an empty inner vector = none
    //   chi_scatter     : [component][n_groups][n_groups], an empty inner = none
    //   sigma_n2n       : [component][n_groups] MACROSCOPIC, an empty inner = none;
    //                     the whole list may be empty (= no component has (n,2n))
    //   chi_n2n         : [component][n_groups][n_groups], same rules as sigma_n2n
    // `name` is the key the geometry refers to (it must also be listed in the
    // constructor's custom_materials) and must not clash with a material
    // already given to set_group_data().
    void add_mixture(
        const std::string& name,
        const std::vector<std::string>& component_names,
        const std::vector<std::vector<double>>& sigma_t_,
        const std::vector<std::vector<double>>& sigma_s_,
        const std::vector<std::vector<double>>& sigma_f_,
        const std::vector<std::vector<double>>& nu_,
        const std::vector<std::vector<double>>& chi_fission_,
        const std::vector<std::vector<std::vector<double>>>& chi_scatter_,
        const std::vector<std::vector<double>>& sigma_n2n_ = {},
        const std::vector<std::vector<std::vector<double>>>& chi_n2n_ = {}
    );

    // n_gen: number of generations to cycle through (see the class comment
    // above for what a generation is). Default 1 = a single generation
    // sourced from the user-specified spatial/group distribution -- any
    // fission products are left sitting unresampled in fission_bank once
    // run() returns (their parent fission events are still reflected in the
    // region tally; the children themselves are NOT transported). Pass
    // n_gen>1 to cycle the fission
    // source across generations (power iteration).
    //
    // k: initial multiplication factor for generation 1 (default 1.0). Every
    // fission samples sample_fission_neutrons(nu / k_current); after each
    // generation k_current becomes k_current * fission_bank.size() /
    // N_particles for the next one (converges to the actual k). Each generation's k is recorded in Tally::k_used / k_estimate.
    //
    // seed: fixed 64-bit seed -> identical results every time (same build/platform).
    // Empty -> a random seed is drawn; it is recorded in get_tally().seed.
    //
    // n_inactive: number of INACTIVE generations (default 0 = every generation
    // scores, as before). Generations 1..n_inactive run normally -- same
    // transport, same random numbers, k recorded in k_used / k_estimate -- but
    // when generation n_inactive+1 starts, every score they made is thrown away
    // (region tallies, standard errors, n_histories, leakage, G_born / G_leak,
    // (n,2n) counts), so those cover the active generations only. Must satisfy
    // 0 <= n_inactive < n_gen. The random sequence does not depend on
    // n_inactive: the same seed gives the same neutrons, k and trajectories for
    // any n_inactive, and the active tallies equal (tally with n_inactive = 0)
    // minus (tally of the first n_inactive generations).
    //
    // Turn the per-history standard-error bookkeeping on/off for the next run() (default on).
    void set_std_error(bool on) { std_error_enabled = on; }
    // Choose the track-length tallies of the next run() (default: all on).
    void set_tallies(bool flux, bool fission_rate, bool absorp_rate) {
        tally_flux = flux;
        tally_fission_rate = fission_rate;
        tally_absorp_rate = absorp_rate;
    }
    void run(int n_gen = 1, double k = 1.0, std::optional<std::uint64_t> seed = std::nullopt,
             int n_inactive = 0);
    void export_xml(const std::string& filename = "mcmr_results_mg.xml");

    Tally get_tally() const { return results; }
};
