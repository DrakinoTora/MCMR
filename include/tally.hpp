#pragma once
#include <cstdint>
#include <vector>
#include <string>

// Per-history second-moment accumulator for region tallies, used for their
// standard errors. A "history" = one source neutron transported until it dies
// (continuous: one of the N particles; group mode: one population member of
// one generation -- its fission children are banked, not part of the history).
// It holds `channels` tallies that always score the SAME index together
// (track tallies: flux, fission rate, absorption rate), interleaved per index:
//   buf[idx*channels + c]    : this history's score so far (reset at flush)
//   sum_sq[idx*channels + c] : sum over finished histories of (score)^2
// Only indices a history actually touched are flushed/reset, so the cost per
// history is proportional to the cells it crossed, not to the grid size.
// For per-group tallies (groups > 1) it also keeps the second moment of the
// GROUP-SUMMED score per cell (tot_sum_sq), needed for the standard error of
// the all-group total (which is NOT the sum of the per-group errors).
struct HistoryAccum {
    std::vector<double> buf;
    std::vector<double> sum_sq;
    std::vector<size_t> touched;
    std::vector<unsigned char> marked;   // index already in `touched` this history (add3)
    std::vector<double> tot_buf;
    std::vector<double> tot_sum_sq;
    std::vector<size_t> tot_touched;
    size_t cells = 0;
    int groups = 1;
    int channels = 1;

    void init(size_t cells_, int groups_, int channels_);
    // add1: the score must be > 0 (it marks the index as touched)
    void add1(size_t idx, double v0) {
        double* b = &buf[idx];
        if (*b == 0.0) touched.push_back(idx);
        *b += v0;
    }
    // add3: any channel may be 0 (e.g. flux not tallied); `marked` tracks touched indices
    void add3(size_t idx, double v0, double v1, double v2) {
        double* b = &buf[idx * 3];
        if (!marked[idx]) { marked[idx] = 1; touched.push_back(idx); }
        b[0] += v0; b[1] += v1; b[2] += v2;
    }
    void flush();
};

struct Tally {
    // World leakage (vacuum boundaries only), split by which side of the world
    // the neutron escaped through. Replaces the old single `transmission`
    // counter -- the total leak is leak_left + leak_right + leak_bottom + leak_top
    // (= E_leak.size() in continuous mode, G_leak.size() in group mode).
    int leak_left   = 0;  // escaped through x = 0
    int leak_right  = 0;  // escaped through x = x_world
    int leak_bottom = 0;  // escaped through y = 0
    int leak_top    = 0;  // escaped through y = y_world
    double time_taken = 0.0;
    std::uint64_t seed = 0; // seed the run actually used (given, or drawn at random) -> pass it back as seed= to repeat the run exactly

    std::vector<double> E_born;  // continuous mode only -- birth energy (eV) per source particle
    std::vector<double> E_leak;  // continuous mode only -- leak energy (eV), one entry per leaked neutron (all 4 sides)

    std::vector<int> G_born;     // group mode only -- birth group index per source particle
    std::vector<int> G_leak;     // group mode only -- leak group index, one entry per leaked neutron (all 4 sides)

    std::vector<std::vector<double>> x_history;
    std::vector<std::vector<double>> y_history;
    // parallel to x_history/y_history: which generation (1-based) that
    // particle_history entry belongs to. Group mode only -- always empty
    // for continuous mode (single generation, no concept of "gen").
    std::vector<int> history_generation;

    // Group mode only (empty for continuous): one entry per generation that
    // actually ran.
    //   k_used[i]     = the k generation i+1 divided nu by (gen 1: run()'s
    //                   initial k; gen g>1: k_estimate of gen g-1)
    //   k_estimate[i] = k_used[i] * fission_bank size at the end of
    //                   generation i+1 / N_particles  (the bank was made with
    //                   nu/k_used, so this recovers the actual k)
    std::vector<double> k_used;
    std::vector<double> k_estimate;

    // Group mode only: number of INACTIVE generations of the run (run()'s
    // n_inactive). Generations 1..n_inactive are transported (they converge the
    // fission source and their k is still recorded in k_used / k_estimate above)
    // but score NOTHING else: every other field of this Tally -- region tallies
    // and their standard errors, n_histories, leakage, G_born / G_leak, (n,2n)
    // counts -- covers the active generations n_inactive+1..n_gen only.
    // Trajectories (x_history, ...) are kept for every generation.
    int n_inactive = 0;

    // Group mode only: (n,2n) over the whole run (every generation, every cell).
    //   n2n_events : number of (n,2n) reactions sampled (= number of secondary
    //                neutrons pushed into the secondary bank)
    //   n2n_rate   : track-length estimate of the same number, sum of
    //                (segment length * Sigma_n2n); agrees with n2n_events within
    //                statistics and is far less noisy
    long long n2n_events = 0;
    double n2n_rate = 0.0;

    // ------------------------------------------------------------------ //
    // Region-based tally grids: a resolution grid laid independently over the
    // WHOLE WORLD (not tied to material_matrix's grid at all). Fission and
    // absorption events are tracked in SEPARATE grids so each can be
    // visualized (heatmap) independently -- fission_tally only counts
    // fission events, absorp_tally only counts (non-fission) absorption
    // events. Continuous mode (Simulation, no fission model) only ever
    // populates absorp_tally and flux_tally; fission_tally stays all-zero
    // for it.
    // tally_nx/tally_ny = number of columns/rows; tally_dx/tally_dy = each
    // cell's width/height in world units (= x_world/tally_nx, y_world/tally_ny).
    //
    // Flat, row-major: index = iy_t * tally_nx + ix_t, where ix_t=0 is the
    // LEFTMOST column (x=0) and iy_t=0 is the BOTTOM row (y=0) -- this
    // matches the engine's own internal ix/iy convention (NOT the
    // row=0=topmost convention used by material_matrix/sources in the
    // Python API).
    // ------------------------------------------------------------------ //
    std::vector<int> fission_tally;
    std::vector<int> absorp_tally;
    // Track-length flux estimator, PER ENERGY GROUP, on the same cell grid as
    // fission_tally/absorp_tally (same tally_nx/tally_ny/tally_dx/tally_dy).
    // Every straight-line segment a neutron travels (birth-to-collision,
    // collision-to-collision, collision-to-boundary, reflection-to-collision,
    // ...) adds its length to EVERY cell that segment passes through, weighted
    // by exactly how much of the segment lies in that cell, and it is scored
    // into the grid of the group the neutron is IN while travelling that
    // segment (a neutron only changes group at a scatter, i.e. between
    // segments). E.g. a group-2 neutron crossing a cell for 2 cm adds 2.0 to
    // that cell in group 2's grid.
    //
    // Flat layout: index = g * (tally_nx*tally_ny) + iy_t * tally_nx + ix_t
    // (g = 0 is the fastest group, same numbering as G_born/G_leak), size =
    // flux_groups * tally_nx * tally_ny. Group mode: flux_groups = n_groups.
    // Continuous mode has no groups: flux_groups = 1, a single grid holding
    // the total flux. Summing over g gives the total (all-group) flux.
    std::vector<double> flux_tally;
    int flux_groups = 1;  // number of group grids stored in flux_tally (and the two rate tallies below)

    // Reaction-RATE tallies (track-length estimator of  \int Sigma_x * phi dV):
    // same layout, groups and cell grid as flux_tally, but each piece of a
    // segment scores  (length inside the cell) * Sigma_x  instead of just the
    // length, where Sigma_x is the macroscopic cross section [1/cm] of the
    // material the segment is travelling through, for the neutron's current
    // energy/group:
    //   fission_rate_tally : Sigma_f (group mode; stays all-zero in continuous
    //                        mode, which has no fission model)
    //   absorp_rate_tally  : Sigma_a = pure capture, i.e. what the engine itself
    //                        treats as non-fission absorption -- group mode:
    //                        Sigma_t - Sigma_s - Sigma_f - Sigma_n2n; continuous mode:
    //                        Sigma_t(E) - Sigma_s(E)  (clamped at >= 0)
    // A segment never spans two materials (the engine stops a neutron at every
    // material cell / circle boundary), so Sigma is constant along a segment; when
    // a neutron crosses into another material, the NEXT segment simply uses
    // that material's Sigma. Unlike fission_tally/absorp_tally (integer counts
    // of events), these score wherever a neutron merely passes through, so they
    // are far less noisy for the same N.
    std::vector<double> fission_rate_tally;
    std::vector<double> absorp_rate_tally;

    // ------------------------------------------------------------------ //
    // Standard error of every region tally, per cell (and per group).
    // With n = n_histories and x_i = score of history i in that cell:
    //   m1 = (1/n) * sum x_i          (= tally value / n, mean per history)
    //   m2 = (1/n) * sum x_i^2
    //   SE = s / sqrt(n) = sqrt( (m2 - m1^2) / (n - 1) )
    // SE is the standard error of m1, i.e. of the MEAN score per source
    // history (tally / n). Relative error = SE / m1 is unit-free and is the
    // same for the total (multiply both by n for the SE of the tally total).
    // ------------------------------------------------------------------ //
    long long n_histories = 0;
    bool se_enabled = true;  // false: skip the per-history bookkeeping (faster); all *_se are then 0

    // Which track-length tallies are scored (run()'s `tallies`, default all three).
    // A tally that is off is never scored: its vector above and its *_se are empty
    // (size 0), and it is left out of the results XML. A segment that would score
    // nothing (e.g. only fission_rate on, Sigma_f = 0 in water) skips the grid walk.
    bool score_flux = true;
    bool score_fission_rate = true;
    bool score_absorp_rate = true;
    HistoryAccum fission_acc, absorp_acc;   // 1 channel each (event counts)
    HistoryAccum track_acc;                 // 3 channels: flux, fission rate, absorption rate

    // Close the current history: fold its per-cell scores into the second
    // moments and count it. Must be called once after every source history.
    void end_history();

    // SE per cell, same flat layout as the matching tally.
    std::vector<double> fission_tally_se() const;
    std::vector<double> absorp_tally_se() const;
    std::vector<double> flux_tally_se() const;           // [g][iy][ix]
    std::vector<double> fission_rate_tally_se() const;   // [g][iy][ix]
    std::vector<double> absorp_rate_tally_se() const;    // [g][iy][ix]
    // SE of the all-group total per cell ([iy][ix]); equals group 0 when there is 1 group.
    std::vector<double> flux_tally_se_total() const;
    std::vector<double> fission_rate_tally_se_total() const;
    std::vector<double> absorp_rate_tally_se_total() const;

    int tally_nx = 0;
    int tally_ny = 0;
    double tally_dx = 0.0;
    double tally_dy = 0.0;

    // (Re)initialize all tally grids to nx x ny cells covering [0,x_world] x
    // [0,y_world], all zeroed. flux_tally gets n_groups grids (default 1). Called once per run() (after the rest of the
    // Tally is reset) so every fresh run starts from an all-zero grid.
    void init_region_tally(int nx, int ny, double x_world, double y_world, int n_groups = 1,
                           bool with_se = true, bool flux = true, bool fission_rate = true,
                           bool absorp_rate = true);

    // Increment the fission_tally / absorp_tally cell containing (x, y) by 1.
    // A point that falls (very slightly, from floating point) outside
    // [0,x_world] x [0,y_world] is clamped to the nearest edge cell instead
    // of being silently dropped.
    void add_fission_hit(double x, double y);
    void add_absorp_hit(double x, double y);

    // Track-length score of the straight segment (x0,y0)->(x1,y1) in `group`.
    // Per cell crossed (with L = length of the segment inside that cell):
    //   flux_tally          += L
    //   fission_rate_tally  += L * sigma_f
    //   absorp_rate_tally   += L * sigma_a
    // (one grid traversal scores all three). Original description:
    // Track-length flux score: add the length of the straight segment from
    // (x0,y0) to (x1,y1) to every cell of flux_tally's grid for `group` it crosses, split
    // proportionally to how much of the segment lies in each cell. A
    // zero-length segment is a no-op. Endpoints outside
    // [0,x_world] x [0,y_world] are clamped onto the grid first.
    // A group outside [0, flux_groups) is ignored.
    void add_flux_track(double x0, double y0, double x1, double y1, int group = 0,
                        double sigma_f = 0.0, double sigma_a = 0.0);
};