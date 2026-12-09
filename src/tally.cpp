#include "tally.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

void Tally::init_region_tally(int nx, int ny, double x_world, double y_world, int n_groups, bool with_se,
                              bool flux, bool fission_rate, bool absorp_rate) {
    tally_nx = nx;
    tally_ny = ny;
    tally_dx = (nx > 0) ? x_world / nx : 0.0;
    tally_dy = (ny > 0) ? y_world / ny : 0.0;
    fission_tally.assign(static_cast<size_t>(nx) * static_cast<size_t>(ny), 0);
    absorp_tally.assign(static_cast<size_t>(nx) * static_cast<size_t>(ny), 0);
    flux_groups = (n_groups > 0) ? n_groups : 1;
    const size_t n_flux = static_cast<size_t>(flux_groups) * static_cast<size_t>(nx) * static_cast<size_t>(ny);
    score_flux = flux;
    score_fission_rate = fission_rate;
    score_absorp_rate = absorp_rate;
    // a tally that is off stays empty (size 0)
    flux_tally.assign(flux ? n_flux : 0, 0.0);
    fission_rate_tally.assign(fission_rate ? n_flux : 0, 0.0);
    absorp_rate_tally.assign(absorp_rate ? n_flux : 0, 0.0);

    const size_t cells = static_cast<size_t>(nx) * static_cast<size_t>(ny);
    n_histories = 0;
    se_enabled = with_se;
    // disabled: zero-size accumulators, and every add/flush below is skipped
    const size_t acc_cells = with_se ? cells : 0;
    const bool any_track = flux || fission_rate || absorp_rate;
    fission_acc.init(acc_cells, 1, 1);
    absorp_acc.init(acc_cells, 1, 1);
    track_acc.init(any_track ? acc_cells : 0, flux_groups, 3);
}

void HistoryAccum::init(size_t cells_, int groups_, int channels_) {
    cells = cells_;
    groups = (groups_ > 0) ? groups_ : 1;
    channels = (channels_ > 0) ? channels_ : 1;
    buf.assign(cells * groups * channels, 0.0);
    sum_sq.assign(cells * groups * channels, 0.0);
    marked.assign(cells * groups, 0);
    touched.clear();
    touched.reserve(1024);
    if (groups > 1) {
        tot_buf.assign(cells * channels, 0.0);
        tot_sum_sq.assign(cells * channels, 0.0);
    } else {
        tot_buf.clear();
        tot_sum_sq.clear();
    }
    tot_touched.clear();
}

void HistoryAccum::flush() {
    const int ch = channels;
    for (size_t idx : touched) {
        marked[idx] = 0;
        double* b = &buf[idx * ch];
        double* q = &sum_sq[idx * ch];
        if (groups > 1) {
            const size_t c = idx % cells;
            double* tb = &tot_buf[c * ch];
            if (tb[0] == 0.0) tot_touched.push_back(c);
            for (int k = 0; k < ch; ++k) { q[k] += b[k] * b[k]; tb[k] += b[k]; b[k] = 0.0; }
        } else {
            for (int k = 0; k < ch; ++k) { q[k] += b[k] * b[k]; b[k] = 0.0; }
        }
    }
    touched.clear();
    for (size_t c : tot_touched) {
        double* tb = &tot_buf[c * ch];
        double* tq = &tot_sum_sq[c * ch];
        for (int k = 0; k < ch; ++k) { tq[k] += tb[k] * tb[k]; tb[k] = 0.0; }
    }
    tot_touched.clear();
}

void Tally::end_history() {
    ++n_histories;
    if (!se_enabled) return;
    fission_acc.flush();
    absorp_acc.flush();
    track_acc.flush();
}

namespace {
// SE = sqrt((m2 - m1^2) / (n - 1)), m1 = sum/n, m2 = sum_sq/n.
// sum_sq is read with a stride/offset because accumulators interleave channels.
template <typename T>
std::vector<double> se_from_moments(const std::vector<T>& sum, const std::vector<double>& sum_sq,
                                    int stride, int channel, long long n) {
    std::vector<double> se(sum.size(), 0.0);
    if (n < 2 || sum_sq.size() != sum.size() * static_cast<size_t>(stride)) return se;
    const double dn = static_cast<double>(n);
    for (size_t i = 0; i < sum.size(); ++i) {
        const double m1 = static_cast<double>(sum[i]) / dn;
        const double m2 = sum_sq[i * stride + channel] / dn;
        const double var = (m2 - m1 * m1) / (dn - 1.0);
        se[i] = var > 0.0 ? std::sqrt(var) : 0.0;
    }
    return se;
}

std::vector<double> se_total(const std::vector<double>& data, const HistoryAccum& acc, int channel, long long n) {
    if (data.empty()) return {};  // tally not scored in this run
    if (acc.groups <= 1) return se_from_moments(data, acc.sum_sq, acc.channels, channel, n);
    std::vector<double> tot(acc.cells, 0.0);
    for (int g = 0; g < acc.groups; ++g)
        for (size_t c = 0; c < acc.cells; ++c) tot[c] += data[g * acc.cells + c];
    return se_from_moments(tot, acc.tot_sum_sq, acc.channels, channel, n);
}
}  // namespace

std::vector<double> Tally::fission_tally_se() const      { return se_from_moments(fission_tally, fission_acc.sum_sq, 1, 0, n_histories); }
std::vector<double> Tally::absorp_tally_se() const       { return se_from_moments(absorp_tally, absorp_acc.sum_sq, 1, 0, n_histories); }
std::vector<double> Tally::flux_tally_se() const         { return se_from_moments(flux_tally, track_acc.sum_sq, 3, 0, n_histories); }
std::vector<double> Tally::fission_rate_tally_se() const { return se_from_moments(fission_rate_tally, track_acc.sum_sq, 3, 1, n_histories); }
std::vector<double> Tally::absorp_rate_tally_se() const  { return se_from_moments(absorp_rate_tally, track_acc.sum_sq, 3, 2, n_histories); }
std::vector<double> Tally::flux_tally_se_total() const         { return se_total(flux_tally, track_acc, 0, n_histories); }
std::vector<double> Tally::fission_rate_tally_se_total() const { return se_total(fission_rate_tally, track_acc, 1, n_histories); }
std::vector<double> Tally::absorp_rate_tally_se_total() const  { return se_total(absorp_rate_tally, track_acc, 2, n_histories); }

namespace {
size_t cell_index(double x, double y, int tally_nx, int tally_ny, double tally_dx, double tally_dy) {
    int ix_t = static_cast<int>(std::floor(x / tally_dx));
    int iy_t = static_cast<int>(std::floor(y / tally_dy));
    ix_t = std::clamp(ix_t, 0, tally_nx - 1);
    iy_t = std::clamp(iy_t, 0, tally_ny - 1);
    return static_cast<size_t>(iy_t) * tally_nx + ix_t;
}
}  // namespace

void Tally::add_fission_hit(double x, double y) {
    if (tally_nx <= 0 || tally_ny <= 0 || tally_dx <= 0.0 || tally_dy <= 0.0)
        return;
    const size_t idx = cell_index(x, y, tally_nx, tally_ny, tally_dx, tally_dy);
    fission_tally[idx]++;
    if (se_enabled) fission_acc.add1(idx, 1.0);
}

void Tally::add_absorp_hit(double x, double y) {
    if (tally_nx <= 0 || tally_ny <= 0 || tally_dx <= 0.0 || tally_dy <= 0.0)
        return;
    const size_t idx = cell_index(x, y, tally_nx, tally_ny, tally_dx, tally_dy);
    absorp_tally[idx]++;
    if (se_enabled) absorp_acc.add1(idx, 1.0);
}

void Tally::add_flux_track(double x0, double y0, double x1, double y1, int group,
                           double sigma_f, double sigma_a) {
    if (tally_nx <= 0 || tally_ny <= 0 || tally_dx <= 0.0 || tally_dy <= 0.0)
        return;
    if (group < 0 || group >= flux_groups)
        return;
    // nothing to score on this segment (selected tallies all zero here): skip the walk
    const bool do_f = score_fission_rate && sigma_f != 0.0;
    const bool do_a = score_absorp_rate && sigma_a != 0.0;
    if (!score_flux && !do_f && !do_a)
        return;
    const size_t group_offset = static_cast<size_t>(group) * static_cast<size_t>(tally_nx) * static_cast<size_t>(tally_ny);

    const double x_world = tally_dx * tally_nx;
    const double y_world = tally_dy * tally_ny;

    // clamp both endpoints onto the grid first -- a neutron sitting exactly on
    // (or, from floating point, a hair outside) the world edge must not
    // desync the traversal below
    x0 = std::clamp(x0, 0.0, x_world); y0 = std::clamp(y0, 0.0, y_world);
    x1 = std::clamp(x1, 0.0, x_world); y1 = std::clamp(y1, 0.0, y_world);

    const double dx = x1 - x0;
    const double dy = y1 - y0;
    const double length = std::sqrt(dx * dx + dy * dy);
    if (length < 1e-12) return;  // no movement -- nothing to score

    // Amanatides & Woo voxel traversal: walk the segment cell by cell in
    // parametric t in [0,1], scoring each cell's exact overlap length.
    int ix = std::clamp(static_cast<int>(std::floor(x0 / tally_dx)), 0, tally_nx - 1);
    int iy = std::clamp(static_cast<int>(std::floor(y0 / tally_dy)), 0, tally_ny - 1);

    const int step_x = (dx > 0.0) ? 1 : (dx < 0.0 ? -1 : 0);
    const int step_y = (dy > 0.0) ? 1 : (dy < 0.0 ? -1 : 0);

    // t_max_* = t at which the segment next crosses a vertical (resp.
    // horizontal) grid line; t_delta_* = t needed to cross one full cell.
    // An axis with zero movement never crosses a line -> stays at +inf.
    constexpr double kInf = std::numeric_limits<double>::infinity();
    double t_max_x = kInf, t_delta_x = kInf;
    if (step_x != 0) {
        double next_x = (ix + (step_x > 0 ? 1 : 0)) * tally_dx;
        t_max_x = (next_x - x0) / dx;
        t_delta_x = tally_dx / std::fabs(dx);
    }
    double t_max_y = kInf, t_delta_y = kInf;
    if (step_y != 0) {
        double next_y = (iy + (step_y > 0 ? 1 : 0)) * tally_dy;
        t_max_y = (next_y - y0) / dy;
        t_delta_y = tally_dy / std::fabs(dy);
    }

    double t = 0.0;
    while (t < 1.0 - 1e-12) {
        double t_next = std::min({t_max_x, t_max_y, 1.0});

        double seg_len = (t_next - t) * length;
        if (seg_len > 0.0) {
            const size_t idx = group_offset + static_cast<size_t>(iy) * tally_nx + ix;
            const double lf = do_f ? seg_len * sigma_f : 0.0;
            const double la = do_a ? seg_len * sigma_a : 0.0;
            const double lt = score_flux ? seg_len : 0.0;
            if (score_flux) flux_tally[idx] += lt;
            if (lf != 0.0) fission_rate_tally[idx] += lf;
            if (la != 0.0) absorp_rate_tally[idx]  += la;
            if (se_enabled && (lt != 0.0 || lf != 0.0 || la != 0.0)) track_acc.add3(idx, lt, lf, la);
        }

        t = t_next;
        // advance whichever axis (or both, on an exact corner hit) hit its line
        bool cross_x = (t_max_x <= t_next + 1e-12);
        bool cross_y = (t_max_y <= t_next + 1e-12);
        if (cross_x) { ix += step_x; t_max_x += t_delta_x; }
        if (cross_y) { iy += step_y; t_max_y += t_delta_y; }

        // left the grid -- a straight segment can't re-enter
        if (ix < 0 || ix >= tally_nx || iy < 0 || iy >= tally_ny) break;
    }
}
