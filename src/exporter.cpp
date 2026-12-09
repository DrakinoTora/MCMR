#include "exporter.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

void export_to_xml(const Tally& tally, const std::string& filename) {
    std::ofstream f(filename);
    f << "<?xml version=\"1.0\"?>\n";
    f << "<mcmr_results>\n";
    f << "  <summary>\n";
    f << "    <leakage>\n";
    f << "      <left>"   << tally.leak_left   << "</left>\n";
    f << "      <right>"  << tally.leak_right  << "</right>\n";
    f << "      <bottom>" << tally.leak_bottom << "</bottom>\n";
    f << "      <top>"    << tally.leak_top    << "</top>\n";
    f << "    </leakage>\n";
    f << "    <seed>" << tally.seed << "</seed>\n";
    f << "    <n_histories>" << tally.n_histories << "</n_histories>\n";
    f << "    <n_inactive>" << tally.n_inactive << "</n_inactive>\n";
    f << "    <n2n_events>" << tally.n2n_events << "</n2n_events>\n";
    f << "    <n2n_rate>" << tally.n2n_rate << "</n2n_rate>\n";
    f << "    <std_error>" << (tally.se_enabled ? "true" : "false") << "</std_error>\n";
    {
        // track-length tallies scored in this run (comma-separated; empty = none)
        std::string names;
        auto add = [&](bool on, const char* name) { if (on) names += (names.empty() ? "" : ",") + std::string(name); };
        add(tally.score_flux, "flux");
        add(tally.score_fission_rate, "fission_rate");
        add(tally.score_absorp_rate, "absorp_rate");
        f << "    <tallies>" << names << "</tallies>\n";
    }
    f << "    <time_taken_seconds>" << tally.time_taken << "</time_taken_seconds>\n";
    f << "  </summary>\n";

    // Region-based tally grid: independent resolution grid over the whole world.
    // Every fission/absorption event added 1 point to the cell it occurred in.
    // One <row> per iy_t (index="0" = bottom row, y=0..dy), each a comma-separated
    // list of tally_nx ints (leftmost value = ix_t=0, x=0..dx).
    f << "  <fission_tally nx=\"" << tally.tally_nx << "\" ny=\"" << tally.tally_ny
      << "\" dx=\"" << tally.tally_dx << "\" dy=\"" << tally.tally_dy << "\">\n";
    for (int iy_t = 0; iy_t < tally.tally_ny; ++iy_t) {
        f << "    <row index=\"" << iy_t << "\">";
        for (int ix_t = 0; ix_t < tally.tally_nx; ++ix_t) {
            f << tally.fission_tally[static_cast<size_t>(iy_t) * tally.tally_nx + ix_t];
            if (ix_t + 1 != tally.tally_nx) f << ",";
        }
        f << "</row>\n";
    }
    f << "  </fission_tally>\n";

    f << "  <absorp_tally nx=\"" << tally.tally_nx << "\" ny=\"" << tally.tally_ny
      << "\" dx=\"" << tally.tally_dx << "\" dy=\"" << tally.tally_dy << "\">\n";
    for (int iy_t = 0; iy_t < tally.tally_ny; ++iy_t) {
        f << "    <row index=\"" << iy_t << "\">";
        for (int ix_t = 0; ix_t < tally.tally_nx; ++ix_t) {
            f << tally.absorp_tally[static_cast<size_t>(iy_t) * tally.tally_nx + ix_t];
            if (ix_t + 1 != tally.tally_nx) f << ",";
        }
        f << "</row>\n";
    }
    f << "  </absorp_tally>\n";

    // Track-length tallies, one block PER GROUP (group="0" = fastest, same
    // numbering as G_born/G_leak): same grid/shape as the tallies above but
    // doubles. Continuous mode has no groups -> a single block, group="0".
    //   <flux_tally>         : total path length (world units) in each cell
    //   <fission_rate_tally> : path length * Sigma_f of the material crossed
    //   <absorp_rate_tally>  : path length * Sigma_a of the material crossed
    f << std::setprecision(10);
    const size_t cells_per_group = static_cast<size_t>(tally.tally_nx) * static_cast<size_t>(tally.tally_ny);
    auto write_group_grids = [&](const char* tag, const std::vector<double>& data) {
        if (data.empty()) return;  // tally not scored in this run
        for (int g = 0; g < tally.flux_groups; ++g) {
            f << "  <" << tag << " group=\"" << g << "\" nx=\"" << tally.tally_nx << "\" ny=\"" << tally.tally_ny
              << "\" dx=\"" << tally.tally_dx << "\" dy=\"" << tally.tally_dy << "\">\n";
            for (int iy_t = 0; iy_t < tally.tally_ny; ++iy_t) {
                f << "    <row index=\"" << iy_t << "\">";
                for (int ix_t = 0; ix_t < tally.tally_nx; ++ix_t) {
                    f << data[g * cells_per_group + static_cast<size_t>(iy_t) * tally.tally_nx + ix_t];
                    if (ix_t + 1 != tally.tally_nx) f << ",";
                }
                f << "</row>\n";
            }
            f << "  </" << tag << ">\n";
        }
    };
    write_group_grids("flux_tally", tally.flux_tally);
    write_group_grids("fission_rate_tally", tally.fission_rate_tally);
    write_group_grids("absorp_rate_tally", tally.absorp_rate_tally);

    // Standard error per cell: SE = sqrt((m2 - m1^2)/(n-1)) of the MEAN score
    // per source history (m1 = tally/n, n = <n_histories>). Same grids as the
    // tallies above. Per-group tallies also get a group="all" block = SE of the
    // all-group total (only when there is more than one group).
    auto write_grid = [&](const std::string& open_tag, const std::string& tag,
                          const std::vector<double>& data, size_t offset) {
        f << "  <" << open_tag << " nx=\"" << tally.tally_nx << "\" ny=\"" << tally.tally_ny
          << "\" dx=\"" << tally.tally_dx << "\" dy=\"" << tally.tally_dy << "\">\n";
        for (int iy_t = 0; iy_t < tally.tally_ny; ++iy_t) {
            f << "    <row index=\"" << iy_t << "\">";
            for (int ix_t = 0; ix_t < tally.tally_nx; ++ix_t) {
                f << data[offset + static_cast<size_t>(iy_t) * tally.tally_nx + ix_t];
                if (ix_t + 1 != tally.tally_nx) f << ",";
            }
            f << "</row>\n";
        }
        f << "  </" << tag << ">\n";
    };
    write_grid("fission_tally_se", "fission_tally_se", tally.fission_tally_se(), 0);
    write_grid("absorp_tally_se", "absorp_tally_se", tally.absorp_tally_se(), 0);
    auto write_group_se = [&](const std::string& tag, const std::vector<double>& per_group,
                              const std::vector<double>& total) {
        if (per_group.empty()) return;  // tally not scored in this run
        for (int g = 0; g < tally.flux_groups; ++g)
            write_grid(tag + " group=\"" + std::to_string(g) + "\"", tag, per_group, g * cells_per_group);
        if (tally.flux_groups > 1)
            write_grid(tag + " group=\"all\"", tag, total, 0);
    };
    write_group_se("flux_tally_se", tally.flux_tally_se(), tally.flux_tally_se_total());
    write_group_se("fission_rate_tally_se", tally.fission_rate_tally_se(), tally.fission_rate_tally_se_total());
    write_group_se("absorp_rate_tally_se", tally.absorp_rate_tally_se(), tally.absorp_rate_tally_se_total());
    
    f << "  <energy_born>\n    ";
    for (size_t i = 0; i < tally.E_born.size(); ++i) {
        f << tally.E_born[i] << (i + 1 == tally.E_born.size() ? "" : ",");
    }
    f << "\n  </energy_born>\n";

    f << "  <energy_leak>\n    ";
    for (size_t i = 0; i < tally.E_leak.size(); ++i) {
        f << tally.E_leak[i] << (i + 1 == tally.E_leak.size() ? "" : ",");
    }
    f << "\n  </energy_leak>\n";

    f << "  <group_born>\n    ";
    for (size_t i = 0; i < tally.G_born.size(); ++i) {
        f << tally.G_born[i] << (i + 1 == tally.G_born.size() ? "" : ",");
    }
    f << "\n  </group_born>\n";

    f << "  <group_leak>\n    ";
    for (size_t i = 0; i < tally.G_leak.size(); ++i) {
        f << tally.G_leak[i] << (i + 1 == tally.G_leak.size() ? "" : ",");
    }
    f << "\n  </group_leak>\n";

    // per-generation k (group mode only; empty block for continuous)
    f << "  <k_generations>\n";
    for (size_t i = 0; i < tally.k_used.size(); ++i) {
        f << "    <generation id=\"" << (i + 1) << "\" k_used=\"" << tally.k_used[i]
          << "\" k_estimate=\"" << tally.k_estimate[i] << "\"/>\n";
    }
    f << "  </k_generations>\n";

    f << "  <trajectories>\n";
    for (size_t i = 0; i < tally.x_history.size(); ++i) {
        int gen_tag = (i < tally.history_generation.size()) ? tally.history_generation[i] : 1;
        f << "    <particle_history id=\"" << i << "\" generation=\"" << gen_tag << "\">\n";
        f << "      <x>";
        for (size_t j = 0; j < tally.x_history[i].size(); ++j) {
            f << tally.x_history[i][j] << (j + 1 == tally.x_history[i].size() ? "" : ",");
        }
        f << "</x>\n      <y>";
        for (size_t j = 0; j < tally.y_history[i].size(); ++j) {
            f << tally.y_history[i][j] << (j + 1 == tally.y_history[i].size() ? "" : ",");
        }
        f << "</y>\n    </particle_history>\n";
    }
    f << "  </trajectories>\n";
    f << "</mcmr_results>\n";
    f.close();
}