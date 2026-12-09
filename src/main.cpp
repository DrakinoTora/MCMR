#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include "simulation.hpp"
#include "simulation_mg.hpp"
#include "material.hpp"

namespace py = pybind11;

PYBIND11_MODULE(_mcmr_cpp, m) {
    // Single source of truth for material name resolution: the SAME alias
    // table (via get_material_info) that Simulation/SimulationMG use
    // internally to build the geometry. Exposed so Python-side code (group
    // materials, validation) can normalize names to the exact canonical
    // spelling the C++ engines key their per-material data on, instead of
    // duplicating -- and risking drifting from -- the alias table.
    m.def("canonical_material_name", [](const std::string& name) {
        return get_material_info(name).symbol;
    }, py::arg("name"),
       "Resolve a material name/alias (e.g. 'fe', 'besi', 'iron') to its "
       "canonical symbol ('Fe'). Raises ValueError if the name is unknown.");

    py::class_<Tally>(m, "Tally")
        .def_readonly("leak_left", &Tally::leak_left)
        .def_property_readonly("tallies", [](const Tally& t) {
            // track-length tallies scored in this run (see World.run(tallies=...))
            std::vector<std::string> names;
            if (t.score_flux) names.push_back("flux");
            if (t.score_fission_rate) names.push_back("fission_rate");
            if (t.score_absorp_rate) names.push_back("absorp_rate");
            return names;
        })
        .def_readonly("leak_right", &Tally::leak_right)
        .def_readonly("leak_bottom", &Tally::leak_bottom)
        .def_readonly("leak_top", &Tally::leak_top)
        .def_readonly("time_taken", &Tally::time_taken)
        .def_readonly("E_born", &Tally::E_born)
        .def_readonly("E_leak", &Tally::E_leak)
        .def_readonly("G_born", &Tally::G_born)
        .def_readonly("G_leak", &Tally::G_leak)
        .def_readonly("x_history", &Tally::x_history)
        .def_readonly("y_history", &Tally::y_history)
        .def_readonly("history_generation", &Tally::history_generation)
        .def_readonly("k_used", &Tally::k_used)
        .def_readonly("k_estimate", &Tally::k_estimate)
        .def_readonly("n_inactive", &Tally::n_inactive)
        .def_readonly("n2n_events", &Tally::n2n_events)
        .def_readonly("n2n_rate", &Tally::n2n_rate)
        // Region-based tally grid (replaces the old absorp_by_material /
        // fission_by_material per-material counters): a resolution grid laid
        // independently over the whole world -- every fission/absorption event
        // adds 1 point to the cell it occurred in. region_tally is flat,
        // row-major (index = iy_t*tally_nx + ix_t, iy_t=0 = bottom row/y=0,
        // ix_t=0 = leftmost col/x=0); reshape client-side using tally_nx/tally_ny.
        .def_readonly("fission_tally", &Tally::fission_tally)
        .def_readonly("absorp_tally", &Tally::absorp_tally)
        .def_readonly("seed", &Tally::seed)
        .def_readonly("flux_tally", &Tally::flux_tally)
        .def_readonly("flux_groups", &Tally::flux_groups)
        .def_readonly("fission_rate_tally", &Tally::fission_rate_tally)
        .def_readonly("absorp_rate_tally", &Tally::absorp_rate_tally)
        // standard error per cell, SE = sqrt((m2 - m1^2)/(n-1)) of the mean score
        // per history (m1 = tally / n_histories); same flat layout as the tally
        .def_readonly("n_histories", &Tally::n_histories)
        .def_readonly("se_enabled", &Tally::se_enabled)
        .def_property_readonly("fission_tally_se", &Tally::fission_tally_se)
        .def_property_readonly("absorp_tally_se", &Tally::absorp_tally_se)
        .def_property_readonly("flux_tally_se", &Tally::flux_tally_se)
        .def_property_readonly("fission_rate_tally_se", &Tally::fission_rate_tally_se)
        .def_property_readonly("absorp_rate_tally_se", &Tally::absorp_rate_tally_se)
        .def_property_readonly("flux_tally_se_total", &Tally::flux_tally_se_total)
        .def_property_readonly("fission_rate_tally_se_total", &Tally::fission_rate_tally_se_total)
        .def_property_readonly("absorp_rate_tally_se_total", &Tally::absorp_rate_tally_se_total)
        .def_readonly("tally_nx", &Tally::tally_nx)
        .def_readonly("tally_ny", &Tally::tally_ny)
        .def_readonly("tally_dx", &Tally::tally_dx)
        .def_readonly("tally_dy", &Tally::tally_dy);

    py::class_<Simulation>(m, "Simulation")
        .def(py::init<int, double, double,
                    const std::vector<double>&,
                    const std::vector<double>&,
                    const std::vector<std::vector<std::string>>&,
                    const std::vector<std::vector<double>>&,
                    const std::vector<double>&,
                    const std::vector<double>&,
                    const std::vector<double>&,
                    const std::vector<std::string>&,
                    const std::vector<double>&,
                    int,
                    int,
                    int,
                    const std::string&,
                    const std::string&,
                    const std::string&,
                    const std::string&>(),
            py::arg("N"),
            py::arg("x_world"), py::arg("y_world"),
            py::arg("x_grid"), py::arg("y_grid"),
            py::arg("material_matrix"),
            py::arg("sources"),
            py::arg("circle_cx") = std::vector<double>{},
            py::arg("circle_cy") = std::vector<double>{},
            py::arg("circle_r") = std::vector<double>{},
            py::arg("circle_material") = std::vector<std::string>{},
            py::arg("circle_source") = std::vector<double>{},
            py::arg("max_history_save") = 50,
            py::arg("tally_res_x") = 0,
            py::arg("tally_res_y") = 0,
            py::arg("bc_top") = "vacuum",
            py::arg("bc_bot") = "vacuum",
            py::arg("bc_left") = "vacuum",
            py::arg("bc_right") = "vacuum")
        .def("set_cross_sections", &Simulation::set_cross_sections)
        .def("set_std_error", &Simulation::set_std_error, py::arg("on"))
        .def("set_tallies", &Simulation::set_tallies, py::arg("flux"), py::arg("fission_rate"),
             py::arg("absorp_rate"))
        .def("run", &Simulation::run, py::arg("seed") = py::none())
        .def("export_xml", &Simulation::export_xml, py::arg("filename") = "mcmr_results.xml")
        .def("get_tally", &Simulation::get_tally);

    py::class_<SimulationMG>(m, "SimulationMG")
        .def(py::init<int, double, double,
                    const std::vector<double>&,
                    const std::vector<double>&,
                    const std::vector<std::vector<std::string>>&,
                    const std::vector<std::vector<double>>&,
                    const std::vector<double>&,
                    const std::vector<double>&,
                    const std::vector<double>&,
                    const std::vector<std::string>&,
                    const std::vector<double>&,
                    int,
                    int,
                    int,
                    const std::string&,
                    const std::string&,
                    const std::string&,
                    const std::string&,
                    const std::vector<std::string>&>(),
            py::arg("N"),
            py::arg("x_world"), py::arg("y_world"),
            py::arg("x_grid"), py::arg("y_grid"),
            py::arg("material_matrix"),
            py::arg("sources"),
            py::arg("circle_cx") = std::vector<double>{},
            py::arg("circle_cy") = std::vector<double>{},
            py::arg("circle_r") = std::vector<double>{},
            py::arg("circle_material") = std::vector<std::string>{},
            py::arg("circle_source") = std::vector<double>{},
            py::arg("max_history_save") = 10,
            py::arg("tally_res_x") = 0,
            py::arg("tally_res_y") = 0,
            py::arg("bc_top") = "vacuum",
            py::arg("bc_bot") = "vacuum",
            py::arg("bc_left") = "vacuum",
            py::arg("bc_right") = "vacuum",
            py::arg("custom_materials") = std::vector<std::string>{})
        .def("set_group_data", &SimulationMG::set_group_data,
            py::arg("n_groups"), py::arg("sigma_t"), py::arg("sigma_s"),
            py::arg("sigma_f"), py::arg("nu"),
            py::arg("chi_fission") = std::map<std::string, std::vector<double>>{},
            py::arg("chi_scatter") = std::map<std::string, std::vector<std::vector<double>>>{},
            py::arg("sigma_n2n") = std::map<std::string, std::vector<double>>{},
            py::arg("chi_n2n") = std::map<std::string, std::vector<std::vector<double>>>{})
        .def("add_mixture", &SimulationMG::add_mixture,
            py::arg("name"), py::arg("component_names"),
            py::arg("sigma_t"), py::arg("sigma_s"), py::arg("sigma_f"), py::arg("nu"),
            py::arg("chi_fission"), py::arg("chi_scatter"),
            py::arg("sigma_n2n") = std::vector<std::vector<double>>{},
            py::arg("chi_n2n") = std::vector<std::vector<std::vector<double>>>{})
        .def("set_std_error", &SimulationMG::set_std_error, py::arg("on"))
        .def("set_tallies", &SimulationMG::set_tallies, py::arg("flux"), py::arg("fission_rate"),
             py::arg("absorp_rate"))
        .def("run", &SimulationMG::run, py::arg("n_gen") = 1, py::arg("k") = 1.0, py::arg("seed") = py::none(),
             py::arg("n_inactive") = 0)
        .def("export_xml", &SimulationMG::export_xml, py::arg("filename") = "mcmr_results_mg.xml")
        .def("get_tally", &SimulationMG::get_tally);
}