#include "core/io.h"
#include "core/problem.h"
#include "core/solution.h"
#include "model/model.h"

#include <algorithm>
#include <cstddef>
#include <memory>
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>
#include <stdexcept>
#include <string_view>

namespace nb = nanobind;
using namespace nb::literals;

// Helper: wrap a const std::vector<T>& as a read-only numpy view (no copy).
// The parent python object must stay alive (use rv_policy::reference_internal).
template <typename T>
static nb::ndarray<nb::numpy, const T, nb::shape<-1>> vec_view_numpy(const std::vector<T>& v,
                                                                     nb::handle parent) {
    return nb::ndarray<nb::numpy, const T, nb::shape<-1>>(const_cast<T*>(v.data()), {v.size()},
                                                          parent);
}

// Helper: text that may come from a file as a str, its bytes that are not UTF-8
// escaped as \xNN; nanobind would raise UnicodeDecodeError.
static nb::str to_str(std::string_view text) {
    PyObject* decoded =
        PyUnicode_DecodeUTF8(text.data(), static_cast<Py_ssize_t>(text.size()), "backslashreplace");
    if (decoded == nullptr) {
        throw nb::python_error();
    }
    return nb::steal<nb::str>(decoded);
}

// Helper: raise RuntimeError with a message that may quote such text.
[[noreturn]] static void raise_runtime_error(const char* what) {
    PyErr_SetObject(PyExc_RuntimeError, to_str(what).ptr());
    throw nb::python_error();
}

NB_MODULE(_cptp, m) {
    m.doc() = "CPTP Branch-and-Cut Solver";

    // --- Status enum ---
    nb::enum_<cptp::SolveResult::Status>(m, "Status")
        .value("Optimal", cptp::SolveResult::Status::Optimal)
        .value("Feasible", cptp::SolveResult::Status::Feasible)
        .value("Infeasible", cptp::SolveResult::Status::Infeasible)
        .value("Unbounded", cptp::SolveResult::Status::Unbounded)
        .value("TimeLimit", cptp::SolveResult::Status::TimeLimit)
        .value("Error", cptp::SolveResult::Status::Error);

    // --- SeparatorStats ---
    nb::class_<cptp::SeparatorStats>(m, "SeparatorStats")
        .def_ro("cuts_added", &cptp::SeparatorStats::cuts_added)
        .def_ro("rounds_called", &cptp::SeparatorStats::rounds_called)
        .def_ro("time_seconds", &cptp::SeparatorStats::time_seconds);

    // --- SolveResult ---
    // tour and tour_arcs are returned as numpy arrays (zero-copy move from C++
    // vector).
    nb::class_<cptp::SolveResult>(m, "SolveResult")
        .def_ro("status", &cptp::SolveResult::status)
        .def_ro("objective", &cptp::SolveResult::objective)
        .def_ro("bound", &cptp::SolveResult::bound)
        .def_ro("gap", &cptp::SolveResult::gap)
        .def_ro("time_seconds", &cptp::SolveResult::time_seconds)
        .def_ro("nodes", &cptp::SolveResult::nodes)
        .def_prop_ro("tour",
                     [](cptp::SolveResult& self) {
                         return vec_view_numpy<int32_t>(self.tour, nb::find(self));
                     })
        .def_prop_ro("tour_arcs",
                     [](cptp::SolveResult& self) {
                         return vec_view_numpy<int32_t>(self.tour_arcs, nb::find(self));
                     })
        .def_ro("total_cuts", &cptp::SolveResult::total_cuts)
        .def_ro("separation_rounds", &cptp::SolveResult::separation_rounds)
        .def_ro("separator_stats", &cptp::SolveResult::separator_stats)
        .def("is_optimal", &cptp::SolveResult::is_optimal)
        .def("has_solution", &cptp::SolveResult::has_solution);

    // --- Problem ---
    // Vector accessors return numpy views (zero-copy, backed by the Problem
    // object).
    nb::class_<cptp::Problem>(m, "Problem")
        .def(nb::init<>())
        .def_prop_rw(
            "name", [](const cptp::Problem& self) { return to_str(self.name); },
            [](cptp::Problem& self, const std::string& name) { self.name = name; })
        .def_prop_ro("num_nodes", &cptp::Problem::num_nodes)
        .def_prop_ro("num_edges", &cptp::Problem::num_edges)
        .def_prop_ro("source", &cptp::Problem::source)
        .def_prop_ro("target", &cptp::Problem::target)
        .def_prop_ro("capacity", nb::overload_cast<>(&cptp::Problem::capacity, nb::const_),
                     "Capacity of row 0 (the only row when num_capacities == 1)")
        .def_prop_ro("num_capacities", &cptp::Problem::num_capacities,
                     "Number of capacity rows m; a solution satisfies all of them")
        .def_prop_ro(
            "capacities",
            [](cptp::Problem& self) {
                return vec_view_numpy<double>(self.capacities(), nb::find(self));
            },
            "(m,) capacities Q_k, a read-only view")
        .def_prop_ro("is_tour", &cptp::Problem::is_tour)
        .def_prop_ro("edge_costs",
                     [](cptp::Problem& self) {
                         return vec_view_numpy<double>(self.edge_costs(), nb::find(self));
                     })
        .def_prop_ro("profits",
                     [](cptp::Problem& self) {
                         return vec_view_numpy<double>(self.profits(), nb::find(self));
                     })
        .def_prop_ro(
            "demands",
            [](cptp::Problem& self) {
                return vec_view_numpy<double>(self.demands(), nb::find(self));
            },
            "(n,) demands of row 0, a read-only view")
        .def_prop_ro(
            "demand_rows",
            [](const cptp::Problem& self) {
                // A copy the returned array owns: the rows are separate vectors.
                const auto rows = static_cast<size_t>(self.num_capacities());
                const auto n = static_cast<size_t>(self.num_nodes());
                auto data = std::make_unique<std::vector<double>>(rows * n);
                for (size_t k = 0; k < rows; ++k) {
                    const auto& row = self.demands(static_cast<int32_t>(k));
                    std::ranges::copy(row, data->begin() + static_cast<std::ptrdiff_t>(k * n));
                }
                auto* raw = data.release();
                nb::capsule owner(
                    raw, [](void* p) noexcept { delete static_cast<std::vector<double>*>(p); });
                return nb::ndarray<nb::numpy, double, nb::shape<-1, -1>>(raw->data(), {rows, n},
                                                                         std::move(owner));
            },
            // The array owns its copy, so not def_prop_ro's default reference_internal.
            nb::rv_policy::move, "(m, n) demands d^k_i of every row, a copy")
        .def(
            "graph_edges",
            [](const cptp::Problem& self) {
                const auto& g = self.graph();
                auto m = static_cast<size_t>(self.num_edges());
                auto data = std::make_unique<std::vector<int32_t>>(m * 2);
                size_t idx = 0;
                for (auto e : g.edges()) {
                    (*data)[idx++] = g.edge_source(e);
                    (*data)[idx++] = g.edge_target(e);
                }
                auto* raw = data.release();
                nb::capsule owner(
                    raw, [](void* p) noexcept { delete static_cast<std::vector<int32_t>*>(p); });
                return nb::ndarray<nb::numpy, int32_t, nb::shape<-1, 2>>(raw->data(), {m, 2},
                                                                         std::move(owner));
            },
            "Return a (num_edges, 2) numpy array of (tail, head) pairs")
        .def(
            "__init__",
            [](cptp::Problem* self, int32_t num_nodes,
               const nb::ndarray<int32_t, nb::shape<-1, 2>>& edges,
               // c_contig: the 1-D arrays are read as data()..data()+n, so a
               // strided view (e.g. D[:, k]) is converted to a dense copy first.
               const nb::ndarray<double, nb::shape<-1>, nb::c_contig>& edge_costs,
               const nb::ndarray<double, nb::shape<-1>, nb::c_contig>& profits,
               const nb::ndarray<double, nb::shape<-1>, nb::c_contig>& demands, double capacity,
               int32_t source, int32_t target, const std::string& name) {
                new (self) cptp::Problem();
                auto e_view = edges.view();
                auto m = static_cast<int32_t>(edges.shape(0));
                std::vector<cptp::Edge> edge_vec(m);
                for (int32_t i = 0; i < m; ++i) {
                    edge_vec[i] = {e_view(i, 0), e_view(i, 1)};
                }
                auto ec_view = edge_costs.view();
                auto p_view = profits.view();
                auto d_view = demands.view();
                self->build(num_nodes, edge_vec, {ec_view.data(), edge_costs.shape(0)},
                            {p_view.data(), profits.shape(0)}, {d_view.data(), demands.shape(0)},
                            capacity, source, target);
                self->name = name;
            },
            "num_nodes"_a, "edges"_a, "edge_costs"_a, "profits"_a, "demands"_a, "capacity"_a,
            "source"_a = 0, "target"_a = 0, "name"_a = "",
            "Build with one capacity row: demands is (n,), capacity is a number")
        .def(
            "__init__",
            [](cptp::Problem* self, int32_t num_nodes,
               const nb::ndarray<int32_t, nb::shape<-1, 2>>& edges,
               // c_contig: the 1-D arrays are copied as data()..data()+n, so a
               // strided view (e.g. caps[::2]) is converted to a dense copy first.
               const nb::ndarray<double, nb::shape<-1>, nb::c_contig>& edge_costs,
               const nb::ndarray<double, nb::shape<-1>, nb::c_contig>& profits,
               const nb::ndarray<double, nb::shape<-1, -1>>& demands,
               const nb::ndarray<double, nb::shape<-1>, nb::c_contig>& capacities, int32_t source,
               int32_t target, const std::string& name) {
                new (self) cptp::Problem();
                auto e_view = edges.view();
                auto m = static_cast<int32_t>(edges.shape(0));
                std::vector<cptp::Edge> edge_vec(m);
                for (int32_t i = 0; i < m; ++i) {
                    edge_vec[i] = {e_view(i, 0), e_view(i, 1)};
                }
                auto ec_view = edge_costs.view();
                auto p_view = profits.view();
                auto d_view = demands.view();
                auto c_view = capacities.view();
                std::vector<std::vector<double>> rows(demands.shape(0));
                for (size_t k = 0; k < rows.size(); ++k) {
                    rows[k].resize(demands.shape(1));
                    for (size_t i = 0; i < rows[k].size(); ++i) {
                        rows[k][i] = d_view(k, i);
                    }
                }
                self->build(
                    num_nodes, edge_vec,
                    std::vector<double>(ec_view.data(), ec_view.data() + edge_costs.shape(0)),
                    std::vector<double>(p_view.data(), p_view.data() + profits.shape(0)),
                    std::move(rows),
                    std::vector<double>(c_view.data(), c_view.data() + capacities.shape(0)), source,
                    target);
                self->name = name;
            },
            "num_nodes"_a, "edges"_a, "edge_costs"_a, "profits"_a, "demands"_a, "capacities"_a,
            "source"_a = 0, "target"_a = 0, "name"_a = "",
            "Build with m capacity rows: demands is (m, n), capacities is (m,)");

    // --- Model ---
    // Input arrays are read directly from numpy (zero-copy read via span).
    nb::class_<cptp::Model>(m, "Model")
        .def(nb::init<>())
        .def("set_problem", &cptp::Model::set_problem, "problem"_a)
        .def("problem", &cptp::Model::problem, nb::rv_policy::reference_internal)
        .def(
            "set_graph",
            [](cptp::Model& self, int32_t n, const nb::ndarray<int32_t, nb::shape<-1, 2>>& edges,
               const nb::ndarray<double, nb::shape<-1>, nb::c_contig>& costs) {
                auto e_view = edges.view();
                auto c_view = costs.view();
                auto num_edges = static_cast<int32_t>(edges.shape(0));

                std::vector<cptp::Edge> edge_vec(num_edges);
                for (int32_t i = 0; i < num_edges; ++i) {
                    edge_vec[i] = {e_view(i, 0), e_view(i, 1)};
                }

                self.set_graph(n, edge_vec, {c_view.data(), static_cast<size_t>(num_edges)});
            },
            "num_nodes"_a, "edges"_a, "edge_costs"_a)
        .def("set_source", &cptp::Model::set_source)
        .def("set_target", &cptp::Model::set_target)
        .def("set_depot", &cptp::Model::set_depot)
        .def(
            "set_profits",
            [](cptp::Model& self, const nb::ndarray<double, nb::shape<-1>, nb::c_contig>& profits) {
                auto view = profits.view();
                self.set_profits({view.data(), profits.shape(0)});
            },
            "profits"_a)
        .def(
            "add_capacity_resource",
            [](cptp::Model& self, const nb::ndarray<double, nb::shape<-1>, nb::c_contig>& demands,
               double limit) {
                auto view = demands.view();
                self.add_capacity_resource({view.data(), demands.shape(0)}, limit);
            },
            "demands"_a, "limit"_a,
            "Add a capacity row sum_i demands[i] * y_i <= limit; every row added is enforced")
        .def(
            "solve",
            [](cptp::Model& self, const cptp::SolverOptions& options) {
                return self.solve(options);
            },
            "options"_a = cptp::SolverOptions{},
            "Solve with (key, value) options: the solver's own (cptp-solve --help lists them,\n"
            "among them the multi-capacity capacity_cut_rows, capacity_cut_surrogate,\n"
            "labeling_rows, labeling_join and labeling_2cycle), the rest passed to HiGHS");

    m.attr("has_highs") = true;

    // IO functions (always available)
    m.def(
        "load",
        [](const std::string& path) {
            try {
                return cptp::io::load(path);
            } catch (const std::runtime_error& e) {
                raise_runtime_error(e.what());
            }
        },
        "path"_a,
        "Load a CPTP instance from file (auto-detect format), with all its capacity rows");
}
