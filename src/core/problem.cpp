#include "core/problem.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace cptp {

void Problem::build(int32_t num_nodes, std::span<const Edge> edges,
                    std::span<const double> edge_costs, std::span<const double> profits,
                    std::span<const double> demands, double capacity, int32_t source,
                    int32_t target) {
    std::vector<std::vector<double>> rows;
    rows.emplace_back(demands.begin(), demands.end());
    build(num_nodes, edges, std::vector<double>(edge_costs.begin(), edge_costs.end()),
          std::vector<double>(profits.begin(), profits.end()), std::move(rows), {capacity}, source,
          target);
}

void Problem::build(int32_t num_nodes, std::span<const Edge> edges, std::vector<double> edge_costs,
                    std::vector<double> profits, std::vector<double> demands, double capacity,
                    int32_t source, int32_t target) {
    std::vector<std::vector<double>> rows;
    rows.push_back(std::move(demands));
    build(num_nodes, edges, std::move(edge_costs), std::move(profits), std::move(rows), {capacity},
          source, target);
}

void Problem::build(int32_t num_nodes, std::span<const Edge> edges, std::vector<double> edge_costs,
                    std::vector<double> profits, std::vector<std::vector<double>> demand_rows,
                    std::vector<double> capacities, int32_t source, int32_t target,
                    std::vector<EdgeResourceRow> edge_rows) {
    if (profits.size() != static_cast<size_t>(num_nodes)) {
        throw std::invalid_argument("profits size must equal num_nodes");
    }
    // demand(k, v), profit(v) and the y columns are indexed by source/target.
    if (source < 0 || source >= num_nodes || target < 0 || target >= num_nodes) {
        throw std::invalid_argument("source and target must be in [0, num_nodes)");
    }
    if (demand_rows.empty()) {
        throw std::invalid_argument("at least one demand row is required");
    }
    if (capacities.size() != demand_rows.size()) {
        throw std::invalid_argument("one capacity per demand row is required");
    }
    for (double q : capacities) {
        if (!(q >= 0.0)) {  // also rejects NaN
            throw std::invalid_argument("capacities must be non-negative");
        }
    }
    for (const auto& row : demand_rows) {
        if (row.size() != static_cast<size_t>(num_nodes)) {
            throw std::invalid_argument("demands size must equal num_nodes");
        }
        // The labeling bounds (preprocess/edge_elimination.h) terminate only
        // because demand never falls along a path.
        for (double d : row) {
            if (!(d >= 0.0)) {  // also rejects NaN
                throw std::invalid_argument("demands must be non-negative");
            }
        }
    }
    if (edge_costs.size() != edges.size()) {
        throw std::invalid_argument("edge_costs size must equal edges size");
    }
    // Finite too: HiGHS refuses a row with an infinite coefficient (#242).
    const auto finite_non_negative = [](const std::vector<double>& values) {
        return std::ranges::all_of(values, [](double v) { return v >= 0.0 && std::isfinite(v); });
    };
    for (auto& row : edge_rows) {
        if (row.edge_amounts.size() != edges.size()) {
            throw std::invalid_argument("edge row edge_amounts size must equal edges size");
        }
        if (row.node_amounts.empty()) {
            row.node_amounts.assign(static_cast<size_t>(num_nodes), 0.0);
        }
        if (row.node_amounts.size() != static_cast<size_t>(num_nodes)) {
            throw std::invalid_argument("edge row node_amounts size must equal num_nodes");
        }
        if (!finite_non_negative(row.edge_amounts) || !finite_non_negative(row.node_amounts)) {
            throw std::invalid_argument("edge row amounts must be finite and non-negative");
        }
        if (!(row.limit >= 0.0)) {  // also rejects NaN
            throw std::invalid_argument("edge row limits must be non-negative");
        }
    }

    std::vector<static_graph::Edge> graph_edges(edges.size());
    for (size_t i = 0; i < edges.size(); ++i) {
        int32_t u = edges[i].tail;
        int32_t v = edges[i].head;
        // static_graph indexes its degree array by both endpoints.
        if (u < 0 || u >= num_nodes || v < 0 || v >= num_nodes) {
            throw std::invalid_argument("edge endpoints must be in [0, num_nodes)");
        }
        if (u > v) {
            std::swap(u, v);
        }
        if (u == v) {
            throw std::invalid_argument("self-loop edge not allowed");
        }
        graph_edges[i] = {u, v};
    }

    num_nodes_ = num_nodes;
    source_ = source;
    target_ = target;
    capacities_ = std::move(capacities);
    graph_ = static_graph(num_nodes, graph_edges);
    edge_index_ = EdgeIndex(graph_);
    edge_costs_ = std::move(edge_costs);
    num_edges_ = static_cast<int32_t>(edges.size());
    profits_ = std::move(profits);
    demands_ = std::move(demand_rows);
    edge_rows_ = std::move(edge_rows);
}

bool Problem::satisfies_edge_rows(std::span<const double> x, std::span<const double> y,
                                  double tol) const {
    for (const auto& row : edge_rows_) {
        if (row.limit >= kNoEdgeRowLimit) {
            continue;
        }
        double activity = 0.0;
        for (size_t e = 0; e < row.edge_amounts.size(); ++e) {
            activity += row.edge_amounts[e] * x[e];
        }
        for (size_t i = 0; i < row.node_amounts.size(); ++i) {
            activity += row.node_amounts[i] * y[i];
        }
        if (!(activity <= row.limit + tol)) {
            return false;
        }
    }
    return true;
}

bool Problem::fits_alone(int32_t v) const {
    for (size_t k = 0; k < capacities_.size(); ++k) {
        if (demands_[k][v] > capacities_[k]) {
            return false;
        }
    }
    return true;
}

}  // namespace cptp
