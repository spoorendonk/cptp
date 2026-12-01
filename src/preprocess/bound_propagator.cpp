#include "preprocess/bound_propagator.h"

#include <algorithm>
#include <cstdint>

namespace cptp::preprocess {

BoundPropagator::BoundPropagator(const Problem& prob, std::vector<double> fwd_bounds,
                                 std::vector<double> bwd_bounds, double correction)
    : prob_(prob),
      fwd_bounds_(std::move(fwd_bounds)),
      bwd_bounds_(std::move(bwd_bounds)),
      correction_(correction) {
    const auto& graph = prob_.graph();
    const int32_t m = prob_.num_edges();
    const int32_t n = prob_.num_nodes();

    // Pre-build adjacency
    adjacency_.resize(n);
    for (auto e : graph.edges()) {
        int32_t u = graph.edge_source(e);
        int32_t v = graph.edge_target(e);
        adjacency_[u].push_back({e, v});
        adjacency_[v].push_back({e, u});
    }

    // Pre-build edge costs
    edge_costs_.resize(m);
    for (auto e : graph.edges()) {
        edge_costs_[e] = prob_.edge_cost(e);
    }
}

std::vector<int32_t> BoundPropagator::sweep(double upper_bound,
                                            std::span<const double> col_upper) const {
    const int32_t m = prob_.num_edges();
    const auto& f = fwd_bounds_;
    const auto& b = bwd_bounds_;

    std::vector<int32_t> fixings;

    for (int32_t e = 0; e < m; ++e) {
        if (col_upper[e] < 0.5) {
            continue;  // already fixed
        }

        int32_t u = prob_.graph().edge_source(e);
        int32_t v = prob_.graph().edge_target(e);

        double lb1 = f[u] + edge_costs_[e] + b[v] + correction_;
        double lb2 = f[v] + edge_costs_[e] + b[u] + correction_;
        double lb = std::min(lb1, lb2);

        if (lb > upper_bound + 1e-6) {
            fixings.push_back(e);
        }
    }

    return fixings;
}

std::vector<int32_t> BoundPropagator::sweep_nodes(std::span<const double> col_upper,
                                                  int32_t y_offset) const {
    const int32_t n = prob_.num_nodes();
    std::vector<int32_t> fixings;

    for (int32_t i = 0; i < n; ++i) {
        if (col_upper[y_offset + i] < 0.5) {
            continue;
        }
        bool all_fixed = true;
        for (const auto& [e, nb] : adjacency_[i]) {
            if (col_upper[e] > 0.5) {
                all_fixed = false;
                break;
            }
        }
        if (all_fixed) {
            fixings.push_back(y_offset + i);
        }
    }

    return fixings;
}

}  // namespace cptp::preprocess
