#pragma once

#include "core/problem.h"
#include "sep/separator.h"

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace cptp::sep {

/// One surrogate capacity row: demand s(v) = sum_k d_k(v) / Q_k against
/// capacity S = the number of rows summed, over the rows with
/// 0 < Q_k < kInfiniteCapacity. A path or tour within every row is within it
/// (sum of terms <= 1 each), so it relaxes the rows: labeling it gives a bound
/// (#102), and a capacity cut from it is valid (#112). A row left out only
/// loosens it further; Q_k = 0 is left out because 1/Q_k is undefined. S
/// carries a relative slack of 1e-9, so rounding in the scaling cannot cut
/// off a path that fits. Empty demand when fewer than two rows qualify: then
/// the surrogate is no stronger than one row.
struct SurrogateRow {
    std::vector<double> demand;
    double capacity = 0.0;
};

inline SurrogateRow surrogate_row(const Problem& prob) {
    SurrogateRow row;
    int32_t used = 0;
    for (int32_t k = 0; k < prob.num_capacities(); ++k) {
        const double q = prob.capacity(k);
        if (q <= 0.0 || q >= kInfiniteCapacity) {
            continue;
        }
        if (row.demand.empty()) {
            row.demand.assign(static_cast<size_t>(prob.num_nodes()), 0.0);
        }
        for (int32_t v = 0; v < prob.num_nodes(); ++v) {
            row.demand[static_cast<size_t>(v)] += prob.demand(k, v) / q;
        }
        ++used;
    }
    if (used < 2) {
        return {};
    }
    row.capacity = static_cast<double>(used) * (1.0 + 1e-9);
    return row;
}

/// A node row sum_i w_i y_i <= L implied by an edge resource row
/// l^T x + a^T y <= L (#250). Each edge's amount is shared by its two ends, so
/// a visited node adds at least half the least amount of the edges a visit
/// uses there: two edges, one on a path's source or target. A tour's depot
/// edge may be used twice (the 2-node tour 0-i-0), so at the depot and at a
/// node next to it twice that edge's amount also counts as a visit's two:
///   w_i = a_i + min(m1_i + m2_i, 2 l_{0i}) / 2   (m1_i <= m2_i the two least
///   amounts at i; the depot's min is 2 m1_0), and a_i + m1_i / 2 at an s-t
///   path's terminals.
/// A node no route can visit (too few edges) has w_i = a_i. L carries a
/// relative slack of 1e-9, as SurrogateRow's S does, so rounding in the
/// halving cannot cut off a route that fits.
struct EdgeNodeRow {
    std::vector<double> demand;
    double capacity = 0.0;
};

/// The weights w_i of EdgeNodeRow for one edge row, whatever its limit.
std::vector<double> edge_node_weights(const Problem& prob, const EdgeResourceRow& row);

/// One EdgeNodeRow per edge resource row with 0 < L < kNoEdgeRowLimit whose
/// weights are not all 0, in the order of prob.edge_rows().
std::vector<EdgeNodeRow> edge_node_rows(const Problem& prob);

/// A capacity row a capacity cut is built from: demand per node and capacity.
struct CapacityRowView {
    std::span<const double> demand;
    double capacity;
};

/// The rows a capacity separator builds cuts from: the rows `rows` selects
/// with 0 < Q_k < kInfiniteCapacity, then `surrogate` when its demand is not
/// empty, then every row of `edge_rows`. The views point into `prob`,
/// `surrogate` and `edge_rows`, which must outlive them.
inline std::vector<CapacityRowView> capacity_row_views(
    const Problem& prob, CapacityRows rows, const SurrogateRow& surrogate,
    const std::vector<EdgeNodeRow>& edge_rows = {}) {
    std::vector<CapacityRowView> views;
    const int32_t num_rows = rows == CapacityRows::kFirst ? 1 : prob.num_capacities();
    for (int32_t k = 0; k < num_rows; ++k) {
        const double q = prob.capacity(k);
        if (q > 0 && q < kInfiniteCapacity) {
            views.push_back({prob.demands(k), q});
        }
    }
    if (!surrogate.demand.empty()) {
        views.push_back({surrogate.demand, surrogate.capacity});
    }
    for (const auto& row : edge_rows) {
        views.push_back({row.demand, row.capacity});
    }
    return views;
}

/// The views would point into a temporary.
std::vector<CapacityRowView> capacity_row_views(
    const Problem& prob, CapacityRows rows, const SurrogateRow&& surrogate,
    const std::vector<EdgeNodeRow>& edge_rows = {}) = delete;
std::vector<CapacityRowView> capacity_row_views(
    const Problem& prob, CapacityRows rows, const SurrogateRow& surrogate,
    const std::vector<EdgeNodeRow>&& edge_rows) = delete;

/// Whether `v` is a terminal: the depot of a tour, or the source or target of
/// an s-t path. Every solution visits it.
inline bool is_terminal(const Problem& prob, int32_t v) {
    return v == prob.source() || v == prob.target();
}

/// The load every solution carries in a row: the depot's demand, or the
/// source's plus the target's on an s-t path.
inline double terminal_demand(const Problem& prob, std::span<const double> demand) {
    double load = demand[static_cast<size_t>(prob.source())];
    if (!prob.is_tour()) {
        load += demand[static_cast<size_t>(prob.target())];
    }
    return load;
}

/// A GLM-type cut (multistar, RGLM) weights the node outside S at each
/// crossing edge. A tour may use a depot edge twice (x_e = 2) while visiting
/// the depot once, so weighting the depot there counts its demand twice and
/// can cut off a tour that fits (#170). These cuts are built instead on the
/// equivalent row with terminal demand 0 and capacity Q - terminal_demand:
/// every solution carries the terminals' load, so the same solutions fit it.
/// The residual is 0 when it is not above kResidualCapacityTol * Q (terminals
/// filling the row, an infeasible row, or rounding in the subtraction); a
/// separator gives no cut from such a row rather than one with weights
/// 2 d_i / Q' that blow up.
inline constexpr double kResidualCapacityTol = 1e-9;

inline double residual_capacity(const Problem& prob, const CapacityRowView& row) {
    const double residual = row.capacity - terminal_demand(prob, row.demand);
    return residual > kResidualCapacityTol * row.capacity ? residual : 0.0;
}

}  // namespace cptp::sep
