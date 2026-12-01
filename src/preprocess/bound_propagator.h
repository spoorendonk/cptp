#pragma once

#include "core/problem.h"

#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace cptp::preprocess {

/// Solver-independent domain propagation based on labeling bounds.
///
/// Given pre-computed forward/backward labeling bounds and the current
/// upper bound, determines which edge/node variables can be fixed to 0.
///
/// Trigger A (sweep): when UB improves, scan all edges.
///
/// Usage:
///   BoundPropagator prop(prob, fwd, bwd, correction);
///   auto edges = prop.sweep(upper_bound, col_upper);
///   auto nodes = prop.sweep_nodes(col_upper, y_offset);
class BoundPropagator {
public:
    BoundPropagator(const Problem& prob, std::vector<double> fwd_bounds,
                    std::vector<double> bwd_bounds, double correction);

    /// Trigger A: full sweep — return edge indices that can be fixed to 0.
    /// col_upper[e] is the current upper bound of edge variable e.
    /// Only edges with col_upper[e] > 0.5 (i.e., not already fixed) are checked.
    [[nodiscard]] std::vector<int32_t> sweep(double upper_bound,
                                             std::span<const double> col_upper) const;

    /// After a sweep, find nodes whose all incident edges are fixed to 0.
    /// col_upper covers edges [0, m) and nodes [m, m+n).
    /// y_offset is the column offset for node variables (typically = num_edges).
    /// Returns node variable indices (y_offset + i) that can be fixed to 0.
    [[nodiscard]] std::vector<int32_t> sweep_nodes(std::span<const double> col_upper,
                                                   int32_t y_offset) const;

    [[nodiscard]] const std::vector<double>& fwd_bounds() const { return fwd_bounds_; }
    [[nodiscard]] const std::vector<double>& bwd_bounds() const { return bwd_bounds_; }
    [[nodiscard]] double correction() const { return correction_; }

private:
    const Problem& prob_;
    std::vector<double> fwd_bounds_;
    std::vector<double> bwd_bounds_;
    double correction_;
    std::vector<double> edge_costs_;
    std::vector<std::vector<AdjEntry>> adjacency_;
};

}  // namespace cptp::preprocess
