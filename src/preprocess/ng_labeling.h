#pragma once

#include "core/problem.h"
#include "preprocess/edge_elimination.h"

#include <cstdint>
#include <string_view>
#include <vector>

namespace cptp::preprocess {

/// Parse the `labeling_root` option (#251): "walk" (labeling_from) or "ng"
/// (ng_root_bounds); true for "ng".
bool parse_root_ng(std::string_view value);

/// Ng-set entries by edge cost in ng_root_bounds.
inline constexpr int32_t kNgNeighbors = 8;

/// The root labeling's bounds under capacity row 0 (ng_root_bounds), as
/// labeling_from and edge_lower_bounds give them.
struct NgRootBounds {
    std::vector<double> f;        ///< f[v]: source -> v, both nodes' profits taken
    std::vector<double> b;        ///< b[v]: v -> target, both nodes' profits taken; f on a tour
    LabelFronts front_f;          ///< f by row-0 load, both nodes' demands counted
    LabelFronts front_b;          ///< b by row-0 load, both nodes' demands counted
    std::vector<double> edge_lb;  ///< per edge, on a whole tour or path (no correction to add)
    bool timed_out = false;       ///< stopped at the deadline, so without bounds

    /// No bound: the labeling was stopped, or would not have ended.
    [[nodiscard]] bool empty() const { return f.empty(); }
};

/// Labeling bounds at the root from bucket-graph-spprc's ng-path labeling
/// (#251): lower bounds over the ng-paths source -> target within capacity
/// row 0, which include every tour or s-t path of the problem. The other rows
/// are ignored, a valid relaxation.
///
/// The graph has two arcs per edge and, on a tour, the depot split into a
/// source and a sink, so no path passes through a terminal. A node's ng-set
/// is its kNgNeighbors nearest neighbours by edge cost, and where zero-demand
/// customers carry a negative cycle (has_zero_demand_negative_cycle), which
/// adds no load and would be walked forever, also every customer it is
/// connected to through zero-demand ones: then no walk repeats a node before
/// it takes up load. Such a component of more nodes than an ng-set holds
/// gives no bound.
///
/// The bounds come from labels over the whole load window in both directions,
/// nothing pruned, eliminated or fixed, so edge_lb[e] is the least cost of an
/// ng-path through e either way round, +inf when there is none.
///
/// Without bounds (empty) also when the work passes that of max_queue_pops
/// label pops per direction (0 = no limit), counted as the arcs out of an
/// average node each, or when `deadline` passes (timed_out set).
NgRootBounds ng_root_bounds(const Problem& prob, int64_t max_queue_pops = 0,
                            LabelingDeadline deadline = kNoLabelingDeadline);

}  // namespace cptp::preprocess
