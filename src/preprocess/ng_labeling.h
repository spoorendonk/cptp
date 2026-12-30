#pragma once

#include "core/problem.h"
#include "preprocess/edge_elimination.h"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace cptp::preprocess {

/// Parse the value of `option`, `labeling_root` (#251) or
/// `rc_fixing_labeling` (#252): "walk" (labeling_from) or "ng" (NgLabeling);
/// true for "ng".
bool parse_ng_option(std::string_view option, std::string_view value);

/// Ng-set entries by edge cost in NgLabeling.
inline constexpr int32_t kNgNeighbors = 8;

/// The rows an NgLabeling carries as its main resources (#253), the values of
/// `labeling_root_rows`.
enum class NgRows {
    kFirst,      ///< "first": capacity row 0
    kCapacity,   ///< "capacity": the tightest capacity row
    kEdge,       ///< "edge": the tightest edge resource row
    kBoth,       ///< "both": the tightest of each, as two main resources
    kSurrogate,  ///< "surrogate": the sum of all rows, each times 1 / limit
};

/// The default of `labeling_root_rows`: the tightest edge row, or capacity
/// row 0 when there is none. For the root alone: reduced-cost fixing
/// (NgLabelingPool) stays on capacity row 0.
inline constexpr NgRows kDefaultRootRows = NgRows::kEdge;

/// Throws std::invalid_argument for any other value.
NgRows parse_ng_rows(std::string_view value);

/// The value parse_ng_rows takes for it.
std::string ng_rows_name(NgRows rows);

/// The rows a choice comes to on a problem, by index.
struct NgCarriedRows {
    std::vector<int32_t> capacity;
    std::vector<int32_t> edge;
};

/// The tightest row of a kind is the one that lets a route visit the fewest
/// customers when each counts with a node weight alone: the terminals' weights
/// are taken off the limit, and customers are counted in ascending weight
/// until the rest is used up. The weight is the demand in a capacity row and
/// sep::edge_node_weights in an edge row. Ties go to the smaller limit / total
/// weight, then to the lower index. Only rows with 0 < limit < 1e17 count,
/// here and in the surrogate: under a limit of 0 every edge and node a route
/// may use consumes nothing.
///
/// A row that is missing: kCapacity, kEdge and kSurrogate carry capacity row 0
/// when no row of theirs counts, and kBoth the one that does, or else capacity
/// row 0.
NgCarriedRows ng_carried_rows(const Problem& prob, NgRows rows);

/// An ng-path labeling's bounds under the rows it carries (NgLabeling), as
/// labeling_from and edge_lower_bounds give them. f, b and edge_lb hold
/// whatever the load. The fronts are by the load of capacity row 0, so they
/// are there only when that row alone is carried, else empty, which
/// edge_lower_bounds takes as nothing to join.
struct NgBounds {
    std::vector<double> f;        ///< f[v]: source -> v, both nodes' profits taken
    std::vector<double> b;        ///< b[v]: v -> target, both nodes' profits taken; f on a tour
    LabelFronts front_f;          ///< f by row-0 load, both nodes' demands counted; may be empty
    LabelFronts front_b;          ///< b by row-0 load, both nodes' demands counted; may be empty
    std::vector<double> edge_lb;  ///< per edge, on a whole tour or path (no correction to add)
    bool timed_out = false;       ///< stopped at the deadline, so without bounds

    /// No bound: the labeling was stopped, or would not have ended.
    [[nodiscard]] bool empty() const { return f.empty(); }
};

/// The costs an NgLabeling is asked for, which its ng-sets depend on.
enum class NgCosts {
    kProblem,  ///< the problem's own alone
    kAny,      ///< any, such as a node LP's reduced costs
};

/// Labeling bounds from bucket-graph-spprc's ng-path labeling (#251): lower
/// bounds over the ng-paths source -> target within the rows carried
/// (ng_carried_rows), which include every tour or s-t path of the problem.
/// The other rows are ignored, a valid relaxation.
///
/// The graph has two arcs per edge and, on a tour, the depot split into a
/// source and a sink, so no path passes through a terminal. An arc consumes
/// its edge's amount and, whole, its head's; the source's amount is on the
/// arcs out of it, and the depot's copy has none.
///
/// A node's ng-set is its kNgNeighbors nearest neighbours by the problem's
/// edge costs. An edge between two customers is weightless when it consumes
/// nothing either way round in any row carried: under a capacity row, when
/// neither customer has demand. Where weightless edges carry a negative cycle,
/// which adds no load and would be walked forever, the ng-set also holds every
/// customer it is connected to through them: then no walk repeats a node
/// before it takes up load. NgCosts::kAny does so for every such component
/// that fits in an ng-set, since any may carry a negative cycle under later
/// costs. A component that does not fit gives no bound under costs that make a
/// cycle in it negative.
///
/// One object serves any number of rounds, each with its own costs (#252).
/// Between them it keeps the graph, the ng-sets and memory, and nothing the
/// labeling found: every round labels anew over the whole load window in both
/// directions, and no round prunes, eliminates or fixes anything. So a
/// round's bounds are those of a new object, whatever came before, a round
/// that was stopped included. Not thread-safe: NgLabelingPool.
class NgLabeling {
public:
    /// `prob` must outlive the object. No deadline stops the making of the
    /// arcs, their loads and the ng-sets here: about 0.04 s on a complete
    /// graph of 1001 nodes.
    explicit NgLabeling(const Problem& prob, NgCosts costs = NgCosts::kAny,
                        NgRows rows = NgRows::kFirst);
    ~NgLabeling();
    NgLabeling(const NgLabeling&) = delete;
    NgLabeling& operator=(const NgLabeling&) = delete;
    NgLabeling(NgLabeling&&) = delete;
    NgLabeling& operator=(NgLabeling&&) = delete;

    /// The bounds with these costs per edge and profits per node, of any
    /// sign: edge_lb[e] is the least cost of an ng-path through e either way
    /// round, +inf when there is none.
    ///
    /// Without bounds (empty) also when the work passes that of max_queue_pops
    /// label pops per direction (0 = no limit), counted as the arcs out of an
    /// average node each, or when `deadline` passes (timed_out set). The
    /// deadline also stops the graph's setup, which the next round then starts
    /// anew, and the completion bounds before the labels, both between their
    /// steps. So a round may overrun by the step it is in, the longest being
    /// one direction's pass over the grid (about 0.34 s on a complete graph of
    /// 1001 nodes), or, once every label is found and joined, by reading the
    /// bounds off them, which are then returned.
    NgBounds bounds(std::span<const double> edge_costs, std::span<const double> profits,
                    int64_t max_queue_pops = 0, LabelingDeadline deadline = kNoLabelingDeadline);

    /// For tests: every later round takes its `check`-th look at the clock,
    /// from 1, as past the deadline, whatever the time; 0 for none.
    void expire_at_check(int64_t check);

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

/// NgLabeling::bounds for callers that run at once (#252), such as the
/// callbacks of a parallel tree search: each call has an NgLabeling to itself,
/// one that an earlier call is done with or else a new one, so there are no
/// more of them than calls ever ran at once. They carry capacity row 0.
class NgLabelingPool {
public:
    /// `prob` must outlive the pool.
    explicit NgLabelingPool(const Problem& prob) : prob_(prob) {}

    /// NgLabeling::bounds. A call whose deadline is already past makes no
    /// object and has no bounds (timed_out set); one whose deadline passes
    /// while it makes an object may overrun by that too (the constructor).
    NgBounds bounds(std::span<const double> edge_costs, std::span<const double> profits,
                    int64_t max_queue_pops = 0, LabelingDeadline deadline = kNoLabelingDeadline);

    /// The objects no call is using.
    [[nodiscard]] size_t idle() const;

private:
    const Problem& prob_;
    mutable std::mutex mutex_;  // guards idle_
    std::vector<std::unique_ptr<NgLabeling>> idle_;
};

/// The bounds at the root (#251): one round of an NgLabeling with the
/// problem's own costs, carrying `rows` (#253). None (empty) also when the
/// deadline is already past, before any work, and when memory runs out or the
/// library refuses the load window, one that is not finite: this is the
/// default at the root, so it never fails a solve.
NgBounds ng_root_bounds(const Problem& prob, int64_t max_queue_pops = 0,
                        LabelingDeadline deadline = kNoLabelingDeadline,
                        NgRows rows = kDefaultRootRows);

}  // namespace cptp::preprocess
