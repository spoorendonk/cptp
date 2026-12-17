#pragma once

#include "core/problem.h"
#include "sep/separation_oracle.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <span>
#include <vector>

namespace cptp::heuristic {

/// Subset of the original problem's edges/nodes, built from LP relaxation
/// values.
struct ReducedGraph {
    std::vector<bool> edge_active;  // size m: which edges are in the reduced graph
    std::vector<bool> node_active;  // size n: which nodes are candidates
};

inline constexpr int32_t kDefaultLsMaxIterPerStart = 1000;

namespace detail {

inline constexpr double kNoSolution = std::numeric_limits<double>::infinity();
inline constexpr double kLsEpsImprove = 1e-9;
inline constexpr double kLsEpsTie = 1e-12;
// A tie may worsen the objective by kLsEpsTie and an improvement must beat
// kLsEpsImprove: with the tie no larger, the add never undoes a tie drop.
static_assert(kLsEpsTie <= kLsEpsImprove);
inline constexpr double kBigEdgeCost = 1e15;
inline constexpr int32_t kIlsRounds = 8;
inline constexpr int32_t kKickTrials = 16;

/// Remaining capacity of every capacity row of a route: rem_k = Q_k minus the
/// row-k demand of the nodes on it. Each predicate holds when it holds for
/// every row, so a route the heuristic keeps is feasible under all of them.
/// With one row each one is the scalar test it replaces, operation for
/// operation.
class Residual {
public:
    Residual() = default;

    /// Q_k minus the mandatory endpoints' demands: the depot once for tours,
    /// source and target for paths.
    explicit Residual(const Problem& prob) : rem_(prob.capacities()) {
        const int32_t m = prob.num_capacities();
        for (int32_t k = 0; k < m; ++k) {
            rem_[k] = prob.capacity(k) - prob.demand(k, prob.source());
            if (!prob.is_tour()) {
                rem_[k] -= prob.demand(k, prob.target());
            }
        }
    }

    [[nodiscard]] double operator[](int32_t k) const { return rem_[k]; }
    [[nodiscard]] int32_t size() const { return static_cast<int32_t>(rem_.size()); }

    /// Every row has rem_k >= floor.
    [[nodiscard]] bool at_least(double floor) const {
        return std::ranges::all_of(rem_, [floor](double r) { return r >= floor; });
    }

    /// Node v can be added: d^k_v <= rem_k for every row.
    [[nodiscard]] bool fits(const Problem& prob, int32_t v) const {
        for (int32_t k = 0; k < size(); ++k) {
            if (prob.demand(k, v) > rem_[k]) {
                return false;
            }
        }
        return true;
    }

    /// Swapping out for in leaves rem_k + d^k_out - d^k_in >= -eps on every row.
    [[nodiscard]] bool fits_swap(const Problem& prob, int32_t out, int32_t in, double eps) const {
        for (int32_t k = 0; k < size(); ++k) {
            if (rem_[k] + prob.demand(k, out) - prob.demand(k, in) < -eps) {
                return false;
            }
        }
        return true;
    }

    void take(const Problem& prob, int32_t v) {
        for (int32_t k = 0; k < size(); ++k) {
            rem_[k] -= prob.demand(k, v);
        }
    }

    void give(const Problem& prob, int32_t v) {
        for (int32_t k = 0; k < size(); ++k) {
            rem_[k] += prob.demand(k, v);
        }
    }

    void swap(const Problem& prob, int32_t out, int32_t in) {
        for (int32_t k = 0; k < size(); ++k) {
            rem_[k] = rem_[k] + prob.demand(k, out) - prob.demand(k, in);
        }
    }

private:
    std::vector<double> rem_;
};

/// Find edge index between u and v, or -1 if not found.
/// When edge_active is non-empty, inactive edges return -1.
inline int32_t find_edge(const Graph& g, int32_t u, int32_t v,
                         const std::vector<bool>& edge_active = {}) {
    for (int32_t e : g.incident_edges(u)) {
        if (!edge_active.empty() && !edge_active[e]) {
            continue;
        }
        if (g.other_endpoint(e, u) == v) {
            return e;
        }
    }
    return -1;
}

inline double edge_cost(const Problem& prob, int32_t u, int32_t v,
                        const std::vector<bool>& edge_active = {}) {
    int32_t e = find_edge(prob.graph(), u, v, edge_active);
    return (e >= 0) ? prob.edge_cost(e) : std::numeric_limits<double>::max();
}

/// How much room a route leaves under the edge resource rows: the tightest
/// row's relative slack s_r / L_r, then the sum of them. More room is better.
struct EdgeRoom {
    double tightest = 0.0;
    double total = 0.0;

    /// Strictly more room than other, by more than kRoomEps in the tightest
    /// row or, the tightest no lower, in the sum. (tightest, total) then
    /// rises along ties, so they cannot cycle.
    [[nodiscard]] bool more_than(const EdgeRoom& other) const {
        constexpr double kRoomEps = 1e-9;
        if (tightest > other.tightest + kRoomEps) {
            return true;
        }
        return tightest >= other.tightest && total > other.total + kRoomEps;
    }
};

/// Slack of every limited edge resource row of a route (#244): s_r = L_r minus
/// the row's amounts along the route's edges, a tour's depot edge used twice
/// counting twice, and at its nodes. A move is staged, edge by edge and node by
/// node, then tested and applied. Rows without a limit or without a positive
/// amount are left out; without any row left the slack is inactive, every
/// test holds and the heuristics do what they do without edge rows.
class EdgeRowSlack {
public:
    EdgeRowSlack() = default;

    /// The slack of route, a node sequence from source to target. Consecutive
    /// nodes without an edge between them count nothing, as the
    /// construction's start [source, target] of a path without that edge.
    EdgeRowSlack(const Problem& prob, std::span<const int32_t> route);

    [[nodiscard]] bool active() const { return !rows_.empty(); }

    /// Every row has s_r >= -eps.
    [[nodiscard]] bool feasible(double eps) const {
        return std::ranges::all_of(slack_, [eps](double s) { return s >= -eps; });
    }

    /// Starts staging a move: no change on any row yet.
    void begin_move() { std::ranges::fill(delta_, 0.0); }

    /// Stages the edge between u and v as taken out (sign -1) or put in (+1);
    /// no change when there is no edge between them.
    void stage_edge(int32_t u, int32_t v, double sign) {
        stage_edge_id(find_edge(prob_->graph(), u, v), sign);
    }

    /// Stages edge e as taken out (sign -1) or put in (+1); no change for -1.
    void stage_edge_id(int32_t e, double sign) {
        if (e < 0) {
            return;
        }
        for (size_t i = 0; i < rows_.size(); ++i) {
            delta_[i] += sign * prob_->edge_row(rows_[i]).edge_amounts[e];
        }
    }

    /// Stages node v as taken out (sign -1) or put in (+1).
    void stage_node(int32_t v, double sign) {
        for (size_t i = 0; i < rows_.size(); ++i) {
            delta_[i] += sign * prob_->edge_row(rows_[i]).node_amounts[v];
        }
    }

    /// After the staged move every row has s_r >= -eps.
    [[nodiscard]] bool move_fits(double eps) const {
        for (size_t i = 0; i < rows_.size(); ++i) {
            if (slack_[i] - delta_[i] < -eps) {
                return false;
            }
        }
        return true;
    }

    void apply_move() {
        for (size_t i = 0; i < rows_.size(); ++i) {
            slack_[i] -= delta_[i];
        }
    }

    [[nodiscard]] EdgeRoom room() const { return room_of(false); }
    [[nodiscard]] EdgeRoom room_after_move() const { return room_of(true); }

    /// The largest share of a row's remaining slack the staged move takes:
    /// max_r delta_r / s_r over the rows it loads (delta_r > 0), 0 if none.
    [[nodiscard]] double move_share() const {
        double share = 0.0;
        for (size_t i = 0; i < rows_.size(); ++i) {
            if (delta_[i] > 0.0) {
                share = std::max(share, delta_[i] / std::max(slack_[i], kShareFloor));
            }
        }
        return share;
    }

    /// Floor of the slack a share divides by, so a row at no slack gives a
    /// large share, not a division by zero.
    static constexpr double kShareFloor = 1e-12;

private:
    [[nodiscard]] EdgeRoom room_of(bool after_move) const {
        EdgeRoom room{.tightest = std::numeric_limits<double>::infinity(), .total = 0.0};
        for (size_t i = 0; i < rows_.size(); ++i) {
            const double s = after_move ? slack_[i] - delta_[i] : slack_[i];
            const double limit = prob_->edge_row(rows_[i]).limit;
            const double rel = limit > 0.0 ? s / limit : s;
            room.tightest = std::min(room.tightest, rel);
            room.total += rel;
        }
        return room;
    }

    const Problem* prob_ = nullptr;
    std::vector<int32_t> rows_;  // the rows kept, indices into prob_->edge_rows()
    std::vector<double> slack_;  // s_r, one per kept row
    std::vector<double> delta_;  // the staged move's load change, one per kept row
};

struct TourCandidate {
    std::vector<int32_t> tour;
    double objective = kNoSolution;
};

/// Compute tour/path objective: sum(edge costs) - sum(profits).
double tour_objective(const Problem& prob, const std::vector<int32_t>& tour);

/// Greedy insertion: insert customers in given order at their cheapest
/// position. When edge_active is non-empty, only active edges are considered.
void greedy_insert(const Problem& prob, std::vector<int32_t>& tour, std::vector<bool>& in_tour,
                   Residual& remaining_cap, const std::vector<int32_t>& order,
                   const std::vector<bool>& edge_active = {});

/// Run local search neighborhoods until no improvement or iteration limit.
/// When edge_active is non-empty, only active edges are considered. Once
/// `deadline` has passed it stops within one row of a neighborhood scan
/// (#262), leaving the tour as the last move left it; it returns the
/// iterations begun.
int local_search(
    const Problem& prob, std::vector<int32_t>& tour, std::vector<bool>& in_tour,
    Residual& remaining_cap, const std::vector<bool>& edge_active = {},
    int max_iter_per_start = kDefaultLsMaxIterPerStart,
    std::chrono::steady_clock::time_point deadline = std::chrono::steady_clock::time_point::max());

inline bool seed_uses_active_edges(const Problem& prob, std::span<const int32_t> tour,
                                   const std::vector<bool>& edge_active = {}) {
    for (size_t i = 0; i + 1 < tour.size(); ++i) {
        if (edge_cost(prob, tour[i], tour[i + 1], edge_active) > kBigEdgeCost) {
            return false;
        }
    }
    return true;
}

bool init_seed_state(const Problem& prob, std::span<const int32_t> tour, std::vector<bool>& in_tour,
                     Residual& remaining_cap);

/// SplitMix64 for deterministic index mixing (no RNG state, no time seeding).
inline uint64_t mix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ull;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
    return x ^ (x >> 31);
}

inline uint64_t deterministic_kick_key(int32_t start_index, int32_t round_index, int32_t trial,
                                       uint64_t salt) {
    auto key = static_cast<uint64_t>(start_index) + 1;
    key ^= static_cast<uint64_t>(round_index + 1) * 0x9e3779b97f4a7c15ull;
    key ^= static_cast<uint64_t>(trial + 1) * 0xbf58476d1ce4e5b9ull;
    key ^= salt;
    return mix64(key);
}

bool perturb_swap_kick(const Problem& prob, std::vector<int32_t>& tour, std::vector<bool>& in_tour,
                       Residual& remaining_cap, const std::vector<bool>& edge_active,
                       int32_t start_index, int32_t round_index);

bool perturb_relocate_kick(const Problem& prob, std::vector<int32_t>& tour,
                           const std::vector<bool>& edge_active, int32_t start_index,
                           int32_t round_index);

inline bool perturb_deterministic(const Problem& prob, std::vector<int32_t>& tour,
                                  std::vector<bool>& in_tour, Residual& remaining_cap,
                                  const std::vector<bool>& edge_active, int32_t start_index,
                                  int32_t round_index) {
    if (perturb_swap_kick(prob, tour, in_tour, remaining_cap, edge_active, start_index,
                          round_index)) {
        return true;
    }
    return perturb_relocate_kick(prob, tour, edge_active, start_index, round_index);
}

/// Single restart: construct + local search, return (tour, objective). The
/// local search stops at `deadline` (#262).
std::pair<std::vector<int32_t>, double> single_restart(
    const Problem& prob, const std::vector<int32_t>& customers, const std::vector<int32_t>& order,
    const std::vector<bool>& edge_active = {},
    std::chrono::steady_clock::time_point deadline = std::chrono::steady_clock::time_point::max());

/// Deterministic fallback constructor used when restart search finds no
/// feasible tour/path.
std::vector<int32_t> fallback_feasible(const Problem& prob,
                                       const std::vector<bool>& edge_active = {});

/// Enumerate all 1-customer / 2-customer seeds and return sorted candidates.
std::vector<TourCandidate> enumerate_small_seed_candidates(
    const Problem& prob, const std::vector<int32_t>& customers,
    const std::vector<bool>& edge_active = {});

/// The route uses only edges of the graph and keeps every edge row, judged
/// as validate_tour_or_throw judges it rather than by the slack carried
/// through the moves. A heuristic's last pick skips a route that fails it,
/// so drift in the tracked slack or a path start [source, target] with no
/// edge is no solution instead of a throw from validate_tour_or_throw (#244).
bool route_keeps_rows(const Problem& prob, std::span<const int32_t> tour);

/// Convert a tour (node sequence) to a MIP solution vector.
void validate_tour_or_throw(const Problem& prob, std::span<const int32_t> tour);

std::vector<double> tour_to_solution(const Problem& prob, const std::vector<int32_t>& tour);

}  // namespace detail

struct HeuristicResult {
    std::vector<double> col_values;  // size (num_edges + num_nodes)
    double objective;                // minimization objective (cost - profit)
};

struct WarmStartProgressSnapshot {
    int32_t starts_total = 0;
    int32_t starts_done = 0;
    int64_t ls_iterations_total = 0;
    int64_t ub_improvements = 0;
    double best_objective = detail::kNoSolution;
    bool final = false;
};

struct WarmStartProgressOptions {
    int64_t report_every_starts = 8;
    bool report_on_ub_improvement = true;
};

using WarmStartProgressCallback = std::function<void(const WarmStartProgressSnapshot&)>;

struct ConstructionPool {
    std::vector<detail::TourCandidate> candidates;  // sorted by objective
    std::vector<bool> edge_active;                  // optional reduced graph
};

// --- Graph reduction strategies ---

/// Strategy A: LP-value threshold.
ReducedGraph reduce_lp_threshold(const Problem& prob, std::span<const double> x_lp,
                                 std::span<const double> y_lp, double edge_threshold = 0.1,
                                 double node_threshold = 0.5);

/// Strategy B: RINS-style (when incumbent exists).
ReducedGraph reduce_rins(const Problem& prob, std::span<const double> x_lp,
                         std::span<const double> y_lp, std::span<const double> incumbent,
                         double lp_threshold = 0.1);

/// Strategy C: Neighborhood expansion.
ReducedGraph reduce_neighborhood(const Problem& prob, std::span<const double> x_lp,
                                 std::span<const double> y_lp, double seed_threshold = 0.3);

// --- Public heuristic functions ---

std::vector<bool> build_edge_activity_from_bounds(const Problem& prob,
                                                  std::span<const double> fwd_bounds,
                                                  std::span<const double> bwd_bounds,
                                                  double correction, double upper_bound);

ConstructionPool build_construction_pool(
    const Problem& prob, int max_candidates = 0, std::span<const double> fwd_bounds = {},
    std::span<const double> bwd_bounds = {}, double correction = 0.0,
    double upper_bound = std::numeric_limits<double>::infinity());

inline HeuristicResult best_construction_solution(const Problem& prob,
                                                  const ConstructionPool& pool) {
    if (pool.candidates.empty()) {
        auto fallback = detail::fallback_feasible(prob, pool.edge_active);
        if (fallback.empty() || !detail::route_keeps_rows(prob, fallback)) {
            return {{}, detail::kNoSolution};
        }
        const double obj = detail::tour_objective(prob, fallback);
        return {detail::tour_to_solution(prob, fallback), obj};
    }

    // The best candidate the validator takes (#244); the pool is sorted.
    for (const auto& best : pool.candidates) {
        if (detail::route_keeps_rows(prob, best.tour)) {
            return {detail::tour_to_solution(prob, best.tour), best.objective};
        }
    }
    return {{}, detail::kNoSolution};
}

/// Local search (with ILS rounds) from num_starts seeds of the pool, best
/// result kept. No start or ILS round begins once `deadline` has passed
/// (#143), and a local search under way stops at it (#262): the result is
/// then the best of the work done so far, none if no start got that far.
HeuristicResult run_local_search_from_pool(
    const Problem& prob, const ConstructionPool& pool, int num_starts,
    int ls_max_iter_per_start = kDefaultLsMaxIterPerStart, int32_t max_workers = 0,
    const std::vector<bool>& edge_active_override = {},
    const WarmStartProgressOptions* progress_opts = nullptr,
    const WarmStartProgressCallback& progress_cb = {}, bool reuse_candidates_for_starts = false,
    std::chrono::steady_clock::time_point deadline = std::chrono::steady_clock::time_point::max());

/// Build an initial solution via deterministic seed construction + parallel
/// local search over top seeds.
HeuristicResult build_initial_solution(const Problem& prob, int num_restarts = 50,
                                       double time_budget_ms = 0.0,
                                       std::span<const double> fwd_bounds = {},
                                       std::span<const double> bwd_bounds = {},
                                       double correction = 0.0,
                                       double upper_bound = std::numeric_limits<double>::infinity(),
                                       int32_t max_workers = 0);

/// Compatibility wrapper: build_warm_start delegates to build_initial_solution.
inline HeuristicResult build_warm_start(
    const Problem& prob, int num_restarts = 50, double time_budget_ms = 0.0,
    std::span<const double> fwd_bounds = {}, std::span<const double> bwd_bounds = {},
    double correction = 0.0, double upper_bound = std::numeric_limits<double>::infinity(),
    int32_t max_workers = 0) {
    return build_initial_solution(prob, num_restarts, time_budget_ms, fwd_bounds, bwd_bounds,
                                  correction, upper_bound, max_workers);
}

/// LP-guided primal heuristic: builds reduced graphs from LP relaxation
/// values and runs combinatorial construction + local search on them. Its
/// restarts run on at most `num_threads` threads, the calling one included.
/// A positive time_budget_ms is a deadline from the call on: no restart and
/// no ILS round starts past it, and a local search under way stops at it
/// (#262), so a budget that runs out before the first restart finds no
/// solution. 0 (or less) is no limit. `solve_deadline`, the
/// solve's time limit (#260), stops it the same way, whichever comes first.
/// With neither the work is fixed and the result deterministic (#217).
HeuristicResult lp_guided_heuristic(const Problem& prob, std::span<const double> x_lp,
                                    std::span<const double> y_lp, std::span<const double> incumbent,
                                    double time_budget_ms = 0.0, int strategy = 0,
                                    int max_restarts = 0, uint32_t restart_seed = 0,
                                    double lpg_edge_threshold = 0.1,
                                    double lpg_node_threshold = 0.5, double lpg_lp_threshold = 0.1,
                                    double lpg_seed_threshold = 0.3, int32_t num_threads = 1,
                                    std::chrono::steady_clock::time_point solve_deadline =
                                        std::chrono::steady_clock::time_point::max());

}  // namespace cptp::heuristic
