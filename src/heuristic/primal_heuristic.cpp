#include "heuristic/primal_heuristic.h"

#include "parallel/parallel.h"
#include "preprocess/edge_elimination.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <mutex>
#include <random>
#include <span>
#include <stdexcept>
#include <vector>

namespace cptp::heuristic {
namespace detail {

EdgeRowSlack::EdgeRowSlack(const Problem& prob, std::span<const int32_t> route) : prob_(&prob) {
    auto positive = [](double a) { return a > 0.0; };
    for (int32_t r = 0; r < prob.num_edge_rows(); ++r) {
        const auto& row = prob.edge_row(r);
        if (row.limit < kNoEdgeRowLimit && (std::ranges::any_of(row.edge_amounts, positive) ||
                                            std::ranges::any_of(row.node_amounts, positive))) {
            rows_.push_back(r);
        }
    }
    if (rows_.empty()) {
        return;
    }
    slack_.resize(rows_.size());
    delta_.assign(rows_.size(), 0.0);
    for (size_t i = 0; i < rows_.size(); ++i) {
        slack_[i] = prob.edge_row(rows_[i]).limit;
    }
    for (size_t p = 0; p + 1 < route.size(); ++p) {
        stage_edge(route[p], route[p + 1], 1.0);
        stage_node(route[p], 1.0);  // a tour's depot once, at its start
    }
    if (!route.empty() && route.back() != route.front()) {
        stage_node(route.back(), 1.0);  // a path's target
    }
    apply_move();
    begin_move();
}

double tour_objective(const Problem& prob, const std::vector<int32_t>& tour) {
    double cost = 0.0;
    for (size_t i = 0; i + 1 < tour.size(); ++i) {
        cost += edge_cost(prob, tour[i], tour[i + 1]);
    }
    for (size_t i = 1; i + 1 < tour.size(); ++i) {
        cost -= prob.profit(tour[i]);
    }
    if (prob.is_tour()) {
        // Tour: depot profit counted once (depot is first and last element)
        cost -= prob.profit(prob.source());
    } else {
        // Path: source and target profits (source is first, target is last)
        cost -= prob.profit(tour.front());
        cost -= prob.profit(tour.back());
    }
    return cost;
}

void greedy_insert(const Problem& prob, std::vector<int32_t>& tour, std::vector<bool>& in_tour,
                   Residual& remaining_cap, const std::vector<int32_t>& order,
                   const std::vector<bool>& edge_active) {
    EdgeRowSlack rows(prob, tour);
    for (int32_t c : order) {
        if (in_tour[c]) {
            continue;
        }
        if (!remaining_cap.fits(prob, c)) {
            continue;
        }

        double best_delta = std::numeric_limits<double>::max();
        double best_share = std::numeric_limits<double>::infinity();
        size_t best_pos = 0;

        for (size_t pos = 1; pos < tour.size(); ++pos) {
            int32_t prev = tour[pos - 1];
            int32_t next = tour[pos];

            double cost_pc = edge_cost(prob, prev, c, edge_active);
            double cost_cn = edge_cost(prob, c, next, edge_active);
            if (cost_pc > kBigEdgeCost || cost_cn > kBigEdgeCost) {
                continue;
            }

            double cost_pn = edge_cost(prob, prev, next, edge_active);
            if (cost_pn > kBigEdgeCost) {
                cost_pn = 0.0;
            }

            double delta = cost_pc + cost_cn - cost_pn;
            if (!rows.active()) {
                if (delta < best_delta) {
                    best_delta = delta;
                    best_pos = pos;
                }
                continue;
            }
            // Edge rows: a position that keeps them, the cheapest, and at
            // equal cost the one taking the least of their slack (#244).
            rows.begin_move();
            rows.stage_edge(prev, next, -1.0);
            rows.stage_edge(prev, c, 1.0);
            rows.stage_edge(c, next, 1.0);
            rows.stage_node(c, 1.0);
            if (!rows.move_fits(kLsEpsImprove)) {
                continue;
            }
            const double share = rows.move_share();
            if (delta < best_delta - kLsEpsTie ||
                (delta <= best_delta + kLsEpsTie && share < best_share)) {
                best_delta = delta;
                best_share = share;
                best_pos = pos;
            }
        }

        if (best_pos > 0) {
            if (rows.active()) {
                rows.begin_move();
                rows.stage_edge(tour[best_pos - 1], tour[best_pos], -1.0);
                rows.stage_edge(tour[best_pos - 1], c, 1.0);
                rows.stage_edge(c, tour[best_pos], 1.0);
                rows.stage_node(c, 1.0);
                rows.apply_move();
            }
            tour.insert(tour.begin() + static_cast<ptrdiff_t>(best_pos), c);
            in_tour[c] = true;
            remaining_cap.take(prob, c);
        }
    }
}

namespace {

/// Node add under edge rows (#244). Of every customer that fits and every
/// position that keeps the rows, at an objective change below -kLsEpsImprove,
/// it adds the one with the largest gain per share of the remaining limits:
/// the largest share it takes of an edge row's slack or of a capacity row's
/// remaining capacity. At an equal ratio the smaller share wins, then the
/// first found. Returns whether it added one. Unlike the plain loop it takes
/// no add that leaves the objective as it is: that would undo a drop the
/// local search took for room, and the two would alternate.
bool add_best_ranked(const Problem& prob, std::vector<int32_t>& tour, std::vector<bool>& in_tour,
                     Residual& remaining_cap, EdgeRowSlack& rows,
                     const std::vector<bool>& edge_active) {
    const int32_t n = prob.num_nodes();
    const auto& g = prob.graph();
    // Edge lookups are linear in the degree, and this scans every customer at
    // every position: each tour edge is looked up once, and each customer's
    // edges once, into edge_to (indexed by the other endpoint).
    auto usable_cost = [&](int32_t e) {
        return (e >= 0 && (edge_active.empty() || edge_active[e]))
                   ? prob.edge_cost(e)
                   : std::numeric_limits<double>::max();
    };
    std::vector<int32_t> tour_edge(tour.size(), -1);  // [pos]: edge {tour[pos-1], tour[pos]}
    for (size_t pos = 1; pos < tour.size(); ++pos) {
        tour_edge[pos] = find_edge(g, tour[pos - 1], tour[pos]);
    }
    std::vector<int32_t> edge_to(static_cast<size_t>(n), -1);
    int32_t best_c = -1;
    size_t best_pos = 0;
    double best_ratio = -std::numeric_limits<double>::infinity();
    double best_share = std::numeric_limits<double>::infinity();
    for (int32_t c = 0; c < n; ++c) {
        if (in_tour[c] || !remaining_cap.fits(prob, c)) {
            continue;
        }
        for (int32_t e : g.incident_edges(c)) {
            edge_to[g.other_endpoint(e, c)] = e;
        }
        double capacity_share = 0.0;
        for (int32_t k = 0; k < remaining_cap.size(); ++k) {
            const double d = prob.demand(k, c);
            if (d > 0.0) {
                capacity_share = std::max(
                    capacity_share, d / std::max(remaining_cap[k], EdgeRowSlack::kShareFloor));
            }
        }
        for (size_t pos = 1; pos < tour.size(); ++pos) {
            const int32_t e_pc = edge_to[tour[pos - 1]];
            const int32_t e_cn = edge_to[tour[pos]];
            const double cost_pc = usable_cost(e_pc);
            const double cost_cn = usable_cost(e_cn);
            if (cost_pc > kBigEdgeCost || cost_cn > kBigEdgeCost) {
                continue;
            }
            double cost_pn = usable_cost(tour_edge[pos]);
            if (cost_pn > kBigEdgeCost) {
                cost_pn = 0.0;
            }
            const double delta = cost_pc + cost_cn - cost_pn - prob.profit(c);
            if (!(delta < -kLsEpsImprove)) {
                continue;
            }
            rows.begin_move();
            rows.stage_edge_id(tour_edge[pos], -1.0);
            rows.stage_edge_id(e_pc, 1.0);
            rows.stage_edge_id(e_cn, 1.0);
            rows.stage_node(c, 1.0);
            if (!rows.move_fits(kLsEpsImprove)) {
                continue;
            }
            const double share = std::max(capacity_share, rows.move_share());
            const double ratio = -delta / std::max(share, EdgeRowSlack::kShareFloor);
            if (ratio > best_ratio || (ratio == best_ratio && share < best_share)) {
                best_ratio = ratio;
                best_share = share;
                best_c = c;
                best_pos = pos;
            }
        }
        for (int32_t e : g.incident_edges(c)) {
            edge_to[g.other_endpoint(e, c)] = -1;
        }
    }
    if (best_c < 0) {
        return false;
    }
    rows.begin_move();
    rows.stage_edge(tour[best_pos - 1], tour[best_pos], -1.0);
    rows.stage_edge(tour[best_pos - 1], best_c, 1.0);
    rows.stage_edge(best_c, tour[best_pos], 1.0);
    rows.stage_node(best_c, 1.0);
    rows.apply_move();
    tour.insert(tour.begin() + static_cast<ptrdiff_t>(best_pos), best_c);
    in_tour[best_c] = true;
    remaining_cap.take(prob, best_c);
    return true;
}

}  // namespace

int local_search(const Problem& prob, std::vector<int32_t>& tour, std::vector<bool>& in_tour,
                 Residual& remaining_cap, const std::vector<bool>& edge_active,
                 int max_iter_per_start, std::chrono::steady_clock::time_point deadline) {
    const int32_t n = prob.num_nodes();
    // The deadline is checked before every iteration and at every row of a
    // scan (each row is O(n) edge lookups), not only between calls (#262):
    // one iteration on a large complete graph takes seconds. Once it has
    // passed, every scan ends at once and no move is taken. Without one the
    // search is the one before.
    const bool has_deadline = deadline != std::chrono::steady_clock::time_point::max();
    bool out_of_time = false;
    auto past_deadline = [&] {
        if (!out_of_time && has_deadline) {
            out_of_time = std::chrono::steady_clock::now() >= deadline;
        }
        return out_of_time;
    };
    // Minimum size before allowing node drop:
    // tours keep at least [depot, customer, depot] (size 3),
    // paths keep at least [source, target] plus one optional customer (size 3).
    const int32_t min_drop_size = 4;

    // With edge rows (#244) every move keeps them, and a move that leaves the
    // objective as it is (a tie, as every reordering at zero travel cost)
    // is taken when it frees room under them (EdgeRoom), so a later add fits.
    // A tie raises the room, and every other move lowers the objective by
    // more than kLsEpsImprove (the add too, under edge rows: add_best_ranked),
    // so they cannot cycle. Without edge rows there are no ties and every
    // move is the one taken before.
    EdgeRowSlack rows(prob, tour);
    // The staged move keeps the rows and, unless it improves, frees room;
    // then it is applied to the slack.
    auto take_staged = [&](bool improves) {
        if (!rows.move_fits(kLsEpsImprove)) {
            return false;
        }
        if (!improves && !rows.room_after_move().more_than(rows.room())) {
            return false;
        }
        rows.apply_move();
        return true;
    };

    int iterations = 0;
    for (int iter = 0; iter < max_iter_per_start && !past_deadline(); ++iter) {
        iterations++;
        bool improved = false;
        auto len = static_cast<int32_t>(tour.size());

        // --- 2-opt ---
        for (int32_t i = 0; i < len - 2 && !improved && !past_deadline(); ++i) {
            for (int32_t j = i + 2; j < len - 1; ++j) {
                double old_c = edge_cost(prob, tour[i], tour[i + 1], edge_active) +
                               edge_cost(prob, tour[j], tour[j + 1], edge_active);
                double new_c = edge_cost(prob, tour[i], tour[j], edge_active) +
                               edge_cost(prob, tour[i + 1], tour[j + 1], edge_active);
                const bool improves = new_c < old_c - kLsEpsImprove;
                const bool tie = rows.active() && !improves && new_c < kBigEdgeCost &&
                                 new_c <= old_c + kLsEpsTie;
                if (!improves && !tie) {
                    continue;
                }
                if (rows.active()) {
                    rows.begin_move();
                    rows.stage_edge(tour[i], tour[i + 1], -1.0);
                    rows.stage_edge(tour[j], tour[j + 1], -1.0);
                    rows.stage_edge(tour[i], tour[j], 1.0);
                    rows.stage_edge(tour[i + 1], tour[j + 1], 1.0);
                    if (!take_staged(improves)) {
                        continue;
                    }
                }
                std::reverse(tour.begin() + i + 1, tour.begin() + j + 1);
                improved = true;
                break;
            }
        }
        if (improved || out_of_time) {
            continue;
        }

        // --- Or-opt (chains of 1, 2, 3) ---
        for (int cl = 1; cl <= 3 && !improved; ++cl) {
            for (int32_t i = 1; i + cl < len - 1 && !improved && !past_deadline(); ++i) {
                int32_t se = i + cl - 1;
                double remove_save = edge_cost(prob, tour[i - 1], tour[i], edge_active) +
                                     edge_cost(prob, tour[se], tour[se + 1], edge_active) -
                                     edge_cost(prob, tour[i - 1], tour[se + 1], edge_active);

                for (int32_t j = 1; j < len - 1 && !improved; ++j) {
                    if (j >= i - 1 && j <= se + 1) {
                        continue;
                    }
                    double insert_add = edge_cost(prob, tour[j - 1], tour[i], edge_active) +
                                        edge_cost(prob, tour[se], tour[j], edge_active) -
                                        edge_cost(prob, tour[j - 1], tour[j], edge_active);
                    const bool improves = insert_add - remove_save < -kLsEpsImprove;
                    const bool tie = rows.active() && !improves && insert_add < kBigEdgeCost &&
                                     remove_save > -kBigEdgeCost &&
                                     insert_add - remove_save <= kLsEpsTie;
                    if (!improves && !tie) {
                        continue;
                    }
                    if (rows.active()) {
                        rows.begin_move();
                        rows.stage_edge(tour[i - 1], tour[i], -1.0);
                        rows.stage_edge(tour[se], tour[se + 1], -1.0);
                        rows.stage_edge(tour[i - 1], tour[se + 1], 1.0);
                        rows.stage_edge(tour[j - 1], tour[j], -1.0);
                        rows.stage_edge(tour[j - 1], tour[i], 1.0);
                        rows.stage_edge(tour[se], tour[j], 1.0);
                        if (!take_staged(improves)) {
                            continue;
                        }
                    }
                    std::vector<int32_t> seg(tour.begin() + i, tour.begin() + se + 1);
                    tour.erase(tour.begin() + i, tour.begin() + se + 1);
                    int32_t ins = (j > se) ? j - cl : j;
                    tour.insert(tour.begin() + ins, seg.begin(), seg.end());
                    improved = true;
                }
            }
        }
        if (improved || out_of_time) {
            continue;
        }

        // --- Swap (1,1): exchange one visited customer with one unvisited customer
        // ---
        for (int32_t i = 1; i < len - 1 && !improved && !past_deadline(); ++i) {
            const int32_t out = tour[i];
            if (out == prob.source() || out == prob.target()) {
                continue;
            }

            for (int32_t in = 0; in < n && !improved; ++in) {
                if (in_tour[in]) {
                    continue;
                }
                if (in == prob.source() || in == prob.target()) {
                    continue;
                }

                if (!remaining_cap.fits_swap(prob, out, in, kLsEpsImprove)) {
                    continue;
                }

                const double old_prev = edge_cost(prob, tour[i - 1], out, edge_active);
                const double old_next = edge_cost(prob, out, tour[i + 1], edge_active);
                const double new_prev = edge_cost(prob, tour[i - 1], in, edge_active);
                const double new_next = edge_cost(prob, in, tour[i + 1], edge_active);
                if (old_prev > kBigEdgeCost || old_next > kBigEdgeCost || new_prev > kBigEdgeCost ||
                    new_next > kBigEdgeCost) {
                    continue;
                }

                const double delta = (new_prev + new_next - old_prev - old_next) -
                                     (prob.profit(in) - prob.profit(out));
                const bool improves = delta < -kLsEpsImprove;
                const bool tie = rows.active() && !improves && delta <= kLsEpsTie;
                if (!improves && !tie) {
                    continue;
                }
                if (rows.active()) {
                    rows.begin_move();
                    rows.stage_edge(tour[i - 1], out, -1.0);
                    rows.stage_edge(out, tour[i + 1], -1.0);
                    rows.stage_edge(tour[i - 1], in, 1.0);
                    rows.stage_edge(in, tour[i + 1], 1.0);
                    rows.stage_node(out, -1.0);
                    rows.stage_node(in, 1.0);
                    if (!take_staged(improves)) {
                        continue;
                    }
                }
                tour[i] = in;
                in_tour[out] = false;
                in_tour[in] = true;
                remaining_cap.swap(prob, out, in);
                improved = true;
            }
        }
        if (improved || out_of_time) {
            continue;
        }

        // --- Node drop ---
        for (int32_t i = 1; i < len - 1 && len >= min_drop_size && !improved; ++i) {
            int32_t c = tour[i];
            double save = edge_cost(prob, tour[i - 1], c, edge_active) +
                          edge_cost(prob, c, tour[i + 1], edge_active) -
                          edge_cost(prob, tour[i - 1], tour[i + 1], edge_active);
            const bool improves = save - prob.profit(c) > kLsEpsImprove;
            const bool tie = rows.active() && !improves && save > -kBigEdgeCost &&
                             save - prob.profit(c) >= -kLsEpsTie;
            if (!improves && !tie) {
                continue;
            }
            if (rows.active()) {
                rows.begin_move();
                rows.stage_edge(tour[i - 1], c, -1.0);
                rows.stage_edge(c, tour[i + 1], -1.0);
                rows.stage_edge(tour[i - 1], tour[i + 1], 1.0);
                rows.stage_node(c, -1.0);
                if (!take_staged(improves)) {
                    continue;
                }
            }
            tour.erase(tour.begin() + i);
            in_tour[c] = false;
            remaining_cap.give(prob, c);
            improved = true;
        }
        if (improved) {
            continue;
        }

        // --- Node add ---
        if (rows.active()) {
            improved = add_best_ranked(prob, tour, in_tour, remaining_cap, rows, edge_active);
        }
        for (int32_t c = 0; c < n && !improved && !rows.active() && !past_deadline(); ++c) {
            if (in_tour[c]) {
                continue;
            }
            if (!remaining_cap.fits(prob, c)) {
                continue;
            }

            double best_delta = kLsEpsImprove;
            size_t best_pos = 0;

            for (size_t pos = 1; pos < tour.size(); ++pos) {
                double cost_pc = edge_cost(prob, tour[pos - 1], c, edge_active);
                double cost_cn = edge_cost(prob, c, tour[pos], edge_active);
                if (cost_pc > kBigEdgeCost || cost_cn > kBigEdgeCost) {
                    continue;
                }
                double cost_pn = edge_cost(prob, tour[pos - 1], tour[pos], edge_active);
                if (cost_pn > kBigEdgeCost) {
                    cost_pn = 0.0;
                }

                double delta = cost_pc + cost_cn - cost_pn - prob.profit(c);
                if (delta < best_delta) {
                    best_delta = delta;
                    best_pos = pos;
                }
            }

            if (best_pos > 0) {
                tour.insert(tour.begin() + static_cast<ptrdiff_t>(best_pos), c);
                in_tour[c] = true;
                remaining_cap.take(prob, c);
                improved = true;
            }
        }

        if (!improved) {
            break;
        }
    }
    return iterations;
}

bool init_seed_state(const Problem& prob, std::span<const int32_t> tour, std::vector<bool>& in_tour,
                     Residual& remaining_cap) {
    const int32_t n = prob.num_nodes();
    const int32_t source = prob.source();
    const int32_t target = prob.target();
    in_tour.assign(static_cast<size_t>(n), false);
    for (int32_t v : tour) {
        if (v < 0 || v >= n) {
            return false;
        }
        in_tour[v] = true;
    }

    remaining_cap = Residual(prob);
    if (!remaining_cap.at_least(-kLsEpsImprove)) {
        return false;
    }

    for (size_t i = 1; i + 1 < tour.size(); ++i) {
        const int32_t v = tour[i];
        if (v != source && v != target) {
            remaining_cap.take(prob, v);
        }
    }
    return remaining_cap.at_least(-kLsEpsImprove) &&
           EdgeRowSlack(prob, tour).feasible(kLsEpsImprove);
}

bool perturb_swap_kick(const Problem& prob, std::vector<int32_t>& tour, std::vector<bool>& in_tour,
                       Residual& remaining_cap, const std::vector<bool>& edge_active,
                       int32_t start_index, int32_t round_index) {
    const int32_t n = prob.num_nodes();
    const int32_t source = prob.source();
    const int32_t target = prob.target();
    const auto len = static_cast<int32_t>(tour.size());

    std::vector<int32_t> in_positions;
    in_positions.reserve(tour.size());
    for (int32_t pos = 1; pos + 1 < len; ++pos) {
        const int32_t v = tour[pos];
        if (v == source || v == target) {
            continue;
        }
        in_positions.push_back(pos);
    }
    if (in_positions.empty()) {
        return false;
    }

    std::vector<int32_t> out_nodes;
    out_nodes.reserve(static_cast<size_t>(n));
    for (int32_t c = 0; c < n; ++c) {
        if (in_tour[c]) {
            continue;
        }
        if (c == source || c == target) {
            continue;
        }
        out_nodes.push_back(c);
    }
    if (out_nodes.empty()) {
        return false;
    }

    EdgeRowSlack rows(prob, tour);
    for (int32_t trial = 0; trial < kKickTrials; ++trial) {
        const uint64_t key =
            deterministic_kick_key(start_index, round_index, trial, 0xd1b54a32d192ed03ull);
        const int32_t pos =
            in_positions[static_cast<size_t>(key % static_cast<uint64_t>(in_positions.size()))];
        const int32_t in =
            out_nodes[static_cast<size_t>((key >> 32) % static_cast<uint64_t>(out_nodes.size()))];
        const int32_t out = tour[pos];

        if (!remaining_cap.fits_swap(prob, out, in, kLsEpsImprove)) {
            continue;
        }

        const double c1 = edge_cost(prob, tour[pos - 1], in, edge_active);
        const double c2 = edge_cost(prob, in, tour[pos + 1], edge_active);
        if (c1 > kBigEdgeCost || c2 > kBigEdgeCost) {
            continue;
        }
        if (rows.active()) {
            rows.begin_move();
            rows.stage_edge(tour[pos - 1], out, -1.0);
            rows.stage_edge(out, tour[pos + 1], -1.0);
            rows.stage_edge(tour[pos - 1], in, 1.0);
            rows.stage_edge(in, tour[pos + 1], 1.0);
            rows.stage_node(out, -1.0);
            rows.stage_node(in, 1.0);
            if (!rows.move_fits(kLsEpsImprove)) {
                continue;
            }
        }

        tour[pos] = in;
        in_tour[out] = false;
        in_tour[in] = true;
        remaining_cap.swap(prob, out, in);
        return true;
    }
    return false;
}

bool perturb_relocate_kick(const Problem& prob, std::vector<int32_t>& tour,
                           const std::vector<bool>& edge_active, int32_t start_index,
                           int32_t round_index) {
    const auto len = static_cast<int32_t>(tour.size());
    if (len <= 3) {
        return false;
    }
    const int32_t interior_count = len - 2;

    for (int32_t trial = 0; trial < kKickTrials; ++trial) {
        const uint64_t key =
            deterministic_kick_key(start_index, round_index, trial, 0x94d049bb133111ebull);
        const int32_t from = 1 + static_cast<int32_t>(key % static_cast<uint64_t>(interior_count));
        const int32_t to = 1 + static_cast<int32_t>((key >> 32) % static_cast<uint64_t>(len - 1));
        if (to == from || to == from + 1) {
            continue;
        }

        std::vector<int32_t> moved = tour;
        const int32_t node = moved[from];
        moved.erase(moved.begin() + from);
        const int32_t ins = (to > from) ? to - 1 : to;
        moved.insert(moved.begin() + ins, node);
        if (!seed_uses_active_edges(prob, moved, edge_active)) {
            continue;
        }
        if (!EdgeRowSlack(prob, moved).feasible(kLsEpsImprove)) {
            continue;
        }

        tour = std::move(moved);
        return true;
    }
    return false;
}

std::pair<std::vector<int32_t>, double> single_restart(
    const Problem& prob, const std::vector<int32_t>& customers, const std::vector<int32_t>& order,
    const std::vector<bool>& edge_active, std::chrono::steady_clock::time_point deadline) {
    const int32_t n = prob.num_nodes();
    const int32_t source = prob.source();
    const int32_t target = prob.target();
    const bool is_tour = prob.is_tour();

    // Initialize: tour for closed loop, path for open s-t
    std::vector<int32_t> tour;
    std::vector<bool> in_tour(n, false);
    if (is_tour) {
        tour = {source, source};
        in_tour[source] = true;
    } else {
        tour = {source, target};
        in_tour[source] = true;
        in_tour[target] = true;
    }
    // Mandatory endpoints consume capacity too: depot once for tours,
    // source+target for paths.
    Residual remaining_cap(prob);
    if (!remaining_cap.at_least(0.0)) {
        return {std::move(tour), kNoSolution};
    }

    greedy_insert(prob, tour, in_tour, remaining_cap, order, edge_active);

    // Ensure enough nodes for a valid solution.
    // Tour allows [depot, customer, depot] because depot-incident x_e can be 2.
    // Path needs >= 2 elements [source, target].
    int32_t min_valid_size = is_tour ? 3 : 2;
    int32_t min_construction_size = 2;

    while (static_cast<int32_t>(tour.size()) <= min_construction_size && !customers.empty()) {
        // Only positions that keep the edge rows (#244); every one without.
        EdgeRowSlack rows(prob, tour);
        auto keeps_rows = [&](size_t pos, int32_t c) {
            if (!rows.active()) {
                return true;
            }
            rows.begin_move();
            rows.stage_edge(tour[pos], tour[pos + 1], -1.0);
            rows.stage_edge(tour[pos], c, 1.0);
            rows.stage_edge(c, tour[pos + 1], 1.0);
            rows.stage_node(c, 1.0);
            return rows.move_fits(kLsEpsImprove);
        };
        double bd = std::numeric_limits<double>::max();
        int32_t bn = -1;
        for (int32_t c : customers) {
            if (in_tour[c]) {
                continue;
            }
            if (!remaining_cap.fits(prob, c)) {
                continue;
            }
            double best_delta = std::numeric_limits<double>::max();
            for (size_t pos = 0; pos + 1 < tour.size(); ++pos) {
                if (!keeps_rows(pos, c)) {
                    continue;
                }
                double delta = edge_cost(prob, tour[pos], c, edge_active) +
                               edge_cost(prob, c, tour[pos + 1], edge_active) -
                               edge_cost(prob, tour[pos], tour[pos + 1], edge_active) -
                               prob.profit(c);
                best_delta = std::min(delta, best_delta);
            }
            if (best_delta < bd) {
                bd = best_delta;
                bn = c;
            }
        }
        if (bn < 0) {
            break;
        }
        size_t best_pos = 1;
        double best_delta = std::numeric_limits<double>::max();
        for (size_t pos = 0; pos + 1 < tour.size(); ++pos) {
            if (!keeps_rows(pos, bn)) {
                continue;
            }
            double delta = edge_cost(prob, tour[pos], bn, edge_active) +
                           edge_cost(prob, bn, tour[pos + 1], edge_active) -
                           edge_cost(prob, tour[pos], tour[pos + 1], edge_active);
            if (delta < best_delta) {
                best_delta = delta;
                best_pos = pos + 1;
            }
        }
        tour.insert(tour.begin() + static_cast<ptrdiff_t>(best_pos), bn);
        in_tour[bn] = true;
        remaining_cap.take(prob, bn);
    }

    if (tour.size() > 2) {
        local_search(prob, tour, in_tour, remaining_cap, edge_active, kDefaultLsMaxIterPerStart,
                     deadline);
    }

    // The start [source, target] of a path, when nothing that fits came in
    // (as under edge rows, #244), may break an edge row: it is then no
    // solution.
    double obj = (static_cast<int32_t>(tour.size()) >= min_valid_size &&
                  EdgeRowSlack(prob, tour).feasible(kLsEpsImprove))
                     ? tour_objective(prob, tour)
                     : kNoSolution;
    return {std::move(tour), obj};
}

std::vector<int32_t> fallback_feasible(const Problem& prob, const std::vector<bool>& edge_active) {
    const int32_t n = prob.num_nodes();
    const int32_t source = prob.source();
    const int32_t target = prob.target();
    const bool is_tour = prob.is_tour();

    const Residual remaining_cap(prob);
    if (!remaining_cap.at_least(0.0)) {
        return {};
    }

    constexpr double kBig = 1e15;
    if (is_tour) {
        int32_t best = -1;
        double best_obj = kNoSolution;
        for (int32_t c = 0; c < n; ++c) {
            if (c == source) {
                continue;
            }
            if (!remaining_cap.fits(prob, c)) {
                continue;
            }
            const double c1 = edge_cost(prob, source, c, edge_active);
            const double c2 = edge_cost(prob, c, source, edge_active);
            if (c1 > kBig || c2 > kBig) {
                continue;
            }
            const std::vector<int32_t> cand = {source, c, source};
            if (!EdgeRowSlack(prob, cand).feasible(kLsEpsImprove)) {
                continue;
            }
            const double obj = tour_objective(prob, cand);
            if (obj < best_obj) {
                best_obj = obj;
                best = c;
            }
        }
        if (best >= 0) {
            return {source, best, source};
        }
        return {};
    }

    const double direct = edge_cost(prob, source, target, edge_active);
    if (direct <= kBig &&
        EdgeRowSlack(prob, std::vector<int32_t>{source, target}).feasible(kLsEpsImprove)) {
        return {source, target};
    }

    int32_t best = -1;
    double best_obj = kNoSolution;
    for (int32_t c = 0; c < n; ++c) {
        if (c == source || c == target) {
            continue;
        }
        if (!remaining_cap.fits(prob, c)) {
            continue;
        }
        const double c1 = edge_cost(prob, source, c, edge_active);
        const double c2 = edge_cost(prob, c, target, edge_active);
        if (c1 > kBig || c2 > kBig) {
            continue;
        }
        const std::vector<int32_t> cand = {source, c, target};
        if (!EdgeRowSlack(prob, cand).feasible(kLsEpsImprove)) {
            continue;
        }
        const double obj = tour_objective(prob, cand);
        if (obj < best_obj) {
            best_obj = obj;
            best = c;
        }
    }
    if (best >= 0) {
        return {source, best, target};
    }
    return {};
}

std::vector<TourCandidate> enumerate_small_seed_candidates(const Problem& prob,
                                                           const std::vector<int32_t>& customers,
                                                           const std::vector<bool>& edge_active) {
    const int32_t source = prob.source();
    const int32_t target = prob.target();
    const bool is_tour = prob.is_tour();

    const Residual base_remaining(prob);
    if (!base_remaining.at_least(0.0)) {
        return {};
    }
    const int32_t num_rows = prob.num_capacities();

    std::vector<TourCandidate> candidates;
    candidates.reserve(static_cast<size_t>(customers.size()) * customers.size());

    // The seed's customers a and b (-1 for none) fit under every row.
    auto seed_fits = [&](int32_t a, int32_t b) {
        for (int32_t k = 0; k < num_rows; ++k) {
            double used = 0.0;
            if (a >= 0) {
                used = prob.demand(k, a);
            }
            if (b >= 0) {
                used += prob.demand(k, b);
            }
            if (used > base_remaining[k] + 1e-9) {
                return false;
            }
        }
        return true;
    };

    auto try_seed = [&](std::vector<int32_t> seed, bool fits) {
        if (!fits) {
            return;
        }
        if (!seed_uses_active_edges(prob, seed, edge_active)) {
            return;
        }
        if (!EdgeRowSlack(prob, seed).feasible(kLsEpsImprove)) {
            return;
        }
        candidates.push_back(TourCandidate{.tour = std::move(seed), .objective = kNoSolution});
    };

    // Path-only zero-customer seed.
    if (!is_tour) {
        try_seed({source, target}, seed_fits(-1, -1));
    }

    // All single-customer seeds.
    for (int32_t c : customers) {
        const bool fits = seed_fits(c, -1);
        if (is_tour) {
            try_seed({source, c, source}, fits);
        } else {
            try_seed({source, c, target}, fits);
        }
    }

    // All two-customer seeds.
    for (size_t i = 0; i < customers.size(); ++i) {
        const int32_t a = customers[i];
        for (size_t j = i + 1; j < customers.size(); ++j) {
            const int32_t b = customers[j];
            const bool fits = seed_fits(a, b);
            if (is_tour) {
                try_seed({source, a, b, source}, fits);
                try_seed({source, b, a, source}, fits);
            } else {
                try_seed({source, a, b, target}, fits);
                try_seed({source, b, a, target}, fits);
            }
        }
    }

    for (auto& cand : candidates) {
        cand.objective = tour_objective(prob, cand.tour);
    }
    std::ranges::stable_sort(candidates, [](const TourCandidate& a, const TourCandidate& b) {
        if (std::abs(a.objective - b.objective) > 1e-12) {
            return a.objective < b.objective;
        }
        return a.tour < b.tour;
    });
    return candidates;
}

bool route_keeps_rows(const Problem& prob, std::span<const int32_t> tour) {
    if (!seed_uses_active_edges(prob, tour)) {
        return false;
    }
    if (prob.num_edge_rows() == 0) {
        return true;
    }
    // The columns validate_tour_or_throw builds, judged by the same
    // Problem::satisfies_edge_rows: the two cannot disagree (#244).
    const auto& g = prob.graph();
    std::vector<double> x_values(static_cast<size_t>(prob.num_edges()), 0.0);
    std::vector<double> y_values(static_cast<size_t>(prob.num_nodes()), 0.0);
    for (size_t i = 0; i + 1 < tour.size(); ++i) {
        x_values[static_cast<size_t>(find_edge(g, tour[i], tour[i + 1]))] += 1.0;
    }
    for (const int32_t v : tour) {
        y_values[static_cast<size_t>(v)] = 1.0;
    }
    return prob.satisfies_edge_rows(x_values, y_values);
}

void validate_tour_or_throw(const Problem& prob, std::span<const int32_t> tour) {
    const auto& g = prob.graph();
    const int32_t m = prob.num_edges();
    const int32_t n = prob.num_nodes();
    const int32_t source = prob.source();
    const int32_t target = prob.target();
    const int32_t min_valid_size = prob.is_tour() ? 3 : 2;

    if (static_cast<int32_t>(tour.size()) < min_valid_size) {
        throw std::runtime_error("Heuristic produced invalid route: too short");
    }
    if (tour.front() != source || tour.back() != target) {
        throw std::runtime_error("Heuristic produced invalid route: wrong endpoints");
    }

    std::vector<bool> seen(static_cast<size_t>(n), false);
    for (size_t i = 0; i < tour.size(); ++i) {
        const int32_t v = tour[i];
        if (v < 0 || v >= n) {
            throw std::runtime_error("Heuristic produced invalid route: node id out of bounds");
        }
        if (i > 0 && i + 1 < tour.size()) {
            if (v == source || v == target) {
                throw std::runtime_error(
                    "Heuristic produced invalid route: endpoint inside route interior");
            }
            if (seen[static_cast<size_t>(v)]) {
                throw std::runtime_error("Heuristic produced invalid route: repeated customer");
            }
            seen[static_cast<size_t>(v)] = true;
        }
    }

    std::vector<double> x_values(static_cast<size_t>(m), 0.0);
    for (size_t i = 0; i + 1 < tour.size(); ++i) {
        const int32_t e = find_edge(g, tour[i], tour[i + 1]);
        if (e < 0) {
            throw std::runtime_error("Heuristic produced invalid route: missing edge in graph");
        }
        x_values[static_cast<size_t>(e)] += 1.0;
    }

    std::vector<double> y_values(static_cast<size_t>(n), 0.0);
    y_values[static_cast<size_t>(source)] = 1.0;
    y_values[static_cast<size_t>(target)] = 1.0;
    for (int32_t v = 0; v < n; ++v) {
        if (seen[static_cast<size_t>(v)]) {
            y_values[static_cast<size_t>(v)] = 1.0;
        }
    }
    for (int32_t k = 0; k < prob.num_capacities(); ++k) {
        double used = prob.demand(k, source);
        if (!prob.is_tour()) {
            used += prob.demand(k, target);
        }
        for (int32_t v = 0; v < n; ++v) {
            if (seen[static_cast<size_t>(v)]) {
                used += prob.demand(k, v);
            }
        }
        if (used > prob.capacity(k) + kLsEpsImprove) {
            throw std::runtime_error("Heuristic produced invalid route: capacity violation");
        }
    }
    // The heuristics keep the edge resource rows (#244).
    if (!prob.satisfies_edge_rows(x_values, y_values)) {
        throw std::runtime_error("Heuristic produced invalid route: edge resource row violation");
    }

    // Reuse the solver's incumbent SEC validator for consistency.
    sep::SeparationOracle oracle(prob);
    if (!oracle.is_feasible(x_values, y_values, 0, m)) {
        throw std::runtime_error("Heuristic produced invalid route: SEC feasibility violation");
    }
}

std::vector<double> tour_to_solution(const Problem& prob, const std::vector<int32_t>& tour) {
    const auto& g = prob.graph();
    const int32_t m = prob.num_edges();
    const int32_t n = prob.num_nodes();
    const int32_t source = prob.source();
    const int32_t target = prob.target();
    int32_t min_valid_size = prob.is_tour() ? 3 : 2;

    validate_tour_or_throw(prob, tour);

    std::vector<double> sol(m + n, 0.0);
    sol[m + source] = 1.0;
    sol[m + target] = 1.0;

    if (static_cast<int32_t>(tour.size()) >= min_valid_size) {
        for (size_t i = 1; i + 1 < tour.size(); ++i) {
            sol[m + tour[i]] = 1.0;
        }
        for (size_t i = 0; i + 1 < tour.size(); ++i) {
            int32_t e = find_edge(g, tour[i], tour[i + 1]);
            if (e >= 0) {
                sol[e] += 1.0;
            }
        }
    }
    return sol;
}

}  // namespace detail

ReducedGraph reduce_lp_threshold(const Problem& prob, std::span<const double> x_lp,
                                 std::span<const double> y_lp, double edge_threshold,
                                 double node_threshold) {
    const auto& g = prob.graph();
    const int32_t m = prob.num_edges();
    const int32_t n = prob.num_nodes();

    ReducedGraph rg;
    rg.edge_active.assign(m, false);
    rg.node_active.assign(n, false);

    // Always activate source and target
    rg.node_active[prob.source()] = true;
    rg.node_active[prob.target()] = true;

    // Activate nodes with high y-value
    for (int32_t i = 0; i < n; ++i) {
        if (y_lp[i] > node_threshold) {
            rg.node_active[i] = true;
        }
    }

    // Activate edges above threshold or incident to active nodes
    for (auto e : g.edges()) {
        int32_t u = g.edge_source(e);
        int32_t v = g.edge_target(e);
        if (x_lp[e] > edge_threshold || (rg.node_active[u] && rg.node_active[v])) {
            rg.edge_active[e] = true;
            rg.node_active[u] = true;
            rg.node_active[v] = true;
        }
    }

    return rg;
}

ReducedGraph reduce_rins(const Problem& prob, std::span<const double> x_lp,
                         std::span<const double> y_lp, std::span<const double> incumbent,
                         double lp_threshold) {
    const auto& g = prob.graph();
    const int32_t m = prob.num_edges();
    const int32_t n = prob.num_nodes();

    // Fall back to Strategy A if no incumbent
    if (incumbent.empty() || static_cast<int>(incumbent.size()) < m + n) {
        return reduce_lp_threshold(prob, x_lp, y_lp);
    }

    ReducedGraph rg;
    rg.edge_active.assign(m, false);
    rg.node_active.assign(n, false);

    rg.node_active[prob.source()] = true;
    rg.node_active[prob.target()] = true;

    // Include edges in incumbent OR fractional in LP
    for (auto e : g.edges()) {
        if (incumbent[e] > 0.5 || x_lp[e] > lp_threshold) {
            rg.edge_active[e] = true;
            rg.node_active[g.edge_source(e)] = true;
            rg.node_active[g.edge_target(e)] = true;
        }
    }

    // Activate nodes from incumbent or LP
    for (int32_t i = 0; i < n; ++i) {
        if (incumbent[m + i] > 0.5 || y_lp[i] > 0.5) {
            rg.node_active[i] = true;
        }
    }

    return rg;
}

ReducedGraph reduce_neighborhood(const Problem& prob, std::span<const double> x_lp,
                                 std::span<const double> y_lp, double seed_threshold) {
    const auto& g = prob.graph();
    const int32_t m = prob.num_edges();
    const int32_t n = prob.num_nodes();

    ReducedGraph rg;
    rg.edge_active.assign(m, false);
    rg.node_active.assign(n, false);

    rg.node_active[prob.source()] = true;
    rg.node_active[prob.target()] = true;

    // Seed nodes: endpoints of edges with x_e > threshold
    for (auto e : g.edges()) {
        if (x_lp[e] > seed_threshold) {
            rg.node_active[g.edge_source(e)] = true;
            rg.node_active[g.edge_target(e)] = true;
        }
    }

    // Activate seed edges + all edges between active node pairs
    for (auto e : g.edges()) {
        int32_t u = g.edge_source(e);
        int32_t v = g.edge_target(e);
        if (x_lp[e] > seed_threshold || (rg.node_active[u] && rg.node_active[v])) {
            rg.edge_active[e] = true;
        }
    }

    return rg;
}

std::vector<bool> build_edge_activity_from_bounds(const Problem& prob,
                                                  std::span<const double> fwd_bounds,
                                                  std::span<const double> bwd_bounds,
                                                  double correction, double upper_bound) {
    const int32_t n = prob.num_nodes();
    const int32_t m = prob.num_edges();
    if (!fwd_bounds.empty() && !bwd_bounds.empty() && fwd_bounds.size() == static_cast<size_t>(n) &&
        bwd_bounds.size() == static_cast<size_t>(n) && std::isfinite(upper_bound)) {
        std::vector<double> fwd_vec(fwd_bounds.begin(), fwd_bounds.end());
        std::vector<double> bwd_vec(bwd_bounds.begin(), bwd_bounds.end());
        auto eliminated =
            preprocess::edge_elimination(prob, fwd_vec, bwd_vec, upper_bound, correction);
        std::vector<bool> edge_active(static_cast<size_t>(m), true);
        int32_t inactive = 0;
        for (int32_t e = 0; e < m; ++e) {
            if (eliminated[e]) {
                edge_active[e] = false;
                inactive++;
            }
        }
        if (inactive > 0) {
            return edge_active;
        }
    }
    return {};
}

ConstructionPool build_construction_pool(const Problem& prob, int max_candidates,
                                         std::span<const double> fwd_bounds,
                                         std::span<const double> bwd_bounds, double correction,
                                         double upper_bound) {
    ConstructionPool pool;
    pool.edge_active =
        build_edge_activity_from_bounds(prob, fwd_bounds, bwd_bounds, correction, upper_bound);

    const int32_t n = prob.num_nodes();
    const int32_t source = prob.source();
    const int32_t target = prob.target();
    std::vector<int32_t> customers;
    for (int32_t i = 0; i < n; ++i) {
        if (i != source && i != target && prob.fits_alone(i)) {
            customers.push_back(i);
        }
    }

    pool.candidates = detail::enumerate_small_seed_candidates(prob, customers, pool.edge_active);
    if (pool.candidates.empty()) {
        auto fallback = detail::fallback_feasible(prob, pool.edge_active);
        if (!fallback.empty()) {
            const double fallback_obj = detail::tour_objective(prob, fallback);
            pool.candidates.push_back(
                detail::TourCandidate{.tour = std::move(fallback), .objective = fallback_obj});
        }
    }
    if (max_candidates > 0 && static_cast<int32_t>(pool.candidates.size()) > max_candidates) {
        pool.candidates.resize(static_cast<size_t>(max_candidates));
    }
    return pool;
}

HeuristicResult run_local_search_from_pool(
    const Problem& prob, const ConstructionPool& pool, int num_starts, int ls_max_iter_per_start,
    int32_t max_workers, const std::vector<bool>& edge_active_override,
    const WarmStartProgressOptions* progress_opts, const WarmStartProgressCallback& progress_cb,
    bool reuse_candidates_for_starts, std::chrono::steady_clock::time_point deadline) {
    if (pool.candidates.empty()) {
        return {{}, detail::kNoSolution};
    }

    const std::vector<bool>& edge_active =
        edge_active_override.empty() ? pool.edge_active : edge_active_override;
    int starts = reuse_candidates_for_starts
                     ? std::max(1, num_starts)
                     : std::clamp(num_starts, 1, static_cast<int>(pool.candidates.size()));
    if (starts <= 0) {
        return {{}, detail::kNoSolution};
    }

    std::vector<detail::TourCandidate> improved(static_cast<size_t>(starts));
    std::atomic<int32_t> next_start{0};
    std::atomic<int32_t> starts_done{0};
    std::atomic<int64_t> ls_iterations_total{0};
    std::atomic<int64_t> ub_improvements{0};
    const bool progress_enabled = static_cast<bool>(progress_cb) && progress_opts != nullptr;
    const int64_t report_every =
        progress_enabled ? std::max<int64_t>(1, progress_opts->report_every_starts) : 0;
    std::atomic<int64_t> next_report_milestone{(progress_enabled && report_every > 0)
                                                   ? report_every
                                                   : std::numeric_limits<int64_t>::max()};
    std::mutex progress_best_mu;
    double progress_best_objective = detail::kNoSolution;
    std::mutex progress_emit_mu;
    int32_t last_emitted_starts = -1;
    const bool has_deadline = deadline != std::chrono::steady_clock::time_point::max();
    auto past_deadline = [&] {
        return has_deadline && std::chrono::steady_clock::now() >= deadline;
    };

    auto build_progress_snapshot = [&](bool final) -> WarmStartProgressSnapshot {
        WarmStartProgressSnapshot snap;
        snap.starts_total = starts;
        snap.starts_done = starts_done.load(std::memory_order_relaxed);
        snap.ls_iterations_total = ls_iterations_total.load(std::memory_order_relaxed);
        snap.ub_improvements = ub_improvements.load(std::memory_order_relaxed);
        {
            std::scoped_lock lock(progress_best_mu);
            snap.best_objective = progress_best_objective;
        }
        snap.final = final;
        return snap;
    };

    auto emit_progress = [&](bool final) {
        if (!progress_enabled) {
            return;
        }
        const auto snap = build_progress_snapshot(final);
        std::scoped_lock lock(progress_emit_mu);
        if (!final && snap.starts_done <= last_emitted_starts) {
            return;
        }
        last_emitted_starts = snap.starts_done;
        progress_cb(snap);
    };

    auto finalize_start = [&](bool ub_improved, int64_t ls_iters_for_start) {
        ls_iterations_total.fetch_add(ls_iters_for_start, std::memory_order_relaxed);
        if (ub_improved) {
            ub_improvements.fetch_add(1, std::memory_order_relaxed);
        }

        const int32_t done_after = starts_done.fetch_add(1, std::memory_order_relaxed) + 1;
        if (done_after > starts) {
            throw std::runtime_error("warm-start local search exceeded requested start count");
        }
        bool periodic_due = false;
        if (progress_enabled && report_every > 0) {
            while (true) {
                int64_t milestone = next_report_milestone.load(std::memory_order_relaxed);
                if (done_after < milestone) {
                    break;
                }
                if (next_report_milestone.compare_exchange_weak(milestone, milestone + report_every,
                                                                std::memory_order_relaxed,
                                                                std::memory_order_relaxed)) {
                    periodic_due = true;
                    break;
                }
            }
        }
        if ((progress_enabled && progress_opts->report_on_ub_improvement && ub_improved) ||
            periodic_due) {
            emit_progress(false);
        }
    };

    const int num_threads = max_workers > 0 ? max_workers : starts;
    parallel::parallel_for(
        0, num_threads,
        [&](int) {
            while (true) {
                if (past_deadline()) {
                    break;  // out of time: no new start (#143)
                }
                const int32_t i = next_start.fetch_add(1, std::memory_order_relaxed);
                if (i >= starts) {
                    break;
                }

                bool ub_improved = false;
                int64_t ls_iters_for_start = 0;
                const int32_t seed_index = reuse_candidates_for_starts
                                               ? (i % static_cast<int32_t>(pool.candidates.size()))
                                               : i;
                const auto& cand = pool.candidates[static_cast<size_t>(seed_index)];
                std::vector<int32_t> tour = cand.tour;
                if (!detail::seed_uses_active_edges(prob, tour, edge_active)) {
                    improved[static_cast<size_t>(i)] = detail::TourCandidate{};
                    finalize_start(false, ls_iters_for_start);
                    continue;
                }

                std::vector<bool> in_tour;
                detail::Residual remaining_cap;
                if (!detail::init_seed_state(prob, tour, in_tour, remaining_cap)) {
                    improved[static_cast<size_t>(i)] = detail::TourCandidate{};
                    finalize_start(false, ls_iters_for_start);
                    continue;
                }

                // Deterministic contract (without a deadline, which stops
                // starts, rounds and local searches at wall-clock time,
                // #143, #262):
                // - fixed move order in local_search()
                // - fixed number of ILS rounds
                // - deterministic kick candidate order derived from (start, round)
                ls_iters_for_start +=
                    detail::local_search(prob, tour, in_tour, remaining_cap, edge_active,
                                         ls_max_iter_per_start, deadline);
                detail::TourCandidate best_local{.tour = tour,
                                                 .objective = detail::tour_objective(prob, tour)};

                for (int32_t round = 0; round < detail::kIlsRounds; ++round) {
                    if (past_deadline()) {
                        break;  // out of time: keep the best tour so far (#143)
                    }
                    std::vector<int32_t> kicked = best_local.tour;
                    std::vector<bool> kicked_in_tour;
                    detail::Residual kicked_remaining_cap;
                    if (!detail::init_seed_state(prob, kicked, kicked_in_tour,
                                                 kicked_remaining_cap)) {
                        break;
                    }
                    if (!detail::perturb_deterministic(prob, kicked, kicked_in_tour,
                                                       kicked_remaining_cap, edge_active, i,
                                                       round)) {
                        continue;
                    }
                    // Recompute state from the perturbed route to keep updates robust.
                    if (!detail::init_seed_state(prob, kicked, kicked_in_tour,
                                                 kicked_remaining_cap)) {
                        continue;
                    }
                    ls_iters_for_start +=
                        detail::local_search(prob, kicked, kicked_in_tour, kicked_remaining_cap,
                                             edge_active, ls_max_iter_per_start, deadline);
                    const double kicked_obj = detail::tour_objective(prob, kicked);
                    if (kicked_obj + detail::kLsEpsTie < best_local.objective ||
                        (std::abs(kicked_obj - best_local.objective) <= detail::kLsEpsTie &&
                         kicked < best_local.tour)) {
                        best_local.tour = std::move(kicked);
                        best_local.objective = kicked_obj;
                    }
                }

                improved[static_cast<size_t>(i)] = std::move(best_local);
                if (std::isfinite(improved[static_cast<size_t>(i)].objective)) {
                    std::scoped_lock lock(progress_best_mu);
                    if (!std::isfinite(progress_best_objective) ||
                        improved[static_cast<size_t>(i)].objective + detail::kLsEpsTie <
                            progress_best_objective) {
                        progress_best_objective = improved[static_cast<size_t>(i)].objective;
                        ub_improved = true;
                    }
                }
                finalize_start(ub_improved, ls_iters_for_start);
            }
        },
        num_threads);
    emit_progress(true);

    detail::TourCandidate best;
    for (const auto& cand : improved) {
        if (cand.tour.empty() || !detail::route_keeps_rows(prob, cand.tour)) {
            continue;
        }
        if (!std::isfinite(best.objective) || cand.objective + detail::kLsEpsTie < best.objective ||
            (std::abs(cand.objective - best.objective) <= detail::kLsEpsTie &&
             cand.tour < best.tour)) {
            best = cand;
        }
    }
    if (best.tour.empty()) {
        return {{}, detail::kNoSolution};
    }
    return {detail::tour_to_solution(prob, best.tour), best.objective};
}

HeuristicResult build_initial_solution(const Problem& prob, int num_restarts, double time_budget_ms,
                                       std::span<const double> fwd_bounds,
                                       std::span<const double> bwd_bounds, double correction,
                                       double upper_bound, int32_t max_workers) {
    (void)time_budget_ms;  // deterministic-only workflow

    const auto candidate_cap =
        std::max<int32_t>({1, num_restarts, (max_workers > 0 ? max_workers : 1)});
    auto pool = build_construction_pool(prob, candidate_cap, fwd_bounds, bwd_bounds, correction,
                                        upper_bound);
    auto construction = best_construction_solution(prob, pool);

    const int32_t ls_starts = std::min<int32_t>(
        candidate_cap, std::max<int32_t>(1, max_workers > 0 ? max_workers : num_restarts));
    auto improved =
        run_local_search_from_pool(prob, pool, ls_starts, kDefaultLsMaxIterPerStart, max_workers);

    if (improved.col_values.empty() || improved.objective > construction.objective + 1e-12) {
        return construction;
    }
    return improved;
}

HeuristicResult lp_guided_heuristic(const Problem& prob, std::span<const double> x_lp,
                                    std::span<const double> y_lp, std::span<const double> incumbent,
                                    double time_budget_ms, int strategy, int max_restarts,
                                    uint32_t restart_seed, double lpg_edge_threshold,
                                    double lpg_node_threshold, double lpg_lp_threshold,
                                    double lpg_seed_threshold, int32_t num_threads,
                                    std::chrono::steady_clock::time_point solve_deadline) {
    const int32_t n = prob.num_nodes();
    const int32_t source = prob.source();
    const int32_t target = prob.target();
    // A positive budget is a deadline from this call on: no restart starts,
    // and no ILS round, once it has passed, and a local search under way
    // stops (as run_local_search_from_pool, #143, #262); so does the solve's
    // deadline (#260), whichever comes first.
    // Without either (budget 0, the default, and no time limit) the work is
    // fixed and the result deterministic (#217). A budget past kMaxBudgetMs
    // (about 30 years), whose deadline the clock could not hold, is no limit
    // either.
    constexpr double kMaxBudgetMs = 1e12;
    const auto call_start = std::chrono::steady_clock::now();
    const bool has_budget = time_budget_ms > 0.0 && time_budget_ms < kMaxBudgetMs;
    const auto budget_deadline =
        has_budget ? call_start + std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                                      std::chrono::duration<double, std::milli>(time_budget_ms))
                   : std::chrono::steady_clock::time_point::max();
    const auto deadline = std::min(budget_deadline, solve_deadline);
    const bool has_deadline = deadline != std::chrono::steady_clock::time_point::max();
    auto past_deadline = [&] {
        return has_deadline && std::chrono::steady_clock::now() >= deadline;
    };

    // Build reduced graphs for selected strategies
    std::vector<ReducedGraph> graphs;
    if (strategy == 0 || strategy == 1) {
        graphs.push_back(
            reduce_lp_threshold(prob, x_lp, y_lp, lpg_edge_threshold, lpg_node_threshold));
    }
    if (strategy == 0 || strategy == 2) {
        graphs.push_back(reduce_rins(prob, x_lp, y_lp, incumbent, lpg_lp_threshold));
    }
    if (strategy == 0 || strategy == 3) {
        graphs.push_back(reduce_neighborhood(prob, x_lp, y_lp, lpg_seed_threshold));
    }

    std::vector<const ReducedGraph*> strategies;
    strategies.reserve(graphs.size());
    for (auto& g : graphs) {
        strategies.push_back(&g);
    }
    const int num_strategies = static_cast<int>(strategies.size());
    if (num_strategies == 0) {
        return {{}, detail::kNoSolution};
    }

    // Build customer lists per strategy (only active nodes)
    std::vector<std::vector<int32_t>> strategy_customers(num_strategies);
    for (int s = 0; s < num_strategies; ++s) {
        for (int32_t i = 0; i < n; ++i) {
            if (i != source && i != target && strategies[s]->node_active[i] && prob.fits_alone(i)) {
                strategy_customers[s].push_back(i);
            }
        }
    }

    // LP-weighted ordering: sort by y_lp descending, breaking ties by
    // profit/demand
    auto make_lp_order = [&](const std::vector<int32_t>& customers) {
        auto order = customers;
        std::ranges::sort(order, [&](int32_t a, int32_t b) {
            if (std::abs(y_lp[a] - y_lp[b]) > 1e-6) {
                return y_lp[a] > y_lp[b];
            }
            double ra = prob.demand(a) > 0 ? prob.profit(a) / prob.demand(a) : prob.profit(a);
            double rb = prob.demand(b) > 0 ? prob.profit(b) / prob.demand(b) : prob.profit(b);
            return ra > rb;
        });
        return order;
    };

    const int restart_target = (max_restarts > 0) ? max_restarts : std::max(1, 8 * num_strategies);
    int total_restarts = restart_target;
    if (total_restarts <= 0) {
        return {{}, detail::kNoSolution};
    }

    struct RestartResult {
        std::vector<int32_t> tour;
        double obj = detail::kNoSolution;
    };
    std::vector<RestartResult> results(static_cast<size_t>(total_restarts));

    parallel::parallel_for(
        0, total_restarts,
        [&](int r) {
            if (past_deadline()) {
                return;  // out of time: no new restart (#217)
            }
            const int strat = r % num_strategies;
            const auto& customers = strategy_customers[strat];
            const auto& ea = strategies[strat]->edge_active;

            std::vector<int32_t> order;
            if (r < num_strategies) {
                order = make_lp_order(customers);
            } else {
                order = customers;
                std::mt19937 rng(restart_seed + static_cast<uint32_t>(r));
                std::shuffle(order.begin(), order.end(), rng);
            }

            auto [tour, obj] = detail::single_restart(prob, customers, order, ea, deadline);
            if (tour.empty() || !std::isfinite(obj)) {
                results[static_cast<size_t>(r)] = {std::move(tour), obj};
                return;
            }

            detail::TourCandidate best_local{.tour = std::move(tour), .objective = obj};

            const auto ils_start = static_cast<int32_t>(restart_seed + static_cast<uint32_t>(r));
            for (int32_t round = 0; round < detail::kIlsRounds; ++round) {
                if (past_deadline()) {
                    break;  // out of time: keep the best tour so far (#217)
                }
                std::vector<int32_t> kicked = best_local.tour;
                std::vector<bool> kicked_in_tour;
                detail::Residual kicked_remaining_cap;
                if (!detail::init_seed_state(prob, kicked, kicked_in_tour, kicked_remaining_cap)) {
                    break;
                }
                if (!detail::perturb_deterministic(prob, kicked, kicked_in_tour,
                                                   kicked_remaining_cap, ea, ils_start, round)) {
                    continue;
                }
                // Recompute state from perturbed route before local search.
                if (!detail::init_seed_state(prob, kicked, kicked_in_tour, kicked_remaining_cap)) {
                    continue;
                }
                detail::local_search(prob, kicked, kicked_in_tour, kicked_remaining_cap, ea,
                                     kDefaultLsMaxIterPerStart, deadline);
                const double kicked_obj = detail::tour_objective(prob, kicked);
                if (kicked_obj + detail::kLsEpsTie < best_local.objective ||
                    (std::abs(kicked_obj - best_local.objective) <= detail::kLsEpsTie &&
                     kicked < best_local.tour)) {
                    best_local.tour = std::move(kicked);
                    best_local.objective = kicked_obj;
                }
            }

            results[static_cast<size_t>(r)] = {std::move(best_local.tour), best_local.objective};
        },
        num_threads);

    double best_obj = detail::kNoSolution;
    std::vector<int32_t> best_tour;
    for (int r = 0; r < total_restarts; ++r) {
        const auto& rr = results[static_cast<size_t>(r)];
        if (rr.obj < best_obj && detail::route_keeps_rows(prob, rr.tour)) {
            best_obj = rr.obj;
            best_tour = rr.tour;
        }
    }
    if (best_tour.empty()) {
        return {{}, detail::kNoSolution};
    }
    auto sol = detail::tour_to_solution(prob, best_tour);
    return {std::move(sol), best_obj};
}

}  // namespace cptp::heuristic
