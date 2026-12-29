#include "model/highs_bridge.h"

#include "core/digraph.h"
#include "core/gomory_hu.h"
#include "heuristic/primal_heuristic.h"
#include "lp_data/HighsCallback.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsUserPropagator.h"
#include "mip/HighsUserSeparator.h"
#include "parallel/parallel.h"
#include "preprocess/edge_elimination.h"
#include "preprocess/ng_labeling.h"
#include "preprocess/reachability.h"
#include "sep/cut_cleanup.h"
#include "sep/sec_separator.h"
#include "sep/separation_context.h"
#include "sep/separation_oracle.h"
#include "sep/separator.h"

#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <mutex>
#include <span>
#include <type_traits>

namespace cptp {

namespace {

/// A capacity row enters the model unless Q_k >= kInfiniteCapacity, the
/// "no limit" sentinel. Q_k = 0 is a real limit, as the heuristic and edge
/// elimination already treat it; Problem::build rejects Q_k < 0.
bool capacity_row_bounded(const Problem& prob, int32_t k) {
    return prob.capacity(k) < sep::kInfiniteCapacity;
}

bool should_run_rc_fixing(const RCFixingSettings& settings, bool ub_improved,
                          int64_t ub_improvements, int64_t propagator_calls,
                          bool adaptive_disabled) {
    switch (settings.strategy) {
        case RCFixingStrategy::root_only:
            // Run once when UB first becomes available.
            return ub_improved && ub_improvements == 1;
        case RCFixingStrategy::on_ub_improvement:
            return ub_improved;
        case RCFixingStrategy::periodic:
            return (propagator_calls % settings.periodic_interval) == 0;
        case RCFixingStrategy::adaptive:
            return ub_improved && !adaptive_disabled;
        case RCFixingStrategy::off:
        default:
            return false;
    }
}

/// Threads a callback outside HiGHS's parallel tree search may use, its own
/// included: the solve's `threads` less the HiGHS root tasks (symmetry
/// detection, the analytic centre) pending beside it now, running or about to
/// (#163), and at least its own.
int32_t threads_beside_root_tasks(int32_t threads, const std::atomic<int32_t>& pending_root_tasks) {
    return std::max<int32_t>(1, threads - pending_root_tasks.load(std::memory_order_relaxed));
}

/// Threads a separation or propagation callback may use, its own included
/// (#159): threads_beside_root_tasks, or its own thread alone under HiGHS's
/// parallel tree search, whose workers already use the budget.
int32_t callback_threads(const HighsMipSolver& mipsolver, int32_t threads,
                         const std::atomic<int32_t>& pending_root_tasks) {
    return mipsolver.mipdata_->parallelLockActive()
               ? 1
               : threads_beside_root_tasks(threads, pending_root_tasks);
}

/// True once `deadline` has passed (#268); reads no clock without one.
bool past(std::chrono::steady_clock::time_point deadline) {
    return deadline != std::chrono::steady_clock::time_point::max() &&
           std::chrono::steady_clock::now() >= deadline;
}

}  // namespace

HiGHSBridge::HiGHSBridge(const Problem& prob, Highs& highs, Logger& logger, double frac_tol)
    : prob_(prob),
      highs_(highs),
      logger_(logger),
      num_edges_(prob.num_edges()),
      num_nodes_(prob.num_nodes()),
      frac_tol_(frac_tol),

      cached_x_lp_(std::make_shared<std::vector<double>>()),
      cached_y_lp_(std::make_shared<std::vector<double>>()),
      lp_cache_mutex_(std::make_shared<std::mutex>()),
      stats_(std::make_shared<CallbackStats>()) {
    // Integral feasibility: tight but not zero to avoid rejecting
    // valid solutions due to floating-point noise in LP values.
    // Fractional separation uses a looser tolerance (default 1e-2).
}

HiGHSBridge::~HiGHSBridge() {
    HighsUserSeparator::clearCallback();
    HighsUserPropagator::clearCallback();
}

void HiGHSBridge::add_separator(std::unique_ptr<sep::Separator> sep) {
    if (sep) {
        separator_stats_.try_emplace(sep->name(), SeparatorStats{});
    }
    separators_.push_back(std::move(sep));
}

void HiGHSBridge::build_formulation() {
    const auto& graph = prob_.graph();
    const int32_t n = num_nodes_;
    const int32_t m = num_edges_;
    const int total_vars = m + n;

    std::vector<double> col_cost(total_vars, 0.0);
    std::vector<double> col_lower(total_vars, 0.0);
    std::vector<double> col_upper(total_vars, 1.0);

    // Tour mode: depot-incident edges allow x_e ∈ {0,1,2} to permit 2-node tours
    // (Jepsen et al. 2014, standard CPTP/CVRP formulation)
    if (prob_.is_tour()) {
        for (auto e : graph.incident_edges(prob_.source())) {
            col_upper[e] = 2.0;
        }
    }

    // Fix source and target y variables to 1 via bounds
    col_lower[m + prob_.source()] = 1.0;
    col_lower[m + prob_.target()] = 1.0;

    // Fix unreachable nodes: demand-reachability preprocessing, per bounded
    // capacity row (unreachable under one row is unreachable under all).
    for (int32_t k = 0; k < prob_.num_capacities(); ++k) {
        if (!capacity_row_bounded(prob_, k)) {
            continue;
        }
        auto reachable = preprocess::demand_reachability(prob_, k);
        for (int32_t i = 0; i < n; ++i) {
            if (!reachable[i] && i != prob_.source() && i != prob_.target()) {
                col_upper[m + i] = 0.0;
                for (auto e : graph.incident_edges(i)) {
                    col_upper[e] = 0.0;
                }
            }
        }
    }

    // Optional fixed-y assignments supplied by the caller.
    if (!fixed_y_.empty() && fixed_y_.size() == static_cast<size_t>(n)) {
        for (int32_t i = 0; i < n; ++i) {
            if (i == prob_.source() || i == prob_.target()) {
                continue;
            }
            const int8_t fix = fixed_y_[static_cast<size_t>(i)];
            if (fix == 0) {
                col_upper[m + i] = 0.0;
                for (auto e : graph.incident_edges(i)) {
                    col_upper[e] = 0.0;
                }
            } else if (fix == 1) {
                col_lower[m + i] = 1.0;
            }
        }
    }

    // Edge elimination: capacity-aware labeling bounds (staged preprocessing).
    if (edge_elimination_enabled_ && upper_bound_ < std::numeric_limits<double>::infinity() &&
        !fwd_bounds_.empty() && !bwd_bounds_.empty()) {
        auto eliminated = preprocess::edge_elimination(prob_, fwd_bounds_, bwd_bounds_,
                                                       upper_bound_, correction_);
        if (!edge_lb_.empty()) {
            const auto by_edge = preprocess::edge_elimination(prob_, edge_lb_, upper_bound_);
            for (size_t e = 0; e < eliminated.size(); ++e) {
                eliminated[e] = eliminated[e] || by_edge[e];
            }
        }
        int32_t edge_elim_count = 0;
        for (auto e : graph.edges()) {
            if (eliminated[e] && col_upper[e] > 0.0) {
                col_upper[e] = 0.0;
                edge_elim_count++;
            }
        }
        // Also eliminate nodes where all incident edges are eliminated
        int32_t node_elim_count = 0;
        if (edge_elimination_nodes_) {
            for (int32_t i = 0; i < n; ++i) {
                if (i == prob_.source() || i == prob_.target() || col_upper[m + i] == 0.0) {
                    continue;
                }
                bool all_eliminated = true;
                for (auto e : graph.incident_edges(i)) {
                    if (col_upper[e] > 0.0) {
                        all_eliminated = false;
                        break;
                    }
                }
                if (all_eliminated) {
                    col_upper[m + i] = 0.0;
                    node_elim_count++;
                }
            }
        }
        if (edge_elim_count > 0 || node_elim_count > 0) {
            logger_.log("Edge elimination: {}/{} edges, {}/{} nodes fixed to 0", edge_elim_count, m,
                        node_elim_count, n - 1);
        }
    }

    // Objective: max sum(profit_i * y_i) - sum(cost_e * x_e)
    // HiGHS minimizes: min sum(cost_e * x_e) - sum(profit_i * y_i)
    for (auto e : graph.edges()) {
        col_cost[e] = prob_.edge_cost(e);
    }
    for (int32_t i = 0; i < n; ++i) {
        col_cost[m + i] = -prob_.profit(i);
    }

    // Check if all objective coefficients are integer-valued.
    obj_is_integer_ =
        std::ranges::all_of(col_cost, [](double c) { return std::abs(c - std::round(c)) < 1e-9; });

    // Add columns with costs
    for (int i = 0; i < total_vars; ++i) {
        highs_.addCol(col_cost[i], col_lower[i], col_upper[i], 0, nullptr, nullptr);
    }

    // Set integer types
    for (int i = 0; i < total_vars; ++i) {
        highs_.changeColIntegrality(i, HighsVarType::kInteger);
    }

    highs_.changeObjectiveSense(ObjSense::kMinimize);

    // 1. Degree constraints
    // Tour (source == target): sum x_e = 2*y_i for all nodes
    // Path (source != target): sum x_e = y_i for source/target (degree 1),
    //                          sum x_e = 2*y_i for intermediates (degree 2)
    for (int32_t i = 0; i < n; ++i) {
        std::vector<int> indices;
        std::vector<double> values;
        for (auto e : graph.incident_edges(i)) {
            indices.push_back(e);
            values.push_back(1.0);
        }
        bool is_terminal = !prob_.is_tour() && (i == prob_.source() || i == prob_.target());
        indices.push_back(m + i);
        values.push_back(is_terminal ? -1.0 : -2.0);
        highs_.addRow(0.0, 0.0, static_cast<int>(indices.size()), indices.data(), values.data());
    }

    // 2. Capacity constraints: sum(demand^k_i * y_i) <= Q_k, one row per k
    for (int32_t k = 0; k < prob_.num_capacities(); ++k) {
        if (!capacity_row_bounded(prob_, k)) {
            continue;
        }
        std::vector<int> indices;
        std::vector<double> values;
        for (int32_t i = 0; i < n; ++i) {
            double d = prob_.demand(k, i);
            // Problem::build rejects d < 0 (#95), so this only drops zeros.
            if (d > 0) {
                indices.push_back(m + i);
                values.push_back(d);
            }
        }
        if (!indices.empty()) {
            highs_.addRow(-kHighsInf, prob_.capacity(k), static_cast<int>(indices.size()),
                          indices.data(), values.data());
        }
    }

    // 3. Edge resource rows: sum(l^r_e * x_e) + sum(a^r_i * y_i) <= L_r, one per
    // limited row r. The cuts, labeling bounds and fixing ignore them, so
    // they act on a relaxation.
    for (const auto& row : prob_.edge_rows()) {
        if (row.limit >= kNoEdgeRowLimit) {
            continue;
        }
        std::vector<int> indices;
        std::vector<double> values;
        for (auto e : graph.edges()) {
            // Problem::build rejects amounts < 0, so this only drops zeros.
            if (row.edge_amounts[e] > 0) {
                indices.push_back(e);
                values.push_back(row.edge_amounts[e]);
            }
        }
        for (int32_t i = 0; i < n; ++i) {
            if (row.node_amounts[i] > 0) {
                indices.push_back(m + i);
                values.push_back(row.node_amounts[i]);
            }
        }
        // A row HiGHS refuses (an amount at or above its large_matrix_value)
        // would be left out of the model silently, so it is an error.
        if (!indices.empty() &&
            highs_.addRow(-kHighsInf, row.limit, static_cast<int>(indices.size()), indices.data(),
                          values.data()) == HighsStatus::kError) {
            throw std::invalid_argument("HiGHS refused an edge resource row: amounts too large");
        }
    }

    // 4. Hyperplane columns: z_h = sum(a_j * y_j), integer in [0, sum a_j],
    // cost 0, so branching on z_h branches on the hyperplane (#137). Every a_j
    // is integer (HyperplaneCandidates drops non-integer demand rows), so z_h
    // is integer at every integer y.
    for (const auto& h : hyperplanes_) {
        double upper = 0.0;
        for (double a : h.values) {
            upper += a;
        }
        const int z = highs_.getNumCol();
        highs_.addCol(0.0, 0.0, upper, 0, nullptr, nullptr);
        highs_.changeColIntegrality(z, HighsVarType::kInteger);
        std::vector<int> indices{z};
        std::vector<double> values{1.0};
        for (size_t j = 0; j < h.indices.size(); ++j) {
            indices.push_back(h.indices[j]);
            values.push_back(-h.values[j]);
        }
        highs_.addRow(0.0, 0.0, static_cast<int>(indices.size()), indices.data(), values.data());
    }
}

void HiGHSBridge::complete_solution(std::vector<double>& sol) const {
    sol.resize(static_cast<size_t>(num_edges_) + static_cast<size_t>(num_nodes_), 0.0);
    for (const auto& h : hyperplanes_) {
        double z = 0.0;
        for (size_t j = 0; j < h.indices.size(); ++j) {
            z += h.values[j] * sol[static_cast<size_t>(h.indices[j])];
        }
        sol.push_back(z);
    }
}

void HiGHSBridge::install_separators() {
    // parse_root_limit_option's encoding is HighsUserHooks's.
    static_assert(HighsUserHooks::kRootLimitHighs == -1);
    static_assert(HighsUserHooks::kRootLimitUnlimited == 0);
    HighsUserSeparator::setRootSeparationLimits(root_sepa_rounds_, root_sepa_stall_);
    // HiGHS's root tasks report themselves pending, whose threads the
    // callbacks leave to them (#163), and running on another thread, which
    // the test's peak count includes.
    HighsUserSeparator::setRootTaskObserver(
        [pending = pending_root_tasks_](int pending_delta, int running_delta) {
            pending->fetch_add(pending_delta, std::memory_order_relaxed);
            if (running_delta != 0) {
                parallel::count_busy_threads(running_delta);
            }
        });

    const bool sec_enabled_for_callbacks =
        std::ranges::any_of(separators_, [](const auto& s) { return s && s->name() == "SEC"; });
    // Capture what the callback needs by pointer/reference.
    // The bridge must outlive the highs.run() call.
    HighsUserSeparator::setCallback([this, sec_enabled_for_callbacks](
                                        const HighsLpRelaxation& lpRelaxation,
                                        HighsCutPool& cutpool, const HighsMipSolver& mipsolver) {
        // Sub-MIPs have a different (presolved) column space.
        // When enabled, expand LP solution via undoPrimal and translate
        // cuts back to reduced space. Only run at the sub-MIP root node
        // to tighten the LP without per-node overhead.
        if (mipsolver.submip) {
            if (!submip_separation_) {
                return;
            }
            if (mipsolver.mipdata_->num_nodes > 0) {
                return;  // root only
            }
        }

        // Past the solve's time limit no round starts, and one that runs
        // across it stops (#268): cuts at a fractional point only tighten the
        // LP. An integer point is the exception: HiGHS may take it for a tour,
        // so the subtour cuts that refuse it are always separated, in full.
        const bool integral = lpRelaxation.getFractionalIntegers().empty();
        if (!integral && past(labeling_deadline_)) {
            return;
        }
        const auto sec_deadline = integral ? preprocess::kNoLabelingDeadline : labeling_deadline_;

        // Amortized separation: skip rounds to reduce overhead
        // (not applied for sub-MIPs — they are short-lived)
        if (!mipsolver.submip) {
            int64_t call = separation_calls_++;
            if (separation_interval_ > 1 && (call % separation_interval_) != 0) {
                return;
            }
        }

        // Separation-phase wall-clock starts here: covers support-graph and
        // Gomory-Hu construction plus the parallel separators and pooling. Only
        // accumulated for the main MIP, at the end of the round.
        const auto sep_t0 = std::chrono::steady_clock::now();

        const auto& sol = lpRelaxation.getSolution();
        const int32_t m = num_edges_;
        const int32_t n = num_nodes_;

        std::vector<double> x_vals(m);
        std::vector<double> y_vals(n);
        // Each top-level column's image in a sub-MIP's columns, for cut
        // translation; empty for the main MIP.
        std::vector<HighsUserSeparator::ColumnImage> column_images;

        if (mipsolver.submip) {
            // Sub-MIP: LP solution is in reduced (presolved) column space.
            // Expand to original space, through every sub-MIP level, so
            // separators see the full model.
            const std::vector<double> expanded =
                HighsUserSeparator::toOriginalSpace(mipsolver, sol.col_value);

            if (static_cast<int32_t>(expanded.size()) < m + n) {
                return;
            }

            std::copy_n(expanded.begin(), m, x_vals.begin());
            std::copy_n(expanded.begin() + m, n, y_vals.begin());

            column_images = HighsUserSeparator::columnImages(mipsolver);
            // An image that disagrees with undoPrimal here comes from a
            // reduction columnImages does not know: treat it as none.
            HighsUserSeparator::clearMismatchedImages(column_images, sol.col_value, expanded, 1e-6);
        } else {
            std::copy_n(sol.col_value.begin(), m, x_vals.begin());
            std::copy_n(sol.col_value.begin() + m, n, y_vals.begin());

            // Cache LP values for heuristic callback
            {
                std::scoped_lock lock(*lp_cache_mutex_);
                *cached_x_lp_ = x_vals;
                *cached_y_lp_ = y_vals;
            }
        }

        // Build support graph once for all separators
        const auto& graph = prob_.graph();
        const double graph_tol = 1e-6;  // for edge inclusion in support graph
        digraph_builder builder(n);
        for (auto e : graph.edges()) {
            double xval = x_vals[e];
            if (xval > graph_tol) {
                int32_t u = graph.edge_source(e);
                int32_t v = graph.edge_target(e);
                builder.add_arc(u, v, xval);
                builder.add_arc(v, u, xval);
            }
        }
        auto [support_graph, capacity] = builder.build();

        // Build Gomory-Hu tree: n-1 max-flows instead of 3*n
        gomory_hu_tree flow_tree(support_graph, capacity, prob_.source(), sec_deadline);
        if (!flow_tree.complete()) {
            return;
        }

        // Thread budget (#159): the separators run on `sep_threads` of it,
        // and the rest, plus the thread it runs on, goes to RCI's candidate
        // loop, the one separator loop that reads ctx.threads. So at most
        // `budget` threads separate at once.
        const int32_t budget = callback_threads(mipsolver, threads_, *pending_root_tasks_);
        const int32_t sep_threads =
            std::clamp(static_cast<int32_t>(separators_.size()), int32_t{1}, budget);

        sep::SeparationContext ctx{
            .problem = prob_,
            .x_values = std::span(x_vals.data(), static_cast<size_t>(m)),
            .y_values = std::span(y_vals.data(), static_cast<size_t>(n)),
            .x_offset = x_offset(),
            .y_offset = y_offset(),
            .tol = frac_tol_,
            .flow_tree = &flow_tree,
            .support_graph = &support_graph,
            .support_capacity = &capacity,
            .upper_bound = mipsolver.mipdata_->upper_limit,
            .all_pairs = std::span<const double>(*all_pairs_),
            .threads = budget - sep_threads + 1,
            .deadline = labeling_deadline_,
        };
        sep::SeparationContext sec_ctx = ctx;
        sec_ctx.deadline = sec_deadline;

        // Bounds for moving a dropped near-zero coefficient to the rhs
        // (#191): the model the MIP solver started from (for a sub-MIP, its
        // presolved one), in the LP's columns. They hold in the whole tree.
        // Only a restart rewrites them (with the global domain's bounds),
        // and not while tree workers run, so a worker reads them without
        // racing updates to the global domain. Read afresh every round.
        static_assert(std::is_same_v<HighsInt, int32_t>);
        const std::span<const double> col_lower(mipsolver.model_->col_lower_);
        const std::span<const double> col_upper(mipsolver.model_->col_upper_);
        const std::span<const double> lp_point(sol.col_value);

        if (mipsolver.submip) {
            if (!sec_enabled_for_callbacks) {
                return;
            }
            // Sub-MIP: only run SEC (lazy constraint) to keep overhead low.
            // Other separators (RCI, Multistar, etc.) add tightening cuts
            // but aren't needed for feasibility in short-lived sub-MIPs.
            sep::SECSeparator sec;
            auto cuts = sec.separate(sec_ctx);
            const auto it_cap = per_separator_max_cuts_.find(sec.name());
            const int32_t max_cuts =
                (it_cap != per_separator_max_cuts_.end()) ? it_cap->second : max_cuts_per_sep_;

            std::ranges::stable_sort(cuts, [](const sep::Cut& a, const sep::Cut& b) {
                return a.violation > b.violation;
            });
            int32_t added = 0;
            if (max_cuts == 0) {
                return;
            }
            for (auto& cut : cuts) {
                if (max_cuts >= 0 && added >= max_cuts) {
                    break;
                }
                // Translate the cut to the sub-MIP's columns (#162): a
                // column presolve fixed moves to the rhs, one a doubleton
                // equation substituted maps onto its partner, and a cut over
                // one with no such image (substituted through several
                // columns, or split) is dropped.
                std::vector<HighsInt> red_idx(cut.indices.begin(), cut.indices.end());
                std::vector<double> red_val(cut.values.begin(), cut.values.end());
                double rhs = cut.rhs;
                if (!HighsUserSeparator::toSolveSpace(column_images, red_idx, red_val, rhs)) {
                    continue;
                }
                // toSolveSpace drops exact zeros only; summing a doubleton
                // pair's terms can leave ~1e-17 instead (#191). The
                // translation keeps the activity at the LP point, so the lost
                // violation is on the separator's scale too.
                const auto lost = sep::drop_near_zero_coefficients(red_idx, red_val, rhs, col_lower,
                                                                   col_upper, lp_point);
                if (!lost || cut.violation - *lost <= frac_tol_) {
                    continue;
                }

                // As on the main MIP: no propagation, since a translated cut
                // may carry fractional coefficients (a doubleton equation's
                // ratio).
                cutpool.addCut(mipsolver, red_idx.data(), red_val.data(),
                               static_cast<HighsInt>(red_idx.size()), rhs,
                               /*integral=*/false,
                               /*propagate=*/false);
                total_cuts_++;
                added++;
            }
        } else {
            // Main MIP: run the separators on `sep_threads` threads, timing
            // each one. Under HiGHS's parallel tree search that is one, so
            // each worker runs its separators one after another.
            using clock = std::chrono::steady_clock;
            std::vector<std::vector<sep::Cut>> results(separators_.size());
            std::vector<double> elapsed(separators_.size(), 0.0);
            parallel::parallel_for(
                0, static_cast<int>(separators_.size()),
                [&](int i) {
                    const auto idx = static_cast<size_t>(i);
                    auto t0 = clock::now();
                    const bool is_sec = separators_[idx]->name() == "SEC";
                    results[idx] = separators_[idx]->separate(is_sec ? sec_ctx : ctx);
                    elapsed[idx] = std::chrono::duration<double>(clock::now() - t0).count();
                },
                sep_threads);

            // Pool all cuts from all separators.
            struct PooledCut {
                size_t sep_idx;
                size_t cut_idx;
                double violation;
            };
            std::vector<PooledCut> pool;
            // This round's stats, merged into separator_stats_ at its end.
            std::vector<SeparatorStats> round_stats(separators_.size());
            for (size_t i = 0; i < separators_.size(); ++i) {
                const std::string sep_name = separators_[i]->name();
                auto& stats = round_stats[i];
                stats.time_seconds += elapsed[i];
                if (!results[i].empty()) {
                    stats.rounds_called++;
                }
                // Per-separator cap (optional pre-filter)
                const auto it_cap = per_separator_max_cuts_.find(sep_name);
                const int32_t sep_cap = (it_cap != per_separator_max_cuts_.end())
                                            ? it_cap->second
                                            : 0;  // 0 = unlimited per separator

                auto& cuts = results[i];
                std::ranges::stable_sort(cuts, [](const sep::Cut& a, const sep::Cut& b) {
                    return a.violation > b.violation;
                });
                int32_t sep_added = 0;
                for (size_t j = 0; j < cuts.size(); ++j) {
                    if (sep_cap > 0 && sep_added >= sep_cap) {
                        break;
                    }
                    pool.push_back({i, j, cuts[j].violation});
                    sep_added++;
                }
            }

            // Sort entire pool by violation descending, add top max_cuts_per_round_
            std::ranges::stable_sort(pool, [](const PooledCut& a, const PooledCut& b) {
                return a.violation > b.violation;
            });
            int32_t round_added = 0;
            for (const auto& pc : pool) {
                if (max_cuts_per_round_ > 0 && round_added >= max_cuts_per_round_) {
                    break;
                }
                auto& cut = results[pc.sep_idx][pc.cut_idx];
                auto& stats = round_stats[pc.sep_idx];
                // Drop zero and near-zero coefficients (a GLM's 1 - 2*q/Q
                // is 0, or ~1e-17, for a neighbour of demand Q/2): HiGHS's
                // clique extraction divides by each one, a zero gives a
                // column a NaN bound, and HighsRedcostFixing::addRootRedcost
                // then walks ~2^31 lurking bounds without checking the time
                // limit (#188); a tiny one gives a huge implied bound (#191).
                std::vector<HighsInt> hi(cut.indices.begin(), cut.indices.end());
                std::vector<double> hv(cut.values.begin(), cut.values.end());
                double rhs = cut.rhs;
                // Every separator emits a cut only when cut.violation, on
                // its own scale, exceeds frac_tol_; skip it if the drop
                // leaves it no longer so. That scale can be a multiple of
                // activity - rhs (RCI's inside form is its outside form
                // halved, so its violation is twice activity - rhs), which
                // is why the bar is not activity - rhs > frac_tol_. The lost
                // part is in activity - rhs units, at most a factor 2 off,
                // and at most 1e-9 times a column's bound range per dropped
                // term, so that never decides.
                const auto lost =
                    sep::drop_near_zero_coefficients(hi, hv, rhs, col_lower, col_upper, lp_point);
                if (!lost || cut.violation - *lost <= frac_tol_) {
                    continue;
                }
                // Disable domain propagation for user cuts: fractional
                // coefficients (e.g. RCI's 2*q_i/Q_r) can cause HiGHS
                // propagation to over-tighten bounds and prune the
                // optimal solution.
                cutpool.addCut(mipsolver, hi.data(), hv.data(), static_cast<HighsInt>(hi.size()),
                               rhs,
                               /*integral=*/false,
                               /*propagate=*/false);
                stats.cuts_added++;
                total_cuts_++;
                round_added++;
            }
            const double round_seconds =
                std::chrono::duration<double>(clock::now() - sep_t0).count();
            std::scoped_lock lock(cut_stats_mutex_);
            for (size_t i = 0; i < separators_.size(); ++i) {
                auto& stats = separator_stats_[separators_[i]->name()];
                stats.time_seconds += round_stats[i].time_seconds;
                stats.rounds_called += round_stats[i].rounds_called;
                stats.cuts_added += round_stats[i].cuts_added;
            }
            separation_time_seconds_ += round_seconds;
        }
        separation_rounds_++;
    });

    // Register feasibility check for incumbent solutions.
    // HiGHS heuristics (feasibility pump, rounding, sub-MIPs) may produce
    // integer solutions that bypass the separation loop. This callback
    // rejects any solution with violated SEC/GSEC constraints.
    HighsUserSeparator::setFeasibilityCheck([this](const std::vector<double>& sol) -> bool {
        const int32_t m = num_edges_;
        const int32_t n = num_nodes_;
        if (static_cast<int32_t>(sol.size()) < m + n) {
            return true;
        }

        // Always enforce SEC feasibility on integer incumbents, even when
        // SEC cut generation is disabled, to preserve route connectivity.
        sep::SeparationOracle oracle(prob_);
        return oracle.is_feasible(std::span(sol.data(), static_cast<size_t>(m)),
                                  std::span(sol.data() + m, static_cast<size_t>(n)), x_offset(),
                                  y_offset());
    });
}

void HiGHSBridge::set_labeling_bounds(std::vector<double> f, std::vector<double> b,
                                      double correction) {
    fwd_bounds_ = std::move(f);
    bwd_bounds_ = std::move(b);
    correction_ = correction;
}

void HiGHSBridge::set_all_pairs_bounds(std::vector<double> dist) {
    all_pairs_ = std::make_shared<const std::vector<double>>(std::move(dist));
}

void HiGHSBridge::install_propagator() {
    propagator_installed_ = true;
    // No early return: even without bounds, RC fixing (Trigger C/D) is
    // independent.
    const bool have_bounds = !fwd_bounds_.empty() && !bwd_bounds_.empty();
    const bool bounds_prop = bounds_propagation_ && have_bounds;

    const auto& graph = prob_.graph();
    const int32_t m = num_edges_;
    const int32_t n = num_nodes_;
    constexpr double kInf = std::numeric_limits<double>::infinity();

    // The callback's mutable state, one set per tree worker (PropagatorWorkerState).
    // Reset stats for this propagator installation.
    *stats_ = CallbackStats{};
    propagator_states_ = std::make_shared<PropagatorStates>();
    auto states = propagator_states_;
    auto rc_settings = rc_settings_;
    int64_t labeling_limit = labeling_max_queue_pops_;
    const preprocess::LabelRows label_rows = label_rows_;
    const preprocess::LabelingDeadline labeling_deadline = labeling_deadline_;

    // All-pairs bounds for stronger Trigger B (empty if not computed). Shared
    // with the separator callback, which SPI reads them through (#156).
    auto ap = all_pairs_;

    // Pre-build adjacency: for each node, list of (edge_idx, neighbor).
    auto adj = std::make_shared<std::vector<std::vector<AdjEntry>>>(n);
    for (auto e : graph.edges()) {
        int32_t u = graph.edge_source(e);
        int32_t v = graph.edge_target(e);
        (*adj)[u].push_back({e, v});
        (*adj)[v].push_back({e, u});
    }

    // Pre-build edge costs vector for fast access
    auto edge_costs = std::make_shared<std::vector<double>>(m);
    for (auto e : graph.edges()) {
        (*edge_costs)[e] = prob_.edge_cost(e);
    }

    // Capture bounds by value for the propagator lambda (immutable after init)
    auto prop_fwd = fwd_bounds_;
    auto prop_bwd = bwd_bounds_;
    auto prop_corr = correction_;
    auto prop_edge_lb = edge_lb_;
    // Hyperplane columns z_h = a_h . y (#137), whose reduced costs fold into y's.
    auto hyperplanes = hyperplanes_;
    const int32_t threads_budget = threads_;
    auto pending_root_tasks = pending_root_tasks_;
    // The ng labelings of reduced-cost fixing (#252), shared by the workers.
    auto ng_labelings = std::make_shared<preprocess::NgLabelingPool>(prob_);

    HighsUserPropagator::setCallback([=, &prob = prob_](HighsDomain& domain,
                                                        const HighsMipSolver& mipsolver,
                                                        const HighsLpRelaxation& lp) {
        // Skip sub-MIPs: different column space
        if (mipsolver.submip) {
            return;
        }
        // Fixings only shrink the tree, so none are looked for past the
        // solve's time limit (#268).
        if (past(labeling_deadline)) {
            return;
        }

        const auto& f = prop_fwd;
        const auto& b = prop_bwd;
        const double corr = prop_corr;

        double ub = mipsolver.mipdata_->upper_limit;
        if (ub >= kInf) {
            return;
        }

        PropagatorWorkerState* state = nullptr;
        {
            std::scoped_lock lock(states->mutex);
            auto& slot = states->by_lp[{&lp, mipsolver.mipdata_->numRestarts}];
            if (!slot) {
                slot = std::make_unique<PropagatorWorkerState>();
                slot->processed_edge.assign(m, false);
            }
            state = slot.get();
        }
        // The labeling below keeps to the thread budget (#159).
        const int32_t threads = callback_threads(mipsolver, threads_budget, *pending_root_tasks);
        CallbackStats* const stats = &state->stats;
        double* const last_ub = &state->last_ub;
        std::vector<bool>* const processed_edge = &state->processed_edge;

        stats->propagator_calls++;
        const int64_t propagator_calls = ++states->propagator_calls;
        const auto propagator_t0 = std::chrono::steady_clock::now();
        const auto& ec = *edge_costs;
        const auto& adjacency = *adj;
        auto& proc = *processed_edge;
        int64_t& fixings = stats->propagator_fixings;
        auto fix_nodes_with_no_open_edges =
            [&](bool skip_terminals, bool count_toward_total_fixings, int64_t& node_fix_counter) {
                for (int32_t i = 0; i < n; ++i) {
                    if (domain.col_upper_[m + i] < 0.5) {
                        continue;
                    }
                    if (skip_terminals && (i == prob.source() || i == prob.target())) {
                        continue;
                    }
                    bool all_fixed = true;
                    for (const auto& [e, nb] : adjacency[i]) {
                        if (domain.col_upper_[e] > 0.5) {
                            all_fixed = false;
                            break;
                        }
                    }
                    if (!all_fixed) {
                        continue;
                    }
                    domain.changeBound(HighsBoundType::kUpper, m + i, 0.0,
                                       HighsDomain::Reason::unspecified());
                    if (count_toward_total_fixings) {
                        fixings++;
                    }
                    node_fix_counter++;
                }
            };

        // The RC strategies decide on the solve's UB improvements, not this
        // worker's: each worker's first call sees its own last_ub at +inf, as
        // does every worker after a restart, and root_only would run each time.
        bool rc_ub_improved = false;
        int64_t rc_ub_improvements = states->ub_improvements.load();
        for (double best = states->best_ub.load(); ub < best - 1e-9;) {
            if (states->best_ub.compare_exchange_weak(best, ub)) {
                rc_ub_improved = true;
                rc_ub_improvements = ++states->ub_improvements;
                break;
            }
        }

        bool ub_improved = (ub < *last_ub - 1e-9);
        if (ub_improved) {
            *last_ub = ub;
        }

        // ── Trigger A: UB improved → full sweep ──
        // (requires bounds-based propagation)
        if (bounds_prop && ub_improved) {
            // Reset processed edges — tighter UB may enable new fixings
            proc.assign(proc.size(), false);

            for (int32_t e = 0; e < m; ++e) {
                if (domain.col_upper_[e] < 0.5) {
                    continue;  // already fixed
                }

                // Try both orientations
                int32_t u = prob.graph().edge_source(e);
                int32_t v = prob.graph().edge_target(e);

                double lb1 = f[u] + ec[e] + b[v] + corr;
                double lb2 = f[v] + ec[e] + b[u] + corr;
                double lb = std::min(lb1, lb2);
                if (!prop_edge_lb.empty()) {
                    lb = std::max(lb, prop_edge_lb[static_cast<size_t>(e)]);
                }

                if (lb > ub + 1e-6) {
                    domain.changeBound(HighsBoundType::kUpper, e, 0.0,
                                       HighsDomain::Reason::unspecified());
                    fixings++;
                    stats->sweep_fixings++;
                }
            }

            fix_nodes_with_no_open_edges(false, false, stats->sweep_node_fixings);
        }

        // ── Trigger B: Fixed edge x_(a,i) = 1 → chained bounds ──
        // (requires bounds-based propagation)
        if (bounds_prop) {
            const auto& apd = *ap;
            const bool have_all_pairs = !apd.empty();
            const int64_t chain_before = stats->chain_fixings;

            for (int32_t e = 0; e < m; ++e) {
                if (proc[e]) {
                    continue;
                }
                if (domain.col_lower_[e] < 0.5) {
                    continue;  // not fixed to 1
                }
                if (past(labeling_deadline)) {
                    break;
                }
                proc[e] = true;

                int32_t a = prob.graph().edge_source(e);
                int32_t i = prob.graph().edge_target(e);

                if (have_all_pairs) {
                    // All-pairs Trigger B: scan ALL unfixed edges
                    for (int32_t ej = 0; ej < m; ++ej) {
                        if (ej == e) {
                            continue;
                        }
                        if (domain.col_upper_[ej] < 0.5) {
                            continue;
                        }

                        const double lb = preprocess::chain_lower_bound(prob, apd, e, ej, corr);
                        if (lb > ub + 1e-6) {
                            domain.changeBound(HighsBoundType::kUpper, ej, 0.0,
                                               HighsDomain::Reason::unspecified());
                            fixings++;
                            stats->chain_fixings++;
                        }
                    }
                } else {
                    // Fallback: neighbor-only scan (original Trigger B), the
                    // edges at either end of the fixed one.
                    for (const int32_t end : {i, a}) {
                        for (const auto& [ej, j] : adjacency[end]) {
                            if (ej == e) {
                                continue;
                            }
                            if (domain.col_upper_[ej] < 0.5) {
                                continue;
                            }

                            const double lb =
                                preprocess::chain_lower_bound_adjacent(prob, f, b, e, ej, corr);
                            if (lb > ub + 1e-6) {
                                domain.changeBound(HighsBoundType::kUpper, ej, 0.0,
                                                   HighsDomain::Reason::unspecified());
                                fixings++;
                                stats->chain_fixings++;
                            }
                        }
                    }
                }
            }

            // Fix nodes where all incident edges are now fixed to 0.
            if (stats->chain_fixings > chain_before) {
                fix_nodes_with_no_open_edges(true, true, stats->chain_node_fixings);
            }
        }  // if (bounds_prop)

        // ── Trigger C: Lagrangian reduced-cost fixing (edges → 0) ──
        // ── Trigger D: Lagrangian reduced-cost fixing (nodes → 1) ──
        if (rc_settings.strategy != RCFixingStrategy::off) {
            const bool run_rc =
                should_run_rc_fixing(rc_settings, rc_ub_improved, rc_ub_improvements,
                                     propagator_calls, states->rc_adaptive_disabled.load());

            if (run_rc && lp.getStatus() == HighsLpRelaxation::Status::kOptimal) {
                auto rc_t0 = std::chrono::steady_clock::now();
                int64_t fix0_before = stats->rc_fix0_count;
                int64_t fix1_before = stats->rc_fix1_count;
                const auto& lp_sol = lp.getSolution();
                auto ncols = static_cast<int32_t>(lp_sol.col_dual.size());
                // The bound behind every fixing (#114). With the LP's row
                // duals pi and reduced costs rc, any x that satisfies the LP
                // rows has c x = pi A x + rc x >= pi b + rc x, and
                // pi b = z_LP - rc x* at the LP optimum x*. So every tour or
                // path costs at least base + rc x, and a lower bound on rc x
                // over the tours through an edge (the labeling under RC
                // costs) bounds them all. z_LP + (edge_lb - z_LR), the bound
                // used before, stands in z_LP for the Lagrangian bound
                // base + z_LR, and overestimates whenever that is below z_LP.
                // HiGHS has already put degenerate duals into col_dual for
                // basic columns at a bound (computeBasicDegenerateDuals, just
                // before the propagator). The bound survives: a tour with
                // x_j != x*_j there costs more than the upper limit anyway,
                // and for the others the extra d_j (x_j - x*_j) is <= 0.
                double rc_dot_x = 0.0;
                for (size_t j = 0; j < lp_sol.col_dual.size(); ++j) {
                    rc_dot_x += lp_sol.col_dual[j] * lp_sol.col_value[j];
                }
                const double base = lp.getObjective() - rc_dot_x;

                // Labeling weights: rc_e = col_dual[e] per edge, and
                // -col_dual[m+i] as node i's profit.
                if (ncols >= m + n + static_cast<int32_t>(hyperplanes.size())) {
                    std::vector<double> rc_edge_costs(m);
                    std::vector<double> rc_profits(n);
                    for (int32_t e = 0; e < m; ++e) {
                        rc_edge_costs[e] = lp_sol.col_dual[e];
                    }
                    for (int32_t i = 0; i < n; ++i) {
                        // y_i has objective coefficient -profit(i), so
                        // rc for y_i = col_dual[m+i]. The labeling subtracts profits,
                        // so rc_profit = -col_dual[m+i] to match the labeling convention.
                        rc_profits[i] = -lp_sol.col_dual[m + i];
                    }
                    // A hyperplane column adds rc_h * z_h = sum_i rc_h * a_hi * y_i
                    // to rc x at every solution, since z_h = a_h . y there, so
                    // its reduced cost belongs to the y_i it sums (#137).
                    for (size_t h = 0; h < hyperplanes.size(); ++h) {
                        const double rc_h = lp_sol.col_dual[static_cast<size_t>(m + n) + h];
                        const auto& hp = hyperplanes[h];
                        for (size_t j = 0; j < hp.indices.size(); ++j) {
                            rc_profits[hp.indices[j] - m] -= rc_h * hp.values[j];
                        }
                    }

                    // Correction under RC costs: for tours, depot RC profit
                    double rc_corr = prob.is_tour() ? rc_profits[prob.source()] : 0.0;

                    // Forward + backward labeling with RC costs (parallel)
                    std::vector<double> rc_fwd;
                    std::vector<double> rc_bwd;
                    // With ng (#252): per edge, on a whole route, both directions
                    // in one round; empty when the round was stopped.
                    std::vector<double> rc_edge_lb;
                    if (rc_settings.ng) {
                        rc_edge_lb = ng_labelings
                                         ->bounds(rc_edge_costs, rc_profits, labeling_limit,
                                                  labeling_deadline)
                                         .edge_lb;
                    } else if (prob.is_tour()) {
                        rc_fwd = preprocess::labeling_from(prob, prob.source(), rc_edge_costs,
                                                           rc_profits, labeling_limit, label_rows,
                                                           -1, nullptr, labeling_deadline);
                        rc_bwd = rc_fwd;
                    } else {
                        auto label_fwd = [&] {
                            rc_fwd = preprocess::labeling_from(
                                prob, prob.source(), rc_edge_costs, rc_profits, labeling_limit,
                                label_rows, -1, nullptr, labeling_deadline);
                        };
                        auto label_bwd = [&] {
                            rc_bwd = preprocess::labeling_from(
                                prob, prob.target(), rc_edge_costs, rc_profits, labeling_limit,
                                label_rows, -1, nullptr, labeling_deadline);
                        };
                        parallel::parallel_for(
                            0, 2, [&](int side) { side == 0 ? label_fwd() : label_bwd(); },
                            threads);
                    }
                    stats->rc_label_runs += rc_settings.ng || prob.is_tour() ? 1 : 2;

                    // If labeling was aborted due to budget, skip this RC round
                    if (!rc_edge_lb.empty() || (!rc_fwd.empty() && !rc_bwd.empty())) {
                        // Compute z_LR: cheapest resource-feasible tour/path under RC costs
                        double z_LR = kInf;
                        if (rc_settings.ng) {
                            z_LR = std::ranges::min(rc_edge_lb);
                        } else if (prob.is_tour()) {
                            // Tour: z_LR = min over edges (rc_fwd[u] + rc_e + rc_fwd[v]) +
                            // rc_corr
                            for (int32_t e = 0; e < m; ++e) {
                                int32_t u = prob.graph().edge_source(e);
                                int32_t v = prob.graph().edge_target(e);
                                if (rc_fwd[u] < kInf && rc_fwd[v] < kInf) {
                                    double val = rc_fwd[u] + rc_edge_costs[e] + rc_fwd[v] + rc_corr;
                                    z_LR = std::min(z_LR, val);
                                }
                            }
                        } else {
                            // Path: z_LR = rc_fwd[target]
                            z_LR = rc_fwd[prob.target()];
                        }

                        if (z_LR < kInf) {
                            auto edge_bound = [&](int32_t e) {
                                if (rc_settings.ng) {
                                    return rc_edge_lb[e];
                                }
                                int32_t u = prob.graph().edge_source(e);
                                int32_t v = prob.graph().edge_target(e);

                                double lb1 =
                                    (rc_fwd[u] < kInf && rc_bwd[v] < kInf)
                                        ? rc_fwd[u] + rc_edge_costs[e] + rc_bwd[v] + rc_corr
                                        : kInf;
                                double lb2 =
                                    (rc_fwd[v] < kInf && rc_bwd[u] < kInf)
                                        ? rc_fwd[v] + rc_edge_costs[e] + rc_bwd[u] + rc_corr
                                        : kInf;
                                return std::min(lb1, lb2);
                            };

                            // Trigger C: Fix edges to 0
                            for (int32_t e = 0; e < m; ++e) {
                                if (domain.col_upper_[e] < 0.5 || domain.col_lower_[e] > 0.5) {
                                    continue;
                                }
                                if (base + edge_bound(e) > ub + 1e-6) {
                                    domain.changeBound(HighsBoundType::kUpper, e, 0.0,
                                                       HighsDomain::Reason::unspecified());
                                    stats->rc_fix0_count++;
                                }
                            }

                            // Fix nodes where all incident edges are now fixed to 0
                            for (int32_t i = 0; i < n; ++i) {
                                if (domain.col_upper_[m + i] < 0.5) {
                                    continue;
                                }
                                if (i == prob.source() || i == prob.target()) {
                                    continue;
                                }
                                bool all_fixed = true;
                                for (const auto& [e, nb] : adjacency[i]) {
                                    if (domain.col_upper_[e] > 0.5) {
                                        all_fixed = false;
                                        break;
                                    }
                                }
                                if (all_fixed) {
                                    domain.changeBound(HighsBoundType::kUpper, m + i, 0.0,
                                                       HighsDomain::Reason::unspecified());
                                }
                            }

                            // Trigger D: Fix nodes to 1 (optional, expensive)
                            if (rc_settings.fix_to_one) {
                                // For each unfixed node, run labeling with that node forbidden
                                std::vector<int32_t> candidates;
                                for (int32_t i = 0; i < n; ++i) {
                                    if (i == prob.source() || i == prob.target()) {
                                        continue;
                                    }
                                    if (domain.col_lower_[m + i] > 0.5) {
                                        continue;  // already fixed to 1
                                    }
                                    if (domain.col_upper_[m + i] < 0.5) {
                                        continue;  // already fixed to 0
                                    }
                                    candidates.push_back(i);
                                }

                                // Parallel labeling with each node forbidden
                                std::vector<double> z_LR_minus(candidates.size(), kInf);
                                parallel::parallel_for(
                                    0, static_cast<int>(candidates.size()),
                                    [&](int idx) {
                                        if (past(labeling_deadline)) {
                                            return;  // z_LR_minus stays infinite: no bound
                                        }
                                        int32_t node_i = candidates[idx];
                                        // Copy profits and set forbidden node to -1e30
                                        std::vector<double> mod_profits = rc_profits;
                                        mod_profits[node_i] = -1e30;

                                        if (rc_settings.ng) {
                                            const auto without_i = ng_labelings->bounds(
                                                rc_edge_costs, mod_profits, labeling_limit,
                                                labeling_deadline);
                                            if (!without_i.empty()) {
                                                z_LR_minus[idx] =
                                                    std::ranges::min(without_i.edge_lb);
                                            }
                                            return;
                                        }

                                        auto fwd_i = preprocess::labeling_from(
                                            prob, prob.source(), rc_edge_costs, mod_profits,
                                            labeling_limit, label_rows, -1, nullptr,
                                            labeling_deadline);

                                        if (fwd_i.empty()) {
                                            return;  // budget exhausted
                                        }

                                        if (prob.is_tour()) {
                                            double best = kInf;
                                            for (int32_t e = 0; e < m; ++e) {
                                                int32_t u = prob.graph().edge_source(e);
                                                int32_t v = prob.graph().edge_target(e);
                                                if (fwd_i[u] < kInf && fwd_i[v] < kInf) {
                                                    double val = fwd_i[u] + rc_edge_costs[e] +
                                                                 fwd_i[v] + rc_corr;
                                                    best = std::min(best, val);
                                                }
                                            }
                                            z_LR_minus[idx] = best;
                                        } else {
                                            z_LR_minus[idx] = fwd_i[prob.target()];
                                        }
                                    },
                                    threads);

                                stats->rc_label_runs += static_cast<int64_t>(candidates.size());

                                for (size_t idx = 0; idx < candidates.size(); ++idx) {
                                    if (z_LR_minus[idx] >= kInf) {
                                        continue;
                                    }
                                    if (base + z_LR_minus[idx] > ub + 1e-6) {
                                        int32_t node_i = candidates[idx];
                                        domain.changeBound(HighsBoundType::kLower, m + node_i, 1.0,
                                                           HighsDomain::Reason::unspecified());
                                        stats->rc_fix1_count++;
                                    }
                                }
                            }
                        }
                    }
                }  // if (!rc_fwd.empty() && !rc_bwd.empty())

                stats->rc_callback_runs++;
                const int64_t rc_callback_runs = ++states->rc_callback_runs;
                auto rc_t1 = std::chrono::steady_clock::now();
                stats->rc_time_seconds += std::chrono::duration<double>(rc_t1 - rc_t0).count();

                if (rc_settings.strategy == RCFixingStrategy::adaptive && rc_callback_runs >= 2) {
                    const int64_t delta_fix =
                        (stats->rc_fix0_count - fix0_before) + (stats->rc_fix1_count - fix1_before);
                    // Two low-yield UB-improvement rounds in a row, solve-wide
                    // => disable.
                    if (delta_fix >= 5) {
                        states->rc_low_yield_streak = 0;
                    } else if (++states->rc_low_yield_streak >= 2) {
                        states->rc_adaptive_disabled = true;
                    }
                }
            }
        }
        {
            const auto propagator_t1 = std::chrono::steady_clock::now();
            stats->propagator_time_seconds +=
                std::chrono::duration<double>(propagator_t1 - propagator_t0).count();
        }
    });
}

void HiGHSBridge::install_heuristic_callback() {
    const bool heuristic_enabled = heuristic_callback_;
    const bool interrupt_enabled = static_cast<bool>(interrupt_flag_);
    const bool logging_enabled = logger_.enabled();
    if (!heuristic_enabled && !interrupt_enabled && !logging_enabled) {
        return;
    }

    auto stats = stats_;
    int strategy = heuristic_strategy_;
    int64_t node_interval = std::max<int64_t>(1, heuristic_node_interval_);
    int deterministic_restarts = std::max<int32_t>(1, heuristic_deterministic_restarts_);
    // Rate-limit: run heuristic at most once per N nodes.
    auto last_node_count = std::make_shared<int64_t>(0);

    auto cached_x = cached_x_lp_;
    auto cached_y = cached_y_lp_;
    auto cache_mtx = lp_cache_mutex_;
    double lpg_edge_threshold = heu_lpg_edge_threshold_;
    double lpg_node_threshold = heu_lpg_node_threshold_;
    double lpg_lp_threshold = heu_lpg_lp_threshold_;
    double lpg_seed_threshold = heu_lpg_seed_threshold_;
    double budget_ms = heuristic_budget_ms_;    // 0 = no limit (#217)
    const auto deadline = heuristic_deadline_;  // the solve's time limit (#260)
    highs_.setCallback(
        [this, heuristic_enabled, cached_x, cached_y, cache_mtx, stats, last_node_count, strategy,
         node_interval, deterministic_restarts, lpg_edge_threshold, lpg_node_threshold,
         lpg_lp_threshold, lpg_seed_threshold, budget_ms, deadline](
            int callback_type, const std::string& message, const HighsCallbackOutput* data_out,
            HighsCallbackInput* data_in, void* /*user_data*/) {
            if (callback_type == static_cast<int>(HighsCallbackType::kCallbackLogging)) {
                if (!logger_.enabled()) {
                    return;
                }
                logger_.log(std::string_view{message});
                return;
            }

            if (callback_type == static_cast<int>(HighsCallbackType::kCallbackMipInterrupt)) {
                if (interrupt_flag_ && interrupt_flag_->load(std::memory_order_relaxed)) {
                    data_in->user_interrupt = true;
                    return;
                }
                if (!heuristic_enabled) {
                    return;
                }

                // Only stop when HiGHS has already accepted an incumbent.
                // mip_primal_bound is capped at the cutoff (objective_bound)
                // with or without one, so the incumbent's own objective is
                // what tells (#196); with the heuristic callback on there is
                // no setSolution() start to make it finite before HiGHS takes
                // one. One above the cutoff is no answer (extract_result drops
                // it), so it never stops the search.
                const double incumbent = data_out->objective_function_value;
                if (std::isfinite(incumbent) && within_cutoff(incumbent) &&
                    std::isfinite(data_out->mip_dual_bound) &&
                    incumbent <= data_out->mip_dual_bound + 1e-6) {
                    data_in->user_interrupt = true;
                }
                return;
            }

            if (!heuristic_enabled) {
                return;
            }

            // Only handle kCallbackMipUserSolution below.
            if (callback_type != static_cast<int>(HighsCallbackType::kCallbackMipUserSolution)) {
                return;
            }

            // On the after-setup query, inject the warm-start solution (if any)
            // through this callback rather than via HiGHS setSolution(): the
            // latter, combined with later kCallbackMipUserSolution injections,
            // corrupts the 1.15 search and yields wrong proven optima.
            if (data_out->external_solution_query_origin ==
                kExternalMipSolutionQueryOriginAfterSetup) {
                if (!warm_start_solution_.empty()) {
                    data_in->user_has_solution = true;
                    data_in->user_solution = warm_start_solution_;
                }
                return;
            }

            // No heuristic starts past the solve's time limit (#268).
            if (past(deadline)) {
                return;
            }

            // Rate-limit: skip if not enough nodes since last call
            int64_t current_nodes = data_out->mip_node_count;
            if (current_nodes - *last_node_count < node_interval) {
                return;
            }
            *last_node_count = current_nodes;

            // Read cached LP values from separator callback
            std::vector<double> x_lp;
            std::vector<double> y_lp;
            {
                std::scoped_lock lock(*cache_mtx);
                if (cached_x->empty()) {
                    return;
                }
                x_lp = *cached_x;
                y_lp = *cached_y;
            }

            // HiGHS's incumbent, in the original space, when it has one: the
            // HiGHS patch fills mip_solution for this callback (#197), and
            // objective_function_value is that incumbent's objective.
            // mip_primal_bound cannot tell, being capped at the cutoff with
            // or without one (#196).
            std::vector<double> incumbent;
            if (!data_out->mip_solution.empty() &&
                std::isfinite(data_out->objective_function_value)) {
                incumbent = data_out->mip_solution;
                stats->heuristic_incumbent_calls++;
            }

            stats->heuristic_calls++;
            const auto heuristic_t0 = std::chrono::steady_clock::now();
            // HiGHS queries user solutions on its main thread, never inside a
            // batch of tree-search work, so the heuristic takes the thread
            // budget (#159), less HiGHS's root tasks pending beside a
            // root query (#163). It stops at the solve's deadline, since
            // HiGHS checks its time limit only between its own steps (#260).
            heuristic::HeuristicResult result = heuristic::lp_guided_heuristic(
                prob_, x_lp, y_lp, incumbent, budget_ms, strategy, deterministic_restarts,
                static_cast<uint32_t>(current_nodes), lpg_edge_threshold, lpg_node_threshold,
                lpg_lp_threshold, lpg_seed_threshold,
                threads_beside_root_tasks(threads_, *pending_root_tasks_), deadline);

            // Better than the incumbent itself, not than mip_primal_bound,
            // which is capped at the cutoff and so would turn away a tour at
            // it; and at or below the cutoff, since HiGHS takes a tour above
            // it all the same (addIncumbent compares with its upper_bound,
            // which starts at infinity, not with the cutoff) (#196). The
            // heuristic keeps the edge resource rows (#244).
            if (!result.col_values.empty() &&
                result.objective < data_out->objective_function_value - 1e-6 &&
                within_cutoff(result.objective)) {
                data_in->user_has_solution = true;
                complete_solution(result.col_values);
                data_in->user_solution = std::move(result.col_values);
                stats->heuristic_solutions++;
            }
            {
                const auto heuristic_t1 = std::chrono::steady_clock::now();
                stats->heuristic_time_seconds +=
                    std::chrono::duration<double>(heuristic_t1 - heuristic_t0).count();
            }
        },
        nullptr);

    if (heuristic_enabled) {
        highs_.startCallback(HighsCallbackType::kCallbackMipUserSolution);
    }
    highs_.startCallback(HighsCallbackType::kCallbackMipInterrupt);
    if (logging_enabled) {
        highs_.startCallback(HighsCallbackType::kCallbackLogging);
    }
}

std::vector<int32_t> HiGHSBridge::order_path(const std::vector<int32_t>& visited_nodes,
                                             const std::vector<int32_t>& active_edges) const {
    if (visited_nodes.empty()) {
        return {};
    }

    const auto& graph = prob_.graph();
    const int32_t start = prob_.source();

    // Build adjacency from active edges (undirected)
    std::vector<std::vector<int32_t>> adj(num_nodes_);
    for (int32_t edge_idx : active_edges) {
        int32_t u = graph.edge_source(edge_idx);
        int32_t v = graph.edge_target(edge_idx);
        adj[u].push_back(v);
        adj[v].push_back(u);
    }

    // Follow the chain from source
    std::vector<int32_t> ordered;
    ordered.reserve(visited_nodes.size() + 1);

    std::vector<bool> seen(num_nodes_, false);
    int32_t current = start;

    do {
        ordered.push_back(current);
        seen[current] = true;
        int32_t next = -1;
        for (int32_t nb : adj[current]) {
            if (!seen[nb]) {
                next = nb;
                break;
            }
        }
        current = next;
    } while (current != -1);

    // For tours, close the loop
    if (prob_.is_tour() && ordered.size() > 1) {
        ordered.push_back(start);
    }

    // If some visited nodes weren't reached (disconnected), append them
    for (int32_t v : visited_nodes) {
        if (!seen[v]) {
            ordered.push_back(v);
        }
    }

    return ordered;
}

SolveResult HiGHSBridge::extract_result() const {
    SolveResult result;

    auto model_status = highs_.getModelStatus();
    switch (model_status) {
        case HighsModelStatus::kNotset:
            // In some callback-heavy runs HiGHS can return kNotset at exit;
            // treat this as an interrupted run and recover incumbent/bounds.
            result.status = SolveResult::Status::TimeLimit;
            break;
        case HighsModelStatus::kOptimal:
            result.status = SolveResult::Status::Optimal;
            break;
        case HighsModelStatus::kInfeasible:
        case HighsModelStatus::kUnboundedOrInfeasible:
            result.status = SolveResult::Status::Infeasible;
            return result;
        case HighsModelStatus::kUnbounded:
            result.status = SolveResult::Status::Unbounded;
            return result;
        case HighsModelStatus::kModelEmpty:
            result.status = SolveResult::Status::Optimal;
            break;
        case HighsModelStatus::kObjectiveBound:
        case HighsModelStatus::kObjectiveTarget:
        case HighsModelStatus::kInterrupt:
        case HighsModelStatus::kHighsInterrupt:
            result.status = SolveResult::Status::Feasible;
            break;
        case HighsModelStatus::kTimeLimit:
        case HighsModelStatus::kIterationLimit:
        case HighsModelStatus::kSolutionLimit:
        case HighsModelStatus::kMemoryLimit:
        case HighsModelStatus::kUnknown:
            result.status = SolveResult::Status::TimeLimit;
            break;
        default:
            result.status = SolveResult::Status::Error;
            return result;
    }

    highs_.getInfoValue("objective_function_value", result.objective);

    // Visited nodes and active edges come only from an incumbent: a stop at a
    // limit (or kNotset) before any solution leaves value_valid false and
    // col_value possibly empty. A setSolution() start HiGHS never checked can
    // leave value_valid true without an incumbent (solveMip only asserts it
    // false), so the objective must be finite too.
    const auto& sol = highs_.getSolution();
    const size_t xy_columns = static_cast<size_t>(num_edges_) + static_cast<size_t>(num_nodes_);
    bool have_incumbent =
        sol.value_valid && std::isfinite(result.objective) && sol.col_value.size() >= xy_columns;
    bool dropped_above_cutoff = false;
    // Only a tour at or below the cutoff is accepted (#196). HiGHS prunes
    // against the cutoff, but its own heuristics can still store a tour above
    // it, so such an incumbent X counts as none. Its Optimal then means no
    // tour is at or below the cutoff only if the pruning X brought (its gap
    // allowance A, HighsMipSolverData::computeNewUpperLimit) left every such
    // tour's node open. With an integral objective HiGHS prunes nodes above
    // a limit no lower than X - max(1, ceil(A)), and a tour is integral, so
    // none at or below the cutoff is lost while floor(cutoff) <= that bound;
    // otherwise it prunes above X - max(A, feastol). Else nothing is proved:
    // an Optimal counts as stopped without a tour, and any other status
    // stays, without its tour.
    if (have_incumbent && !within_cutoff(result.objective)) {
        logger_.log("HiGHS's incumbent ({:.6g}) is above the cutoff ({:.6g}): not reported",
                    result.objective, cutoff_);
        double rel_gap = 0.0;
        double abs_gap = 0.0;
        double feastol = 1e-6;
        highs_.getOptionValue("mip_rel_gap", rel_gap);
        highs_.getOptionValue("mip_abs_gap", abs_gap);
        highs_.getOptionValue("mip_feasibility_tolerance", feastol);
        const double x = result.objective;
        const double allowance = std::max(abs_gap, rel_gap * std::abs(x));
        const bool proved = obj_is_integer_ ? std::floor(cutoff_ + feastol) <=
                                                  x - std::max(1.0, std::ceil(allowance))
                                            : x - std::max(allowance, feastol) >= cutoff_;
        if (result.status == SolveResult::Status::Optimal) {
            if (proved) {
                result.status = SolveResult::Status::Infeasible;
                result.objective = 0.0;  // as the infeasible return above leaves it
                return result;
            }
            result.status = SolveResult::Status::TimeLimit;
        }
        have_incumbent = false;
        dropped_above_cutoff = true;
        result.objective = std::numeric_limits<double>::infinity();
    }
    // Without one, the warm start is still a feasible tour, which HiGHS lost
    // by stopping before it took it (#195): report it, at its objective in
    // HiGHS's model. Only one HiGHS would take within its column bounds and
    // rows, though (edge elimination against a cutoff below the warm start can
    // fix one of its edges to 0, and a warm start can break an edge resource
    // row, #242), and at or below the cutoff (#196). Without either, the tour
    // stays empty, and has_solution() reads that as no incumbent (one always
    // visits the source, whose y is fixed to 1).
    const std::vector<double>* incumbent_values = have_incumbent ? &sol.col_value : nullptr;
    bool from_warm_start = false;
    if (!have_incumbent && warm_start_solution_.size() >= xy_columns) {
        const HighsLp& lp = highs_.getLp();
        double feasibility_tol = 1e-6;
        highs_.getOptionValue("primal_feasibility_tolerance", feasibility_tol);
        double objective = lp.offset_;
        bool within_bounds = true;
        for (size_t j = 0; j < lp.col_cost_.size() && j < warm_start_solution_.size(); ++j) {
            const double v = warm_start_solution_[j];
            objective += lp.col_cost_[j] * v;
            within_bounds = within_bounds && v >= lp.col_lower_[j] - feasibility_tol &&
                            v <= lp.col_upper_[j] + feasibility_tol;
        }
        // The rows' activities, a column the warm start lacks at 0.
        std::vector<double> start = warm_start_solution_;
        start.resize(static_cast<size_t>(lp.num_col_), 0.0);
        std::vector<double> activity;
        lp.a_matrix_.product(activity, start);
        for (size_t i = 0; i < activity.size(); ++i) {
            within_bounds = within_bounds && activity[i] >= lp.row_lower_[i] - feasibility_tol &&
                            activity[i] <= lp.row_upper_[i] + feasibility_tol;
        }
        if (within_bounds && within_cutoff(objective)) {
            from_warm_start = true;
            incumbent_values = &warm_start_solution_;
            result.objective = objective;
            logger_.log("HiGHS stopped without an incumbent: reporting the warm start ({:.6g})",
                        objective);
        }
    }

    int64_t mip_nodes = 0;
    if (highs_.getInfoValue("mip_node_count", mip_nodes) == HighsStatus::kOk) {
        result.nodes = mip_nodes;
    }
    HighsInt simplex_iters = -1;
    if (highs_.getInfoValue("simplex_iteration_count", simplex_iters) == HighsStatus::kOk) {
        result.simplex_iterations = static_cast<int64_t>(simplex_iters);
    }
    highs_.getInfoValue("mip_dual_bound", result.bound);

    // Snap objective and bound to integers when all objective coefficients
    // are integral, guarded by HiGHS's MIP integrality tolerance.
    if (obj_is_integer_) {
        double int_tol = 0.0;
        highs_.getOptionValue("mip_feasibility_tolerance", int_tol);
        double r = std::round(result.objective);
        if (std::abs(result.objective - r) <= int_tol) {
            result.objective = r;
        }
        if (std::isfinite(result.bound)) {
            // Dual bound in minimization: ceil is conservative (never optimistic).
            double c = std::ceil(result.bound - int_tol);
            if (std::abs(result.bound - c) <= int_tol) {
                result.bound = c;
            }
        }
    }
    // HiGHS's mip_gap is already a fraction, |primal - dual| / |primal|; only
    // its log prints it as a percent.
    double mip_gap = 0.0;
    highs_.getInfoValue("mip_gap", mip_gap);
    result.gap = mip_gap;
    if (dropped_above_cutoff && !from_warm_start) {
        // HiGHS's gap was the dropped incumbent's; without one there is none.
        result.gap = std::numeric_limits<double>::infinity();
    } else if (from_warm_start) {
        // HiGHS's gap had no primal bound; this is its formula
        // (HighsMipSolver::cleanupSolve) with the warm start as one.
        if (result.objective == 0.0) {
            result.gap = result.bound == 0.0 ? 0.0 : std::numeric_limits<double>::infinity();
        } else {
            result.gap = std::abs(result.objective - result.bound) / std::abs(result.objective);
        }
    }

    if (result.status == SolveResult::Status::Feasible && std::isfinite(result.objective) &&
        std::isfinite(result.bound) && result.objective <= result.bound + 1e-6) {
        result.status = SolveResult::Status::Optimal;
        result.gap = 0.0;
    }

    if (incumbent_values != nullptr) {
        const auto& values = *incumbent_values;
        std::vector<int32_t> visited_nodes;
        for (int32_t i = 0; i < num_nodes_; ++i) {
            if (values[num_edges_ + i] > 0.5) {
                visited_nodes.push_back(i);
            }
        }

        std::vector<int32_t> active_edges;
        for (auto e : prob_.graph().edges()) {
            if (values[e] > 0.5) {
                active_edges.push_back(e);
            }
        }

        // Order the tour by following edges from depot
        result.tour = order_path(visited_nodes, active_edges);
        result.tour_arcs = std::move(active_edges);
    }

    // Merge the workers' propagator and RC stats; the heuristic fields are the
    // heuristic callback's own.
    if (propagator_states_) {
        std::scoped_lock lock(propagator_states_->mutex);
        auto& total = *stats_;
        for (const auto& [lp, state] : propagator_states_->by_lp) {
            const auto& s = state->stats;
            total.propagator_fixings += s.propagator_fixings;
            total.sweep_fixings += s.sweep_fixings;
            total.chain_fixings += s.chain_fixings;
            total.sweep_node_fixings += s.sweep_node_fixings;
            total.chain_node_fixings += s.chain_node_fixings;
            total.propagator_calls += s.propagator_calls;
            total.propagator_time_seconds += s.propagator_time_seconds;
            total.rc_fix0_count += s.rc_fix0_count;
            total.rc_fix1_count += s.rc_fix1_count;
            total.rc_label_runs += s.rc_label_runs;
            total.rc_callback_runs += s.rc_callback_runs;
            total.rc_time_seconds += s.rc_time_seconds;
        }
        // Solve-wide, not summed: every worker counts the first UB it sees.
        total.ub_improvements += propagator_states_->ub_improvements.exchange(0);
        propagator_states_->by_lp.clear();
    }

    // Print propagator statistics
    if (propagator_installed_) {
        const auto& s = *stats_;
        const int64_t sweep_total = s.sweep_fixings + s.sweep_node_fixings;
        const int64_t chain_total = s.chain_fixings + s.chain_node_fixings;
        const int64_t propagator_fixings = sweep_total + chain_total;
        logger_.log(
            "Propagator: calls={}  fixings={} (sweep={} [edges={} nodes={}] "
            "chain={} [edges={} nodes={}])  time={:.3f}s",
            s.propagator_calls, propagator_fixings, sweep_total, s.sweep_fixings,
            s.sweep_node_fixings, chain_total, s.chain_fixings, s.chain_node_fixings,
            s.propagator_time_seconds);
    }
    if (stats_->rc_fix0_count > 0 || stats_->rc_fix1_count > 0) {
        const auto& s = *stats_;
        const int64_t rc_fixings = s.rc_fix0_count + s.rc_fix1_count;
        logger_.log(
            "RC fixing:  calls={}  fixings={} (edges={} nodes={})  "
            "labeling_runs={}  time={:.3f}s",
            s.rc_callback_runs, rc_fixings, s.rc_fix0_count, s.rc_fix1_count, s.rc_label_runs,
            s.rc_time_seconds);
    }

    // Print heuristic callback statistics for evaluation.
    if (heuristic_callback_ || stats_->heuristic_calls > 0) {
        const auto& s = *stats_;
        logger_.log("Heuristic:  calls={}  with_incumbent={}  solutions={}  time={:.3f}s",
                    s.heuristic_calls, s.heuristic_incumbent_calls, s.heuristic_solutions,
                    s.heuristic_time_seconds);
    }

    // Attach separator statistics
    result.separator_stats = separator_stats_;
    result.total_cuts = total_cuts_;
    result.separation_rounds = separation_rounds_;

    // Attach per-phase callback statistics for the CLI/benchmark pipeline.
    {
        const auto& s = *stats_;
        // Separation phase wall-clock: one span per round around the parallel
        // separators (see install_separators), so it credits the parallelism rather
        // than summing concurrent per-family times. The per-family *_time columns
        // still report each family's own (parallel) time.
        result.separation_time_seconds = separation_time_seconds_;
        result.propagator_time_seconds = s.propagator_time_seconds;
        result.rc_time_seconds = s.rc_time_seconds;
        result.heuristic_time_seconds = s.heuristic_time_seconds;
        result.sweep_fixings = s.sweep_fixings;
        result.chain_fixings = s.chain_fixings;
        result.sweep_node_fixings = s.sweep_node_fixings;
        result.chain_node_fixings = s.chain_node_fixings;
        result.rc_fix0_count = s.rc_fix0_count;
        result.rc_fix1_count = s.rc_fix1_count;
    }

    return result;
}

}  // namespace cptp
