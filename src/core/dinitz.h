#pragma once

#include "core/digraph.h"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <queue>
#include <vector>

namespace cptp {

/// Dinitz max-flow on a digraph with double capacities.
class dinitz {
public:
    dinitz(const digraph& g, const std::vector<double>& cap, int32_t s, int32_t t)
        : g_(g),
          cap_(cap),
          source_(s),
          target_(t),
          flow_(g.num_arcs(), 0.0),
          level_(g.num_nodes()),
          iter_(g.num_nodes()) {}

    dinitz& run() {
        flow_value_ = 0.0;
        std::ranges::fill(flow_, 0.0);

        while (bfs()) {
            std::ranges::fill(iter_, 0);
            double f;
            while ((f = dfs()) > 0) {
                flow_value_ += f;
            }
        }
        return *this;
    }

    [[nodiscard]] double flow_value() const { return flow_value_; }

    /// Returns true if v is on the source side of the min-cut.
    [[nodiscard]] bool on_source_side(int32_t v) const { return level_[v] >= 0; }

    /// After run(): per node, whether the source reaches it over residuals
    /// above `tol`. With a `tol` above run()'s own 1e-12 this is a subset of
    /// on_source_side(), so the target is never in it.
    [[nodiscard]] std::vector<bool> source_side(double tol) const {
        std::vector<bool> reached(g_.num_nodes(), false);
        std::vector<int32_t> stack = {source_};
        reached[source_] = true;
        while (!stack.empty()) {
            const int32_t v = stack.back();
            stack.pop_back();
            for (const int32_t a : g_.out_arcs(v)) {
                const int32_t w = g_.arc_target(a);
                if (!reached[w] && residual(a) > tol) {
                    reached[w] = true;
                    stack.push_back(w);
                }
            }
            for (const int32_t a : g_.in_arcs(v)) {
                const int32_t w = g_.arc_source(a);
                if (!reached[w] && flow_[a] > tol) {
                    reached[w] = true;
                    stack.push_back(w);
                }
            }
        }
        return reached;
    }

private:
    bool bfs() {
        std::ranges::fill(level_, -1);
        std::queue<int32_t> q;
        level_[source_] = 0;
        q.push(source_);

        while (!q.empty()) {
            int32_t v = q.front();
            q.pop();
            for (int32_t a : g_.out_arcs(v)) {
                int32_t w = g_.arc_target(a);
                if (level_[w] < 0 && residual(a) > 1e-12) {
                    level_[w] = level_[v] + 1;
                    q.push(w);
                }
            }
            // Also check reverse arcs (flow can be pushed back)
            for (int32_t a : g_.in_arcs(v)) {
                int32_t w = g_.arc_source(a);
                if (level_[w] < 0 && flow_[a] > 1e-12) {
                    level_[w] = level_[v] + 1;
                    q.push(w);
                }
            }
        }

        return level_[target_] >= 0;
    }

    /// One augmenting path in the level graph, found with the current-arc
    /// pointers `iter_`; returns its bottleneck, or 0 when none is left.
    ///
    /// Iterative, with the path on the heap: the recursion it replaces went
    /// one frame per BFS level, up to n-1 deep on a path-like support, and
    /// overflowed the 512 KB stack of a macOS secondary thread (HiGHS worker
    /// threads run this) at a few thousand nodes (#161). It finds the same
    /// path the recursion did: an arc is skipped, advancing `iter_[v]`, only
    /// when the search below it is exhausted, and the arc that led to the
    /// target stays current.
    double dfs() {
        path_.clear();
        int32_t v = source_;
        while (v != target_) {
            auto out = g_.out_arcs(v);
            auto in = g_.in_arcs(v);
            auto num_out = static_cast<int32_t>(out.size());
            auto total = static_cast<int32_t>(out.size() + in.size());

            int32_t next = -1;
            for (int32_t& i = iter_[v]; i < total; ++i) {
                if (i < num_out) {
                    int32_t a = out[i];
                    int32_t w = g_.arc_target(a);
                    if (residual(a) > 1e-12 && level_[w] == level_[v] + 1) {
                        path_.push_back({.from = v, .arc = a, .forward = true});
                        next = w;
                        break;
                    }
                } else {
                    // Reverse direction: push back flow on in-arc
                    int32_t a = in[i - num_out];
                    int32_t w = g_.arc_source(a);
                    if (flow_[a] > 1e-12 && level_[w] == level_[v] + 1) {
                        path_.push_back({.from = v, .arc = a, .forward = false});
                        next = w;
                        break;
                    }
                }
            }

            if (next >= 0) {
                v = next;
                continue;
            }
            // v is a dead end: retreat and skip the arc that led here.
            if (path_.empty()) {
                return 0.0;
            }
            v = path_.back().from;
            path_.pop_back();
            ++iter_[v];
        }

        double f = std::numeric_limits<double>::infinity();
        for (const Step& s : path_) {
            f = std::min(f, s.forward ? residual(s.arc) : flow_[s.arc]);
        }
        for (const Step& s : path_) {
            flow_[s.arc] += s.forward ? f : -f;
        }
        return f;
    }

    [[nodiscard]] double residual(int32_t a) const { return cap_[a] - flow_[a]; }

    /// An arc of the current augmenting path, taken out of node `from`:
    /// forward along its residual, or backward against its flow.
    struct Step {
        int32_t from;
        int32_t arc;
        bool forward;
    };

    const digraph& g_;
    const std::vector<double>& cap_;
    int32_t source_, target_;
    std::vector<double> flow_;
    std::vector<int32_t> level_;
    std::vector<int32_t> iter_;
    std::vector<Step> path_;
    double flow_value_ = 0.0;
};

/// An arc whose residual is at most this counts as saturated when
/// largest_min_cut_sink_side reads its side, so cuts that tie but for the
/// rounding of the LP solution count as tied (#238). It is well above that
/// rounding, taken to be about 1e-9 at most, and below 1e-6, which every arc
/// of the support graph exceeds, so an arc without flow never counts as
/// saturated. And it is far below the violation that makes a cut worth adding
/// (`separation_tol`, 0.1 by default).
inline constexpr double kSideResidualTol = 1e-7;

/// The largest sink side of a minimum s-t cut, ties read within
/// kSideResidualTol: after a max-flow from `s` to `t`, the nodes the residual
/// graph does not reach from `s` over residuals above it. Every minimum s-t
/// cut's sink side is a subset of that set (#168). Only the part connected to
/// `t` within it is kept: nodes without arcs (an unvisited customer) or
/// components cut off from both ends would add nothing to the cut value but
/// would make every target's side differ from its Gomory-Hu one. With
/// `all_components` those components stay in, and only the nodes without arcs
/// are left out (#238).
///
/// The side's own cut may exceed the minimum, by at most kSideResidualTol per
/// arc between the two sides and direction. So a caller must not take the
/// side for an exact minimum cut, nor `value` for its cut value: multistar,
/// the only one, computes a cut's coefficients and violation from the node
/// set, and its cuts are valid on any set without the depot.
struct LargestSinkSide {
    /// The max-flow, which is the minimum cut's value.
    double value;
    /// Per node, whether it is on the side.
    std::vector<bool> on_sink_side;
};

inline LargestSinkSide largest_min_cut_sink_side(const digraph& g, const std::vector<double>& cap,
                                                 int32_t s, int32_t t,
                                                 bool all_components = false) {
    dinitz alg(g, cap, s, t);
    alg.run();
    const std::vector<bool> source_side = alg.source_side(kSideResidualTol);
    std::vector<bool> sink_side(g.num_nodes(), false);
    sink_side[t] = true;
    if (all_components) {
        for (int32_t v = 0; v < g.num_nodes(); ++v) {
            if (!source_side[v] &&
                std::ranges::any_of(g.out_arcs(v), [&](int32_t a) { return cap[a] > 0.0; })) {
                sink_side[v] = true;
            }
        }
        return {alg.flow_value(), std::move(sink_side)};
    }
    std::vector<int32_t> stack = {t};
    while (!stack.empty()) {
        const int32_t v = stack.back();
        stack.pop_back();
        for (const int32_t a : g.out_arcs(v)) {
            const int32_t w = g.arc_target(a);
            if (!sink_side[w] && cap[a] > 0.0 && !source_side[w]) {
                sink_side[w] = true;
                stack.push_back(w);
            }
        }
    }
    return {alg.flow_value(), std::move(sink_side)};
}

}  // namespace cptp
