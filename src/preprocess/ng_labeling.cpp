#include "preprocess/ng_labeling.h"

#include <algorithm>
#include <bgspprc/resources/ng_path.h>
#include <bgspprc/solver.h>
#include <chrono>
#include <cmath>
#include <exception>
#include <iterator>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

namespace cptp::preprocess {

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

/// Bucket arcs the grid may lay per direction: fewer buckets on a large
/// graph keep its setup, which no deadline stops, short.
constexpr double kMaxBucketArcs = 1e7;
constexpr double kMaxBuckets = 100.0;

/// Thrown out of the labeling to stop it: the library has no deadline, but
/// lets a resource's exception through.
struct LabelingStopped : std::exception {};

/// The labeling's work so far, against its budget and its deadline.
class WorkLimit {
public:
    WorkLimit(double max_extensions, LabelingDeadline deadline)
        : max_extensions_(max_extensions), deadline_(deadline) {}

    void count_extension() {
        ++extensions_;
        if (static_cast<double>(extensions_) > max_extensions_) {
            throw LabelingStopped();
        }
        count_step();
    }

    /// Reads the clock at the first step and every kClockSteps after it.
    void count_step() {
        if (steps_++ % kClockSteps == 0) {
            check_clock();
        }
    }

    void check_clock() {
        if (deadline_ != kNoLabelingDeadline && std::chrono::steady_clock::now() >= deadline_) {
            timed_out_ = true;
            throw LabelingStopped();
        }
    }

    [[nodiscard]] bool timed_out() const { return timed_out_; }

private:
    static constexpr int64_t kClockSteps = 64;
    double max_extensions_;
    LabelingDeadline deadline_;
    int64_t extensions_ = 0;
    int64_t steps_ = 0;
    bool timed_out_ = false;
};

/// A resource that constrains nothing and counts the work in a WorkLimit.
class WorkGuard {
public:
    struct State {};

    explicit WorkGuard(WorkLimit& limit) : limit_(&limit) {}

    [[nodiscard]] bool symmetric() const { return true; }
    [[nodiscard]] State init_state(bgspprc::Direction /*dir*/) const { return {}; }
    [[nodiscard]] std::pair<State, double> extend_along_arc(bgspprc::Direction /*dir*/, State s,
                                                            int /*arc*/) const {
        limit_->count_extension();
        return {s, 0.0};
    }
    [[nodiscard]] std::pair<State, double> extend_to_vertex(bgspprc::Direction /*dir*/, State s,
                                                            int /*vertex*/) const {
        return {s, 0.0};
    }
    [[nodiscard]] double domination_cost(bgspprc::Direction /*dir*/, int /*vertex*/, State /*s1*/,
                                         State /*s2*/) const {
        return 0.0;
    }
    [[nodiscard]] double min_domination_cost() const { return 0.0; }
    [[nodiscard]] double concatenation_cost(bgspprc::Symmetry /*sym*/, int /*vertex*/,
                                            State /*s_fw*/, State /*s_bw*/) const {
        limit_->count_step();
        return 0.0;
    }

private:
    WorkLimit* limit_;  // not owned
};

/// The directed graph the labeling runs on. A path's arc costs sum to the
/// objective of the tour or path it stands for, and its loads to the route's.
struct ArcGraph {
    int32_t num_vertices = 0;
    int32_t source = 0;
    int32_t sink = 0;
    std::vector<int> from;
    std::vector<int> to;
    std::vector<double> cost;  // c_e - p_head, and - p_s out of the source
    std::vector<double> load;  // d_head, and + d_s out of the source
    std::vector<int32_t> edge;

    void add(const Problem& prob, int32_t e, int32_t u, int32_t v) {
        const int32_t s = prob.source();
        if (v == s) {
            if (!prob.is_tour()) {
                return;  // no path comes back to s
            }
            v = sink;  // the depot's copy: its profit and demand count at the source
        }
        if (u == sink) {
            return;
        }
        const bool closes = prob.is_tour() && v == sink;
        const bool leaves = u == s;
        from.push_back(u);
        to.push_back(v);
        cost.push_back(prob.edge_cost(e) - (closes ? 0.0 : prob.profit(v)) -
                       (leaves ? prob.profit(s) : 0.0));
        load.push_back((closes ? 0.0 : prob.demand(0, v)) + (leaves ? prob.demand(0, s) : 0.0));
        edge.push_back(e);
    }
};

ArcGraph make_arc_graph(const Problem& prob) {
    ArcGraph g;
    g.source = prob.source();
    g.sink = prob.is_tour() ? prob.num_nodes() : prob.target();
    g.num_vertices = prob.num_nodes() + (prob.is_tour() ? 1 : 0);
    const auto& graph = prob.graph();
    for (const auto e : graph.edges()) {
        const int32_t u = graph.edge_source(e);
        const int32_t v = graph.edge_target(e);
        g.add(prob, e, u, v);
        g.add(prob, e, v, u);
    }
    return g;
}

bool is_terminal(const Problem& prob, int32_t v) {
    return v == prob.source() || v == prob.target();
}

/// The connected components of the zero-demand customers that hold an edge
/// whose 2-cycle has negative cost: only there does a closed walk add no load
/// and lower the cost (has_zero_demand_negative_cycle).
std::vector<std::vector<int>> negative_zero_demand_components(const Problem& prob) {
    const auto& graph = prob.graph();
    const auto n = static_cast<size_t>(prob.num_nodes());
    auto weightless = [&](int32_t v) { return !is_terminal(prob, v) && prob.demand(0, v) <= 0.0; };
    std::vector<char> seen(n, 0);
    std::vector<std::vector<int>> out;
    for (int32_t root = 0; root < prob.num_nodes(); ++root) {
        if (seen[static_cast<size_t>(root)] != 0 || !weightless(root)) {
            continue;
        }
        std::vector<int> component{root};
        seen[static_cast<size_t>(root)] = 1;
        bool negative = false;
        for (size_t i = 0; i < component.size(); ++i) {
            const int32_t u = component[i];
            for (const auto e : graph.incident_edges(u)) {
                const int32_t v = graph.other_endpoint(e, u);
                if (!weightless(v)) {
                    continue;
                }
                negative =
                    negative || 2.0 * prob.edge_cost(e) - prob.profit(u) - prob.profit(v) < 0.0;
                if (seen[static_cast<size_t>(v)] == 0) {
                    seen[static_cast<size_t>(v)] = 1;
                    component.push_back(v);
                }
            }
        }
        if (negative) {
            out.push_back(std::move(component));
        }
    }
    return out;
}

/// Each vertex's ng-set, itself left out (ng_root_bounds); none when a
/// zero-demand component with a negative cycle does not fit in one.
std::optional<std::vector<std::vector<int>>> make_ng_sets(const Problem& prob,
                                                          int32_t num_vertices) {
    std::vector<std::vector<int>> sets(static_cast<size_t>(num_vertices));
    for (const auto& component : negative_zero_demand_components(prob)) {
        if (component.size() > static_cast<size_t>(bgspprc::kMaxNgNeighbors) + 1) {
            return std::nullopt;
        }
        for (const int v : component) {
            std::ranges::copy_if(component, std::back_inserter(sets[static_cast<size_t>(v)]),
                                 [&](int w) { return w != v; });
        }
    }
    const auto& graph = prob.graph();
    std::vector<std::pair<double, int>> near;
    for (int32_t v = 0; v < prob.num_nodes(); ++v) {
        if (is_terminal(prob, v)) {
            continue;  // on no cycle
        }
        near.clear();
        for (const auto e : graph.incident_edges(v)) {
            const int32_t w = graph.other_endpoint(e, v);
            if (!is_terminal(prob, w)) {
                near.emplace_back(prob.edge_cost(e), w);
            }
        }
        std::ranges::sort(near);
        auto& set = sets[static_cast<size_t>(v)];
        int32_t taken = 0;
        for (const auto& [cost, w] : near) {
            if (taken == kNgNeighbors || std::ssize(set) == bgspprc::kMaxNgNeighbors) {
                break;
            }
            if (std::ranges::find(set, w) == set.end()) {
                set.push_back(w);
            }
            ++taken;
        }
    }
    return sets;
}

/// The load window's end: Q_0, or the whole row's demand when that is less,
/// which no tour or path exceeds. Demands that are not whole numbers sum to a
/// load that depends on their order, so a route at exactly the end needs a
/// little slack.
double window_end(const Problem& prob) {
    const auto& demand = prob.demands();
    const double end =
        std::min(prob.capacity(), std::accumulate(demand.begin(), demand.end(), 0.0));
    const bool whole = std::ranges::all_of(demand, [](double d) { return d == std::floor(d); });
    return whole ? end : end + (1e-9 * std::max(1.0, end));
}

/// Fills `out` from the labeling's bounds over `g` within loads [0, cap].
void read_bounds(const Problem& prob, const ArcGraph& g, double cap,
                 const bgspprc::PathBounds& bounds, NgRootBounds& out) {
    const auto n = static_cast<size_t>(prob.num_nodes());
    const auto s = static_cast<size_t>(prob.source());
    const auto t = static_cast<size_t>(prob.target());
    const auto least = [](const LabelFronts& fronts) {
        std::vector<double> best;
        best.reserve(fronts.size());
        for (const auto& front : fronts) {
            double x = kInf;
            for (const Label& l : front) {
                x = std::min(x, l.cost);
            }
            best.push_back(x);
        }
        return best;
    };

    out.front_f.resize(n);
    for (size_t v = 0; v < n; ++v) {
        for (const auto& step : bounds.prefixes.at(static_cast<int>(v))) {
            out.front_f[v].push_back({step.cost, step.load[0]});
        }
    }
    // What the source collects is on its arcs, so not yet in its own label.
    out.front_f[s] = {{-prob.profit(prob.source()), prob.demand(prob.source())}};
    out.f = least(out.front_f);

    if (prob.is_tour()) {  // a tour's rest is, the other way round, a path from the depot
        out.front_b = out.front_f;
        out.b = out.f;
    } else {
        // A suffix leaves out what its first node collects, but for the
        // source, and its load is the most the part up to that node may have:
        // less than the node's own demand, and the suffix fits no path. The
        // slack is over the library's own on a load.
        const double slack = 2e-9 * std::max(1.0, cap);
        out.front_b.resize(n);
        for (size_t v = 0; v < n; ++v) {
            const auto node = static_cast<int32_t>(v);
            const double profit = v == s ? 0.0 : prob.profit(node);
            const double demand = v == s ? 0.0 : prob.demand(node);
            for (const auto& step : bounds.suffixes.at(node)) {
                if (step.load[0] >= demand - slack) {
                    out.front_b[v].push_back({step.cost - profit, cap - step.load[0] + demand});
                }
            }
        }
        out.front_b[t] = {{-prob.profit(prob.target()), prob.demand(prob.target())}};
        out.b = least(out.front_b);
    }

    out.edge_lb.assign(static_cast<size_t>(prob.num_edges()), kInf);
    for (size_t a = 0; a < g.edge.size(); ++a) {
        auto& lb = out.edge_lb[static_cast<size_t>(g.edge[a])];
        lb = std::min(lb, bounds.through[a]);
    }
}

}  // namespace

bool parse_root_ng(std::string_view value) {
    if (value == "walk" || value == "ng") {
        return value == "ng";
    }
    throw std::invalid_argument("labeling_root must be walk or ng, got '" + std::string(value) +
                                "'");
}

NgRootBounds ng_root_bounds(const Problem& prob, int64_t max_queue_pops,
                            LabelingDeadline deadline) {
    NgRootBounds out;
    const ArcGraph g = make_arc_graph(prob);
    const auto ng_sets = make_ng_sets(prob, g.num_vertices);
    if (!ng_sets) {
        return out;
    }
    const auto num_arcs = static_cast<int>(g.from.size());
    const double cap = window_end(prob);

    const std::vector<double> lb(static_cast<size_t>(g.num_vertices), 0.0);
    const std::vector<double> ub(static_cast<size_t>(g.num_vertices), cap);
    const double* const arc_resource = g.load.data();
    const double* const vertex_lb = lb.data();
    const double* const vertex_ub = ub.data();
    bgspprc::ProblemView view;
    view.n_vertices = g.num_vertices;
    view.source = g.source;
    view.sink = g.sink;
    view.n_arcs = num_arcs;
    view.arc_from = g.from.data();
    view.arc_to = g.to.data();
    view.arc_base_cost = g.cost.data();
    view.n_resources = 1;
    view.arc_resource = &arc_resource;
    view.vertex_lb = &vertex_lb;
    view.vertex_ub = &vertex_ub;

    const double arcs_per_vertex =
        std::max(1.0, static_cast<double>(num_arcs) / static_cast<double>(g.num_vertices));
    WorkLimit limit(
        max_queue_pops > 0 ? 2.0 * static_cast<double>(max_queue_pops) * arcs_per_vertex : kInf,
        deadline);

    using Pack = bgspprc::ResourcePack<WorkGuard, bgspprc::NgPathResource>;
    using Solver = bgspprc::Solver<Pack>;
    Solver::Options options;
    const double buckets =
        std::clamp(std::floor(kMaxBucketArcs / std::max(1, num_arcs)), 1.0, kMaxBuckets);
    options.bucket_steps = {cap > 0.0 ? cap / buckets : 1.0, 0.0};
    options.max_scc_labels = std::numeric_limits<int>::max();  // `limit` decides
    try {
        limit.check_clock();
        Solver solver(
            view,
            Pack(WorkGuard(limit), bgspprc::NgPathResource(g.num_vertices, num_arcs, g.from.data(),
                                                           g.to.data(), *ng_sets)),
            options);
        solver.build();
        limit.check_clock();
        if (const auto bounds = solver.label_path_bounds(bgspprc::INF)) {
            read_bounds(prob, g, cap, *bounds, out);
        }
    } catch (const LabelingStopped&) {
        out.timed_out = limit.timed_out();
    }
    return out;
}

}  // namespace cptp::preprocess
