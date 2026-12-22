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

/// The directed graph the labeling runs on. A path's arc costs (arc_costs)
/// sum to the objective of the tour or path it stands for, and its loads to
/// the route's.
struct ArcGraph {
    int32_t num_vertices = 0;
    int32_t source = 0;
    int32_t sink = 0;
    std::vector<int> from;
    std::vector<int> to;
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
        load.push_back((closes ? 0.0 : prob.demand(0, v)) + (leaves ? prob.demand(0, s) : 0.0));
        edge.push_back(e);
    }

    /// Fills `cost` per arc: c_e - p_head, and - p_s out of the source. The
    /// depot's copy has no profit.
    void arc_costs(std::span<const double> edge_costs, std::span<const double> profits,
                   std::vector<double>& cost) const {
        cost.resize(edge.size());
        for (size_t a = 0; a < edge.size(); ++a) {
            const auto head = static_cast<size_t>(to[a]);
            cost[a] = edge_costs[static_cast<size_t>(edge[a])] -
                      (head < profits.size() ? profits[head] : 0.0) -
                      (from[a] == source ? profits[static_cast<size_t>(source)] : 0.0);
        }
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

/// A connected component of the zero-demand customers: only there does a
/// closed walk add no load.
struct WeightlessComponent {
    std::vector<int> nodes;
    std::vector<int32_t> edges;
};

/// The components with an edge.
std::vector<WeightlessComponent> weightless_components(const Problem& prob) {
    const auto& graph = prob.graph();
    const auto n = static_cast<size_t>(prob.num_nodes());
    auto weightless = [&](int32_t v) { return !is_terminal(prob, v) && prob.demand(0, v) <= 0.0; };
    std::vector<char> seen(n, 0);
    std::vector<WeightlessComponent> out;
    for (int32_t root = 0; root < prob.num_nodes(); ++root) {
        if (seen[static_cast<size_t>(root)] != 0 || !weightless(root)) {
            continue;
        }
        WeightlessComponent component{.nodes = {root}, .edges = {}};
        seen[static_cast<size_t>(root)] = 1;
        for (size_t i = 0; i < component.nodes.size(); ++i) {
            const int32_t u = component.nodes[i];
            for (const auto e : graph.incident_edges(u)) {
                const int32_t v = graph.other_endpoint(e, u);
                if (!weightless(v)) {
                    continue;
                }
                if (u == graph.edge_source(e)) {  // once per edge
                    component.edges.push_back(e);
                }
                if (seen[static_cast<size_t>(v)] == 0) {
                    seen[static_cast<size_t>(v)] = 1;
                    component.nodes.push_back(v);
                }
            }
        }
        if (!component.edges.empty()) {
            out.push_back(std::move(component));
        }
    }
    return out;
}

/// Whether one of the edges has a 2-cycle of negative cost. A closed walk
/// costs half the sum of its edges' 2-cycles, so without one no closed walk
/// lowers the cost (has_zero_demand_negative_cycle).
bool has_negative_cycle(const Problem& prob, std::span<const int32_t> edges,
                        std::span<const double> edge_costs, std::span<const double> profits) {
    const auto& graph = prob.graph();
    return std::ranges::any_of(edges, [&](int32_t e) {
        return 2.0 * edge_costs[static_cast<size_t>(e)] -
                   profits[static_cast<size_t>(graph.edge_source(e))] -
                   profits[static_cast<size_t>(graph.edge_target(e))] <
               0.0;
    });
}

struct NgSets {
    std::vector<std::vector<int>> of;  // per vertex, itself left out
    /// The edges between zero-demand customers whose component the sets do not
    /// cover: no bounds under costs that give them a negative cycle.
    std::vector<int32_t> uncovered;
};

/// The ng-sets NgLabeling describes.
NgSets make_ng_sets(const Problem& prob, int32_t num_vertices, NgCosts costs) {
    NgSets out;
    auto& sets = out.of;
    sets.resize(static_cast<size_t>(num_vertices));
    for (const auto& component : weightless_components(prob)) {
        const bool fits =
            component.nodes.size() <= static_cast<size_t>(bgspprc::kMaxNgNeighbors) + 1;
        if (!fits ||
            (costs == NgCosts::kProblem &&
             !has_negative_cycle(prob, component.edges, prob.edge_costs(), prob.profits()))) {
            out.uncovered.insert(out.uncovered.end(), component.edges.begin(),
                                 component.edges.end());
            continue;
        }
        for (const int v : component.nodes) {
            std::ranges::copy_if(component.nodes, std::back_inserter(sets[static_cast<size_t>(v)]),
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
    return out;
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

/// Fills `out` from the labeling's bounds over `g` within loads [0, cap],
/// under node profits `profits`.
void read_bounds(const Problem& prob, std::span<const double> profits, const ArcGraph& g,
                 double cap, const bgspprc::PathBounds& bounds, NgBounds& out) {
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
    out.front_f[s] = {{-profits[s], prob.demand(prob.source())}};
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
            const double profit = v == s ? 0.0 : profits[v];
            const double demand = v == s ? 0.0 : prob.demand(node);
            for (const auto& step : bounds.suffixes.at(node)) {
                if (step.load[0] >= demand - slack) {
                    out.front_b[v].push_back({step.cost - profit, cap - step.load[0] + demand});
                }
            }
        }
        out.front_b[t] = {{-profits[t], prob.demand(prob.target())}};
        out.b = least(out.front_b);
    }

    out.edge_lb.assign(static_cast<size_t>(prob.num_edges()), kInf);
    for (size_t a = 0; a < g.edge.size(); ++a) {
        auto& lb = out.edge_lb[static_cast<size_t>(g.edge[a])];
        lb = std::min(lb, bounds.through[a]);
    }
}

}  // namespace

bool parse_ng_option(std::string_view option, std::string_view value) {
    if (value == "walk" || value == "ng") {
        return value == "ng";
    }
    throw std::invalid_argument(std::string(option) + " must be walk or ng, got '" +
                                std::string(value) + "'");
}

/// The solver points into the members before it, so an Impl stays where it is.
struct NgLabeling::Impl {
    using Pack = bgspprc::ResourcePack<WorkGuard, bgspprc::NgPathResource>;
    using Solver = bgspprc::Solver<Pack>;

    const Problem& prob;
    ArcGraph g;
    NgSets sets;
    double cap;
    std::vector<double> base_cost;   // at the problem's costs, never changed once built
    std::vector<double> round_cost;  // at the round's
    std::vector<double> lb;
    std::vector<double> ub;
    const double* arc_resource = nullptr;
    const double* vertex_lb = nullptr;
    const double* vertex_ub = nullptr;
    bgspprc::ProblemView view;
    WorkLimit limit{kInf, kNoLabelingDeadline};  // the round's
    std::unique_ptr<Solver> solver;              // from the first round that gets to it

    Impl(const Problem& p, NgCosts costs)
        : prob(p),
          g(make_arc_graph(p)),
          sets(make_ng_sets(p, g.num_vertices, costs)),
          cap(window_end(p)),
          lb(static_cast<size_t>(g.num_vertices), 0.0),
          ub(static_cast<size_t>(g.num_vertices), cap),
          arc_resource(g.load.data()),
          vertex_lb(lb.data()),
          vertex_ub(ub.data()) {
        g.arc_costs(p.edge_costs(), p.profits(), base_cost);
        view.n_vertices = g.num_vertices;
        view.source = g.source;
        view.sink = g.sink;
        view.n_arcs = num_arcs();
        view.arc_from = g.from.data();
        view.arc_to = g.to.data();
        view.arc_base_cost = base_cost.data();
        view.n_resources = 1;
        view.arc_resource = &arc_resource;
        view.vertex_lb = &vertex_lb;
        view.vertex_ub = &vertex_ub;
    }

    [[nodiscard]] int num_arcs() const { return static_cast<int>(g.edge.size()); }

    [[nodiscard]] double max_extensions(int64_t max_queue_pops) const {
        const double arcs_per_vertex =
            std::max(1.0, static_cast<double>(num_arcs()) / static_cast<double>(g.num_vertices));
        return max_queue_pops > 0 ? 2.0 * static_cast<double>(max_queue_pops) * arcs_per_vertex
                                  : kInf;
    }

    [[nodiscard]] std::unique_ptr<Solver> make_solver() {
        Solver::Options options;
        const double buckets =
            std::clamp(std::floor(kMaxBucketArcs / std::max(1, num_arcs())), 1.0, kMaxBuckets);
        options.bucket_steps = {cap > 0.0 ? cap / buckets : 1.0, 0.0};
        options.max_scc_labels = std::numeric_limits<int>::max();  // `limit` decides
        auto made = std::make_unique<Solver>(
            view,
            Pack(WorkGuard(limit), bgspprc::NgPathResource(g.num_vertices, num_arcs(),
                                                           g.from.data(), g.to.data(), sets.of)),
            options);
        made->build();
        return made;
    }
};

NgLabeling::NgLabeling(const Problem& prob, NgCosts costs)
    : impl_(std::make_unique<Impl>(prob, costs)) {}

NgLabeling::~NgLabeling() = default;

NgBounds NgLabeling::bounds(std::span<const double> edge_costs, std::span<const double> profits,
                            int64_t max_queue_pops, LabelingDeadline deadline) {
    Impl& im = *impl_;
    NgBounds out;
    if (has_negative_cycle(im.prob, im.sets.uncovered, edge_costs, profits)) {
        return out;
    }
    im.limit = WorkLimit(im.max_extensions(max_queue_pops), deadline);
    try {
        im.limit.check_clock();
        if (!im.solver) {
            im.solver = im.make_solver();
        }
        // The grid does not depend on the costs, and the labeling starts from
        // nothing, so new costs are all a round needs. The library would keep
        // eliminated arcs, fixed buckets and warm labels from one round to the
        // next, so none of those is ever asked of it: its tighter bounds for
        // whole-number loads are not proven after them.
        im.g.arc_costs(edge_costs, profits, im.round_cost);
        im.solver->update_arc_costs(im.round_cost);
        im.limit.check_clock();
        if (const auto bounds = im.solver->label_path_bounds(bgspprc::INF)) {
            read_bounds(im.prob, profits, im.g, im.cap, *bounds, out);
        }
    } catch (const LabelingStopped&) {
        out.timed_out = im.limit.timed_out();
    }
    return out;
}

NgBounds NgLabelingPool::bounds(std::span<const double> edge_costs, std::span<const double> profits,
                                int64_t max_queue_pops, LabelingDeadline deadline) {
    std::unique_ptr<NgLabeling> labeling;
    {
        const std::scoped_lock lock(mutex_);
        if (!idle_.empty()) {
            labeling = std::move(idle_.back());
            idle_.pop_back();
        }
    }
    if (!labeling) {
        labeling = std::make_unique<NgLabeling>(prob_);
    }
    auto out = labeling->bounds(edge_costs, profits, max_queue_pops, deadline);
    const std::scoped_lock lock(mutex_);
    idle_.push_back(std::move(labeling));
    return out;
}

size_t NgLabelingPool::idle() const {
    const std::scoped_lock lock(mutex_);
    return idle_.size();
}

NgBounds ng_root_bounds(const Problem& prob, int64_t max_queue_pops, LabelingDeadline deadline) {
    return NgLabeling(prob, NgCosts::kProblem)
        .bounds(prob.edge_costs(), prob.profits(), max_queue_pops, deadline);
}

}  // namespace cptp::preprocess
