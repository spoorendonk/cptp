#include "preprocess/ng_labeling.h"

#include "sep/capacity_rows.h"

#include <algorithm>
#include <array>
#include <bgspprc/resources/ng_path.h>
#include <bgspprc/solver.h>
#include <chrono>
#include <cmath>
#include <exception>
#include <iterator>
#include <limits>
#include <new>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>

namespace cptp::preprocess {

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

/// Bucket arcs the grid may lay per direction: fewer buckets on a large
/// graph keep its setup short.
constexpr double kMaxBucketArcs = 1e7;
constexpr double kMaxBuckets = 100.0;

/// The option values in the order of NgRows.
constexpr std::array<std::string_view, 5> kNgRowsNames = {"first", "capacity", "edge", "both",
                                                          "surrogate"};

/// Thrown out of the library to stop it: it has no deadline, but lets an
/// exception of a resource or of its executor through.
struct LabelingStopped : std::exception {};

bool past(LabelingDeadline deadline) {
    return deadline != kNoLabelingDeadline && std::chrono::steady_clock::now() >= deadline;
}

/// The labeling's work so far, against its budget and its deadline.
class WorkLimit {
public:
    /// `last_check`: the clock check taken as past the deadline whatever the
    /// time, 0 for none (NgLabeling::expire_at_check).
    WorkLimit(double max_extensions, LabelingDeadline deadline, int64_t last_check = 0)
        : max_extensions_(max_extensions), deadline_(deadline), last_check_(last_check) {}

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
        if (++checks_ == last_check_ || past(deadline_)) {
            timed_out_ = true;
            throw LabelingStopped();
        }
    }

    [[nodiscard]] bool timed_out() const { return timed_out_; }

private:
    static constexpr int64_t kClockSteps = 64;
    double max_extensions_;
    LabelingDeadline deadline_;
    int64_t last_check_;
    int64_t checks_ = 0;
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

/// Runs the library's loops in order on the calling thread, as its
/// SequentialExecutor does, and reads the clock in them: the grid's setup and
/// the completion bounds extend no label, so no resource sees them.
class StoppableExecutor {
public:
    explicit StoppableExecutor(WorkLimit& limit) : limit_(&limit) {}

    void parallel_for(int begin, int end, auto&& f) const {
        limit_->check_clock();
        for (int i = begin; i < end; ++i) {
            limit_->count_step();
            f(i);
        }
    }

    void parallel_for_chunked(int begin, int end, auto&& f) const {
        limit_->check_clock();
        if (begin < end) {
            f(begin, end, 0);
        }
    }

    void parallel_invoke(auto&& f, auto&& g) const {
        f();
        g();
    }

    [[nodiscard]] int n_threads() const { return 1; }

private:
    WorkLimit* limit_;  // not owned
};

/// A main resource: what a route consumes on its edges and at its nodes, and
/// the end of the load window, which no route the solver accepts exceeds.
struct CarriedRow {
    std::vector<double> edge;  // per edge; zeros for a capacity row
    std::vector<double> node;  // per node
    double end = 0.0;
};

/// The load window's end of a row with these amounts: its limit, or what the
/// whole row can add up to when that is less: every node's amount, and at
/// every node the most of an edge there, since a route has no more edges than
/// nodes and each is the edge into another node. Amounts that are not whole
/// numbers sum to a load that depends on their order, so a route at exactly
/// the end needs a little slack.
double window_end(const Problem& prob, const CarriedRow& row, double limit) {
    double total = std::accumulate(row.node.begin(), row.node.end(), 0.0);
    for (int32_t v = 0; v < prob.num_nodes(); ++v) {
        double most = 0.0;
        for (const auto e : prob.graph().incident_edges(v)) {
            most = std::max(most, row.edge[static_cast<size_t>(e)]);
        }
        total += most;
    }
    const double end = std::min(limit, total);
    const auto whole = [](double a) { return a == std::floor(a); };
    return std::ranges::all_of(row.node, whole) && std::ranges::all_of(row.edge, whole)
               ? end
               : end + (1e-9 * std::max(1.0, end));
}

CarriedRow capacity_row(const Problem& prob, int32_t k) {
    CarriedRow row{.edge = std::vector<double>(static_cast<size_t>(prob.num_edges()), 0.0),
                   .node = prob.demands(k)};
    row.end = window_end(prob, row, prob.capacity(k));
    return row;
}

/// Takes amounts too small to count in a load near the window's end as 0,
/// which only lowers consumption: a cycle of them would never take up load,
/// and as 0 it counts as weightless.
void drop_lost_amounts(CarriedRow& row) {
    const double least = 1e-12 * row.end;
    for (auto* amounts : {&row.edge, &row.node}) {
        std::ranges::replace_if(*amounts, [&](double a) { return a < least; }, 0.0);
    }
}

CarriedRow edge_row(const Problem& prob, int32_t r) {
    const auto& given = prob.edge_row(r);
    CarriedRow row{.edge = given.edge_amounts, .node = given.node_amounts};
    // Problem::satisfies_edge_rows lets a route pass the limit by its tolerance.
    constexpr double kAccepted = 1e-6;
    row.end = window_end(prob, row, given.limit + kAccepted);
    drop_lost_amounts(row);
    return row;
}

/// The sum of the rows, each times 1 / limit. A route within every row is
/// within the sum of their windows, scaled alike.
CarriedRow surrogate_of(const Problem& prob, const NgCarriedRows& rows) {
    CarriedRow sum{.edge = std::vector<double>(static_cast<size_t>(prob.num_edges()), 0.0),
                   .node = std::vector<double>(static_cast<size_t>(prob.num_nodes()), 0.0)};
    const auto add = [&](const CarriedRow& row, double limit) {
        for (size_t e = 0; e < sum.edge.size(); ++e) {
            sum.edge[e] += row.edge[e] / limit;
        }
        for (size_t v = 0; v < sum.node.size(); ++v) {
            sum.node[v] += row.node[v] / limit;
        }
        sum.end += row.end / limit;
    };
    for (const int32_t k : rows.capacity) {
        add(capacity_row(prob, k), prob.capacity(k));
    }
    for (const int32_t r : rows.edge) {
        add(edge_row(prob, r), prob.edge_row(r).limit);
    }
    sum.end += 1e-9 * std::max(1.0, sum.end);  // rounding in the shares and their sums
    drop_lost_amounts(sum);
    return sum;
}

/// The main resources of a choice: one, or two for kBoth with both rows there.
std::vector<CarriedRow> make_rows(const Problem& prob, const NgCarriedRows& rows, NgRows choice) {
    std::vector<CarriedRow> out;
    if (choice == NgRows::kSurrogate && rows.capacity.size() + rows.edge.size() > 1) {
        out.push_back(surrogate_of(prob, rows));
        return out;
    }
    for (const int32_t k : rows.capacity) {
        out.push_back(capacity_row(prob, k));
    }
    for (const int32_t r : rows.edge) {
        out.push_back(edge_row(prob, r));
    }
    return out;
}

/// How tight a row is (ng_carried_rows): the least is the tightest.
using Tightness = std::pair<int32_t, double>;  // customers that fit, limit / total weight

Tightness tightness(const Problem& prob, const std::vector<double>& weights, double limit) {
    std::vector<double> customers;
    for (int32_t v = 0; v < prob.num_nodes(); ++v) {
        if (!sep::is_terminal(prob, v)) {
            customers.push_back(weights[static_cast<size_t>(v)]);
        }
    }
    std::ranges::sort(customers);
    double load = sep::terminal_demand(prob, weights);
    int32_t fit = 0;
    for (const double w : customers) {
        load += w;
        if (load > limit * (1.0 + 1e-9)) {
            break;
        }
        ++fit;
    }
    const double total = std::accumulate(weights.begin(), weights.end(), 0.0);
    return {fit, total > 0.0 ? limit / total : kInf};
}

std::vector<int32_t> limited_capacity_rows(const Problem& prob) {
    std::vector<int32_t> out;
    for (int32_t k = 0; k < prob.num_capacities(); ++k) {
        if (prob.capacity(k) > 0.0 && prob.capacity(k) < sep::kInfiniteCapacity) {
            out.push_back(k);
        }
    }
    return out;
}

std::vector<int32_t> limited_edge_rows(const Problem& prob) {
    std::vector<int32_t> out;
    for (int32_t r = 0; r < prob.num_edge_rows(); ++r) {
        if (prob.edge_row(r).limit > 0.0 && prob.edge_row(r).limit < kNoEdgeRowLimit) {
            out.push_back(r);
        }
    }
    return out;
}

/// The tightest of `rows` alone, by `measure`; none when there is none.
template <typename Measure>
std::vector<int32_t> tightest(const std::vector<int32_t>& rows, Measure measure) {
    if (rows.empty()) {
        return {};
    }
    return {std::ranges::min(rows, {}, [&](int32_t i) { return std::pair(measure(i), i); })};
}

/// The directed graph the labeling runs on. A path's arc costs (arc_costs)
/// sum to the objective of the tour or path it stands for, and its loads
/// (arc_loads) to the route's.
struct ArcGraph {
    int32_t num_vertices = 0;
    int32_t source = 0;
    int32_t sink = 0;
    std::vector<int> from;
    std::vector<int> to;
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
        from.push_back(u);
        to.push_back(v);
        edge.push_back(e);
    }

    /// What each arc consumes of `row`: its edge's amount and its head's, and
    /// the source's out of it. The depot's copy has no amount.
    [[nodiscard]] std::vector<double> arc_loads(const CarriedRow& row) const {
        std::vector<double> load(edge.size());
        for (size_t a = 0; a < edge.size(); ++a) {
            const auto head = static_cast<size_t>(to[a]);
            load[a] = (head < row.node.size() ? row.node[head] : 0.0) +
                      (from[a] == source ? row.node[static_cast<size_t>(source)] : 0.0) +
                      row.edge[static_cast<size_t>(edge[a])];
        }
        return load;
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

using sep::is_terminal;

/// Customers connected through edges that consume nothing in any row carried,
/// and those edges: only there does a closed walk add no load.
struct WeightlessComponent {
    std::vector<int> nodes;
    std::vector<int32_t> edges;
};

/// The components with an edge.
std::vector<WeightlessComponent> weightless_components(const Problem& prob,
                                                       std::span<const CarriedRow> rows) {
    const auto& graph = prob.graph();
    const auto n = static_cast<size_t>(prob.num_nodes());
    const auto weightless = [&](int32_t v) {
        return !is_terminal(prob, v) && std::ranges::all_of(rows, [&](const CarriedRow& row) {
            return row.node[static_cast<size_t>(v)] <= 0.0;
        });
    };
    const auto weightless_edge = [&](int32_t e) {
        return std::ranges::all_of(
            rows, [&](const CarriedRow& row) { return row.edge[static_cast<size_t>(e)] <= 0.0; });
    };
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
                if (!weightless(v) || !weightless_edge(e)) {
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
    /// The weightless edges whose component the sets do not cover: no bounds
    /// under costs that give them a negative cycle.
    std::vector<int32_t> uncovered;
};

/// The ng-sets NgLabeling describes.
NgSets make_ng_sets(const Problem& prob, std::span<const CarriedRow> rows, int32_t num_vertices,
                    NgCosts costs) {
    NgSets out;
    auto& sets = out.of;
    sets.resize(static_cast<size_t>(num_vertices));
    for (const auto& component : weightless_components(prob, rows)) {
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

/// Fills `out` from the labeling's bounds over `g` within the windows of
/// `rows`, under node profits `profits`. The fronts are by the first row's
/// load, and stay only when `by_load` says that is what their readers expect.
void read_bounds(const Problem& prob, std::span<const double> profits, const ArcGraph& g,
                 std::span<const CarriedRow> rows, bool by_load, const bgspprc::PathBounds& bounds,
                 NgBounds& out) {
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
        // less than the node's own amount in any row, and the suffix fits no
        // path. The slack is over the library's own on a load.
        out.front_b.resize(n);
        for (size_t v = 0; v < n; ++v) {
            const double profit = v == s ? 0.0 : profits[v];
            const auto amount = [&](const CarriedRow& row) { return v == s ? 0.0 : row.node[v]; };
            for (const auto& step : bounds.suffixes.at(static_cast<int>(v))) {
                bool fits = true;
                for (size_t r = 0; r < rows.size(); ++r) {
                    const double slack = 2e-9 * std::max(1.0, rows[r].end);
                    fits = fits && step.load.at(r) >= amount(rows[r]) - slack;
                }
                if (fits) {
                    out.front_b[v].push_back({step.cost - profit, rows.front().end - step.load[0] +
                                                                      amount(rows.front())});
                }
            }
        }
        out.front_b[t] = {{-profits[t], prob.demand(prob.target())}};
        out.b = least(out.front_b);
    }
    if (!by_load) {
        out.front_f.clear();
        out.front_b.clear();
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

NgRows parse_ng_rows(std::string_view value) {
    for (size_t i = 0; i < kNgRowsNames.size(); ++i) {
        if (kNgRowsNames.at(i) == value) {
            return static_cast<NgRows>(i);
        }
    }
    throw std::invalid_argument(
        "labeling_root_rows must be first, capacity, edge, both or surrogate, got '" +
        std::string(value) + "'");
}

std::string ng_rows_name(NgRows rows) {
    return std::string(kNgRowsNames.at(static_cast<size_t>(rows)));
}

NgCarriedRows ng_carried_rows(const Problem& prob, NgRows rows) {
    NgCarriedRows out;
    if (rows == NgRows::kSurrogate) {
        out.capacity = limited_capacity_rows(prob);
        out.edge = limited_edge_rows(prob);
    }
    if (rows == NgRows::kCapacity || rows == NgRows::kBoth) {
        out.capacity = tightest(limited_capacity_rows(prob), [&](int32_t k) {
            return tightness(prob, prob.demands(k), prob.capacity(k));
        });
    }
    if (rows == NgRows::kEdge || rows == NgRows::kBoth) {
        out.edge = tightest(limited_edge_rows(prob), [&](int32_t r) {
            const auto& row = prob.edge_row(r);
            return tightness(prob, sep::edge_node_weights(prob, row), row.limit);
        });
    }
    if (out.capacity.empty() && out.edge.empty()) {
        out.capacity = {0};
    }
    return out;
}

/// The solver points into the members before it, so an Impl stays where it is.
struct NgLabeling::Impl {
    using Pack = bgspprc::ResourcePack<WorkGuard, bgspprc::NgPathResource>;
    using Solver = bgspprc::Solver<Pack, StoppableExecutor>;

    const Problem& prob;
    ArcGraph g;
    std::vector<CarriedRow> rows;  // the main resources: one or two
    bool by_load;                  // whether they are capacity row 0 alone
    NgSets sets;
    std::vector<double> base_cost;           // at the problem's costs, never changed once built
    std::vector<double> round_cost;          // at the round's
    std::vector<double> lb;                  // per vertex, the same for every row
    std::vector<std::vector<double>> loads;  // per row and arc
    std::vector<std::vector<double>> ub;     // per row and vertex
    std::vector<const double*> arc_resource;
    std::vector<const double*> vertex_lb;
    std::vector<const double*> vertex_ub;
    bgspprc::ProblemView view;
    int64_t last_check = 0;                      // expire_at_check
    WorkLimit limit{kInf, kNoLabelingDeadline};  // the round's
    std::unique_ptr<Solver> solver;              // from the first round that sets it up whole

    Impl(const Problem& p, NgCosts costs, NgRows choice, const NgCarriedRows& carried)
        : prob(p),
          g(make_arc_graph(p)),
          rows(make_rows(p, carried, choice)),
          by_load(carried.edge.empty() && carried.capacity == std::vector<int32_t>{0}),
          sets(make_ng_sets(p, rows, g.num_vertices, costs)),
          lb(static_cast<size_t>(g.num_vertices), 0.0) {
        for (const CarriedRow& row : rows) {
            loads.push_back(g.arc_loads(row));
            ub.emplace_back(static_cast<size_t>(g.num_vertices), row.end);
            arc_resource.push_back(loads.back().data());
            vertex_lb.push_back(lb.data());
            vertex_ub.push_back(ub.back().data());
        }
        g.arc_costs(p.edge_costs(), p.profits(), base_cost);
        view.n_vertices = g.num_vertices;
        view.source = g.source;
        view.sink = g.sink;
        view.n_arcs = num_arcs();
        view.arc_from = g.from.data();
        view.arc_to = g.to.data();
        view.arc_base_cost = base_cost.data();
        view.n_resources = static_cast<int>(rows.size());
        view.n_main_resources = view.n_resources;
        view.arc_resource = arc_resource.data();
        view.vertex_lb = vertex_lb.data();
        view.vertex_ub = vertex_ub.data();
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
        // As many buckets a vertex with two rows as with one.
        const double per_row = rows.size() > 1 ? std::floor(std::sqrt(buckets)) : buckets;
        for (size_t r = 0; r < rows.size(); ++r) {
            options.bucket_steps.at(r) = rows[r].end > 0.0 ? rows[r].end / per_row : 1.0;
        }
        options.max_scc_labels = std::numeric_limits<int>::max();  // `limit` decides
        // Else the library takes any executor but its own for a parallel one.
        options.parallel_bidir = false;
        auto made = std::make_unique<Solver>(
            view,
            Pack(WorkGuard(limit), bgspprc::NgPathResource(g.num_vertices, num_arcs(),
                                                           g.from.data(), g.to.data(), sets.of)),
            options, StoppableExecutor(limit));
        made->build();
        return made;
    }
};

NgLabeling::NgLabeling(const Problem& prob, NgCosts costs, NgRows rows)
    : impl_(std::make_unique<Impl>(prob, costs, rows, ng_carried_rows(prob, rows))) {}

NgLabeling::~NgLabeling() = default;

void NgLabeling::expire_at_check(int64_t check) {
    impl_->last_check = check;
}

NgBounds NgLabeling::bounds(std::span<const double> edge_costs, std::span<const double> profits,
                            int64_t max_queue_pops, LabelingDeadline deadline) {
    Impl& im = *impl_;
    NgBounds out;
    if (has_negative_cycle(im.prob, im.sets.uncovered, edge_costs, profits)) {
        return out;
    }
    im.limit = WorkLimit(im.max_extensions(max_queue_pops), deadline, im.last_check);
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
            read_bounds(im.prob, profits, im.g, im.rows, im.by_load, *bounds, out);
        }
    } catch (const LabelingStopped&) {
        out.timed_out = im.limit.timed_out();
    }
    return out;
}

NgBounds NgLabelingPool::bounds(std::span<const double> edge_costs, std::span<const double> profits,
                                int64_t max_queue_pops, LabelingDeadline deadline) {
    if (past(deadline)) {  // before a new object, whose making nothing stops
        NgBounds out;
        out.timed_out = true;
        return out;
    }
    std::unique_ptr<NgLabeling> labeling;
    {
        const std::scoped_lock lock(mutex_);
        if (!idle_.empty()) {
            labeling = std::move(idle_.back());
            idle_.pop_back();
        }
    }
    if (!labeling) {
        labeling = std::make_unique<NgLabeling>(prob_, NgCosts::kAny, NgRows::kFirst);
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

NgBounds ng_root_bounds(const Problem& prob, int64_t max_queue_pops, LabelingDeadline deadline,
                        NgRows rows) {
    NgBounds none;
    if (past(deadline)) {  // before the object, whose making nothing stops
        none.timed_out = true;
        return none;
    }
    try {
        return NgLabeling(prob, NgCosts::kProblem, rows)
            .bounds(prob.edge_costs(), prob.profits(), max_queue_pops, deadline);
    } catch (const std::invalid_argument&) {  // the library refuses the grid of the load window
        return none;
    } catch (const std::bad_alloc&) {
        return none;
    }
}

}  // namespace cptp::preprocess
