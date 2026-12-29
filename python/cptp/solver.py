"""High-level convenience wrapper around the C++ CPTP solver."""

from collections.abc import Sequence

import numpy as np

from cptp._cptp import Model as _Model
from cptp._cptp import SolveResult


def solve(
    num_nodes: int,
    edges: np.ndarray,
    edge_costs: np.ndarray,
    profits: np.ndarray,
    demands: np.ndarray,
    capacity: float | Sequence[float] | np.ndarray,
    depot: int = 0,
    source: int | None = None,
    target: int | None = None,
    time_limit: float | None = None,
    num_threads: int | None = None,
    verbose: bool | None = None,
    edge_amounts: np.ndarray | None = None,
    edge_limits: float | Sequence[float] | np.ndarray | None = None,
    edge_node_amounts: np.ndarray | None = None,
) -> SolveResult:
    """Solve a CPTP instance.

    The options that choose which capacity rows each component uses
    (capacity_cut_rows, capacity_cut_surrogate, labeling_rows, labeling_join,
    labeling_2cycle, labeling_root, labeling_root_rows, rc_fixing_labeling) are not
    arguments here: pass them to Model.solve. The docs' Method page, under "Several
    capacity rows", lists them with their defaults. time_limit, num_threads and
    verbose left at None take cptp-solve's defaults (cptp-solve --help lists every
    option with its default).

    Args:
        num_nodes: Number of nodes in the graph.
        edges: (num_edges, 2) array of (tail, head) pairs.
        edge_costs: (num_edges,) array of edge costs (can be negative).
        profits: (n,) array of node profits.
        demands: (n,) array of node demands for one capacity row, or an (m, n)
            array with one row per capacity row, m >= 1.
        capacity: The capacity when demands is (n,), or m capacities when
            demands is (m, n). A solution satisfies every row:
            sum_i demands[k, i] y_i <= capacity[k].
        depot: Depot node index (default 0). Sets source = target = depot (tour).
        source: Source node for s-t path. Overrides depot if set.
        target: Target node for s-t path. Overrides depot if set.
        time_limit: Wall-clock limit in seconds, preprocessing included. None
            (the default) sets no limit.
        num_threads: Threads for HiGHS and cptp's own parallel work. None (the
            default) uses half the hardware threads, rounded up.
        verbose: Print the solver's log (option output_flag). None (the
            default) prints it, as cptp-solve does; False hides it.
        edge_amounts: (R, num_edges) array of edge amounts l^r_e, one row per
            edge resource row, or None (the default) for none. A solution
            satisfies every row: sum_e edge_amounts[r, e] x_e +
            sum_i edge_node_amounts[r, i] y_i <= edge_limits[r], a tour's
            depot edge used twice counting twice.
        edge_limits: The R limits L_r, given exactly when edge_amounts is.
        edge_node_amounts: (R, n) array of node amounts a^r_i of the edge rows,
            or None (the default) for all 0.

    Returns:
        SolveResult with tour, objective, gap, etc.
    """
    model = _Model()
    model.set_graph(
        num_nodes,
        np.ascontiguousarray(edges, dtype=np.int32),
        np.ascontiguousarray(edge_costs, dtype=np.float64),
    )

    if source is not None or target is not None:
        model.set_source(source if source is not None else depot)
        model.set_target(target if target is not None else depot)
    else:
        model.set_depot(depot)

    model.set_profits(np.ascontiguousarray(profits, dtype=np.float64))
    demand_rows = np.asarray(demands, dtype=np.float64)
    if demand_rows.ndim == 1:
        # Any scalar float() took before (0-d arrays, Decimal, ...), but not m values.
        scalar = np.asarray(capacity, dtype=np.float64)
        if scalar.ndim != 0:
            raise ValueError("capacity must be a number when demands is one-dimensional")
        model.add_capacity_resource(np.ascontiguousarray(demand_rows), float(scalar))
    else:
        capacities = np.atleast_1d(np.asarray(capacity, dtype=np.float64))
        if demand_rows.ndim != 2 or capacities.shape != (demand_rows.shape[0],):
            raise ValueError("demands must be (m, n) with one capacity per row")
        if demand_rows.shape[0] == 0:
            # m = 0 would add no row and solve uncapacitated.
            raise ValueError("demands must have at least one capacity row")
        for row, limit in zip(demand_rows, capacities, strict=True):
            model.add_capacity_resource(np.ascontiguousarray(row), float(limit))

    _add_edge_rows(model, num_nodes, edge_amounts, edge_limits, edge_node_amounts)
    return model.solve(_given_options(time_limit, num_threads, verbose))


def _add_edge_rows(
    model: _Model,
    num_nodes: int,
    edge_amounts: np.ndarray | None,
    edge_limits: float | Sequence[float] | np.ndarray | None,
    edge_node_amounts: np.ndarray | None,
) -> None:
    """Add solve()'s edge resource rows to the model."""
    if edge_amounts is None:
        if edge_limits is not None or edge_node_amounts is not None:
            raise ValueError("edge_limits and edge_node_amounts need edge_amounts")
        return
    if edge_limits is None:
        raise ValueError("edge_amounts needs edge_limits")
    amounts = np.asarray(edge_amounts, dtype=np.float64)
    limits = np.atleast_1d(np.asarray(edge_limits, dtype=np.float64))
    if amounts.ndim != 2 or limits.shape != (amounts.shape[0],):
        raise ValueError("edge_amounts must be (R, num_edges) with one edge limit per row")
    if edge_node_amounts is None:
        node_amounts = np.zeros((amounts.shape[0], num_nodes))
    else:
        node_amounts = np.asarray(edge_node_amounts, dtype=np.float64)
        if node_amounts.shape != (amounts.shape[0], num_nodes):
            raise ValueError("edge_node_amounts must be (R, n), one row per edge row")
    for row, limit, nodes in zip(amounts, limits, node_amounts, strict=True):
        model.add_edge_resource(
            np.ascontiguousarray(row), float(limit), np.ascontiguousarray(nodes)
        )


def _given_options(
    time_limit: float | None, num_threads: int | None, verbose: bool | None
) -> list[tuple[str, str]]:
    """The solver options of the arguments given; the solver's defaults apply to the rest."""
    options: list[tuple[str, str]] = []
    if time_limit is not None:
        options.append(("time_limit", str(time_limit)))
    if num_threads is not None:
        options.append(("threads", str(num_threads)))
    if verbose is not None:
        options.append(("output_flag", "true" if verbose else "false"))
    return options
