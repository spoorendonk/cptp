#!/usr/bin/env python3
"""Generate the drone survey instances: battery, storage and exposure areas.

Issue #246 (part of #241). One survey drone leaves its base, flies direct legs
between fixed hover points at constant speed and weight and without wind,
hovers at the sites it picks and returns. Each site has a value, a data size
and a hover time. Time over a sensitive area (a crowd, a nature reserve) is
exposure, limited per area. Every instance is a profitable tour with

* the **battery** as edge row 1: a leg's energy is ``ceil(ALPHA * dist) +
  LEG_J`` (flying, plus take-off and braking), a site's hovering
  ``HOVER_W * h_i`` its node amount;
* the **storage** as the capacity row: the site's data size, drawn apart from
  its hover time, so the two limits are not nearly the same one;
* one **exposure** row per area, edge rows 2..k+1: an area is a disc with a
  risk level, and exposure is the time over it times the level: a leg's
  amount ``round(level * metres of the leg inside the disc / SPEED)``, a site
  inside the disc ``level * h_i`` for its hovering. The leg amounts are not
  metric (a detour can avoid a disc), which the edge row cuts allow for.

Units: metres, joules, seconds and MB. The field is ``FIELD`` metres square,
the depot at its centre, coordinates integers.

Dimensions, one instance per setting: n in ``NS``, layout in ``LAYOUTS``, tour
length in ``TOURS`` (percent of the sites the battery is sized for), travel cost
in ``COSTS``, and the areas: none, 1, or k in ``AREA_COUNTS`` (2, 5, 10), apart
or overlapping, in the fixed or the loosened series. The areas are nested: k
areas are the first k of ``MAX_AREAS``, and area 1 is the same in both overlap
modes.

**Sites.** uniform: U over the field. clustered: ``U{3..8}`` centres, each
site uniform in a ``CLUSTER_R`` disc around one of them. Per site: hover time
``U{30..300}`` s, data ``U{50..1000}`` MB and value ``U{1..100}``, drawn
independently.

**Greedy.** Insertion of the (site, leg) of the largest value per added energy
(legs and hovering) that keeps the battery and storage limits, a candidate
that does not fit dropped for good.

**Tour length.** t = round(p n) sites. Storage ``S = ceil(STORAGE_FACTOR * t *
mean data)``. The greedy from the depot alone, under S alone, stops after t
sites; the battery E is that tour's energy.

**Reference tour**, ref: the generator's own heuristic under (E, S), not the
solver. From the depot alone and from each site that fits alone, *grow*: the
greedy, then 2-opt on the energy and the greedy again until the tour stays.
On the ``KEEP`` best grown tours (value, then energy), a local search: grow,
and ruin and recreate (remove one site or two in a row, the greedy without
them) while that raises the value or keeps it and lowers the energy. ref is
the best of these. The limits below are shares of ref's use, so a ref near
the optimum makes them cut it.

**Areas.** Drawn in turn by rejection, level ``U{1..3}``. First, up to
``SITE_DRAWS`` draws: centre a site of ref moved by up to ``SHIFT`` in x and in
y, radius the distance to the q-th nearest site of ref plus ``MARGIN``, q
``U{2..4}`` (at most half of ref's sites), at most ``RADIUS_MAX``: the
optimum must leave out some of the sites the disc holds. Then as many draws
of a small disc on a point of a leg of ref, then any number near any site
(radius ``U{2 hi / 5..hi}``, ``hi = min(L / LEG_RADIUS_DIV, LEG_RADIUS_MAX)``,
L ref's length), for the placements the first kind cannot fill. A disc must
not hold the depot. apart: disjoint from every earlier disc; overlapping: its
centre within ``(r + r_j) / 2`` of some earlier disc j. The areas depend on
ref, so on (n, layout, tour length), never on k.

**Limits.** fixed: ``L_r = floor(EXPOSURE_SHARE * use_r(ref))``, with
``EXPOSURE_SHARE`` = 1/2. More rows at that tightness also shorten the tour,
so the loosened series (k >= 2) gives each of the k rows the share ``1 - (1 -
EXPOSURE_SHARE) / k`` (0.75, 0.90, 0.95): together they cut off as much of
ref's exposure as the one row of k = 1. An area ref uses less than 2 of (a
fallback disc) gets the limit 0 in both series: a no-fly zone.

**Travel cost.** zero: ``TRAVEL_COST_SCALE : 0``; positive: ``1``, a leg costs
its energy. Profit is ``P v_i`` in both, with ``P = ceil(legs(ref) /
(COST_SHARE v(ref)))``: ref's travel cost is ``COST_SHARE`` (1/6) of its
profit, about. The two files differ in that line and their names only.

**Checks**, at generation: the depot-alone tour fits every row, and some tour
of two sites fits every row of each base's tightest instances (10 areas,
fixed, per overlap mode; every other instance has a subset of their rows or
looser limits).

File format: TSPLIB with explicit ``LOWER_ROW`` weights, the leg energies;
``EDGE_LIMIT : E L_2 .. L_k+1``, row 1 ``1 SCALE 1``, exposure rows ``r i j
l`` lines, hovering in ``NODE_AMOUNT_SECTION``, data in ``DEMAND_SECTION``,
coordinates in ``DISPLAY_DATA_SECTION``, the areas on ``AREA : r x y radius
level`` lines and the parameters on a ``SURVEY :`` line.

Determinism as in ``gen_multicap.py``: SplitMix64 seeded by the first 8 bytes
of SHA-256(``survey/<n>/<layout>/<part>/<MASTER_SEED>``), no library samplers,
no libm beyond sqrt (the leg energy is exact, with ``isqrt``), and every value
written is an integer.

Outputs: the whole set under ``--out`` (default ``benchmarks/instances/survey/``,
not committed): ``n<n>/<name>.vrp``, ``manifest.sha256`` and ``settings.csv``
(per instance its parameters and limits). Committed under
``benchmarks/instances/survey-smoke/``: those two files and the ``SMOKE``
instances. ``--check`` exits 1 when the committed directory, or with ``--out``
that directory too, differs from what the script generates.

Usage: ``python benchmarks/gen_survey.py [--out DIR] [--check]``.
"""

from __future__ import annotations

import argparse
import hashlib
import heapq
import math
import sys
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

MASTER_SEED = 246
VERSION = 1

NS = (50, 100, 150, 200)
LAYOUTS = ("uniform", "clustered")
TOURS = (10, 25, 50)  # percent of the sites
COSTS = ("zero", "positive")
AREA_COUNTS = (2, 5, 10)
MAX_AREAS = max(AREA_COUNTS)
OVERLAPS = ("apart", "overlap")

FIELD = 10_000  # m, square
DEPOT = (FIELD // 2, FIELD // 2)
CLUSTERS = (3, 8)
CLUSTER_R = 1000  # m
ALPHA = 200  # J/m
LEG_J = 20_000  # J per leg: take-off and braking
HOVER_W = 700  # J/s
HOVER_S = (30, 300)
DATA_MB = (50, 1000)
VALUE = (1, 100)
STORAGE_FACTOR = Fraction(1)
SPEED = 10  # m/s
HOLDS = (2, 4)  # sites of ref a disc holds
SHIFT = 200  # m, a disc's centre from its site of ref
MARGIN = 50  # m, beyond the farthest site of ref it holds
RADIUS_MAX = 2500  # m
SITE_DRAWS = 2000  # draws around sites of ref, before discs on its legs
LEG_RADIUS_DIV = 40  # a disc on a leg: radius at most ref's length / 40
LEG_RADIUS_MAX = 500  # m
LEVEL = (1, 3)
MAX_DRAWS = 100_000
KEEP = 10  # starts the reference heuristic searches on
EXPOSURE_SHARE = Fraction(1, 2)
COST_SHARE = Fraction(1, 6)

# (n, layout, tour, areas, overlap, series, cost) of the committed instances.
SMOKE = (
    (50, "uniform", 25, 0, "", "", "zero"),
    (50, "uniform", 25, 1, "", "", "zero"),
    (50, "uniform", 25, 2, "apart", "fixed", "zero"),
    (50, "uniform", 25, 2, "overlap", "fixed", "zero"),
    (50, "uniform", 25, 5, "apart", "loosened", "zero"),
    (50, "uniform", 25, 10, "overlap", "fixed", "zero"),
    (50, "clustered", 10, 2, "overlap", "fixed", "positive"),
)

REPO = Path(__file__).resolve().parent.parent
DEFAULT_OUT = REPO / "benchmarks" / "instances" / "survey"
COMMITTED = REPO / "benchmarks" / "instances" / "survey-smoke"

MASK64 = (1 << 64) - 1


class SplitMix64:
    """SplitMix64 (Steele, Lea, Flood 2014), as in gen_multicap.py."""

    def __init__(self, seed: int) -> None:
        self.state = seed & MASK64

    def next(self) -> int:
        self.state = (self.state + 0x9E3779B97F4A7C15) & MASK64
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
        return z ^ (z >> 31)

    def randint(self, lo: int, hi: int) -> int:
        """Uniform integer in [lo, hi] by rejection (no modulo bias)."""
        span = hi - lo + 1
        if span <= 0:
            raise ValueError(f"empty range [{lo}, {hi}]")
        limit = (1 << 64) - ((1 << 64) % span)
        while True:
            v = self.next()
            if v < limit:
                return lo + v % span


def rng(n: int, layout: str, part: str) -> SplitMix64:
    key = f"survey/{n}/{layout}/{part}/{MASTER_SEED}".encode()
    return SplitMix64(int.from_bytes(hashlib.sha256(key).digest()[:8], "big"))


def ceil_sqrt(x: int) -> int:
    r = math.isqrt(x)
    return r + (r * r < x)


# --- sites ---


@dataclass
class Sites:
    """The depot (node 0) and n sites, with the battery amounts."""

    xy: list[tuple[int, int]]
    hover_s: list[int]  # per node, depot 0
    data: list[int]  # per node, depot 0
    value: list[int]  # per node, depot 0
    energy: list[list[int]]  # leg energy, 0 on the diagonal

    @property
    def size(self) -> int:
        return len(self.xy)

    def hover_j(self, i: int) -> int:
        return HOVER_W * self.hover_s[i]


def make_xy(n: int, layout: str, r: SplitMix64) -> list[tuple[int, int]]:
    if layout == "uniform":
        return [(r.randint(0, FIELD), r.randint(0, FIELD)) for _ in range(n)]
    centres = [
        (r.randint(CLUSTER_R, FIELD - CLUSTER_R), r.randint(CLUSTER_R, FIELD - CLUSTER_R))
        for _ in range(r.randint(*CLUSTERS))
    ]
    xy = []
    for _ in range(n):
        cx, cy = centres[r.randint(0, len(centres) - 1)]
        while True:
            dx = r.randint(-CLUSTER_R, CLUSTER_R)
            dy = r.randint(-CLUSTER_R, CLUSTER_R)
            if dx * dx + dy * dy <= CLUSTER_R * CLUSTER_R:
                break
        xy.append((cx + dx, cy + dy))
    return xy


def make_sites(n: int, layout: str) -> Sites:
    r = rng(n, layout, "sites")
    xy = [DEPOT, *make_xy(n, layout, r)]
    hover = [0] + [r.randint(*HOVER_S) for _ in range(n)]
    data = [0] + [r.randint(*DATA_MB) for _ in range(n)]
    value = [0] + [r.randint(*VALUE) for _ in range(n)]
    size = n + 1
    energy = [[0] * size for _ in range(size)]
    for i in range(size):
        for j in range(i):
            dx, dy = xy[i][0] - xy[j][0], xy[i][1] - xy[j][1]
            # ceil(ALPHA * sqrt(D)) exactly; the triangle inequality holds.
            e = ceil_sqrt(ALPHA * ALPHA * (dx * dx + dy * dy)) + LEG_J
            energy[i][j] = energy[j][i] = e
    return Sites(xy, hover, data, value, energy)


def legs(tour: list[int]) -> list[tuple[int, int]]:
    closed = [0, *tour, 0]
    return list(zip(closed[:-1], closed[1:], strict=True))


def tour_energy(sites: Sites, tour: list[int]) -> int:
    return sum(sites.energy[a][b] for a, b in legs(tour)) + sum(sites.hover_j(i) for i in tour)


# --- the reference heuristic ---


def greedy(
    sites: Sites,
    energy: int | None,
    storage: int,
    start: list[int],
    banned: set[int] | None = None,
    stop_at: int | None = None,
) -> list[int]:
    """Insert into ``start`` while some site fits; energy None: no battery limit.

    Sites in ``banned`` are never inserted.
    """
    size = sites.size
    e, v = sites.energy, sites.value
    nxt = [0] * size
    for a, b in legs(start):
        nxt[a] = b
    visited = [False] * size
    for i in (0, *start, *(banned or ())):
        visited[i] = True
    used_e = tour_energy(sites, start)
    used_d = sum(sites.data[i] for i in start)
    count = len(start)
    heap: list[tuple[float, int, int, int]] = []

    def push(a: int, b: int) -> None:
        for i in range(1, size):
            if not visited[i]:
                added = e[a][i] + e[i][b] - e[a][b] + sites.hover_j(i)
                heapq.heappush(heap, (-v[i] / added, i, a, b))

    for a, b in legs(start):
        push(a, b)
    while heap and (stop_at is None or count < stop_at):
        _, i, a, b = heapq.heappop(heap)
        if visited[i] or nxt[a] != b:
            continue
        added = e[a][i] + e[i][b] - e[a][b] + sites.hover_j(i)
        over_e = energy is not None and used_e + added > energy
        if over_e or used_d + sites.data[i] > storage:
            continue
        nxt[a], nxt[i] = i, b
        visited[i] = True
        used_e += added
        used_d += sites.data[i]
        count += 1
        push(a, i)
        push(i, b)
    return walk(nxt)


def walk(nxt: list[int]) -> list[int]:
    """The sites of a tour given by each node's successor, from the depot."""
    tour = []
    j = nxt[0]
    while j != 0:
        tour.append(j)
        j = nxt[j]
    return tour


def two_opt(sites: Sites, tour: list[int]) -> list[int]:
    """First-improvement 2-opt on the leg energies, to a local optimum."""
    e = sites.energy
    seq = [0, *tour, 0]
    improved = True
    while improved:
        improved = False
        for i in range(len(seq) - 3):
            for j in range(i + 2, len(seq) - 1):
                a, b, c, d = seq[i], seq[i + 1], seq[j], seq[j + 1]
                if e[a][c] + e[b][d] < e[a][b] + e[c][d]:
                    seq[i + 1 : j + 1] = reversed(seq[i + 1 : j + 1])
                    improved = True
    return seq[1:-1]


def refill(sites: Sites, energy: int, storage: int, tour: list[int]) -> list[int] | None:
    """The first improving ruin and recreate of the tour, or None.

    Remove one site, or two in a row, and insert greedily into the rest
    without them; that improves when the value rises, or stays and the
    energy falls.
    """
    value = sum(sites.value[i] for i in tour)
    used = tour_energy(sites, tour)
    for size in (1, 2):
        for p in range(len(tour) - size + 1):
            rest = tour[:p] + tour[p + size :]
            new = greedy(sites, energy, storage, two_opt(sites, rest), set(tour[p : p + size]))
            new_value = sum(sites.value[i] for i in new)
            if new_value > value or (new_value == value and tour_energy(sites, new) < used):
                return new
    return None


def grow(sites: Sites, energy: int, storage: int, tour: list[int]) -> list[int]:
    """Greedy insertion and 2-opt, in turn, until the tour stays the same."""
    tour = greedy(sites, energy, storage, tour)
    while True:
        grown = greedy(sites, energy, storage, two_opt(sites, tour))
        if grown == tour:
            return tour
        tour = grown


def search(sites: Sites, energy: int, storage: int, tour: list[int]) -> list[int]:
    """``grow`` and ruin-recreate, in turn, to a local optimum of both."""
    while True:
        tour = grow(sites, energy, storage, tour)
        better = refill(sites, energy, storage, tour)
        if better is None:
            return tour
        tour = better


def rank(sites: Sites, tour: list[int]) -> tuple[int, int]:
    """Better tours first: more value, then less energy."""
    return -sum(sites.value[i] for i in tour), tour_energy(sites, tour)


def reference(sites: Sites, energy: int, storage: int) -> list[int]:
    """The best of ``search`` from the ``KEEP`` best grown starts.

    The starts are the depot alone and each site that fits alone; ties go to
    the earlier start.
    """
    starts = [[], *([i] for i in range(1, sites.size) if fits_alone(sites, energy, storage, i))]
    grown = sorted((grow(sites, energy, storage, s) for s in starts), key=lambda t: rank(sites, t))
    return min(
        (search(sites, energy, storage, t) for t in grown[:KEEP]), key=lambda t: rank(sites, t)
    )


def fits_alone(sites: Sites, energy: int, storage: int, i: int) -> bool:
    return tour_energy(sites, [i]) <= energy and sites.data[i] <= storage


# --- areas ---


@dataclass(frozen=True)
class Area:
    x: int
    y: int
    radius: int
    level: int

    def holds(self, p: tuple[int, int]) -> bool:
        return (p[0] - self.x) ** 2 + (p[1] - self.y) ** 2 <= self.radius**2


def inside(a: Area, p: tuple[int, int], q: tuple[int, int]) -> float:
    """Metres of the segment p-q inside the disc: + - * / and sqrt only."""
    dx, dy = q[0] - p[0], q[1] - p[1]
    fx, fy = p[0] - a.x, p[1] - a.y
    aa = dx * dx + dy * dy
    if aa == 0:
        return 0.0
    bb = 2 * (fx * dx + fy * dy)
    cc = fx * fx + fy * fy - a.radius * a.radius
    disc = bb * bb - 4 * aa * cc  # exact integers
    if disc <= 0:
        return 0.0
    s = math.sqrt(disc)
    lo = max((-bb - s) / (2 * aa), 0.0)
    hi = min((-bb + s) / (2 * aa), 1.0)
    if hi <= lo:
        return 0.0
    return (hi - lo) * math.sqrt(aa)


@dataclass
class Row:
    """One exposure row: leg amounts (flat, index i * size + j) and node amounts."""

    legs: list[int]
    nodes: list[int]

    def use(self, size: int, tour: list[int]) -> int:
        return sum(self.legs[a * size + b] for a, b in legs(tour)) + sum(
            self.nodes[i] for i in tour
        )


def exposure(a: Area, sites: Sites) -> Row:
    size = sites.size
    out = [0] * (size * size)
    for i in range(size):
        for j in range(i):
            p, q = sites.xy[i], sites.xy[j]
            # Both ends on one side of the disc's bounding box: no crossing.
            if (
                max(p[0], q[0]) < a.x - a.radius
                or min(p[0], q[0]) > a.x + a.radius
                or max(p[1], q[1]) < a.y - a.radius
                or min(p[1], q[1]) > a.y + a.radius
            ):
                continue
            v = math.floor(a.level * inside(a, p, q) / SPEED + 0.5)
            out[i * size + j] = out[j * size + i] = v
    nodes = [a.level * sites.hover_s[i] if a.holds(sites.xy[i]) else 0 for i in range(size)]
    return Row(out, nodes)


def placed(mode: str, a: Area, areas: list[Area]) -> bool:
    """Whether a new area keeps the overlap mode with the earlier ones."""

    def d2(b: Area) -> int:
        return (a.x - b.x) ** 2 + (a.y - b.y) ** 2

    if mode == "apart":
        return all(d2(b) > (a.radius + b.radius) ** 2 for b in areas)
    # centre within (r + r_j) / 2 of some earlier disc: 4 d^2 <= (r + r_j)^2
    return any(4 * d2(b) <= (a.radius + b.radius) ** 2 for b in areas)


def around_sites(sites: Sites, ref: list[int], r: SplitMix64) -> Area:
    """A disc around a site of ref that holds q of ref's sites."""
    ax, ay = sites.xy[ref[r.randint(0, len(ref) - 1)]]
    x = ax + r.randint(-SHIFT, SHIFT)
    y = ay + r.randint(-SHIFT, SHIFT)
    most = max(1, min(HOLDS[1], len(ref) // 2))
    q = r.randint(min(HOLDS[0], most), most)
    d2 = sorted((sites.xy[i][0] - x) ** 2 + (sites.xy[i][1] - y) ** 2 for i in ref)
    return Area(x, y, ceil_sqrt(d2[q - 1]) + MARGIN, 1)


def draw_areas(
    n: int, layout: str, tour_pct: int, sites: Sites, ref: list[int]
) -> dict[str, list[Area]]:
    """MAX_AREAS areas per overlap mode, area 1 shared."""
    ref_legs = legs(ref)
    length = sum(
        math.isqrt((sites.xy[a][0] - sites.xy[b][0]) ** 2 + (sites.xy[a][1] - sites.xy[b][1]) ** 2)
        for a, b in ref_legs
    )
    hi = max(1, min(length // LEG_RADIUS_DIV, LEG_RADIUS_MAX))
    lo = max(1, hi * 2 // 5)

    def on_leg(r: SplitMix64) -> Area:
        """A small disc on a point of a leg of ref."""
        a, b = ref_legs[r.randint(0, len(ref_legs) - 1)]
        (px, py), (qx, qy) = sites.xy[a], sites.xy[b]
        f = Fraction(r.randint(0, 1000), 1000)
        x, y = math.floor(px + f * (qx - px)), math.floor(py + f * (qy - py))
        return Area(x, y, r.randint(lo, hi), 1)

    def near_site(r: SplitMix64) -> Area:
        """A small disc near any site."""
        x, y = sites.xy[r.randint(1, sites.size - 1)]
        radius = r.randint(lo, hi)
        half = radius // 2
        return Area(x + r.randint(-half, half), y + r.randint(-half, half), radius, 1)

    def draw(r: SplitMix64, mode: str, areas: list[Area]) -> Area:
        for attempt in range(MAX_DRAWS):
            if attempt < SITE_DRAWS:
                a = around_sites(sites, ref, r)
            elif attempt < 2 * SITE_DRAWS:
                a = on_leg(r)
            else:
                a = near_site(r)
            if a.radius > RADIUS_MAX or a.holds(DEPOT) or not placed(mode, a, areas):
                continue
            return Area(a.x, a.y, a.radius, r.randint(*LEVEL))
        raise RuntimeError(f"n{n} {layout} t{tour_pct}: no area within {MAX_DRAWS} draws")

    first = draw(rng(n, layout, f"t{tour_pct}/areas/first"), "apart", [])
    out: dict[str, list[Area]] = {}
    for mode in OVERLAPS:
        r = rng(n, layout, f"t{tour_pct}/areas/{mode}")
        areas = [first]
        while len(areas) < MAX_AREAS:
            areas.append(draw(r, mode, areas))
        out[mode] = areas
    return out


# --- instances ---


@dataclass
class Limits:
    energy: int
    storage: int
    rows: list[tuple[Row, int]]  # (exposure row, limit)


def fits(sites: Sites, lim: Limits, tour: list[int]) -> bool:
    if tour_energy(sites, tour) > lim.energy:
        return False
    if sum(sites.data[i] for i in tour) > lim.storage:
        return False
    return all(row.use(sites.size, tour) <= cap for row, cap in lim.rows)


def check_pairs(sites: Sites, lim: Limits, what: str) -> None:
    """The depot alone fits, and so does some tour of two sites."""
    if not fits(sites, lim, []):
        raise AssertionError(f"{what}: the depot-alone tour does not fit")
    for i in range(1, sites.size):
        for j in range(i + 1, sites.size):
            if fits(sites, lim, [i, j]):
                return
    raise AssertionError(f"{what}: no tour of two sites fits")


@dataclass
class Instance:
    name: str
    params: tuple[int, str, int, int, str, str, str]  # as in SMOKE
    share: Fraction
    limits: Limits
    areas: list[Area]


@dataclass
class Base:
    energy: int
    storage: int
    ref: list[int]
    profit_unit: int
    instances: list[Instance]


def loose_share(k: int) -> Fraction:
    """The loosened series' share: k rows cut off as much as one fixed row."""
    return 1 - (1 - EXPOSURE_SHARE) / k


def name_of(n: int, layout: str, tour: int, k: int, overlap: str, series: str, cost: str) -> str:
    a = f"a{k}" if k <= 1 else f"a{k}-{overlap}-{series}"
    return f"survey-n{n}-{layout}-t{tour}-{a}-c{'0' if cost == 'zero' else '1'}"


def settings_of(k: int) -> list[tuple[str, str, Fraction]]:
    """(overlap, series, share) of the instances with k areas."""
    if k <= 1:
        return [("", "", EXPOSURE_SHARE)]
    return [(mode, "fixed", EXPOSURE_SHARE) for mode in OVERLAPS] + [
        (mode, "loosened", loose_share(k)) for mode in OVERLAPS
    ]


def build_base(n: int, layout: str, tour_pct: int, sites: Sites) -> Base:
    what = f"n{n} {layout} t{tour_pct}"
    t = round(Fraction(tour_pct * n, 100))
    storage = math.ceil(STORAGE_FACTOR * t * Fraction(sum(sites.data), n))
    first = greedy(sites, None, storage, [], stop_at=t)
    energy = tour_energy(sites, first)
    ref = reference(sites, energy, storage)
    legs_j = tour_energy(sites, ref) - sum(sites.hover_j(i) for i in ref)
    profit_unit = math.ceil(Fraction(legs_j) / (COST_SHARE * sum(sites.value[i] for i in ref)))
    areas = draw_areas(n, layout, tour_pct, sites, ref)
    rows = {mode: [exposure(a, sites) for a in areas[mode]] for mode in OVERLAPS}

    def limits(mode: str, k: int, share: Fraction) -> Limits:
        caps = [(row, math.floor(share * row.use(sites.size, ref))) for row in rows[mode][:k]]
        return Limits(energy, storage, caps)

    for mode in OVERLAPS:
        check_pairs(sites, limits(mode, MAX_AREAS, EXPOSURE_SHARE), f"{what} {mode}")
    insts = []
    for k in (0, 1, *AREA_COUNTS):
        for overlap, series, share in settings_of(k):
            mode = overlap or "apart"
            for cost in COSTS:
                params = (n, layout, tour_pct, k, overlap, series, cost)
                insts.append(
                    Instance(
                        name_of(*params),
                        params,
                        share,
                        limits(mode, k, share),
                        areas[mode][:k],
                    )
                )
    return Base(energy, storage, ref, profit_unit, insts)


# --- writing ---


def render(inst: Instance, base: Base, sites: Sites) -> str:
    size = sites.size
    lim = inst.limits
    n, layout, tour, k, overlap, series, cost = inst.params
    out = [
        f"NAME : {inst.name}",
        "COMMENT : cptp drone survey instance, benchmarks/gen_survey.py (#246)",
        f"SURVEY : n={n} layout={layout} tour={tour} areas={k} overlap={overlap or '-'}"
        f" series={series or '-'} cost={cost} share={inst.share}"
        f" seed={MASTER_SEED} version={VERSION}",
        f"DIMENSION : {size}",
        "EDGE_WEIGHT_TYPE : EXPLICIT",
        "EDGE_WEIGHT_FORMAT : LOWER_ROW",
        "DISPLAY_DATA_TYPE : TWOD_DISPLAY",
        f"CAPACITY : {lim.storage}",
        "EDGE_LIMIT : " + " ".join(str(c) for c in [lim.energy, *(cap for _, cap in lim.rows)]),
        f"TRAVEL_COST_SCALE : {0 if cost == 'zero' else 1}",
    ]
    out += [f"AREA : {r} {a.x} {a.y} {a.radius} {a.level}" for r, a in enumerate(inst.areas, 2)]
    out.append("EDGE_WEIGHT_SECTION")
    out += [" ".join(str(sites.energy[i][j]) for j in range(i)) for i in range(1, size)]
    out.append("DISPLAY_DATA_SECTION")
    out += [f"{i + 1} {x} {y}" for i, (x, y) in enumerate(sites.xy)]
    out.append("DEMAND_SECTION")
    out += [f"{i + 1} {sites.data[i]}" for i in range(size)]
    out.append("PROFIT_SECTION")
    out += [f"{i + 1} {base.profit_unit * sites.value[i]}" for i in range(size)]
    out += ["EDGE_RESOURCE_SECTION", "1 SCALE 1"]
    for r, (row, _) in enumerate(lim.rows, start=2):
        out += [
            f"{r} {j + 1} {i + 1} {row.legs[i * size + j]}"
            for j in range(size)
            for i in range(j + 1, size)
            if row.legs[i * size + j]
        ]
    out.append("NODE_AMOUNT_SECTION")
    out += [
        f"{i + 1} "
        + " ".join(str(v) for v in [sites.hover_j(i), *(r.nodes[i] for r, _ in lim.rows)])
        for i in range(size)
    ]
    out += ["DEPOT_SECTION", "1", "-1", "EOF"]
    return "\n".join(out) + "\n"


CSV_HEADER = (
    "file,n,layout,tour,areas,overlap,series,cost,share,energy,storage,exposure_limits,"
    "profit_unit,ref_sites"
)


def generate(ns: tuple[int, ...] = NS) -> dict[str, bytes]:
    """Return {path relative to --out: bytes} for every file of the set."""
    files: dict[str, bytes] = {}
    csv = [CSV_HEADER]
    for n in ns:
        for layout in LAYOUTS:
            sites = make_sites(n, layout)
            for tour in TOURS:
                base = build_base(n, layout, tour, sites)
                for inst in base.instances:
                    rel = f"n{n}/{inst.name}.vrp"
                    files[rel] = render(inst, base, sites).encode()
                    caps = " ".join(str(cap) for _, cap in inst.limits.rows)
                    params = ",".join(str(p) for p in inst.params)
                    csv.append(
                        f"{rel},{params},{float(inst.share):.2f},{base.energy},{base.storage},"
                        f"{caps},{base.profit_unit},{len(base.ref)}"
                    )
    files["settings.csv"] = ("\n".join(csv) + "\n").encode()
    files["manifest.sha256"] = "".join(
        f"{hashlib.sha256(b).hexdigest()}  {rel}\n" for rel, b in sorted(files.items())
    ).encode()
    return files


def smoke_paths() -> list[str]:
    return [f"n{s[0]}/{name_of(*s)}.vrp" for s in SMOKE]


def committed(files: dict[str, bytes]) -> dict[str, bytes]:
    """The files under benchmarks/instances/survey-smoke/."""
    keep = ["manifest.sha256", "settings.csv", *smoke_paths()]
    return {rel: files[rel] for rel in keep}


def compare(directory: Path, files: dict[str, bytes]) -> list[str]:
    bad = [
        f"differs: {directory / r}"
        for r, b in files.items()
        if not (directory / r).is_file() or (directory / r).read_bytes() != b
    ]
    bad += [
        f"not generated: {p}"
        for p in sorted(directory.rglob("[!.]*"))
        if p.is_file() and str(p.relative_to(directory)) not in files
    ]
    return bad


def write(directory: Path, files: dict[str, bytes]) -> None:
    # Only instances are removed, so a wrong --out never loses unrelated files.
    for p in sorted(directory.glob("n*/survey-*.vrp")):
        if str(p.relative_to(directory)) not in files:
            p.unlink()
    for rel, data in files.items():
        p = directory / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    ap.add_argument("--out", type=Path, help=f"the whole set (default {DEFAULT_OUT})")
    ap.add_argument("--check", action="store_true", help="compare instead of writing")
    args = ap.parse_args(argv)
    files = generate()
    if args.check:
        bad = compare(COMMITTED, committed(files))
        if args.out is not None:
            bad += compare(args.out, files)
        for line in bad:
            print(line, file=sys.stderr)
        return 1 if bad else 0
    out = args.out or DEFAULT_OUT
    write(out, files)
    write(COMMITTED, committed(files))
    print(f"wrote {len(files)} files to {out} and {len(committed(files))} to {COMMITTED}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
