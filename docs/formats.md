# Instance formats

`cptp.load` and `cptp-solve` read `.vrp`, `.tsp` and `.sppcc` files as TSPLIB,
and any other file as TSPLIB when its content is, else as numeric:

- **Numeric (`.txt`)**, the native format: a first line `num_nodes num_arcs [m]`
  (m capacity rows, default 1); one line per node, `id profit demand_1 ..
  demand_m`; one line per arc, `tail head cost`; then the capacities
  `Q_1 .. Q_m` on one line; then, optionally, `source target` on one line, and
  nothing after it. The graph is undirected: an arc with tail < head gives the
  edge at its cost, and one with tail > head is read and dropped without a
  warning, so a file lists each edge either once with tail < head or both
  ways. With m = 1 the capacity line may be left
  out, for no limit, but only when the source/target line is left out too.
  [`tests/data/tiny4.txt`](https://github.com/spoorendonk/cptp/blob/main/tests/data/tiny4.txt) is a tour and
  [`tests/data/tiny4_path.txt`](https://github.com/spoorendonk/cptp/blob/main/tests/data/tiny4_path.txt) a path.
- **TSPLIB (`.vrp`, `.tsp`)**: the CVRP format, read as a tour over the
  complete graph. Node ids are 1-based in the file and 0-based in cptp, and
  each section's lines are taken in file order, whatever their ids.
  - *Profits*: a `PROFIT_SECTION` of `id profit` lines, or a
    `NODE_WEIGHT_SECTION` of n values, negated (a negative weight is a
    profit); both in one file are an error. **With neither, every profit is
    0**, so a plain CVRP file loads, but with nothing to collect its optimum is
    just the cheapest tour through the depot and at least one customer.
  - *Costs*: an `EDGE_WEIGHT_SECTION` in `EDGE_WEIGHT_FORMAT` `FULL_MATRIX`
    (the default; the part above the diagonal is used), `LOWER_DIAG_ROW` or
    `LOWER_ROW`; any other format is an error. Without that section, the
    `NODE_COORD_SECTION`, always with the Euclidean distance rounded to the
    nearest integer, whatever `EDGE_WEIGHT_TYPE` says.
  - *Demands and capacity*: `CAPACITY : Q` (an integer; reading stops at the
    first character that is not part of one, but a number that starts with an
    integer is an error when that integer, or the whole number, such as
    `1e18`, is below 0 or above 2147483647) and a `DEMAND_SECTION` of
    `id d` lines; with m rows, `CAPACITY : Q_1 .. Q_m` and
    `id d_1 .. d_m`. A file without `CAPACITY` is an error, also a `.tsp` one.
    Without `DEMAND_SECTION` every demand is 0, but with an empty one the file
    is an error. The depot's demand is set to 0.
  - *Keyword lines* (`CAPACITY : 100`, and the other TSPLIB keywords) are read
    before, between or inside the data sections (a section goes on after one),
    up to `EOF`. `DIMENSION` and `CAPACITY` are required. When a keyword comes
    twice, the last one counts. `NAME`, `DIMENSION`, `CAPACITY` and
    `EDGE_WEIGHT_FORMAT` without their colon are an error. A section name
    stands alone on its line, in capitals and with at most a colon after it
    (`DEMAND_SECTION :`); any other line that names one of the sections above
    before its first colon is an error, and so is an unknown section.
    `DISPLAY_DATA_SECTION`, `EDGE_DATA_SECTION`, `FIXED_EDGES_SECTION` and
    `TOUR_SECTION` are skipped with the lines of numbers after them.
  - *Data lines* are read to their end: `id x y`, `id profit`, `id d_1 .. d_m`,
    or weights only, as decimal numbers with white space between them (`id x y
    z` only with explicit weights). Anything else on one, a comment or a comma
    included, is an error. Elsewhere, a line whose first letter or digit (in
    ASCII) starts a number is an error when no word follows it; other text,
    such as `3 vehicles`, is ignored. A named section without data is an error
    (but for a `NODE_COORD_SECTION` beside explicit weights), and a byte order
    mark at the start of the file is ignored.
  - *Depot*: `DEPOT_SECTION`, one id a line and ended by `-1`; the last id
    before it is the depot, and without the section the first node is.
    For an s–t path, set `source` and `target` on the command line.
- **SPPCC (`.sppcc`)**: the SPPRCLIB column-generation subproblem format, read
  as the TSPLIB above, m rows included: explicit weights, and
  `NODE_WEIGHT_SECTION` for the profits.

[`benchmarks/instances/`](https://github.com/spoorendonk/cptp/tree/main/benchmarks/instances) holds the SPPRCLIB and Roberti
benchmark sets, and `multicap/` versions of them with m = 2, 5 and 10 capacity
rows (made by [`benchmarks/gen_multicap.py`](https://github.com/spoorendonk/cptp/blob/main/benchmarks/gen_multicap.py)).
