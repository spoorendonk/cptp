# Development

How to build cptp with its tests and gate, and change it. A user build is in
the [quick reference](https://spoorendonk.dk/cptp/quickref.html).

## Build and gate

Turn the git hooks on in each fresh clone:

```bash
git config core.hooksPath .githooks
```

- **`commit-msg`**: Conventional Commits.
- **`pre-commit`**: checks the C++ format (clang-format) and the Python format, lint and types (ruff and mypy, over the whole tree); refuses the commit on a failure. It skips clang-format when it is not installed, and the Python checks when `uv` is not. With `uv` but no `.venv`, `uv run` first makes one, compiling the extension (HiGHS included) inside the hook: run `uv sync` beforehand.
- **`pre-push`**: runs the local gate, the three blocks under `## Build & Test` in [AGENTS.md](AGENTS.md) (clean, build, with Ninja when installed, and the full ctest suite), in a fresh worktree of the pushed commit. The Python tests and the docs build are skipped, saying so, when configure does not find what they need.
- AGENTS.md also covers the Python venv (`uv sync`) and what a commit subject looks like.
- **Where the gate runs**: `git config hooks.localCiCpus 0-3` pins it to those CPUs (a `taskset -c` list; the blocks' `-j$(nproc)` follows). `git config hooks.localCiWorktree <path>` keeps one worktree between pushes: `clean` is skipped and the build is incremental.
- `git config blame.ignoreRevsFile .git-blame-ignore-revs` makes `git blame` skip the one whole-tree reformat.

### Changing the hooks

- `.githooks/` is the whole gate: plain shell that calls no `wcp`. No GitHub workflow gates anything.
- `commit-msg` and `pre-push` carry local edits (`fixup!` and `type!:` subjects, the trunk's `fixup!` check, the README and `docs/` gated). `wcp init --force` on them loses those.
- Keep each hook's `# wcp:` line.
- `pre-push` finds the `clean`, `build` and `test` blocks in AGENTS.md by their tags. Keep them executable as written; they need nothing but the build's own dependencies.

### Formatting and the clang tools

- clang-format and clang-tidy are **22.1.8** (`.clang-format-version`, the `dev` group in `pyproject.toml`), one version for all the maintainer's repositories: never bump it here alone.
- `pre-commit` checks the format and never reformats. To format every C++ source:

```bash
git ls-files -z '*.h' '*.cpp' | xargs -0 .venv/bin/clang-format -i
```

- A new directory under `src/` joins `HeaderFilterRegex` in `.clang-tidy`, or its headers go unchecked.
- Fix the root cause of a mypy or clang-tidy finding; don't suppress it.

### Lint tests

`cmake/Lint.cmake` registers them with the label `lint`:

- `clang_format` checks every tracked C++ file; `clang_tidy:<path>` tidies one translation unit, warnings as errors, one test per source the build compiles (`python/bindings.cpp` when the bindings are built). `.clang-tidy`'s `HeaderFilterRegex` reports on this repository's headers only.
- A missing clang-format or clang-tidy, or one of another major version than `.clang-format-version`, is a configure warning that drops its tests; the wrong version is an error when `CI` is set.
- `pre-push` runs the suite without the `clang_tidy:` tests, then only those the push reaches, through its cached runner: a changed source's own unit, and for a changed header a one-line stub unit (its includers when the stub fails or cannot be made). Without Ninja's dependency log, ctest runs them uncached: the changed units, or every unit when a header changed. No scheduled run lints the rest, so run `ctest --test-dir build -L lint` after changing a header.

### Review receipts

`pre-push` refuses a push without a *review receipt* for its commit, a git ref
recording that somebody reviewed it. An outside contributor leaves the hooks
off and opens a pull request; the maintainer reviews it and runs the gate. With
the hooks on, after reviewing your own commit, write the receipt and push it
with the commit (required for a branch named `main` or `master`):

```bash
sha=$(git rev-parse HEAD)
git update-ref "refs/reviews/$sha" "$sha"
git push --atomic origin "$sha:refs/heads/main" "refs/reviews/$sha"
```

The `wcp` commands in AGENTS.md are the maintainer's own tooling, not needed to
contribute. Report bugs on the [issue tracker](https://github.com/spoorendonk/cptp/issues).

### macOS

- The gate runs on macOS (Apple clang, arm64) as on Linux.
- Beside the Xcode Command Line Tools: `brew install cmake ninja coreutils uv`, and `doxygen` for `docs_build`. `coreutils` provides `nproc`, which the blocks' `-j$(nproc)` calls.
- `uv sync` puts the pinned clang-format and clang-tidy in `.venv/bin`; the lint tests hand clang-tidy the SDK that `xcrun` names.
- `hooks.localCiCpus` needs `taskset`, which macOS lacks: `pre-push` says so and runs the local CI on every CPU.
- No CUDA or OpenMP; `cmake/FetchHiGHS.cmake` forces HiGHS's PDLP, its one GPU path, off.
- The Python suite's one skip in the gate, `test_local_install.py`, is opt-in on every platform (`CPTP_RUN_LOCAL_INSTALL_TEST=1`).

## Tests

The tests use several threads by default: separation runs in parallel at the
root, before HiGHS's tree workers start, and in `parallel=off` runs.

They read SPPRCLIB and Roberti from `benchmarks/instances/`, which are not
committed: configure downloads them from
[rcspp-dataset](https://github.com/spoorendonk/rcspp-dataset) at a pinned ref
with `benchmarks/fetch_instances.sh` (curl and tar), once. In a clone never
configured, run that script before `uv run pytest`.

```bash
# C++ tests (Catch2-discovered; runs cptp_tests and cptp_tests_extra)
ctest --test-dir build --output-on-failure

# The test binaries directly, with an optional name pattern
./build/cptp_tests
./build/cptp_tests_extra

# Python tests (also run inside ctest as python_tests when a venv is found)
uv run pytest tests/python

# One Python test
uv run pytest tests/python/test_solver.py::test_name -x

# The benchmark smoke and the check of the results table
ctest --test-dir build -R 'benchmark_smoke|results_table'
```

- **The venv's extension is a snapshot.** ctest tests the freshly built one, but for `uv run pytest` after changing C++ or `python/bindings.cpp`, first run `uv sync --reinstall-package cptp` under the build budget (`CMAKE_BUILD_PARALLEL_LEVEL=4`).
- **C++ tests** use Catch2, in `tests/test_<module>.cpp`, with descriptive names and a tag: `TEST_CASE("Model solves trivial 3-node instance", "[model]")`. The root `CMakeLists.txt` lists the sources.
- **Test tags that ctest reads** (root `CMakeLists.txt`, for `cptp_tests`): `[optimal]` and `[procs4]` reserve 4 processors, and such a solve pins `threads` to `kTestThreads` (`tests/test_threads.h`); `[bounded]` stops at 120 s and goes with neither. A tag starting with `.` keeps a test out of the gate.
- **Python tests** use pytest, in `tests/python/test_<module>.py`, with `parametrize` for data-driven ones. Test bindings from Python, not from C++.

## Architecture

`Problem` → `Model::solve()` → `HiGHSBridge` builds the IP and installs the callbacks → HiGHS branch-and-cut → `SolveResult`. Under `src/`:

- **`model/`**: `Model`, the user-facing API, which parses the options (`model.cpp`), with `options.h` (cut defaults); `HiGHSBridge`, the central integration point: it calls the separators each callback round, and holds node elimination and the propagation and heuristic callbacks; `hyperplane.h`, the auxiliary integer columns `branch_hyper` branches on.
- **`core/`**: `Problem` (m >= 1 capacity rows and any edge resource rows, every one enforced), `SolveResult`, instance I/O, graph primitives.
- **`sep/`**: the `Separator`s: SEC, RCI, multistar/GLM on by default; RGLM, comb, SPI and the edge rows' cycle cover and path inequalities off. RCI, multistar and RGLM cut per capacity row (`capacity_cut_rows`). `SeparationOracle` checks incumbent feasibility.
- **`preprocess/`**: capacity-aware labeling bounds on the rows `labeling_rows` picks (row 0 by default), edge elimination, demand reachability.
- **`heuristic/`**: the warm start (construction and local search) and the LP-guided heuristic of the tree.
- **`parallel/`**, **`util/`**, and **`cli/`** (`cptp-solve`, whose `--help` text is in `main.cpp`).
- The bindings are in top-level **`python/`**.

Pitfalls:

- In sub-MIPs only SEC runs, at the root node, and the columns are another (presolved) space: each cut is translated back to it, and the propagator skips sub-MIPs.
- HiGHS's presolve stays off for the main MIP: the callbacks rely on its column order, x, then y, then the hyperplane columns.
- `BoundPropagator` is called only by tests; the live propagation is in `HiGHSBridge`.
- HiGHS's parallel tree search is on by default, so callbacks run concurrently and must stay thread-safe (see [Parallel tree search](#parallel-tree-search)).

## The HiGHS patch and dependencies

- HiGHS is patched from `third_party/highs_patch/`. A change there re-patches on the next build; an anchor `apply_patch.cmake` does not find exactly as often as it expects is a configure error.
- A HiGHS tag bump (`cmake/FetchHiGHS.cmake`) needs the `clean` block; comments in `highs_bridge.h` and the patch script name what to recheck then.
- C++ dependencies come through FetchContent.
- Python dependencies get `>=` lower bounds, except the clang tools (exact) and `numpy` (unversioned).
- After a `pyproject.toml` change, run `CMAKE_BUILD_PARALLEL_LEVEL=4 uv sync` before committing it. Any `uv run`, the pre-commit hook's too, would otherwise do that sync itself without the budget, HiGHS included.

## Code conventions

### C++

- C++23 (concepts, ranges). Google-based style, `.clang-format` and `.clang-tidy`, whose warnings are errors: functions and variables `lower_case`, classes `CamelCase`, `constexpr` and file-scope constants `kCamelCase`, private members with a trailing `_`.
- `#pragma once`; minimal includes in headers, forward-declare where possible.
- The root `CMakeLists.txt` lists the `src/` and `tests/` sources; `python/` has its own.

### Python

- `ruff` and `mypy --strict` (`pyproject.toml`); full annotations, built-in generics, `|` unions. Python 3.10+.

### nanobind bindings

- Bindings live in `python/`, no binding code in `src/`. Python names are `snake_case`, with named arguments (`"name"_a`); `nb::ndarray` for NumPy.
- nanobind owns by default. Use `rv_policy::reference` only when C++ keeps ownership and outlives the Python references (`reference_internal` for a view into its parent); no raw pointers without a lifetime annotation. Prefer a value or `std::shared_ptr`, and document ownership that is transferred or shared.

## Generated files

A ctest test fails when a generated or checked copy is stale:

| File | Test | Refresh with |
|---|---|---|
| `python/cptp/_cptp.pyi` (type stubs; never by hand) | `python_stub` | `cmake --build build --target cptp_python_stub_update` |
| `docs/options.md` (the `cptp-solve --help` block) | `options_doc` | `cmake --build build --target cptp_options_doc_update` |
| marked blocks in `README.md`, `docs/results.md` | `results_table` | `uv run python benchmarks/multicap_table.py` prints the table from the committed rows, with `--check` compares every block (`docs/results.md`); never type a run's numbers by hand |
| the version in five files | `version_sync` | bump them together ([Releases](#releases)) |

Benchmark results are one committed row per run in `benchmarks/*.csv`;
`docs/results.md` has the runs and the commands that reproduce them.

The options target rewrites only the block between the marker comments; the
prose around it is edited by hand.

## Documentation site

Sphinx builds <https://spoorendonk.dk/cptp/> from `docs/`, with `doxygen` on PATH:

```bash
uv run --only-group docs sphinx-build -W -b html docs build/docs/html
```

- **Pages**: `docs/index.md` includes the README from its `docs:start` marker and puts its own figure between `figure:start` and `figure:end`. Then the quick reference (with the instance formats), options, results, method, a C++ reference (Doxygen XML of the user-facing headers, via Breathe) and a Python reference (sphinx-autoapi, read statically from `python/cptp/` and the committed `_cptp.pyi`, so the extension is not compiled). The build also writes `llms.txt` and `llms-full.txt`.
- **Warning-free**: `-W` turns warnings into errors. `--only-group docs` installs the Sphinx packages without building cptp.
- **In the gate**: the ctest test `docs_build` (label `docs`) runs the same build into the build directory's `docs/html`, when configure finds `doxygen` (on PATH or in the system prefixes, so `brew install doxygen` is enough) and the venv's Python has the `docs` group (`uv sync` installs it beside `dev`). Otherwise configure warns and the test is not registered. A push changing the README or a page under `docs/` runs the gate.
- **Deploy**: `.github/workflows/docs.yml` builds and deploys to GitHub Pages, and runs no tests. It runs on a push to `main` that changes what the site is built from (`docs/`, the README, `CMakeLists.txt`, the documented headers, `python/cptp/` or the workflow), on a release tag (`v[0-9]*`), or by hand (`gh workflow run docs.yml`); never on another branch or a pull request. A header added to `CPP_HEADERS` in `docs/conf.py` goes into the workflow's `paths` too.
- **Version label** (sidebar and `llms.txt`), from `git describe` over the release tags: the tag on a tag, else the last tag, `+` and the short commit, e.g. `v0.2.0+ (<hash>)`. Without tags (a shallow clone), `project(VERSION)` stands in for the last tag; outside a cptp checkout, it is the version.
- **Figures**: the landing figure, sidebar logo, favicon and the two link cards are committed in `docs/figures/`; the docs build runs neither script. `docs/figures/make_tour.py` draws the figure, logo and favicon from an optimal solve of a Roberti instance through the Python API. After a change that moves that tour, rebuild the extension (`uv sync --reinstall-package cptp`, under the build budget), run `uv run python docs/figures/make_tour.py`, and update the captions in `docs/index.md` and the README to the instance and customer count it prints. Then run `uv run python docs/figures/make_card.py`: from the committed light figure it draws `tour-card.png` (the 1200×627 Open Graph image, `sphinxext-opengraph`, for link previews that render no SVG) and `github-card.png` (1280×640, the repository's social preview, uploaded by hand under Settings → General → Social preview). It needs the Inter font, fontconfig's `fc-match`, the cairo library (`brew install cairo` on macOS) and `uvx`, which fetches cairosvg. The accent colour is set in `docs/conf.py`; both scripts draw in the same colours.

## Releases

- The version has one source, `project(VERSION)` in `CMakeLists.txt`. `pyproject.toml`, `CITATION.cff`, the README's software citation and the FetchContent `GIT_TAG` in `docs/cpp.md` repeat it; the ctest test `version_sync` fails when one differs, so bump them together.
- Zenodo mints a version's DOI only after its tag, so the README's citation and `CITATION.cff` carry the concept DOI. Once the version's DOI exists, add it to `CITATION.cff`'s list of earlier versions (no test checks it).

## Parallel tree search

- HiGHS's parallel tree search is on by default (`parallel=choose`) whenever a solve has more than one thread; the callbacks are safe under it. `parallel=off` runs one tree, with cptp's separators and labeling parallel inside it.
- On six SPPRCLIB instances and their two-row multicap versions (three seeds, `threads=4`, Mac mini), it took a median 0.81 of the serial tree's time (IQR 0.62–0.91) and reached the same optima.
- With more than one thread the result depends on timing: node counts, statistics and, among tied optima, the tour can differ between runs with the same seed; `parallel=off` or `threads=1` gives the same run every time only with `heu_lpg_budget_ms=0` (the default) and when the solve ends before its time limit.
- Its acceptance matrix (threads 2/4/8 × three seeds) is hidden from the default run: `./build/cptp_tests "[parallel-matrix]"`.

## ThreadSanitizer

Build separately with `-fsanitize=thread` in the global flags, so the fetched
HiGHS is instrumented too, and run the hidden stress test: every instance under
real parallel tree search at four threads (the simulated-concurrency tests run
on one thread, so TSan finds no race in them).

```bash
cmake -B build-tsan -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo \
  -DCMAKE_C_FLAGS=-fsanitize=thread -DCMAKE_CXX_FLAGS=-fsanitize=thread \
  -DCMAKE_EXE_LINKER_FLAGS=-fsanitize=thread \
  -DCMAKE_SHARED_LINKER_FLAGS=-fsanitize=thread
cmake --build build-tsan --target cptp_tests
TSAN_OPTIONS=symbolize=0 ./build-tsan/cptp_tests "[parallel-stress]"
```

- `symbolize=0`: on macOS TSan's symbolizer (`atos`) can hang on a report; symbolize afterwards with `atos -o`.
- No HiGHS-internal suppressions are needed (HiGHS v1.16).
