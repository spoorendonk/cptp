# Development

How to build, test and change cptp. The README is for using the solver; this
page is for working on it.

## Build and gate

A fresh clone has no git hooks until you turn them on in it:

```bash
git config core.hooksPath .githooks
```

They are plain shell scripts. `commit-msg` wants Conventional Commits.
`pre-commit` checks the C++ format (clang-format) and the Python format, lint
and types (ruff and mypy, over the whole tree), and refuses the commit on a
failure. It skips clang-format when it is not installed, and the Python checks
when `uv` is not; with `uv` but no `.venv`, `uv run` first makes one, compiling
the extension (HiGHS included) inside the hook, so run `uv sync` beforehand.
`pre-push` runs the local gate: the three blocks under `## Build & Test` in
[CLAUDE.md](https://github.com/spoorendonk/cptp/blob/main/CLAUDE.md) (clean, build, with Ninja when installed, and the
full ctest suite), in a fresh worktree of the pushed commit; the Python tests
and the docs build are skipped when configure does not find what they need,
saying so. CLAUDE.md also covers formatting, the lint tests (label `lint`) and
the Python venv (`uv sync`).

`pre-push` refuses a push without a *review receipt* for its commit: a git ref
that records that somebody reviewed it, which the maintainer's workflow puts
there. An outside contributor leaves the hooks off and opens a pull request:
the maintainer reviews it and runs the gate. With the hooks on, write a
receipt after reviewing your own commit, and push it with the commit, which
`pre-push` insists on for a branch named `main` or `master`:

```bash
git update-ref "refs/reviews/$(git rev-parse HEAD)" HEAD
git push --atomic origin HEAD "refs/reviews/$(git rev-parse HEAD)"
```

Nothing else here is needed to contribute; the `wcp` commands CLAUDE.md
mentions are the maintainer's own tooling. Report bugs on the
[issue tracker](https://github.com/spoorendonk/cptp/issues).

### macOS

The gate runs on macOS (Apple clang, arm64) as it does on Linux. Beside the
Xcode Command Line Tools, install `brew install cmake ninja coreutils uv`, and
`doxygen` for `docs_build`. `coreutils` provides `nproc`, which the blocks'
`-j$(nproc)` calls and macOS does not have. `uv sync` puts the pinned
clang-format and clang-tidy in `.venv/bin`, and the lint tests hand clang-tidy
the SDK that `xcrun` names. `hooks.localCiCpus` needs `taskset`, which macOS
does not have either: `pre-push` says so and runs the local CI on every CPU.
cptp uses neither CUDA nor OpenMP, and `cmake/FetchHiGHS.cmake` forces HiGHS's
PDLP, its one GPU path, off.
In the gate, the Python suite's one skip, `test_local_install.py`, is opt-in
on every platform (`CPTP_RUN_LOCAL_INSTALL_TEST=1`).

## Tests

The tests use several threads by default: separation runs in parallel at the
root, before HiGHS's tree workers start, and in `parallel=off` runs.

```bash
# C++ tests (Catch2-discovered; runs cptp_tests and cptp_tests_extra)
ctest --test-dir build --output-on-failure

# The test binaries directly, with an optional name pattern
./build/cptp_tests
./build/cptp_tests_extra

# Python tests (also run inside ctest as python_tests when a venv is found)
uv run pytest tests/python
```

## Generated files

Two committed files are generated from the build, and a ctest test fails when
the committed copy differs:

| File | Test | Refresh with |
|---|---|---|
| `python/cptp/_cptp.pyi` (type stubs) | `python_stub` | `cmake --build build --target cptp_python_stub_update` |
| `docs/options.md` (the `cptp-solve --help` block) | `options_doc` | `cmake --build build --target cptp_options_doc_update` |

The options target rewrites only the block between the two marker comments in
`docs/options.md`; the prose around it is edited by hand.

## Documentation site

The site at <https://spoorendonk.dk/cptp/> is built with Sphinx from `docs/`:
`docs/index.md` pulls in the README, and next to it are this page, the
results, the options, a C++ reference (Doxygen XML of the user-facing headers, rendered by
Breathe) and a Python reference (sphinx-autoapi, read statically from
`python/cptp/` and the committed `_cptp.pyi`, so the extension is not
compiled). It also writes `llms.txt` and `llms-full.txt`. Build it with
`doxygen` on PATH:

```bash
uv run --only-group docs sphinx-build -W -b html docs build/docs/html
```

`-W` turns warnings into errors; the build is warning-free. `--only-group docs`
installs the Sphinx packages into the venv without building cptp.

The gate keeps it warning-free: the ctest test `docs_build` (label `docs`)
runs the same build, into the build directory's `docs/html`, when configure finds `doxygen` and
the venv's Python has the `docs` group, and a push changing the README or a
page under `docs/` runs the gate. Without either, configure warns and the test
is not registered. Configure looks for `doxygen` on PATH and in the system
prefixes, so on macOS `brew install doxygen` is enough; a binary anywhere else
must be on PATH in the shell that pushes. `uv sync` installs the `docs` group
beside `dev`. The `docs`
workflow (`.github/workflows/docs.yml`) builds and deploys the site to GitHub
Pages; it runs on a push to `main` that changes what the site is built from
(`docs/`, the README, `CMakeLists.txt`, the documented headers, `python/cptp/`
or the workflow itself), on a release tag (`v` and a digit, `v[0-9]*`), or by
hand (`gh workflow run docs.yml`). It only builds and deploys, runs no tests,
and never runs on another branch or a pull request: the local gate stays the
CI. A header added to `CPP_HEADERS` in `docs/conf.py` goes into the workflow's
`paths` too.
The sidebar and `llms.txt` name the version the site was built from, read from
`git describe` over the release tags: the tag for a tag deploy, or
`main (after v0.2.0, abc1234)` for a build from main.

The version itself has one source, `project(VERSION)` in `CMakeLists.txt`.
`pyproject.toml`, `CITATION.cff` and the README's software citation repeat it,
and the ctest test `version_sync` fails when one of them differs: bump them
together at a release. Zenodo mints a version's DOI only after its tag, so
the README's citation and `CITATION.cff` carry the concept DOI, which is right
before and after. Once Zenodo has minted the version's own DOI, add it to
their lists of earlier versions; no test can check it.

The landing page's figure, the sidebar logo and the favicon are committed SVGs
in `docs/figures/`, beside `tour-card.png`, the 1200×627 image of the Open
Graph tags (`sphinxext-opengraph`) that gives a link to the site its preview
card on LinkedIn and elsewhere, which render no SVG. `docs/figures/make_tour.py`
draws them all from an optimal solve
of a Roberti instance through the Python API; the docs build does not run it.
Redraw them after a change that moves that tour, with the extension rebuilt
from the current C++ (`uv sync --reinstall-package cptp`, under the build
budget): `uv run python docs/figures/make_tour.py`. It prints the instance and how many
customers the tour visits, which the captions in `docs/index.md` state: update
them to match. The accent colour is set in `docs/conf.py`, and the script
draws in the same colours.

## Parallel tree search

HiGHS's parallel tree search is on by default (HiGHS's own `parallel=choose`)
whenever a solve has more than one thread; `python -m cptp` defaults to
`--threads 1`, so it needs `--threads N` to use it. `parallel=off` runs one
branch-and-bound tree, with cptp's separators and labeling parallel inside it
instead. On a smoke set (six SPPRCLIB instances and their two-row multicap
versions, three seeds, `threads=4`, Mac mini) the parallel search took a median
0.81 of the serial tree's time (IQR 0.62–0.91) and reached the same optima
([#154]). The callbacks are safe under it ([#152], [#153]).

With more than one thread, its result depends on timing: node counts,
statistics and, among tied optima, the tour can differ between runs with the
same seed; `parallel=off` or `threads=1` gives a reproducible solve. Its
acceptance matrix (threads 2/4/8 × three seeds) is hidden from the default run:
`./build/cptp_tests "[parallel-matrix]"`.

## ThreadSanitizer

Configure a separate build with `-fsanitize=thread` in the global flags, so the
fetched HiGHS is instrumented too, and run the hidden stress test, every
instance under real parallel tree search at four threads (the
simulated-concurrency tests run on one thread, so TSan finds no race in them):

```bash
cmake -B build-tsan -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo \
  -DCMAKE_C_FLAGS=-fsanitize=thread -DCMAKE_CXX_FLAGS=-fsanitize=thread \
  -DCMAKE_EXE_LINKER_FLAGS=-fsanitize=thread \
  -DCMAKE_SHARED_LINKER_FLAGS=-fsanitize=thread
cmake --build build-tsan --target cptp_tests
TSAN_OPTIONS=symbolize=0 ./build-tsan/cptp_tests "[parallel-stress]"
```

`symbolize=0` because on macOS TSan's symbolizer (`atos`) can hang on a report;
symbolize the addresses afterwards with `atos -o` if one shows up. No
HiGHS-internal suppressions are needed (2026-11-18, HiGHS v1.16).

## Where the defaults come from

The README's [Several capacity rows](https://spoorendonk.dk/cptp/#several-capacity-rows) table
gives each component's default; these issues hold the work and the
measurements behind them:

| Component | Issues |
|---|---|
| Formulation, reachability fixing, primal heuristics on every row | [#90] |
| Capacity cuts per row (`capacity_cut_rows`) | [#91], measured on [#99] |
| Surrogate capacity cuts (`capacity_cut_surrogate`) | [#112], left off by [#113] |
| Multistar/GLM on the largest min-cut side (`multistar_largest_side`) | [#168] |
| Cross-row lifted cover w-GLMs (`enable_xcover`) | [#166] |
| Labeling bounds per row (`labeling_rows`) | [#101]–[#103], measured on [#104] and [#115] |
| Labeling join and 2-cycle elimination (`labeling_join`, `labeling_2cycle`) | [#144] |
| Branching hyperplanes per row (`branch_hyper`) | [#100] |
| Root cut loop limits (`root_sepa_rounds`, `root_sepa_stall`) | [#150] |

Cross-capacity inequalities, which combine rows, were studied in a literature
write-up ([#105], on [#86]); surrogate capacity cuts closed none of the root gap
at m = 2, 5 and 10 ([#113]). Further work on cross-row cuts is on [#146].

[#86]: https://github.com/spoorendonk/cptp/issues/86
[#90]: https://github.com/spoorendonk/cptp/issues/90
[#91]: https://github.com/spoorendonk/cptp/issues/91
[#99]: https://github.com/spoorendonk/cptp/issues/99
[#100]: https://github.com/spoorendonk/cptp/issues/100
[#101]: https://github.com/spoorendonk/cptp/issues/101
[#103]: https://github.com/spoorendonk/cptp/issues/103
[#104]: https://github.com/spoorendonk/cptp/issues/104
[#105]: https://github.com/spoorendonk/cptp/issues/105
[#112]: https://github.com/spoorendonk/cptp/issues/112
[#113]: https://github.com/spoorendonk/cptp/issues/113
[#115]: https://github.com/spoorendonk/cptp/issues/115
[#144]: https://github.com/spoorendonk/cptp/issues/144
[#146]: https://github.com/spoorendonk/cptp/issues/146
[#150]: https://github.com/spoorendonk/cptp/issues/150
[#152]: https://github.com/spoorendonk/cptp/issues/152
[#153]: https://github.com/spoorendonk/cptp/issues/153
[#154]: https://github.com/spoorendonk/cptp/issues/154
[#166]: https://github.com/spoorendonk/cptp/issues/166
[#168]: https://github.com/spoorendonk/cptp/issues/168
