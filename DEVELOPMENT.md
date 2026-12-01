# Development

How to build, test and change cptp. The README and the
[documentation site](https://spoorendonk.dk/cptp/) are for using the solver;
this file is for working on it.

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
[CLAUDE.md](CLAUDE.md) (clean, build, with Ninja when installed, and the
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
`docs/index.md` pulls in the README from its `docs:start` marker and puts its
own figure between the `figure:start` and `figure:end` markers. Next to it are
the quick reference (with the instance formats), the options, the results, the
method, a C++ reference (Doxygen XML of the user-facing headers, rendered by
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
`git describe` over the release tags: the tag for a build on a tag, or the
last tag, a `+` and the short commit for a build after it, e.g.
`v0.2.0+ (<hash>)`. Without the tags (a shallow clone), `project(VERSION)`
stands in for the last tag; outside a cptp checkout (e.g. a source archive
inside another repository), it is the version.

The version itself has one source, `project(VERSION)` in `CMakeLists.txt`.
`pyproject.toml`, `CITATION.cff`, the README's software citation and the
README's FetchContent `GIT_TAG` repeat it, and the ctest test `version_sync`
fails when one of them differs: bump them
together at a release. Zenodo mints a version's DOI only after its tag, so
the README's citation and `CITATION.cff` carry the concept DOI, which is right
before and after. Once Zenodo has minted the version's own DOI, add it to
`CITATION.cff`'s list of earlier versions; no test can check it.

The landing page's figure, the sidebar logo and the favicon are committed SVGs
in `docs/figures/`, beside `tour-card.png`, the 1200×627 image of the Open
Graph tags (`sphinxext-opengraph`) that gives a link to the site its preview
card on LinkedIn and elsewhere, which render no SVG. `docs/figures/make_tour.py`
draws them all from an optimal solve
of a Roberti instance through the Python API; the docs build does not run it.
Redraw them after a change that moves that tour, with the extension rebuilt
from the current C++ (`uv sync --reinstall-package cptp`, under the build
budget): `uv run python docs/figures/make_tour.py`. It prints the instance and how many
customers the tour visits, which the captions in `docs/index.md` and the
README's state: update them to match. The accent colour is set in `docs/conf.py`, and the script
draws in the same colours.

## Parallel tree search

HiGHS's parallel tree search is on by default (HiGHS's own `parallel=choose`)
whenever a solve has more than one thread. `parallel=off` runs one
branch-and-bound tree, with cptp's separators and labeling parallel inside it
instead. On a small set (six SPPRCLIB instances and their two-row multicap
versions, three seeds, `threads=4`, Mac mini) the parallel search took a median
0.81 of the serial tree's time (IQR 0.62–0.91) and reached the same optima.
The callbacks are safe under it.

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

