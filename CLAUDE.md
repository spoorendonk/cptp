<!-- wcp: CLAUDE.md base=a4298469922d type=cpp-python -->
<!-- wcp-declined: 996da8f2cf7d Communication Style -->
<!-- wcp-declined: 0c56c7b46579 Code Navigation -->
<!-- wcp-declined: 058a3f5e0313 Issue Tracking -->
<!-- wcp-declined: a6e5ec6d33d8 CLAUDE.md Discipline -->
<!-- wcp-declined: 6e3ad83d1cb5 Complexity -->
<!-- wcp-declined: 448be1202c3e CMake -->
<!-- wcp-declined: e9feadcddcb5 Testing (GoogleTest) -->
<!-- wcp-declined: cc3df5ee540d Testing (pytest) -->
<!-- wcp-declined: 004504610dd6 Dependencies -->
<!-- wcp-declined: c4fc130d1235 Ownership and Lifetime -->
<!-- wcp-declined: cf8d0fc1773f Type Conversions -->
<!-- wcp-declined: 7e7de94f1273 Testing Bindings -->
<!-- wcp-declined: 9070a09f6181 LSP -->
## Quick reference

```bash
CMAKE_BUILD_PARALLEL_LEVEL=4 uv sync  # first, in every clone: the venv configure looks for; compiles HiGHS
cmake -B build $(command -v ninja >/dev/null && echo -G Ninja) && cmake --build build -j$(nproc)
ctest --test-dir build --output-on-failure -j$(nproc)        # the local gate's suite
ctest --test-dir build -LE lint -j$(nproc)                   # the suite without lint, while iterating
./build/cptp_tests "test name pattern"                       # C++ tests by name
uv run pytest tests/python/test_solver.py::test_name -x      # one Python test
./build/cptp-solve tests/data/tiny4.txt --output_flag false  # Objective: -11
uv run python -m cptp tests/data/tiny4.txt                   # Objective: -11.0
uv run --only-group docs sphinx-build -W -b html docs build/docs/html  # the docs site (doxygen on PATH)
ctest --test-dir build -R 'benchmark_smoke|results_table'    # benchmark smoke, results table check
uv run python benchmarks/multicap_table.py                   # the results table
git ls-files -z '*.h' '*.cpp' | xargs -0 .venv/bin/clang-format -i  # format every C++ source
```

Builds, ctest and pushes run under the machine lock: `xk lock -- CMD` on Linux, `wcp build -- CMD` on macOS.

# Project: cptp

Capacitated Profitable Tour Problem solver: branch-and-cut following Jepsen et al. (2014), also for open s–t paths. The MIP backend is HiGHS, patched with callbacks for user cuts and domain propagation. C++23, nanobind bindings.

Read on demand:

| Read | When |
|---|---|
| `docs/quickref.md`, `docs/options.md` | using the command or library, instance formats, options |
| `docs/method.md` | the algorithm: formulation, cuts, labeling, branching |
| `docs/results.md` | the benchmark runs and their scripts |
| [DEVELOPMENT.md](DEVELOPMENT.md) | hooks and lint at push, macOS, docs site, releases, parallel tree search, TSan |

Issues, reviews, pushing, scratch and runs follow wcp's shared and group rules. Where this file is more specific, it wins.

## Build & Test

`pre-push` runs these three blocks, found by their tags, as the local CI; they need nothing but the build's own dependencies.

```clean
rm -rf build
```

```build
cmake -B build $(command -v ninja >/dev/null && echo -G Ninja) && cmake --build build -j$(nproc)
```

```test
ctest --test-dir build --output-on-failure -j$(nproc)
```

- **A missing tool drops tests with only a configure warning**: the Python tests (pytest, numpy, development headers), `docs_build` (`doxygen`, the `docs` group) and the lint tests (the pinned clang tools). `uv sync` and `doxygen` on PATH are enough; read configure's warnings.
- **Configure downloads SPPRCLIB and Roberti** into `benchmarks/instances/{spprclib,roberti}/` (untracked) with `benchmarks/fetch_instances.sh`, from rcspp-dataset at the ref it pins, and keeps them; the tests read them. Without a configure, run the script before `uv run pytest`.
- A `build/` from another CMake generator aborts the build ("generator does not match"): run the `clean` block.
- **Generated or checked copies**, each with a ctest test that fails when it is stale:

| Committed | Test | After a change |
|---|---|---|
| `docs/options.md` (`cptp-solve --help`) | `options_doc` | `cmake --build build --target cptp_options_doc_update` |
| `python/cptp/_cptp.pyi` (stubs; never by hand) | `python_stub` | `cmake --build build --target cptp_python_stub_update` |
| marked blocks in `README.md`, `docs/results.md` | `results_table` | `uv run python benchmarks/multicap_table.py` prints the table, with `--check` compares every block (`docs/results.md`); never type a run's numbers by hand |
| the version in five files | `version_sync` | bump them together (DEVELOPMENT.md, Releases) |

- **The venv's extension is a snapshot.** ctest tests the freshly built one, but for `uv run pytest` after changing C++ or `python/bindings.cpp`, first run `uv sync --reinstall-package cptp`.
- **Every `uv sync` that compiles runs under the build budget** (`CMAKE_BUILD_PARALLEL_LEVEL=4`): the first, `--reinstall-package`, and the one after a `pyproject.toml` change, which any `uv run` (the pre-commit hook's too) would otherwise do itself, HiGHS included, so run it before committing one. Never symlink another checkout's `.venv`.
- **HiGHS is patched** from `third_party/highs_patch/`. A change there re-patches on the next build; an anchor `apply_patch.cmake` does not find exactly as often as it expects is a configure error. A HiGHS tag bump (`cmake/FetchHiGHS.cmake`) needs the `clean` block.

## Hooks and Lint

`.githooks/` is the whole gate, plain shell that calls no wcp; no GitHub workflow gates anything (`docs.yml` only deploys the site). **A fresh clone has no gate until `wcp init` or `git config core.hooksPath .githooks` runs in it.**

- **pre-commit**: ruff and mypy over the tree, clang-format over every tracked C++ file. It checks, never reformats, and runs no tests; a tool it misses is skipped, saying so.
- **commit-msg**: Conventional Commits, below.
- **pre-push**: refuses, on the trunk, merge commits, unsquashed `fixup!`/`squash!`/`amend!` commits and a tip without a review receipt; then runs the blocks above in a fresh worktree of the pushed commit (HiGHS from scratch, so minutes). Only a push of `*.md` files, `LICENSE` or `.gitignore` skips the build, and not one touching this file, `README.md` or `docs/`.
- **After a header change, run the whole lint**: `ctest --test-dir build -L lint -j4`. The push tidies a changed header mostly on its own, not its includers, and nothing lints the whole tree later.
- clang-format and clang-tidy are **22.1.8**, the group's one version (`.clang-format-version`, the `dev` group); it changes only for every repository at once, through the hub.
- **Never `--no-verify`** unless explicitly asked: fix the cause, or change the hook deliberately and commit that.
- `commit-msg` and `pre-push` carry local edits (`fixup!` and `type!:` subjects, the trunk's `fixup!` check, the README and `docs/` gated): `wcp init --force` on them loses those. Keep each hook's `# wcp:` line and this file's comment lines at the top.

## Git Workflow

- Trunk-based, linear history: commit to `main`, push when review, build and tests pass. A feature branch is optional, cut from an up-to-date `main`, short-lived, landed by rebase or squash.
- Commits: `type(scope): description`, scope optional, `!` before the colon for a breaking change. Types: `feat`, `fix`, `refactor`, `test`, `docs`, `style`, `perf`, `chore`, `build`, `ci`. Subject ≤72 characters, saying **why**.

## Working Through Issues

One at a time, in the order given:

1. **Issue check.** Clear and implementable: say so in one line and go on. If not, write a plan as a comment on the issue and work from it; re-plan if a later issue changes it.
2. **Implement**, then run the full gate, also for a trivial-looking change, and commit: a review reads commits.
3. **Review** (`## Self-Review`), at most two rounds, fixing and gating between them.
4. **Record, push, close** the issue.

A real finding left after round two, or out of scope, becomes its own issue; file only what has a concrete failure scenario or a missing acceptance criterion, and fix or drop nits. If `wcp` is not on PATH, say so; don't install it unasked.

## Self-Review

**Code you produced is reviewed before it lands**, by one cold reviewer per round: `wcp review auto`; without wcp, a fresh agent running `/code-review` on the unpushed commits, or a manual review. Then, on a clean tree, record the receipt `pre-push` requires and push it with the commit:

```sh
sha=$(git rev-parse HEAD)
git update-ref "refs/reviews/$sha" "$sha"
git push --atomic origin "$sha:refs/heads/main" "refs/reviews/$sha"
```

- Push the id, not `HEAD`, and commit nothing while the push runs: git may resolve a name again after the gate.
- The receipt says that a review happened at this commit, nothing more. It counts for that commit alone: a new one, also a fix for findings, needs its own. Intermediate commits need none.
- The fix after the last round is confirmed by that round's reviewer (`git show <sha>` against its own findings), not reviewed again. What it does not confirm comes out in a new commit, which it confirms too, and becomes its own issue.

## Architecture

`Problem` → `Model::solve()` → `HiGHSBridge` builds the IP and installs the callbacks → HiGHS branch-and-cut → `SolveResult`. Under `src/`:

- **`model/`**: `Model`, the user-facing API, with `options.h` (cut defaults); `HiGHSBridge`, the central integration point: it calls the separators each callback round, and holds node elimination and the propagation callback; `hyperplane.h`, the auxiliary integer columns `branch_hyper` branches on.
- **`core/`**: `Problem` (m >= 1 capacity rows, every one enforced), `Solution`, instance I/O, graph primitives.
- **`sep/`**: the `Separator`s: SEC, RCI, multistar/GLM on by default; RGLM, comb and SPI off. RCI, multistar and RGLM cut per capacity row (`capacity_cut_rows`). `SeparationOracle` checks incumbent feasibility.
- **`preprocess/`**: capacity-aware labeling bounds on the rows `labeling_rows` picks (row 0 by default), edge elimination, demand reachability.
- **`heuristic/`**: LP-guided primal heuristic. **`parallel/`**, **`util/`**, **`cli/`** (`cptp-solve`); bindings in top-level **`python/`**.

Pitfalls:

- In sub-MIPs only SEC runs, at the root node, and the columns are another (presolved) space: each cut is translated back to it, and the propagator skips sub-MIPs.
- `BoundPropagator` is called only by tests; the live propagation is in `HiGHSBridge`.
- HiGHS's parallel tree search is on by default, so callbacks run concurrently and must stay thread-safe; results with more than one thread vary between runs (DEVELOPMENT.md).

## C++

- C++23 (`std::expected`, concepts, ranges). Google-based style, `.clang-format` and `.clang-tidy`, whose warnings are errors.
- `#pragma once`; minimal includes in headers, forward-declare where possible.
- FetchContent for dependencies. The root `CMakeLists.txt` lists the `src/` and `tests/` sources; `python/` has its own.
- Tests: Catch2, `tests/test_<module>.cpp`, descriptive names with a tag: `TEST_CASE("Model solves trivial 3-node instance", "[model]")`.

## Python

- `ruff` and `mypy --strict` (`pyproject.toml`); full annotations, built-in generics, `|` unions. Python 3.10+.
- Dependencies get `>=` lower bounds, except the clang tools (exact) and `numpy` (unversioned).
- Tests: pytest, `tests/python/test_<module>.py`, `parametrize` for data-driven ones.

## nanobind Bindings

- Bindings live in `python/`, no binding code in `src/`. Python names are `snake_case`, with `nb::arg("name")`; `nb::ndarray` for NumPy.
- nanobind owns by default. `rv_policy::reference` only when C++ keeps ownership and outlives the Python references; no raw pointers without a lifetime annotation. Prefer a value or `std::shared_ptr`, and document ownership that is transferred or shared.
- Test bindings from Python, not from C++.

## Reference Correctness

Implementing from a paper, pseudocode or reference code: match it exactly. No early exits, iteration limits, size caps or shortcuts that change its behavior, no heuristic approximations unless asked, every edge case kept.

## Working Rules

- Follow the agreed plan. To change it, or when an approach is not working, stop and say so; never diverge silently. No TODOs or stubs unless asked.
- Deliver what was asked: no extra features, no refactoring of surrounding code.
- Don't invent APIs, flags or methods: verify they exist in the code or current docs.
- Fix the root cause of a mypy or clang-tidy finding; don't suppress it.
