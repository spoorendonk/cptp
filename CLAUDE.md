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

From a fresh clone; the gate's own blocks are under `## Build & Test`.

```bash
uv sync      # first: the venv (package, dev and docs groups), which configure looks for
cmake -B build $(command -v ninja >/dev/null && echo -G Ninja) && cmake --build build -j$(nproc)
ctest --test-dir build --output-on-failure -j$(nproc)        # the local gate's suite
ctest --test-dir build -LE lint -j$(nproc)                   # the suite without lint, while iterating
./build/cptp-solve tests/data/tiny4.txt --output_flag false  # Objective: -11
uv run python -m cptp tests/data/tiny4.txt                   # Objective: -11.0
uv run --only-group docs sphinx-build -W -b html docs build/docs/html  # the docs site (doxygen on PATH)
ctest --test-dir build -R 'benchmark_smoke|results_table'    # benchmark smoke, results table check
uv run python benchmarks/multicap_table.py                   # the results table
```

- Results: `benchmarks/*.csv`; the multi-capacity runs in `benchmarks/multicap-*.csv`, from `benchmarks/run_multicap.py` and `benchmarks/compare_pathwyse.py` (`--logs DIR` keeps each run's output locally, for `multicap_table.py --check-logs DIR` on new rows; logs are not committed), described in `docs/results.md`. Numbers from runs in the docs are never typed by hand: `multicap_table.py` builds them between markers from the committed CSV rows.
- Docs pages (`docs/`): quickref, options, results, method, cpp, and the Python reference (autoapi). Contributor detail (docs site, generated files, releases, parallel tree search, TSan, macOS) is in [DEVELOPMENT.md](DEVELOPMENT.md), not repeated here.

# Project: cptp

Capacitated Profitable Tour Problem solver: branch-and-cut following Jepsen et al. (2014), also for open s–t paths. MIP backend is HiGHS with custom callbacks for user cut separation and domain propagation; hyperplane branching goes through auxiliary integer columns.

This file (and `AGENTS.md`, a link to it) is for working on cptp. To use cptp as a command or a library, read the README's Usage (command line and Python examples) and `docs/quickref.md` (the site's Quick reference, also how to build).

## Build & Test

```clean
rm -rf build
```

```build
cmake -B build $(command -v ninja >/dev/null && echo -G Ninja) && cmake --build build -j$(nproc)
```

```test
ctest --test-dir build --output-on-failure -j$(nproc)
```

- `pre-push` runs these three blocks as the local CI (`## Tooling and Gates`), so they need nothing but the build's own dependencies.
- ctest runs, beside the C++ tests, these; when configure misses what one needs, it warns and the test is not registered:
  - `python_tests`, `python_stub`: a Python 3.10+ with pytest and numpy, and Python's development headers (`.venv/bin` first, so `uv sync` is enough). The bindings are then built too, and the tests import the freshly built extension, not the venv's editable snapshot.
  - `results_table` (the marked blocks in README.md and `docs/results.md` are what `benchmarks/multicap_table.py` builds from the committed CSVs) and `benchmark_smoke` (a seconds-long `benchmarks/run_multicap.py` slice through that table, its rows checked against its logs): any Python 3.10+.
  - `docs_build` (label `docs`): `sphinx-build -W` of the site; needs `doxygen` and a Python with the `docs` group (sphinxcontrib-pseudocode among it; MathJax and pseudocode.js are vendored in `docs/_static`).
  - `options_doc`: `docs/options.md` carries `cptp-solve --help` verbatim; after changing an option, `cmake --build build --target cptp_options_doc_update`.
  - `version_sync`: `project(VERSION)` matches `pyproject.toml`, `CITATION.cff`, the README citation and `docs/cpp.md`'s `GIT_TAG`.
  - The lint tests (label `lint`, `## Tooling and Gates`).
- One C++ test by name: `./build/cptp_tests "test name pattern"`.
- Python: each clone makes its own venv with `uv sync` (the `dev` and `docs` groups; it compiles the extension, HiGHS included, so on a shared machine run it under the build budget, e.g. `CMAKE_BUILD_PARALLEL_LEVEL=4`). Never symlink another checkout's `.venv`.
  - `uv run pytest tests/python`, or one test: `uv run pytest tests/python/test_solver.py::test_name -x`.
  - Any `uv run` (the pre-commit hook's too) re-syncs, and so recompiles, after a change to `pyproject.toml`: run `uv sync` under the build budget before committing one.
  - The editable install snapshots the extension and uv rebuilds only on a `pyproject.toml` change: after changing C++ or `python/bindings.cpp`, run `uv sync --reinstall-package cptp` before the Python suite.
- Format C++ (every tracked source, as `pre-commit` checks them): `git ls-files -z '*.h' '*.cpp' | xargs -0 clang-format -i`
- HiGHS is patched with the user-cut and propagator callbacks from `third_party/highs_patch/`. A change to a `*.cmake`, `*.h` or `*.cpp` file there re-patches a pristine HiGHS checkout on the next build; an anchor `apply_patch.cmake` does not find exactly as often as it expects is a configure error. A HiGHS tag bump in `cmake/FetchHiGHS.cmake` needs the `clean` block (FetchContent cannot move the patched tree).

## Development Workflow

1. **Plan**: for non-trivial work, enter plan mode and agree the approach before implementing. Small fixes go straight to code.
2. **Implement**: nothing formats on save; `pre-commit` checks the format.
3. **Test**: run the tests locally before calling work done.
4. **Review**: `## Self-Review`, before pushing; where `/code-review` is unavailable, review manually (or have the group's reviewer do it).

## Git Workflow

- Trunk-based, linear history on main: commit to main and push when the local gates (review, build, test) pass.
- Feature branches are optional for larger changes: always from main (`git checkout main && git pull` first), never from another feature branch, short-lived, merged by rebase or squash (no merge commits on main).

## Tooling and Gates

Hooks live in `.githooks/` (from [wcp](https://github.com/spoorendonk/wcp), `wcp init`). `core.hooksPath` is per checkout, so **a fresh clone has no gates until `wcp init` (or `git config core.hooksPath .githooks`) runs in it**.

- **pre-commit**: `uv run ruff` (format and lint, complexity rule included) and `uv run mypy` over the tree, each skipped, saying so, when the venv lacks it; then `clang-format --dry-run -Werror` over every tracked C++ file, with the major version `.clang-format-version` pins (another version skips it, saying so). It checks, never reformats (run the format command and commit again). Without a `.venv`, `uv run` builds one inside the hook: run `uv sync` first. No tests at commit.
- **commit-msg**: Conventional Commits, subject ≤72 chars. Local edits to wcp's hook: `fixup!`/`squash!`/`amend!` pass (for `git rebase --autosquash`), and `type!:` marks a breaking change.
- **pre-push**: refuses merge commits, unsquashed `fixup!`/`squash!`/`amend!` commits on the trunk (local edit) and a HEAD without a review receipt (`## Self-Review`), then runs the clean/build/test blocks in a fresh worktree of the pushed commit (with `hooks.localCiWorktree` set: in that kept worktree, `clean` skipped, an incremental build). A fresh worktree builds HiGHS from scratch, so a push takes minutes. A push changing only `*.md` files, the root LICENSE or the root `.gitignore` skips the build, except the root CLAUDE.md (the blocks) and, by local edit, the root README.md and anything under `docs/` (`docs_build`, `options_doc`).
- **Lint as ctest tests** (`cmake/Lint.cmake`, label `lint`):
  - `clang_format` checks every tracked C++ file; `clang_tidy:<path>` tidies one translation unit as C++23, warnings as errors, one test per source the build compiles (library, CLI, every test program, `python/bindings.cpp` when the bindings are built). `.clang-tidy`'s `HeaderFilterRegex` reports on this repository's headers only.
  - They need clang-format and clang-tidy **22.1.8**, the group's one toolchain version, pinned in `.clang-format-version` and the `dev` group (`uv sync` puts them in `.venv/bin`, which `cmake/Lint.cmake` and the hooks search first). A missing one is a configure warning that drops its tests; one of another major version (or whose `--version` fails) is the same warning, or a configure error when `CI` is set. The version changes only for every repository of the group at once, through the hub.
  - pre-push runs the suite without the `clang_tidy:` tests, then only those the push reaches, through its cached runner. Without Ninja's dependency log, ctest runs them uncached: just the changed units for a push changing only sources, every unit for one changing a header. A `build/` from another generator makes the build block abort ("generator does not match"): run the `clean` block.
  - A changed header is tidied at push through a one-line stub unit, its includers when the stub fails or cannot be made, and there is no scheduled full lint: **after a header change, run the whole lint** (`ctest --test-dir build -L lint -j4`).
- **No GitHub Actions gate**: the local CI is the gate, and landing never waits on a GitHub run. The one workflow, `docs.yml`, only builds and deploys the docs site: by hand, on a `v[0-9]*` tag, or on a push to `main` that changes the site's sources (shared rule 18's Pages exception). Any other workflow runs at most weekly (`schedule` plus `workflow_dispatch`), never on a push or pull request. Nothing re-checks main after a push, so a `--no-verify` push or one from an ungated clone goes unnoticed unless someone checks `refs/reviews/` by hand: run `wcp init` in every clone.
- **Shared machine**: pin the local CI to the job budget's CPUs, e.g. `git config hooks.localCiCpus 0-3` (a `taskset -c` list; the blocks' `-j$(nproc)` follows; if `taskset` is missing or cannot pin, the hook warns and runs on every CPU), and push under the machine lock: `xk lock -- git push …`.
- `git config blame.ignoreRevsFile .git-blame-ignore-revs` makes `git blame` skip the one whole-tree reformat.

## Hooks Are Files In This Repository

The hooks in `.githooks/` are ordinary shell scripts, committed like any file; `wcp init` copies them there and sets `core.hooksPath`, and installs no Claude Code hooks. They are the whole gate, so a clone without wcp installed is still gated, review receipt included (plain git, `## Self-Review`).

- **Yours to read and edit; keep each one's `# wcp:` line.** It is the digest of the bytes wcp wrote, so `wcp init` refreshes an untouched hook silently and leaves an edited one alone, and `wcp doctor` reports a stale one and one changed on both sides. Edit them when the project needs it, and say so upstream if the default was wrong for everyone.
- **A clone is not gated until `wcp init` runs in it**: git clones neither hooks nor local config. `wcp doctor` reports an unset `core.hooksPath` as an error.
- **They call no wcp** (a missing tool would exit 127, which git reads as a refusal, so nobody could commit the fix). They call the project's own toolchain: a missing optional checker is skipped with a note on stderr; a missing build tool (e.g. `cmake`) fails the block and the push.
- **Never `git push --no-verify` or `git commit --no-verify`** unless explicitly asked. A failing hook is a signal: fix the root cause, or change the hook deliberately and commit that.

## This Document Carries A Provenance Line

- The comments at the top are wcp's record of the bytes it wrote (same scheme as the hooks) and of this project's type; there is no `.wcp/` directory or config file. Leave them in place, first in the file.
- **The prose is yours**: wcp writes this file once and never rewrites it unasked. When wcp adds or changes a section you have not edited, `wcp doctor` names it and `wcp init --interactive` offers it, one section at a time; `n` declines that version for good.

## Running wcp

wcp is a command-line tool installed once per machine, outside any repository.

```sh
uv tool install git+https://github.com/spoorendonk/wcp   # once per machine; @vX.Y.Z for a release
uv tool upgrade wcp                                       # to update an install without a tag
uv tool install --force git+https://github.com/spoorendonk/wcp@vX.Y.Z   # to move a tagged one
wcp --help                                                # the commands; `wcp <command> --help` for each one
```

- **Run `wcp doctor`** after pulling, after updating wcp, and before editing the hooks or this file. It changes nothing, every finding names its fix, and it exits 1 only when the gate does not work (e.g. `core.hooksPath` unset, as in every fresh clone).
- **If `wcp` is not on PATH**, say so rather than installing it unasked: that is a machine-wide change.

## Working Through Issues

A session's goal is often a list of issues (`wcp goal`). Work through them in the order given, one at a time:

1. **Issue check.** Read the issue and what it links. If clear and implementable, say so in one line and go on (fast). If not, write a plan as a comment on the issue (plans go on issues, never in git) and work from it. If a later issue's plan changes an earlier one, re-plan then.
2. **Implement.**
3. **Gate and commit.** Run the gate (`## Build & Test`) and commit: a review reads commits, never uncommitted changes.
4. **Review by one cold reviewer**: a fresh teammate or subagent running `/code-review` on the unpushed commits, never several in parallel. On findings: fix, gate, commit, review again with a fresh reviewer. **At most two rounds**; the fix after the second is confirmed, not reviewed (`## Self-Review`). Anything real left, or found out of scope, becomes its own issue. The bar for filing is a concrete failure scenario or a missing acceptance criterion; nits are fixed within the round or dropped.
5. **Record, push, close.** Record the review on a clean tree, push it with the commit (`## Self-Review`), close the issue.

Without agent teams, implement in the session and review with a fresh subagent; same caps and bar.

**A hygiene goal** (`/goal Hygiene round …`, set by `wcp hygiene`) is a task, not a list of issues: work it from its note. Findings are edits to existing issues or new issues labelled `tech-debt`; nothing is fixed inside the round; one cold reviewer checks the findings (at most two rounds); it ends with the summary comment its note specifies, whose first line is the marker wcp looks for.

## Self-Review

**Code you produced gets reviewed before it lands on main.** Run `/code-review` on your own changes (where it is unavailable, a manual review or the group's reviewer stands in) and act on its findings; it is not a formality to report. The pre-push hook is the backstop, not the review.

**Then record the review and push it with the commit**: `pre-push` refuses a trunk update whose tip has no local receipt, and one whose receipt neither the push carries nor the remote holds (intermediate commits need none):

```sh
git update-ref "refs/reviews/$(git rev-parse HEAD)" HEAD
git push --atomic origin HEAD "refs/reviews/$(git rev-parse HEAD)"
```

- The receipt is a ref named by the reviewed commit, `refs/reviews/<sha>`. It travels with the push, so anyone can check by hand every commit reaching the trunk, including one pushed with `--no-verify` or from an ungated clone; no CI step checks it. `--atomic` lands branch and receipt together or not at all.
- Plain git on purpose: nothing installed, so any reviewer on any machine can write it. All worktrees of a clone see the same receipts; each counts for its one commit, wherever checked out, and nothing else.
- **What it means**: a review happened at this commit, not what was reviewed. It carries exactly the trust of whoever wrote it, and anybody can write one; what it buys is that nobody pushes unreviewed work *without noticing*.
- A later commit has no receipt, so the next push is refused again, deliberately: a new commit, including the fix for review findings, is unreviewed work.
- **The fix after the last round** gets no third review: the second round's reviewer reads the fix commit alone (`git show <sha>`) against its own findings, looking for nothing new, and the receipt is recorded once it confirms them addressed. What it does not confirm is taken out of the fix (a new commit, which the same reviewer confirms before its receipt), and becomes its own issue.
- **Record only on a clean tree.** With nothing new committed, a review reads uncommitted changes, so the receipt would name a commit without what was read. Commit, then review, then record. Untracked scratch files do not matter; staged or unstaged changes to tracked files do.

## Commit Messages

- Conventional Commits: `type: description` or `type(scope): description`.
- Types: `feat`, `fix`, `refactor`, `test`, `docs`, `style`, `perf`, `chore`, `build`, `ci`.
- Subject ≤72 characters. Focus on **why**, not what.

## Architecture

Under `src/`:

- **`core/`**: `Problem` (m >= 1 capacity rows, every one enforced), `Edge`, `Solution`; I/O for several instance formats; graph primitives (Gomory–Hu tree, Dinitz max-flow, static adjacency graph, digraph).
- **`sep/`**: cut separators, each a `Separator`: SEC, RCI, multistar/GLM, RGLM, comb (handles from the extended Padberg–Hong odd-component heuristic of Kobeaga, Merino and Lozano 2024; `enable_comb`, off by default), SPI, and xcover (cross-row lifted cover w-GLMs; `enable_xcover`, off by default). RCI, multistar and RGLM cut per capacity row (`capacity_cut_rows`). `HiGHSBridge` calls the registered separators directly each callback round (in sub-MIPs, SEC only); `SeparationOracle` checks incumbent feasibility; `cut_cleanup` drops near-zero coefficients before a cut reaches HiGHS.
- **`preprocess/`**: capacity-aware labeling (forward/backward bounds on the rows `labeling_rows` picks, row 0 by default), edge elimination against the upper bound and chain bounds (`chain_lower_bound*`), in `edge_elimination.h`; demand reachability in `reachability.h`; `BoundPropagator` (only tests call it). Node elimination and the propagation callback are in `HiGHSBridge`.
- **`heuristic/`**: LP-guided primal heuristic (construction + ILS: 2-opt, relocate, swap, drop-add).
- **`model/`**: `Model`, the user-facing API, with `options.h`; `HiGHSBridge`, the central integration point, wires the formulation, separators, propagator and heuristic callback into HiGHS; `hyperplane.h`, the `branch_hyper` branching columns.
- **`parallel/`**, **`util/`**: thread helpers; logger and timer.
- **`cli/`**: `cptp-solve`. **`python/`** (top level): nanobind bindings exposing `Model`, `Problem` and `solve()`.

Data flow: `Problem` → `Model::solve()` → `HiGHSBridge` builds the IP and installs the callbacks → HiGHS branch-and-cut → `SolveResult`.

## C++

- Target C++23 with modern features (`std::expected`, concepts, ranges, `constexpr`).
- Style: Google-based, enforced by `.clang-format` and `.clang-tidy`.
- `#pragma once` include guards. Minimize includes in headers; forward-declare where possible.
- FetchContent for CMake dependencies. The root `CMakeLists.txt` lists the `src/` and `tests/` sources; `python/` has its own.
- Tests: Catch2, `test_<module>.cpp` in `tests/`, named descriptively: `TEST_CASE("Model solves trivial 3-node instance", "[model]")`.

## Python

- Style: `ruff` (format + lint) and `mypy --strict`, configured in `pyproject.toml`.
- Full type annotations on every function.
- Built-in generics (`list[int]`, `dict[str, Any]`) and `|` unions.
- Tests: `test_<module>.py` in `tests/python/`; `conftest.py` for shared fixtures, `pytest.mark.parametrize` for data-driven tests.
- Dependencies pinned with `>=` lower bounds in `pyproject.toml`, except clang-format/clang-tidy (exact, the toolchain pin) and `numpy` (unversioned).

## nanobind Bindings

- Bindings live in `python/`, apart from the core C++ logic.
- C++ `camelCase` → Python `snake_case`; `nb::arg("name")` for Python-friendly parameter names.
- nanobind manages ownership by default. `nb::rv_policy::reference` only when C++ keeps ownership and guarantees the object outlives Python references.
- Never return raw pointers without an explicit lifetime annotation. Prefer returning by value or `std::shared_ptr`; document ownership on each binding that transfers or shares it.
- Automatic conversions for standard types (`std::string` ↔ `str`, `std::vector` ↔ `list`); `nb::ndarray` for NumPy.
- Test bindings from Python with pytest, not from C++.
- Type stubs `python/cptp/_cptp.pyi` are generated by nanobind's stubgen and committed (mypy and, through `py.typed`, a wheel's users see the real types); every bindings build regenerates `build/python/cptp/_cptp.pyi`, and `python_stub` fails when the build's copy (`build/python/cptp/`) differs. After changing `python/bindings.cpp`: `cmake --build build --target cptp_python_stub_update`, and commit. Never edit it by hand; ruff skips it, mypy checks it.

## Reference Correctness

When implementing from papers, pseudocode, or open-source references:
- Match the reference algorithm exactly: no early exits, iteration limits, size caps or "optimization" shortcuts that change its behavior.
- Heuristic approximations only when explicitly asked.
- Implement the reference's edge cases and special handling; don't simplify them away.

## Plan Adherence

- Follow the agreed plan exactly: no shortcuts, skipped steps or deferred work without explicit permission.
- If the plan should change, stop and discuss; don't silently diverge.
- Implement everything in the plan; no TODO placeholders or stubs unless explicitly asked.

## Common Mistakes

### Behavioral
- **Don't add unrequested features.** Asked for X, deliver X, not X plus "helpful" extras.
- **Don't refactor surrounding code.** A bug fix doesn't clean up adjacent code.
- **Don't skip tests to move faster**: run the full suite (the `test` block) even for trivial-seeming changes, not only a targeted run.
- **Don't silently change approach.** If something isn't working, say so.

### Technical
- **Don't invent APIs**: verify functions, flags and methods exist before using them.
- **Don't ignore type errors.** Fix the root cause of a mypy/clang-tidy finding; don't suppress or work around it.
- **Don't use deprecated patterns.** Check current docs, not training data; prefer modern idioms.
- **Read before writing.** Read a file before modifying it; don't guess its structure.
