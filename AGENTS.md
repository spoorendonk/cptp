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

From a fresh clone, with a C++23 compiler, CMake 3.25+, `uv`, `curl` and `tar`; Ninja is used when installed, and `uv sync` and the first configure need the network.

```bash
git config core.hooksPath .githooks   # once per clone: no hook runs without it
CMAKE_BUILD_PARALLEL_LEVEL=4 uv sync  # before configuring: the venv configure looks for; compiles HiGHS
cmake -B build $(command -v ninja >/dev/null && echo -G Ninja) && cmake --build build -j$(nproc)
ctest --test-dir build --output-on-failure -j$(nproc)        # the local gate's suite
ctest --test-dir build -LE lint -j$(nproc)                   # the suite without lint, while iterating
ctest --test-dir build -L lint -j4                           # the whole lint, after a header change
./build/cptp_tests "test name pattern"                       # C++ tests by name (cptp_tests_extra too)
./build/cptp-solve tests/data/tiny4.txt --output_flag false  # Tour: 0 -> 1 -> 2 -> 0, Objective: -11
uv run python -m cptp tests/data/tiny4.txt                   # Objective: -11.0
```

- Local gate: the `clean`, `build` and `test` blocks under **Build & Test**, as `.githooks/pre-push` runs them.
- On the maintainer's hosts, builds, ctest and pushes run under the machine lock: `xk lock -- CMD` on Linux, `wcp build -- CMD` on macOS.

# Project: cptp

Capacitated Profitable Tour Problem solver: branch-and-cut following Jepsen et al. (2014), also for open s–t paths and several capacity rows. The MIP backend is HiGHS, patched with callbacks for user cuts and domain propagation. A C++23 library with a command-line solver, `cptp-solve`, and nanobind bindings.

## Read before

The sections named here are in [DEVELOPMENT.md](DEVELOPMENT.md) unless another file is given.

| Before you | Read |
|---|---|
| change anything under `src/`: the model, a callback, cuts, labeling, propagation, heuristics | **Architecture**, with its pitfalls (column order, sub-MIPs, thread safety); `docs/method.md` for the algorithm |
| write C++, Python or binding code | **Code conventions** |
| add, tag or run single tests, or run `uv run pytest` after a C++ change | **Tests** |
| touch `third_party/highs_patch/`, the HiGHS version, or any dependency in `pyproject.toml` | **The HiGHS patch and dependencies** |
| change an option or `--help`, the Python API, a results table, or fix a "stale copy" test | **Generated files** |
| run a benchmark or report its numbers | `docs/results.md`, and **Generated files** |
| format code, bump a clang tool, or add a directory under `src/` | **Formatting and the clang tools**, **Lint tests** |
| edit anything in `.githooks/`, or run `wcp init --force` | **Changing the hooks** |
| edit `docs/` or build the site | **Documentation site** |
| bump the version or release | **Releases** |
| judge results that vary between runs, or look for a data race | **Parallel tree search**, **ThreadSanitizer** |
| build on macOS, or set where the gate runs | **macOS**, **Build and gate** |
| use the command or library, or need an instance format or option | `docs/quickref.md`, `docs/options.md` |

## Rules

Issues, reviews, pushing, scratch and runs follow wcp's shared and group rules. Where this file is more specific, it wins. If `wcp` is not on PATH, say so; don't install it unasked.

- **Linux first.** The code must be right on Linux. A macOS-only failure gets a small portable fix. There is no Windows work.
- **Reference correctness.** Implementing from a paper, pseudocode or reference code: match it exactly. No early exits, iteration limits, size caps or shortcuts that change its behavior, no heuristic approximations unless asked, every edge case kept.
- **Follow the agreed plan.** To change it, or when an approach is not working, stop and say so; never diverge silently. No TODOs or stubs unless asked.
- **Deliver what was asked:** no extra features, no refactoring of surrounding code.
- Don't invent APIs, flags or methods: verify they exist in the code or current docs.
- Fix the root cause of a mypy or clang-tidy finding; don't suppress it.
- HiGHS's parallel tree search is on by default: callbacks run concurrently and must stay thread-safe, and results with more than one thread vary between runs.
- Never edit a generated copy by hand: `docs/options.md`'s `--help` block, `python/cptp/_cptp.pyi`, or a run's numbers in `README.md` and `docs/results.md`. A ctest test fails when one is stale; **Generated files** has the refresh commands.
- Run the full gate before you call work done, also for a trivial-looking change, and commit: a review reads commits.

## Build & Test

`pre-push` runs these three blocks, found by their tags, as the local CI: keep them executable as written.

```clean
rm -rf build
```

```build
cmake -B build $(command -v ninja >/dev/null && echo -G Ninja) && cmake --build build -j$(nproc)
```

```test
ctest --test-dir build --output-on-failure -j$(nproc)
```

- **A missing tool drops tests with only a configure warning**: the Python tests (pytest, numpy, development headers), `docs_build` (`doxygen`, the `docs` group), the lint tests (the pinned clang tools), and `results_table` and `benchmark_smoke` (any Python 3.10+). `uv sync` and `doxygen` on PATH are enough; read configure's warnings.
- **Configure downloads SPPRCLIB and Roberti** into `benchmarks/instances/` (untracked), and the tests read them. Without a configure, run `benchmarks/fetch_instances.sh` before `uv run pytest`.
- A `build/` from another CMake generator aborts the build ("generator does not match"): run the `clean` block.
- **The venv's extension is a snapshot.** After changing C++ or `python/bindings.cpp`, run `uv sync --reinstall-package cptp` before `uv run pytest`, or it tests the old code. ctest tests the freshly built one.
- **Every `uv sync` that compiles runs under the build budget** (`CMAKE_BUILD_PARALLEL_LEVEL=4`): the first, `--reinstall-package`, and the one after a `pyproject.toml` change. Never symlink another checkout's `.venv`.

## Hooks and Lint

**A fresh clone has no gate until `wcp init` or `git config core.hooksPath .githooks` runs in it**, and no GitHub workflow gates anything.

- **pre-commit**: ruff and mypy over the tree, clang-format over every tracked C++ file. It checks, never reformats, and runs no tests; a tool it misses is skipped, saying so.
- **pre-push**: refuses merge commits and unsquashed `fixup!`/`squash!`/`amend!` commits on the trunk, and a push whose commit has no review receipt; then runs the blocks above in a fresh worktree of the pushed commit (HiGHS from scratch, so minutes). Only a push of `*.md` files, `LICENSE` or `.gitignore` skips the build, and not one touching this file, `README.md` or `docs/`.
- **After a header change, run the whole lint** (`ctest --test-dir build -L lint -j4`). The push tidies a changed header mostly on its own, not its includers, and nothing lints the whole tree later.
- **Never `--no-verify`** unless explicitly asked: fix the cause, or change the hook deliberately and commit that.

## Git Workflow

- Trunk-based, linear history: commit to `main`, push when review, build and tests pass. A feature branch is optional, cut from an up-to-date `main`, short-lived, landed by rebase or squash.
- Commits (`commit-msg` checks them): `type(scope): description`, scope optional, `!` before the colon for a breaking change. Types: `feat`, `fix`, `refactor`, `test`, `docs`, `style`, `perf`, `chore`, `build`, `ci`. Subject ≤72 characters, saying **why**.

## Review Receipt

**Code you produced is reviewed before it lands**, by one cold reviewer per round, at most two rounds: `wcp review auto`; without wcp, a fresh agent reviewing the unpushed commits (in Claude Code, `/code-review`), or a manual review. Then, on a clean tree, record the receipt `pre-push` requires and push it with the commit:

```sh
sha=$(git rev-parse HEAD)
git update-ref "refs/reviews/$sha" "$sha"
git push --atomic origin "$sha:refs/heads/main" "refs/reviews/$sha"
```

- Push the id, not `HEAD`, and commit nothing while the push runs: git may resolve a name again after the gate.
- The receipt says that a review happened at this commit, nothing more. It counts for that commit alone: a new one, also a fix for findings, needs its own. Intermediate commits need none.
- The fix after the last round is confirmed by that round's reviewer (`git show <sha>` against its own findings), not reviewed again.

## AGENTS.md

`CLAUDE.md` is a symlink to this file, for Claude Code: edit `AGENTS.md`. Leave its comment lines at the top, the `# Project:` heading and the tagged blocks under **Build & Test** as they are: tools read them. Keep the file at or below 10,000 bytes: what matters for one kind of work goes to `DEVELOPMENT.md` or `docs/`, with a line under **Read before**.
