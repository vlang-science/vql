# Contributing to VQL

Thank you for contributing to `vlang-science/vql`. Please read this guide before writing code
or opening a pull request.

---

## Step 0 — Issue First (Mandatory Policy)

**Every new feature, refactor, API addition, or module change must be discussed in a GitHub
issue BEFORE you open a PR.**

1. Check [`ROADMAP.md`](ROADMAP.md) and
   [GitHub Project #4](https://github.com/orgs/vlang-science/projects/4) for an open scoped issue.
2. If no issue exists, open one using
   [`feature-request.yml`](.github/ISSUE_TEMPLATE/feature-request.yml) (or `bug-report.yml` /
   `documentation.yml`) so maintainers can align on scope, API shape, and module placement.
3. **Danger.js enforcement:** the PR description must contain a closing or reference keyword
   followed by an issue, for example `Closes #123`, `Fixes #123`, `Resolves #123`, `Refs #123`,
   or `Part of #123`. A bare `#123` or text inside HTML comments does not count.

---

## Step 1 — Module Placement and Ecosystem Rules

Before creating any file, read [`AGENTS.md`](AGENTS.md) and
[`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md).

- **Zero external dependencies:** `v.mod` MUST keep `dependencies: []`. Core packages (`core/`,
  `sim/`, `qis/`, `algo/`, `qec/`) depend only on the V standard library.
- **Canonical little-endian ordering:** Qubit `q_0` is the least-significant bit (`1 << q`).
- **Pre-execution OOM controls:** All simulator allocations must pass checked `i64` & 32-bit
  slice estimators in `sim/memory.v`.
- **No new top-level directories or `*/v.mod` submodules** unless explicitly approved in the
  linked issue and registered in `AGENTS.md`, `docs/ARCHITECTURE.md`, and
  `.github/danger/danger-core.mjs`.

---

## Step 2 — Fork and Branch Workflow (`git` + `gh`)

1. Fork `vlang-science/vql` and clone it:

```bash
gh repo fork vlang-science/vql --clone
cd vql
git remote -v
```

2. Create a topic branch from an up-to-date `upstream/main`:

```bash
git fetch upstream
git checkout -b feat/123-short-description upstream/main
```

3. Commit logical changes in English using Conventional Commits (`core:`, `sim:`, `qis:`, `algo:`,
   `qec:`, `docs:`, `ci:`, `tests:`, `bench:`).
4. Push to your fork and open a PR referencing the issue (`Closes #123`).

---

## Step 3 — Coding, Doc, Test, and Benchmark Standards

- Format V sources before committing (`v -no-parallel fmt -w <files>`).
- Every `pub` declaration outside tests, examples, and benchmarks must have an immediate `//`
  doc comment on the line directly above it (`missing_public_docs=0`).
- Keep unit tests bounded (`n <= 12` for exponential simulators; `n >= 50` only for $O(n^2)$
  Clifford or $O(n\chi^2)$ MPS) and never chain `or { return }` assertions in one `fn test_*`.
- Never time `v run`; compile benchmarks with `-prod`, warm up outside the timed loop, and pin
  `VJOBS=1`, `OPENBLAS_NUM_THREADS=1`, and `OMP_NUM_THREADS=1`.

---

## Step 4 — Local Verification Before Opening a PR

Confirm no competing `v` process is running, serialize V commands under `flock` + `systemd-run`
from your `$VMODULES` parent directory, and run the repository gates:

```bash
pgrep -a -x v || true
flock /tmp/vlang_science_v.lock systemd-run --user --scope --quiet \
  --working-directory="$HOME/.vmodules" -p MemoryMax=2G -p MemorySwapMax=0 \
  -p CPUQuota=150% /usr/bin/env VJOBS=1 v -no-parallel -cc gcc fmt -verify ./vql
flock /tmp/vlang_science_v.lock systemd-run --user --scope --quiet \
  --working-directory="$HOME/.vmodules" -p MemoryMax=2G -p MemorySwapMax=0 \
  -p CPUQuota=150% /usr/bin/env VJOBS=1 v -no-parallel -cc gcc check-md -hide-warnings \
  ./vql/README.md ./vql/CONTRIBUTING.md
python3 vql/tools/audit_public_docs.py --root vql --summary
node --test vql/.github/danger/dangerfile.test.mjs
./vql/bin/test
python3 vql/tools/verify_numpy.py
```
