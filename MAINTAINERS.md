# Maintainers & Maintenance Model

This document defines the ownership, triage/review SLA, release cadence, and CI cost model for
`vlang-science/vql` (`ADR-005`).

## Ownership & Governance

- **Organization:** [Vlang Science](https://github.com/vlang-science)
- **Primary Module:** `vql` (Pure-V Quantum Computing, Simulation, QIS, Algorithms, QEC)
- **Maintainer Team:** `@vlang-science/maintainers` (lead: `@ulises-jeremias`)

## Triage & Review SLA

| Activity | Target SLA | Notes |
|---|---|---|
| Security / OOM admission-control reports | 72 hours initial acknowledgment | Private advisory workflow (`SECURITY.md`) |
| Bug reports & regression issues | 5 business days | Must include minimal V reproduction |
| Pull request first review | 7 business days | PRs must link a discussed issue (`Closes`/`Refs #n`) |
| Dependabot / V toolchain bumps | 14 days | Verified against full sequential `bin/test` |

## Release Cadence

- **Versioning:** Independent Semantic Versioning (`v0.1.0`, `v0.2.0`, ...).
- **Decoupling:** `vql` has `dependencies: []` in `v.mod` and releases **independently** of the
  `vsl`/`vtl` lockstep release cycle (`ADR-001`, `ADR-003`).
- **Cadence:** Minor/patch releases on demand when scoped roadmap milestones land and pass all
  CI, doc-audit, formatting, and differential verification checks.

## CI Runner & Cost Model

- **Runners:** Standard GitHub-hosted `ubuntu-latest` (22.04 / 24.04) runners only. No mandatory
  GPU or self-hosted runners.
- **Test Execution:** Sequential single-package `v -no-parallel -cc gcc test` via `bin/test` with
  bounded memory limits (`n <= 12` for exponential simulators; `n >= 100` tested only on $O(n^2)$
  Clifford stabilizer tableau) to prevent CI OOM and keep runner minutes predictable.
- **Concurrency:** PR workflows use `cancel-in-progress: true` so superseded commits do not burn
  runner quota.
- **Gates:**
  - `Danger PR checks`: linked issue policy + fork-safe PR hygiene (`dangerfile.test.mjs`).
  - `V Lint Gate`: `audit_public_docs.vsh --summary` (`missing_public_docs=0`), `v fmt -verify`,
    `v check-md -hide-warnings`, `bash -n bin/test`.
  - `CI Gate`: Pure-V default tests + `--prod` build tests + Python `numpy` differential check.
