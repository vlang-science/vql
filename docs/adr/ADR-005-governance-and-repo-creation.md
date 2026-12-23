# ADR-005: Repository Governance, Maintenance Model, and Release Cadence

- **Status:** Accepted
- **Date:** 2026-12-10
- **Scope:** `vlang-science/vql` and `vlang-science/vpqc`

## Decision

1. **Pre-Creation Gate:** Do not create `vlang-science/vql` on GitHub until ADRs, maintenance
   model (`MAINTAINERS.md`), governance tooling (`dangerfile.js`, `audit_public_docs.vsh`,
   `bin/test`, CI workflows), and independent Stage 3 Gate 2 review pass.
2. **Independent SemVer Releases:** `vql` uses independent semantic versioning (`0.1.0`) without
   lockstep coupling to `vsl`/`vtl`.
3. **Branch & PR Hygiene:** All PRs require a linked issue (`Closes`/`Fixes`/`Resolves` or
   `Refs`/`Part of #n`), `missing_public_docs=0`, `v fmt -verify`, `v check-md -hide-warnings`,
   and sequential single-package CI tests on standard `ubuntu-latest` runners.
