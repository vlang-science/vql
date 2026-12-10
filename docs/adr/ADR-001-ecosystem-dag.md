# ADR-001: Vlang Science Ecosystem Dependency DAG

- **Status:** Accepted
- **Date:** 2026-12-10
- **Scope:** `vsl`, `vtl`, `vql`, `vpqc`

## Decision

Maintain a strict acyclic dependency DAG rooted in V's standard library:

- `vsl` (`dependencies: []`): Classical numerical methods, BLAS/LAPACK, statistics, classical ML.
- `vtl` (`dependencies: ['vsl@v<version>']`): N-dimensional tensors, autograd, neural networks.
- `vql` (`dependencies: []`): Pure-V quantum circuits, simulators, QIS, algorithms, QEC.
- `vpqc` (`dependencies: []`): Pure-V / stdlib post-quantum cryptography; zero dependency on `vsl`,
  `vtl`, or `vql`.

## Consequences

`vql` builds and passes tests standalone with zero VPM dependencies and zero external C libraries.
Any future `vsl` acceleration adapter for `vql` must live behind explicit build flags or an
isolated adapter subpackage without breaking `vql`'s zero-dependency core.
