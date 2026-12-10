# ADR-003: VQL Architecture, Basis Ordering, and OOM Admission Controls

- **Status:** Accepted
- **Date:** 2026-12-10
- **Scope:** `vlang-science/vql`

## Decision

1. **Canonical Basis Ordering:** Lock little-endian (`q_0` = LSB, bitmask `1 << q`) across `core`,
   `sim`, `qis`, `algo`, `qec`, and documentation.
2. **Zero External Dependencies:** Implement all core simulators (`StateVector`, `DensityMatrix`,
   Aaronson-Gottesman `StabilizerTableau`), QIS linear algebra, and QEC decoders in Pure V.
3. **Mandatory OOM Admission Controls:** Compute exact `i64` byte counts before allocating
   state-vector (`16 * 2^n`, rejecting `n < 0 || n > 60`), density-matrix (`16 * 4^n`, rejecting
   `n < 0 || n > 30`), and stabilizer tableau (`(2n+1)^2`) buffers. Clamp against Linux
   `/proc/meminfo` `MemAvailable` when `respect_host_mem` is enabled and return explicit `!`
   errors on budget exceedance.
