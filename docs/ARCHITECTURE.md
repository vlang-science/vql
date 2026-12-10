# VQL Architecture Guide

This document defines the module architecture, canonical basis ordering, memory-safety contracts,
and verification strategy of `vlang-science/vql` (`ADR-001`, `ADR-003`, `ADR-005`).

---

## 1. Ecosystem Placement

`vql` sits at the peer numerical/scientific layer alongside `vsl` with `dependencies: []`:

```text
               V Stdlib (math, math.complex, rand, crypto.rand, os)
                                      |
                                      v
                          vlang-science/vql (dependencies: [])
              +----------+----------+----------+----------+
              |          |          |          |          |
            core/       sim/       qis/      algo/      qec/
```

- `vql` never imports `vsl`, `vtl`, or `vpqc`.
- `vpqc`, `vsl`, and `vtl` never import `vql`.

---

## 2. Canonical Qubit & Basis Ordering

`vql` locks **little-endian (`q_0` = LSB, bitmask `1 << q`)** across every package:

- For an `n`-qubit system, computational basis state index `idx in 0 .. (1 << n) - 1` encodes the
  state of qubit `q` in bit `(idx >> q) & 1`.
- Given target qubits `[q_0, q_1, ..., q_{k-1}]`, the local `2^k x 2^k` unitary operator `U`
  indexes basis tuple `(b_0, b_1, ..., b_{k-1})` as `local_idx = sum_{j=0}^{k-1} b_j * (1 << j)`.
- Partial trace `partial_trace(dm, trace_out_qubits)` preserves little-endian ordering among the
  surviving qubits in ascending qubit-index order.

---

## 3. Memory Estimation & OOM Admission Controls (`sim/memory.v`)

Every exponential or quadratic simulator buffer passes through `i64`-checked estimation prior to
allocation:

| Simulator | Element Size | Exact Byte Formula | Hard Index Guard |
|---|---|---|---|
| `StateVector` | 16 B (`Complex{re, im}`) | `16 * (1 << n)` | Reject `n < 0 \|\| n > 60` |
| `DensityMatrix` | 16 B (`Complex{re, im}`) | `16 * (1 << (2 * n))` | Reject `n < 0 \|\| n > 30` |
| `StabilizerTableau` | 1 B (`u8` entry) | `(2*n + 1) * (2*n + 1)` | Reject `n < 0 \|\| n > 32768` |

`SimulationConfig` defaults to `max_memory_bytes = 512 * 1024 * 1024` (512 MiB) and
`respect_host_mem = true`. When `respect_host_mem` is enabled on Linux,
`available_host_memory_bytes()` reads `/proc/meminfo` (`MemAvailable`) and clamps the effective
budget to `min(max_memory_bytes, mem_available)`. Exceeding the effective budget returns an explicit
`!` error without allocating memory.

---

## 4. Package Responsibilities

- `vql.core`: Immutable/builder circuit IR (`Gate`, `Instruction`, `Circuit`), exact gate matrices,
  QASM 2.0/3.0 serialization and basic parser.
- `vql.sim`: `StateVector` (exact $O(2^n)$ gate application + seeded/`crypto.rand` measurement
  sampling), `DensityMatrix` (Kraus channels + trace/positivity invariants), and `StabilizerTableau`
  (Aaronson-Gottesman $O(n^2)$ Clifford simulation with deterministic & random `Z` measurements).
- `vql.qis`: Density-matrix and state-vector metrics (Uhlmann-Jozsa / pure-state fidelity, trace
  distance, purity, von Neumann entropy via Hermitian Jacobi eigendecomposition, partial trace,
  Pauli expectation values).
- `vql.algo`: Parameterized and textbook circuit generators returning `core.Circuit`.
- `vql.qec`: Symplectic `PauliString` algebra, canonical stabilizer codes (`bit_flip_3`,
  `phase_flip_3`, `steane_7_1_3`, `surface_distance_3`), syndrome extraction, and syndrome decoders.
