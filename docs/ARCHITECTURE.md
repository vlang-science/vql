# VQL Architecture Guide

This document defines the module architecture, canonical basis ordering, memory-safety contracts,
and verification strategy of `vlang-science/vql` (`ADR-001`, `ADR-003`, `ADR-005`).

---

## 1. Ecosystem Placement

`vql` sits at the peer numerical/scientific layer alongside `vsl` with `dependencies: []`:

```text
               V Stdlib (math, math.complex, rand, crypto.rand, os, time)
                                      |
                                      v
                          vlang-science/vql (dependencies: [])
              +----------+----------+----------+----------+
              |          |          |          |          |
            core/       sim/       qis/      algo/      qec/
```

- `vql` never imports `vsl`, `vtl`, or `vpqc`.
- `vpqc`, `vsl`, and `vtl` never import `vql`.
- Prior community efforts such as `rroblf01/vqubit` (MIT) and `rroblf01/vcraft` (MIT) are
  independent Python/C-extension packages and are not dependencies of `vql`.

---

## 2. Canonical Qubit & Basis Ordering

`vql` locks **little-endian (`q_0` = LSB, bitmask `1 << q`)** across every package:

- For an `n`-qubit system, computational basis state index `idx in 0 .. (1 << n) - 1` encodes the
  state of qubit `q` in bit `(idx >> q) & 1`.
- Given target qubits `[q_0, q_1, ..., q_{k-1}]`, the local `2^k x 2^k` unitary operator `U`
  indexes basis tuple `(b_0, b_1, ..., b_{k-1})` as `local_idx = sum_{j=0}^{k-1} b_j * (1 << j)`.
- Partial trace `partial_trace(dm, trace_out_qubits)` and `schmidt_coefficients` preserve
  little-endian ordering among the surviving qubits in ascending qubit-index order.

---

## 3. Memory Estimation & OOM Admission Controls (`sim/memory.v`)

Every exponential, quadratic, or tensor-network simulator buffer passes through `i64`-checked
estimation and 32-bit slice-element bounds prior to allocation:

| Simulator | Element Size | Exact Byte Formula | Slice / Index Guard |
|---|---|---|---|
| `StateVector` | 16 B (`Complex`) | `16 * (1 << n)` | Estimate `n <= 60`; allocate `n <= 30` |
| `DensityMatrix` | 16 B (`Complex`) | `16 * (1 << (2 * n))` | Estimate `n <= 30`; allocate `n <= 15` |
| `StabilizerTableau` | 1 B (`u8`) | `(2*n + 1) * (2*n + 1)` | `(2*n+1)*n <= 2^31 - 1` |
| `MatrixProductState` | 16 B (`Complex`) | `(32*n + 128) * chi^2` | `n <= 100000`, `chi <= 4096`, `4*chi^2 <= 2^31-1` |

`SimulationConfig` defaults to `max_memory_bytes = 512 * 1024 * 1024` (512 MiB) and
`respect_host_mem = true`. When `respect_host_mem` is enabled on Linux,
`available_host_memory_bytes()` reads `/proc/meminfo` (`MemAvailable`) and clamps the effective
budget to `min(max_memory_bytes, mem_available)`. Exceeding the effective budget returns an explicit
`!` error without allocating memory.

---

## 4. Package Responsibilities

- `vql.core`: Circuit IR (`Gate`, `Instruction`, `Circuit`), exact gate matrices, OpenQASM 2.0/3.0
  serialization/parser, Euler ZYZ (`decompose.v`), and 2-qubit $SU(4)$ Cartan KAK synthesis.
- `vql.sim`: `StateVector`, `DensityMatrix` (Kraus channels), `StabilizerTableau`,
  bond-bounded `MatrixProductState` (Pure-V complex Jacobi SVD), and `simulate_trajectories`.
- `vql.qis`: Uhlmann-Jozsa / pure-state fidelity, trace distance, purity, von Neumann entropy,
  partial trace, Pauli expectations, tomography, Schmidt coefficients, concurrence, negativity.
- `vql.algo`: Bell, GHZ, QFT/IQFT, Deutsch-Jozsa, Grover, Teleportation, QPE, Bernstein-Vazirani,
  QAOA MaxCut, Shor order-finding (`N = 15`), and VQE ($H_2$) ground-state optimizer.
- `vql.qec`: Symplectic `PauliString`, `bit_flip_3`, `phase_flip_3`, `steane_7_1_3`,
  `surface_distance_3`, `shor_9_1_3`, odd-distance repetition codes, CSS builder, decoders,
  and circuit-level noise channels.
- `vql.adapters.vsl`: Optional `vsl.la`/`vsl.stats` bridge gated behind `-d vql_vsl`
  (`_d_vql_vsl.v` / `_notd_vql_vsl.v`) so default builds keep `dependencies: []`.
- `vql.adapters.compute`: Backend-neutral compute adapter (`BackendKind`, `BackendInfo`,
  `ComputeAdapter`) with an always-available pure-V CPU backend delegating to `vql.sim` and an
  optional VSL compute backend gated behind `-d vql_vsl` (`_d_vql_vsl.v` / `_notd_vql_vsl.v`).
