# AGENTS.md — Maintainer & AI Agent Guide for `vlang-science/vql`

This file is the canonical operational contract for human maintainers and AI coding agents working
on `vlang-science/vql`. Read it together with [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md),
[`ROADMAP.md`](ROADMAP.md), and [`MAINTAINERS.md`](MAINTAINERS.md) before modifying code.

---

## 1. Purpose and Ecosystem Boundary

`vql` (`v.mod`: `name: 'vql'`, `version: '0.2.0'`, `dependencies: []`) is the **Pure-V Quantum
Computing library** in the Vlang Science stack (`ADR-001`, `ADR-003`).

- `vql` MUST declare `dependencies: []` in `v.mod`. Core packages (`core`, `sim`, `qis`, `algo`,
  `qec`) rely solely on the V standard library (`math`, `math.complex`, `rand`, `crypto.rand`,
  `os`, `strings`, `time`).
- `vql` MUST NEVER be imported by `vpqc`, `vsl`, or `vtl`.
- `vql` releases independently of the `vsl`/`vtl` lockstep cycle (`ADR-005`).

---

## 2. Repository and Module Map

| Path | Responsibility | Notes |
|---|---|---|
| `core/` | Registers, gates, `Circuit`, OpenQASM 2.0/3.0, Euler ZYZ & KAK `SU(4)` decomposition | Zero simulation state |
| `sim/` | Memory admission (`memory.v`), `StateVector`, `DensityMatrix`, `StabilizerTableau`, `MatrixProductState`, `trajectories.v` | Strict OOM & 32-bit slice guards |
| `qis/` | `fidelity`, `trace_distance`, `purity`, `von_neumann_entropy`, `partial_trace`, tomography, Schmidt, concurrence, negativity | Operates on `StateVector` / `DensityMatrix` |
| `algo/` | Bell, GHZ, QFT/IQFT, DJ, Grover, VQE (`vqe_optimize_h2`), Teleportation, QPE, BV, QAOA MaxCut, Shor `N=15` | Returns `core.Circuit` / `VqeResult` |
| `qec/` | Symplectic `PauliString`, bit/phase-flip, Steane, Surface-3, Shor `[[9,1,3]]`, CSS builder, decoders, circuit noise channels | Verified across single-qubit & multi-distance codes |
| `adapters/vsl/` | Optional VSL bridge (`-d vql_vsl` paired `_d_`/`_notd_` files) | Zero `vsl` dependency in default builds |
| `examples/` | 9 standalone runnable `main.v` quantum programs + `examples/README.md` | Compiled & executed by `bin/test` |
| `benchmarks/` | Reproducible `-prod` benchmarks (`vql_bench.v`, `run_benchmarks.py`, `benchmarks/README.md`) | Warm-up outside timing loops |
| `assets/` | Brand vector/raster logos (`vql-logo.svg`, `vql-logo.png`) | Used by `README.md` and portal |
| `bin/`, `tools/`, `.github/` | Sequential runner (`bin/test`), `audit_public_docs.py`, `verify_numpy.py`, Danger.js, templates | |
| `docs/` | Architecture guide and ADRs (`ADR-001`, `ADR-003`, `ADR-005`) | Tracked on [Project #4](https://github.com/orgs/vlang-science/projects/4) |

Do **not** introduce new top-level directories or `*/v.mod` submodules without updating this map,
`docs/ARCHITECTURE.md`, and `knownTopLevelDirs` in `.github/danger/danger-core.mjs`.

---

## 3. Canonical Qubit Ordering Convention

All of `vql` uses **little-endian qubit ordering (`q_0` = LSB, bitmask `1 << q`)**:

- Basis index `k` encodes qubit `q` as bit `(k >> q) & 1`.
- For a 2-qubit register `[q_0, q_1]`, index `0b01` (`1`) corresponds to `q_1 = 0, q_0 = 1`
  (written `|q_1 q_0> = |01>` in Qiskit/Stim notation).
- Multi-qubit unitary matrix rows/columns follow `row = sum_{i} b_i * 2^i` where `b_0` is the bit
  of the first target qubit in the gate's qubit list.

---

## 4. Memory Admission Controls & Safety

- Every `StateVector` (`16 * 2^n` bytes, `n <= 30`), `DensityMatrix` (`16 * 4^n` bytes, `n <= 15`),
  `StabilizerTableau` (`(2n+1)^2` bytes), and `MatrixProductState` (`O(n * chi^2)` bytes)
  allocation MUST call checked `i64` & 32-bit slice estimators in `vql/sim/memory.v` beforehand.
- When `SimulationConfig.respect_host_mem` is `true`, clamp budgets against Linux `/proc/meminfo`
  `MemAvailable`.
- Unit tests MUST stay bounded (`n <= 12` for exponential simulators; `n >= 50` allowed only for
  $O(n \chi^2)$ MPS and $O(n^2)$ Clifford stabilizer tests).

---

## 5. Verification Commands (Workstation Safe)

Run all V commands sequentially, one package at a time, after confirming zero competing `v`
processes (`pgrep -a -x v || true`), wrapped in `flock` + `systemd-run`:

```bash
./vql/bin/test
python3 vql/tools/audit_public_docs.py --root vql --summary
node --test vql/.github/danger/dangerfile.test.mjs
python3 vql/tools/verify_numpy.py
python3 vql/benchmarks/run_benchmarks.py
```
