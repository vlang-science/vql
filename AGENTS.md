# AGENTS.md — Maintainer & AI Agent Guide for `vlang-science/vql`

This file is the canonical operational contract for human maintainers and AI coding agents working
on `vlang-science/vql`. Read it together with [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md),
[`ROADMAP.md`](ROADMAP.md), and [`MAINTAINERS.md`](MAINTAINERS.md) before modifying code.

---

## 1. Purpose and Ecosystem Boundary

`vql` (`v.mod`: `name: 'vql'`, `version: '0.1.0'`, `dependencies: []`) is the **Pure-V Quantum
Computing library** in the Vlang Science stack (`ADR-001`, `ADR-003`).

- `vql` MUST declare `dependencies: []` in `v.mod`. Core packages (`core`, `sim`, `qis`, `algo`,
  `qec`) rely solely on the V standard library (`math`, `math.complex`, `rand`, `crypto.rand`,
  `os`, `strings`).
- `vql` MUST NEVER be imported by `vpqc`, `vsl`, or `vtl`.
- `vql` releases independently of the `vsl`/`vtl` lockstep cycle (`ADR-005`).

---

## 2. Repository and Module Map

| Path | Responsibility | Notes |
|---|---|---|
| `core/` | Qubit registers, canonical gate definitions & unitary matrices, `Circuit` builder, OpenQASM 2.0/3.0 export & import | Zero simulation state |
| `sim/` | Pre-execution memory admission control (`memory.v`), `StateVector`, `DensityMatrix` + Kraus noise channels, Aaronson-Gottesman `StabilizerTableau` | Strict OOM guards mandatory |
| `qis/` | Quantum Information Science metrics (`fidelity`, `trace_distance`, `purity`, `von_neumann_entropy`, `partial_trace`, `expectation_pauli`) | Operates on `StateVector` / `DensityMatrix` |
| `algo/` | Reference quantum algorithms (`bell_pair`, `ghz_state`, `qft`, `iqft`, `deutsch_jozsa`, `grover_search`, `vqe_hardware_efficient_ansatz`) | Returns `core.Circuit` |
| `qec/` | Symplectic `PauliString`, QEC stabilizer codes (`bit_flip_3`, `phase_flip_3`, `steane_7_1_3`, `surface_distance_3`), syndrome extraction & decoder | Verified on single-qubit X/Y/Z errors |
| `bin/`, `tools/`, `.github/` | Sequential package runner (`bin/test`), `tools/audit_public_docs.py`, `tools/verify_numpy.py`, Danger.js, CI workflows | |
| `docs/` | Architecture guide and ADRs (`ADR-001`, `ADR-003`, `ADR-005`) | |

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

- Every `StateVector` (`16 * 2^n` bytes) and `DensityMatrix` (`16 * 4^n` bytes) allocation MUST
  call checked `i64` estimators in `vql/sim/memory.v` before allocating buffers.
- Reject `n < 0 || n > 60` (state-vector) and `n < 0 || n > 30` (density-matrix) before shifting.
- When `SimulationConfig.respect_host_mem` is `true`, clamp budgets against Linux `/proc/meminfo`
  `MemAvailable`.
- Unit tests MUST stay bounded (`n <= 12` for exponential simulators; `n >= 100` allowed only for
  $O(n^2)$ Clifford stabilizer tests).

---

## 5. Verification Commands (Workstation Safe)

Run all V commands from `/home/ulisesjcf/.vmodules`, one package at a time, after confirming zero
competing `v` processes (`pgrep -a -x v || true`), wrapped in `systemd-run`:

```bash
./vql/bin/test
python3 vql/tools/audit_public_docs.py --root vql --summary
node --test vql/.github/danger/dangerfile.test.mjs
python3 vql/tools/verify_numpy.py
```
