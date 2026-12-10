# VQL Roadmap

> **How to contribute:** pick an open scoped issue or open a new feature request before writing
> code or opening a PR. Every PR must link an issue (`Closes #n`, `Fixes #n`, `Resolves #n`,
> `Refs #n`, or `Part of #n`) outside HTML comments in the PR description. See
> [`AGENTS.md`](AGENTS.md), [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md), and
> [`MAINTAINERS.md`](MAINTAINERS.md).

`vql` (`v.mod`: `name: 'vql'`, `version: '0.1.0'`, `dependencies: []`) is the **Pure-V Quantum
Computing library** in the Vlang Science ecosystem.

---

## v0.1.0 — Foundation Release (Current)

- **`vql/core`:** Qubit registers, canonical little-endian (`q_0` = LSB, `1 << q`) indexing,
  named & parameterized single- and multi-qubit gates (`I, X, Y, Z, H, S, Sdg, T, Tdg, RX, RY,
  RZ, Phase, CX/CNOT, CY, CZ, SWAP, CCX/Toffoli, CRX, CRY, CRZ`), `Circuit` builder, measurement
  instructions, and OpenQASM 2.0/3.0 export + basic import.
- **`vql/sim`:**
  - `memory.v`: checked `i64` pre-execution memory estimation and admission controls (`16 * 2^n`
    state-vector, `16 * 4^n` density-matrix, `(2n+1)*(2n+1)` stabilizer tableau) plus Linux
    `/proc/meminfo` `MemAvailable` clamping.
  - `statevector.v`: exact Pure-V `Complex` state-vector simulation, probabilities, and sampling.
  - `density_matrix.v`: mixed-state simulation with Kraus noise channels (depolarizing, bit-flip,
    phase-flip, amplitude damping) and trace/positivity diagnostics.
  - `stabilizer.v`: Aaronson-Gottesman Clifford tableau simulator ($O(n^2)$ memory/gate time)
    supporting `100+` qubits.
- **`vql/qis`:** Fidelity, trace distance, purity, von Neumann entropy, partial trace, and Pauli
  expectation values.
- **`vql/algo`:** Reference circuits (`bell_pair`, `ghz_state`, `qft`, `iqft`, `deutsch_jozsa`,
  `grover_search`, `vqe_hardware_efficient_ansatz`).
- **`vql/qec`:** Symplectic `PauliString`, `bit_flip_3`, `phase_flip_3`, `steane_7_1_3`,
  `surface_distance_3`, syndrome extraction, and lookup/minimum-weight syndrome decoder.

---

## Planned Future Milestones

- **v0.2.0 — Tensor-Network & MPS Simulator (`sim/`):**
  - Bounded Matrix Product State (MPS) simulator with configurable bond dimension `chi_max` and
    SVD truncation error tracking (`vql/sim`).
- **v0.3.0 — Transpiler & Optimization (`core/`):**
  - Gate cancellation, rotation merging, Clifford + T synthesis helpers, and hardware topology
    routing passes inside `vql/core`.
- **v0.4.0 — Optional Accelerated Backends (`adapters/`):**
  - Opt-in `vsl` / GPU compute adapter subpackage behind explicit build flags, keeping core
    `vql` (`v.mod`) strictly `dependencies: []`.
- **v0.5.0 — Advanced QEC Decoders (`qec/`):**
  - Minimum-Weight Perfect Matching (MWPM) graph matching and Belief Propagation + OSD decoders
    for higher-distance rotated surface and qLDPC codes.
