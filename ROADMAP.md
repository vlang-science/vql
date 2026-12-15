# VQL Roadmap

> **How to contribute:** pick an open scoped issue below, or open a new feature request before
> writing code or opening a PR. Every PR must link an issue (`Closes #n`, `Fixes #n`, `Resolves #n`,
> `Refs #n`, or `Part of #n`) outside HTML comments in the PR description. Milestones are tracked
> on [GitHub Project #4 (VQL Quantum Computing & QEC)](https://github.com/orgs/vlang-science/projects/4)
> and published at [`vlang-science.github.io/vql/`](https://vlang-science.github.io/vql/). See
> [`AGENTS.md`](AGENTS.md), [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md), and
> [`MAINTAINERS.md`](MAINTAINERS.md).

`vql` (`v.mod`: `name: 'vql'`, `version: '0.2.0'`, `dependencies: []`) is the **Pure-V Quantum
Computing library** in the Vlang Science ecosystem.

---

## v0.1.0 — Foundation Release

- `vql.core`: Qubit registers, canonical little-endian indexing, 21 single/multi-qubit gates,
  `Circuit` builder, and OpenQASM 2.0/3.0 export & import.
- `vql.sim`: Checked `i64` OOM admission controls, `StateVector`, `DensityMatrix` with Kraus
  noise channels, and $O(n^2)$ Aaronson-Gottesman `StabilizerTableau` (`100+` qubits).
- `vql.qis`: `fidelity`, `trace_distance`, `purity`, `von_neumann_entropy`, `partial_trace`, and
  Pauli expectation values.
- `vql.algo`: `bell_pair`, `ghz_state`, `qft`, `iqft`, `deutsch_jozsa`, `grover_search`, and
  `vqe_hardware_efficient_ansatz`.
- `vql.qec`: Symplectic `PauliString`, `bit_flip_3`, `phase_flip_3`, `steane_7_1_3`,
  `surface_distance_3`, and minimum-weight syndrome decoding.

---

## v0.2.0 — Tensor Networks, Trajectories, Synthesis, Tomography & QEC Parity (Current)

- **`vql.core` (`decompose.v`):** Single-qubit Euler ZYZ decomposition (`euler_zyz_from_unitary`)
  and 2-qubit $SU(4)$ Magic-Bell Cartan KAK decomposition + optimal 3-CNOT circuit synthesis
  (`kak_decompose_su4`, `kak_to_circuit`).
- **`vql.sim` (`mps.v`, `trajectories.v`):** Bond-bounded `MatrixProductState` simulator with
  Pure-V complex Jacobi SVD, pre-execution `check_mps_admission`, 50+ qubit expectation/sampling,
  and stochastic Kraus `simulate_trajectories` Monte Carlo wavefunction simulator.
- **`vql.qis` (`tomography.v`):** Linear-inversion + physical-simplex Pauli state tomography,
  bipartite `schmidt_coefficients`, `entanglement_entropy`, Wootters `concurrence`, and
  `negativity`.
- **`vql.algo` (`advanced.v`):** `teleportation_circuit`, `qpe_circuit`,
  `bernstein_vazirani_circuit`, `qaoa_maxcut_circuit`, `shor_order_finding_15`, and
  `vqe_optimize_h2` ground-state optimizer.
- **`vql.qec` (`shor_and_css.v`):** Shor `[[9,1,3]]`, odd-distance `repetition_bit_flip_code`
  (`d = 3, 5, 7`), general `css_code_from_checks`, and Monte Carlo `logical_error_rate`.
- **`examples/` & `benchmarks/`:** 9 standalone runnable examples and reproducible `-prod`
  benchmarks vs single-threaded NumPy.

---

## Planned Future Milestones

- **v0.3.0 — Transpiler & Circuit Optimization (`core/`):**
  - Gate cancellation, rotation merging, Clifford + T synthesis helpers, and hardware coupling-map
    routing passes inside `vql.core`.
- **v0.4.0 — Optional Accelerated Backends (`adapters/`):**
  - Opt-in `vsl` / GPU compute adapter subpackage behind explicit build flags, keeping core
    `vql` (`v.mod`) strictly `dependencies: []`.
  - `vql.adapters.compute`: backend-neutral compute adapter API (`BackendKind`, capability
    detection, backend selection) with a pure-V CPU backend delegating to `vql.sim` and an opt-in
    VSL compute backend gated behind `-d vql_vsl`. GPU state-vector and batch-sampling kernels are
    tracked in [#4](https://github.com/vlang-science/vql/issues/4).
- **v0.5.0 — Advanced QEC Decoders (`qec/`):**
  - Minimum-Weight Perfect Matching (MWPM) graph matching and Belief Propagation + OSD decoders
    for higher-distance rotated surface and qLDPC codes.
