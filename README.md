<div align="center">
  <p>
    <img
        width="188"
        height="188"
        src="assets/vql-logo.svg"
        alt="VQL quantum computing logo"
    >
  </p>
  <h1>VQL — The V Quantum Library</h1>

[Vlang Science](https://github.com/vlang-science) |
[vlang.io](https://vlang.io) |
[Portal](https://vlang-science.github.io/vql/) |
[Project #4](https://github.com/orgs/vlang-science/projects/4) |
[Architecture](./docs/ARCHITECTURE.md) |
[Roadmap](./ROADMAP.md) |
[Examples](./examples/) |
[Benchmarks](./benchmarks/) |
[Releases](https://github.com/vlang-science/vql/releases)

[![VQL CI][cibadge]][ciurl]
[![V Lint][lintbadge]][linturl]
[![Danger PR Policy][dangerbadge]][dangerurl]
[![License: MIT][licensebadge]][licenseurl]
[![Project #4 Roadmap][projbadge]][projurl]

</div>

Pure-V quantum computing library providing canonical circuit construction, Euler/KAK synthesis,
OOM-safe state-vector, density-matrix, Clifford stabilizer, quantum-trajectory, and bounded Matrix
Product State (MPS) simulators, Quantum Information Science (QIS) metrics and tomography,
reference quantum algorithms, and Quantum Error Correction (QEC) codes and decoders.

## Key Design Contracts

- **Zero External Dependencies:** `v.mod` (`v0.4.0`) declares `dependencies: []`. Runs anywhere
  V `0.5.3+` compiles, with zero mandatory Python, C++, or GPU runtime.
- **Canonical Little-Endian Ordering:** Qubit `q_0` is the least-significant bit (bitmask `1 << q`),
  matching Qiskit and Stim conventions across all packages.
- **Pre-Execution OOM Admission Controls:** Checked `i64` and 32-bit slice-element bounds guard
  every `StateVector` (`16 * 2^n` bytes, `n <= 30`), `DensityMatrix` (`16 * 4^n` bytes, `n <= 15`),
  `StabilizerTableau` (`(2n+1)^2` bytes), and `MatrixProductState` (`O(n * chi^2)` bytes)
  allocation, clamped against Linux `/proc/meminfo` `MemAvailable` when `respect_host_mem` is true.

## Packages

- `vql.core` — Qubit registers, standard & parameterized gates, `Circuit` builder, OpenQASM
  2.0/3.0 export/import, Euler ZYZ (`euler_zyz_from_unitary`) & 2-qubit $SU(4)$ Cartan KAK
  decomposition (`kak_decompose_su4`, `kak_to_circuit`), and DAG-aware `transpile_optimize`.
- `vql.sim` — Memory admission controls, zero-alloc fused `StateVector`, `DensityMatrix` (Kraus
  channels), continuous-time **Lindblad master equation RK4** (`lindblad_evolve`), bit-packed
  `u64` Aaronson-Gottesman `StabilizerTableau` (`500+` qubits), Stim-style **64-shot Pauli-frame**
  batch sampler (`NoisyCliffordCircuit`), bounded `MatrixProductState` (`50+` qubits via Pure-V
  complex Jacobi SVD), and stochastic `simulate_trajectories`.
- `vql.qis` — `fidelity`, `trace_distance`, `purity`, `von_neumann_entropy`, `partial_trace`,
  Pauli expectation values, Pauli state tomography (`reconstruct_density_matrix_from_pauli`),
  `schmidt_coefficients`, `entanglement_entropy`, `concurrence`, and `negativity`.
- `vql.algo` — `bell_pair`, `ghz_state`, `qft`, `iqft`, `deutsch_jozsa`, `grover_search`,
  `vqe_hardware_efficient_ansatz`, `teleportation_circuit`, `qpe_circuit`,
  `bernstein_vazirani_circuit`, `qaoa_maxcut_circuit`, `shor_order_finding_15`,
  `vqe_optimize_h2`, `PauliHamiltonian`, and $O(1)$-memory reverse-mode **`adjoint_gradient`**.
- `vql.qec` — Symplectic `PauliString`, `bit_flip_3`, `phase_flip_3`, `steane_7_1_3`,
  `surface_distance_3`, `rotated_surface_code(d)`, `shor_9_1_3`, `repetition_bit_flip_code`,
  `css_code_from_checks`, Stim-compatible **`DetectorErrorModel` (DEM)**, $O(n\,\alpha(n))$
  **`UnionFindDecoder`**, dense-blossom **`MwpmDecoder`** (minimum-weight perfect matching with
  boundary handling, validated at d = 3, 5, 7), and `logical_error_rate` Monte Carlo estimation.

<div align="center">
  <p>
    <img
        width="260"
        src="assets/schrodingers-veasel.svg"
        alt="Schrödinger's Veasel — V mascot peeking out of an open quantum superposition box"
    >
  </p>
  <p>
    <em>
      <strong>Schrödinger's Veasel</strong> — simultaneously in <code>|0⟩</code> and
      <code>|1⟩</code> until <code>vql.sim</code> measures the register.
      Built on V's official mascot
      (<a href="https://github.com/vlang/v-mascot/blob/add-mascot/veasel.svg">vlang/v-mascot</a>,
      CC BY-NC 4.0).
    </em>
  </p>
</div>

## Quick Example

```v
import vql.algo
import vql.sim

fn main() {
	circ := algo.bell_pair(0, 1)!
	sv := sim.simulate_statevector(circ, sim.SimulationConfig{})!
	probs := sv.probabilities()
	println(probs) // [0.5, 0.0, 0.0, 0.5]
}
```

## Examples, Benchmarks, and Verification

- **Portal & API Docs:** [`vlang-science.github.io/vql/`](https://vlang-science.github.io/vql/)
- **Roadmap Board:** [GitHub Project #4 (VQL Quantum Computing & QEC)](https://github.com/orgs/vlang-science/projects/4)
- **12 Runnable Examples:** see [`examples/README.md`](examples/README.md).
- **Reproducible Benchmarks (single-core Ryzen 9 5900X, `-prod -O3 -march=native`):**
  - **StateVector (4L `RY+RZ+CX`):** `n=8` in **`0.007 ms`** (**53.38x faster than NumPy 2.5.5**);
    `n=12` in **`0.080 ms`** (**32.69x vs NumPy**, **1.05x faster than C11**); `n=14` in
    **`0.334 ms`** (**33.60x vs NumPy**, **1.21x faster than C11**, **52.9x faster than v0.2.0**);
    `n=16` in **`1.496 ms`** (**31.98x vs NumPy**, **1.30x faster than C11**).
  - **StabilizerTableau GHZ (`n=200`):** **`0.329 ms`** (**59.0x faster than v0.2.0**).
  - **Pauli-Frame Surface QEC (`10,000` shots):** `d=5` (`49` qubits) at **`3.64B` shot-gates/s**;
    `d=7` (`97` qubits) at **`3.51B` shot-gates/s**.
  - **Adjoint Diff vs Parameter-Shift (`n=8`, 40 params):** **`0.054 ms`** vs `2.623 ms`
    (**48.56x**); `n=12` (60 params): **`0.609 ms`** vs `22.357 ms` (**36.74x**).
  - Full methodology & raw results: [`benchmarks/RESULTS.md`](benchmarks/RESULTS.md).

```bash
./bin/test
v run tools/audit_public_docs.vsh --summary
node --test .github/danger/dangerfile.test.mjs
python3 tools/verify_numpy.py
v run benchmarks/run_benchmarks.vsh
```

## Community Acknowledgements & Prior Art

We gratefully acknowledge prior open-source quantum computing work in the V ecosystem, notably
[`rroblf01/vqubit`](https://github.com/rroblf01/vqubit) (MIT License) and
[`rroblf01/vcraft`](https://github.com/rroblf01/vcraft) (MIT License), which pioneered
Cirq-compatible quantum simulation, Clifford tableau execution, and KAK decomposition tooling in
V+Python workflows. `rroblf01/vqubit` and `rroblf01/vcraft` remain independent external projects
under their own MIT copyrights and licenses; `vql` (`vlang-science/vql`) is a separate,
ground-up **Pure-V (`dependencies: []`)** library designed for native V applications, pre-execution
OOM admission controls, tensor-network/trajectory/QEC simulation, and Vlang Science ecosystem
governance.

## License

MIT — see [`LICENSE`](LICENSE).

[cibadge]: https://github.com/vlang-science/vql/actions/workflows/ci.yml/badge.svg
[ciurl]: https://github.com/vlang-science/vql/actions/workflows/ci.yml
[lintbadge]: https://github.com/vlang-science/vql/actions/workflows/v-lint.yml/badge.svg
[linturl]: https://github.com/vlang-science/vql/actions/workflows/v-lint.yml
[dangerbadge]: https://github.com/vlang-science/vql/actions/workflows/danger.yml/badge.svg
[dangerurl]: https://github.com/vlang-science/vql/actions/workflows/danger.yml
[licensebadge]: https://img.shields.io/badge/License-MIT-blue.svg
[licenseurl]: LICENSE
[projbadge]: https://img.shields.io/badge/Project-%234%20VQL%20Roadmap-6f42c1
[projurl]: https://github.com/orgs/vlang-science/projects/4
