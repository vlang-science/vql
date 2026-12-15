# Changelog

All notable changes to `vlang-science/vql` will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added
- Organization standards parity: `CONTRIBUTING.md`, `CHANGELOG.md`, `CITATION.cff`,
  `CODE_OF_CONDUCT.md`, `Makefile`, `lychee.toml`, linter configs, Dependabot, zizmor,
  MegaLinter workflow, and `changes` + `CI Gate` aggregator in `ci.yml`.
- QEC circuit noise channels, OpenQASM 3.0 control flow, and gated `-d vql_vsl` adapter bridge.
- Dense-blossom minimum-weight perfect matching `MwpmDecoder` for `DetectorErrorModel`s,
  validated on rotated surface codes at d = 3, 5, 7.

## [0.3.0] - 2026-12-11

### Added
- Zero-alloc fused `StateVector` kernels and bit-packed `u64` Aaronson-Gottesman
  `StabilizerTableau` (`500+` qubits).
- Stim-compatible `DetectorErrorModel`, 64-shot `NoisyCliffordCircuit` Pauli-frame sampler,
  rotated surface codes, and $O(n\,\alpha(n))$ `UnionFindDecoder`.
- Continuous-time Lindblad master equation RK4 solver (`lindblad_evolve`).
- Reverse-mode $O(1)$-memory `adjoint_gradient` and DAG-aware `transpile_optimize`.

## [0.2.0] - 2026-12-11

### Added
- `vql.core`: Euler ZYZ and 2-qubit $SU(4)$ Cartan KAK decomposition.
- `vql.sim`: Bond-bounded `MatrixProductState` (MPS) simulator and stochastic Kraus trajectories.
- `vql.qis`: Pauli state tomography, Schmidt coefficients, concurrence, and negativity.
- `vql.algo`: Teleportation, QPE, Bernstein-Vazirani, QAOA MaxCut, Shor `N=15`, and H2 VQE.
- `vql.qec`: Shor `[[9,1,3]]`, odd-distance repetition codes, CSS builder, and logical error rate.

## [0.1.0] - 2026-12-10

### Added
- Initial Pure-V foundation (`dependencies: []`) across `vql.core`, `vql.sim`, `vql.qis`,
  `vql.algo`, and `vql.qec` with pre-execution OOM admission controls and NumPy verification.
