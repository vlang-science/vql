# VQL Runnable Examples

Each directory contains a standalone Pure-V `main.v` program demonstrating core `vql` workflows.

## Running an Example

From the parent `~/.vmodules` directory (or via `bin/test` which compiles all examples):

```bash
VJOBS=1 v -no-parallel -cc gcc run ./vql/examples/bell_and_teleportation/main.v
```

| Example | Demonstrated Capabilities |
|---|---|
| `bell_and_teleportation/` | Bell pair sampling, deferred quantum teleportation, partial trace, fidelity |
| `qft_and_qpe/` | QFT/IQFT roundtrip and Quantum Phase Estimation |
| `grover_search/` | 4-qubit Grover amplitude amplification with clean ancilla uncomputation |
| `vqe_h2_ground_state/` | Parameter-shift VQE optimization for $H_2$ (STO-3G) ground-state energy |
| `qaoa_maxcut/` | 2-layer QAOA MaxCut expectation and bitstring sampling on a 4-node cycle |
| `stabilizer_100q_ghz/` | 100-qubit GHZ Clifford stabilizer tableau simulation |
| `mps_50q_entanglement/` | 50-qubit GHZ Matrix Product State simulation, Pauli expectation, and sampling |
| `qec_steane_surface_recovery/` | Steane `[[7,1,3]]` and rotated `[[9,1,3]]` surface code decoding + logical error rate |
| `noise_trajectories_vs_density/` | Monte Carlo quantum trajectories converging to Kraus density-matrix probabilities |
| `adjoint_vqe_gradients/` | DAG circuit transpiler, `PauliHamiltonian`, and $O(1)$-memory reverse-mode Adjoint Differentiation |
| `qec_pauli_frame_union_find/` | 64-shot bit-packed Pauli-frame sampler, DEM, and $O(n \alpha(n))$ Union-Find decoding (`d=3,5,7`) |
| `lindblad_t1_t2_decoherence/` | Continuous-time Lindblad RK4 master equation solver for T1 relaxation & T2 dephasing |
