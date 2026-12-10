# VQL — The V Quantum Library

Pure-V quantum computing library providing canonical circuit construction, OOM-safe state-vector,
density-matrix, and Clifford stabilizer simulators, Quantum Information Science (QIS) metrics,
reference quantum algorithms, and Quantum Error Correction (QEC) codes and decoders.

## Key Design Contracts

- **Zero External Dependencies:** `v.mod` declares `dependencies: []`. Runs anywhere V `0.5.3+`
  compiles, with no mandatory Python, C++, or GPU runtime.
- **Canonical Little-Endian Ordering:** Qubit `q_0` is the least-significant bit (bitmask `1 << q`),
  matching Qiskit and Stim conventions across all packages.
- **Pre-Execution OOM Admission Controls:** Checked `i64` memory estimation guards every
  `StateVector` (`16 * 2^n` bytes, `n <= 60`), `DensityMatrix` (`16 * 4^n` bytes, `n <= 30`), and
  `StabilizerTableau` (`(2n+1)^2` bytes) allocation, clamped against Linux `/proc/meminfo`
  `MemAvailable` when `respect_host_mem` is enabled.

## Packages

- `vql.core` — Qubit registers, standard & parameterized gates, `Circuit` builder,
  OpenQASM 2.0/3.0 export and basic import.
- `vql.sim` — Memory admission controls, `StateVector`, `DensityMatrix` (with depolarizing,
  bit-flip, phase-flip, and amplitude-damping Kraus channels), and $O(n^2)$ Aaronson-Gottesman
  `StabilizerTableau` supporting 100+ qubit Clifford circuits.
- `vql.qis` — `fidelity`, `trace_distance`, `purity`, `von_neumann_entropy`, `partial_trace`, and
  Pauli expectation values.
- `vql.algo` — `bell_pair`, `ghz_state`, `qft`, `iqft`, `deutsch_jozsa`, `grover_search`, and
  `vqe_hardware_efficient_ansatz`.
- `vql.qec` — Symplectic `PauliString`, `bit_flip_3`, `phase_flip_3`, `steane_7_1_3`,
  `surface_distance_3`, syndrome extraction, and lookup/minimum-weight syndrome decoding.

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

## Verification

```bash
./bin/test
python3 tools/audit_public_docs.py --summary
node --test .github/danger/dangerfile.test.mjs
python3 tools/verify_numpy.py
```

## License

MIT — see [`LICENSE`](LICENSE).
