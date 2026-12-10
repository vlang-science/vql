module main

import math
import vql.algo
import vql.core
import vql.sim

fn main() {
	// 1. QFT -> IQFT roundtrip on 3-qubit basis state |5> (101)
	mut prep := core.new_circuit(3, 0) or { panic(err) }
	prep.x(0) or { panic(err) }
	prep.x(2) or { panic(err) }
	roundtrip := prep.compose(algo.qft(3, true) or { panic(err) }) or { panic(err) }.compose(algo.iqft(3,
		true) or { panic(err) }) or { panic(err) }
	sv_rt := sim.simulate_statevector(roundtrip, sim.SimulationConfig{}) or { panic(err) }
	println('QFT+IQFT |5> recovery prob: ${sv_rt.probability_of(5) or { panic(err) }:.10f}')

	// 2. Quantum Phase Estimation of phase 3/8 (3 counting qubits)
	qpe := algo.qpe_circuit(3, 3.0 / 8.0) or { panic(err) }
	mut sv_qpe := sim.new_statevector(qpe.num_qubits, sim.SimulationConfig{
		use_seed: true
		seed:     7
	}) or { panic(err) }
	bits := sv_qpe.apply_circuit(qpe) or { panic(err) }
	mut est := 0
	for q, b in bits {
		est |= (b << q)
	}
	println('QPE target phase=0.375, estimated=${f64(est) / math.pow(2.0, f64(bits.len))} (bits=${bits})')
}
