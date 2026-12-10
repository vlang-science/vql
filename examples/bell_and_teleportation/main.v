module main

import vql.algo
import vql.core
import vql.qis
import vql.sim

fn main() {
	// 1. Bell Pair preparation and measurement sampling
	bell := algo.bell_pair(0, 1) or { panic(err) }
	mut sv_bell := sim.simulate_statevector(bell, sim.SimulationConfig{
		use_seed: true
		seed:     42
	}) or { panic(err) }
	println('Bell pair probabilities: ${sv_bell.probabilities()}')
	println('Bell pair 1000-shot samples: ${sv_bell.sample(1000) or { panic(err) }}')

	// 2. Quantum Teleportation of an arbitrary single-qubit state
	theta := 1.05
	phi := -0.72
	mut ref_circ := core.new_circuit(1, 0) or { panic(err) }
	ref_circ.ry(0, theta) or { panic(err) }
	ref_circ.rz(0, phi) or { panic(err) }
	dm_ref := sim.simulate_density_matrix(ref_circ, sim.SimulationConfig{}) or { panic(err) }

	tele := algo.teleportation_circuit(theta, phi) or { panic(err) }
	dm_tele := sim.simulate_density_matrix(tele, sim.SimulationConfig{}) or { panic(err) }
	dm_bob := qis.partial_trace(dm_tele, [0, 1], sim.SimulationConfig{}) or { panic(err) }
	fid := qis.fidelity(dm_ref, dm_bob) or { panic(err) }
	println('Teleportation state fidelity on Bob qubit: ${fid:.10f}')
}
