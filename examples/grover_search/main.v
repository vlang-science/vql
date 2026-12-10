module main

import vql.algo
import vql.sim

fn main() {
	marked := i64(11)
	circ := algo.grover_search(4, marked, 3) or { panic(err) }
	mut sv := sim.simulate_statevector(circ, sim.SimulationConfig{
		use_seed: true
		seed:     99
	}) or { panic(err) }
	p_marked := sv.probability_of(marked) or { panic(err) }
	println('Grover 4-qubit search marked=${marked} success probability: ${p_marked:.6f}')
	counts := sv.sample(500) or { panic(err) }
	println('Top samples (500 shots): ${counts}')
}
