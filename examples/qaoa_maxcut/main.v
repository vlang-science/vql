module main

import vql.algo
import vql.sim

fn main() {
	edges := [[0, 1]!, [1, 2]!, [2, 3]!, [3, 0]!]
	circ := algo.qaoa_maxcut_circuit(4, edges, [1.0, 1.0], [0.5, 0.5]) or { panic(err) }
	mut sv := sim.simulate_statevector(circ, sim.SimulationConfig{
		use_seed: true
		seed:     12
	}) or { panic(err) }
	exp_cut := algo.qaoa_maxcut_expectation(sv, edges) or { panic(err) }
	println('QAOA p=2 MaxCut on 4-cycle expected cut: ${exp_cut:.6f} / 4.000000')
	println('Sampled bitstrings (200 shots): ${sv.sample(200) or { panic(err) }}')
}
