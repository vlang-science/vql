module main

import vql.algo
import vql.sim

fn main() {
	n := 100
	mut ghz := algo.ghz_state(n) or { panic(err) }
	ghz.measure_all() or { panic(err) }
	tab, clbits := sim.simulate_stabilizer(ghz, sim.SimulationConfig{
		use_seed: true
		seed:     2026
	}) or { panic(err) }
	mut ones := 0
	for b in clbits {
		ones += b
	}
	println('100-qubit GHZ Stabilizer simulation complete (${tab.num_qubits} qubits)')
	println('Measured all-${clbits[0]} parity across 100 qubits (sum=${ones})')
}
