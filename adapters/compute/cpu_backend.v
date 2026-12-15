module compute

import vql.core
import vql.sim

// cpu_simulate executes `circ` on the CPU backend by delegating to the pure-V `vql.sim` state vector.
fn cpu_simulate(circ core.Circuit, cfg sim.SimulationConfig) !sim.StateVector {
	return sim.simulate_statevector(circ, cfg)
}

// cpu_sample_shots simulates `circ` on the CPU backend and draws `shots` bitstring samples from the result.
fn cpu_sample_shots(circ core.Circuit, shots int, cfg sim.SimulationConfig) !map[string]int {
	mut sv := sim.simulate_statevector(circ, cfg)!
	return sv.sample(shots)
}
