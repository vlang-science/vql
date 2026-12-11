module main

import math
import math.complex
import vql.core
import vql.sim

fn main() {
	gamma1 := 0.5
	gamma_phi := 0.7
	total_t := 1.0
	h_zero := []complex.Complex{len: 4, init: complex.complex(0.0, 0.0)}

	// 1. T1 amplitude damping from |1>
	mut dm1 := sim.new_density_matrix(1, sim.SimulationConfig{}) or { panic(err) }
	dm1.apply_gate(core.gate_x(0) or { panic(err) }) or { panic(err) }
	j1 := sim.lindblad_damping_op(1, 0, gamma1) or { panic(err) }
	out1 := sim.lindblad_evolve(dm1, h_zero, [j1], total_t, 200, sim.SimulationConfig{}) or {
		panic(err)
	}
	p1 := out1.probabilities()[1]
	println('Lindblad T1 |1> population at t=${total_t}: sim=${p1:.8f} | exact=${math.exp(-gamma1 * total_t):.8f}')

	// 2. T2 pure dephasing from |+>
	mut dmp := sim.new_density_matrix(1, sim.SimulationConfig{}) or { panic(err) }
	dmp.apply_gate(core.gate_h(0) or { panic(err) }) or { panic(err) }
	j2 := sim.lindblad_dephasing_op(1, 0, gamma_phi) or { panic(err) }
	out2 := sim.lindblad_evolve(dmp, h_zero, [j2], total_t, 200, sim.SimulationConfig{}) or {
		panic(err)
	}
	coh := out2.get(0, 1).re
	println('Lindblad T2 |+> coherence at t=${total_t}: sim=${coh:.8f} | exact=${0.5 * math.exp(-gamma_phi * total_t):.8f}')
}
