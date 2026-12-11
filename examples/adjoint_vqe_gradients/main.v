module main

import math
import vql.algo
import vql.core
import vql.sim

fn main() {
	// 1. Transpile / optimize a redundant variational ansatz
	mut raw := core.new_circuit(4, 0) or { panic(err) }
	raw.h(0) or { panic(err) }
	raw.h(0) or { panic(err) } // cancels
	raw.ry(0, 0.4) or { panic(err) }
	raw.ry(0, 0.3) or { panic(err) } // merges to RY(0.7)
	raw.rz(1, -0.5) or { panic(err) }
	raw.cx(0, 1) or { panic(err) }
	raw.cx(1, 2) or { panic(err) }
	raw.cx(2, 3) or { panic(err) }
	opt := core.transpile_optimize(raw) or { panic(err) }
	println('Transpiler reduced gates: ${raw.gate_count()} -> ${opt.gate_count()}')

	// 2. Reverse-mode Adjoint Differentiation on 4-qubit Transverse-Field Ising Hamiltonian
	h_ising := algo.transverse_ising_hamiltonian(4, 1.0, 0.5) or { panic(err) }
	params := [0.2, 0.4, -0.3, 0.7, 0.1, -0.5, 0.8, 0.2]
	ansatz := algo.vqe_hardware_efficient_ansatz(4, 1, params) or { panic(err) }
	adj := algo.adjoint_gradient(ansatz, h_ising, sim.SimulationConfig{}) or { panic(err) }
	println('TFIM 4q energy = ${adj.energy:.8f}')

	// Verify gradient[0] against exact parameter-shift rule
	mut pp := params.clone()
	mut pm := params.clone()
	pp[0] += math.pi * 0.5
	pm[0] -= math.pi * 0.5
	ep := h_ising.expectation_statevector(sim.simulate_statevector(algo.vqe_hardware_efficient_ansatz(4,
		1, pp) or { panic(err) }, sim.SimulationConfig{}) or { panic(err) }) or { panic(err) }
	em := h_ising.expectation_statevector(sim.simulate_statevector(algo.vqe_hardware_efficient_ansatz(4,
		1, pm) or { panic(err) }, sim.SimulationConfig{}) or { panic(err) }) or { panic(err) }
	ps0 := 0.5 * (ep - em)
	println('  grad[0] adjoint = ${adj.gradients[0]:.10f} | param-shift = ${ps0:.10f} | diff = ${math.abs(adj.gradients[0] - ps0):.2e}')
}
