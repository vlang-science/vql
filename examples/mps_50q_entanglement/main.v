module main

import vql.core
import vql.sim

fn main() {
	n := 50
	mut circ := core.new_circuit(n, 0) or { panic(err) }
	circ.h(0) or { panic(err) }
	for q in 0 .. n - 1 {
		circ.cx(q, q + 1) or { panic(err) }
	}
	mut mps := sim.simulate_mps(circ, sim.MpsConfig{
		max_bond_dim: 8
		sim_cfg:      sim.SimulationConfig{
			use_seed: true
			seed:     314
		}
	}) or { panic(err) }

	mut z0z49 := 'Z'
	for _ in 1 .. n - 1 {
		z0z49 += 'I'
	}
	z0z49 += 'Z'
	corr := mps.expectation_pauli(z0z49) or { panic(err) }
	counts := mps.sample(100) or { panic(err) }
	println('50-qubit GHZ MPS simulation: mid-bond dim=${mps.bond_dims[25]}, <Z_0 Z_49>=${corr:.6f}')
	println('50-qubit MPS sample outcomes (100 shots): ${counts}')
}
