module main

import math
import os
import time
import vql.core
import vql.sim

fn build_layered_entangling_circuit(num_qubits int, layers int) !core.Circuit {
	mut c := core.new_circuit(num_qubits, 0)!
	for l in 0 .. layers {
		for q in 0 .. num_qubits {
			angle := 0.37 * f64(q + 1) + 0.19 * f64(l + 1)
			c.ry(q, angle)!
			c.rz(q, angle * 0.5)!
		}
		for q in 0 .. num_qubits - 1 {
			c.cx(q, q + 1)!
		}
	}
	return c
}

fn bench_statevector(num_qubits int, layers int, iters int) !f64 {
	c := build_layered_entangling_circuit(num_qubits, layers)!
	cfg := sim.SimulationConfig{
		use_seed: true
		seed:     42
	}
	// Warmup outside timing loop
	_ = sim.simulate_statevector(c, cfg)!

	sw := time.new_stopwatch()
	mut checksum := 0.0
	for _ in 0 .. iters {
		sv := sim.simulate_statevector(c, cfg)!
		checksum += sv.amplitudes[0].re
	}
	elapsed_ms := f64(sw.elapsed().nanoseconds()) / 1e6
	if math.is_nan(checksum) {
		return error('nan checksum')
	}
	return elapsed_ms / f64(iters)
}

fn bench_stabilizer(num_qubits int, iters int) !f64 {
	mut c := core.new_circuit(num_qubits, num_qubits)!
	c.h(0)!
	for q in 0 .. num_qubits - 1 {
		c.cx(q, q + 1)!
	}
	c.measure_all()!
	cfg := sim.SimulationConfig{
		use_seed: true
		seed:     42
	}
	_, _ = sim.simulate_stabilizer(c, cfg)!

	sw := time.new_stopwatch()
	mut acc := 0
	for _ in 0 .. iters {
		_, bits := sim.simulate_stabilizer(c, cfg)!
		acc += bits[0]
	}
	elapsed_ms := f64(sw.elapsed().nanoseconds()) / 1e6
	if acc < 0 {
		return error('invalid acc')
	}
	return elapsed_ms / f64(iters)
}

fn bench_mps(num_qubits int, max_chi int, iters int) !f64 {
	mut c := core.new_circuit(num_qubits, 0)!
	c.h(0)!
	for q in 0 .. num_qubits - 1 {
		c.cx(q, q + 1)!
	}
	for q in 0 .. num_qubits {
		c.rz(q, 0.25)!
	}
	mcfg := sim.MpsConfig{
		max_bond_dim: max_chi
		sim_cfg:      sim.SimulationConfig{
			use_seed: true
			seed:     42
		}
	}
	_ = sim.simulate_mps(c, mcfg)!

	sw := time.new_stopwatch()
	mut acc := 0.0
	for _ in 0 .. iters {
		mps := sim.simulate_mps(c, mcfg)!
		acc += mps.expectation_pauli('Z' + 'I'.repeat(num_qubits - 2) + 'Z')!
	}
	elapsed_ms := f64(sw.elapsed().nanoseconds()) / 1e6
	if math.is_nan(acc) {
		return error('nan acc')
	}
	return elapsed_ms / f64(iters)
}

fn main() {
	mode := if os.args.len > 1 { os.args[1] } else { 'all' }
	if mode == 'all' || mode == 'sv' {
		for n in [8, 10, 12, 14] {
			iters := if n <= 10 {
				20
			} else if n == 12 {
				10
			} else {
				5
			}
			ms := bench_statevector(n, 4, iters) or { panic(err) }
			println('{"kind":"statevector","n":${n},"layers":4,"iters":${iters},"mean_ms":${ms:.4f}}')
		}
	}
	if mode == 'all' || mode == 'stab' {
		for n in [100, 200] {
			iters := 5
			ms := bench_stabilizer(n, iters) or { panic(err) }
			println('{"kind":"stabilizer_ghz","n":${n},"iters":${iters},"mean_ms":${ms:.4f}}')
		}
	}
	if mode == 'all' || mode == 'mps' {
		for n in [30, 50] {
			iters := 3
			ms := bench_mps(n, 8, iters) or { panic(err) }
			println('{"kind":"mps_ghz","n":${n},"chi":8,"iters":${iters},"mean_ms":${ms:.4f}}')
		}
	}
}
