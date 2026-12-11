module main

import math
import math.complex
import os
import time
import vql.algo
import vql.core
import vql.qec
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

fn bench_pauli_frame(distance int, shots int, iters int) !(f64, f64, int) {
	code := qec.rotated_surface_code(distance)!
	num_data := code.n
	num_anc := code.stabilizers.len
	mut nc := sim.new_noisy_clifford_circuit(num_data + num_anc)!

	mut gate_ops := 0
	for _ in 0 .. distance {
		for q in 0 .. num_data {
			nc.depolarize1(q, 0.001)!
			gate_ops++
		}
		mut round_meas := []int{cap: num_anc}
		for s_idx, stab in code.stabilizers {
			anc := num_data + s_idx
			nc.reset(anc)!
			// Measure stabilizer via Hadamard + CX/CZ + Hadamard
			nc.h(anc)!
			gate_ops++
			for q in 0 .. num_data {
				p := stab.get(q)!
				if p == .x {
					nc.cx(anc, q)!
					nc.depolarize2(anc, q, 0.001)!
					gate_ops += 2
				} else if p == .z {
					nc.cz(anc, q)!
					nc.depolarize2(anc, q, 0.001)!
					gate_ops += 2
				}
			}
			nc.h(anc)!
			gate_ops++
			m := nc.measure(anc, 0.001)!
			round_meas << m
			gate_ops++
		}
		for m in round_meas {
			nc.detector([m])!
		}
	}

	cfg := sim.SimulationConfig{
		use_seed: true
		seed:     42
	}
	_ = nc.sample_detectors(shots, cfg)!

	sw := time.new_stopwatch()
	mut det_sum := u64(0)
	for _ in 0 .. iters {
		res := nc.sample_detectors(shots, cfg)!
		det_sum += res.detector_bits[0]
	}
	elapsed_s := f64(sw.elapsed().nanoseconds()) / 1e9
	if det_sum == u64(999999999999) {
		return error('unreachable')
	}
	mean_ms := (elapsed_s * 1000.0) / f64(iters)
	m_shot_gates_per_sec := (f64(shots) * f64(gate_ops) * f64(iters)) / (elapsed_s * 1e6)
	return mean_ms, m_shot_gates_per_sec, gate_ops
}

fn bench_adjoint_vs_param_shift(num_qubits int, layers int, iters int) !(f64, f64, f64) {
	p_count := num_qubits * (layers + 1)
	mut params := []f64{len: p_count}
	for i in 0 .. p_count {
		params[i] = 0.15 * f64(i + 1)
	}
	h := algo.transverse_ising_hamiltonian(num_qubits, 1.0, 0.5)!
	circ := algo.vqe_hardware_efficient_ansatz(num_qubits, layers, params)!
	cfg := sim.SimulationConfig{}

	// Warmup
	_ = algo.adjoint_gradient(circ, h, cfg)!

	sw_adj := time.new_stopwatch()
	mut g_acc := 0.0
	for _ in 0 .. iters {
		res := algo.adjoint_gradient(circ, h, cfg)!
		g_acc += res.gradients[0]
	}
	adj_ms := (f64(sw_adj.elapsed().nanoseconds()) / 1e6) / f64(iters)

	// Parameter-shift timing (1 full gradient evaluation = 2 * P forward evaluations)
	sw_ps := time.new_stopwatch()
	mut ps_acc := 0.0
	for k in 0 .. p_count {
		mut pp := params.clone()
		mut pm := params.clone()
		pp[k] += math.pi * 0.5
		pm[k] -= math.pi * 0.5
		cp := algo.vqe_hardware_efficient_ansatz(num_qubits, layers, pp)!
		cm := algo.vqe_hardware_efficient_ansatz(num_qubits, layers, pm)!
		ep := h.expectation_statevector(sim.simulate_statevector(cp, cfg)!)!
		em := h.expectation_statevector(sim.simulate_statevector(cm, cfg)!)!
		ps_acc += 0.5 * (ep - em)
	}
	ps_ms := f64(sw_ps.elapsed().nanoseconds()) / 1e6
	if math.is_nan(g_acc + ps_acc) {
		return error('nan')
	}
	return adj_ms, ps_ms, ps_ms / adj_ms
}

fn bench_lindblad(num_qubits int, steps int, iters int) !f64 {
	dim := 1 << num_qubits
	mut dm := sim.new_density_matrix(num_qubits, sim.SimulationConfig{})!
	dm.apply_gate(core.gate_h(0)!)!
	mut h := []complex.Complex{len: dim * dim, init: complex.complex(0.0, 0.0)}
	h0 := sim.build_single_qubit_operator(num_qubits, 0, [
		complex.complex(0.5, 0.0),
		complex.complex(0.2, 0.0),
		complex.complex(0.2, 0.0),
		complex.complex(-0.5, 0.0),
	])!
	for i in 0 .. h.len {
		h[i] = h0[i]
	}
	mut jumps := []sim.LindbladJumpOp{}
	for q in 0 .. num_qubits {
		jumps << sim.lindblad_damping_op(num_qubits, q, 0.2)!
	}

	_ = sim.lindblad_evolve(dm, h, jumps, 0.5, steps, sim.SimulationConfig{})!
	sw := time.new_stopwatch()
	mut tr_acc := 0.0
	for _ in 0 .. iters {
		out := sim.lindblad_evolve(dm, h, jumps, 0.5, steps, sim.SimulationConfig{})!
		tr_acc += out.trace().re
	}
	if math.is_nan(tr_acc) {
		return error('nan')
	}
	return (f64(sw.elapsed().nanoseconds()) / 1e6) / f64(iters)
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
		sv_cases := [
			[8, 30],
			[12, 15],
			[14, 8],
			[16, 4],
		]
		for pair in sv_cases {
			n := pair[0]
			iters := pair[1]
			ms := bench_statevector(n, 4, iters) or { panic(err) }
			println('{"kind":"statevector","n":${n},"layers":4,"iters":${iters},"mean_ms":${ms:.4f}}')
		}
	}
	if mode == 'all' || mode == 'stab' {
		for pair in [[100, 10], [200, 10], [500, 3]] {
			n := pair[0]
			iters := pair[1]
			ms := bench_stabilizer(n, iters) or { panic(err) }
			println('{"kind":"stabilizer_ghz","n":${n},"iters":${iters},"mean_ms":${ms:.4f}}')
		}
	}
	if mode == 'all' || mode == 'pf' {
		for d in [5, 7] {
			shots := 10000
			iters := 10
			ms, m_sg_s, ops := bench_pauli_frame(d, shots, iters) or { panic(err) }
			println('{"kind":"pauli_frame","d":${d},"shots":${shots},"ops":${ops},"iters":${iters},"mean_ms":${ms:.4f},"m_shot_gates_per_sec":${m_sg_s:.2f}}')
		}
	}
	if mode == 'all' || mode == 'adjoint' {
		for pair in [[8, 10], [10, 5], [12, 3]] {
			n := pair[0]
			iters := pair[1]
			adj_ms, ps_ms, speedup := bench_adjoint_vs_param_shift(n, 4, iters) or { panic(err) }
			println('{"kind":"adjoint","n":${n},"layers":4,"iters":${iters},"adjoint_ms":${adj_ms:.4f},"param_shift_ms":${ps_ms:.4f},"speedup":${speedup:.2f}}')
		}
	}
	if mode == 'all' || mode == 'lindblad' {
		for pair in [[2, 20, 10], [4, 20, 3]] {
			n := pair[0]
			steps := pair[1]
			iters := pair[2]
			ms := bench_lindblad(n, steps, iters) or { panic(err) }
			println('{"kind":"lindblad_rk4","n":${n},"steps":${steps},"iters":${iters},"mean_ms":${ms:.4f}}')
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
