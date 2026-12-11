module main

import math
import os
import time
import vql.core
import vql.qec
import vql.sim

fn bench_circuit_noise_pauli_frame(distance int, rounds int, shots int, iters int) !(f64, f64) {
	code := qec.rotated_surface_code(distance)!
	noise := qec.CircuitNoiseModel{
		depolarizing_1q:   0.001
		depolarizing_2q:   0.005
		amplitude_damping: 0.002
		phase_damping:     0.002
		reset_flip:        0.001
		meas_flip:         0.002
	}
	nc := qec.build_noisy_syndrome_circuit(code, rounds, noise)!
	cfg := sim.SimulationConfig{
		use_seed: true
		seed:     42
	}
	// Warmup
	_ = nc.sample_detectors(shots, cfg)!

	sw := time.new_stopwatch()
	mut acc := u64(0)
	for _ in 0 .. iters {
		res := nc.sample_detectors(shots, cfg)!
		acc += res.detector_bits[0]
	}
	elapsed_s := f64(sw.elapsed().nanoseconds()) / 1e9
	if acc == u64(999999999999) {
		return error('unreachable')
	}
	mean_ms := (elapsed_s * 1000.0) / f64(iters)
	m_shot_ops_s := (f64(shots) * f64(nc.ops.len) * f64(iters)) / (elapsed_s * 1e6)
	return mean_ms, m_shot_ops_s
}

fn bench_dm_noisy_syndrome(iters int) !f64 {
	bf := qec.bit_flip_3()!
	cfg := sim.SimulationConfig{}
	mut dm := sim.new_density_matrix(3, cfg)!
	dm.apply_gate(core.gate_x(0)!)!
	noise := qec.CircuitNoiseModel{
		depolarizing_1q:   0.01
		depolarizing_2q:   0.02
		amplitude_damping: 0.02
		phase_damping:     0.02
		meas_flip:         0.01
	}
	_, _ = qec.simulate_noisy_syndrome_density_matrix(bf, dm, noise, cfg)!
	sw := time.new_stopwatch()
	mut tr := 0.0
	for _ in 0 .. iters {
		out, _ := qec.simulate_noisy_syndrome_density_matrix(bf, dm, noise, cfg)!
		tr += out.trace().re
	}
	if math.is_nan(tr) {
		return error('nan')
	}
	return (f64(sw.elapsed().nanoseconds()) / 1e6) / f64(iters)
}

fn bench_qasm3_unroll(iters int) !f64 {
	src := '
OPENQASM 3.0;
qubit[8] q;
bit[8] c;
h q[0];
for int i in [0:6] {
  cx q[i], q[i + 1];
}
c = measure q;
'
	_ = core.parse_qasm3_program(src, core.Qasm3Limits{})!.unroll_static(core.Qasm3Limits{})!
	sw := time.new_stopwatch()
	mut ops_acc := 0
	for _ in 0 .. iters {
		prog := core.parse_qasm3_program(src, core.Qasm3Limits{})!
		circ := prog.unroll_static(core.Qasm3Limits{})!
		ops_acc += circ.ops.len
	}
	if ops_acc <= 0 {
		return error('empty circuit')
	}
	return (f64(sw.elapsed().nanoseconds()) / 1e6) / f64(iters)
}

fn main() {
	mode := if os.args.len > 1 { os.args[1] } else { 'all' }
	if mode == 'all' || mode == 'pf' {
		for d in [3, 5, 7] {
			rounds := d
			shots := 10000
			iters := 10
			ms, m_ops := bench_circuit_noise_pauli_frame(d, rounds, shots, iters) or { panic(err) }
			println('{"kind":"qec_circuit_noise_pf","d":${d},"rounds":${rounds},"shots":${shots},"iters":${iters},"mean_ms":${ms:.4f},"m_shot_ops_per_sec":${m_ops:.2f}}')
		}
	}
	if mode == 'all' || mode == 'dm' {
		ms := bench_dm_noisy_syndrome(5) or { panic(err) }
		println('{"kind":"qec_dm_syndrome_bit_flip_3","iters":5,"mean_ms":${ms:.4f}}')
	}
	if mode == 'all' || mode == 'qasm3' {
		ms := bench_qasm3_unroll(200) or { panic(err) }
		println('{"kind":"qasm3_parse_unroll_8q","iters":200,"mean_ms":${ms:.4f}}')
	}
}
