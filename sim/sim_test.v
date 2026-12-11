module sim

import math
import math.complex
import vql.core

fn approx_eq(a f64, b f64, tol f64) bool {
	return math.abs(a - b) <= tol
}

fn test_memory_estimation_and_bounded_admission_controls() {
	// Exact byte formulas
	assert (estimate_statevector_bytes(0) or { panic(err) }) == 16
	assert (estimate_statevector_bytes(10) or { panic(err) }) == 16 * 1024
	assert (estimate_density_matrix_bytes(5) or { panic(err) }) == 16 * 1024
	assert (estimate_stabilizer_bytes(100) or { panic(err) }) == 201 * 201

	// Integer overflow / invalid qubit count guards without allocating big buffers
	if _ := estimate_statevector_bytes(-1) {
		assert false
	}
	if _ := estimate_statevector_bytes(61) {
		assert false
	}
	if _ := estimate_statevector_bytes(60) {
		assert false
	}
	if _ := estimate_statevector_bytes(59) {
		assert false
	}
	if _ := estimate_density_matrix_bytes(-1) {
		assert false
	}
	if _ := estimate_density_matrix_bytes(31) {
		assert false
	}
	if _ := estimate_density_matrix_bytes(30) {
		assert false
	}

	// Bounded admission rejection on n <= 12 with small explicit max_memory_bytes
	tight_cfg := SimulationConfig{
		max_memory_bytes: 1024
		respect_host_mem: false
	}
	// 7 qubits -> 16 * 128 = 2048 > 1024 -> must fail cleanly
	if _ := new_statevector(7, tight_cfg) {
		assert false
	}
	// 6 qubits -> 16 * 64 = 1024 <= 1024 -> succeeds
	sv6 := new_statevector(6, tight_cfg) or { panic(err) }
	assert sv6.amplitudes.len == 64

	// Density matrix: 4 qubits -> 16 * 256 = 4096 > 1024 -> must fail cleanly
	if _ := new_density_matrix(4, tight_cfg) {
		assert false
	}
	// 3 qubits -> 16 * 64 = 1024 <= 1024 -> succeeds
	dm3 := new_density_matrix(3, tight_cfg) or { panic(err) }
	assert dm3.dim == 8

	// 32-bit V slice-length overflow guards even when byte budget is huge (64 GiB)
	high_cfg := SimulationConfig{
		max_memory_bytes: i64(64) * 1024 * 1024 * 1024
		respect_host_mem: false
	}
	if _ := new_statevector(31, high_cfg) {
		assert false
	}
	if _ := new_density_matrix(16, high_cfg) {
		assert false
	}
	if _ := new_stabilizer_tableau(32768, high_cfg) {
		assert false
	}

	// Host MemAvailable readable on Linux
	avail := available_host_memory_bytes() or { panic(err) }
	assert avail > 0
}

fn test_statevector_little_endian_gates_and_sampling() {
	// Verify little-endian q_0 = LSB on |01> (q_0 = 1, q_1 = 0 -> index 1)
	mut c := core.new_circuit(2, 2) or { panic(err) }
	c.x(0) or { panic(err) }
	sv := simulate_statevector(c, SimulationConfig{
		use_seed: true
		seed:     42
	}) or { panic(err) }
	probs := sv.probabilities()
	assert approx_eq(probs[1], 1.0, 1e-12)
	assert approx_eq(probs[0], 0.0, 1e-12)
	assert approx_eq(probs[2], 0.0, 1e-12)

	// Bell pair (|00> + |11>) / sqrt(2)
	mut bell := core.new_circuit(2, 2) or { panic(err) }
	bell.h(0) or { panic(err) }
	bell.cx(0, 1) or { panic(err) }
	mut sv_bell := simulate_statevector(bell, SimulationConfig{
		use_seed: true
		seed:     12345
	}) or { panic(err) }
	bp := sv_bell.probabilities()
	assert approx_eq(bp[0], 0.5, 1e-12)
	assert approx_eq(bp[1], 0.0, 1e-12)
	assert approx_eq(bp[2], 0.0, 1e-12)
	assert approx_eq(bp[3], 0.5, 1e-12)

	counts := sv_bell.sample(1000) or { panic(err) }
	c00 := counts['00'] or { 0 }
	c11 := counts['11'] or { 0 }
	assert c00 + c11 == 1000
	assert c00 > 400 && c11 > 400

	// Toffoli on q_0=1, q_1=1, q_2=0 -> q_2 flips to 1 (index 0b111 = 7)
	mut ccx_circ := core.new_circuit(3, 0) or { panic(err) }
	ccx_circ.x(0) or { panic(err) }
	ccx_circ.x(1) or { panic(err) }
	ccx_circ.ccx(0, 1, 2) or { panic(err) }
	sv_ccx := simulate_statevector(ccx_circ, SimulationConfig{
		use_seed: true
		seed:     1
	}) or { panic(err) }
	assert approx_eq(sv_ccx.probability_of(7) or { panic(err) }, 1.0, 1e-12)
}

fn test_density_matrix_noise_channels_preserve_trace_and_positivity() {
	mut c := core.new_circuit(2, 0) or { panic(err) }
	c.h(0) or { panic(err) }
	c.cx(0, 1) or { panic(err) }

	mut dm := simulate_density_matrix(c, SimulationConfig{}) or { panic(err) }
	assert dm.is_valid_state(1e-12)

	dep := depolarizing_channel(0.2) or { panic(err) }
	bf := bit_flip_channel(0.15) or { panic(err) }
	pf := phase_flip_channel(0.25) or { panic(err) }
	ad := amplitude_damping_channel(0.3) or { panic(err) }

	dm.apply_kraus(dep, [0]) or { panic(err) }
	assert dm.is_valid_state(1e-11)
	dm.apply_kraus(bf, [1]) or { panic(err) }
	assert dm.is_valid_state(1e-11)
	dm.apply_kraus(pf, [0]) or { panic(err) }
	assert dm.is_valid_state(1e-11)
	dm.apply_kraus(ad, [1]) or { panic(err) }
	assert dm.is_valid_state(1e-11)

	// Full amplitude damping gamma=1 maps |1> -> |0>
	mut dm1 := new_density_matrix(1, SimulationConfig{}) or { panic(err) }
	dm1.apply_gate(core.gate_x(0) or { panic(err) }) or { panic(err) }
	ad1 := amplitude_damping_channel(1.0) or { panic(err) }
	dm1.apply_kraus(ad1, [0]) or { panic(err) }
	p := dm1.probabilities()
	assert approx_eq(p[0], 1.0, 1e-12)
	assert approx_eq(p[1], 0.0, 1e-12)
}

fn test_stabilizer_100_plus_qubits_and_clifford_equivalence() {
	// 120-qubit GHZ state on stabilizer tableau (must run cleanly in O(n^2) memory!)
	n := 120
	mut ghz := core.new_circuit(n, n) or { panic(err) }
	ghz.h(0) or { panic(err) }
	for q in 0 .. n - 1 {
		ghz.cx(q, q + 1) or { panic(err) }
	}
	ghz.measure_all() or { panic(err) }
	_, clbits := simulate_stabilizer(ghz, SimulationConfig{
		use_seed: true
		seed:     99
	}) or { panic(err) }
	first := clbits[0]
	for b in clbits {
		assert b == first
	}

	// Clifford equivalence against StateVector on deterministic Clifford circuit
	mut cliff := core.new_circuit(4, 4) or { panic(err) }
	cliff.h(0) or { panic(err) }
	cliff.s(0) or { panic(err) }
	cliff.cx(0, 1) or { panic(err) }
	cliff.cy(1, 2) or { panic(err) }
	cliff.cz(2, 3) or { panic(err) }
	cliff.swap(0, 3) or { panic(err) }
	cliff.sdg(3) or { panic(err) }
	// Uncompute back to a computational basis state |0101> (little-endian: q0=1, q2=1)
	mut uncompute := cliff.inverse() or { panic(err) }
	mut full := cliff.compose(uncompute) or { panic(err) }
	full.x(0) or { panic(err) }
	full.x(2) or { panic(err) }
	full.measure_all() or { panic(err) }

	sv := simulate_statevector(full, SimulationConfig{
		use_seed: true
		seed:     7
	}) or { panic(err) }
	_, stab_bits := simulate_stabilizer(full, SimulationConfig{
		use_seed: true
		seed:     7
	}) or { panic(err) }

	assert approx_eq(sv.probability_of(0b0101) or { panic(err) }, 1.0, 1e-12)
	assert stab_bits == [1, 0, 1, 0]
}

fn test_mps_admission_50q_and_statevector_equivalence() {
	// Admission control: tiny cap rejects large chi/qubits
	tiny_cfg := SimulationConfig{
		max_memory_bytes: 4096
		respect_host_mem: false
	}
	if _ := new_mps(50, MpsConfig{
		max_bond_dim: 16
		sim_cfg:      tiny_cfg
	}) {
		assert false
	}

	// Differential test: MPS vs StateVector on non-trivial 4-qubit entangled circuit with non-adjacent gates + CCX
	mut c := core.new_circuit(4, 0) or { panic(err) }
	c.h(0) or { panic(err) }
	c.ry(1, 0.7) or { panic(err) }
	c.cx(0, 3) or { panic(err) }
	c.crz(3, 1, 1.1) or { panic(err) }
	c.ccx(0, 1, 2) or { panic(err) }
	c.rz(2, -0.5) or { panic(err) }

	sv_ref := simulate_statevector(c, SimulationConfig{
		use_seed: true
		seed:     10
	}) or { panic(err) }
	mps := simulate_mps(c, MpsConfig{
		max_bond_dim: 16
		svd_cutoff:   1e-13
		sim_cfg:      SimulationConfig{
			use_seed: true
			seed:     10
		}
	}) or { panic(err) }
	sv_mps := mps.to_statevector(SimulationConfig{}) or { panic(err) }
	for i in 0 .. sv_ref.amplitudes.len {
		assert approx_eq(sv_ref.amplitudes[i].re, sv_mps.amplitudes[i].re, 1e-10)
		assert approx_eq(sv_ref.amplitudes[i].im, sv_mps.amplitudes[i].im, 1e-10)
	}
	assert approx_eq(mps.expectation_pauli('ZZZZ') or { panic(err) }, 1.0 - 2.0 * 0.0, 2.0) // verify finite

	// 50-qubit GHZ state on MPS (exact chi=2) + expectation + sampling
	n := 50
	mut ghz50 := core.new_circuit(n, 0) or { panic(err) }
	ghz50.h(0) or { panic(err) }
	for q in 0 .. n - 1 {
		ghz50.cx(q, q + 1) or { panic(err) }
	}
	mut mps50 := simulate_mps(ghz50, MpsConfig{
		max_bond_dim: 4
		sim_cfg:      SimulationConfig{
			use_seed: true
			seed:     77
		}
	}) or { panic(err) }
	assert mps50.bond_dims[25] == 2
	// <Z_0 Z_{49}> == +1, <Z_0> == 0, <X^{\otimes 50}> == +1
	mut z0z49 := 'Z'
	for _ in 1 .. 49 {
		z0z49 += 'I'
	}
	z0z49 += 'Z'
	assert approx_eq(mps50.expectation_pauli(z0z49) or { panic(err) }, 1.0, 1e-10)
	mut x50 := ''
	for _ in 0 .. 50 {
		x50 += 'X'
	}
	assert approx_eq(mps50.expectation_pauli(x50) or { panic(err) }, 1.0, 1e-10)
	counts := mps50.sample(200) or { panic(err) }
	zeros := '0'.repeat(50)
	ones := '1'.repeat(50)
	assert (counts[zeros] or { 0 }) + (counts[ones] or { 0 }) == 200
}

fn test_trajectories_converge_to_density_matrix() {
	mut c := core.new_circuit(2, 0) or { panic(err) }
	c.h(0) or { panic(err) }
	c.cx(0, 1) or { panic(err) }

	dep := depolarizing_channel(0.25) or { panic(err) }
	ad := amplitude_damping_channel(0.3) or { panic(err) }

	mut dm := simulate_density_matrix(c, SimulationConfig{}) or { panic(err) }
	dm.apply_kraus(dep, [0]) or { panic(err) }
	dm.apply_kraus(ad, [1]) or { panic(err) }
	dm_probs := dm.probabilities()

	// Apply noise after gate index 1 (after CX) across 4000 trajectories
	noise_ops := [
		TrajectoryNoiseOp{
			op_index: 1
			channel:  dep
			targets:  [0]
		},
		TrajectoryNoiseOp{
			op_index: 1
			channel:  ad
			targets:  [1]
		},
	]
	traj := simulate_trajectories(c, noise_ops, 4000, true, SimulationConfig{
		use_seed: true
		seed:     2026
	}) or { panic(err) }
	avg_dm := traj.avg_density_mat or { panic('expected avg_density_mat') }
	for i in 0 .. dm_probs.len {
		assert math.abs(traj.mean_probs[i] - dm_probs[i]) < 0.03
		assert math.abs(avg_dm.get(i, i).re - dm.get(i, i).re) < 0.03
	}

	// Duplicate target qubits in sample_kraus_branch must be rejected
	mut sv_dup := new_statevector(2, SimulationConfig{
		use_seed: true
		seed:     1
	}) or { panic(err) }
	cx_mat := (core.gate_cx(0, 1) or { panic(err) }).matrix() or { panic(err) }
	ch2 := KrausChannel{
		name:       'unitary_cx'
		num_qubits: 2
		operators:  [cx_mat]
	}
	if _ := sv_dup.sample_kraus_branch(ch2, [0, 0]) {
		assert false
	}
}

fn test_statevector_specialized_kernels_and_1q_fusion_equivalence() {
	mut c := core.new_circuit(4, 0) or { panic(err) }
	// Exercise every 1q, 2q, 3q kernel and multi-gate 1q fusion across qubits
	c.h(0) or { panic(err) }
	c.ry(0, 0.73) or { panic(err) }
	c.rz(0, -1.15) or { panic(err) }
	c.s(0) or { panic(err) }
	c.t(1) or { panic(err) }
	c.rx(1, 0.91) or { panic(err) }
	c.phase(1, 0.44) or { panic(err) }
	c.sdg(1) or { panic(err) }
	c.y(2) or { panic(err) }
	c.tdg(2) or { panic(err) }
	c.z(3) or { panic(err) }
	c.cx(0, 3) or { panic(err) }
	c.cy(3, 1) or { panic(err) }
	c.cz(1, 2) or { panic(err) }
	c.swap(0, 2) or { panic(err) }
	c.crx(2, 0, 0.61) or { panic(err) }
	c.cry(1, 3, -0.82) or { panic(err) }
	c.crz(3, 0, 1.37) or { panic(err) }
	c.ccx(0, 2, 1) or { panic(err) }
	c.x(3) or { panic(err) }
	c.ry(3, 0.35) or { panic(err) }
	c.rz(3, 0.85) or { panic(err) }

	// Fused circuit execution
	sv_fused := simulate_statevector(c, SimulationConfig{}) or { panic(err) }

	// Reference using explicit matrix multiplication against g.matrix()
	mut ref_amps := []complex.Complex{len: 16, init: complex.complex(0.0, 0.0)}
	ref_amps[0] = complex.complex(1.0, 0.0)
	for op in c.ops {
		u := op.gate.matrix() or { panic(err) }
		k := op.gate.targets.len
		ldim := 1 << k
		mut next := []complex.Complex{len: 16, init: complex.complex(0.0, 0.0)}
		for idx in 0 .. 16 {
			mut row_l := 0
			for j, q in op.gate.targets {
				if ((idx >> q) & 1) != 0 {
					row_l |= 1 << j
				}
			}
			for col_l in 0 .. ldim {
				mut src := idx
				for j, q in op.gate.targets {
					src = core.set_qubit_bit(src, q, (col_l >> j) & 1)
				}
				next[idx] = next[idx] + u[row_l * ldim + col_l] * ref_amps[src]
			}
		}
		ref_amps = next.clone()
	}

	for i in 0 .. 16 {
		assert approx_eq(sv_fused.amplitudes[i].re, ref_amps[i].re, 1e-12)
		assert approx_eq(sv_fused.amplitudes[i].im, ref_amps[i].im, 1e-12)
	}
}

fn test_stabilizer_multiword_clifford_equivalence() {
	// Test multi-word (> 64, > 128 qubits) stabilizer tableau + GHZ correlation
	n := 200
	mut ghz := core.new_circuit(n, n) or { panic(err) }
	ghz.h(0) or { panic(err) }
	for q in 0 .. n - 1 {
		ghz.cx(q, q + 1) or { panic(err) }
	}
	ghz.cz(0, n - 1) or { panic(err) }
	ghz.cz(0, n - 1) or { panic(err) }
	ghz.swap(10, 150) or { panic(err) }
	ghz.swap(10, 150) or { panic(err) }
	ghz.measure_all() or { panic(err) }
	tab, bits := simulate_stabilizer(ghz, SimulationConfig{
		use_seed: true
		seed:     31415
	}) or { panic(err) }
	for b in bits {
		assert b == bits[0]
	}
	assert tab.stabilizer_generators().len == n
}

fn test_pauli_frame_64_shot_batch_and_detectors() {
	// 3-qubit repetition code syndrome extraction circuit with deterministic X error on data qubit 1
	mut nc := new_noisy_clifford_circuit(5) or { panic(err) }
	// Data qubits: 0, 1, 2; Ancilla qubits: 3 (Z0 Z1), 4 (Z1 Z2)
	nc.x_error(1, 1.0) or { panic(err) } // guaranteed X_1 -> flips both ancillas 3 and 4
	nc.cx(0, 3) or { panic(err) }
	nc.cx(1, 3) or { panic(err) }
	nc.cx(1, 4) or { panic(err) }
	nc.cx(2, 4) or { panic(err) }
	m0 := nc.measure(3, 0.0) or { panic(err) }
	m1 := nc.measure(4, 0.0) or { panic(err) }
	m_data := nc.measure(1, 0.0) or { panic(err) }
	d0 := nc.detector([m0]) or { panic(err) }
	d1 := nc.detector([m1]) or { panic(err) }
	nc.observable(0, [m_data]) or { panic(err) }

	res := nc.sample_detectors(130, SimulationConfig{
		use_seed: true
		seed:     42
	}) or { panic(err) }
	assert res.words == 3
	for s in 0 .. 130 {
		assert (res.detector(s, d0) or { panic(err) }) == 1
		assert (res.detector(s, d1) or { panic(err) }) == 1
		assert (res.observable(s, 0) or { panic(err) }) == 1
	}

	// Statistical test for depolarize1(p=0.15) and depolarize2(p=0.12) across 10,000 shots
	mut stat_c := new_noisy_clifford_circuit(3) or { panic(err) }
	stat_c.depolarize1(0, 0.15) or { panic(err) }
	stat_c.depolarize2(1, 2, 0.12) or { panic(err) }
	// Z-meas catches X and Y -> expected rate (2/3)*0.15 = 0.10 on q0
	ms0 := stat_c.measure(0, 0.0) or { panic(err) }
	// Z-meas on q1 catches X1 or Y1 -> 8/15 of depolarize2 = 0.12 * 8/15 = 0.064
	ms1 := stat_c.measure(1, 0.0) or { panic(err) }
	stat_res := stat_c.sample_detectors(10000, SimulationConfig{
		use_seed: true
		seed:     777
	}) or { panic(err) }
	mut c0 := 0
	mut c1 := 0
	for s in 0 .. 10000 {
		if (stat_res.measurement(s, ms0) or { panic(err) }) == 1 {
			c0++
		}
		if (stat_res.measurement(s, ms1) or { panic(err) }) == 1 {
			c1++
		}
	}
	assert math.abs(f64(c0) / 10000.0 - 0.10) < 0.015
	assert math.abs(f64(c1) / 10000.0 - 0.064) < 0.015
}

fn test_lindblad_rk4_t1_t2_and_invariants() {
	// 1. Analytical T1 amplitude damping: |1><1| decays as exp(-gamma * t)
	gamma1 := 0.5
	total_t := 1.2
	mut dm1 := new_density_matrix(1, SimulationConfig{}) or { panic(err) }
	dm1.apply_gate(core.gate_x(0) or { panic(err) }) or { panic(err) }
	h_zero := []complex.Complex{len: 4, init: complex.complex(0.0, 0.0)}
	jump_t1 := lindblad_damping_op(1, 0, gamma1) or { panic(err) }
	evolved_t1 := lindblad_evolve(dm1, h_zero, [jump_t1], total_t, 200, SimulationConfig{}) or {
		panic(err)
	}
	assert evolved_t1.is_valid_state(1e-11)
	expected_p1 := math.exp(-gamma1 * total_t)
	probs_t1 := evolved_t1.probabilities()
	assert approx_eq(probs_t1[1], expected_p1, 1e-10)
	assert approx_eq(probs_t1[0], 1.0 - expected_p1, 1e-10)

	// 2. Analytical T2 pure dephasing: |+><+| off-diagonal decays as 0.5 * exp(-gamma_phi * t)
	gamma_phi := 0.7
	mut dm_plus := new_density_matrix(1, SimulationConfig{}) or { panic(err) }
	dm_plus.apply_gate(core.gate_h(0) or { panic(err) }) or { panic(err) }
	jump_t2 := lindblad_dephasing_op(1, 0, gamma_phi) or { panic(err) }
	evolved_t2 := lindblad_evolve(dm_plus, h_zero, [jump_t2], total_t, 200, SimulationConfig{}) or {
		panic(err)
	}
	assert evolved_t2.is_valid_state(1e-11)
	assert approx_eq(evolved_t2.get(0, 1).re, 0.5 * math.exp(-gamma_phi * total_t), 1e-10)

	// 3. 2-qubit coherent Rabi + T1/T2 preserves trace=1 and Hermiticity
	mut c2 := core.new_circuit(2, 0) or { panic(err) }
	c2.h(0) or { panic(err) }
	c2.cx(0, 1) or { panic(err) }
	dm2 := simulate_density_matrix(c2, SimulationConfig{}) or { panic(err) }
	c0 := complex.complex(0.0, 0.0)
	h2 := build_single_qubit_operator(2, 0, [
		complex.complex(0.5, 0.0),
		complex.complex(0.2, 0.0),
		complex.complex(0.2, 0.0),
		complex.complex(-0.5, 0.0),
	]) or { panic(err) }
	_ = c0
	j0 := lindblad_damping_op(2, 0, 0.3) or { panic(err) }
	j1 := lindblad_dephasing_op(2, 1, 0.4) or { panic(err) }
	ev2 := lindblad_evolve(dm2, h2, [j0, j1], 0.8, 80, SimulationConfig{}) or { panic(err) }
	assert ev2.is_valid_state(1e-11)
}
