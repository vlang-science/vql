module sim

import math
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
