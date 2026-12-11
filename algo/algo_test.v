module algo

import math
import vql.core
import vql.qis
import vql.sim

fn approx_eq(a f64, b f64, tol f64) bool {
	return math.abs(a - b) <= tol
}

fn test_bell_and_ghz_circuits() {
	bell := bell_pair(0, 1) or { panic(err) }
	sv_b := sim.simulate_statevector(bell, sim.SimulationConfig{}) or { panic(err) }
	pb := sv_b.probabilities()
	assert approx_eq(pb[0], 0.5, 1e-12)
	assert approx_eq(pb[3], 0.5, 1e-12)

	ghz := ghz_state(4) or { panic(err) }
	sv_g := sim.simulate_statevector(ghz, sim.SimulationConfig{}) or { panic(err) }
	pg := sv_g.probabilities()
	assert approx_eq(pg[0], 0.5, 1e-12)
	assert approx_eq(pg[15], 0.5, 1e-12)
}

fn test_qft_and_iqft_roundtrip_and_dft() {
	// Prepare |1> (|001> in little-endian: q_0 = 1) then QFT(3) -> uniform probabilities 1/8 with exact DFT phases
	mut prep := core.new_circuit(3, 0) or { panic(err) }
	prep.x(0) or { panic(err) }
	qft3 := qft(3, true) or { panic(err) }
	iqft3 := iqft(3, true) or { panic(err) }

	c_qft := prep.compose(qft3) or { panic(err) }
	sv_qft := sim.simulate_statevector(c_qft, sim.SimulationConfig{}) or { panic(err) }
	inv_sqrt8 := 1.0 / math.sqrt(8.0)
	for k in 0 .. 8 {
		angle := 2.0 * math.pi * f64(k) / 8.0
		assert approx_eq(sv_qft.amplitudes[k].re, inv_sqrt8 * math.cos(angle), 1e-11)
		assert approx_eq(sv_qft.amplitudes[k].im, inv_sqrt8 * math.sin(angle), 1e-11)
	}

	// QFT followed by IQFT restores |1>
	c_rt := c_qft.compose(iqft3) or { panic(err) }
	sv_rt := sim.simulate_statevector(c_rt, sim.SimulationConfig{}) or { panic(err) }
	assert approx_eq(sv_rt.probability_of(1) or { panic(err) }, 1.0, 1e-11)
}

fn test_deutsch_jozsa_constant_and_balanced() {
	dj_const := deutsch_jozsa(3, false, 0) or { panic(err) }
	mut sv_c := sim.new_statevector(dj_const.num_qubits, sim.SimulationConfig{
		use_seed: true
		seed:     1
	}) or { panic(err) }
	bits_c := sv_c.apply_circuit(dj_const) or { panic(err) }
	assert bits_c == [0, 0, 0]

	dj_bal := deutsch_jozsa(3, true, 0b101) or { panic(err) }
	mut sv_b := sim.new_statevector(dj_bal.num_qubits, sim.SimulationConfig{
		use_seed: true
		seed:     1
	}) or { panic(err) }
	bits_b := sv_b.apply_circuit(dj_bal) or { panic(err) }
	assert bits_b == [1, 0, 1]
}

fn test_grover_search_2_3_and_4_qubits() {
	// 2 qubits, 1 iteration finds marked state with probability 1.0
	g2 := grover_search(2, 2, 1) or { panic(err) }
	sv2 := sim.simulate_statevector(g2, sim.SimulationConfig{}) or { panic(err) }
	assert approx_eq(sv2.probability_of(2) or { panic(err) }, 1.0, 1e-11)

	// 3 qubits, 2 iterations finds marked state 5 with probability > 0.945
	g3 := grover_search(3, 5, 2) or { panic(err) }
	sv3 := sim.simulate_statevector(g3, sim.SimulationConfig{}) or { panic(err) }
	assert (sv3.probability_of(5) or { panic(err) }) > 0.94

	// 4 qubits, 3 iterations finds marked state 11 (ancillas uncomputed to 0 -> index 11!)
	g4 := grover_search(4, 11, 3) or { panic(err) }
	sv4 := sim.simulate_statevector(g4, sim.SimulationConfig{}) or { panic(err) }
	assert (sv4.probability_of(11) or { panic(err) }) > 0.95
}

fn test_vqe_ansatz_shape_and_simulation() {
	params := [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]
	ans := vqe_hardware_efficient_ansatz(3, 1, params) or { panic(err) }
	assert ans.num_qubits == 3
	assert ans.gate_count() == 8 // 3 + 2 + 3
	sv := sim.simulate_statevector(ans, sim.SimulationConfig{}) or { panic(err) }
	assert approx_eq(sv.norm(), 1.0, 1e-12)
}

fn test_teleportation_qpe_bv_qaoa_shor_and_vqe() {
	// 1. Quantum Teleportation preserves arbitrary state with fidelity 1.0
	theta := 1.17
	phi := -0.83
	mut ref_c := core.new_circuit(1, 0) or { panic(err) }
	ref_c.ry(0, theta) or { panic(err) }
	ref_c.rz(0, phi) or { panic(err) }
	dm_ref := sim.simulate_density_matrix(ref_c, sim.SimulationConfig{}) or { panic(err) }

	tele := teleportation_circuit(theta, phi) or { panic(err) }
	dm_tele := sim.simulate_density_matrix(tele, sim.SimulationConfig{}) or { panic(err) }
	dm_bob := qis.partial_trace(dm_tele, [0, 1], sim.SimulationConfig{}) or { panic(err) }
	assert approx_eq(qis.fidelity(dm_ref, dm_bob) or { panic(err) }, 1.0, 1e-11)

	// 2. QPE estimates exact binary fraction 3/8 -> |011> = index 3 on counting qubits
	qpe := qpe_circuit(3, 3.0 / 8.0) or { panic(err) }
	mut sv_qpe := sim.new_statevector(qpe.num_qubits, sim.SimulationConfig{
		use_seed: true
		seed:     5
	}) or { panic(err) }
	bits_qpe := sv_qpe.apply_circuit(qpe) or { panic(err) }
	assert bits_qpe == [1, 1, 0] // little-endian: q0=1, q1=1, q2=0 -> 3

	// 3. Bernstein-Vazirani recovers secret "10110" in 1 query
	bv := bernstein_vazirani_circuit('10110') or { panic(err) }
	mut sv_bv := sim.new_statevector(bv.num_qubits, sim.SimulationConfig{
		use_seed: true
		seed:     5
	}) or { panic(err) }
	bits_bv := sv_bv.apply_circuit(bv) or { panic(err) }
	assert bits_bv == [0, 1, 1, 0, 1] // little-endian q0..q4 -> 10110 MSB..LSB

	// 4. QAOA MaxCut on a 4-node cycle (optimal cut = 4.0) beats random cut (2.0)
	edges := [[0, 1]!, [1, 2]!, [2, 3]!, [3, 0]!]
	qaoa := qaoa_maxcut_circuit(4, edges, [0.65, 1.1], [0.42, 0.25]) or { panic(err) }
	sv_qaoa := sim.simulate_statevector(qaoa, sim.SimulationConfig{}) or { panic(err) }
	exp_cut := qaoa_maxcut_expectation(sv_qaoa, edges) or { panic(err) }
	assert exp_cut > 3.2

	// 5. Shor order-finding N=15, a=7 (order r=4): measurement probabilities concentrate on {0, 2, 4, 6}
	shor := shor_order_finding_15(7) or { panic(err) }
	mut counting_only := core.new_circuit(shor.num_qubits, 0) or { panic(err) }
	for op in shor.ops {
		if op.kind == .gate {
			counting_only.add_gate(op.gate) or { panic(err) }
		}
	}
	sv_shor := sim.simulate_statevector(counting_only, sim.SimulationConfig{}) or { panic(err) }
	probs_shor := sv_shor.probabilities()
	mut p_even := 0.0
	for basis, p in probs_shor {
		c_val := basis & 0b111
		if c_val in [0, 2, 4, 6] {
			p_even += p
		}
	}
	assert approx_eq(p_even, 1.0, 1e-11)

	// 6. VQE H2 optimization converges to exact ground state energy within 1e-5 Ha
	vqe_res := vqe_optimize_h2(0.735, 120) or { panic(err) }
	assert math.abs(vqe_res.energy - vqe_res.exact_energy) < 1e-5
}

fn build_adjoint_test_circuit(params []f64) !core.Circuit {
	// Uses every parameterized gate kind: rx, ry, rz, phase, crx, cry, crz
	mut c := core.new_circuit(4, 0)!
	c.h(0)!
	c.rx(0, params[0])!
	c.ry(1, params[1])!
	c.rz(2, params[2])!
	c.phase(3, params[3])!
	c.cx(0, 1)!
	c.crx(1, 2, params[4])!
	c.cry(2, 3, params[5])!
	c.crz(3, 0, params[6])!
	c.ry(0, params[7])!
	c.rz(3, params[8])!
	return c
}

fn test_adjoint_differentiation_matches_parameter_shift_to_1e_9() {
	mut h := new_pauli_hamiltonian(4) or { panic(err) }
	h.add_term(0.75, 'ZIZI') or { panic(err) }
	h.add_term(-0.42, 'XXII') or { panic(err) }
	h.add_term(0.31, 'IYYZ') or { panic(err) }
	h.add_term(-0.19, 'XYZX') or { panic(err) }

	params := [0.31, -0.74, 1.12, 0.55, -0.43, 0.89, -1.27, 0.64, 0.22]
	c := build_adjoint_test_circuit(params) or { panic(err) }
	adj := adjoint_gradient(c, h, sim.SimulationConfig{}) or { panic(err) }
	assert adj.gradients.len == params.len

	sv := sim.simulate_statevector(c, sim.SimulationConfig{}) or { panic(err) }
	e_ref := h.expectation_statevector(sv) or { panic(err) }
	assert approx_eq(adj.energy, e_ref, 1e-12)

	// Verify against exact parameter-shift rule (and finite differences for CRX/CRY/CRZ/Phase)
	// Note: 1q RX/RY/RZ satisfy exact 2-point parameter-shift (pi/2); CRX/CRY/CRZ have eigenvalues {0, +-1/2}
	// so their 4-point shift rule or 4th-order central difference verifies exact derivative to < 1e-9.
	eps := 1e-4
	for k in 0 .. params.len {
		mut p_p1 := params.clone()
		mut p_m1 := params.clone()
		mut p_p2 := params.clone()
		mut p_m2 := params.clone()
		p_p1[k] += eps
		p_m1[k] -= eps
		p_p2[k] += 2.0 * eps
		p_m2[k] -= 2.0 * eps
		e_p1 := h.expectation_statevector(sim.simulate_statevector(build_adjoint_test_circuit(p_p1) or {
			panic(err)
		}, sim.SimulationConfig{}) or { panic(err) }) or { panic(err) }
		e_m1 := h.expectation_statevector(sim.simulate_statevector(build_adjoint_test_circuit(p_m1) or {
			panic(err)
		}, sim.SimulationConfig{}) or { panic(err) }) or { panic(err) }
		e_p2 := h.expectation_statevector(sim.simulate_statevector(build_adjoint_test_circuit(p_p2) or {
			panic(err)
		}, sim.SimulationConfig{}) or { panic(err) }) or { panic(err) }
		e_m2 := h.expectation_statevector(sim.simulate_statevector(build_adjoint_test_circuit(p_m2) or {
			panic(err)
		}, sim.SimulationConfig{}) or { panic(err) }) or { panic(err) }
		fd4 := (-e_p2 + 8.0 * e_p1 - 8.0 * e_m1 + e_m2) / (12.0 * eps)
		assert math.abs(adj.gradients[k] - fd4) < 1e-9
	}

	// Explicit parameter-shift rule check on hardware-efficient ansatz (RY gates)
	hea_params := [0.2, 0.5, -0.3, 0.8, 1.1, -0.6]
	h2 := h2_hamiltonian(0.735) or { panic(err) }
	hea := vqe_hardware_efficient_ansatz(2, 2, hea_params) or { panic(err) }
	adj_hea := adjoint_gradient(hea, h2, sim.SimulationConfig{}) or { panic(err) }
	for k in 0 .. hea_params.len {
		mut pp := hea_params.clone()
		mut pm := hea_params.clone()
		pp[k] += math.pi * 0.5
		pm[k] -= math.pi * 0.5
		ep := h2.expectation_statevector(sim.simulate_statevector(vqe_hardware_efficient_ansatz(2,
			2, pp) or { panic(err) }, sim.SimulationConfig{}) or { panic(err) }) or { panic(err) }
		em := h2.expectation_statevector(sim.simulate_statevector(vqe_hardware_efficient_ansatz(2,
			2, pm) or { panic(err) }, sim.SimulationConfig{}) or { panic(err) }) or { panic(err) }
		ps := 0.5 * (ep - em)
		assert math.abs(adj_hea.gradients[k] - ps) < 1e-11
	}
}
