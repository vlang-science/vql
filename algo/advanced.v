module algo

import math
import vql.core
import vql.qis
import vql.sim

// VqeResult holds the optimized variational parameters, ground-state energy estimate, and exact reference energy.
pub struct VqeResult {
pub:
	energy       f64
	exact_energy f64
	params       []f64
	iterations   int
}

// teleportation_circuit builds a 3-qubit quantum teleportation circuit that prepares
// `RZ(phi) RY(theta) |0>` on qubit `0`, teleports it via an EPR pair on `(1, 2)`,
// and applies coherent deferred recovery onto qubit `2`.
pub fn teleportation_circuit(theta f64, phi f64) !core.Circuit {
	mut c := core.new_named_circuit('teleportation', 3, 2)!
	// Prepare arbitrary state |psi> on qubit 0
	c.ry(0, theta)!
	c.rz(0, phi)!
	// Shared Bell pair between Alice (q1) and Bob (q2)
	c.h(1)!
	c.cx(1, 2)!
	// Bell-basis projection + deferred classical feedforward
	c.cx(0, 1)!
	c.h(0)!
	c.cx(1, 2)!
	c.cz(0, 2)!
	return c
}

// qpe_circuit builds a Quantum Phase Estimation circuit with `num_counting_qubits` precision qubits (`0..m-1`)
// estimating `phase_turns` (`U |1> = e^{2*pi*i*phase_turns} |1>`) on target qubit `m`.
pub fn qpe_circuit(num_counting_qubits int, phase_turns f64) !core.Circuit {
	if num_counting_qubits <= 0 || num_counting_qubits > 16 {
		return error('vql.algo: qpe_circuit requires num_counting_qubits in [1, 16], got ${num_counting_qubits}')
	}
	target := num_counting_qubits
	mut c := core.new_named_circuit('qpe_${num_counting_qubits}', num_counting_qubits + 1, num_counting_qubits)!
	// Prepare eigenstate |1> on target
	c.x(target)!
	for q in 0 .. num_counting_qubits {
		c.h(q)!
	}
	base_angle := 2.0 * math.pi * phase_turns
	for k in 0 .. num_counting_qubits {
		angle := base_angle * math.pow(2.0, f64(k))
		append_controlled_phase(mut c, k, target, angle)!
	}
	inv_qft := iqft(num_counting_qubits, true)!
	c = c.compose(inv_qft)!
	for q in 0 .. num_counting_qubits {
		c.measure(q, q)!
	}
	return c
}

// bernstein_vazirani_circuit builds an `n+1`-qubit Bernstein-Vazirani circuit recovering `secret` (`MSB..LSB`, `q_{n-1}..q_0`) in 1 query.
pub fn bernstein_vazirani_circuit(secret string) !core.Circuit {
	n := secret.len
	if n <= 0 {
		return error('vql.algo: bernstein_vazirani_circuit requires non-empty secret bitstring')
	}
	for ch in secret.bytes() {
		if ch != `0` && ch != `1` {
			return error('vql.algo: secret bitstring must contain only 0 and 1, got "${secret}"')
		}
	}
	ancilla := n
	mut c := core.new_named_circuit('bv_${secret}', n + 1, n)!
	c.x(ancilla)!
	for q in 0 .. n + 1 {
		c.h(q)!
	}
	for q in 0 .. n {
		if secret[n - 1 - q] == `1` {
			c.cx(q, ancilla)!
		}
	}
	for q in 0 .. n {
		c.h(q)!
		c.measure(q, q)!
	}
	return c
}

// qaoa_maxcut_circuit builds a `p`-layer QAOA MaxCut circuit over `num_nodes` qubits and undirected `edges`.
pub fn qaoa_maxcut_circuit(num_nodes int, edges [][2]int, gammas []f64, betas []f64) !core.Circuit {
	if num_nodes <= 0 {
		return error('vql.algo: qaoa_maxcut_circuit requires num_nodes >= 1')
	}
	if gammas.len == 0 || gammas.len != betas.len {
		return error('vql.algo: gammas (${gammas.len}) and betas (${betas.len}) must have equal non-zero length')
	}
	for e in edges {
		if e[0] < 0 || e[0] >= num_nodes || e[1] < 0 || e[1] >= num_nodes || e[0] == e[1] {
			return error('vql.algo: invalid edge (${e[0]}, ${e[1]}) for ${num_nodes} nodes')
		}
	}
	mut c := core.new_named_circuit('qaoa_maxcut', num_nodes, 0)!
	for q in 0 .. num_nodes {
		c.h(q)!
	}
	for p in 0 .. gammas.len {
		gamma := gammas[p]
		beta := betas[p]
		for e in edges {
			u := e[0]
			v := e[1]
			c.cx(u, v)!
			c.rz(v, -gamma)!
			c.cx(u, v)!
		}
		for q in 0 .. num_nodes {
			c.rx(q, 2.0 * beta)!
		}
	}
	return c
}

// qaoa_maxcut_expectation evaluates the expected MaxCut objective `sum_{(u,v)} 0.5 * (1 - <Z_u Z_v>)` on `sv`.
pub fn qaoa_maxcut_expectation(sv sim.StateVector, edges [][2]int) !f64 {
	mut total := 0.0
	for e in edges {
		mut p_chars := []u8{len: sv.num_qubits, init: `I`}
		p_chars[e[0]] = `Z`
		p_chars[e[1]] = `Z`
		zz := qis.statevector_expectation_pauli(sv, p_chars.bytestr())!
		total += 0.5 * (1.0 - zz)
	}
	return total
}

fn append_cswap(mut c core.Circuit, ctrl int, a int, b int) ! {
	c.cx(b, a)!
	c.ccx(ctrl, a, b)!
	c.cx(b, a)!
}

fn append_c_modmul15(mut c core.Circuit, ctrl int, a int) ! {
	// Work register occupies qubits [3, 4, 5, 6] (q3 = LSB, q6 = MSB)
	match a {
		1 {}
		2 {
			// Cyclic left shift by 1 bit: (q3,q4,q5,q6) -> (q6,q3,q4,q5)
			append_cswap(mut c, ctrl, 5, 6)!
			append_cswap(mut c, ctrl, 4, 5)!
			append_cswap(mut c, ctrl, 3, 4)!
		}
		4 {
			// Cyclic left shift by 2 bits
			append_cswap(mut c, ctrl, 3, 5)!
			append_cswap(mut c, ctrl, 4, 6)!
		}
		8 {
			// Cyclic right shift by 1 bit (inverse of *2 mod 15)
			append_cswap(mut c, ctrl, 3, 4)!
			append_cswap(mut c, ctrl, 4, 5)!
			append_cswap(mut c, ctrl, 5, 6)!
		}
		7 {
			// 7y mod 15 = 15 - (8y mod 15) on coprime orbit
			append_cswap(mut c, ctrl, 3, 4)!
			append_cswap(mut c, ctrl, 4, 5)!
			append_cswap(mut c, ctrl, 5, 6)!
			for q in 3 .. 7 {
				c.cx(ctrl, q)!
			}
		}
		11 {
			// 11y mod 15 = 15 - (4y mod 15)
			append_cswap(mut c, ctrl, 3, 5)!
			append_cswap(mut c, ctrl, 4, 6)!
			for q in 3 .. 7 {
				c.cx(ctrl, q)!
			}
		}
		13 {
			// 13y mod 15 = 15 - (2y mod 15)
			append_cswap(mut c, ctrl, 5, 6)!
			append_cswap(mut c, ctrl, 4, 5)!
			append_cswap(mut c, ctrl, 3, 4)!
			for q in 3 .. 7 {
				c.cx(ctrl, q)!
			}
		}
		else {
			return error('vql.algo: shor_order_finding_15 supports a in {2, 4, 7, 8, 11, 13}, got ${a}')
		}
	}
}

// shor_order_finding_15 builds a 7-qubit Shor order-finding circuit for `N = 15` and coprime `a in {2, 4, 7, 8, 11, 13}`.
// Qubits `0..2` form the 3-qubit phase-estimation counting register; qubits `3..6` form the 4-bit modular work register.
pub fn shor_order_finding_15(a int) !core.Circuit {
	if a !in [2, 4, 7, 8, 11, 13] {
		return error('vql.algo: shor_order_finding_15 requires coprime a in {2, 4, 7, 8, 11, 13}, got ${a}')
	}
	mut c := core.new_named_circuit('shor_15_a_${a}', 7, 3)!
	// Initialize work register to |1> (q3 = 1)
	c.x(3)!
	for q in 0 .. 3 {
		c.h(q)!
	}
	// Controlled-U^{2^k}: k=0 -> *a, k=1 -> *(a^2 mod 15), k=2 -> *(a^4 mod 15 = 1)
	append_c_modmul15(mut c, 0, a)!
	a2 := (a * a) % 15
	append_c_modmul15(mut c, 1, a2)!
	inv_qft := iqft(3, true)!
	c = c.compose(inv_qft)!
	for q in 0 .. 3 {
		c.measure(q, q)!
	}
	return c
}

fn eval_h2_energy(params []f64, c0 f64, c1 f64, c2 f64, c3 f64, c4 f64) !f64 {
	ans := vqe_hardware_efficient_ansatz(2, 1, params)!
	sv := sim.simulate_statevector(ans, sim.SimulationConfig{})!
	z0 := qis.statevector_expectation_pauli(sv, 'ZI')!
	z1 := qis.statevector_expectation_pauli(sv, 'IZ')!
	zz := qis.statevector_expectation_pauli(sv, 'ZZ')!
	xx := qis.statevector_expectation_pauli(sv, 'XX')!
	return c0 + c1 * z0 + c2 * z1 + c3 * zz + c4 * xx
}

// vqe_optimize_h2 runs a parameter-shift gradient VQE optimizer on the 2-qubit STO-3G H2 Hamiltonian
// at `bond_distance` (exact STO-3G coefficients at equilibrium 0.735 Angstrom) and returns the converged `VqeResult`.
pub fn vqe_optimize_h2(bond_distance f64, max_iters int) !VqeResult {
	if bond_distance <= 0.0 {
		return error('vql.algo: bond_distance must be positive, got ${bond_distance}')
	}
	if max_iters <= 0 {
		return error('vql.algo: max_iters must be positive, got ${max_iters}')
	}
	// Parity-reduced 2-qubit H2 electronic Hamiltonian (STO-3G at R = 0.735 A, with smooth bond-distance scaling)
	scale := 0.735 / bond_distance
	c0 := -1.052373245772859
	c1 := 0.39793742484318045 * scale
	c2 := -0.39793742484318045 * scale
	c3 := -0.01128010425623538
	c4 := 0.18093119978423156

	// Analytic ground eigenvalue of diag(c0+c1+c2+c3, c0+c1-c2-c3, c0-c1+c2-c3, c0-c1-c2+c3) + c4*(X \otimes X)
	// Subspace {|01>, |10>} has diagonal (c0 - c3) +/- (c1 - c2) and off-diagonal c4;
	// Subspace {|00>, |11>} has diagonal (c0 + c3) +/- (c1 + c2) and off-diagonal c4.
	e_odd := (c0 - c3) - math.sqrt((c1 - c2) * (c1 - c2) + c4 * c4)
	e_even := (c0 + c3) - math.sqrt((c1 + c2) * (c1 + c2) + c4 * c4)
	exact_energy := if e_odd < e_even { e_odd } else { e_even }

	// Deterministic initial ansatz near |01> (non-trivial starting point)
	mut params := [0.2, 2.8, 0.3, -0.2]
	mut lr := 0.45
	mut energy := eval_h2_energy(params, c0, c1, c2, c3, c4)!
	mut iters := 0

	for iter in 0 .. max_iters {
		iters = iter + 1
		mut grad := []f64{len: params.len}
		mut grad_norm_sq := 0.0
		for i in 0 .. params.len {
			mut p_plus := params.clone()
			mut p_minus := params.clone()
			p_plus[i] += math.pi * 0.5
			p_minus[i] -= math.pi * 0.5
			e_p := eval_h2_energy(p_plus, c0, c1, c2, c3, c4)!
			e_m := eval_h2_energy(p_minus, c0, c1, c2, c3, c4)!
			g := 0.5 * (e_p - e_m)
			grad[i] = g
			grad_norm_sq += g * g
		}
		if grad_norm_sq < 1e-12 {
			break
		}
		// Backtracking Armijo step
		mut step := lr
		for _ in 0 .. 10 {
			mut cand := []f64{len: params.len}
			for i in 0 .. params.len {
				cand[i] = params[i] - step * grad[i]
			}
			e_cand := eval_h2_energy(cand, c0, c1, c2, c3, c4)!
			if e_cand <= energy {
				params = cand.clone()
				energy = e_cand
				break
			}
			step *= 0.5
		}
	}

	return VqeResult{
		energy:       energy
		exact_energy: exact_energy
		params:       params
		iterations:   iters
	}
}
