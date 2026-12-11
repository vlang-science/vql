module algo

import math
import math.bits
import math.complex
import vql.core
import vql.sim

// PauliTerm represents a weighted Pauli tensor product `coeff * P` over `num_qubits` qubits.
pub struct PauliTerm {
pub:
	coeff f64
	pauli string
}

// PauliHamiltonian represents a Hermitian observable `H = sum_k c_k P_k` as a sum of weighted Pauli strings.
pub struct PauliHamiltonian {
pub:
	num_qubits int
pub mut:
	terms []PauliTerm
}

// AdjointResult holds the Hamiltonian expectation value and exact reverse-mode gradients
// for every parameterized gate in the circuit.
pub struct AdjointResult {
pub:
	energy    f64
	gradients []f64
}

// new_pauli_hamiltonian creates an empty PauliHamiltonian over `num_qubits` qubits.
pub fn new_pauli_hamiltonian(num_qubits int) !PauliHamiltonian {
	if num_qubits <= 0 {
		return error('vql.algo: PauliHamiltonian num_qubits must be positive, got ${num_qubits}')
	}
	return PauliHamiltonian{
		num_qubits: num_qubits
	}
}

// add_term validates and appends `coeff * pauli` (`I/X/Y/Z` string of length `num_qubits`) to the Hamiltonian.
pub fn (mut h PauliHamiltonian) add_term(coeff f64, pauli string) ! {
	if math.is_nan(coeff) || math.is_inf(coeff, 0) {
		return error('vql.algo: Hamiltonian term coefficient must be finite')
	}
	if pauli.len != h.num_qubits {
		return error('vql.algo: Pauli term "${pauli}" length ${pauli.len} != num_qubits (${h.num_qubits})')
	}
	for i, ch in pauli.bytes() {
		if ch !in [`I`, `i`, `X`, `x`, `Y`, `y`, `Z`, `z`] {
			return error('vql.algo: invalid Pauli symbol "${rune(ch)}" at index ${i}')
		}
	}
	h.terms << PauliTerm{
		coeff: coeff
		pauli: pauli.to_upper()
	}
}

// h2_hamiltonian returns the parity-reduced 2-qubit STO-3G H2 molecular Hamiltonian at `bond_distance` Angstrom.
pub fn h2_hamiltonian(bond_distance f64) !PauliHamiltonian {
	if bond_distance <= 0.0 || math.is_nan(bond_distance) || math.is_inf(bond_distance, 0) {
		return error('vql.algo: bond_distance must be positive and finite, got ${bond_distance}')
	}
	scale := 0.735 / bond_distance
	mut h := new_pauli_hamiltonian(2)!
	h.add_term(-1.052373245772859, 'II')!
	h.add_term(0.39793742484318045 * scale, 'ZI')!
	h.add_term(-0.39793742484318045 * scale, 'IZ')!
	h.add_term(-0.01128010425623538, 'ZZ')!
	h.add_term(0.18093119978423156, 'XX')!
	return h
}

// transverse_ising_hamiltonian constructs a 1D transverse-field Ising Hamiltonian
// `H = -J sum_i Z_i Z_{i+1} - g sum_i X_i` over `num_qubits` qubits.
pub fn transverse_ising_hamiltonian(num_qubits int, j_coupling f64, g_field f64) !PauliHamiltonian {
	mut h := new_pauli_hamiltonian(num_qubits)!
	for q in 0 .. num_qubits - 1 {
		mut chars := []u8{len: num_qubits, init: `I`}
		chars[q] = `Z`
		chars[q + 1] = `Z`
		h.add_term(-j_coupling, chars.bytestr())!
	}
	for q in 0 .. num_qubits {
		mut chars := []u8{len: num_qubits, init: `I`}
		chars[q] = `X`
		h.add_term(-g_field, chars.bytestr())!
	}
	return h
}

fn parse_pauli_term_masks(pauli string) (int, int, f64, f64) {
	mut x_mask := 0
	mut z_mask := 0
	mut y_count := 0
	for q, ch in pauli.bytes() {
		match ch {
			`X` {
				x_mask |= 1 << q
			}
			`Z` {
				z_mask |= 1 << q
			}
			`Y` {
				x_mask |= 1 << q
				z_mask |= 1 << q
				y_count++
			}
			else {}
		}
	}
	mut pr := 0.0
	mut pi := 0.0
	match y_count & 3 {
		0 { pr = 1.0 }
		1 { pi = 1.0 }
		2 { pr = -1.0 }
		else { pi = -1.0 }
	}
	return x_mask, z_mask, pr, pi
}

@[direct_array_access]
fn apply_hamiltonian_into(h PauliHamiltonian, psi []complex.Complex, mut out []complex.Complex) {
	for i in 0 .. out.len {
		out[i] = complex.complex(0.0, 0.0)
	}
	for term in h.terms {
		x_mask, z_mask, pr, pi := parse_pauli_term_masks(term.pauli)
		cr := term.coeff * pr
		ci := term.coeff * pi
		for j in 0 .. psi.len {
			k := j ^ x_mask
			odd := (bits.ones_count_64(u64(j & z_mask)) & 1) != 0
			sgn := if odd { -1.0 } else { 1.0 }
			ar := psi[j].re
			ai := psi[j].im
			sr := sgn * cr
			si := sgn * ci
			out[k].re += sr * ar - si * ai
			out[k].im += sr * ai + si * ar
		}
	}
}

// expectation_statevector computes the exact Hamiltonian expectation `<psi| H |psi>` on `sv`.
@[direct_array_access]
pub fn (h PauliHamiltonian) expectation_statevector(sv sim.StateVector) !f64 {
	if sv.num_qubits != h.num_qubits {
		return error('vql.algo: Hamiltonian has ${h.num_qubits} qubits, StateVector has ${sv.num_qubits}')
	}
	mut total := 0.0
	for term in h.terms {
		x_mask, z_mask, pr, pi := parse_pauli_term_masks(term.pauli)
		mut acc_r := 0.0
		for j in 0 .. sv.amplitudes.len {
			k := j ^ x_mask
			odd := (bits.ones_count_64(u64(j & z_mask)) & 1) != 0
			sgn := if odd { -1.0 } else { 1.0 }
			// conj(psi[k]) * psi[j] * (pr + i*pi)
			ak := sv.amplitudes[k]
			aj := sv.amplitudes[j]
			ov_r := ak.re * aj.re + ak.im * aj.im
			ov_i := ak.re * aj.im - ak.im * aj.re
			acc_r += sgn * (ov_r * pr - ov_i * pi)
		}
		total += term.coeff * acc_r
	}
	return total
}

fn is_parameterized_gate(g core.Gate) bool {
	return g.kind in [.rx, .ry, .rz, .phase, .crx, .cry, .crz]
}

@[direct_array_access]
fn adjoint_1q_inner_product(g core.Gate, psi []complex.Complex, lam []complex.Complex) f64 {
	q := g.targets[0]
	theta := g.params[0]
	dim := psi.len
	step := 1 << q
	block := step << 1
	mut acc := 0.0
	match g.kind {
		.rx {
			half := theta * 0.5
			co := math.cos(half)
			si := math.sin(half)
			// dU/dtheta = 0.5 * [[-sin, -i cos], [-i cos, -sin]]
			for base := 0; base < dim; base += block {
				for offset in 0 .. step {
					i0 := base + offset
					i1 := i0 + step
					p0 := psi[i0]
					p1 := psi[i1]
					l0 := lam[i0]
					l1 := lam[i1]
					d0r := -0.5 * (si * p0.re - co * p1.im)
					d0i := -0.5 * (si * p0.im + co * p1.re)
					d1r := -0.5 * (si * p1.re - co * p0.im)
					d1i := -0.5 * (si * p1.im + co * p0.re)
					acc += (l0.re * d0r + l0.im * d0i) + (l1.re * d1r + l1.im * d1i)
				}
			}
		}
		.ry {
			half := theta * 0.5
			co := math.cos(half)
			si := math.sin(half)
			// dU/dtheta = 0.5 * [[-sin, -cos], [cos, -sin]]
			for base := 0; base < dim; base += block {
				for offset in 0 .. step {
					i0 := base + offset
					i1 := i0 + step
					p0 := psi[i0]
					p1 := psi[i1]
					l0 := lam[i0]
					l1 := lam[i1]
					d0r := -0.5 * (si * p0.re + co * p1.re)
					d0i := -0.5 * (si * p0.im + co * p1.im)
					d1r := 0.5 * (co * p0.re - si * p1.re)
					d1i := 0.5 * (co * p0.im - si * p1.im)
					acc += (l0.re * d0r + l0.im * d0i) + (l1.re * d1r + l1.im * d1i)
				}
			}
		}
		.rz {
			half := theta * 0.5
			co := math.cos(half)
			si := math.sin(half)
			// dU/dtheta = 0.5 * [[-i e^{-i t/2}, 0], [0, +i e^{+i t/2}]]
			// -i(co - i si) = -si - i co; +i(co + i si) = -si + i co
			for base := 0; base < dim; base += block {
				for offset in 0 .. step {
					i0 := base + offset
					i1 := i0 + step
					p0 := psi[i0]
					p1 := psi[i1]
					l0 := lam[i0]
					l1 := lam[i1]
					d0r := 0.5 * (-si * p0.re + co * p0.im)
					d0i := 0.5 * (-si * p0.im - co * p0.re)
					d1r := 0.5 * (-si * p1.re - co * p1.im)
					d1i := 0.5 * (-si * p1.im + co * p1.re)
					acc += (l0.re * d0r + l0.im * d0i) + (l1.re * d1r + l1.im * d1i)
				}
			}
		}
		.phase {
			co := math.cos(theta)
			si := math.sin(theta)
			// dU/dtheta = [[0, 0], [0, i e^{i theta}]] = [[0, 0], [0, -si + i co]]
			for base := 0; base < dim; base += block {
				for offset in 0 .. step {
					i1 := base + offset + step
					p1 := psi[i1]
					l1 := lam[i1]
					d1r := -si * p1.re - co * p1.im
					d1i := -si * p1.im + co * p1.re
					acc += l1.re * d1r + l1.im * d1i
				}
			}
		}
		else {}
	}
	return 2.0 * acc
}

@[direct_array_access]
fn adjoint_2q_inner_product(g core.Gate, psi []complex.Complex, lam []complex.Complex) f64 {
	ctrl := g.targets[0]
	tgt := g.targets[1]
	theta := g.params[0]
	dim := psi.len
	q_lo := if ctrl < tgt { ctrl } else { tgt }
	q_hi := if ctrl < tgt { tgt } else { ctrl }
	step_lo := 1 << q_lo
	block_lo := step_lo << 1
	step_hi := 1 << q_hi
	block_hi := step_hi << 1
	ctrl_mask := 1 << ctrl
	tgt_mask := 1 << tgt
	half := theta * 0.5
	co := math.cos(half)
	si := math.sin(half)
	mut acc := 0.0
	match g.kind {
		.crx {
			for hi_base := 0; hi_base < dim; hi_base += block_hi {
				for mid_base := 0; mid_base < step_hi; mid_base += block_lo {
					base := hi_base + mid_base + ctrl_mask
					for lo_off in 0 .. step_lo {
						i0 := base + lo_off
						i1 := i0 + tgt_mask
						p0 := psi[i0]
						p1 := psi[i1]
						l0 := lam[i0]
						l1 := lam[i1]
						d0r := -0.5 * (si * p0.re - co * p1.im)
						d0i := -0.5 * (si * p0.im + co * p1.re)
						d1r := -0.5 * (si * p1.re - co * p0.im)
						d1i := -0.5 * (si * p1.im + co * p0.re)
						acc += (l0.re * d0r + l0.im * d0i) + (l1.re * d1r + l1.im * d1i)
					}
				}
			}
		}
		.cry {
			for hi_base := 0; hi_base < dim; hi_base += block_hi {
				for mid_base := 0; mid_base < step_hi; mid_base += block_lo {
					base := hi_base + mid_base + ctrl_mask
					for lo_off in 0 .. step_lo {
						i0 := base + lo_off
						i1 := i0 + tgt_mask
						p0 := psi[i0]
						p1 := psi[i1]
						l0 := lam[i0]
						l1 := lam[i1]
						d0r := -0.5 * (si * p0.re + co * p1.re)
						d0i := -0.5 * (si * p0.im + co * p1.im)
						d1r := 0.5 * (co * p0.re - si * p1.re)
						d1i := 0.5 * (co * p0.im - si * p1.im)
						acc += (l0.re * d0r + l0.im * d0i) + (l1.re * d1r + l1.im * d1i)
					}
				}
			}
		}
		.crz {
			for hi_base := 0; hi_base < dim; hi_base += block_hi {
				for mid_base := 0; mid_base < step_hi; mid_base += block_lo {
					base := hi_base + mid_base + ctrl_mask
					for lo_off in 0 .. step_lo {
						i0 := base + lo_off
						i1 := i0 + tgt_mask
						p0 := psi[i0]
						p1 := psi[i1]
						l0 := lam[i0]
						l1 := lam[i1]
						d0r := 0.5 * (-si * p0.re + co * p0.im)
						d0i := 0.5 * (-si * p0.im - co * p0.re)
						d1r := 0.5 * (-si * p1.re - co * p1.im)
						d1i := 0.5 * (-si * p1.im + co * p1.re)
						acc += (l0.re * d0r + l0.im * d0i) + (l1.re * d1r + l1.im * d1i)
					}
				}
			}
		}
		else {}
	}
	return 2.0 * acc
}

// adjoint_gradient computes exact expectation `<psi| H |psi>` and exact reverse-mode gradients
// for every parameterized gate (`RX`, `RY`, `RZ`, `Phase`, `CRX`, `CRY`, `CRZ`) in `circ`
// using $O(1)$ state memory (1 forward pass + 1 backward pass).
@[direct_array_access]
pub fn adjoint_gradient(circ core.Circuit, h PauliHamiltonian, cfg sim.SimulationConfig) !AdjointResult {
	if circ.num_qubits != h.num_qubits {
		return error('vql.algo: circuit has ${circ.num_qubits} qubits, Hamiltonian has ${h.num_qubits}')
	}
	mut gate_ops := []core.Gate{cap: circ.ops.len}
	mut param_count := 0
	for op in circ.ops {
		match op.kind {
			.gate {
				gate_ops << op.gate
				if is_parameterized_gate(op.gate) {
					param_count++
				}
			}
			.barrier {}
			.measure, .reset {
				return error('vql.algo: adjoint_gradient requires unitary circuits without measure or reset')
			}
		}
	}

	// Forward pass
	mut psi := sim.simulate_statevector(circ, cfg)!
	mut lam := sim.new_statevector(circ.num_qubits, cfg)!
	apply_hamiltonian_into(h, psi.amplitudes, mut lam.amplitudes)

	mut energy := 0.0
	for i in 0 .. psi.amplitudes.len {
		p := psi.amplitudes[i]
		l := lam.amplitudes[i]
		energy += p.re * l.re + p.im * l.im
	}

	// Backward pass
	mut grads := []f64{len: param_count, init: 0.0}
	mut p_idx := param_count - 1
	for j := gate_ops.len - 1; j >= 0; j-- {
		g := gate_ops[j]
		inv_g := g.inverse()!
		psi.apply_gate(inv_g)!
		if is_parameterized_gate(g) {
			grads[p_idx] = if g.targets.len == 1 {
				adjoint_1q_inner_product(g, psi.amplitudes, lam.amplitudes)
			} else {
				adjoint_2q_inner_product(g, psi.amplitudes, lam.amplitudes)
			}
			p_idx--
		}
		lam.apply_gate(inv_g)!
	}

	return AdjointResult{
		energy:    energy
		gradients: grads
	}
}
