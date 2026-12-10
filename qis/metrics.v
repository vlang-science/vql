module qis

import math
import math.complex
import vql.sim

struct HermitianEig {
	eigenvalues  []f64
	eigenvectors []complex.Complex
	dim          int
}

fn hermitian_eigh(mat []complex.Complex, dim int) !HermitianEig {
	if mat.len != dim * dim {
		return error('vql.qis: expected ${dim * dim} entries for ${dim}x${dim} Hermitian matrix')
	}
	mut a := mat.clone()
	mut v := []complex.Complex{len: dim * dim, init: complex.complex(0.0, 0.0)}
	for i in 0 .. dim {
		v[i * dim + i] = complex.complex(1.0, 0.0)
	}
	// Symmetrize Hermitian numerically
	for i in 0 .. dim {
		a[i * dim + i] = complex.complex(a[i * dim + i].re, 0.0)
		for j in i + 1 .. dim {
			avg := complex.complex(0.5 * (a[i * dim + j].re + a[j * dim + i].re), 0.5 * (a[i * dim + j].im - a[j * dim + i].im))
			a[i * dim + j] = avg
			a[j * dim + i] = avg.conjugate()
		}
	}

	max_sweeps := 64
	for _ in 0 .. max_sweeps {
		mut max_off := 0.0
		for p in 0 .. dim {
			for q in p + 1 .. dim {
				mag := a[p * dim + q].abs()
				if mag > max_off {
					max_off = mag
				}
			}
		}
		if max_off <= 1e-14 {
			break
		}
		for p in 0 .. dim {
			for q in p + 1 .. dim {
				hpq := a[p * dim + q]
				r := hpq.abs()
				if r <= 1e-15 {
					continue
				}
				hpp := a[p * dim + p].re
				hqq := a[q * dim + q].re
				tau := (hqq - hpp) / (2.0 * r)
				t := if tau >= 0.0 {
					-1.0 / (tau + math.sqrt(1.0 + tau * tau))
				} else {
					1.0 / (-tau + math.sqrt(1.0 + tau * tau))
				}
				c := 1.0 / math.sqrt(1.0 + t * t)
				s := t * c
				// Phase unit factor e^{i*phi} = hpq / r
				ep_re := hpq.re / r
				ep_im := hpq.im / r
				v_rot := complex.complex(s * ep_re, s * ep_im)
				v_conj := v_rot.conjugate()

				a[p * dim + p] = complex.complex(hpp + t * r, 0.0)
				a[q * dim + q] = complex.complex(hqq - t * r, 0.0)
				a[p * dim + q] = complex.complex(0.0, 0.0)
				a[q * dim + p] = complex.complex(0.0, 0.0)

				for k in 0 .. dim {
					if k == p || k == q {
						continue
					}
					akp := a[k * dim + p]
					akq := a[k * dim + q]
					new_kp := complex.complex(c * akp.re, c * akp.im) + v_conj * akq
					new_kq := complex.complex(c * akq.re, c * akq.im) - v_rot * akp
					a[k * dim + p] = new_kp
					a[p * dim + k] = new_kp.conjugate()
					a[k * dim + q] = new_kq
					a[q * dim + k] = new_kq.conjugate()
				}

				for k in 0 .. dim {
					vkp := v[k * dim + p]
					vkq := v[k * dim + q]
					v[k * dim + p] = complex.complex(c * vkp.re, c * vkp.im) + v_conj * vkq
					v[k * dim + q] = complex.complex(c * vkq.re, c * vkq.im) - v_rot * vkp
				}
			}
		}
	}

	mut evals := []f64{len: dim}
	for i in 0 .. dim {
		evals[i] = a[i * dim + i].re
	}
	return HermitianEig{
		eigenvalues:  evals
		eigenvectors: v
		dim:          dim
	}
}

fn mat_mul(a []complex.Complex, b []complex.Complex, dim int) []complex.Complex {
	mut out := []complex.Complex{len: dim * dim, init: complex.complex(0.0, 0.0)}
	for i in 0 .. dim {
		for k in 0 .. dim {
			aik := a[i * dim + k]
			if aik.re == 0.0 && aik.im == 0.0 {
				continue
			}
			for j in 0 .. dim {
				out[i * dim + j] = out[i * dim + j] + aik * b[k * dim + j]
			}
		}
	}
	return out
}

fn matrix_sqrt_psd(mat []complex.Complex, dim int) ![]complex.Complex {
	eig := hermitian_eigh(mat, dim)!
	mut out := []complex.Complex{len: dim * dim, init: complex.complex(0.0, 0.0)}
	for k in 0 .. dim {
		lam := if eig.eigenvalues[k] <= 1e-14 { 0.0 } else { eig.eigenvalues[k] }
		s := math.sqrt(lam)
		if s == 0.0 {
			continue
		}
		for i in 0 .. dim {
			vik := eig.eigenvectors[i * dim + k]
			for j in 0 .. dim {
				vjk_conj := eig.eigenvectors[j * dim + k].conjugate()
				term := vik * vjk_conj
				out[i * dim + j] = out[i * dim + j] + complex.complex(s * term.re, s * term.im)
			}
		}
	}
	return out
}

// statevector_fidelity computes pure-state fidelity `|<a|b>|^2` between two equal-dimension state vectors.
pub fn statevector_fidelity(a sim.StateVector, b sim.StateVector) !f64 {
	if a.num_qubits != b.num_qubits {
		return error('vql.qis: statevector qubit counts differ (${a.num_qubits} vs ${b.num_qubits})')
	}
	mut overlap := complex.complex(0.0, 0.0)
	for i in 0 .. a.amplitudes.len {
		overlap = overlap + a.amplitudes[i].conjugate() * b.amplitudes[i]
	}
	f := overlap.re * overlap.re + overlap.im * overlap.im
	if f > 1.0 && f < 1.0 + 1e-11 {
		return 1.0
	}
	return f
}

// fidelity computes Uhlmann-Jozsa quantum state fidelity `F(rho, sigma) = (Tr sqrt(sqrt(rho) sigma sqrt(rho)))^2`.
pub fn fidelity(rho sim.DensityMatrix, sigma sim.DensityMatrix) !f64 {
	if rho.num_qubits != sigma.num_qubits {
		return error('vql.qis: density-matrix qubit counts differ (${rho.num_qubits} vs ${sigma.num_qubits})')
	}
	d := rho.dim
	sqrt_rho := matrix_sqrt_psd(rho.data, d)!
	prod := mat_mul(mat_mul(sqrt_rho, sigma.data, d), sqrt_rho, d)
	eig := hermitian_eigh(prod, d)!
	mut root_sum := 0.0
	for lam in eig.eigenvalues {
		if lam > 1e-14 {
			root_sum += math.sqrt(lam)
		}
	}
	f := root_sum * root_sum
	if f < 0.0 {
		return 0.0
	}
	if f > 1.0 && f < 1.0 + 1e-6 {
		return 1.0
	}
	return f
}

// trace_distance computes `D(rho, sigma) = 0.5 * Tr(|rho - sigma|) = 0.5 * sum_i |lambda_i(rho - sigma)|`.
pub fn trace_distance(rho sim.DensityMatrix, sigma sim.DensityMatrix) !f64 {
	if rho.num_qubits != sigma.num_qubits {
		return error('vql.qis: density-matrix qubit counts differ (${rho.num_qubits} vs ${sigma.num_qubits})')
	}
	d := rho.dim
	mut diff := []complex.Complex{len: d * d}
	for i in 0 .. d * d {
		diff[i] = rho.data[i] - sigma.data[i]
	}
	eig := hermitian_eigh(diff, d)!
	mut sum_abs := 0.0
	for lam in eig.eigenvalues {
		sum_abs += math.abs(lam)
	}
	return 0.5 * sum_abs
}

// purity computes `Tr(rho^2)` in `[1/2^n, 1]`.
pub fn purity(rho sim.DensityMatrix) f64 {
	d := rho.dim
	mut acc := 0.0
	for i in 0 .. d {
		for j in 0 .. d {
			prod := rho.get(i, j) * rho.get(j, i)
			acc += prod.re
		}
	}
	return acc
}

// von_neumann_entropy computes `S(rho) = -Tr(rho log2 rho)` in bits.
pub fn von_neumann_entropy(rho sim.DensityMatrix) !f64 {
	eig := hermitian_eigh(rho.data, rho.dim)!
	mut entropy := 0.0
	for lam in eig.eigenvalues {
		if lam > 1e-15 {
			entropy -= lam * math.log2(lam)
		}
	}
	if entropy < 0.0 && entropy > -1e-14 {
		return 0.0
	}
	return entropy
}

// partial_trace traces out the qubits listed in `trace_out`, preserving ascending little-endian order on remaining qubits.
pub fn partial_trace(rho sim.DensityMatrix, trace_out []int, cfg sim.SimulationConfig) !sim.DensityMatrix {
	n := rho.num_qubits
	if n <= 0 || n > sim.max_density_matrix_slice_qubits || rho.dim != (1 << n)
		|| rho.data.len != rho.dim * rho.dim {
		return error('vql.qis: invalid input DensityMatrix dimensions (num_qubits=${n}, dim=${rho.dim}, data=${rho.data.len})')
	}
	if trace_out.len == 0 {
		return sim.new_density_matrix_from_data(n, rho.data, cfg)
	}
	mut is_traced := []bool{len: n, init: false}
	for q in trace_out {
		if q < 0 || q >= n {
			return error('vql.qis: trace_out qubit ${q} out of range [0, ${n - 1}]')
		}
		if is_traced[q] {
			return error('vql.qis: duplicate qubit ${q} in trace_out')
		}
		is_traced[q] = true
	}
	mut keep := []int{}
	for q in 0 .. n {
		if !is_traced[q] {
			keep << q
		}
	}
	if keep.len == 0 {
		return error('vql.qis: cannot trace out all ${n} qubits')
	}

	sim.check_density_matrix_admission(keep.len, cfg)!
	out_dim := 1 << keep.len
	tr_dim := 1 << trace_out.len
	mut out_data := []complex.Complex{len: out_dim * out_dim, init: complex.complex(0.0, 0.0)}

	mut r_bases := []int{len: out_dim}
	for idx in 0 .. out_dim {
		mut base := 0
		for j, q in keep {
			if ((idx >> j) & 1) != 0 {
				base |= 1 << q
			}
		}
		r_bases[idx] = base
	}

	mut tr_masks := []int{len: tr_dim}
	for t in 0 .. tr_dim {
		mut mask := 0
		for j, q in trace_out {
			if ((t >> j) & 1) != 0 {
				mask |= 1 << q
			}
		}
		tr_masks[t] = mask
	}

	for r_out in 0 .. out_dim {
		rb := r_bases[r_out]
		for c_out in 0 .. out_dim {
			cb := r_bases[c_out]
			mut acc := complex.complex(0.0, 0.0)
			for tm in tr_masks {
				acc = acc + rho.get(rb | tm, cb | tm)
			}
			out_data[r_out * out_dim + c_out] = acc
		}
	}

	return sim.new_density_matrix_from_data(keep.len, out_data, cfg)
}

fn parse_pauli_masks(pauli_str string, num_qubits int) !(int, int, complex.Complex) {
	if pauli_str.len != num_qubits {
		return error('vql.qis: Pauli string "${pauli_str}" length ${pauli_str.len} != ${num_qubits}')
	}
	mut x_mask := 0
	mut z_mask := 0
	mut y_count := 0
	for q in 0 .. num_qubits {
		ch := pauli_str[q]
		match ch {
			`I`, `i` {}
			`X`, `x` {
				x_mask |= 1 << q
			}
			`Z`, `z` {
				z_mask |= 1 << q
			}
			`Y`, `y` {
				x_mask |= 1 << q
				z_mask |= 1 << q
				y_count++
			}
			else {
				return error('vql.qis: invalid Pauli character "${rune(ch)}" at index ${q}')
			}
		}
	}
	// i^{y_count}
	phase := match y_count % 4 {
		0 { complex.complex(1.0, 0.0) }
		1 { complex.complex(0.0, 1.0) }
		2 { complex.complex(-1.0, 0.0) }
		else { complex.complex(0.0, -1.0) }
	}
	return x_mask, z_mask, phase
}

fn parity_sign(val int) f64 {
	mut bits := val
	mut p := 0
	for bits != 0 {
		p ^= bits & 1
		bits >>= 1
	}
	return if p == 1 { -1.0 } else { 1.0 }
}

// statevector_expectation_pauli computes `<psi| P |psi>` where `pauli_str[q]` (`I/X/Y/Z`) acts on qubit `q`.
pub fn statevector_expectation_pauli(sv sim.StateVector, pauli_str string) !f64 {
	x_mask, z_mask, phase := parse_pauli_masks(pauli_str, sv.num_qubits)!
	mut acc := complex.complex(0.0, 0.0)
	for j in 0 .. sv.amplitudes.len {
		// P |j> = phase * (-1)^{popcount(j & z_mask)} |j ^ x_mask>
		k := j ^ x_mask
		sgn := parity_sign(j & z_mask)
		term := sv.amplitudes[k].conjugate() * sv.amplitudes[j] * phase
		acc = acc + complex.complex(sgn * term.re, sgn * term.im)
	}
	return acc.re
}

// expectation_pauli computes `Tr(rho P)` where `pauli_str[q]` (`I/X/Y/Z`) acts on qubit `q`.
pub fn expectation_pauli(rho sim.DensityMatrix, pauli_str string) !f64 {
	x_mask, z_mask, phase := parse_pauli_masks(pauli_str, rho.num_qubits)!
	mut acc := complex.complex(0.0, 0.0)
	for j in 0 .. rho.dim {
		k := j ^ x_mask
		sgn := parity_sign(j & z_mask)
		term := rho.get(j, k) * phase
		acc = acc + complex.complex(sgn * term.re, sgn * term.im)
	}
	return acc.re
}
