module qis

import math
import math.complex
import vql.sim

fn pauli_index_to_str(idx int, num_qubits int) string {
	chars := [`I`, `X`, `Y`, `Z`]
	mut out := []u8{len: num_qubits}
	mut cur := idx
	for q in 0 .. num_qubits {
		out[q] = chars[cur & 3]
		cur >>= 2
	}
	return out.bytestr()
}

fn single_pauli_2x2(ch u8) ![]complex.Complex {
	c0 := complex.complex(0.0, 0.0)
	c1 := complex.complex(1.0, 0.0)
	return match ch {
		`I`, `i` { [c1, c0, c0, c1] }
		`X`, `x` { [c0, c1, c1, c0] }
		`Y`, `y` { [c0, complex.complex(0.0, -1.0), complex.complex(0.0, 1.0), c0] }
		`Z`, `z` { [c1, c0, c0, complex.complex(-1.0, 0.0)] }
		else { error('vql.qis: invalid Pauli character "${rune(ch)}"') }
	}
}

fn project_eigenvalues_simplex(evals []f64) []f64 {
	// Smolin-Gambetta-Smith exact Euclidean projection onto the probability simplex {l_i >= 0, sum l_i = 1}
	n := evals.len
	mut sorted := evals.clone()
	sorted.sort(a > b)
	mut accum := 0.0
	mut k_opt := 0
	for i in 0 .. n {
		accum += sorted[i]
		if sorted[i] + (1.0 - accum) / f64(i + 1) > 0.0 {
			k_opt = i
		}
	}
	mut sum_top := 0.0
	for i in 0 .. k_opt + 1 {
		sum_top += sorted[i]
	}
	shift := (1.0 - sum_top) / f64(k_opt + 1)
	mut out := []f64{len: n}
	for i, v in evals {
		pv := v + shift
		out[i] = if pv > 0.0 { pv } else { 0.0 }
	}
	return out
}

// pauli_tomography_expectations computes all `4^n` Pauli expectation values `<P>` for `n <= 4` qubits.
pub fn pauli_tomography_expectations(dm sim.DensityMatrix) !map[string]f64 {
	if dm.num_qubits <= 0 || dm.num_qubits > 4 {
		return error('vql.qis: pauli_tomography_expectations supports 1..4 qubits, got ${dm.num_qubits}')
	}
	total := 1 << (2 * dm.num_qubits)
	mut res := map[string]f64{}
	for idx in 0 .. total {
		pstr := pauli_index_to_str(idx, dm.num_qubits)
		res[pstr] = expectation_pauli(dm, pstr)!
	}
	return res
}

// reconstruct_density_matrix_from_pauli performs Pauli linear-inversion tomography followed by
// physical PSD + unit-trace projection onto the nearest valid density matrix (`1 <= num_qubits <= 4`).
pub fn reconstruct_density_matrix_from_pauli(num_qubits int, expectations map[string]f64, cfg sim.SimulationConfig) !sim.DensityMatrix {
	if num_qubits <= 0 || num_qubits > 4 {
		return error('vql.qis: Pauli tomography reconstruction supports 1..4 qubits, got ${num_qubits}')
	}
	sim.check_density_matrix_admission(num_qubits, cfg)!
	dim := 1 << num_qubits
	total_paulis := 1 << (2 * num_qubits)
	scale := 1.0 / f64(dim)
	mut rho := []complex.Complex{len: dim * dim, init: complex.complex(0.0, 0.0)}

	id_key := 'I'.repeat(num_qubits)
	for p_idx in 0 .. total_paulis {
		pstr := pauli_index_to_str(p_idx, num_qubits)
		exp_val := if pstr == id_key {
			expectations[pstr] or { 1.0 }
		} else {
			expectations[pstr] or { 0.0 }
		}
		if math.abs(exp_val) <= 1e-15 {
			continue
		}
		// Add (exp_val / 2^n) * P
		x_mask, z_mask, phase := parse_pauli_masks(pstr, num_qubits)!
		coeff := complex.complex(exp_val * scale, 0.0) * phase
		for j in 0 .. dim {
			r := j ^ x_mask
			sgn := parity_sign(j & z_mask)
			term := complex.complex(sgn * coeff.re, sgn * coeff.im)
			rho[r * dim + j] = rho[r * dim + j] + term
		}
	}

	// Project onto physical PSD unit-trace manifold
	eig := hermitian_eigh(rho, dim)!
	proj := project_eigenvalues_simplex(eig.eigenvalues)
	mut phys := []complex.Complex{len: dim * dim, init: complex.complex(0.0, 0.0)}
	for k in 0 .. dim {
		lam := proj[k]
		if lam <= 1e-15 {
			continue
		}
		for i in 0 .. dim {
			vik := eig.eigenvectors[i * dim + k]
			for j in 0 .. dim {
				vjk_c := eig.eigenvectors[j * dim + k].conjugate()
				term := vik * vjk_c
				phys[i * dim + j] = phys[i * dim + j] + complex.complex(lam * term.re, lam * term.im)
			}
		}
	}
	return sim.new_density_matrix_from_data(num_qubits, phys, cfg)
}

// schmidt_coefficients computes the sorted descending Schmidt coefficients `lambda_i >= 0`
// across bipartition `(subsystem_a, complement)` of pure state `sv`.
pub fn schmidt_coefficients(sv sim.StateVector, subsystem_a []int) ![]f64 {
	n := sv.num_qubits
	if subsystem_a.len == 0 || subsystem_a.len >= n {
		return error('vql.qis: subsystem_a must be a proper non-empty subset of [0, ${n - 1}]')
	}
	mut in_a := []bool{len: n, init: false}
	for q in subsystem_a {
		if q < 0 || q >= n {
			return error('vql.qis: subsystem_a qubit ${q} out of range [0, ${n - 1}]')
		}
		if in_a[q] {
			return error('vql.qis: duplicate qubit ${q} in subsystem_a')
		}
		in_a[q] = true
	}
	mut sub_b := []int{}
	for q in 0 .. n {
		if !in_a[q] {
			sub_b << q
		}
	}
	// Pick smaller subsystem for the reduced density matrix so eigendecomposition is minimal
	mut small := subsystem_a.clone()
	mut large := sub_b.clone()
	if sub_b.len < subsystem_a.len {
		small = sub_b.clone()
		large = subsystem_a.clone()
	}
	small.sort()

	dim_s := 1 << small.len
	dim_l := 1 << large.len
	mut s_masks := []int{len: dim_s}
	for i in 0 .. dim_s {
		mut m := 0
		for j, q in small {
			if ((i >> j) & 1) != 0 {
				m |= 1 << q
			}
		}
		s_masks[i] = m
	}
	mut l_masks := []int{len: dim_l}
	for i in 0 .. dim_l {
		mut m := 0
		for j, q in large {
			if ((i >> j) & 1) != 0 {
				m |= 1 << q
			}
		}
		l_masks[i] = m
	}

	mut rho_s := []complex.Complex{len: dim_s * dim_s, init: complex.complex(0.0, 0.0)}
	for r in 0 .. dim_s {
		rm := s_masks[r]
		for c in r .. dim_s {
			cm := s_masks[c]
			mut acc := complex.complex(0.0, 0.0)
			for lm in l_masks {
				acc = acc + sv.amplitudes[rm | lm] * sv.amplitudes[cm | lm].conjugate()
			}
			rho_s[r * dim_s + c] = acc
			if r != c {
				rho_s[c * dim_s + r] = acc.conjugate()
			}
		}
	}

	eig := hermitian_eigh(rho_s, dim_s)!
	mut coeffs := []f64{len: dim_s}
	for i, lam in eig.eigenvalues {
		coeffs[i] = if lam > 0.0 { math.sqrt(lam) } else { 0.0 }
	}
	coeffs.sort(a > b)
	return coeffs
}

// entanglement_entropy computes the bipartite von Neumann entanglement entropy `S(rho_A)` in bits.
pub fn entanglement_entropy(sv sim.StateVector, subsystem_a []int) !f64 {
	coeffs := schmidt_coefficients(sv, subsystem_a)!
	mut ent := 0.0
	for c in coeffs {
		p := c * c
		if p > 1e-15 {
			ent -= p * math.log2(p)
		}
	}
	return if ent < 0.0 && ent > -1e-14 { 0.0 } else { ent }
}

// concurrence computes Wootters' 2-qubit entanglement concurrence `C(rho) in [0, 1]`.
pub fn concurrence(dm sim.DensityMatrix) !f64 {
	if dm.num_qubits != 2 || dm.dim != 4 {
		return error('vql.qis: concurrence requires a 2-qubit DensityMatrix, got ${dm.num_qubits} qubits')
	}
	// Y \otimes Y in computational basis:
	// (0,3): -1, (1,2): +1, (2,1): +1, (3,0): -1
	y2 := single_pauli_2x2(`Y`)!
	mut yy := []complex.Complex{len: 16, init: complex.complex(0.0, 0.0)}
	for r1 in 0 .. 2 {
		for r0 in 0 .. 2 {
			for c1 in 0 .. 2 {
				for c0 in 0 .. 2 {
					yy[(2 * r1 + r0) * 4 + (2 * c1 + c0)] = y2[r1 * 2 + c1] * y2[r0 * 2 + c0]
				}
			}
		}
	}
	mut rho_conj := []complex.Complex{len: 16}
	for i in 0 .. 16 {
		rho_conj[i] = dm.data[i].conjugate()
	}
	rho_tilde := mat_mul(yy, mat_mul(rho_conj, yy, 4), 4)
	sqrt_rho := matrix_sqrt_psd(dm.data, 4)!
	r_sq := mat_mul(mat_mul(sqrt_rho, rho_tilde, 4), sqrt_rho, 4)
	eig := hermitian_eigh(r_sq, 4)!
	mut roots := []f64{len: 4}
	for i, lam in eig.eigenvalues {
		roots[i] = if lam > 0.0 { math.sqrt(lam) } else { 0.0 }
	}
	roots.sort(a > b)
	c := roots[0] - roots[1] - roots[2] - roots[3]
	if c < 0.0 {
		return 0.0
	}
	if c > 1.0 && c < 1.0 + 1e-10 {
		return 1.0
	}
	return c
}

// negativity computes the bipartite entanglement negativity `N(rho) = (||rho^{T_A}||_1 - 1) / 2`.
pub fn negativity(dm sim.DensityMatrix, subsystem_a []int, cfg sim.SimulationConfig) !f64 {
	n := dm.num_qubits
	if subsystem_a.len == 0 || subsystem_a.len >= n {
		return error('vql.qis: subsystem_a must be a proper non-empty subset of [0, ${n - 1}]')
	}
	sim.check_density_matrix_admission(n, cfg)!
	mut mask_a := 0
	mut seen := []bool{len: n, init: false}
	for q in subsystem_a {
		if q < 0 || q >= n {
			return error('vql.qis: subsystem_a qubit ${q} out of range [0, ${n - 1}]')
		}
		if seen[q] {
			return error('vql.qis: duplicate qubit ${q} in subsystem_a')
		}
		seen[q] = true
		mask_a |= 1 << q
	}
	dim := dm.dim
	mut pt := []complex.Complex{len: dim * dim}
	for r in 0 .. dim {
		for c in 0 .. dim {
			r_a := r & mask_a
			c_a := c & mask_a
			r_pt := (r & ~mask_a) | c_a
			c_pt := (c & ~mask_a) | r_a
			pt[r_pt * dim + c_pt] = dm.get(r, c)
		}
	}
	eig := hermitian_eigh(pt, dim)!
	mut neg := 0.0
	for lam in eig.eigenvalues {
		if lam < 0.0 {
			neg += -lam
		}
	}
	return neg
}
