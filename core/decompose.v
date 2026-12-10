module core

import math
import math.complex

// EulerZYZ represents a single-qubit `U(2)` unitary decomposed as `e^{i*global_phase} RZ(phi) RY(theta) RZ(lam)`.
pub struct EulerZYZ {
pub:
	theta        f64
	phi          f64
	lam          f64
	global_phase f64
}

// KAKDecomposition represents an arbitrary 2-qubit `U(4)` gate decomposed in the Magic-Bell Cartan basis
// as `e^{i*global_phase} (A1_q1 \otimes A0_q0) exp(i (cx XX + cy YY + cz ZZ)) (B1_q1 \otimes B0_q0)`
// where `a0, b0` act on `q0` (LSB) and `a1, b1` act on `q1` (MSB).
pub struct KAKDecomposition {
pub:
	a0           []complex.Complex
	a1           []complex.Complex
	b0           []complex.Complex
	b1           []complex.Complex
	cx           f64
	cy           f64
	cz           f64
	global_phase f64
}

fn c_zero() complex.Complex {
	return complex.complex(0.0, 0.0)
}

fn c_one() complex.Complex {
	return complex.complex(1.0, 0.0)
}

fn check_unitary_dim(u []complex.Complex, dim int, label string) ! {
	if u.len != dim * dim {
		return error('vql.core: ${label} expects ${dim * dim} entries, got ${u.len}')
	}
	for r in 0 .. dim {
		for c in 0 .. dim {
			mut acc := c_zero()
			for k in 0 .. dim {
				acc = acc + u[k * dim + r].conjugate() * u[k * dim + c]
			}
			expected := if r == c { 1.0 } else { 0.0 }
			if math.abs(acc.re - expected) > 1e-6 || math.abs(acc.im) > 1e-6 {
				return error('vql.core: ${label} matrix is not unitary at (${r}, ${c})')
			}
		}
	}
}

// euler_zyz_from_unitary decomposes a `2 x 2` unitary matrix `u` into `e^{i*global_phase} RZ(phi) RY(theta) RZ(lam)`.
pub fn euler_zyz_from_unitary(u []complex.Complex) !EulerZYZ {
	check_unitary_dim(u, 2, 'euler_zyz_from_unitary')!
	det := u[0] * u[3] - u[1] * u[2]
	det_angle := det.angle()
	half_det := det_angle * 0.5
	inv_phase := complex.complex(math.cos(-half_det), math.sin(-half_det))
	// su2 = det^{-1/2} * u has determinant +1
	su00 := u[0] * inv_phase
	su01 := u[1] * inv_phase
	su10 := u[2] * inv_phase

	c00 := su00.abs()
	c10 := su10.abs()
	theta := 2.0 * math.atan2(c10, c00)

	mut phi := 0.0
	mut lam := 0.0
	if c00 < 1e-12 {
		// theta ~ pi: su10 = e^{i*(phi-lam)/2}, su01 = -e^{-i*(phi-lam)/2}
		diff := su10.angle() - su01.angle() - math.pi
		phi = diff
		lam = 0.0
	} else if c10 < 1e-12 {
		// theta ~ 0: su00 = e^{-i*(phi+lam)/2}
		phi = -2.0 * su00.angle()
		lam = 0.0
	} else {
		// su00 = cos(t/2) e^{-i*(phi+lam)/2}, su10 = sin(t/2) e^{i*(phi-lam)/2}
		sum_half := -su00.angle()
		diff_half := su10.angle()
		phi = sum_half + diff_half
		lam = sum_half - diff_half
	}
	return EulerZYZ{
		theta:        theta
		phi:          phi
		lam:          lam
		global_phase: half_det
	}
}

// to_gates returns the sequence of `RZ` and `RY` gates implementing `e` on `qubit` (omitting non-trivial zero rotations).
pub fn (e EulerZYZ) to_gates(qubit int) ![]Gate {
	mut gates := []Gate{}
	if math.abs(e.lam) > 1e-12 {
		gates << gate_rz(qubit, e.lam)!
	}
	if math.abs(e.theta) > 1e-12 {
		gates << gate_ry(qubit, e.theta)!
	}
	if math.abs(e.phi) > 1e-12 {
		gates << gate_rz(qubit, e.phi)!
	}
	if gates.len == 0 {
		gates << gate_i(qubit)!
	}
	return gates
}

// matrix reconstructs the exact `2 x 2` unitary matrix of the EulerZYZ decomposition (including `global_phase`).
pub fn (e EulerZYZ) matrix() []complex.Complex {
	ct := math.cos(e.theta * 0.5)
	st := math.sin(e.theta * 0.5)
	gp := complex.complex(math.cos(e.global_phase), math.sin(e.global_phase))
	a00 := -0.5 * (e.phi + e.lam)
	a01 := -0.5 * (e.phi - e.lam)
	a10 := 0.5 * (e.phi - e.lam)
	a11 := 0.5 * (e.phi + e.lam)
	return [
		gp * complex.complex(ct * math.cos(a00), ct * math.sin(a00)),
		gp * complex.complex(-st * math.cos(a01), -st * math.sin(a01)),
		gp * complex.complex(st * math.cos(a10), st * math.sin(a10)),
		gp * complex.complex(ct * math.cos(a11), ct * math.sin(a11)),
	]
}

fn mat_mul_c(a []complex.Complex, b []complex.Complex, dim int) []complex.Complex {
	mut out := []complex.Complex{len: dim * dim, init: c_zero()}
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

fn mat_dag_c(a []complex.Complex, dim int) []complex.Complex {
	mut out := []complex.Complex{len: dim * dim}
	for r in 0 .. dim {
		for c in 0 .. dim {
			out[c * dim + r] = a[r * dim + c].conjugate()
		}
	}
	return out
}

fn mat_transpose_c(a []complex.Complex, dim int) []complex.Complex {
	mut out := []complex.Complex{len: dim * dim}
	for r in 0 .. dim {
		for c in 0 .. dim {
			out[c * dim + r] = a[r * dim + c]
		}
	}
	return out
}

fn magic_basis_matrix() []complex.Complex {
	s := 1.0 / math.sqrt2
	z := c_zero()
	p := complex.complex(s, 0.0)
	n := complex.complex(-s, 0.0)
	pi := complex.complex(0.0, s)
	ni := complex.complex(0.0, -s)
	// Columns: |m0>=(|00>+|11>)/sqrt(2), |m1>=i(|00>-|11>)/sqrt(2),
	//          |m2>=i(|01>+|10>)/sqrt(2), |m3>=(|01>-|10>)/sqrt(2)
	return [
		p,
		pi,
		z,
		z,
		z,
		z,
		pi,
		p,
		z,
		z,
		pi,
		n,
		p,
		ni,
		z,
		z,
	]
}

fn det_4x4_c(m []complex.Complex) complex.Complex {
	// Cofactor expansion along row 0
	mut acc := c_zero()
	for c in 0 .. 4 {
		mut sub := []complex.Complex{cap: 9}
		for r := 1; r < 4; r++ {
			for cc in 0 .. 4 {
				if cc != c {
					sub << m[r * 4 + cc]
				}
			}
		}
		minor := sub[0] * (sub[4] * sub[8] - sub[5] * sub[7]) - sub[1] * (sub[3] * sub[8] - sub[5] * sub[6]) +
			sub[2] * (sub[3] * sub[7] - sub[4] * sub[6])
		term := m[c] * minor
		acc = if (c & 1) == 0 { acc + term } else { acc - term }
	}
	return acc
}

fn real_jacobi_4x4(sym []f64) []f64 {
	mut a := sym.clone()
	mut v := []f64{len: 16, init: 0.0}
	for i in 0 .. 4 {
		v[i * 4 + i] = 1.0
	}
	for _ in 0 .. 48 {
		mut max_off := 0.0
		for p in 0 .. 4 {
			for q in p + 1 .. 4 {
				val := math.abs(a[p * 4 + q])
				if val > max_off {
					max_off = val
				}
			}
		}
		if max_off <= 1e-14 {
			break
		}
		for p in 0 .. 4 {
			for q in p + 1 .. 4 {
				apq := a[p * 4 + q]
				if math.abs(apq) <= 1e-15 {
					continue
				}
				app := a[p * 4 + p]
				aqq := a[q * 4 + q]
				tau := (aqq - app) / (2.0 * apq)
				t := if tau >= 0.0 {
					-1.0 / (tau + math.sqrt(1.0 + tau * tau))
				} else {
					1.0 / (-tau + math.sqrt(1.0 + tau * tau))
				}
				c := 1.0 / math.sqrt(1.0 + t * t)
				s := t * c
				a[p * 4 + p] = app + t * apq
				a[q * 4 + q] = aqq - t * apq
				a[p * 4 + q] = 0.0
				a[q * 4 + p] = 0.0
				for k in 0 .. 4 {
					if k == p || k == q {
						continue
					}
					akp := a[k * 4 + p]
					akq := a[k * 4 + q]
					nkp := c * akp + s * akq
					nkq := c * akq - s * akp
					a[k * 4 + p] = nkp
					a[p * 4 + k] = nkp
					a[k * 4 + q] = nkq
					a[q * 4 + k] = nkq
				}
				for k in 0 .. 4 {
					vkp := v[k * 4 + p]
					vkq := v[k * 4 + q]
					v[k * 4 + p] = c * vkp + s * vkq
					v[k * 4 + q] = c * vkq - s * vkp
				}
			}
		}
	}
	return v
}

fn simultaneous_diagonalize_symmetric_unitary(g []complex.Complex) []complex.Complex {
	// G = R + i*I where R and I are commuting real symmetric 4x4 matrices.
	mut r_mat := []f64{len: 16}
	mut i_mat := []f64{len: 16}
	for idx in 0 .. 16 {
		r_mat[idx] = g[idx].re
		i_mat[idx] = g[idx].im
	}
	// Deterministic generic angle avoids accidental degeneracy cancellation; refine over candidate mixtures.
	mut best_o := real_jacobi_4x4(r_mat)
	mut best_err := 1e30
	alphas := [0.3713, 1.119, 2.041, 0.0, 1.57079632679]
	for alpha in alphas {
		ca := math.cos(alpha)
		sa := math.sin(alpha)
		mut comb := []f64{len: 16}
		for idx in 0 .. 16 {
			comb[idx] = ca * r_mat[idx] + sa * i_mat[idx]
		}
		o := real_jacobi_4x4(comb)
		mut o_c := []complex.Complex{len: 16}
		for idx in 0 .. 16 {
			o_c[idx] = complex.complex(o[idx], 0.0)
		}
		diag_g := mat_mul_c(mat_transpose_c(o_c, 4), mat_mul_c(g, o_c, 4), 4)
		mut err := 0.0
		for p in 0 .. 4 {
			for q in 0 .. 4 {
				if p != q {
					err += diag_g[p * 4 + q].abs()
				}
			}
		}
		if err < best_err {
			best_err = err
			best_o = o.clone()
		}
		if err < 1e-12 {
			break
		}
	}

	mut o_c := []complex.Complex{len: 16}
	for idx in 0 .. 16 {
		o_c[idx] = complex.complex(best_o[idx], 0.0)
	}
	if det_4x4_c(o_c).re < 0.0 {
		for r in 0 .. 4 {
			o_c[r * 4 + 3] = complex.complex(-o_c[r * 4 + 3].re, 0.0)
		}
	}
	return o_c
}

fn extract_su2_tensor_factors(w []complex.Complex) !([]complex.Complex, []complex.Complex) {
	// Little-endian: W = A1 (MSB q1) \otimes A0 (LSB q0), so W[2*r1+r0, 2*c1+c0] = A1[r1, c1] * A0[r0, c0].
	mut best_r1 := 0
	mut best_c1 := 0
	mut best_norm := -1.0
	for r1 in 0 .. 2 {
		for c1 in 0 .. 2 {
			mut n2 := 0.0
			for r0 in 0 .. 2 {
				for c0 in 0 .. 2 {
					v := w[(2 * r1 + r0) * 4 + (2 * c1 + c0)]
					n2 += v.re * v.re + v.im * v.im
				}
			}
			if n2 > best_norm {
				best_norm = n2
				best_r1 = r1
				best_c1 = c1
			}
		}
	}
	mut a0 := [
		w[(2 * best_r1 + 0) * 4 + (2 * best_c1 + 0)],
		w[(2 * best_r1 + 0) * 4 + (2 * best_c1 + 1)],
		w[(2 * best_r1 + 1) * 4 + (2 * best_c1 + 0)],
		w[(2 * best_r1 + 1) * 4 + (2 * best_c1 + 1)],
	]
	det0 := a0[0] * a0[3] - a0[1] * a0[2]
	mag0 := math.sqrt(det0.abs())
	if mag0 < 1e-12 {
		return error('vql.core: degenerate SU(2) tensor factor during KAK extraction')
	}
	ph0 := det0.angle() * 0.5
	scale0 := complex.complex(math.cos(-ph0) / mag0, math.sin(-ph0) / mag0)
	for i in 0 .. 4 {
		a0[i] = a0[i] * scale0
	}

	mut a1 := []complex.Complex{len: 4, init: c_zero()}
	for r1 in 0 .. 2 {
		for c1 in 0 .. 2 {
			mut acc := c_zero()
			for r0 in 0 .. 2 {
				for c0 in 0 .. 2 {
					acc = acc + a0[r0 * 2 + c0].conjugate() * w[(2 * r1 + r0) * 4 + (2 * c1 + c0)]
				}
			}
			a1[r1 * 2 + c1] = complex.complex(0.5 * acc.re, 0.5 * acc.im)
		}
	}
	return a0, a1
}

// kak_decompose_su4 decomposes an arbitrary `4 x 4` unitary matrix `u` into canonical Cartan KAK form.
pub fn kak_decompose_su4(u []complex.Complex) !KAKDecomposition {
	check_unitary_dim(u, 4, 'kak_decompose_su4')!
	det_u := det_4x4_c(u)
	global_phase := det_u.angle() * 0.25
	inv_gp := complex.complex(math.cos(-global_phase), math.sin(-global_phase))
	mut su4 := []complex.Complex{len: 16}
	for i in 0 .. 16 {
		su4[i] = u[i] * inv_gp
	}

	m := magic_basis_matrix()
	m_dag := mat_dag_c(m, 4)
	u_b := mat_mul_c(m_dag, mat_mul_c(su4, m, 4), 4)
	g := mat_mul_c(mat_transpose_c(u_b, 4), u_b, 4)

	o := simultaneous_diagonalize_symmetric_unitary(g)
	d2 := mat_mul_c(mat_transpose_c(o, 4), mat_mul_c(g, o, 4), 4)

	mut phi := []f64{len: 4}
	mut d := []complex.Complex{len: 16, init: c_zero()}
	mut d_dag := []complex.Complex{len: 16, init: c_zero()}
	mut phi_sum := 0.0
	for k in 0 .. 4 {
		ang := d2[k * 4 + k].angle() * 0.5
		phi[k] = ang
		phi_sum += ang
	}
	// Ensure det(D) == +1 by adjusting phi[3] by pi if det(D) == -1 (sum(phi_k) = pi mod 2*pi)
	if math.cos(phi_sum) < 0.0 {
		phi[3] += math.pi
	}
	for k in 0 .. 4 {
		v := complex.complex(math.cos(phi[k]), math.sin(phi[k]))
		d[k * 4 + k] = v
		d_dag[k * 4 + k] = v.conjugate()
	}

	mut k2 := mat_transpose_c(o, 4)
	mut k1 := mat_mul_c(u_b, mat_mul_c(o, d_dag, 4), 4)
	// Enforce real SO(4) on K1 (imaginary numerical noise < 1e-11)
	for idx in 0 .. 16 {
		k1[idx] = complex.complex(k1[idx].re, 0.0)
	}
	if det_4x4_c(k1).re < 0.0 {
		for r in 0 .. 4 {
			k1[r * 4 + 3] = complex.complex(-k1[r * 4 + 3].re, 0.0)
		}
		phi[3] += math.pi
	}

	// Ensure sum(phi_k) == 0 exactly (shifting phi[3] by 2*pi*m leaves D unchanged)
	s_phi := phi[0] + phi[1] + phi[2] + phi[3]
	phi[3] -= 2.0 * math.pi * math.round(s_phi / (2.0 * math.pi))

	// Solve phi_0 = cx - cy + cz, phi_1 = -cx + cy + cz, phi_2 = cx + cy - cz, phi_3 = -cx - cy - cz
	cx := 0.25 * (phi[0] - phi[1] + phi[2] - phi[3])
	cy := 0.25 * (-phi[0] + phi[1] + phi[2] - phi[3])
	cz := 0.25 * (phi[0] + phi[1] - phi[2] - phi[3])

	w_a := mat_mul_c(m, mat_mul_c(k1, m_dag, 4), 4)
	w_b := mat_mul_c(m, mat_mul_c(k2, m_dag, 4), 4)
	a0, a1 := extract_su2_tensor_factors(w_a)!
	b0, b1 := extract_su2_tensor_factors(w_b)!

	return KAKDecomposition{
		a0:           a0
		a1:           a1
		b0:           b0
		b1:           b1
		cx:           cx
		cy:           cy
		cz:           cz
		global_phase: global_phase
	}
}

// kak_to_circuit synthesizes a `KAKDecomposition` onto qubits `(q0, q1)` using at most 3 CNOT gates.
pub fn kak_to_circuit(kak KAKDecomposition, q0 int, q1 int) !Circuit {
	if q0 < 0 || q1 < 0 || q0 == q1 {
		return error('vql.core: kak_to_circuit requires distinct non-negative qubits')
	}
	num_qubits := if q0 > q1 { q0 + 1 } else { q1 + 1 }
	mut c := new_named_circuit('kak_synth', num_qubits, 0)!

	// Right-hand single-qubit rotations (applied first)
	eb0 := euler_zyz_from_unitary(kak.b0)!
	eb1 := euler_zyz_from_unitary(kak.b1)!
	for g in eb0.to_gates(q0)! {
		if g.kind != .id {
			c.add_gate(g)!
		}
	}
	for g in eb1.to_gates(q1)! {
		if g.kind != .id {
			c.add_gate(g)!
		}
	}

	// Entangling Cartan core exp(i (cx XX + cy YY + cz ZZ)) via Vatan-Williams optimal 3-CNOT circuit
	if math.abs(kak.cx) > 1e-12 || math.abs(kak.cy) > 1e-12 || math.abs(kak.cz) > 1e-12 {
		c.s(q1)!
		c.cx(q1, q0)!
		c.rz(q0, math.pi * 0.5 - 2.0 * kak.cz)!
		c.ry(q1, math.pi * 0.5 - 2.0 * kak.cx)!
		c.cx(q0, q1)!
		c.ry(q1, 2.0 * kak.cy - math.pi * 0.5)!
		c.cx(q1, q0)!
		c.sdg(q0)!
	}

	// Left-hand single-qubit rotations (applied last)
	ea0 := euler_zyz_from_unitary(kak.a0)!
	ea1 := euler_zyz_from_unitary(kak.a1)!
	for g in ea0.to_gates(q0)! {
		if g.kind != .id {
			c.add_gate(g)!
		}
	}
	for g in ea1.to_gates(q1)! {
		if g.kind != .id {
			c.add_gate(g)!
		}
	}
	return c
}
