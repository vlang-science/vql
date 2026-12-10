module sim

import math
import math.complex
import vql.core

// MpsConfig configures bond-dimension truncation and memory admission controls for `MatrixProductState`.
pub struct MpsConfig {
pub:
	max_bond_dim int              = 64
	svd_cutoff   f64              = 1e-12
	sim_cfg      SimulationConfig = SimulationConfig{}
}

// MatrixProductState represents an `n`-qubit quantum state as an open-boundary Matrix Product State
// in canonical little-endian qubit ordering (`site[q]` corresponds to qubit `q`).
pub struct MatrixProductState {
pub:
	num_qubits   int
	max_bond_dim int
	svd_cutoff   f64
pub mut:
	sites            [][]complex.Complex
	bond_dims        []int
	truncation_error f64
mut:
	prng SimPrng
}

// new_mps allocates a `|0...0>` MatrixProductState after running `check_mps_admission`.
pub fn new_mps(num_qubits int, mcfg MpsConfig) !MatrixProductState {
	check_mps_admission(num_qubits, mcfg.max_bond_dim, mcfg.sim_cfg)!
	mut sites := [][]complex.Complex{len: num_qubits}
	mut bond_dims := []int{len: num_qubits + 1, init: 1}
	c0 := complex.complex(0.0, 0.0)
	c1 := complex.complex(1.0, 0.0)
	for q in 0 .. num_qubits {
		// Shape: (1, 2, 1) -> [|0>, |1>]
		sites[q] = [c1, c0]
	}
	return MatrixProductState{
		num_qubits:       num_qubits
		max_bond_dim:     mcfg.max_bond_dim
		svd_cutoff:       mcfg.svd_cutoff
		sites:            sites
		bond_dims:        bond_dims
		truncation_error: 0.0
		prng:             new_sim_prng(mcfg.sim_cfg)!
	}
}

struct ComplexSvd {
	u    []complex.Complex
	s    []f64
	vt   []complex.Complex
	rows int
	cols int
	rank int
}

fn conj_transpose_mat(a []complex.Complex, rows int, cols int) []complex.Complex {
	mut out := []complex.Complex{len: rows * cols}
	for r in 0 .. rows {
		for c in 0 .. cols {
			out[c * rows + r] = a[r * cols + c].conjugate()
		}
	}
	return out
}

fn jacobi_svd_tall(a []complex.Complex, m int, n int) ComplexSvd {
	// One-sided complex Jacobi SVD for m >= n: A = U * diag(s) * V^\dagger
	mut w := a.clone()
	mut v := []complex.Complex{len: n * n, init: complex.complex(0.0, 0.0)}
	for i in 0 .. n {
		v[i * n + i] = complex.complex(1.0, 0.0)
	}

	max_sweeps := 40
	for _ in 0 .. max_sweeps {
		mut converged := true
		for p in 0 .. n {
			for q in p + 1 .. n {
				mut alpha := 0.0
				mut beta := 0.0
				mut gamma := complex.complex(0.0, 0.0)
				for i in 0 .. m {
					wp := w[i * n + p]
					wq := w[i * n + q]
					alpha += wp.re * wp.re + wp.im * wp.im
					beta += wq.re * wq.re + wq.im * wq.im
					gamma = gamma + wp.conjugate() * wq
				}
				r := gamma.abs()
				thresh := 1e-13 * math.sqrt(alpha * beta)
				if r <= 1e-15 || r <= thresh {
					continue
				}
				converged = false
				tau := (beta - alpha) / (2.0 * r)
				t := if tau >= 0.0 {
					-1.0 / (tau + math.sqrt(1.0 + tau * tau))
				} else {
					1.0 / (-tau + math.sqrt(1.0 + tau * tau))
				}
				c := 1.0 / math.sqrt(1.0 + t * t)
				s := t * c
				ep_re := gamma.re / r
				ep_im := gamma.im / r
				v_rot := complex.complex(s * ep_re, s * ep_im)
				v_conj := v_rot.conjugate()

				for i in 0 .. m {
					wip := w[i * n + p]
					wiq := w[i * n + q]
					w[i * n + p] = complex.complex(c * wip.re, c * wip.im) + v_conj * wiq
					w[i * n + q] = complex.complex(c * wiq.re, c * wiq.im) - v_rot * wip
				}
				for i in 0 .. n {
					vip := v[i * n + p]
					viq := v[i * n + q]
					v[i * n + p] = complex.complex(c * vip.re, c * vip.im) + v_conj * viq
					v[i * n + q] = complex.complex(c * viq.re, c * viq.im) - v_rot * vip
				}
			}
		}
		if converged {
			break
		}
	}

	mut norms := []f64{len: n}
	mut order := []int{len: n}
	for j in 0 .. n {
		mut sq := 0.0
		for i in 0 .. m {
			val := w[i * n + j]
			sq += val.re * val.re + val.im * val.im
		}
		norms[j] = math.sqrt(sq)
		order[j] = j
	}
	// Sort singular values descending
	for i in 0 .. n {
		mut best := i
		for j in i + 1 .. n {
			if norms[order[j]] > norms[order[best]] {
				best = j
			}
		}
		tmp := order[i]
		order[i] = order[best]
		order[best] = tmp
	}

	mut u := []complex.Complex{len: m * n, init: complex.complex(0.0, 0.0)}
	mut s_vals := []f64{len: n}
	mut vt := []complex.Complex{len: n * n, init: complex.complex(0.0, 0.0)}
	for k, col in order {
		sig := norms[col]
		s_vals[k] = sig
		if sig > 1e-15 {
			inv := 1.0 / sig
			for i in 0 .. m {
				val := w[i * n + col]
				u[i * n + k] = complex.complex(val.re * inv, val.im * inv)
			}
		}
		for i in 0 .. n {
			vt[k * n + i] = v[i * n + col].conjugate()
		}
	}
	return ComplexSvd{
		u:    u
		s:    s_vals
		vt:   vt
		rows: m
		cols: n
		rank: n
	}
}

fn jacobi_svd(a []complex.Complex, rows int, cols int) ComplexSvd {
	if rows >= cols {
		return jacobi_svd_tall(a, rows, cols)
	}
	// A = (A^\dagger)^\dagger -> transpose conjugate to tall, then swap U and V^\dagger
	at := conj_transpose_mat(a, rows, cols)
	svd_t := jacobi_svd_tall(at, cols, rows)
	// A^\dagger = U_t S V_t^\dagger => A = V_t S U_t^\dagger
	return ComplexSvd{
		u:    conj_transpose_mat(svd_t.vt, svd_t.rank, rows)
		s:    svd_t.s
		vt:   conj_transpose_mat(svd_t.u, cols, svd_t.rank)
		rows: rows
		cols: cols
		rank: svd_t.rank
	}
}

// apply_single_qubit_gate contracts a 1-qubit gate matrix onto MPS site `q`.
fn (mut mps MatrixProductState) apply_single_qubit_gate(g core.Gate) ! {
	q := g.targets[0]
	if q < 0 || q >= mps.num_qubits {
		return error('vql.sim: MPS gate qubit ${q} out of range [0, ${mps.num_qubits - 1}]')
	}
	u := g.matrix()!
	chi_l := mps.bond_dims[q]
	chi_r := mps.bond_dims[q + 1]
	site := mps.sites[q]
	mut next := []complex.Complex{len: site.len}
	for l in 0 .. chi_l {
		for r in 0 .. chi_r {
			a0 := site[(l * 2 + 0) * chi_r + r]
			a1 := site[(l * 2 + 1) * chi_r + r]
			next[(l * 2 + 0) * chi_r + r] = u[0] * a0 + u[1] * a1
			next[(l * 2 + 1) * chi_r + r] = u[2] * a0 + u[3] * a1
		}
	}
	mps.sites[q] = next
}

fn (mut mps MatrixProductState) apply_adjacent_2q_matrix(left_q int, mat []complex.Complex, left_is_t0 bool) {
	chi_l := mps.bond_dims[left_q]
	chi_m := mps.bond_dims[left_q + 1]
	chi_r := mps.bond_dims[left_q + 2]
	s_l := mps.sites[left_q]
	s_r := mps.sites[left_q + 1]

	// Contract into theta[l, p0, p1, r] where p0 is physical index of left_q, p1 of left_q+1
	c0 := complex.complex(0.0, 0.0)
	mut theta := []complex.Complex{len: 4 * chi_l * chi_r, init: c0}
	for l in 0 .. chi_l {
		for p0 in 0 .. 2 {
			for m in 0 .. chi_m {
				al := s_l[(l * 2 + p0) * chi_m + m]
				if al.re == 0.0 && al.im == 0.0 {
					continue
				}
				for p1 in 0 .. 2 {
					for r in 0 .. chi_r {
						ar := s_r[(m * 2 + p1) * chi_r + r]
						idx := ((l * 2 + p0) * 2 + p1) * chi_r + r
						theta[idx] = theta[idx] + al * ar
					}
				}
			}
		}
	}

	// Apply 4x4 gate matrix and reshape into M of shape (2*chi_l) x (2*chi_r)
	rows := 2 * chi_l
	cols := 2 * chi_r
	mut m_mat := []complex.Complex{len: rows * cols, init: c0}
	for l in 0 .. chi_l {
		for r in 0 .. chi_r {
			mut vec_in := [4]complex.Complex{}
			for p0 in 0 .. 2 {
				for p1 in 0 .. 2 {
					local_idx := if left_is_t0 { p0 + 2 * p1 } else { p1 + 2 * p0 }
					vec_in[local_idx] = theta[((l * 2 + p0) * 2 + p1) * chi_r + r]
				}
			}
			for out_p0 in 0 .. 2 {
				for out_p1 in 0 .. 2 {
					out_local := if left_is_t0 { out_p0 + 2 * out_p1 } else { out_p1 + 2 * out_p0 }
					mut acc := c0
					row_off := out_local * 4
					for in_local in 0 .. 4 {
						acc = acc + mat[row_off + in_local] * vec_in[in_local]
					}
					m_row := l * 2 + out_p0
					m_col := out_p1 * chi_r + r
					m_mat[m_row * cols + m_col] = acc
				}
			}
		}
	}

	svd := jacobi_svd(m_mat, rows, cols)
	mut kept := 0
	mut dropped_sq := 0.0
	for k in 0 .. svd.rank {
		sv_val := svd.s[k]
		if k < mps.max_bond_dim && (k == 0 || sv_val >= mps.svd_cutoff) {
			kept++
		} else {
			dropped_sq += sv_val * sv_val
		}
	}
	if kept == 0 {
		kept = 1
	}
	mps.truncation_error += dropped_sq

	// Left site: (chi_l, 2, kept) from U[:, 0..kept]
	mut new_sl := []complex.Complex{len: chi_l * 2 * kept}
	for l in 0 .. chi_l {
		for p0 in 0 .. 2 {
			m_row := l * 2 + p0
			for k in 0 .. kept {
				new_sl[(l * 2 + p0) * kept + k] = svd.u[m_row * svd.rank + k]
			}
		}
	}

	// Right site: (kept, 2, chi_r) from diag(s) * Vt[0..kept, :]
	mut new_sr := []complex.Complex{len: kept * 2 * chi_r}
	for k in 0 .. kept {
		sk := svd.s[k]
		for p1 in 0 .. 2 {
			for r in 0 .. chi_r {
				m_col := p1 * chi_r + r
				vval := svd.vt[k * cols + m_col]
				new_sr[(k * 2 + p1) * chi_r + r] = complex.complex(sk * vval.re, sk * vval.im)
			}
		}
	}

	mps.sites[left_q] = new_sl
	mps.sites[left_q + 1] = new_sr
	mps.bond_dims[left_q + 1] = kept
	if dropped_sq > 1e-24 {
		// Re-normalize exact global state norm after truncation
		mut id_str := 'I'.repeat(mps.num_qubits)
		nsq := mps.expectation_pauli(id_str) or { 1.0 }
		if nsq > 0.0 && math.abs(nsq - 1.0) > 1e-12 {
			inv_n := 1.0 / math.sqrt(nsq)
			for idx in 0 .. mps.sites[left_q + 1].len {
				v := mps.sites[left_q + 1][idx]
				mps.sites[left_q + 1][idx] = complex.complex(v.re * inv_n, v.im * inv_n)
			}
		}
	}
}

fn (mut mps MatrixProductState) apply_two_qubit_gate(g core.Gate) ! {
	q0 := g.targets[0]
	q1 := g.targets[1]
	if q0 < 0 || q0 >= mps.num_qubits || q1 < 0 || q1 >= mps.num_qubits {
		return error('vql.sim: MPS 2-qubit gate targets (${q0}, ${q1}) out of range [0, ${mps.num_qubits - 1}]')
	}
	mat := g.matrix()!
	if math.abs(q0 - q1) == 1 {
		left_q := if q0 < q1 { q0 } else { q1 }
		mps.apply_adjacent_2q_matrix(left_q, mat, q0 < q1)
		return
	}

	// Route via adjacent SWAPs to bring `a` next to `b`
	swap_mat := (core.gate_swap(0, 1)!).matrix()!
	a := if q0 < q1 { q0 } else { q1 }
	b := if q0 < q1 { q1 } else { q0 }
	for pos in a .. b - 1 {
		mps.apply_adjacent_2q_matrix(pos, swap_mat, true)
	}
	mps.apply_adjacent_2q_matrix(b - 1, mat, q0 < q1)
	for pos := b - 2; pos >= a; pos-- {
		mps.apply_adjacent_2q_matrix(pos, swap_mat, true)
	}
}

// apply_gate applies any 1-, 2-, or 3-qubit `core.Gate` to the MPS (`CCX` is decomposed into 1q/2q Clifford+T gates).
pub fn (mut mps MatrixProductState) apply_gate(g core.Gate) ! {
	if g.targets.len != g.arity() {
		return error('vql.sim: gate ${g.name()} requires ${g.arity()} targets')
	}
	if g.arity() == 1 {
		mps.apply_single_qubit_gate(g)!
		return
	}
	if g.arity() == 2 {
		mps.apply_two_qubit_gate(g)!
		return
	}
	if g.kind == .ccx {
		c0 := g.targets[0]
		c1 := g.targets[1]
		t := g.targets[2]
		// Standard 6-CNOT exact Toffoli decomposition
		for sub in [
			core.gate_h(t)!,
			core.gate_cx(c1, t)!,
			core.gate_tdg(t)!,
			core.gate_cx(c0, t)!,
			core.gate_t(t)!,
			core.gate_cx(c1, t)!,
			core.gate_tdg(t)!,
			core.gate_cx(c0, t)!,
			core.gate_t(c1)!,
			core.gate_t(t)!,
			core.gate_h(t)!,
			core.gate_cx(c0, c1)!,
			core.gate_t(c0)!,
			core.gate_tdg(c1)!,
			core.gate_cx(c0, c1)!,
		] {
			mps.apply_gate(sub)!
		}
		return
	}
	return error('vql.sim: unsupported gate arity ${g.arity()} in MPS simulator')
}

fn single_pauli_matrix_char(ch u8) ![]complex.Complex {
	c0 := complex.complex(0.0, 0.0)
	c1 := complex.complex(1.0, 0.0)
	return match ch {
		`I`, `i` { [c1, c0, c0, c1] }
		`X`, `x` { [c0, c1, c1, c0] }
		`Y`, `y` { [c0, complex.complex(0.0, -1.0), complex.complex(0.0, 1.0), c0] }
		`Z`, `z` { [c1, c0, c0, complex.complex(-1.0, 0.0)] }
		else { error('vql.sim: invalid Pauli character "${rune(ch)}"') }
	}
}

// expectation_pauli computes `<psi | P | psi>` in $O(n \chi^3)$ time where `pauli_str[q]` acts on qubit `q`.
pub fn (mps MatrixProductState) expectation_pauli(pauli_str string) !f64 {
	if pauli_str.len != mps.num_qubits {
		return error('vql.sim: Pauli string length ${pauli_str.len} != ${mps.num_qubits}')
	}
	c0 := complex.complex(0.0, 0.0)
	mut env := [complex.complex(1.0, 0.0)]
	for q in 0 .. mps.num_qubits {
		pop := single_pauli_matrix_char(pauli_str[q])!
		chi_l := mps.bond_dims[q]
		chi_r := mps.bond_dims[q + 1]
		site := mps.sites[q]

		// tmp[l', p', r] = sum_l env[l', l] * sum_p pop[p', p] * site[l, p, r]
		mut pa := []complex.Complex{len: chi_l * 2 * chi_r, init: c0}
		for l in 0 .. chi_l {
			for p_out in 0 .. 2 {
				for r in 0 .. chi_r {
					a0 := site[(l * 2 + 0) * chi_r + r]
					a1 := site[(l * 2 + 1) * chi_r + r]
					pa[(l * 2 + p_out) * chi_r + r] = pop[p_out * 2 + 0] * a0 + pop[p_out * 2 + 1] * a1
				}
			}
		}

		mut env_pa := []complex.Complex{len: chi_l * 2 * chi_r, init: c0}
		for lp in 0 .. chi_l {
			for l in 0 .. chi_l {
				el := env[lp * chi_l + l]
				if el.re == 0.0 && el.im == 0.0 {
					continue
				}
				for p in 0 .. 2 {
					for r in 0 .. chi_r {
						idx := (lp * 2 + p) * chi_r + r
						env_pa[idx] = env_pa[idx] + el * pa[(l * 2 + p) * chi_r + r]
					}
				}
			}
		}

		mut next_env := []complex.Complex{len: chi_r * chi_r, init: c0}
		for lp in 0 .. chi_l {
			for p in 0 .. 2 {
				for rp in 0 .. chi_r {
					ac := site[(lp * 2 + p) * chi_r + rp].conjugate()
					if ac.re == 0.0 && ac.im == 0.0 {
						continue
					}
					for r in 0 .. chi_r {
						next_env[rp * chi_r + r] = next_env[rp * chi_r + r] + ac * env_pa[(lp * 2 + p) * chi_r + r]
					}
				}
			}
		}
		env = next_env.clone()
	}
	return env[0].re
}

// apply_circuit executes unitary operations of `circ` on the MPS (rejects mid-circuit measurement/reset).
pub fn (mut mps MatrixProductState) apply_circuit(circ core.Circuit) ! {
	if circ.num_qubits != mps.num_qubits {
		return error('vql.sim: circuit has ${circ.num_qubits} qubits, MPS has ${mps.num_qubits}')
	}
	for op in circ.ops {
		match op.kind {
			.gate {
				mps.apply_gate(op.gate)!
			}
			.barrier {}
			.measure, .reset {
				return error('vql.sim: MPS circuit replay does not support mid-circuit measure/reset; use mps.sample(shots) after gates')
			}
		}
	}
}

// simulate_mps initializes `|0...0>`, executes `circ`, and returns the resulting `MatrixProductState`.
pub fn simulate_mps(circ core.Circuit, mcfg MpsConfig) !MatrixProductState {
	mut mps := new_mps(circ.num_qubits, mcfg)!
	mps.apply_circuit(circ)!
	return mps
}

// sample draws `shots` exact computational-basis bitstrings (`q_{n-1}...q_0`) in $O(n \chi^2)$ per shot.
pub fn (mut mps MatrixProductState) sample(shots int) !map[string]int {
	if shots <= 0 {
		return error('vql.sim: MPS shots must be positive, got ${shots}')
	}
	n := mps.num_qubits
	c0 := complex.complex(0.0, 0.0)
	// Precompute right-environment transfer matrices R[q] of shape (chi_q, chi_q)
	mut right_envs := [][]complex.Complex{len: n + 1}
	right_envs[n] = [complex.complex(1.0, 0.0)]
	for q := n - 1; q >= 0; q-- {
		chi_l := mps.bond_dims[q]
		chi_r := mps.bond_dims[q + 1]
		site := mps.sites[q]
		r_next := right_envs[q + 1]
		mut r_cur := []complex.Complex{len: chi_l * chi_l, init: c0}
		for p in 0 .. 2 {
			// tmp[l, rp] = sum_r site[l, p, r] * r_next[rp, r] (or A_r * R_next)
			mut ar := []complex.Complex{len: chi_l * chi_r, init: c0}
			for l in 0 .. chi_l {
				for rp in 0 .. chi_r {
					mut acc := c0
					for r in 0 .. chi_r {
						acc = acc + r_next[rp * chi_r + r] * site[(l * 2 + p) * chi_r + r]
					}
					ar[l * chi_r + rp] = acc
				}
			}
			for lp in 0 .. chi_l {
				for l in 0 .. chi_l {
					mut acc := c0
					for rp in 0 .. chi_r {
						acc = acc + site[(lp * 2 + p) * chi_r + rp].conjugate() * ar[l * chi_r + rp]
					}
					r_cur[lp * chi_l + l] = r_cur[lp * chi_l + l] + acc
				}
			}
		}
		right_envs[q] = r_cur
	}

	mut counts := map[string]int{}
	for _ in 0 .. shots {
		mut left_vec := [complex.complex(1.0, 0.0)]
		mut chars := []u8{len: n}
		for q in 0 .. n {
			chi_l := mps.bond_dims[q]
			chi_r := mps.bond_dims[q + 1]
			site := mps.sites[q]
			r_env := right_envs[q + 1]

			mut w0 := []complex.Complex{len: chi_r, init: c0}
			mut w1 := []complex.Complex{len: chi_r, init: c0}
			for l in 0 .. chi_l {
				vl := left_vec[l]
				for r in 0 .. chi_r {
					w0[r] = w0[r] + vl * site[(l * 2 + 0) * chi_r + r]
					w1[r] = w1[r] + vl * site[(l * 2 + 1) * chi_r + r]
				}
			}

			mut p0 := 0.0
			mut p1 := 0.0
			for rp in 0 .. chi_r {
				for r in 0 .. chi_r {
					re_val := r_env[rp * chi_r + r]
					p0 += (w0[rp].conjugate() * re_val * w0[r]).re
					p1 += (w1[rp].conjugate() * re_val * w1[r]).re
				}
			}
			if p0 < 0.0 {
				p0 = 0.0
			}
			if p1 < 0.0 {
				p1 = 0.0
			}
			tot := p0 + p1
			p1_norm := if tot > 0.0 { p1 / tot } else { 0.5 }
			bit := if mps.prng.next_f64() < p1_norm { 1 } else { 0 }
			chars[n - 1 - q] = if bit == 1 { `1` } else { `0` }

			chosen_p := if bit == 1 { p1 } else { p0 }
			inv_s := if chosen_p > 0.0 { 1.0 / math.sqrt(chosen_p) } else { 1.0 }
			chosen_w := if bit == 1 { w1 } else { w0 }
			mut next_v := []complex.Complex{len: chi_r}
			for r in 0 .. chi_r {
				next_v[r] = complex.complex(chosen_w[r].re * inv_s, chosen_w[r].im * inv_s)
			}
			left_vec = next_v.clone()
		}
		label := chars.bytestr()
		counts[label] = (counts[label] or { 0 }) + 1
	}
	return counts
}

// to_statevector expands the MPS into a dense `StateVector` after checking `check_statevector_admission`.
pub fn (mps MatrixProductState) to_statevector(cfg SimulationConfig) !StateVector {
	check_statevector_admission(mps.num_qubits, cfg)!
	n := mps.num_qubits
	dim := 1 << n
	mut amps := []complex.Complex{len: dim}
	c0 := complex.complex(0.0, 0.0)
	for basis in 0 .. dim {
		mut vec := [complex.complex(1.0, 0.0)]
		for q in 0 .. n {
			p := (basis >> q) & 1
			chi_l := mps.bond_dims[q]
			chi_r := mps.bond_dims[q + 1]
			site := mps.sites[q]
			mut next := []complex.Complex{len: chi_r, init: c0}
			for l in 0 .. chi_l {
				vl := vec[l]
				for r in 0 .. chi_r {
					next[r] = next[r] + vl * site[(l * 2 + p) * chi_r + r]
				}
			}
			vec = next.clone()
		}
		amps[basis] = vec[0]
	}
	mut sv := new_statevector_from_amplitudes(n, amps, cfg)!
	return sv
}
