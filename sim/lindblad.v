module sim

import math
import math.complex

// LindbladJumpOp represents a Lindblad collapse operator `L_k` with non-negative decay rate `rate >= 0`.
pub struct LindbladJumpOp {
pub:
	rate f64
	op   []complex.Complex
}

// build_single_qubit_operator embeds a `2x2` row-major operator onto `qubit` inside an `n`-qubit `2^n x 2^n` matrix.
pub fn build_single_qubit_operator(num_qubits int, qubit int, op2x2 []complex.Complex) ![]complex.Complex {
	if num_qubits <= 0 || num_qubits > max_density_matrix_slice_qubits {
		return error('vql.sim: Lindblad num_qubits=${num_qubits} outside [1, ${max_density_matrix_slice_qubits}]')
	}
	if qubit < 0 || qubit >= num_qubits {
		return error('vql.sim: qubit ${qubit} out of range [0, ${num_qubits - 1}]')
	}
	if op2x2.len != 4 {
		return error('vql.sim: expected 4 entries for 2x2 operator, got ${op2x2.len}')
	}
	dim := 1 << num_qubits
	mask := 1 << qubit
	mut out := []complex.Complex{len: dim * dim, init: complex.complex(0.0, 0.0)}
	for r in 0 .. dim {
		br := if (r & mask) != 0 { 1 } else { 0 }
		base_r := r & ~mask
		for c_bit in 0 .. 2 {
			col := base_r | (c_bit << qubit)
			out[r * dim + col] = op2x2[br * 2 + c_bit]
		}
	}
	return out
}

// lindblad_damping_op constructs a T1 amplitude-damping jump operator `L = |0><1|` on `qubit` with rate `gamma`
// (yielding excited-state decay `rho_{11}(t) = rho_{11}(0) * exp(-gamma * t)`).
pub fn lindblad_damping_op(num_qubits int, qubit int, gamma f64) !LindbladJumpOp {
	if math.is_nan(gamma) || math.is_inf(gamma, 0) || gamma < 0.0 {
		return error('vql.sim: Lindblad damping rate must be finite and >= 0, got ${gamma}')
	}
	c0 := complex.complex(0.0, 0.0)
	c1 := complex.complex(1.0, 0.0)
	op := build_single_qubit_operator(num_qubits, qubit, [c0, c1, c0, c0])!
	return LindbladJumpOp{
		rate: gamma
		op:   op
	}
}

// lindblad_dephasing_op constructs a pure-dephasing jump operator `L = Z / sqrt(2)` on `qubit` with rate `gamma`
// (yielding off-diagonal coherence decay `rho_{01}(t) = rho_{01}(0) * exp(-gamma * t)`).
pub fn lindblad_dephasing_op(num_qubits int, qubit int, gamma f64) !LindbladJumpOp {
	if math.is_nan(gamma) || math.is_inf(gamma, 0) || gamma < 0.0 {
		return error('vql.sim: Lindblad dephasing rate must be finite and >= 0, got ${gamma}')
	}
	s := 1.0 / math.sqrt2
	c0 := complex.complex(0.0, 0.0)
	op := build_single_qubit_operator(num_qubits, qubit, [
		complex.complex(s, 0.0),
		c0,
		c0,
		complex.complex(-s, 0.0),
	])!
	return LindbladJumpOp{
		rate: gamma
		op:   op
	}
}

@[direct_array_access]
fn mat_mul_dim(a []complex.Complex, b []complex.Complex, dim int, mut out []complex.Complex) {
	mut ap := unsafe { &complex.Complex(a.data) }
	mut bp := unsafe { &complex.Complex(b.data) }
	mut op := unsafe { &complex.Complex(out.data) }
	for i in 0 .. dim {
		row_off := i * dim
		for j in 0 .. dim {
			unsafe {
				op[row_off + j] = complex.Complex{
					re: 0.0
					im: 0.0
				}
			}
		}
		for k in 0 .. dim {
			unsafe {
				aik := ap[row_off + k]
				if aik.re == 0.0 && aik.im == 0.0 {
					continue
				}
				k_off := k * dim
				for j in 0 .. dim {
					bkj := bp[k_off + j]
					op[row_off + j].re += aik.re * bkj.re - aik.im * bkj.im
					op[row_off + j].im += aik.re * bkj.im + aik.im * bkj.re
				}
			}
		}
	}
}

@[direct_array_access]
fn lindblad_rhs(h_eff []complex.Complex, h_eff_dag []complex.Complex, jumps []LindbladJumpOp, jump_dags [][]complex.Complex, rho []complex.Complex, dim int, mut out []complex.Complex, mut work1 []complex.Complex, mut work2 []complex.Complex) {
	// out = H_eff * rho + rho * H_eff^\dagger
	mat_mul_dim(h_eff, rho, dim, mut out)
	mat_mul_dim(rho, h_eff_dag, dim, mut work1)
	n2 := dim * dim
	for idx in 0 .. n2 {
		out[idx].re += work1[idx].re
		out[idx].im += work1[idx].im
	}
	// + sum_k gamma_k * (L_k * rho * L_k^\dagger)
	for k, jump in jumps {
		if jump.rate == 0.0 {
			continue
		}
		mat_mul_dim(jump.op, rho, dim, mut work1)
		mat_mul_dim(work1, jump_dags[k], dim, mut work2)
		g := jump.rate
		for idx in 0 .. n2 {
			out[idx].re += g * work2[idx].re
			out[idx].im += g * work2[idx].im
		}
	}
}

// lindblad_evolve integrates the Lindblad master equation
// `d rho / dt = -i [H, rho] + sum_k gamma_k (L_k rho L_k^\dagger - 0.5 {L_k^\dagger L_k, rho})`
// over `[0, total_time]` in `steps` uniform fourth-order Runge-Kutta (RK4) steps.
@[direct_array_access]
pub fn lindblad_evolve(initial DensityMatrix, hamiltonian []complex.Complex, jumps []LindbladJumpOp, total_time f64, steps int, cfg SimulationConfig) !DensityMatrix {
	n := initial.num_qubits
	if n <= 0 || n > max_density_matrix_slice_qubits {
		return error('vql.sim: invalid DensityMatrix num_qubits=${n}')
	}
	dim := 1 << n
	n2 := dim * dim
	if initial.dim != dim || initial.data.len != n2 {
		return error('vql.sim: DensityMatrix dimension mismatch')
	}
	if hamiltonian.len != n2 {
		return error('vql.sim: Hamiltonian expected ${n2} entries, got ${hamiltonian.len}')
	}
	if math.is_nan(total_time) || math.is_inf(total_time, 0) || total_time < 0.0 {
		return error('vql.sim: total_time must be finite and non-negative, got ${total_time}')
	}
	if steps <= 0 {
		return error('vql.sim: steps must be positive, got ${steps}')
	}

	// Verify Hermiticity of H
	for r in 0 .. dim {
		if math.abs(hamiltonian[r * dim + r].im) > 1e-9 {
			return error('vql.sim: Hamiltonian diagonal (${r}, ${r}) must be real')
		}
		for c in r + 1 .. dim {
			a := hamiltonian[r * dim + c]
			b := hamiltonian[c * dim + r]
			if math.abs(a.re - b.re) > 1e-9 || math.abs(a.im + b.im) > 1e-9 {
				return error('vql.sim: Hamiltonian is not Hermitian at (${r}, ${c})')
			}
		}
	}

	// Verify OOM bounds including RK4 scratch matrices (7 matrices of size dim x dim)
	dm_bytes := estimate_density_matrix_bytes(n)!
	limit := effective_memory_limit(cfg)
	if dm_bytes > i64(9223372036854775807) / 8 || limit <= 0 || dm_bytes * 8 > limit {
		return error('vql.sim: Lindblad RK4 workspace (${dm_bytes * 8} bytes) exceeds memory limit ${limit} bytes')
	}

	for k, jump in jumps {
		if math.is_nan(jump.rate) || math.is_inf(jump.rate, 0) || jump.rate < 0.0 {
			return error('vql.sim: jump[${k}] rate must be finite and >= 0, got ${jump.rate}')
		}
		if jump.op.len != n2 {
			return error('vql.sim: jump[${k}] expected ${n2} entries, got ${jump.op.len}')
		}
	}

	if total_time == 0.0 {
		return new_density_matrix_from_data(n, initial.data, cfg)
	}

	// Precompute H_eff = -i H - 0.5 * sum_k gamma_k L_k^\dagger L_k and L_k^\dagger
	mut h_eff := []complex.Complex{len: n2}
	for idx in 0 .. n2 {
		h_entry := hamiltonian[idx]
		// -i * (re + i im) = im - i * re
		h_eff[idx] = complex.complex(h_entry.im, -h_entry.re)
	}

	mut jump_dags := [][]complex.Complex{len: jumps.len}
	mut ld_l := []complex.Complex{len: n2}
	for k, jump in jumps {
		mut ldag := []complex.Complex{len: n2}
		for r in 0 .. dim {
			for c in 0 .. dim {
				ldag[c * dim + r] = jump.op[r * dim + c].conjugate()
			}
		}
		jump_dags[k] = ldag
		if jump.rate > 0.0 {
			mat_mul_dim(ldag, jump.op, dim, mut ld_l)
			half_g := 0.5 * jump.rate
			for idx in 0 .. n2 {
				h_eff[idx].re -= half_g * ld_l[idx].re
				h_eff[idx].im -= half_g * ld_l[idx].im
			}
		}
	}

	mut h_eff_dag := []complex.Complex{len: n2}
	for r in 0 .. dim {
		for c in 0 .. dim {
			h_eff_dag[c * dim + r] = h_eff[r * dim + c].conjugate()
		}
	}

	mut rho := initial.data.clone()
	mut k1 := []complex.Complex{len: n2}
	mut k2 := []complex.Complex{len: n2}
	mut k3 := []complex.Complex{len: n2}
	mut k4 := []complex.Complex{len: n2}
	mut tmp := []complex.Complex{len: n2}
	mut work1 := []complex.Complex{len: n2}
	mut work2 := []complex.Complex{len: n2}

	dt := total_time / f64(steps)
	half_dt := 0.5 * dt
	sixth_dt := dt / 6.0

	for _ in 0 .. steps {
		lindblad_rhs(h_eff, h_eff_dag, jumps, jump_dags, rho, dim, mut k1, mut work1, mut work2)

		for i in 0 .. n2 {
			tmp[i].re = rho[i].re + half_dt * k1[i].re
			tmp[i].im = rho[i].im + half_dt * k1[i].im
		}
		lindblad_rhs(h_eff, h_eff_dag, jumps, jump_dags, tmp, dim, mut k2, mut work1, mut work2)

		for i in 0 .. n2 {
			tmp[i].re = rho[i].re + half_dt * k2[i].re
			tmp[i].im = rho[i].im + half_dt * k2[i].im
		}
		lindblad_rhs(h_eff, h_eff_dag, jumps, jump_dags, tmp, dim, mut k3, mut work1, mut work2)

		for i in 0 .. n2 {
			tmp[i].re = rho[i].re + dt * k3[i].re
			tmp[i].im = rho[i].im + dt * k3[i].im
		}
		lindblad_rhs(h_eff, h_eff_dag, jumps, jump_dags, tmp, dim, mut k4, mut work1, mut work2)

		for i in 0 .. n2 {
			rho[i].re += sixth_dt * (k1[i].re + 2.0 * k2[i].re + 2.0 * k3[i].re + k4[i].re)
			rho[i].im += sixth_dt * (k1[i].im + 2.0 * k2[i].im + 2.0 * k3[i].im + k4[i].im)
		}
	}

	return new_density_matrix_from_data(n, rho, cfg)
}
