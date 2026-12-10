module sim

import math
import math.complex
import vql.core

// DensityMatrix represents an `n`-qubit mixed quantum state `rho` of dimension `2^n x 2^n` (row-major, little-endian).
pub struct DensityMatrix {
pub:
	num_qubits int
	dim        int
pub mut:
	data []complex.Complex
}

// KrausChannel represents a completely positive trace-preserving (CPTP) noise map `{K_i}` acting on `num_qubits` target qubits.
pub struct KrausChannel {
pub:
	name       string
	num_qubits int
	operators  [][]complex.Complex
}

// new_density_matrix allocates `|0...0><0...0|` after checking `16 * 4^n` memory admission limits.
pub fn new_density_matrix(num_qubits int, cfg SimulationConfig) !DensityMatrix {
	if num_qubits <= 0 {
		return error('vql.sim: num_qubits must be positive, got ${num_qubits}')
	}
	check_density_matrix_admission(num_qubits, cfg)!
	dim := int(i64(1) << u64(num_qubits))
	mut data := []complex.Complex{len: dim * dim, init: complex.complex(0.0, 0.0)}
	data[0] = complex.complex(1.0, 0.0)
	return DensityMatrix{
		num_qubits: num_qubits
		dim:        dim
		data:       data
	}
}

// density_matrix_from_statevector constructs the pure-state density matrix `rho = |psi><psi|`.
pub fn density_matrix_from_statevector(sv StateVector, cfg SimulationConfig) !DensityMatrix {
	check_density_matrix_admission(sv.num_qubits, cfg)!
	dim := sv.amplitudes.len
	mut data := []complex.Complex{len: dim * dim}
	for r in 0 .. dim {
		ar := sv.amplitudes[r]
		for c in 0 .. dim {
			data[r * dim + c] = ar * sv.amplitudes[c].conjugate()
		}
	}
	return DensityMatrix{
		num_qubits: sv.num_qubits
		dim:        dim
		data:       data
	}
}

// new_density_matrix_from_data creates a DensityMatrix from explicit `dim x dim` row-major complex entries.
pub fn new_density_matrix_from_data(num_qubits int, data []complex.Complex, cfg SimulationConfig) !DensityMatrix {
	if num_qubits <= 0 {
		return error('vql.sim: num_qubits must be positive, got ${num_qubits}')
	}
	check_density_matrix_admission(num_qubits, cfg)!
	dim := int(i64(1) << u64(num_qubits))
	if data.len != dim * dim {
		return error('vql.sim: expected ${dim * dim} entries for ${num_qubits}-qubit density matrix, got ${data.len}')
	}
	return DensityMatrix{
		num_qubits: num_qubits
		dim:        dim
		data:       data.clone()
	}
}

// get returns entry `rho[row, col]`.
pub fn (dm DensityMatrix) get(row int, col int) complex.Complex {
	return dm.data[row * dm.dim + col]
}

// set assigns `rho[row, col] = val`.
pub fn (mut dm DensityMatrix) set(row int, col int, val complex.Complex) {
	dm.data[row * dm.dim + col] = val
}

// trace returns `Tr(rho) = sum_i rho[i, i]`.
pub fn (dm DensityMatrix) trace() complex.Complex {
	mut acc := complex.complex(0.0, 0.0)
	for i in 0 .. dm.dim {
		acc = acc + dm.data[i * dm.dim + i]
	}
	return acc
}

// is_hermitian checks whether `|rho[i, j] - conj(rho[j, i])| <= tol` for all entries.
pub fn (dm DensityMatrix) is_hermitian(tol f64) bool {
	for i in 0 .. dm.dim {
		for j in i .. dm.dim {
			a := dm.get(i, j)
			b := dm.get(j, i).conjugate()
			if math.abs(a.re - b.re) > tol || math.abs(a.im - b.im) > tol {
				return false
			}
		}
	}
	return true
}

// is_valid_state checks unit trace, Hermiticity, and non-negative diagonal probabilities within `tol`.
pub fn (dm DensityMatrix) is_valid_state(tol f64) bool {
	tr := dm.trace()
	if math.abs(tr.re - 1.0) > tol || math.abs(tr.im) > tol {
		return false
	}
	if !dm.is_hermitian(tol) {
		return false
	}
	for i in 0 .. dm.dim {
		d := dm.get(i, i)
		if d.re < -tol || math.abs(d.im) > tol {
			return false
		}
	}
	return true
}

// probabilities returns the computational-basis diagonal probabilities `Re(rho[i, i])`.
pub fn (dm DensityMatrix) probabilities() []f64 {
	mut probs := []f64{len: dm.dim}
	for i in 0 .. dm.dim {
		p := dm.get(i, i).re
		probs[i] = if p < 0.0 && p > -1e-12 { 0.0 } else { p }
	}
	return probs
}

fn apply_operator_conjugate(op []complex.Complex, local_dim int, targets []int, num_qubits int, data []complex.Complex) []complex.Complex {
	dim := 1 << num_qubits
	mut out := data.clone()
	mut all_mask := 0
	mut target_masks := []int{len: targets.len}
	for j, q in targets {
		m := 1 << q
		target_masks[j] = m
		all_mask |= m
	}

	// Step 1: Left-multiply out = K * rho (apply K along row dimension for each column)
	mut gather := []complex.Complex{len: local_dim}
	mut indices := []int{len: local_dim}
	for col in 0 .. dim {
		for idx in 0 .. dim {
			if (idx & all_mask) != 0 {
				continue
			}
			for b in 0 .. local_dim {
				mut gidx := idx
				for j in 0 .. targets.len {
					if ((b >> j) & 1) != 0 {
						gidx |= target_masks[j]
					}
				}
				indices[b] = gidx
				gather[b] = data[gidx * dim + col]
			}
			for row in 0 .. local_dim {
				mut acc := complex.complex(0.0, 0.0)
				row_off := row * local_dim
				for k in 0 .. local_dim {
					acc = acc + op[row_off + k] * gather[k]
				}
				out[indices[row] * dim + col] = acc
			}
		}
	}

	// Step 2: Right-multiply by K^\dagger: (A * K^\dagger)_{r, c} = sum_k A_{r, k} * conj(K_{c, k})
	for row in 0 .. dim {
		row_base := row * dim
		for idx in 0 .. dim {
			if (idx & all_mask) != 0 {
				continue
			}
			for b in 0 .. local_dim {
				mut gidx := idx
				for j in 0 .. targets.len {
					if ((b >> j) & 1) != 0 {
						gidx |= target_masks[j]
					}
				}
				indices[b] = gidx
				gather[b] = out[row_base + gidx]
			}
			for c_local in 0 .. local_dim {
				mut acc := complex.complex(0.0, 0.0)
				op_row := c_local * local_dim
				for k in 0 .. local_dim {
					acc = acc + gather[k] * op[op_row + k].conjugate()
				}
				out[row_base + indices[c_local]] = acc
			}
		}
	}
	return out
}

// apply_gate evolves `rho <- U rho U^\dagger` under unitary gate `g`.
pub fn (mut dm DensityMatrix) apply_gate(g core.Gate) ! {
	if g.targets.len != g.arity() {
		return error('vql.sim: gate ${g.name()} requires ${g.arity()} targets, got ${g.targets.len}')
	}
	for q in g.targets {
		if q < 0 || q >= dm.num_qubits {
			return error('vql.sim: gate qubit ${q} out of range [0, ${dm.num_qubits - 1}]')
		}
	}
	u := g.matrix()!
	local_dim := 1 << g.targets.len
	dm.data = apply_operator_conjugate(u, local_dim, g.targets, dm.num_qubits, dm.data)
}

// is_cptp verifies that the Kraus channel satisfies `sum_i K_i^\dagger K_i == I` within `tol`.
pub fn (ch KrausChannel) is_cptp(tol f64) bool {
	if ch.operators.len == 0 || ch.num_qubits <= 0 {
		return false
	}
	d := 1 << ch.num_qubits
	mut sum_mat := []complex.Complex{len: d * d, init: complex.complex(0.0, 0.0)}
	for k in ch.operators {
		if k.len != d * d {
			return false
		}
		for r in 0 .. d {
			for c in 0 .. d {
				mut acc := complex.complex(0.0, 0.0)
				for m in 0 .. d {
					acc = acc + k[m * d + r].conjugate() * k[m * d + c]
				}
				sum_mat[r * d + c] = sum_mat[r * d + c] + acc
			}
		}
	}
	for r in 0 .. d {
		for c in 0 .. d {
			expected := if r == c { 1.0 } else { 0.0 }
			entry := sum_mat[r * d + c]
			if math.abs(entry.re - expected) > tol || math.abs(entry.im) > tol {
				return false
			}
		}
	}
	return true
}

// apply_kraus evolves `rho <- sum_i K_i rho K_i^\dagger` on `targets`.
pub fn (mut dm DensityMatrix) apply_kraus(channel KrausChannel, targets []int) ! {
	if targets.len != channel.num_qubits {
		return error('vql.sim: Kraus channel "${channel.name}" expects ${channel.num_qubits} targets, got ${targets.len}')
	}
	for i in 0 .. targets.len {
		q := targets[i]
		if q < 0 || q >= dm.num_qubits {
			return error('vql.sim: target qubit ${q} out of range [0, ${dm.num_qubits - 1}]')
		}
		for j in i + 1 .. targets.len {
			if targets[j] == q {
				return error('vql.sim: duplicate target qubit ${q} in Kraus channel')
			}
		}
	}
	if !channel.is_cptp(1e-9) {
		return error('vql.sim: Kraus channel "${channel.name}" fails CPTP completeness check')
	}
	local_dim := 1 << channel.num_qubits
	mut acc := []complex.Complex{len: dm.dim * dm.dim, init: complex.complex(0.0, 0.0)}
	for k in channel.operators {
		term := apply_operator_conjugate(k, local_dim, targets, dm.num_qubits, dm.data)
		for idx in 0 .. acc.len {
			acc[idx] = acc[idx] + term[idx]
		}
	}
	dm.data = acc
}

fn check_prob(p f64, name string) ! {
	if math.is_nan(p) || p < 0.0 || p > 1.0 {
		return error('vql.sim: ${name} probability must lie in [0, 1], got ${p}')
	}
}

// depolarizing_channel constructs the single-qubit Pauli depolarizing channel `E(rho) = (1-p)rho + (p/3)(X rho X + Y rho Y + Z rho Z)`.
pub fn depolarizing_channel(p f64) !KrausChannel {
	check_prob(p, 'depolarizing')!
	c0 := complex.complex(0.0, 0.0)
	s0 := math.sqrt(1.0 - p)
	sp := math.sqrt(p / 3.0)
	k0 := [complex.complex(s0, 0.0), c0, c0, complex.complex(s0, 0.0)]
	kx := [c0, complex.complex(sp, 0.0), complex.complex(sp, 0.0), c0]
	ky := [c0, complex.complex(0.0, -sp), complex.complex(0.0, sp), c0]
	kz := [complex.complex(sp, 0.0), c0, c0, complex.complex(-sp, 0.0)]
	return KrausChannel{
		name:       'depolarizing'
		num_qubits: 1
		operators:  [k0, kx, ky, kz]
	}
}

// bit_flip_channel constructs the single-qubit bit-flip channel `E(rho) = (1-p)rho + p X rho X`.
pub fn bit_flip_channel(p f64) !KrausChannel {
	check_prob(p, 'bit_flip')!
	c0 := complex.complex(0.0, 0.0)
	s0 := math.sqrt(1.0 - p)
	s1 := math.sqrt(p)
	k0 := [complex.complex(s0, 0.0), c0, c0, complex.complex(s0, 0.0)]
	k1 := [c0, complex.complex(s1, 0.0), complex.complex(s1, 0.0), c0]
	return KrausChannel{
		name:       'bit_flip'
		num_qubits: 1
		operators:  [k0, k1]
	}
}

// phase_flip_channel constructs the single-qubit phase-flip channel `E(rho) = (1-p)rho + p Z rho Z`.
pub fn phase_flip_channel(p f64) !KrausChannel {
	check_prob(p, 'phase_flip')!
	c0 := complex.complex(0.0, 0.0)
	s0 := math.sqrt(1.0 - p)
	s1 := math.sqrt(p)
	k0 := [complex.complex(s0, 0.0), c0, c0, complex.complex(s0, 0.0)]
	k1 := [complex.complex(s1, 0.0), c0, c0, complex.complex(-s1, 0.0)]
	return KrausChannel{
		name:       'phase_flip'
		num_qubits: 1
		operators:  [k0, k1]
	}
}

// amplitude_damping_channel constructs the single-qubit amplitude-damping channel with decay parameter `gamma in [0, 1]`.
pub fn amplitude_damping_channel(gamma f64) !KrausChannel {
	check_prob(gamma, 'amplitude_damping')!
	c0 := complex.complex(0.0, 0.0)
	c1 := complex.complex(1.0, 0.0)
	k0 := [c1, c0, c0, complex.complex(math.sqrt(1.0 - gamma), 0.0)]
	k1 := [c0, complex.complex(math.sqrt(gamma), 0.0), c0, c0]
	return KrausChannel{
		name:       'amplitude_damping'
		num_qubits: 1
		operators:  [k0, k1]
	}
}

// reset_qubit resets `qubit` to `|0>` via the partial projective-reset CPTP channel `|0><0|_q` and `|0><1|_q`.
pub fn (mut dm DensityMatrix) reset_qubit(qubit int) ! {
	c0 := complex.complex(0.0, 0.0)
	c1 := complex.complex(1.0, 0.0)
	ch := KrausChannel{
		name:       'reset'
		num_qubits: 1
		operators:  [
			[c1, c0, c0, c0],
			[c0, c1, c0, c0],
		]
	}
	dm.apply_kraus(ch, [qubit])!
}

// simulate_density_matrix initializes `|0...0><0...0|` and applies the unitary/reset operations of `circ`.
pub fn simulate_density_matrix(circ core.Circuit, cfg SimulationConfig) !DensityMatrix {
	mut dm := new_density_matrix(circ.num_qubits, cfg)!
	for op in circ.ops {
		match op.kind {
			.gate {
				dm.apply_gate(op.gate)!
			}
			.reset {
				dm.reset_qubit(op.qubits[0])!
			}
			.measure {
				// Non-selective dephasing in computational basis on measurement
				ch := phase_flip_channel(0.5)!
				dm.apply_kraus(ch, [op.qubits[0]])!
			}
			.barrier {}
		}
	}
	return dm
}
