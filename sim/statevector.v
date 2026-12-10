module sim

import crypto.rand as crand
import math
import math.complex
import vql.core

struct SimPrng {
mut:
	state u64
}

fn new_sim_prng(cfg SimulationConfig) !SimPrng {
	if cfg.use_seed {
		s := if cfg.seed == 0 { u64(0x9e3779b97f4a7c15) } else { cfg.seed }
		return SimPrng{
			state: s
		}
	}
	raw := crand.bytes(8) or {
		return error('vql.sim: failed to gather CSPRNG seed bytes: ${err}')
	}
	mut s := u64(0)
	for i in 0 .. 8 {
		s |= u64(raw[i]) << u64(i * 8)
	}
	if s == 0 {
		s = u64(0x9e3779b97f4a7c15)
	}
	return SimPrng{
		state: s
	}
}

fn (mut p SimPrng) next_u64() u64 {
	p.state += u64(0x9e3779b97f4a7c15)
	mut z := p.state
	z = (z ^ (z >> 30)) * u64(0xbf58476d1ce4e5b9)
	z = (z ^ (z >> 27)) * u64(0x94d049bb133111eb)
	return z ^ (z >> 31)
}

fn (mut p SimPrng) next_f64() f64 {
	// 53-bit uniform double in [0.0, 1.0)
	return f64(p.next_u64() >> 11) * (1.0 / 9007199254740992.0)
}

fn (mut p SimPrng) next_bit() u8 {
	return u8(p.next_u64() & u64(1))
}

// StateVector represents an `n`-qubit pure quantum state in canonical little-endian basis ordering (`q_0` = LSB).
pub struct StateVector {
pub:
	num_qubits int
pub mut:
	amplitudes []complex.Complex
mut:
	prng SimPrng
}

// new_statevector allocates a normalized `|0...0>` state vector after checking memory admission limits.
pub fn new_statevector(num_qubits int, cfg SimulationConfig) !StateVector {
	if num_qubits <= 0 {
		return error('vql.sim: num_qubits must be positive, got ${num_qubits}')
	}
	check_statevector_admission(num_qubits, cfg)!
	dim := int(i64(1) << u64(num_qubits))
	mut amps := []complex.Complex{len: dim, init: complex.complex(0.0, 0.0)}
	amps[0] = complex.complex(1.0, 0.0)
	prng := new_sim_prng(cfg)!
	return StateVector{
		num_qubits: num_qubits
		amplitudes: amps
		prng:       prng
	}
}

// new_statevector_from_amplitudes constructs a validated StateVector from explicit little-endian amplitudes.
pub fn new_statevector_from_amplitudes(num_qubits int, amps []complex.Complex, cfg SimulationConfig) !StateVector {
	if num_qubits <= 0 {
		return error('vql.sim: num_qubits must be positive, got ${num_qubits}')
	}
	check_statevector_admission(num_qubits, cfg)!
	dim := int(i64(1) << u64(num_qubits))
	if amps.len != dim {
		return error('vql.sim: expected ${dim} amplitudes for ${num_qubits} qubits, got ${amps.len}')
	}
	mut sv := StateVector{
		num_qubits: num_qubits
		amplitudes: amps.clone()
		prng:       new_sim_prng(cfg)!
	}
	if math.abs(sv.norm() - 1.0) > 1e-6 {
		return error('vql.sim: state-vector amplitudes must be unit-normalized (norm=${sv.norm()})')
	}
	return sv
}

// clone returns an independent deep copy of the StateVector after checking admission limits.
pub fn (sv StateVector) clone(cfg SimulationConfig) !StateVector {
	check_statevector_admission(sv.num_qubits, cfg)!
	return StateVector{
		num_qubits: sv.num_qubits
		amplitudes: sv.amplitudes.clone()
		prng:       sv.prng
	}
}

// norm returns the Euclidean L2 norm `sqrt(sum_i |a_i|^2)` of the state vector.
pub fn (sv StateVector) norm() f64 {
	mut sum_sq := 0.0
	for a in sv.amplitudes {
		sum_sq += a.re * a.re + a.im * a.im
	}
	return math.sqrt(sum_sq)
}

// normalize rescales amplitudes in place so the Euclidean norm equals 1.
pub fn (mut sv StateVector) normalize() ! {
	n := sv.norm()
	if n == 0.0 {
		return error('vql.sim: cannot normalize zero-norm state vector')
	}
	inv := 1.0 / n
	for i in 0 .. sv.amplitudes.len {
		sv.amplitudes[i] = complex.complex(sv.amplitudes[i].re * inv, sv.amplitudes[i].im * inv)
	}
}

// probabilities returns the computational basis probability distribution `|a_i|^2` in little-endian index order.
pub fn (sv StateVector) probabilities() []f64 {
	mut probs := []f64{len: sv.amplitudes.len}
	for i, a in sv.amplitudes {
		probs[i] = a.re * a.re + a.im * a.im
	}
	return probs
}

// probability_of returns the probability `|a_{basis_index}|^2` of computational basis state `basis_index`.
pub fn (sv StateVector) probability_of(basis_index i64) !f64 {
	if basis_index < 0 || basis_index >= i64(sv.amplitudes.len) {
		return error('vql.sim: basis_index ${basis_index} out of range [0, ${sv.amplitudes.len - 1}]')
	}
	a := sv.amplitudes[int(basis_index)]
	return a.re * a.re + a.im * a.im
}

// apply_gate mutates the state vector by applying unitary gate `g` in canonical little-endian ordering.
pub fn (mut sv StateVector) apply_gate(g core.Gate) ! {
	if g.targets.len != g.arity() {
		return error('vql.sim: gate ${g.name()} requires ${g.arity()} targets, got ${g.targets.len}')
	}
	for q in g.targets {
		if q < 0 || q >= sv.num_qubits {
			return error('vql.sim: gate qubit ${q} out of range [0, ${sv.num_qubits - 1}]')
		}
	}
	u := g.matrix()!
	dim := sv.amplitudes.len

	if g.targets.len == 1 {
		q := g.targets[0]
		step := 1 << q
		block := step << 1
		u00 := u[0]
		u01 := u[1]
		u10 := u[2]
		u11 := u[3]
		for base := 0; base < dim; base += block {
			for offset in 0 .. step {
				i0 := base + offset
				i1 := i0 + step
				a0 := sv.amplitudes[i0]
				a1 := sv.amplitudes[i1]
				sv.amplitudes[i0] = u00 * a0 + u01 * a1
				sv.amplitudes[i1] = u10 * a0 + u11 * a1
			}
		}
		return
	}

	k := g.targets.len
	local_dim := 1 << k
	mut all_mask := 0
	mut target_masks := []int{len: k}
	for j, q in g.targets {
		m := 1 << q
		target_masks[j] = m
		all_mask |= m
	}

	mut gather := []complex.Complex{len: local_dim}
	mut indices := []int{len: local_dim}
	for idx in 0 .. dim {
		if (idx & all_mask) != 0 {
			continue
		}
		for b in 0 .. local_dim {
			mut gidx := idx
			for j in 0 .. k {
				if ((b >> j) & 1) != 0 {
					gidx |= target_masks[j]
				}
			}
			indices[b] = gidx
			gather[b] = sv.amplitudes[gidx]
		}
		for row in 0 .. local_dim {
			mut acc := complex.complex(0.0, 0.0)
			row_off := row * local_dim
			for col in 0 .. local_dim {
				acc = acc + u[row_off + col] * gather[col]
			}
			sv.amplitudes[indices[row]] = acc
		}
	}
}

// measure_qubit performs a projective Z-basis measurement on `qubit`, collapsing the state vector and returning `0` or `1`.
pub fn (mut sv StateVector) measure_qubit(qubit int) !int {
	if qubit < 0 || qubit >= sv.num_qubits {
		return error('vql.sim: measure qubit ${qubit} out of range [0, ${sv.num_qubits - 1}]')
	}
	mask := 1 << qubit
	mut p1 := 0.0
	for idx, a in sv.amplitudes {
		if (idx & mask) != 0 {
			p1 += a.re * a.re + a.im * a.im
		}
	}
	r := sv.prng.next_f64()
	outcome := if r < p1 { 1 } else { 0 }
	norm_p := if outcome == 1 { p1 } else { 1.0 - p1 }
	inv_norm := if norm_p > 0.0 { 1.0 / math.sqrt(norm_p) } else { 1.0 }
	for idx in 0 .. sv.amplitudes.len {
		bit := if (idx & mask) != 0 { 1 } else { 0 }
		if bit == outcome {
			a := sv.amplitudes[idx]
			sv.amplitudes[idx] = complex.complex(a.re * inv_norm, a.im * inv_norm)
		} else {
			sv.amplitudes[idx] = complex.complex(0.0, 0.0)
		}
	}
	return outcome
}

// reset_qubit projects `qubit` onto `|0>` by measuring and applying X if the outcome was `1`.
pub fn (mut sv StateVector) reset_qubit(qubit int) ! {
	outcome := sv.measure_qubit(qubit)!
	if outcome == 1 {
		sv.apply_gate(core.gate_x(qubit)!)!
	}
}

// apply_circuit executes all operations of `circ` on the state vector and returns classical register bits.
pub fn (mut sv StateVector) apply_circuit(circ core.Circuit) ![]int {
	if circ.num_qubits != sv.num_qubits {
		return error('vql.sim: circuit has ${circ.num_qubits} qubits, state vector has ${sv.num_qubits}')
	}
	mut clbits := []int{len: circ.num_clbits, init: 0}
	for op in circ.ops {
		match op.kind {
			.gate {
				sv.apply_gate(op.gate)!
			}
			.measure {
				bit := sv.measure_qubit(op.qubits[0])!
				clbits[op.clbits[0]] = bit
			}
			.reset {
				sv.reset_qubit(op.qubits[0])!
			}
			.barrier {}
		}
	}
	return clbits
}

// simulate_statevector initializes `|0...0>`, runs `circ`, and returns the resulting `StateVector`.
pub fn simulate_statevector(circ core.Circuit, cfg SimulationConfig) !StateVector {
	mut sv := new_statevector(circ.num_qubits, cfg)!
	sv.apply_circuit(circ)!
	return sv
}

// sample draws `shots` independent measurement bitstrings (`q_{n-1}...q_0`) from the state-vector probabilities without collapsing `sv`.
pub fn (mut sv StateVector) sample(shots int) !map[string]int {
	if shots <= 0 {
		return error('vql.sim: shots must be positive, got ${shots}')
	}
	probs := sv.probabilities()
	mut cdf := []f64{len: probs.len}
	mut running := 0.0
	for i, p in probs {
		running += p
		cdf[i] = running
	}
	if cdf.len > 0 {
		cdf[cdf.len - 1] = 1.0
	}

	mut counts := map[string]int{}
	for _ in 0 .. shots {
		u := sv.prng.next_f64()
		// Binary search on CDF
		mut lo := 0
		mut hi := cdf.len - 1
		for lo < hi {
			mid := lo + (hi - lo) / 2
			if u <= cdf[mid] {
				hi = mid
			} else {
				lo = mid + 1
			}
		}
		label := core.basis_label_le(i64(lo), sv.num_qubits)
		counts[label] = (counts[label] or { 0 }) + 1
	}
	return counts
}
