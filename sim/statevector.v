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
@[direct_array_access]
pub fn (sv StateVector) norm() f64 {
	mut sum_sq := 0.0
	amps := sv.amplitudes
	for i in 0 .. amps.len {
		a := amps[i]
		sum_sq += a.re * a.re + a.im * a.im
	}
	return math.sqrt(sum_sq)
}

// normalize rescales amplitudes in place so the Euclidean norm equals 1.
@[direct_array_access]
pub fn (mut sv StateVector) normalize() ! {
	n := sv.norm()
	if n == 0.0 {
		return error('vql.sim: cannot normalize zero-norm state vector')
	}
	inv := 1.0 / n
	for i in 0 .. sv.amplitudes.len {
		sv.amplitudes[i].re *= inv
		sv.amplitudes[i].im *= inv
	}
}

// probabilities returns the computational basis probability distribution `|a_i|^2` in little-endian index order.
@[direct_array_access]
pub fn (sv StateVector) probabilities() []f64 {
	mut probs := []f64{len: sv.amplitudes.len}
	for i in 0 .. sv.amplitudes.len {
		a := sv.amplitudes[i]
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

fn gate_to_stack_1q(g core.Gate) ![8]f64 {
	inv_sqrt2 := 1.0 / math.sqrt2
	match g.kind {
		.id {
			return [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0]!
		}
		.x {
			return [0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0]!
		}
		.y {
			return [0.0, 0.0, 0.0, -1.0, 0.0, 1.0, 0.0, 0.0]!
		}
		.z {
			return [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0]!
		}
		.h {
			return [inv_sqrt2, 0.0, inv_sqrt2, 0.0, inv_sqrt2, 0.0, -inv_sqrt2, 0.0]!
		}
		.s {
			return [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0]!
		}
		.sdg {
			return [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0]!
		}
		.t {
			return [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, inv_sqrt2, inv_sqrt2]!
		}
		.tdg {
			return [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, inv_sqrt2, -inv_sqrt2]!
		}
		.rx {
			if g.params.len != 1 {
				return error('vql.core: rx requires 1 parameter')
			}
			half := g.params[0] * 0.5
			co := math.cos(half)
			si := math.sin(half)
			return [co, 0.0, 0.0, -si, 0.0, -si, co, 0.0]!
		}
		.ry {
			if g.params.len != 1 {
				return error('vql.core: ry requires 1 parameter')
			}
			half := g.params[0] * 0.5
			co := math.cos(half)
			si := math.sin(half)
			return [co, 0.0, -si, 0.0, si, 0.0, co, 0.0]!
		}
		.rz {
			if g.params.len != 1 {
				return error('vql.core: rz requires 1 parameter')
			}
			half := g.params[0] * 0.5
			co := math.cos(half)
			si := math.sin(half)
			return [co, -si, 0.0, 0.0, 0.0, 0.0, co, si]!
		}
		.phase {
			if g.params.len != 1 {
				return error('vql.core: phase requires 1 parameter')
			}
			lam := g.params[0]
			return [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, math.cos(lam), math.sin(lam)]!
		}
		else {
			return error('vql.sim: gate ${g.name()} is not a 1-qubit gate')
		}
	}
}

@[inline]
fn mul_2x2_stack(b [8]f64, a [8]f64) [8]f64 {
	// Returns B * A where each 2x2 complex matrix is [u00r, u00i, u01r, u01i, u10r, u10i, u11r, u11i]
	return [
		(b[0] * a[0] - b[1] * a[1]) + (b[2] * a[4] - b[3] * a[5]),
		(b[0] * a[1] + b[1] * a[0]) + (b[2] * a[5] + b[3] * a[4]),
		(b[0] * a[2] - b[1] * a[3]) + (b[2] * a[6] - b[3] * a[7]),
		(b[0] * a[3] + b[1] * a[2]) + (b[2] * a[7] + b[3] * a[6]),
		(b[4] * a[0] - b[5] * a[1]) + (b[6] * a[4] - b[7] * a[5]),
		(b[4] * a[1] + b[5] * a[0]) + (b[6] * a[5] + b[7] * a[4]),
		(b[4] * a[2] - b[5] * a[3]) + (b[6] * a[6] - b[7] * a[7]),
		(b[4] * a[3] + b[5] * a[2]) + (b[6] * a[7] + b[7] * a[6]),
	]!
}

@[direct_array_access]
fn (mut sv StateVector) apply_1q_matrix(q int, m [8]f64) {
	dim := sv.amplitudes.len
	step := 1 << q
	block := step << 1
	u00r := m[0]
	u00i := m[1]
	u01r := m[2]
	u01i := m[3]
	u10r := m[4]
	u10i := m[5]
	u11r := m[6]
	u11i := m[7]
	mut amps := unsafe { &complex.Complex(sv.amplitudes.data) }
	if step == 1 {
		for base := 0; base < dim; base += 2 {
			unsafe {
				a0r := amps[base].re
				a0i := amps[base].im
				a1r := amps[base + 1].re
				a1i := amps[base + 1].im
				amps[base].re = (u00r * a0r - u00i * a0i) + (u01r * a1r - u01i * a1i)
				amps[base].im = (u00r * a0i + u00i * a0r) + (u01r * a1i + u01i * a1r)
				amps[base + 1].re = (u10r * a0r - u10i * a0i) + (u11r * a1r - u11i * a1i)
				amps[base + 1].im = (u10r * a0i + u10i * a0r) + (u11r * a1i + u11i * a1r)
			}
		}
		return
	}
	for base := 0; base < dim; base += block {
		for offset in 0 .. step {
			i0 := base + offset
			i1 := i0 + step
			unsafe {
				a0r := amps[i0].re
				a0i := amps[i0].im
				a1r := amps[i1].re
				a1i := amps[i1].im
				amps[i0].re = (u00r * a0r - u00i * a0i) + (u01r * a1r - u01i * a1i)
				amps[i0].im = (u00r * a0i + u00i * a0r) + (u01r * a1i + u01i * a1r)
				amps[i1].re = (u10r * a0r - u10i * a0i) + (u11r * a1r - u11i * a1i)
				amps[i1].im = (u10r * a0i + u10i * a0r) + (u11r * a1i + u11i * a1r)
			}
		}
	}
}

@[direct_array_access]
fn (mut sv StateVector) apply_1q_x(q int) {
	dim := sv.amplitudes.len
	step := 1 << q
	block := step << 1
	mut amps := unsafe { &complex.Complex(sv.amplitudes.data) }
	for base := 0; base < dim; base += block {
		for offset in 0 .. step {
			i0 := base + offset
			i1 := i0 + step
			unsafe {
				tmp := amps[i0]
				amps[i0] = amps[i1]
				amps[i1] = tmp
			}
		}
	}
}

@[direct_array_access]
fn (mut sv StateVector) apply_1q_y(q int) {
	dim := sv.amplitudes.len
	step := 1 << q
	block := step << 1
	mut amps := unsafe { &complex.Complex(sv.amplitudes.data) }
	for base := 0; base < dim; base += block {
		for offset in 0 .. step {
			i0 := base + offset
			i1 := i0 + step
			unsafe {
				a0r := amps[i0].re
				a0i := amps[i0].im
				a1r := amps[i1].re
				a1i := amps[i1].im
				amps[i0].re = a1i
				amps[i0].im = -a1r
				amps[i1].re = -a0i
				amps[i1].im = a0r
			}
		}
	}
}

@[direct_array_access]
fn (mut sv StateVector) apply_1q_z(q int) {
	dim := sv.amplitudes.len
	step := 1 << q
	block := step << 1
	mut amps := unsafe { &complex.Complex(sv.amplitudes.data) }
	for base := 0; base < dim; base += block {
		for offset in 0 .. step {
			i1 := base + offset + step
			unsafe {
				amps[i1].re = -amps[i1].re
				amps[i1].im = -amps[i1].im
			}
		}
	}
}

@[direct_array_access]
fn (mut sv StateVector) apply_1q_h(q int) {
	dim := sv.amplitudes.len
	step := 1 << q
	block := step << 1
	inv_sqrt2 := 1.0 / math.sqrt2
	mut amps := unsafe { &complex.Complex(sv.amplitudes.data) }
	for base := 0; base < dim; base += block {
		for offset in 0 .. step {
			i0 := base + offset
			i1 := i0 + step
			unsafe {
				a0r := amps[i0].re
				a0i := amps[i0].im
				a1r := amps[i1].re
				a1i := amps[i1].im
				amps[i0].re = inv_sqrt2 * (a0r + a1r)
				amps[i0].im = inv_sqrt2 * (a0i + a1i)
				amps[i1].re = inv_sqrt2 * (a0r - a1r)
				amps[i1].im = inv_sqrt2 * (a0i - a1i)
			}
		}
	}
}

@[direct_array_access]
fn (mut sv StateVector) apply_1q_s(q int, sign f64) {
	dim := sv.amplitudes.len
	step := 1 << q
	block := step << 1
	mut amps := unsafe { &complex.Complex(sv.amplitudes.data) }
	for base := 0; base < dim; base += block {
		for offset in 0 .. step {
			i1 := base + offset + step
			unsafe {
				r := amps[i1].re
				im := amps[i1].im
				amps[i1].re = -sign * im
				amps[i1].im = sign * r
			}
		}
	}
}

@[direct_array_access]
fn (mut sv StateVector) apply_1q_phase(q int, co f64, si f64) {
	dim := sv.amplitudes.len
	step := 1 << q
	block := step << 1
	mut amps := unsafe { &complex.Complex(sv.amplitudes.data) }
	for base := 0; base < dim; base += block {
		for offset in 0 .. step {
			i1 := base + offset + step
			unsafe {
				r := amps[i1].re
				im := amps[i1].im
				amps[i1].re = co * r - si * im
				amps[i1].im = co * im + si * r
			}
		}
	}
}

@[direct_array_access]
fn (mut sv StateVector) apply_1q_rx(q int, co f64, si f64) {
	dim := sv.amplitudes.len
	step := 1 << q
	block := step << 1
	mut amps := unsafe { &complex.Complex(sv.amplitudes.data) }
	for base := 0; base < dim; base += block {
		for offset in 0 .. step {
			i0 := base + offset
			i1 := i0 + step
			unsafe {
				a0r := amps[i0].re
				a0i := amps[i0].im
				a1r := amps[i1].re
				a1i := amps[i1].im
				amps[i0].re = co * a0r + si * a1i
				amps[i0].im = co * a0i - si * a1r
				amps[i1].re = co * a1r + si * a0i
				amps[i1].im = co * a1i - si * a0r
			}
		}
	}
}

@[direct_array_access]
fn (mut sv StateVector) apply_1q_ry(q int, co f64, si f64) {
	dim := sv.amplitudes.len
	step := 1 << q
	block := step << 1
	mut amps := unsafe { &complex.Complex(sv.amplitudes.data) }
	for base := 0; base < dim; base += block {
		for offset in 0 .. step {
			i0 := base + offset
			i1 := i0 + step
			unsafe {
				a0r := amps[i0].re
				a0i := amps[i0].im
				a1r := amps[i1].re
				a1i := amps[i1].im
				amps[i0].re = co * a0r - si * a1r
				amps[i0].im = co * a0i - si * a1i
				amps[i1].re = si * a0r + co * a1r
				amps[i1].im = si * a0i + co * a1i
			}
		}
	}
}

@[direct_array_access]
fn (mut sv StateVector) apply_1q_rz(q int, co f64, si f64) {
	dim := sv.amplitudes.len
	step := 1 << q
	block := step << 1
	mut amps := unsafe { &complex.Complex(sv.amplitudes.data) }
	for base := 0; base < dim; base += block {
		for offset in 0 .. step {
			i0 := base + offset
			i1 := i0 + step
			unsafe {
				a0r := amps[i0].re
				a0i := amps[i0].im
				a1r := amps[i1].re
				a1i := amps[i1].im
				amps[i0].re = co * a0r + si * a0i
				amps[i0].im = co * a0i - si * a0r
				amps[i1].re = co * a1r - si * a1i
				amps[i1].im = co * a1i + si * a1r
			}
		}
	}
}

fn (mut sv StateVector) apply_1q_fast(g core.Gate) ! {
	q := g.targets[0]
	match g.kind {
		.id {
			return
		}
		.x {
			sv.apply_1q_x(q)
		}
		.y {
			sv.apply_1q_y(q)
		}
		.z {
			sv.apply_1q_z(q)
		}
		.h {
			sv.apply_1q_h(q)
		}
		.s {
			sv.apply_1q_s(q, 1.0)
		}
		.sdg {
			sv.apply_1q_s(q, -1.0)
		}
		.t {
			v := 1.0 / math.sqrt2
			sv.apply_1q_phase(q, v, v)
		}
		.tdg {
			v := 1.0 / math.sqrt2
			sv.apply_1q_phase(q, v, -v)
		}
		.rx {
			if g.params.len != 1 {
				return error('vql.core: rx requires 1 parameter')
			}
			half := g.params[0] * 0.5
			sv.apply_1q_rx(q, math.cos(half), math.sin(half))
		}
		.ry {
			if g.params.len != 1 {
				return error('vql.core: ry requires 1 parameter')
			}
			half := g.params[0] * 0.5
			sv.apply_1q_ry(q, math.cos(half), math.sin(half))
		}
		.rz {
			if g.params.len != 1 {
				return error('vql.core: rz requires 1 parameter')
			}
			half := g.params[0] * 0.5
			sv.apply_1q_rz(q, math.cos(half), math.sin(half))
		}
		.phase {
			if g.params.len != 1 {
				return error('vql.core: phase requires 1 parameter')
			}
			lam := g.params[0]
			sv.apply_1q_phase(q, math.cos(lam), math.sin(lam))
		}
		else {
			return error('vql.sim: unsupported 1-qubit gate "${g.name()}"')
		}
	}
}

@[direct_array_access]
fn (mut sv StateVector) apply_2q_cx(ctrl int, tgt int) {
	dim := sv.amplitudes.len
	q_lo := if ctrl < tgt { ctrl } else { tgt }
	q_hi := if ctrl < tgt { tgt } else { ctrl }
	step_lo := 1 << q_lo
	block_lo := step_lo << 1
	step_hi := 1 << q_hi
	block_hi := step_hi << 1
	ctrl_mask := 1 << ctrl
	tgt_mask := 1 << tgt
	mut amps := unsafe { &complex.Complex(sv.amplitudes.data) }
	for hi_base := 0; hi_base < dim; hi_base += block_hi {
		for mid_base := 0; mid_base < step_hi; mid_base += block_lo {
			base := hi_base + mid_base + ctrl_mask
			for lo_off in 0 .. step_lo {
				i0 := base + lo_off
				i1 := i0 + tgt_mask
				unsafe {
					tmp := amps[i0]
					amps[i0] = amps[i1]
					amps[i1] = tmp
				}
			}
		}
	}
}

@[direct_array_access]
fn (mut sv StateVector) apply_2q_cy(ctrl int, tgt int) {
	dim := sv.amplitudes.len
	q_lo := if ctrl < tgt { ctrl } else { tgt }
	q_hi := if ctrl < tgt { tgt } else { ctrl }
	step_lo := 1 << q_lo
	block_lo := step_lo << 1
	step_hi := 1 << q_hi
	block_hi := step_hi << 1
	ctrl_mask := 1 << ctrl
	tgt_mask := 1 << tgt
	mut amps := unsafe { &complex.Complex(sv.amplitudes.data) }
	for hi_base := 0; hi_base < dim; hi_base += block_hi {
		for mid_base := 0; mid_base < step_hi; mid_base += block_lo {
			base := hi_base + mid_base + ctrl_mask
			for lo_off in 0 .. step_lo {
				i0 := base + lo_off
				i1 := i0 + tgt_mask
				unsafe {
					a0r := amps[i0].re
					a0i := amps[i0].im
					a1r := amps[i1].re
					a1i := amps[i1].im
					amps[i0].re = a1i
					amps[i0].im = -a1r
					amps[i1].re = -a0i
					amps[i1].im = a0r
				}
			}
		}
	}
}

@[direct_array_access]
fn (mut sv StateVector) apply_2q_cz(q0 int, q1 int) {
	dim := sv.amplitudes.len
	q_lo := if q0 < q1 { q0 } else { q1 }
	q_hi := if q0 < q1 { q1 } else { q0 }
	step_lo := 1 << q_lo
	block_lo := step_lo << 1
	step_hi := 1 << q_hi
	block_hi := step_hi << 1
	both_mask := step_lo + step_hi
	mut amps := unsafe { &complex.Complex(sv.amplitudes.data) }
	for hi_base := 0; hi_base < dim; hi_base += block_hi {
		for mid_base := 0; mid_base < step_hi; mid_base += block_lo {
			base := hi_base + mid_base + both_mask
			for lo_off in 0 .. step_lo {
				i11 := base + lo_off
				unsafe {
					amps[i11].re = -amps[i11].re
					amps[i11].im = -amps[i11].im
				}
			}
		}
	}
}

@[direct_array_access]
fn (mut sv StateVector) apply_2q_swap(q0 int, q1 int) {
	dim := sv.amplitudes.len
	q_lo := if q0 < q1 { q0 } else { q1 }
	q_hi := if q0 < q1 { q1 } else { q0 }
	step_lo := 1 << q_lo
	block_lo := step_lo << 1
	step_hi := 1 << q_hi
	block_hi := step_hi << 1
	mut amps := unsafe { &complex.Complex(sv.amplitudes.data) }
	for hi_base := 0; hi_base < dim; hi_base += block_hi {
		for mid_base := 0; mid_base < step_hi; mid_base += block_lo {
			base := hi_base + mid_base
			for lo_off in 0 .. step_lo {
				i_lo := base + lo_off + step_lo
				i_hi := base + lo_off + step_hi
				unsafe {
					tmp := amps[i_lo]
					amps[i_lo] = amps[i_hi]
					amps[i_hi] = tmp
				}
			}
		}
	}
}

@[direct_array_access]
fn (mut sv StateVector) apply_2q_crx(ctrl int, tgt int, theta f64) {
	dim := sv.amplitudes.len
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
	mut amps := unsafe { &complex.Complex(sv.amplitudes.data) }
	for hi_base := 0; hi_base < dim; hi_base += block_hi {
		for mid_base := 0; mid_base < step_hi; mid_base += block_lo {
			base := hi_base + mid_base + ctrl_mask
			for lo_off in 0 .. step_lo {
				i0 := base + lo_off
				i1 := i0 + tgt_mask
				unsafe {
					a0r := amps[i0].re
					a0i := amps[i0].im
					a1r := amps[i1].re
					a1i := amps[i1].im
					amps[i0].re = co * a0r + si * a1i
					amps[i0].im = co * a0i - si * a1r
					amps[i1].re = co * a1r + si * a0i
					amps[i1].im = co * a1i - si * a0r
				}
			}
		}
	}
}

@[direct_array_access]
fn (mut sv StateVector) apply_2q_cry(ctrl int, tgt int, theta f64) {
	dim := sv.amplitudes.len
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
	mut amps := unsafe { &complex.Complex(sv.amplitudes.data) }
	for hi_base := 0; hi_base < dim; hi_base += block_hi {
		for mid_base := 0; mid_base < step_hi; mid_base += block_lo {
			base := hi_base + mid_base + ctrl_mask
			for lo_off in 0 .. step_lo {
				i0 := base + lo_off
				i1 := i0 + tgt_mask
				unsafe {
					a0r := amps[i0].re
					a0i := amps[i0].im
					a1r := amps[i1].re
					a1i := amps[i1].im
					amps[i0].re = co * a0r - si * a1r
					amps[i0].im = co * a0i - si * a1i
					amps[i1].re = si * a0r + co * a1r
					amps[i1].im = si * a0i + co * a1i
				}
			}
		}
	}
}

@[direct_array_access]
fn (mut sv StateVector) apply_2q_crz(ctrl int, tgt int, theta f64) {
	dim := sv.amplitudes.len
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
	mut amps := unsafe { &complex.Complex(sv.amplitudes.data) }
	for hi_base := 0; hi_base < dim; hi_base += block_hi {
		for mid_base := 0; mid_base < step_hi; mid_base += block_lo {
			base := hi_base + mid_base + ctrl_mask
			for lo_off in 0 .. step_lo {
				i0 := base + lo_off
				i1 := i0 + tgt_mask
				unsafe {
					a0r := amps[i0].re
					a0i := amps[i0].im
					a1r := amps[i1].re
					a1i := amps[i1].im
					amps[i0].re = co * a0r + si * a0i
					amps[i0].im = co * a0i - si * a0r
					amps[i1].re = co * a1r - si * a1i
					amps[i1].im = co * a1i + si * a1r
				}
			}
		}
	}
}

@[direct_array_access]
fn (mut sv StateVector) apply_3q_ccx(c0 int, c1 int, tgt int) {
	dim := sv.amplitudes.len
	mut q0 := c0
	mut q1 := c1
	mut q2 := tgt
	if q0 > q1 {
		q0, q1 = q1, q0
	}
	if q1 > q2 {
		q1, q2 = q2, q1
	}
	if q0 > q1 {
		q0, q1 = q1, q0
	}
	s0 := 1 << q0
	b0 := s0 << 1
	s1 := 1 << q1
	b1 := s1 << 1
	s2 := 1 << q2
	b2 := s2 << 1
	ctrl_mask := (1 << c0) | (1 << c1)
	tgt_mask := 1 << tgt
	mut amps := unsafe { &complex.Complex(sv.amplitudes.data) }
	for h3 := 0; h3 < dim; h3 += b2 {
		for h2 := 0; h2 < s2; h2 += b1 {
			for h1 := 0; h1 < s1; h1 += b0 {
				base := h3 + h2 + h1 + ctrl_mask
				for h0 in 0 .. s0 {
					i0 := base + h0
					i1 := i0 + tgt_mask
					unsafe {
						tmp := amps[i0]
						amps[i0] = amps[i1]
						amps[i1] = tmp
					}
				}
			}
		}
	}
}

fn (mut sv StateVector) validate_gate(g core.Gate) ! {
	if g.targets.len != g.arity() {
		return error('vql.sim: gate ${g.name()} requires ${g.arity()} targets, got ${g.targets.len}')
	}
	for i in 0 .. g.targets.len {
		q := g.targets[i]
		if q < 0 || q >= sv.num_qubits {
			return error('vql.sim: gate qubit ${q} out of range [0, ${sv.num_qubits - 1}]')
		}
		for j in i + 1 .. g.targets.len {
			if g.targets[j] == q {
				return error('vql.sim: duplicate gate target qubit ${q}')
			}
		}
	}
}

// apply_gate mutates the state vector by applying unitary gate `g` in canonical little-endian ordering.
pub fn (mut sv StateVector) apply_gate(g core.Gate) ! {
	sv.validate_gate(g)!
	match g.kind {
		.id, .x, .y, .z, .h, .s, .sdg, .t, .tdg, .rx, .ry, .rz, .phase {
			sv.apply_1q_fast(g)!
		}
		.cx {
			sv.apply_2q_cx(g.targets[0], g.targets[1])
		}
		.cy {
			sv.apply_2q_cy(g.targets[0], g.targets[1])
		}
		.cz {
			sv.apply_2q_cz(g.targets[0], g.targets[1])
		}
		.swap {
			sv.apply_2q_swap(g.targets[0], g.targets[1])
		}
		.crx {
			if g.params.len != 1 {
				return error('vql.core: crx requires 1 parameter')
			}
			sv.apply_2q_crx(g.targets[0], g.targets[1], g.params[0])
		}
		.cry {
			if g.params.len != 1 {
				return error('vql.core: cry requires 1 parameter')
			}
			sv.apply_2q_cry(g.targets[0], g.targets[1], g.params[0])
		}
		.crz {
			if g.params.len != 1 {
				return error('vql.core: crz requires 1 parameter')
			}
			sv.apply_2q_crz(g.targets[0], g.targets[1], g.params[0])
		}
		.ccx {
			sv.apply_3q_ccx(g.targets[0], g.targets[1], g.targets[2])
		}
	}
}

// measure_qubit performs a projective Z-basis measurement on `qubit`, collapsing the state vector and returning `0` or `1`.
@[direct_array_access]
pub fn (mut sv StateVector) measure_qubit(qubit int) !int {
	if qubit < 0 || qubit >= sv.num_qubits {
		return error('vql.sim: measure qubit ${qubit} out of range [0, ${sv.num_qubits - 1}]')
	}
	step := 1 << qubit
	block := step << 1
	dim := sv.amplitudes.len
	mut p1 := 0.0
	mut amps := unsafe { &complex.Complex(sv.amplitudes.data) }
	for base := 0; base < dim; base += block {
		for offset in 0 .. step {
			i1 := base + offset + step
			unsafe {
				a := amps[i1]
				p1 += a.re * a.re + a.im * a.im
			}
		}
	}
	r := sv.prng.next_f64()
	outcome := if r < p1 { 1 } else { 0 }
	norm_p := if outcome == 1 { p1 } else { 1.0 - p1 }
	inv_norm := if norm_p > 0.0 { 1.0 / math.sqrt(norm_p) } else { 1.0 }
	for base := 0; base < dim; base += block {
		for offset in 0 .. step {
			i0 := base + offset
			i1 := i0 + step
			unsafe {
				if outcome == 0 {
					amps[i0].re *= inv_norm
					amps[i0].im *= inv_norm
					amps[i1].re = 0.0
					amps[i1].im = 0.0
				} else {
					amps[i0].re = 0.0
					amps[i0].im = 0.0
					amps[i1].re *= inv_norm
					amps[i1].im *= inv_norm
				}
			}
		}
	}
	return outcome
}

// reset_qubit projects `qubit` onto `|0>` by measuring and applying X if the outcome was `1`.
pub fn (mut sv StateVector) reset_qubit(qubit int) ! {
	outcome := sv.measure_qubit(qubit)!
	if outcome == 1 {
		sv.apply_1q_x(qubit)
	}
}

fn flush_pending_qubit(mut sv StateVector, q int, mut has_pending []bool, mut pending_count []int, mut pending_gate []core.Gate, mut pending_mat [][8]f64) ! {
	if !has_pending[q] {
		return
	}
	if pending_count[q] == 1 {
		sv.apply_1q_fast(pending_gate[q])!
	} else {
		sv.apply_1q_matrix(q, pending_mat[q])
	}
	has_pending[q] = false
	pending_count[q] = 0
}

// apply_circuit executes all operations of `circ` on the state vector (with automatic 1-qubit gate fusion) and returns classical register bits.
pub fn (mut sv StateVector) apply_circuit(circ core.Circuit) ![]int {
	if circ.num_qubits != sv.num_qubits {
		return error('vql.sim: circuit has ${circ.num_qubits} qubits, state vector has ${sv.num_qubits}')
	}
	mut clbits := []int{len: circ.num_clbits, init: 0}
	n := sv.num_qubits
	mut has_pending := []bool{len: n, init: false}
	mut pending_count := []int{len: n, init: 0}
	mut pending_gate := []core.Gate{len: n}
	mut pending_mat := [][8]f64{len: n}

	for op in circ.ops {
		match op.kind {
			.gate {
				g := op.gate
				sv.validate_gate(g)!
				if g.targets.len == 1 {
					q := g.targets[0]
					if !has_pending[q] {
						has_pending[q] = true
						pending_count[q] = 1
						pending_gate[q] = g
					} else {
						if pending_count[q] == 1 {
							pending_mat[q] = gate_to_stack_1q(pending_gate[q])!
						}
						gm := gate_to_stack_1q(g)!
						pending_mat[q] = mul_2x2_stack(gm, pending_mat[q])
						pending_count[q]++
					}
				} else {
					for q in g.targets {
						flush_pending_qubit(mut sv, q, mut has_pending, mut pending_count,
							mut pending_gate, mut pending_mat)!
					}
					sv.apply_gate(g)!
				}
			}
			.measure {
				q := op.qubits[0]
				if q < 0 || q >= n {
					return error('vql.sim: measure qubit ${q} out of range [0, ${n - 1}]')
				}
				flush_pending_qubit(mut sv, q, mut has_pending, mut pending_count, mut pending_gate,
					mut pending_mat)!
				bit := sv.measure_qubit(q)!
				clbits[op.clbits[0]] = bit
			}
			.reset {
				q := op.qubits[0]
				if q < 0 || q >= n {
					return error('vql.sim: reset qubit ${q} out of range [0, ${n - 1}]')
				}
				flush_pending_qubit(mut sv, q, mut has_pending, mut pending_count, mut pending_gate,
					mut pending_mat)!
				sv.reset_qubit(q)!
			}
			.barrier {
				for q in op.qubits {
					if q >= 0 && q < n {
						flush_pending_qubit(mut sv, q, mut has_pending, mut pending_count,
							mut pending_gate, mut pending_mat)!
					}
				}
			}
		}
	}
	for q in 0 .. n {
		if has_pending[q] {
			flush_pending_qubit(mut sv, q, mut has_pending, mut pending_count, mut pending_gate,
				mut pending_mat)!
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
