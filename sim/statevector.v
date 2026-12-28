module sim

import crypto.rand as crand
import math
import math.complex
import simd
import sync
import vql.core

const parallel_sv_threshold = 1 << 18 // 262144 amplitudes (18+ qubits, 4 MiB)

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
	mut amps := []complex.Complex{len: dim}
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

@[direct_array_access]
fn sum_sq_simd(amps []complex.Complex) f64 {
	mut acc := simd.splat_f64x4(0.0)
	mut i := 0
	for ; i + 4 <= amps.len; i += 4 {
		re := simd.f64x4(amps[i].re, amps[i + 1].re, amps[i + 2].re, amps[i + 3].re)
		im := simd.f64x4(amps[i].im, amps[i + 1].im, amps[i + 2].im, amps[i + 3].im)
		acc = re.fma(re, im.fma(im, acc))
	}
	mut sum_sq := acc.sum()
	for ; i < amps.len; i++ {
		a := amps[i]
		sum_sq += a.re * a.re + a.im * a.im
	}
	return sum_sq
}

@[direct_array_access]
fn scale_amps_simd(mut amps []complex.Complex, inv f64) {
	v_inv := simd.splat_f64x4(inv)
	mut i := 0
	for ; i + 4 <= amps.len; i += 4 {
		re := simd.f64x4(amps[i].re, amps[i + 1].re, amps[i + 2].re, amps[i + 3].re) * v_inv
		im := simd.f64x4(amps[i].im, amps[i + 1].im, amps[i + 2].im, amps[i + 3].im) * v_inv
		re_arr := re.to_array()
		im_arr := im.to_array()
		amps[i].re = re_arr[0]
		amps[i].im = im_arr[0]
		amps[i + 1].re = re_arr[1]
		amps[i + 1].im = im_arr[1]
		amps[i + 2].re = re_arr[2]
		amps[i + 2].im = im_arr[2]
		amps[i + 3].re = re_arr[3]
		amps[i + 3].im = im_arr[3]
	}
	for ; i < amps.len; i++ {
		amps[i].re *= inv
		amps[i].im *= inv
	}
}

@[direct_array_access]
fn fill_probabilities_simd(amps []complex.Complex, mut probs []f64) {
	mut i := 0
	for ; i + 4 <= amps.len; i += 4 {
		re := simd.f64x4(amps[i].re, amps[i + 1].re, amps[i + 2].re, amps[i + 3].re)
		im := simd.f64x4(amps[i].im, amps[i + 1].im, amps[i + 2].im, amps[i + 3].im)
		p := re.fma(re, im * im)
		p.store_at(mut probs, i)
	}
	for ; i < amps.len; i++ {
		a := amps[i]
		probs[i] = a.re * a.re + a.im * a.im
	}
}

// norm returns the Euclidean L2 norm `sqrt(sum_i |a_i|^2)` of the state vector.
@[direct_array_access]
pub fn (sv StateVector) norm() f64 {
	return math.sqrt(sum_sq_simd(sv.amplitudes))
}

// normalize rescales amplitudes in place so the Euclidean norm equals 1.
@[direct_array_access]
pub fn (mut sv StateVector) normalize() ! {
	n := sv.norm()
	if n == 0.0 {
		return error('vql.sim: cannot normalize zero-norm state vector')
	}
	scale_amps_simd(mut sv.amplitudes, 1.0 / n)
}

// probabilities returns the computational basis probability distribution `|a_i|^2` in little-endian index order.
@[direct_array_access]
pub fn (sv StateVector) probabilities() []f64 {
	mut probs := []f64{len: sv.amplitudes.len}
	fill_probabilities_simd(sv.amplitudes, mut probs)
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

@[inline]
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

@[inline; noalloc]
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

@[direct_array_access; inline]
fn load_2c(amps []complex.Complex, idx int) simd.F64x4 {
	$if @BACKEND == 'c' {
		mut r := simd.F64x4{}
		unsafe {
			C.memcpy(&r, &f64(amps.data) + idx * 2, 32)
		}
		return r
	} $else {
		return simd.f64x4(amps[idx].re, amps[idx].im, amps[idx + 1].re, amps[idx + 1].im)
	}
}

@[direct_array_access; inline]
fn store_2c(mut amps []complex.Complex, idx int, v simd.F64x4) {
	$if @BACKEND == 'c' {
		unsafe {
			C.memcpy(&f64(amps.data) + idx * 2, &v, 32)
		}
	} $else {
		a := v.to_array()
		amps[idx].re = a[0]
		amps[idx].im = a[1]
		amps[idx + 1].re = a[2]
		amps[idx + 1].im = a[3]
	}
}

@[inline]
fn swap_re_im_2c(v simd.F64x4) simd.F64x4 {
	a := v.to_array()
	return simd.f64x4(a[1], a[0], a[3], a[2])
}

@[direct_array_access]
fn apply_1q_matrix_block(mut amps []complex.Complex, base int, step int, m [8]f64) {
	u00r := m[0]
	u00i := m[1]
	u01r := m[2]
	u01i := m[3]
	u10r := m[4]
	u10i := m[5]
	u11r := m[6]
	u11i := m[7]
	if step >= 2 {
		u00_re := simd.splat_f64x4(u00r)
		u00_im := simd.f64x4(-u00i, u00i, -u00i, u00i)
		u01_re := simd.splat_f64x4(u01r)
		u01_im := simd.f64x4(-u01i, u01i, -u01i, u01i)
		u10_re := simd.splat_f64x4(u10r)
		u10_im := simd.f64x4(-u10i, u10i, -u10i, u10i)
		u11_re := simd.splat_f64x4(u11r)
		u11_im := simd.f64x4(-u11i, u11i, -u11i, u11i)
		for offset := 0; offset < step; offset += 2 {
			i0 := base + offset
			i1 := i0 + step
			a0 := load_2c(amps, i0)
			a1 := load_2c(amps, i1)
			a0s := swap_re_im_2c(a0)
			a1s := swap_re_im_2c(a1)
			out0 := ((u00_re * a0 + u00_im * a0s) + u01_re * a1) + u01_im * a1s
			out1 := ((u10_re * a0 + u10_im * a0s) + u11_re * a1) + u11_im * a1s
			store_2c(mut amps, i0, out0)
			store_2c(mut amps, i1, out1)
		}
		return
	}
	a0r := amps[base].re
	a0i := amps[base].im
	a1r := amps[base + 1].re
	a1i := amps[base + 1].im
	amps[base].re = (u00r * a0r - u00i * a0i) + (u01r * a1r - u01i * a1i)
	amps[base].im = (u00r * a0i + u00i * a0r) + (u01r * a1i + u01i * a1r)
	amps[base + 1].re = (u10r * a0r - u10i * a0i) + (u11r * a1r - u11i * a1i)
	amps[base + 1].im = (u10r * a0i + u10i * a0r) + (u11r * a1i + u11i * a1r)
}

@[direct_array_access]
fn apply_1q_matrix_range(mut amps []complex.Complex, range_start int, range_len int, q int, m [8]f64) {
	step := 1 << q
	block := step << 1
	end := range_start + range_len
	u00r := m[0]
	u00i := m[1]
	u01r := m[2]
	u01i := m[3]
	u10r := m[4]
	u10i := m[5]
	u11r := m[6]
	u11i := m[7]
	if step == 1 {
		for i := range_start; i < end; i += 2 {
			a0r := amps[i].re
			a0i := amps[i].im
			a1r := amps[i + 1].re
			a1i := amps[i + 1].im
			amps[i].re = (u00r * a0r - u00i * a0i) + (u01r * a1r - u01i * a1i)
			amps[i].im = (u00r * a0i + u00i * a0r) + (u01r * a1i + u01i * a1r)
			amps[i + 1].re = (u10r * a0r - u10i * a0i) + (u11r * a1r - u11i * a1i)
			amps[i + 1].im = (u10r * a0i + u10i * a0r) + (u11r * a1i + u11i * a1r)
		}
		return
	}
	u00_re := simd.splat_f64x4(u00r)
	u00_im := simd.f64x4(-u00i, u00i, -u00i, u00i)
	u01_re := simd.splat_f64x4(u01r)
	u01_im := simd.f64x4(-u01i, u01i, -u01i, u01i)
	u10_re := simd.splat_f64x4(u10r)
	u10_im := simd.f64x4(-u10i, u10i, -u10i, u10i)
	u11_re := simd.splat_f64x4(u11r)
	u11_im := simd.f64x4(-u11i, u11i, -u11i, u11i)
	if step >= 4 {
		for base := range_start; base < end; base += block {
			for offset := 0; offset < step; offset += 4 {
				i0 := base + offset
				i1 := i0 + step
				a0 := load_2c(amps, i0)
				a1 := load_2c(amps, i1)
				b0 := load_2c(amps, i0 + 2)
				b1 := load_2c(amps, i1 + 2)
				a0s := swap_re_im_2c(a0)
				a1s := swap_re_im_2c(a1)
				b0s := swap_re_im_2c(b0)
				b1s := swap_re_im_2c(b1)
				store_2c(mut amps, i0, ((u00_re * a0 + u00_im * a0s) + u01_re * a1) + u01_im * a1s)
				store_2c(mut amps, i1, ((u10_re * a0 + u10_im * a0s) + u11_re * a1) + u11_im * a1s)
				store_2c(mut amps, i0 + 2, ((u00_re * b0 + u00_im * b0s) + u01_re * b1) +
					u01_im * b1s)
				store_2c(mut amps, i1 + 2, ((u10_re * b0 + u10_im * b0s) + u11_re * b1) +
					u11_im * b1s)
			}
		}
		return
	}
	for base := range_start; base < end; base += block {
		a0 := load_2c(amps, base)
		a1 := load_2c(amps, base + 2)
		a0s := swap_re_im_2c(a0)
		a1s := swap_re_im_2c(a1)
		store_2c(mut amps, base, ((u00_re * a0 + u00_im * a0s) + u01_re * a1) + u01_im * a1s)
		store_2c(mut amps, base + 2, ((u10_re * a0 + u10_im * a0s) + u11_re * a1) + u11_im * a1s)
	}
}

@[direct_array_access]
fn (mut sv StateVector) apply_1q_matrix(q int, m [8]f64) {
	dim := sv.amplitudes.len
	step := 1 << q
	block := step << 1
	num_blocks := dim / block
	if dim >= parallel_sv_threshold && num_blocks >= 4 {
		mut amps_ref := &sv.amplitudes
		sync.parallel_for(0, num_blocks, fn [mut amps_ref, block, step, m] (b int) {
			apply_1q_matrix_block(mut amps_ref, b * block, step, m)
		})
		return
	}
	apply_1q_matrix_range(mut sv.amplitudes, 0, dim, q, m)
}

@[direct_array_access; noalloc]
fn (mut sv StateVector) apply_1q_x(q int) {
	dim := sv.amplitudes.len
	step := 1 << q
	block := step << 1
	for base := 0; base < dim; base += block {
		for offset in 0 .. step {
			i0 := base + offset
			i1 := i0 + step
			tmp := sv.amplitudes[i0]
			sv.amplitudes[i0] = sv.amplitudes[i1]
			sv.amplitudes[i1] = tmp
		}
	}
}

@[direct_array_access; noalloc]
fn (mut sv StateVector) apply_1q_y(q int) {
	dim := sv.amplitudes.len
	step := 1 << q
	block := step << 1
	for base := 0; base < dim; base += block {
		for offset in 0 .. step {
			i0 := base + offset
			i1 := i0 + step
			a0r := sv.amplitudes[i0].re
			a0i := sv.amplitudes[i0].im
			a1r := sv.amplitudes[i1].re
			a1i := sv.amplitudes[i1].im
			sv.amplitudes[i0].re = a1i
			sv.amplitudes[i0].im = -a1r
			sv.amplitudes[i1].re = -a0i
			sv.amplitudes[i1].im = a0r
		}
	}
}

@[direct_array_access]
fn (mut sv StateVector) apply_1q_z(q int) {
	dim := sv.amplitudes.len
	step := 1 << q
	block := step << 1
	if step >= 4 {
		for base := 0; base < dim; base += block {
			for offset := 0; offset < step; offset += 4 {
				i1 := base + offset + step
				re := simd.f64x4(sv.amplitudes[i1].re, sv.amplitudes[i1 + 1].re,
					sv.amplitudes[i1 + 2].re, sv.amplitudes[i1 + 3].re).neg()
				im := simd.f64x4(sv.amplitudes[i1].im, sv.amplitudes[i1 + 1].im,
					sv.amplitudes[i1 + 2].im, sv.amplitudes[i1 + 3].im).neg()
				rea := re.to_array()
				ima := im.to_array()
				for lane in 0 .. 4 {
					sv.amplitudes[i1 + lane].re = rea[lane]
					sv.amplitudes[i1 + lane].im = ima[lane]
				}
			}
		}
		return
	}
	for base := 0; base < dim; base += block {
		for offset in 0 .. step {
			i1 := base + offset + step
			sv.amplitudes[i1].re = -sv.amplitudes[i1].re
			sv.amplitudes[i1].im = -sv.amplitudes[i1].im
		}
	}
}

@[direct_array_access]
fn apply_1q_h_block(mut amps []complex.Complex, base int, step int, inv_sqrt2 f64) {
	if step >= 4 {
		v_inv := simd.splat_f64x4(inv_sqrt2)
		for offset := 0; offset < step; offset += 4 {
			i0 := base + offset
			i1 := i0 + step
			a0r := simd.f64x4(amps[i0].re, amps[i0 + 1].re, amps[i0 + 2].re, amps[i0 + 3].re)
			a0i := simd.f64x4(amps[i0].im, amps[i0 + 1].im, amps[i0 + 2].im, amps[i0 + 3].im)
			a1r := simd.f64x4(amps[i1].re, amps[i1 + 1].re, amps[i1 + 2].re, amps[i1 + 3].re)
			a1i := simd.f64x4(amps[i1].im, amps[i1 + 1].im, amps[i1 + 2].im, amps[i1 + 3].im)
			r0 := (a0r + a1r) * v_inv
			im0 := (a0i + a1i) * v_inv
			r1 := (a0r - a1r) * v_inv
			im1 := (a0i - a1i) * v_inv
			r0a := r0.to_array()
			im0a := im0.to_array()
			r1a := r1.to_array()
			im1a := im1.to_array()
			for lane in 0 .. 4 {
				amps[i0 + lane].re = r0a[lane]
				amps[i0 + lane].im = im0a[lane]
				amps[i1 + lane].re = r1a[lane]
				amps[i1 + lane].im = im1a[lane]
			}
		}
		return
	}
	for offset in 0 .. step {
		i0 := base + offset
		i1 := i0 + step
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

@[direct_array_access]
fn (mut sv StateVector) apply_1q_h(q int) {
	dim := sv.amplitudes.len
	step := 1 << q
	block := step << 1
	inv_sqrt2 := 1.0 / math.sqrt2
	num_blocks := dim / block
	if dim >= parallel_sv_threshold && num_blocks >= 4 {
		mut amps_ref := &sv.amplitudes
		sync.parallel_for(0, num_blocks, fn [mut amps_ref, block, step, inv_sqrt2] (b int) {
			apply_1q_h_block(mut amps_ref, b * block, step, inv_sqrt2)
		})
		return
	}
	for base := 0; base < dim; base += block {
		apply_1q_h_block(mut sv.amplitudes, base, step, inv_sqrt2)
	}
}

@[direct_array_access; noalloc]
fn (mut sv StateVector) apply_1q_s(q int, sign f64) {
	dim := sv.amplitudes.len
	step := 1 << q
	block := step << 1
	for base := 0; base < dim; base += block {
		for offset in 0 .. step {
			i1 := base + offset + step
			r := sv.amplitudes[i1].re
			im := sv.amplitudes[i1].im
			sv.amplitudes[i1].re = -sign * im
			sv.amplitudes[i1].im = sign * r
		}
	}
}

@[direct_array_access]
fn apply_1q_phase_block(mut amps []complex.Complex, base int, step int, co f64, si f64) {
	if step >= 4 {
		v_co := simd.splat_f64x4(co)
		v_si := simd.splat_f64x4(si)
		for offset := 0; offset < step; offset += 4 {
			i1 := base + offset + step
			r := simd.f64x4(amps[i1].re, amps[i1 + 1].re, amps[i1 + 2].re, amps[i1 + 3].re)
			im := simd.f64x4(amps[i1].im, amps[i1 + 1].im, amps[i1 + 2].im, amps[i1 + 3].im)
			nr := v_co * r - v_si * im
			nim := v_co * im + v_si * r
			nra := nr.to_array()
			nima := nim.to_array()
			for lane in 0 .. 4 {
				amps[i1 + lane].re = nra[lane]
				amps[i1 + lane].im = nima[lane]
			}
		}
		return
	}
	for offset in 0 .. step {
		i1 := base + offset + step
		r := amps[i1].re
		im := amps[i1].im
		amps[i1].re = co * r - si * im
		amps[i1].im = co * im + si * r
	}
}

@[direct_array_access]
fn (mut sv StateVector) apply_1q_phase(q int, co f64, si f64) {
	dim := sv.amplitudes.len
	step := 1 << q
	block := step << 1
	num_blocks := dim / block
	if dim >= parallel_sv_threshold && num_blocks >= 4 {
		mut amps_ref := &sv.amplitudes
		sync.parallel_for(0, num_blocks, fn [mut amps_ref, block, step, co, si] (b int) {
			apply_1q_phase_block(mut amps_ref, b * block, step, co, si)
		})
		return
	}
	for base := 0; base < dim; base += block {
		apply_1q_phase_block(mut sv.amplitudes, base, step, co, si)
	}
}

@[direct_array_access]
fn apply_1q_rx_block(mut amps []complex.Complex, base int, step int, co f64, si f64) {
	if step >= 4 {
		v_co := simd.splat_f64x4(co)
		v_si := simd.splat_f64x4(si)
		for offset := 0; offset < step; offset += 4 {
			i0 := base + offset
			i1 := i0 + step
			a0r := simd.f64x4(amps[i0].re, amps[i0 + 1].re, amps[i0 + 2].re, amps[i0 + 3].re)
			a0i := simd.f64x4(amps[i0].im, amps[i0 + 1].im, amps[i0 + 2].im, amps[i0 + 3].im)
			a1r := simd.f64x4(amps[i1].re, amps[i1 + 1].re, amps[i1 + 2].re, amps[i1 + 3].re)
			a1i := simd.f64x4(amps[i1].im, amps[i1 + 1].im, amps[i1 + 2].im, amps[i1 + 3].im)
			r0 := v_co * a0r + v_si * a1i
			im0 := v_co * a0i - v_si * a1r
			r1 := v_co * a1r + v_si * a0i
			im1 := v_co * a1i - v_si * a0r
			r0a := r0.to_array()
			im0a := im0.to_array()
			r1a := r1.to_array()
			im1a := im1.to_array()
			for lane in 0 .. 4 {
				amps[i0 + lane].re = r0a[lane]
				amps[i0 + lane].im = im0a[lane]
				amps[i1 + lane].re = r1a[lane]
				amps[i1 + lane].im = im1a[lane]
			}
		}
		return
	}
	for offset in 0 .. step {
		i0 := base + offset
		i1 := i0 + step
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

@[direct_array_access]
fn (mut sv StateVector) apply_1q_rx(q int, co f64, si f64) {
	dim := sv.amplitudes.len
	step := 1 << q
	block := step << 1
	num_blocks := dim / block
	if dim >= parallel_sv_threshold && num_blocks >= 4 {
		mut amps_ref := &sv.amplitudes
		sync.parallel_for(0, num_blocks, fn [mut amps_ref, block, step, co, si] (b int) {
			apply_1q_rx_block(mut amps_ref, b * block, step, co, si)
		})
		return
	}
	for base := 0; base < dim; base += block {
		apply_1q_rx_block(mut sv.amplitudes, base, step, co, si)
	}
}

@[direct_array_access]
fn apply_1q_ry_block(mut amps []complex.Complex, base int, step int, co f64, si f64) {
	if step >= 4 {
		v_co := simd.splat_f64x4(co)
		v_si := simd.splat_f64x4(si)
		for offset := 0; offset < step; offset += 4 {
			i0 := base + offset
			i1 := i0 + step
			a0r := simd.f64x4(amps[i0].re, amps[i0 + 1].re, amps[i0 + 2].re, amps[i0 + 3].re)
			a0i := simd.f64x4(amps[i0].im, amps[i0 + 1].im, amps[i0 + 2].im, amps[i0 + 3].im)
			a1r := simd.f64x4(amps[i1].re, amps[i1 + 1].re, amps[i1 + 2].re, amps[i1 + 3].re)
			a1i := simd.f64x4(amps[i1].im, amps[i1 + 1].im, amps[i1 + 2].im, amps[i1 + 3].im)
			r0 := v_co * a0r - v_si * a1r
			im0 := v_co * a0i - v_si * a1i
			r1 := v_si * a0r + v_co * a1r
			im1 := v_si * a0i + v_co * a1i
			r0a := r0.to_array()
			im0a := im0.to_array()
			r1a := r1.to_array()
			im1a := im1.to_array()
			for lane in 0 .. 4 {
				amps[i0 + lane].re = r0a[lane]
				amps[i0 + lane].im = im0a[lane]
				amps[i1 + lane].re = r1a[lane]
				amps[i1 + lane].im = im1a[lane]
			}
		}
		return
	}
	for offset in 0 .. step {
		i0 := base + offset
		i1 := i0 + step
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

@[direct_array_access]
fn (mut sv StateVector) apply_1q_ry(q int, co f64, si f64) {
	dim := sv.amplitudes.len
	step := 1 << q
	block := step << 1
	num_blocks := dim / block
	if dim >= parallel_sv_threshold && num_blocks >= 4 {
		mut amps_ref := &sv.amplitudes
		sync.parallel_for(0, num_blocks, fn [mut amps_ref, block, step, co, si] (b int) {
			apply_1q_ry_block(mut amps_ref, b * block, step, co, si)
		})
		return
	}
	for base := 0; base < dim; base += block {
		apply_1q_ry_block(mut sv.amplitudes, base, step, co, si)
	}
}

@[direct_array_access]
fn apply_1q_rz_block(mut amps []complex.Complex, base int, step int, co f64, si f64) {
	if step >= 4 {
		v_co := simd.splat_f64x4(co)
		v_si := simd.splat_f64x4(si)
		for offset := 0; offset < step; offset += 4 {
			i0 := base + offset
			i1 := i0 + step
			a0r := simd.f64x4(amps[i0].re, amps[i0 + 1].re, amps[i0 + 2].re, amps[i0 + 3].re)
			a0i := simd.f64x4(amps[i0].im, amps[i0 + 1].im, amps[i0 + 2].im, amps[i0 + 3].im)
			a1r := simd.f64x4(amps[i1].re, amps[i1 + 1].re, amps[i1 + 2].re, amps[i1 + 3].re)
			a1i := simd.f64x4(amps[i1].im, amps[i1 + 1].im, amps[i1 + 2].im, amps[i1 + 3].im)
			r0 := v_co * a0r + v_si * a0i
			im0 := v_co * a0i - v_si * a0r
			r1 := v_co * a1r - v_si * a1i
			im1 := v_co * a1i + v_si * a1r
			r0a := r0.to_array()
			im0a := im0.to_array()
			r1a := r1.to_array()
			im1a := im1.to_array()
			for lane in 0 .. 4 {
				amps[i0 + lane].re = r0a[lane]
				amps[i0 + lane].im = im0a[lane]
				amps[i1 + lane].re = r1a[lane]
				amps[i1 + lane].im = im1a[lane]
			}
		}
		return
	}
	for offset in 0 .. step {
		i0 := base + offset
		i1 := i0 + step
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

@[direct_array_access]
fn (mut sv StateVector) apply_1q_rz(q int, co f64, si f64) {
	dim := sv.amplitudes.len
	step := 1 << q
	block := step << 1
	num_blocks := dim / block
	if dim >= parallel_sv_threshold && num_blocks >= 4 {
		mut amps_ref := &sv.amplitudes
		sync.parallel_for(0, num_blocks, fn [mut amps_ref, block, step, co, si] (b int) {
			apply_1q_rz_block(mut amps_ref, b * block, step, co, si)
		})
		return
	}
	for base := 0; base < dim; base += block {
		apply_1q_rz_block(mut sv.amplitudes, base, step, co, si)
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

@[direct_array_access; noalloc]
fn apply_2q_cx_range(mut amps []complex.Complex, range_start int, range_len int, ctrl int, tgt int) {
	end := range_start + range_len
	if tgt == ctrl + 1 {
		step_lo := 1 << ctrl
		block_hi := step_lo << 2
		tgt_mask := step_lo << 1
		if step_lo >= 4 {
			for hi_base := range_start; hi_base < end; hi_base += block_hi {
				base := hi_base + step_lo
				for off := 0; off < step_lo; off += 4 {
					i0 := base + off
					i1 := i0 + tgt_mask
					t0 := amps[i0]
					t1 := amps[i0 + 1]
					t2 := amps[i0 + 2]
					t3 := amps[i0 + 3]
					amps[i0] = amps[i1]
					amps[i0 + 1] = amps[i1 + 1]
					amps[i0 + 2] = amps[i1 + 2]
					amps[i0 + 3] = amps[i1 + 3]
					amps[i1] = t0
					amps[i1 + 1] = t1
					amps[i1 + 2] = t2
					amps[i1 + 3] = t3
				}
			}
			return
		}
		for hi_base := range_start; hi_base < end; hi_base += block_hi {
			base := hi_base + step_lo
			for off in 0 .. step_lo {
				i0 := base + off
				i1 := i0 + tgt_mask
				tmp := amps[i0]
				amps[i0] = amps[i1]
				amps[i1] = tmp
			}
		}
		return
	}
	q_lo := if ctrl < tgt { ctrl } else { tgt }
	q_hi := if ctrl < tgt { tgt } else { ctrl }
	step_lo := 1 << q_lo
	block_lo := step_lo << 1
	step_hi := 1 << q_hi
	block_hi := step_hi << 1
	ctrl_mask := 1 << ctrl
	tgt_mask := 1 << tgt
	for hi_base := range_start; hi_base < end; hi_base += block_hi {
		for mid_base := 0; mid_base < step_hi; mid_base += block_lo {
			base := hi_base + mid_base + ctrl_mask
			for lo_off in 0 .. step_lo {
				i0 := base + lo_off
				i1 := i0 + tgt_mask
				tmp := amps[i0]
				amps[i0] = amps[i1]
				amps[i1] = tmp
			}
		}
	}
}

@[direct_array_access; noalloc]
fn (mut sv StateVector) apply_2q_cx(ctrl int, tgt int) {
	apply_2q_cx_range(mut sv.amplitudes, 0, sv.amplitudes.len, ctrl, tgt)
}

@[direct_array_access]
fn apply_fused_tgt_cx_adj_vec4(mut amps []complex.Complex, range_start int, end int, step_lo int, mt [8]f64) {
	block_hi := step_lo << 2
	tgt_mask := step_lo << 1
	u00_re := simd.splat_f64x4(mt[0])
	u00_im := simd.f64x4(-mt[1], mt[1], -mt[1], mt[1])
	u01_re := simd.splat_f64x4(mt[2])
	u01_im := simd.f64x4(-mt[3], mt[3], -mt[3], mt[3])
	u10_re := simd.splat_f64x4(mt[4])
	u10_im := simd.f64x4(-mt[5], mt[5], -mt[5], mt[5])
	u11_re := simd.splat_f64x4(mt[6])
	u11_im := simd.f64x4(-mt[7], mt[7], -mt[7], mt[7])
	for hi_base := range_start; hi_base < end; hi_base += block_hi {
		for off := 0; off < step_lo; off += 4 {
			i0 := hi_base + off
			i1 := i0 + tgt_mask
			a0 := load_2c(amps, i0)
			a1 := load_2c(amps, i1)
			b0 := load_2c(amps, i0 + 2)
			b1 := load_2c(amps, i1 + 2)
			a0s := swap_re_im_2c(a0)
			a1s := swap_re_im_2c(a1)
			b0s := swap_re_im_2c(b0)
			b1s := swap_re_im_2c(b1)
			store_2c(mut amps, i0, ((u00_re * a0 + u00_im * a0s) + u01_re * a1) + u01_im * a1s)
			store_2c(mut amps, i1, ((u10_re * a0 + u10_im * a0s) + u11_re * a1) + u11_im * a1s)
			store_2c(mut amps, i0 + 2, ((u00_re * b0 + u00_im * b0s) + u01_re * b1) + u01_im * b1s)
			store_2c(mut amps, i1 + 2, ((u10_re * b0 + u10_im * b0s) + u11_re * b1) + u11_im * b1s)
		}
		c1_base := hi_base + step_lo
		for off := 0; off < step_lo; off += 4 {
			i0 := c1_base + off
			i1 := i0 + tgt_mask
			a0 := load_2c(amps, i0)
			a1 := load_2c(amps, i1)
			b0 := load_2c(amps, i0 + 2)
			b1 := load_2c(amps, i1 + 2)
			a0s := swap_re_im_2c(a0)
			a1s := swap_re_im_2c(a1)
			b0s := swap_re_im_2c(b0)
			b1s := swap_re_im_2c(b1)
			store_2c(mut amps, i1, ((u00_re * a0 + u00_im * a0s) + u01_re * a1) + u01_im * a1s)
			store_2c(mut amps, i0, ((u10_re * a0 + u10_im * a0s) + u11_re * a1) + u11_im * a1s)
			store_2c(mut amps, i1 + 2, ((u00_re * b0 + u00_im * b0s) + u01_re * b1) + u01_im * b1s)
			store_2c(mut amps, i0 + 2, ((u10_re * b0 + u10_im * b0s) + u11_re * b1) + u11_im * b1s)
		}
	}
}

// apply_fused_tgt_cx_range applies CX(ctrl, tgt) * (I_ctrl x U_tgt) over [range_start, range_start+range_len).
// On the ctrl=0 half it applies U_tgt normally; on the ctrl=1 half it applies U_tgt
// and writes the two outputs swapped, eliminating the separate CX memory pass entirely.
@[direct_array_access]
fn apply_fused_tgt_cx_range(mut amps []complex.Complex, range_start int, range_len int, ctrl int, tgt int, mt [8]f64) {
	end := range_start + range_len
	if tgt == ctrl + 1 {
		step_lo := 1 << ctrl
		if step_lo >= 4 {
			apply_fused_tgt_cx_adj_vec4(mut amps, range_start, end, step_lo, mt)
			return
		}
		if step_lo == 2 {
			u00_re := simd.splat_f64x4(mt[0])
			u00_im := simd.f64x4(-mt[1], mt[1], -mt[1], mt[1])
			u01_re := simd.splat_f64x4(mt[2])
			u01_im := simd.f64x4(-mt[3], mt[3], -mt[3], mt[3])
			u10_re := simd.splat_f64x4(mt[4])
			u10_im := simd.f64x4(-mt[5], mt[5], -mt[5], mt[5])
			u11_re := simd.splat_f64x4(mt[6])
			u11_im := simd.f64x4(-mt[7], mt[7], -mt[7], mt[7])
			for hi_base := range_start; hi_base < end; hi_base += 8 {
				a0 := load_2c(amps, hi_base)
				a1 := load_2c(amps, hi_base + 4)
				b0 := load_2c(amps, hi_base + 2)
				b1 := load_2c(amps, hi_base + 6)
				a0s := swap_re_im_2c(a0)
				a1s := swap_re_im_2c(a1)
				b0s := swap_re_im_2c(b0)
				b1s := swap_re_im_2c(b1)
				store_2c(mut amps, hi_base, ((u00_re * a0 + u00_im * a0s) + u01_re * a1) +
					u01_im * a1s)
				store_2c(mut amps, hi_base + 4, ((u10_re * a0 + u10_im * a0s) + u11_re * a1) +
					u11_im * a1s)
				store_2c(mut amps, hi_base + 6, ((u00_re * b0 + u00_im * b0s) + u01_re * b1) +
					u01_im * b1s)
				store_2c(mut amps, hi_base + 2, ((u10_re * b0 + u10_im * b0s) + u11_re * b1) +
					u11_im * b1s)
			}
			return
		}
		u00r := mt[0]
		u00i := mt[1]
		u01r := mt[2]
		u01i := mt[3]
		u10r := mt[4]
		u10i := mt[5]
		u11r := mt[6]
		u11i := mt[7]
		block_hi := step_lo << 2
		tgt_mask := step_lo << 1
		for hi_base := range_start; hi_base < end; hi_base += block_hi {
			for off in 0 .. step_lo {
				i00 := hi_base + off
				i01 := i00 + tgt_mask
				a00r := amps[i00].re
				a00i := amps[i00].im
				a01r := amps[i01].re
				a01i := amps[i01].im
				amps[i00].re = (u00r * a00r - u00i * a00i) + (u01r * a01r - u01i * a01i)
				amps[i00].im = (u00r * a00i + u00i * a00r) + (u01r * a01i + u01i * a01r)
				amps[i01].re = (u10r * a00r - u10i * a00i) + (u11r * a01r - u11i * a01i)
				amps[i01].im = (u10r * a00i + u10i * a00r) + (u11r * a01i + u11i * a01r)

				i10 := i00 + step_lo
				i11 := i10 + tgt_mask
				a10r := amps[i10].re
				a10i := amps[i10].im
				a11r := amps[i11].re
				a11i := amps[i11].im
				amps[i11].re = (u00r * a10r - u00i * a10i) + (u01r * a11r - u01i * a11i)
				amps[i11].im = (u00r * a10i + u00i * a10r) + (u01r * a11i + u01i * a11r)
				amps[i10].re = (u10r * a10r - u10i * a10i) + (u11r * a11r - u11i * a11i)
				amps[i10].im = (u10r * a10i + u10i * a10r) + (u11r * a11i + u11i * a11r)
			}
		}
		return
	}
	u00r := mt[0]
	u00i := mt[1]
	u01r := mt[2]
	u01i := mt[3]
	u10r := mt[4]
	u10i := mt[5]
	u11r := mt[6]
	u11i := mt[7]
	q_lo := if ctrl < tgt { ctrl } else { tgt }
	q_hi := if ctrl < tgt { tgt } else { ctrl }
	step_lo := 1 << q_lo
	block_lo := step_lo << 1
	step_hi := 1 << q_hi
	block_hi := step_hi << 1
	ctrl_mask := 1 << ctrl
	tgt_mask := 1 << tgt
	for hi_base := range_start; hi_base < end; hi_base += block_hi {
		for mid_base := 0; mid_base < step_hi; mid_base += block_lo {
			base0 := hi_base + mid_base
			for lo_off in 0 .. step_lo {
				i00 := base0 + lo_off
				i01 := i00 + tgt_mask
				a00r := amps[i00].re
				a00i := amps[i00].im
				a01r := amps[i01].re
				a01i := amps[i01].im
				amps[i00].re = (u00r * a00r - u00i * a00i) + (u01r * a01r - u01i * a01i)
				amps[i00].im = (u00r * a00i + u00i * a00r) + (u01r * a01i + u01i * a01r)
				amps[i01].re = (u10r * a00r - u10i * a00i) + (u11r * a01r - u11i * a01i)
				amps[i01].im = (u10r * a00i + u10i * a00r) + (u11r * a01i + u11i * a01r)

				i10 := i00 + ctrl_mask
				i11 := i10 + tgt_mask
				a10r := amps[i10].re
				a10i := amps[i10].im
				a11r := amps[i11].re
				a11i := amps[i11].im
				amps[i11].re = (u00r * a10r - u00i * a10i) + (u01r * a11r - u01i * a11i)
				amps[i11].im = (u00r * a10i + u00i * a10r) + (u01r * a11i + u01i * a11r)
				amps[i10].re = (u10r * a10r - u10i * a10i) + (u11r * a11r - u11i * a11i)
				amps[i10].im = (u10r * a10i + u10i * a10r) + (u11r * a11i + u11i * a11r)
			}
		}
	}
}

// apply_fused_ctrl_cx_range applies CX(ctrl, tgt) * (U_ctrl x I_tgt) over [range_start, range_start+range_len).
@[direct_array_access; noalloc]
fn apply_fused_ctrl_cx_range(mut amps []complex.Complex, range_start int, range_len int, ctrl int, mc [8]f64, tgt int) {
	end := range_start + range_len
	c00r := mc[0]
	c00i := mc[1]
	c01r := mc[2]
	c01i := mc[3]
	c10r := mc[4]
	c10i := mc[5]
	c11r := mc[6]
	c11i := mc[7]
	q_lo := if ctrl < tgt { ctrl } else { tgt }
	q_hi := if ctrl < tgt { tgt } else { ctrl }
	step_lo := 1 << q_lo
	block_lo := step_lo << 1
	step_hi := 1 << q_hi
	block_hi := step_hi << 1
	ctrl_mask := 1 << ctrl
	tgt_mask := 1 << tgt
	for hi_base := range_start; hi_base < end; hi_base += block_hi {
		for mid_base := 0; mid_base < step_hi; mid_base += block_lo {
			base0 := hi_base + mid_base
			for lo_off in 0 .. step_lo {
				i00 := base0 + lo_off
				i10 := i00 + ctrl_mask
				i01 := i00 + tgt_mask
				i11 := i10 + tgt_mask
				a00r := amps[i00].re
				a00i := amps[i00].im
				a10r := amps[i10].re
				a10i := amps[i10].im
				a01r := amps[i01].re
				a01i := amps[i01].im
				a11r := amps[i11].re
				a11i := amps[i11].im

				amps[i00].re = (c00r * a00r - c00i * a00i) + (c01r * a10r - c01i * a10i)
				amps[i00].im = (c00r * a00i + c00i * a00r) + (c01r * a10i + c01i * a10r)
				amps[i11].re = (c10r * a00r - c10i * a00i) + (c11r * a10r - c11i * a10i)
				amps[i11].im = (c10r * a00i + c10i * a00r) + (c11r * a10i + c11i * a10r)

				amps[i01].re = (c00r * a01r - c00i * a01i) + (c01r * a11r - c01i * a11i)
				amps[i01].im = (c00r * a01i + c00i * a01r) + (c01r * a11i + c01i * a11r)
				amps[i10].re = (c10r * a01r - c10i * a01i) + (c11r * a11r - c11i * a11i)
				amps[i10].im = (c10r * a01i + c10i * a01r) + (c11r * a11i + c11i * a11r)
			}
		}
	}
}

// apply_fused_1q_1q_cx_range applies CX(ctrl, tgt) * (U_ctrl x U_tgt) over [range_start, range_start+range_len),
// replacing 3 full statevector passes (U_ctrl, U_tgt, CX) with 1 vectorized pass.
@[direct_array_access]
fn apply_fused_1q_1q_cx_range(mut amps []complex.Complex, range_start int, range_len int, ctrl int, mc [8]f64, tgt int, mt [8]f64) {
	end := range_start + range_len
	c00r := mc[0]
	c00i := mc[1]
	c01r := mc[2]
	c01i := mc[3]
	c10r := mc[4]
	c10i := mc[5]
	c11r := mc[6]
	c11i := mc[7]
	t00r := mt[0]
	t00i := mt[1]
	t01r := mt[2]
	t01i := mt[3]
	t10r := mt[4]
	t10i := mt[5]
	t11r := mt[6]
	t11i := mt[7]
	if ctrl == 0 && tgt == 1 {
		t00_re := simd.splat_f64x4(t00r)
		t00_im := simd.f64x4(-t00i, t00i, -t00i, t00i)
		t01_re := simd.splat_f64x4(t01r)
		t01_im := simd.f64x4(-t01i, t01i, -t01i, t01i)
		t10_re := simd.splat_f64x4(t10r)
		t10_im := simd.f64x4(-t10i, t10i, -t10i, t10i)
		t11_re := simd.splat_f64x4(t11r)
		t11_im := simd.f64x4(-t11i, t11i, -t11i, t11i)
		c00_re := simd.splat_f64x4(c00r)
		c00_im := simd.f64x4(-c00i, c00i, -c00i, c00i)
		c01_re := simd.splat_f64x4(c01r)
		c01_im := simd.f64x4(-c01i, c01i, -c01i, c01i)
		c10_re := simd.splat_f64x4(c10r)
		c10_im := simd.f64x4(-c10i, c10i, -c10i, c10i)
		c11_re := simd.splat_f64x4(c11r)
		c11_im := simd.f64x4(-c11i, c11i, -c11i, c11i)
		for base := range_start; base < end; base += 4 {
			// v0 = [a00, a10] (q1=0), v1 = [a01, a11] (q1=1)
			v0 := load_2c(amps, base)
			v1 := load_2c(amps, base + 2)
			v0s := swap_re_im_2c(v0)
			v1s := swap_re_im_2c(v1)
			// Apply U_1 (mt) to (v0, v1) -> u0 = [b00, b10], u1 = [b01, b11]
			u0a := (((t00_re * v0 + t00_im * v0s) + t01_re * v1) + t01_im * v1s).to_array()
			u1a := (((t10_re * v0 + t10_im * v0s) + t11_re * v1) + t11_im * v1s).to_array()
			// Transpose to p0 = [b00, b01] (q0=0), p1 = [b10, b11] (q0=1)
			p0 := simd.f64x4(u0a[0], u0a[1], u1a[0], u1a[1])
			p1 := simd.f64x4(u0a[2], u0a[3], u1a[2], u1a[3])
			p0s := swap_re_im_2c(p0)
			p1s := swap_re_im_2c(p1)
			// Apply U_0 (mc) to (p0, p1) -> q0_out = [c00, c01], q1_out = [c10, c11]
			q0a := (((c00_re * p0 + c00_im * p0s) + c01_re * p1) + c01_im * p1s).to_array()
			q1a := (((c10_re * p0 + c10_im * p0s) + c11_re * p1) + c11_im * p1s).to_array()
			// Apply CX(0, 1): swap c10 and c11 -> base: [c00, c11], base+2: [c01, c10]
			store_2c(mut amps, base, simd.f64x4(q0a[0], q0a[1], q1a[2], q1a[3]))
			store_2c(mut amps, base + 2, simd.f64x4(q0a[2], q0a[3], q1a[0], q1a[1]))
		}
		return
	}
	q_lo := if ctrl < tgt { ctrl } else { tgt }
	q_hi := if ctrl < tgt { tgt } else { ctrl }
	step_lo := 1 << q_lo
	block_lo := step_lo << 1
	step_hi := 1 << q_hi
	block_hi := step_hi << 1
	ctrl_mask := 1 << ctrl
	tgt_mask := 1 << tgt
	for hi_base := range_start; hi_base < end; hi_base += block_hi {
		for mid_base := 0; mid_base < step_hi; mid_base += block_lo {
			base0 := hi_base + mid_base
			for lo_off in 0 .. step_lo {
				i00 := base0 + lo_off
				i10 := i00 + ctrl_mask
				i01 := i00 + tgt_mask
				i11 := i10 + tgt_mask
				a00r := amps[i00].re
				a00i := amps[i00].im
				a10r := amps[i10].re
				a10i := amps[i10].im
				a01r := amps[i01].re
				a01i := amps[i01].im
				a11r := amps[i11].re
				a11i := amps[i11].im

				b00r := (c00r * a00r - c00i * a00i) + (c01r * a10r - c01i * a10i)
				b00i := (c00r * a00i + c00i * a00r) + (c01r * a10i + c01i * a10r)
				b10r := (c10r * a00r - c10i * a00i) + (c11r * a10r - c11i * a10i)
				b10i := (c10r * a00i + c10i * a00r) + (c11r * a10i + c11i * a10r)
				b01r := (c00r * a01r - c00i * a01i) + (c01r * a11r - c01i * a11i)
				b01i := (c00r * a01i + c00i * a01r) + (c01r * a11i + c01i * a11r)
				b11r := (c10r * a01r - c10i * a01i) + (c11r * a11r - c11i * a11i)
				b11i := (c10r * a01i + c10i * a01r) + (c11r * a11i + c11i * a11r)

				amps[i00].re = (t00r * b00r - t00i * b00i) + (t01r * b01r - t01i * b01i)
				amps[i00].im = (t00r * b00i + t00i * b00r) + (t01r * b01i + t01i * b01r)
				amps[i01].re = (t10r * b00r - t10i * b00i) + (t11r * b01r - t11i * b01i)
				amps[i01].im = (t10r * b00i + t10i * b00r) + (t11r * b01i + t11i * b01r)
				amps[i11].re = (t00r * b10r - t00i * b10i) + (t01r * b11r - t01i * b11i)
				amps[i11].im = (t00r * b10i + t00i * b10r) + (t01r * b11i + t01i * b11r)
				amps[i10].re = (t10r * b10r - t10i * b10i) + (t11r * b11r - t11i * b11i)
				amps[i10].im = (t10r * b10i + t10i * b10r) + (t11r * b11i + t11i * b11r)
			}
		}
	}
}

@[direct_array_access; noalloc]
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
	for hi_base := 0; hi_base < dim; hi_base += block_hi {
		for mid_base := 0; mid_base < step_hi; mid_base += block_lo {
			base := hi_base + mid_base + ctrl_mask
			for lo_off in 0 .. step_lo {
				i0 := base + lo_off
				i1 := i0 + tgt_mask
				a0r := sv.amplitudes[i0].re
				a0i := sv.amplitudes[i0].im
				a1r := sv.amplitudes[i1].re
				a1i := sv.amplitudes[i1].im
				sv.amplitudes[i0].re = a1i
				sv.amplitudes[i0].im = -a1r
				sv.amplitudes[i1].re = -a0i
				sv.amplitudes[i1].im = a0r
			}
		}
	}
}

@[direct_array_access; noalloc]
fn (mut sv StateVector) apply_2q_cz(q0 int, q1 int) {
	dim := sv.amplitudes.len
	q_lo := if q0 < q1 { q0 } else { q1 }
	q_hi := if q0 < q1 { q1 } else { q0 }
	step_lo := 1 << q_lo
	block_lo := step_lo << 1
	step_hi := 1 << q_hi
	block_hi := step_hi << 1
	both_mask := step_lo + step_hi
	for hi_base := 0; hi_base < dim; hi_base += block_hi {
		for mid_base := 0; mid_base < step_hi; mid_base += block_lo {
			base := hi_base + mid_base + both_mask
			for lo_off in 0 .. step_lo {
				i11 := base + lo_off
				sv.amplitudes[i11].re = -sv.amplitudes[i11].re
				sv.amplitudes[i11].im = -sv.amplitudes[i11].im
			}
		}
	}
}

@[direct_array_access; noalloc]
fn (mut sv StateVector) apply_2q_swap(q0 int, q1 int) {
	dim := sv.amplitudes.len
	q_lo := if q0 < q1 { q0 } else { q1 }
	q_hi := if q0 < q1 { q1 } else { q0 }
	step_lo := 1 << q_lo
	block_lo := step_lo << 1
	step_hi := 1 << q_hi
	block_hi := step_hi << 1
	for hi_base := 0; hi_base < dim; hi_base += block_hi {
		for mid_base := 0; mid_base < step_hi; mid_base += block_lo {
			base := hi_base + mid_base
			for lo_off in 0 .. step_lo {
				i_lo := base + lo_off + step_lo
				i_hi := base + lo_off + step_hi
				tmp := sv.amplitudes[i_lo]
				sv.amplitudes[i_lo] = sv.amplitudes[i_hi]
				sv.amplitudes[i_hi] = tmp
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
	for hi_base := 0; hi_base < dim; hi_base += block_hi {
		for mid_base := 0; mid_base < step_hi; mid_base += block_lo {
			base := hi_base + mid_base + ctrl_mask
			for lo_off in 0 .. step_lo {
				i0 := base + lo_off
				i1 := i0 + tgt_mask
				a0r := sv.amplitudes[i0].re
				a0i := sv.amplitudes[i0].im
				a1r := sv.amplitudes[i1].re
				a1i := sv.amplitudes[i1].im
				sv.amplitudes[i0].re = co * a0r + si * a1i
				sv.amplitudes[i0].im = co * a0i - si * a1r
				sv.amplitudes[i1].re = co * a1r + si * a0i
				sv.amplitudes[i1].im = co * a1i - si * a0r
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
	for hi_base := 0; hi_base < dim; hi_base += block_hi {
		for mid_base := 0; mid_base < step_hi; mid_base += block_lo {
			base := hi_base + mid_base + ctrl_mask
			for lo_off in 0 .. step_lo {
				i0 := base + lo_off
				i1 := i0 + tgt_mask
				a0r := sv.amplitudes[i0].re
				a0i := sv.amplitudes[i0].im
				a1r := sv.amplitudes[i1].re
				a1i := sv.amplitudes[i1].im
				sv.amplitudes[i0].re = co * a0r - si * a1r
				sv.amplitudes[i0].im = co * a0i - si * a1i
				sv.amplitudes[i1].re = si * a0r + co * a1r
				sv.amplitudes[i1].im = si * a0i + co * a1i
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
	for hi_base := 0; hi_base < dim; hi_base += block_hi {
		for mid_base := 0; mid_base < step_hi; mid_base += block_lo {
			base := hi_base + mid_base + ctrl_mask
			for lo_off in 0 .. step_lo {
				i0 := base + lo_off
				i1 := i0 + tgt_mask
				a0r := sv.amplitudes[i0].re
				a0i := sv.amplitudes[i0].im
				a1r := sv.amplitudes[i1].re
				a1i := sv.amplitudes[i1].im
				sv.amplitudes[i0].re = co * a0r + si * a0i
				sv.amplitudes[i0].im = co * a0i - si * a0r
				sv.amplitudes[i1].re = co * a1r - si * a1i
				sv.amplitudes[i1].im = co * a1i + si * a1r
			}
		}
	}
}

@[direct_array_access; noalloc]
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
	for h3 := 0; h3 < dim; h3 += b2 {
		for h2 := 0; h2 < s2; h2 += b1 {
			for h1 := 0; h1 < s1; h1 += b0 {
				base := h3 + h2 + h1 + ctrl_mask
				for h0 in 0 .. s0 {
					i0 := base + h0
					i1 := i0 + tgt_mask
					tmp := sv.amplitudes[i0]
					sv.amplitudes[i0] = sv.amplitudes[i1]
					sv.amplitudes[i1] = tmp
				}
			}
		}
	}
}

@[inline]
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

fn (mut sv StateVector) apply_gate_unchecked(g core.Gate) ! {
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

// apply_gate mutates the state vector by applying unitary gate `g` in canonical little-endian ordering.
pub fn (mut sv StateVector) apply_gate(g core.Gate) ! {
	sv.validate_gate(g)!
	sv.apply_gate_unchecked(g)!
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
	for base := 0; base < dim; base += block {
		for offset in 0 .. step {
			i1 := base + offset + step
			a := sv.amplitudes[i1]
			p1 += a.re * a.re + a.im * a.im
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
			if outcome == 0 {
				sv.amplitudes[i0].re *= inv_norm
				sv.amplitudes[i0].im *= inv_norm
				sv.amplitudes[i1].re = 0.0
				sv.amplitudes[i1].im = 0.0
			} else {
				sv.amplitudes[i0].re = 0.0
				sv.amplitudes[i0].im = 0.0
				sv.amplitudes[i1].re *= inv_norm
				sv.amplitudes[i1].im *= inv_norm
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

const l1_chunk_qubits = 10 // 1024 amplitudes = 16 KiB (fits cleanly in 32 KiB L1d cache)

enum FusedQueueKind {
	op_1q
	op_1q_1q_cx
	op_tgt_cx
	op_ctrl_cx
	op_cx
}

struct FusedQueueOp {
	kind FusedQueueKind
	q0   int
	q1   int
	m0   [8]f64
	m1   [8]f64
}

@[inline]
fn fuse_ry_rz_stack(ry_theta f64, rz_theta f64) [8]f64 {
	hy := ry_theta * 0.5
	hz := rz_theta * 0.5
	cy := math.cos(hy)
	sy := math.sin(hy)
	cz := math.cos(hz)
	sz := math.sin(hz)
	return [
		cz * cy,
		-sz * cy,
		-cz * sy,
		sz * sy,
		cz * sy,
		sz * sy,
		cz * cy,
		sz * cy,
	]!
}

@[inline]
fn resolve_pending_matrix(count u8, gate core.Gate, mat [8]f64) ![8]f64 {
	if count == 1 {
		return gate_to_stack_1q(gate)!
	}
	return mat
}

fn (mut sv StateVector) flush_pending_one(q int, count u8, gate core.Gate, mat [8]f64) ! {
	if count == 1 {
		sv.apply_1q_fast(gate)!
	} else {
		sv.apply_1q_matrix(q, mat)
	}
}

@[direct_array_access]
fn (mut sv StateVector) apply_circuit_small(circ core.Circuit) ![]int {
	mut clbits := if circ.num_clbits > 0 { []int{len: circ.num_clbits} } else { []int{} }
	n := sv.num_qubits
	mut pending_count := [16]u8{}
	mut pending_op_idx := [16]int{}
	mut pending_mat := [16][8]f64{}

	for op_idx, op in circ.ops {
		match op.kind {
			.gate {
				g := op.gate
				if g.targets.len == 1 {
					q := g.targets[0]
					if q < 0 || q >= n || int(g.kind) > int(core.GateKind.phase) {
						sv.validate_gate(g)!
					}
					if pending_count[q] == 0 {
						pending_count[q] = 1
						pending_op_idx[q] = op_idx
					} else if pending_count[q] == 1 {
						prev := circ.ops[pending_op_idx[q]].gate
						if prev.kind == .ry && g.kind == .rz && prev.params.len == 1
							&& g.params.len == 1 {
							pending_mat[q] = fuse_ry_rz_stack(prev.params[0], g.params[0])
						} else {
							pm := gate_to_stack_1q(prev)!
							gm := gate_to_stack_1q(g)!
							pending_mat[q] = mul_2x2_stack(gm, pm)
						}
						pending_count[q] = 2
					} else {
						gm := gate_to_stack_1q(g)!
						pending_mat[q] = mul_2x2_stack(gm, pending_mat[q])
					}
				} else if g.kind == .cx && g.targets.len == 2 {
					ctrl := g.targets[0]
					tgt := g.targets[1]
					if ctrl < 0 || ctrl >= n || tgt < 0 || tgt >= n || ctrl == tgt {
						sv.validate_gate(g)!
					}
					hc := pending_count[ctrl] != 0
					ht := pending_count[tgt] != 0
					if hc && ht {
						mc := resolve_pending_matrix(pending_count[ctrl],
							circ.ops[pending_op_idx[ctrl]].gate, pending_mat[ctrl])!
						mt := resolve_pending_matrix(pending_count[tgt],
							circ.ops[pending_op_idx[tgt]].gate, pending_mat[tgt])!
						pending_count[ctrl] = 0
						pending_count[tgt] = 0
						apply_fused_1q_1q_cx_range(mut sv.amplitudes, 0, sv.amplitudes.len,
							ctrl, mc, tgt, mt)
					} else if ht {
						mt := resolve_pending_matrix(pending_count[tgt],
							circ.ops[pending_op_idx[tgt]].gate, pending_mat[tgt])!
						pending_count[tgt] = 0
						apply_fused_tgt_cx_range(mut sv.amplitudes, 0, sv.amplitudes.len, ctrl,
							tgt, mt)
					} else if hc {
						mc := resolve_pending_matrix(pending_count[ctrl],
							circ.ops[pending_op_idx[ctrl]].gate, pending_mat[ctrl])!
						pending_count[ctrl] = 0
						apply_fused_ctrl_cx_range(mut sv.amplitudes, 0, sv.amplitudes.len,
							ctrl, mc, tgt)
					} else {
						apply_2q_cx_range(mut sv.amplitudes, 0, sv.amplitudes.len, ctrl, tgt)
					}
				} else {
					sv.validate_gate(g)!
					for q in g.targets {
						if pending_count[q] != 0 {
							sv.flush_pending_one(q, pending_count[q],
								circ.ops[pending_op_idx[q]].gate, pending_mat[q])!
							pending_count[q] = 0
						}
					}
					sv.apply_gate_unchecked(g)!
				}
			}
			.measure {
				q := op.qubits[0]
				if q < 0 || q >= n {
					return error('vql.sim: measure qubit ${q} out of range [0, ${n - 1}]')
				}
				if pending_count[q] != 0 {
					sv.flush_pending_one(q, pending_count[q], circ.ops[pending_op_idx[q]].gate,
						pending_mat[q])!
					pending_count[q] = 0
				}
				bit := sv.measure_qubit(q)!
				clbits[op.clbits[0]] = bit
			}
			.reset {
				q := op.qubits[0]
				if q < 0 || q >= n {
					return error('vql.sim: reset qubit ${q} out of range [0, ${n - 1}]')
				}
				if pending_count[q] != 0 {
					sv.flush_pending_one(q, pending_count[q], circ.ops[pending_op_idx[q]].gate,
						pending_mat[q])!
					pending_count[q] = 0
				}
				sv.reset_qubit(q)!
			}
			.barrier {
				for q in op.qubits {
					if q >= 0 && q < n && pending_count[q] != 0 {
						sv.flush_pending_one(q, pending_count[q],
							circ.ops[pending_op_idx[q]].gate, pending_mat[q])!
						pending_count[q] = 0
					}
				}
			}
		}
	}
	for q in 0 .. n {
		if pending_count[q] != 0 {
			sv.flush_pending_one(q, pending_count[q], circ.ops[pending_op_idx[q]].gate,
				pending_mat[q])!
			pending_count[q] = 0
		}
	}
	return clbits
}

@[inline]
fn exec_fused_queue_op(mut amps []complex.Complex, range_start int, range_len int, op FusedQueueOp) {
	match op.kind {
		.op_1q { apply_1q_matrix_range(mut amps, range_start, range_len, op.q0, op.m0) }
		.op_1q_1q_cx {
			apply_fused_1q_1q_cx_range(mut amps, range_start, range_len, op.q0, op.m0, op.q1, op.m1)
		}
		.op_tgt_cx {
			apply_fused_tgt_cx_range(mut amps, range_start, range_len, op.q0, op.q1, op.m0)
		}
		.op_ctrl_cx {
			apply_fused_ctrl_cx_range(mut amps, range_start, range_len, op.q0, op.m0, op.q1)
		}
		.op_cx { apply_2q_cx_range(mut amps, range_start, range_len, op.q0, op.q1) }
	}
}

// apply_circuit executes all operations of `circ` on the state vector (with automatic 1-qubit, 1q+CX gate fusion, and L1 cache blocking) and returns classical register bits.
@[direct_array_access]
pub fn (mut sv StateVector) apply_circuit(circ core.Circuit) ![]int {
	if circ.num_qubits != sv.num_qubits {
		return error('vql.sim: circuit has ${circ.num_qubits} qubits, state vector has ${sv.num_qubits}')
	}
	n := sv.num_qubits
	if n <= l1_chunk_qubits {
		return sv.apply_circuit_small(circ)
	}
	mut clbits := if circ.num_clbits > 0 { []int{len: circ.num_clbits} } else { []int{} }
	dim := sv.amplitudes.len
	chunk := 1 << l1_chunk_qubits
	mut pending_count := [32]u8{}
	mut pending_op_idx := [32]int{}
	mut pending_mat := [32][8]f64{}
	mut l1_queue := [16]FusedQueueOp{}
	mut l1_len := 0

	for op_idx, op in circ.ops {
		match op.kind {
			.gate {
				g := op.gate
				if g.targets.len == 1 {
					q := g.targets[0]
					if q < 0 || q >= n || int(g.kind) > int(core.GateKind.phase) {
						sv.validate_gate(g)!
					}
					if pending_count[q] == 0 {
						pending_count[q] = 1
						pending_op_idx[q] = op_idx
					} else if pending_count[q] == 1 {
						prev := circ.ops[pending_op_idx[q]].gate
						if prev.kind == .ry && g.kind == .rz && prev.params.len == 1
							&& g.params.len == 1 {
							pending_mat[q] = fuse_ry_rz_stack(prev.params[0], g.params[0])
						} else {
							pm := gate_to_stack_1q(prev)!
							gm := gate_to_stack_1q(g)!
							pending_mat[q] = mul_2x2_stack(gm, pm)
						}
						pending_count[q] = 2
					} else {
						gm := gate_to_stack_1q(g)!
						pending_mat[q] = mul_2x2_stack(gm, pending_mat[q])
					}
				} else if g.kind == .cx && g.targets.len == 2 {
					ctrl := g.targets[0]
					tgt := g.targets[1]
					if ctrl < 0 || ctrl >= n || tgt < 0 || tgt >= n || ctrl == tgt {
						sv.validate_gate(g)!
					}
					hc := pending_count[ctrl] != 0
					ht := pending_count[tgt] != 0
					in_l1 := ctrl < l1_chunk_qubits && tgt < l1_chunk_qubits
					if !in_l1 && l1_len > 0 {
						if l1_len == 1 {
							exec_fused_queue_op(mut sv.amplitudes, 0, dim, l1_queue[0])
						} else {
							for cb := 0; cb < dim; cb += chunk {
								for k in 0 .. l1_len {
									exec_fused_queue_op(mut sv.amplitudes, cb, chunk, l1_queue[k])
								}
							}
						}
						l1_len = 0
					}
					if hc && ht {
						mc := resolve_pending_matrix(pending_count[ctrl],
							circ.ops[pending_op_idx[ctrl]].gate, pending_mat[ctrl])!
						mt := resolve_pending_matrix(pending_count[tgt],
							circ.ops[pending_op_idx[tgt]].gate, pending_mat[tgt])!
						pending_count[ctrl] = 0
						pending_count[tgt] = 0
						if in_l1 {
							if l1_len == 16 {
								for cb := 0; cb < dim; cb += chunk {
									for k in 0 .. l1_len {
										exec_fused_queue_op(mut sv.amplitudes, cb, chunk,
											l1_queue[k])
									}
								}
								l1_len = 0
							}
							l1_queue[l1_len] = FusedQueueOp{
								kind: .op_1q_1q_cx
								q0:   ctrl
								q1:   tgt
								m0:   mc
								m1:   mt
							}
							l1_len++
						} else {
							apply_fused_1q_1q_cx_range(mut sv.amplitudes, 0, dim, ctrl, mc, tgt,
								mt)
						}
					} else if ht {
						mt := resolve_pending_matrix(pending_count[tgt],
							circ.ops[pending_op_idx[tgt]].gate, pending_mat[tgt])!
						pending_count[tgt] = 0
						if in_l1 {
							if l1_len == 16 {
								for cb := 0; cb < dim; cb += chunk {
									for k in 0 .. l1_len {
										exec_fused_queue_op(mut sv.amplitudes, cb, chunk,
											l1_queue[k])
									}
								}
								l1_len = 0
							}
							l1_queue[l1_len] = FusedQueueOp{
								kind: .op_tgt_cx
								q0:   ctrl
								q1:   tgt
								m0:   mt
							}
							l1_len++
						} else {
							apply_fused_tgt_cx_range(mut sv.amplitudes, 0, dim, ctrl, tgt, mt)
						}
					} else if hc {
						mc := resolve_pending_matrix(pending_count[ctrl],
							circ.ops[pending_op_idx[ctrl]].gate, pending_mat[ctrl])!
						pending_count[ctrl] = 0
						if in_l1 {
							if l1_len == 16 {
								for cb := 0; cb < dim; cb += chunk {
									for k in 0 .. l1_len {
										exec_fused_queue_op(mut sv.amplitudes, cb, chunk,
											l1_queue[k])
									}
								}
								l1_len = 0
							}
							l1_queue[l1_len] = FusedQueueOp{
								kind: .op_ctrl_cx
								q0:   ctrl
								q1:   tgt
								m0:   mc
							}
							l1_len++
						} else {
							apply_fused_ctrl_cx_range(mut sv.amplitudes, 0, dim, ctrl, mc, tgt)
						}
					} else {
						if in_l1 {
							if l1_len == 16 {
								for cb := 0; cb < dim; cb += chunk {
									for k in 0 .. l1_len {
										exec_fused_queue_op(mut sv.amplitudes, cb, chunk,
											l1_queue[k])
									}
								}
								l1_len = 0
							}
							l1_queue[l1_len] = FusedQueueOp{
								kind: .op_cx
								q0:   ctrl
								q1:   tgt
							}
							l1_len++
						} else {
							apply_2q_cx_range(mut sv.amplitudes, 0, dim, ctrl, tgt)
						}
					}
				} else {
					sv.validate_gate(g)!
					if l1_len > 0 {
						if l1_len == 1 {
							exec_fused_queue_op(mut sv.amplitudes, 0, dim, l1_queue[0])
						} else {
							for cb := 0; cb < dim; cb += chunk {
								for k in 0 .. l1_len {
									exec_fused_queue_op(mut sv.amplitudes, cb, chunk, l1_queue[k])
								}
							}
						}
						l1_len = 0
					}
					for q in g.targets {
						if pending_count[q] != 0 {
							sv.flush_pending_one(q, pending_count[q],
								circ.ops[pending_op_idx[q]].gate, pending_mat[q])!
							pending_count[q] = 0
						}
					}
					sv.apply_gate_unchecked(g)!
				}
			}
			.measure {
				if l1_len > 0 {
					if l1_len == 1 {
						exec_fused_queue_op(mut sv.amplitudes, 0, dim, l1_queue[0])
					} else {
						for cb := 0; cb < dim; cb += chunk {
							for k in 0 .. l1_len {
								exec_fused_queue_op(mut sv.amplitudes, cb, chunk, l1_queue[k])
							}
						}
					}
					l1_len = 0
				}
				q := op.qubits[0]
				if q < 0 || q >= n {
					return error('vql.sim: measure qubit ${q} out of range [0, ${n - 1}]')
				}
				if pending_count[q] != 0 {
					sv.flush_pending_one(q, pending_count[q], circ.ops[pending_op_idx[q]].gate,
						pending_mat[q])!
					pending_count[q] = 0
				}
				bit := sv.measure_qubit(q)!
				clbits[op.clbits[0]] = bit
			}
			.reset {
				if l1_len > 0 {
					if l1_len == 1 {
						exec_fused_queue_op(mut sv.amplitudes, 0, dim, l1_queue[0])
					} else {
						for cb := 0; cb < dim; cb += chunk {
							for k in 0 .. l1_len {
								exec_fused_queue_op(mut sv.amplitudes, cb, chunk, l1_queue[k])
							}
						}
					}
					l1_len = 0
				}
				q := op.qubits[0]
				if q < 0 || q >= n {
					return error('vql.sim: reset qubit ${q} out of range [0, ${n - 1}]')
				}
				if pending_count[q] != 0 {
					sv.flush_pending_one(q, pending_count[q], circ.ops[pending_op_idx[q]].gate,
						pending_mat[q])!
					pending_count[q] = 0
				}
				sv.reset_qubit(q)!
			}
			.barrier {
				if l1_len > 0 {
					if l1_len == 1 {
						exec_fused_queue_op(mut sv.amplitudes, 0, dim, l1_queue[0])
					} else {
						for cb := 0; cb < dim; cb += chunk {
							for k in 0 .. l1_len {
								exec_fused_queue_op(mut sv.amplitudes, cb, chunk, l1_queue[k])
							}
						}
					}
					l1_len = 0
				}
				for q in op.qubits {
					if q >= 0 && q < n && pending_count[q] != 0 {
						sv.flush_pending_one(q, pending_count[q],
							circ.ops[pending_op_idx[q]].gate, pending_mat[q])!
						pending_count[q] = 0
					}
				}
			}
		}
	}
	if l1_len > 0 {
		if l1_len == 1 {
			exec_fused_queue_op(mut sv.amplitudes, 0, dim, l1_queue[0])
		} else {
			for cb := 0; cb < dim; cb += chunk {
				for k in 0 .. l1_len {
					exec_fused_queue_op(mut sv.amplitudes, cb, chunk, l1_queue[k])
				}
			}
		}
		l1_len = 0
	}
	for q in 0 .. n {
		if pending_count[q] != 0 {
			sv.flush_pending_one(q, pending_count[q], circ.ops[pending_op_idx[q]].gate,
				pending_mat[q])!
			pending_count[q] = 0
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
