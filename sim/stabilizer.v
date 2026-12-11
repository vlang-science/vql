module sim

import math.bits
import strings
import vql.core

// StabilizerTableau implements the Aaronson-Gottesman $O(n^2)$ Clifford tableau simulator
// using bit-packed `u64` words and branchless 64-way `rowsum` phase accumulation.
// Rows `0..n-1` store destabilizer generators, `n..2n-1` store stabilizer generators, and row `2n` is scratch.
pub struct StabilizerTableau {
pub:
	num_qubits int
mut:
	words int
	x     []u64
	z     []u64
	r     []u8
	prng  SimPrng
}

// new_stabilizer_tableau initializes the `|0...0>` stabilizer state on `num_qubits` qubits after checking memory admission.
pub fn new_stabilizer_tableau(num_qubits int, cfg SimulationConfig) !StabilizerTableau {
	if num_qubits <= 0 {
		return error('vql.sim: stabilizer num_qubits must be positive, got ${num_qubits}')
	}
	check_stabilizer_admission(num_qubits, cfg)!
	rows := 2 * num_qubits + 1
	words := (num_qubits + 63) / 64
	mut x := []u64{len: rows * words, init: u64(0)}
	mut z := []u64{len: rows * words, init: u64(0)}
	r := []u8{len: rows, init: u8(0)}
	for i in 0 .. num_qubits {
		// Destabilizer i = X_i, Stabilizer (n + i) = Z_i
		w := i >> 6
		bit := u64(1) << u64(i & 63)
		x[i * words + w] = bit
		z[(num_qubits + i) * words + w] = bit
	}
	return StabilizerTableau{
		num_qubits: num_qubits
		words:      words
		x:          x
		z:          z
		r:          r
		prng:       new_sim_prng(cfg)!
	}
}

@[direct_array_access]
fn (mut t StabilizerTableau) rowsum(h int, i int) {
	words := t.words
	h_off := h * words
	i_off := i * words
	mut acc1 := u64(0)
	mut acc2 := u64(0)
	mut xp := unsafe { &u64(t.x.data) }
	mut zp := unsafe { &u64(t.z.data) }
	for w in 0 .. words {
		unsafe {
			x1 := xp[i_off + w]
			z1 := zp[i_off + w]
			x2 := xp[h_off + w]
			z2 := zp[h_off + w]
			xn := x2 ^ x1
			zn := z2 ^ z1
			xp[h_off + w] = xn
			zp[h_off + w] = zn

			y1 := x1 & z1
			y2 := x2 & z2
			y3 := xn & zn
			s := z1 & x2
			c0 := y1 ^ y2 ^ y3
			c1 := ((y1 ^ y3) & (y2 ^ y3)) ^ s
			acc2 ^= (acc1 & c0) ^ c1
			acc1 ^= c0
		}
	}
	total_mod4 := (u64(2) * u64(t.r[h]) + u64(2) * u64(t.r[i]) + u64(bits.ones_count_64(acc1)) +
		u64(2) * u64(bits.ones_count_64(acc2))) & u64(3)
	t.r[h] = if total_mod4 == 2 { u8(1) } else { u8(0) }
}

fn (t StabilizerTableau) check_qubit(q int) ! {
	if q < 0 || q >= t.num_qubits {
		return error('vql.sim: stabilizer qubit ${q} out of range [0, ${t.num_qubits - 1}]')
	}
}

// h applies a Hadamard gate to qubit `a`.
@[direct_array_access]
pub fn (mut t StabilizerTableau) h(a int) ! {
	t.check_qubit(a)!
	rows := 2 * t.num_qubits
	words := t.words
	w := a >> 6
	shift := u64(a & 63)
	mut xp := unsafe { &u64(t.x.data) }
	mut zp := unsafe { &u64(t.z.data) }
	for i in 0 .. rows {
		idx := i * words + w
		unsafe {
			xv := (xp[idx] >> shift) & u64(1)
			zv := (zp[idx] >> shift) & u64(1)
			t.r[i] ^= u8(xv & zv)
			diff := (xv ^ zv) << shift
			xp[idx] ^= diff
			zp[idx] ^= diff
		}
	}
}

// s applies a phase gate `S` to qubit `a`.
@[direct_array_access]
pub fn (mut t StabilizerTableau) s(a int) ! {
	t.check_qubit(a)!
	rows := 2 * t.num_qubits
	words := t.words
	w := a >> 6
	shift := u64(a & 63)
	mut xp := unsafe { &u64(t.x.data) }
	mut zp := unsafe { &u64(t.z.data) }
	for i in 0 .. rows {
		idx := i * words + w
		unsafe {
			xv := (xp[idx] >> shift) & u64(1)
			zv := (zp[idx] >> shift) & u64(1)
			t.r[i] ^= u8(xv & zv)
			zp[idx] ^= xv << shift
		}
	}
}

// sdg applies an inverse phase gate `S^\dagger` to qubit `a`.
@[direct_array_access]
pub fn (mut t StabilizerTableau) sdg(a int) ! {
	t.check_qubit(a)!
	rows := 2 * t.num_qubits
	words := t.words
	w := a >> 6
	shift := u64(a & 63)
	mut xp := unsafe { &u64(t.x.data) }
	mut zp := unsafe { &u64(t.z.data) }
	for i in 0 .. rows {
		idx := i * words + w
		unsafe {
			xv := (xp[idx] >> shift) & u64(1)
			zv := (zp[idx] >> shift) & u64(1)
			t.r[i] ^= u8(xv & (zv ^ u64(1)))
			zp[idx] ^= xv << shift
		}
	}
}

// x applies a Pauli-X gate to qubit `a`.
@[direct_array_access]
pub fn (mut t StabilizerTableau) x(a int) ! {
	t.check_qubit(a)!
	rows := 2 * t.num_qubits
	words := t.words
	w := a >> 6
	shift := u64(a & 63)
	zp := unsafe { &u64(t.z.data) }
	for i in 0 .. rows {
		unsafe {
			t.r[i] ^= u8((zp[i * words + w] >> shift) & u64(1))
		}
	}
}

// y applies a Pauli-Y gate to qubit `a`.
@[direct_array_access]
pub fn (mut t StabilizerTableau) y(a int) ! {
	t.check_qubit(a)!
	rows := 2 * t.num_qubits
	words := t.words
	w := a >> 6
	shift := u64(a & 63)
	xp := unsafe { &u64(t.x.data) }
	zp := unsafe { &u64(t.z.data) }
	for i in 0 .. rows {
		idx := i * words + w
		unsafe {
			t.r[i] ^= u8(((xp[idx] ^ zp[idx]) >> shift) & u64(1))
		}
	}
}

// z applies a Pauli-Z gate to qubit `a`.
@[direct_array_access]
pub fn (mut t StabilizerTableau) z(a int) ! {
	t.check_qubit(a)!
	rows := 2 * t.num_qubits
	words := t.words
	w := a >> 6
	shift := u64(a & 63)
	xp := unsafe { &u64(t.x.data) }
	for i in 0 .. rows {
		unsafe {
			t.r[i] ^= u8((xp[i * words + w] >> shift) & u64(1))
		}
	}
}

// cx applies a controlled-X (CNOT) gate from control `a` to target `b`.
@[direct_array_access]
pub fn (mut t StabilizerTableau) cx(a int, b int) ! {
	t.check_qubit(a)!
	t.check_qubit(b)!
	if a == b {
		return error('vql.sim: cx control and target must be distinct (${a})')
	}
	rows := 2 * t.num_qubits
	words := t.words
	wa := a >> 6
	sa := u64(a & 63)
	wb := b >> 6
	sb := u64(b & 63)
	mut xp := unsafe { &u64(t.x.data) }
	mut zp := unsafe { &u64(t.z.data) }
	for i in 0 .. rows {
		ia := i * words + wa
		ib := i * words + wb
		unsafe {
			xa := (xp[ia] >> sa) & u64(1)
			za := (zp[ia] >> sa) & u64(1)
			xb := (xp[ib] >> sb) & u64(1)
			zb := (zp[ib] >> sb) & u64(1)
			t.r[i] ^= u8(xa & zb & (xb ^ za ^ u64(1)))
			xp[ib] ^= xa << sb
			zp[ia] ^= zb << sa
		}
	}
}

// cz applies a controlled-Z gate between qubits `a` and `b`.
@[direct_array_access]
pub fn (mut t StabilizerTableau) cz(a int, b int) ! {
	t.check_qubit(a)!
	t.check_qubit(b)!
	if a == b {
		return error('vql.sim: cz control and target must be distinct (${a})')
	}
	rows := 2 * t.num_qubits
	words := t.words
	wa := a >> 6
	sa := u64(a & 63)
	wb := b >> 6
	sb := u64(b & 63)
	xp := unsafe { &u64(t.x.data) }
	mut zp := unsafe { &u64(t.z.data) }
	for i in 0 .. rows {
		ia := i * words + wa
		ib := i * words + wb
		unsafe {
			xa := (xp[ia] >> sa) & u64(1)
			za := (zp[ia] >> sa) & u64(1)
			xb := (xp[ib] >> sb) & u64(1)
			zb := (zp[ib] >> sb) & u64(1)
			t.r[i] ^= u8(xa & xb & (za ^ zb))
			zp[ia] ^= xb << sa
			zp[ib] ^= xa << sb
		}
	}
}

// cy applies a controlled-Y gate from control `a` to target `b`.
@[direct_array_access]
pub fn (mut t StabilizerTableau) cy(a int, b int) ! {
	t.check_qubit(a)!
	t.check_qubit(b)!
	if a == b {
		return error('vql.sim: cy control and target must be distinct (${a})')
	}
	rows := 2 * t.num_qubits
	words := t.words
	wa := a >> 6
	sa := u64(a & 63)
	wb := b >> 6
	sb := u64(b & 63)
	mut xp := unsafe { &u64(t.x.data) }
	mut zp := unsafe { &u64(t.z.data) }
	for i in 0 .. rows {
		ia := i * words + wa
		ib := i * words + wb
		unsafe {
			xa := (xp[ia] >> sa) & u64(1)
			za := (zp[ia] >> sa) & u64(1)
			xb := (xp[ib] >> sb) & u64(1)
			zb := (zp[ib] >> sb) & u64(1)
			zb_p := zb ^ xb
			xb_pp := xb ^ xa
			t.r[i] ^= u8((xb & (zb ^ u64(1))) ^ (xa & zb_p & (xb ^ za ^ u64(1))) ^ (xb_pp & zb_p))
			xp[ib] ^= xa << sb
			zp[ia] ^= zb_p << sa
			zp[ib] ^= xa << sb
		}
	}
}

// swap exchanges qubits `a` and `b`.
@[direct_array_access]
pub fn (mut t StabilizerTableau) swap(a int, b int) ! {
	t.check_qubit(a)!
	t.check_qubit(b)!
	if a == b {
		return
	}
	rows := 2 * t.num_qubits
	words := t.words
	wa := a >> 6
	sa := u64(a & 63)
	wb := b >> 6
	sb := u64(b & 63)
	mut xp := unsafe { &u64(t.x.data) }
	mut zp := unsafe { &u64(t.z.data) }
	for i in 0 .. rows {
		ia := i * words + wa
		ib := i * words + wb
		unsafe {
			xa := (xp[ia] >> sa) & u64(1)
			xb := (xp[ib] >> sb) & u64(1)
			dx := xa ^ xb
			xp[ia] ^= dx << sa
			xp[ib] ^= dx << sb

			za := (zp[ia] >> sa) & u64(1)
			zb := (zp[ib] >> sb) & u64(1)
			dz := za ^ zb
			zp[ia] ^= dz << sa
			zp[ib] ^= dz << sb
		}
	}
}

// measure_z performs a projective Z-basis measurement on qubit `a` and returns `0` or `1`.
@[direct_array_access]
pub fn (mut t StabilizerTableau) measure_z(a int) !int {
	t.check_qubit(a)!
	n := t.num_qubits
	words := t.words
	w := a >> 6
	bit := u64(1) << u64(a & 63)
	mut p := -1
	for row in n .. 2 * n {
		if (t.x[row * words + w] & bit) != 0 {
			p = row
			break
		}
	}

	if p != -1 {
		// Random measurement outcome
		for i in 0 .. 2 * n {
			if i != p && (t.x[i * words + w] & bit) != 0 {
				t.rowsum(i, p)
			}
		}
		destab := p - n
		d_off := destab * words
		p_off := p * words
		for j in 0 .. words {
			t.x[d_off + j] = t.x[p_off + j]
			t.z[d_off + j] = t.z[p_off + j]
			t.x[p_off + j] = 0
			t.z[p_off + j] = 0
		}
		t.r[destab] = t.r[p]
		t.z[p_off + w] = bit
		out_bit := t.prng.next_bit()
		t.r[p] = out_bit
		return int(out_bit)
	}

	// Deterministic measurement outcome: accumulate in scratch row 2n
	scratch := 2 * n
	s_off := scratch * words
	for j in 0 .. words {
		t.x[s_off + j] = 0
		t.z[s_off + j] = 0
	}
	t.r[scratch] = 0
	for i in 0 .. n {
		if (t.x[i * words + w] & bit) != 0 {
			t.rowsum(scratch, i + n)
		}
	}
	return int(t.r[scratch])
}

// reset_qubit measures qubit `a` and applies `X` if the outcome was `1`, leaving `a` in `|0>`.
pub fn (mut t StabilizerTableau) reset_qubit(a int) ! {
	outcome := t.measure_z(a)!
	if outcome == 1 {
		t.x(a)!
	}
}

// apply_gate executes a Clifford gate on the tableau and rejects non-Clifford gates.
pub fn (mut t StabilizerTableau) apply_gate(g core.Gate) ! {
	if !g.is_clifford() {
		return error('vql.sim: non-Clifford gate "${g.name()}" is not supported by StabilizerTableau')
	}
	match g.kind {
		.id { t.check_qubit(g.targets[0])! }
		.h { t.h(g.targets[0])! }
		.s { t.s(g.targets[0])! }
		.sdg { t.sdg(g.targets[0])! }
		.x { t.x(g.targets[0])! }
		.y { t.y(g.targets[0])! }
		.z { t.z(g.targets[0])! }
		.cx { t.cx(g.targets[0], g.targets[1])! }
		.cy { t.cy(g.targets[0], g.targets[1])! }
		.cz { t.cz(g.targets[0], g.targets[1])! }
		.swap { t.swap(g.targets[0], g.targets[1])! }
		else { return error('vql.sim: unsupported Clifford gate "${g.name()}"') }
	}
}

// apply_circuit executes a Clifford circuit on the stabilizer tableau and returns classical bit measurements.
pub fn (mut t StabilizerTableau) apply_circuit(circ core.Circuit) ![]int {
	if circ.num_qubits != t.num_qubits {
		return error('vql.sim: circuit has ${circ.num_qubits} qubits, tableau has ${t.num_qubits}')
	}
	mut clbits := []int{len: circ.num_clbits, init: 0}
	for op in circ.ops {
		match op.kind {
			.gate {
				t.apply_gate(op.gate)!
			}
			.measure {
				bit := t.measure_z(op.qubits[0])!
				clbits[op.clbits[0]] = bit
			}
			.reset {
				t.reset_qubit(op.qubits[0])!
			}
			.barrier {}
		}
	}
	return clbits
}

// simulate_stabilizer initializes `|0...0>`, runs Clifford circuit `circ`, and returns `(tableau, clbits)`.
pub fn simulate_stabilizer(circ core.Circuit, cfg SimulationConfig) !(StabilizerTableau, []int) {
	mut tab := new_stabilizer_tableau(circ.num_qubits, cfg)!
	clbits := tab.apply_circuit(circ)!
	return tab, clbits
}

// stabilizer_generators formats the `n` stabilizer generator rows (`+IXZ...` / `-IXZ...`) with qubit 0 at index 0.
pub fn (t StabilizerTableau) stabilizer_generators() []string {
	n := t.num_qubits
	words := t.words
	mut gens := []string{cap: n}
	for i in 0 .. n {
		row := n + i
		r_off := row * words
		mut sb := strings.new_builder(n + 1)
		sb.write_u8(if t.r[row] == 1 { `-` } else { `+` })
		for q in 0 .. n {
			w := q >> 6
			shift := u64(q & 63)
			xv := (t.x[r_off + w] >> shift) & u64(1)
			zv := (t.z[r_off + w] >> shift) & u64(1)
			ch := match true {
				xv == 0 && zv == 0 { `I` }
				xv == 1 && zv == 0 { `X` }
				xv == 0 && zv == 1 { `Z` }
				else { `Y` }
			}
			sb.write_u8(ch)
		}
		gens << sb.str()
	}
	return gens
}
