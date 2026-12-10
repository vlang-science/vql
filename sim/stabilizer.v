module sim

import strings
import vql.core

// StabilizerTableau implements the Aaronson-Gottesman $O(n^2)$ Clifford tableau simulator.
// Rows `0..n-1` store destabilizer generators, `n..2n-1` store stabilizer generators, and row `2n` is scratch.
pub struct StabilizerTableau {
pub:
	num_qubits int
mut:
	x    []u8
	z    []u8
	r    []u8
	prng SimPrng
}

// new_stabilizer_tableau initializes the `|0...0>` stabilizer state on `num_qubits` qubits after checking memory admission.
pub fn new_stabilizer_tableau(num_qubits int, cfg SimulationConfig) !StabilizerTableau {
	if num_qubits <= 0 {
		return error('vql.sim: stabilizer num_qubits must be positive, got ${num_qubits}')
	}
	check_stabilizer_admission(num_qubits, cfg)!
	rows := 2 * num_qubits + 1
	mut x := []u8{len: rows * num_qubits, init: u8(0)}
	mut z := []u8{len: rows * num_qubits, init: u8(0)}
	r := []u8{len: rows, init: u8(0)}
	for i in 0 .. num_qubits {
		// Destabilizer i = X_i, Stabilizer (n + i) = Z_i
		x[i * num_qubits + i] = 1
		z[(num_qubits + i) * num_qubits + i] = 1
	}
	return StabilizerTableau{
		num_qubits: num_qubits
		x:          x
		z:          z
		r:          r
		prng:       new_sim_prng(cfg)!
	}
}

fn phase_exp_g(x1 int, z1 int, x2 int, z2 int) int {
	if x1 == 0 && z1 == 0 {
		return 0
	}
	if x1 == 1 && z1 == 1 {
		return z2 - x2
	}
	if x1 == 1 && z1 == 0 {
		return z2 * (2 * x2 - 1)
	}
	return x2 * (1 - 2 * z2)
}

fn (mut t StabilizerTableau) rowsum(h int, i int) {
	n := t.num_qubits
	h_off := h * n
	i_off := i * n
	mut acc := 2 * int(t.r[h]) + 2 * int(t.r[i])
	for j in 0 .. n {
		x1 := int(t.x[i_off + j])
		z1 := int(t.z[i_off + j])
		x2 := int(t.x[h_off + j])
		z2 := int(t.z[h_off + j])
		acc += phase_exp_g(x1, z1, x2, z2)
		t.x[h_off + j] ^= u8(x1)
		t.z[h_off + j] ^= u8(z1)
	}
	mod4 := ((acc % 4) + 4) % 4
	t.r[h] = if mod4 == 2 { u8(1) } else { u8(0) }
}

fn (t StabilizerTableau) check_qubit(q int) ! {
	if q < 0 || q >= t.num_qubits {
		return error('vql.sim: stabilizer qubit ${q} out of range [0, ${t.num_qubits - 1}]')
	}
}

// h applies a Hadamard gate to qubit `a`.
pub fn (mut t StabilizerTableau) h(a int) ! {
	t.check_qubit(a)!
	n := t.num_qubits
	for i in 0 .. 2 * n {
		idx := i * n + a
		t.r[i] ^= t.x[idx] & t.z[idx]
		tmp := t.x[idx]
		t.x[idx] = t.z[idx]
		t.z[idx] = tmp
	}
}

// s applies a phase gate `S` to qubit `a`.
pub fn (mut t StabilizerTableau) s(a int) ! {
	t.check_qubit(a)!
	n := t.num_qubits
	for i in 0 .. 2 * n {
		idx := i * n + a
		t.r[i] ^= t.x[idx] & t.z[idx]
		t.z[idx] ^= t.x[idx]
	}
}

// sdg applies an inverse phase gate `S^\dagger` to qubit `a`.
pub fn (mut t StabilizerTableau) sdg(a int) ! {
	t.check_qubit(a)!
	n := t.num_qubits
	for i in 0 .. 2 * n {
		idx := i * n + a
		t.r[i] ^= t.x[idx] & (t.z[idx] ^ u8(1))
		t.z[idx] ^= t.x[idx]
	}
}

// x applies a Pauli-X gate to qubit `a`.
pub fn (mut t StabilizerTableau) x(a int) ! {
	t.check_qubit(a)!
	n := t.num_qubits
	for i in 0 .. 2 * n {
		t.r[i] ^= t.z[i * n + a]
	}
}

// y applies a Pauli-Y gate to qubit `a`.
pub fn (mut t StabilizerTableau) y(a int) ! {
	t.check_qubit(a)!
	n := t.num_qubits
	for i in 0 .. 2 * n {
		idx := i * n + a
		t.r[i] ^= t.x[idx] ^ t.z[idx]
	}
}

// z applies a Pauli-Z gate to qubit `a`.
pub fn (mut t StabilizerTableau) z(a int) ! {
	t.check_qubit(a)!
	n := t.num_qubits
	for i in 0 .. 2 * n {
		t.r[i] ^= t.x[i * n + a]
	}
}

// cx applies a controlled-X (CNOT) gate from control `a` to target `b`.
pub fn (mut t StabilizerTableau) cx(a int, b int) ! {
	t.check_qubit(a)!
	t.check_qubit(b)!
	if a == b {
		return error('vql.sim: cx control and target must be distinct (${a})')
	}
	n := t.num_qubits
	for i in 0 .. 2 * n {
		ia := i * n + a
		ib := i * n + b
		t.r[i] ^= t.x[ia] & t.z[ib] & (t.x[ib] ^ t.z[ia] ^ u8(1))
		t.x[ib] ^= t.x[ia]
		t.z[ia] ^= t.z[ib]
	}
}

// cz applies a controlled-Z gate between qubits `a` and `b`.
pub fn (mut t StabilizerTableau) cz(a int, b int) ! {
	t.h(b)!
	t.cx(a, b)!
	t.h(b)!
}

// cy applies a controlled-Y gate from control `a` to target `b`.
pub fn (mut t StabilizerTableau) cy(a int, b int) ! {
	t.sdg(b)!
	t.cx(a, b)!
	t.s(b)!
}

// swap exchanges qubits `a` and `b`.
pub fn (mut t StabilizerTableau) swap(a int, b int) ! {
	t.cx(a, b)!
	t.cx(b, a)!
	t.cx(a, b)!
}

// measure_z performs a projective Z-basis measurement on qubit `a` and returns `0` or `1`.
pub fn (mut t StabilizerTableau) measure_z(a int) !int {
	t.check_qubit(a)!
	n := t.num_qubits
	mut p := -1
	for row in n .. 2 * n {
		if t.x[row * n + a] == 1 {
			p = row
			break
		}
	}

	if p != -1 {
		// Random measurement outcome
		for i in 0 .. 2 * n {
			if i != p && t.x[i * n + a] == 1 {
				t.rowsum(i, p)
			}
		}
		destab := p - n
		for j in 0 .. n {
			t.x[destab * n + j] = t.x[p * n + j]
			t.z[destab * n + j] = t.z[p * n + j]
			t.x[p * n + j] = 0
			t.z[p * n + j] = 0
		}
		t.r[destab] = t.r[p]
		t.z[p * n + a] = 1
		bit := t.prng.next_bit()
		t.r[p] = bit
		return int(bit)
	}

	// Deterministic measurement outcome: accumulate in scratch row 2n
	scratch := 2 * n
	s_off := scratch * n
	for j in 0 .. n {
		t.x[s_off + j] = 0
		t.z[s_off + j] = 0
	}
	t.r[scratch] = 0
	for i in 0 .. n {
		if t.x[i * n + a] == 1 {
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
	mut gens := []string{cap: n}
	for i in 0 .. n {
		row := n + i
		mut sb := strings.new_builder(n + 1)
		sb.write_u8(if t.r[row] == 1 { `-` } else { `+` })
		for q in 0 .. n {
			xv := t.x[row * n + q]
			zv := t.z[row * n + q]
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
