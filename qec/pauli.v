module qec

import strings

// Pauli represents a single-qubit Pauli operator (`I`, `X`, `Y`, `Z`).
pub enum Pauli {
	i
	x
	y
	z
}

// PauliString represents an `n`-qubit Pauli tensor product with phase `i^{phase}` (`phase in 0..3`)
// stored in canonical symplectic `(x, z)` vectors indexed by qubit `0..num_qubits-1`.
pub struct PauliString {
pub:
	num_qubits int
pub mut:
	x     []u8
	z     []u8
	phase u8
}

// pauli_identity constructs the `num_qubits`-qubit identity Pauli string `+I...I`.
pub fn pauli_identity(num_qubits int) !PauliString {
	if num_qubits <= 0 {
		return error('vql.qec: PauliString num_qubits must be positive, got ${num_qubits}')
	}
	return PauliString{
		num_qubits: num_qubits
		x:          []u8{len: num_qubits, init: u8(0)}
		z:          []u8{len: num_qubits, init: u8(0)}
		phase:      0
	}
}

// pauli_single constructs a single-qubit Pauli error `op` on `qubit` over `num_qubits` qubits.
pub fn pauli_single(num_qubits int, qubit int, op Pauli) !PauliString {
	mut p := pauli_identity(num_qubits)!
	p.set(qubit, op)!
	return p
}

// pauli_from_string parses a Pauli string with optional leading sign (`+`, `-`, `+i`, `-i`)
// followed by `I/X/Y/Z` characters indexed by qubit `0..n-1`.
pub fn pauli_from_string(raw string) !PauliString {
	s := raw.trim_space()
	if s.len == 0 {
		return error('vql.qec: empty Pauli string')
	}
	mut phase := u8(0)
	mut body := s
	if s.starts_with('+i') || s.starts_with('+I') {
		if s.len > 2 {
			phase = 1
			body = s[2..]
		}
	} else if s.starts_with('-i') || s.starts_with('-I') {
		if s.len > 2 {
			phase = 3
			body = s[2..]
		}
	} else if s.starts_with('+') {
		phase = 0
		body = s[1..]
	} else if s.starts_with('-') {
		phase = 2
		body = s[1..]
	}
	if body.len == 0 {
		return error('vql.qec: Pauli string "${raw}" has no operators')
	}
	mut p := pauli_identity(body.len)!
	p.phase = phase
	for q in 0 .. body.len {
		match body[q] {
			`I`, `i` {
				p.set(q, .i)!
			}
			`X`, `x` {
				p.set(q, .x)!
			}
			`Y`, `y` {
				p.set(q, .y)!
			}
			`Z`, `z` {
				p.set(q, .z)!
			}
			else {
				return error('vql.qec: invalid Pauli symbol "${rune(body[q])}" at index ${q}')
			}
		}
	}
	return p
}

// get returns the single-qubit Pauli operator at `qubit`.
pub fn (p PauliString) get(qubit int) !Pauli {
	if qubit < 0 || qubit >= p.num_qubits {
		return error('vql.qec: qubit ${qubit} out of range [0, ${p.num_qubits - 1}]')
	}
	xv := p.x[qubit]
	zv := p.z[qubit]
	if xv == 0 && zv == 0 {
		return .i
	}
	if xv == 1 && zv == 0 {
		return .x
	}
	if xv == 0 && zv == 1 {
		return .z
	}
	return .y
}

// set assigns the single-qubit Pauli operator `op` at `qubit`.
pub fn (mut p PauliString) set(qubit int, op Pauli) ! {
	if qubit < 0 || qubit >= p.num_qubits {
		return error('vql.qec: qubit ${qubit} out of range [0, ${p.num_qubits - 1}]')
	}
	match op {
		.i {
			p.x[qubit] = 0
			p.z[qubit] = 0
		}
		.x {
			p.x[qubit] = 1
			p.z[qubit] = 0
		}
		.z {
			p.x[qubit] = 0
			p.z[qubit] = 1
		}
		.y {
			p.x[qubit] = 1
			p.z[qubit] = 1
		}
	}
}

// weight returns the Hamming weight (number of non-identity qubits) of the Pauli string.
pub fn (p PauliString) weight() int {
	mut w := 0
	for q in 0 .. p.num_qubits {
		if p.x[q] != 0 || p.z[q] != 0 {
			w++
		}
	}
	return w
}

// symplectic_vector returns the binary symplectic vector `[x_0..x_{n-1}, z_0..z_{n-1}]`.
pub fn (p PauliString) symplectic_vector() []u8 {
	mut out := []u8{len: 2 * p.num_qubits}
	for q in 0 .. p.num_qubits {
		out[q] = p.x[q]
		out[p.num_qubits + q] = p.z[q]
	}
	return out
}

// commutes_with reports whether `p` and `other` commute (`[p, other] = 0`).
pub fn (p PauliString) commutes_with(other PauliString) !bool {
	if p.num_qubits != other.num_qubits {
		return error('vql.qec: PauliString lengths differ (${p.num_qubits} vs ${other.num_qubits})')
	}
	mut inner := u8(0)
	for q in 0 .. p.num_qubits {
		inner ^= (p.x[q] & other.z[q]) ^ (p.z[q] & other.x[q])
	}
	return inner == 0
}

fn single_qubit_mul_phase(x1 u8, z1 u8, x2 u8, z2 u8) int {
	// Exponent of i in P1 * P2 where P = i^{x*z} X^x Z^z
	// Note Y = i X Z, so X*Y = i Z (+1), Y*X = -i Z (-1), etc.
	if x1 == 0 && z1 == 0 {
		return 0
	}
	if x2 == 0 && z2 == 0 {
		return 0
	}
	if x1 == x2 && z1 == z2 {
		return 0
	}
	if x1 == 1 && z1 == 0 {
		return if x2 == 1 && z2 == 1 { 1 } else { 3 }
	}
	if x1 == 1 && z1 == 1 {
		return if x2 == 0 && z2 == 1 { 1 } else { 3 }
	}
	// x1 == 0 && z1 == 1 (Z)
	return if x2 == 1 && z2 == 0 { 1 } else { 3 }
}

// mul returns the product `p * other` including the exact phase `i^{phase}`.
pub fn (p PauliString) mul(other PauliString) !PauliString {
	if p.num_qubits != other.num_qubits {
		return error('vql.qec: PauliString lengths differ (${p.num_qubits} vs ${other.num_qubits})')
	}
	mut out := pauli_identity(p.num_qubits)!
	mut phase_acc := int(p.phase) + int(other.phase)
	for q in 0 .. p.num_qubits {
		phase_acc += single_qubit_mul_phase(p.x[q], p.z[q], other.x[q], other.z[q])
		out.x[q] = p.x[q] ^ other.x[q]
		out.z[q] = p.z[q] ^ other.z[q]
	}
	out.phase = u8(((phase_acc % 4) + 4) % 4)
	return out
}

// str formats the Pauli string with its sign prefix (`+`, `+i`, `-`, `-i`) and per-qubit operators.
pub fn (p PauliString) str() string {
	mut sb := strings.new_builder(p.num_qubits + 2)
	match p.phase % 4 {
		0 { sb.write_string('+') }
		1 { sb.write_string('+i') }
		2 { sb.write_string('-') }
		else { sb.write_string('-i') }
	}
	for q in 0 .. p.num_qubits {
		ch := match true {
			p.x[q] == 0 && p.z[q] == 0 { `I` }
			p.x[q] == 1 && p.z[q] == 0 { `X` }
			p.x[q] == 0 && p.z[q] == 1 { `Z` }
			else { `Y` }
		}
		sb.write_u8(ch)
	}
	return sb.str()
}
