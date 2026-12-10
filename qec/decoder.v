module qec

import strings

// SyndromeDecoder maps stabilizer measurement syndromes to minimum-weight Pauli recovery operators.
pub struct SyndromeDecoder {
pub:
	code  StabilizerCode
	table map[string]PauliString
}

// syndrome_key converts a binary syndrome vector `[]u8` (`0`/`1`) into a canonical key string.
pub fn syndrome_key(syndrome []u8) string {
	mut sb := strings.new_builder(syndrome.len)
	for b in syndrome {
		sb.write_u8(if b != 0 { `1` } else { `0` })
	}
	return sb.str()
}

// extract_syndrome computes the binary stabilizer syndrome of `err_pauli` under `code`.
// Entry `i` is `1` when `err_pauli` anticommutes with `code.stabilizers[i]` and `0` when it commutes.
pub fn extract_syndrome(code StabilizerCode, err_pauli PauliString) ![]u8 {
	if err_pauli.num_qubits != code.n {
		return error('vql.qec: error Pauli length ${err_pauli.num_qubits} != code.n (${code.n})')
	}
	mut syn := []u8{len: code.stabilizers.len}
	for i, s in code.stabilizers {
		comm := err_pauli.commutes_with(s)!
		syn[i] = if comm { u8(0) } else { u8(1) }
	}
	return syn
}

// is_stabilizer_equivalent reports whether `pauli` has zero syndrome and commutes with all logical operators (belongs to `S` up to phase).
pub fn is_stabilizer_equivalent(code StabilizerCode, pauli PauliString) !bool {
	syn := extract_syndrome(code, pauli)!
	for b in syn {
		if b != 0 {
			return false
		}
	}
	for lx in code.logical_x {
		if !(pauli.commutes_with(lx)!) {
			return false
		}
	}
	for lz in code.logical_z {
		if !(pauli.commutes_with(lz)!) {
			return false
		}
	}
	return true
}

// new_syndrome_decoder builds a minimum-weight lookup syndrome decoder covering weight-0, weight-1,
// and (when `max_weight >= 2 && code.n <= 12`) weight-2 Pauli errors.
pub fn new_syndrome_decoder(code StabilizerCode, max_weight int) !SyndromeDecoder {
	code.validate()!
	if max_weight < 1 || max_weight > 2 {
		return error('vql.qec: new_syndrome_decoder supports max_weight in [1, 2], got ${max_weight}')
	}
	mut table := map[string]PauliString{}
	id := pauli_identity(code.n)!
	table[syndrome_key(extract_syndrome(code, id)!)] = id

	ops := [Pauli.x, .z, .y]
	// Weight-1 errors inserted before weight-2 so minimum-weight recovery wins
	for q in 0 .. code.n {
		for op in ops {
			p := pauli_single(code.n, q, op)!
			key := syndrome_key(extract_syndrome(code, p)!)
			if key !in table {
				table[key] = p
			}
		}
	}

	if max_weight >= 2 && code.n <= 12 {
		for q1 in 0 .. code.n {
			for q2 in q1 + 1 .. code.n {
				for op1 in ops {
					for op2 in ops {
						mut p := pauli_identity(code.n)!
						p.set(q1, op1)!
						p.set(q2, op2)!
						key := syndrome_key(extract_syndrome(code, p)!)
						if key !in table {
							table[key] = p
						}
					}
				}
			}
		}
	}

	return SyndromeDecoder{
		code:  code
		table: table
	}
}

// decode returns the minimum-weight Pauli recovery operator matching `syndrome`.
pub fn (dec SyndromeDecoder) decode(syndrome []u8) !PauliString {
	if syndrome.len != dec.code.stabilizers.len {
		return error('vql.qec: syndrome length ${syndrome.len} != ${dec.code.stabilizers.len}')
	}
	key := syndrome_key(syndrome)
	return dec.table[key] or {
		return error('vql.qec: uncorrectable or unknown syndrome "${key}" for ${dec.code.name}')
	}
}

// decode_and_verify extracts the syndrome of `err_pauli`, decodes the recovery `R`,
// and verifies that `R * err_pauli` belongs to the stabilizer group (no logical error).
pub fn (dec SyndromeDecoder) decode_and_verify(err_pauli PauliString) !(PauliString, bool) {
	syn := extract_syndrome(dec.code, err_pauli)!
	recovery := dec.decode(syn)!
	residual := recovery.mul(err_pauli)!
	ok := is_stabilizer_equivalent(dec.code, residual)!
	return recovery, ok
}
