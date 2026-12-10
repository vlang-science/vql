module qec

// StabilizerCode defines an `[[n, k, d]]` quantum stabilizer error-correcting code.
pub struct StabilizerCode {
pub:
	name        string
	n           int
	k           int
	d           int
	stabilizers []PauliString
	logical_x   []PauliString
	logical_z   []PauliString
}

// validate checks that all stabilizers commute pairwise, logical operators commute with all stabilizers,
// and logical pairs `(L_X[i], L_Z[j])` satisfy canonical `[L_X[i], L_Z[j]] = 0` for `i != j` and `{L_X[i], L_Z[i]} = 0`.
pub fn (code StabilizerCode) validate() ! {
	if code.n <= 0 || code.k <= 0 || code.d <= 0 {
		return error('vql.qec: invalid code parameters [[${code.n}, ${code.k}, ${code.d}]]')
	}
	if code.stabilizers.len != code.n - code.k {
		return error('vql.qec: expected ${code.n - code.k} stabilizer generators, got ${code.stabilizers.len}')
	}
	if code.logical_x.len != code.k || code.logical_z.len != code.k {
		return error('vql.qec: expected ${code.k} logical X/Z pairs')
	}
	for i, s1 in code.stabilizers {
		if s1.num_qubits != code.n {
			return error('vql.qec: stabilizer ${i} has ${s1.num_qubits} qubits, expected ${code.n}')
		}
		if s1.weight() == 0 {
			return error('vql.qec: stabilizer ${i} cannot be identity')
		}
		for j in i + 1 .. code.stabilizers.len {
			if !(s1.commutes_with(code.stabilizers[j])!) {
				return error('vql.qec: stabilizers ${i} and ${j} do not commute')
			}
		}
	}
	for i in 0 .. code.k {
		lx := code.logical_x[i]
		lz := code.logical_z[i]
		if lx.num_qubits != code.n || lz.num_qubits != code.n {
			return error('vql.qec: logical operator ${i} qubit count mismatch')
		}
		for j, s in code.stabilizers {
			if !(lx.commutes_with(s)!) {
				return error('vql.qec: logical_x[${i}] anticommutes with stabilizer ${j}')
			}
			if !(lz.commutes_with(s)!) {
				return error('vql.qec: logical_z[${i}] anticommutes with stabilizer ${j}')
			}
		}
		for j in 0 .. code.k {
			comm := lx.commutes_with(code.logical_z[j])!
			if i == j && comm {
				return error('vql.qec: logical_x[${i}] and logical_z[${j}] must anticommute')
			}
			if i != j && !comm {
				return error('vql.qec: logical_x[${i}] and logical_z[${j}] must commute')
			}
		}
	}
}

// bit_flip_3 returns the 3-qubit bit-flip repetition code (`n=3, k=1`, X-distance 3) protecting against single-qubit X errors.
pub fn bit_flip_3() !StabilizerCode {
	code := StabilizerCode{
		name:        'bit_flip_3'
		n:           3
		k:           1
		d:           1
		stabilizers: [
			pauli_from_string('ZZI')!,
			pauli_from_string('IZZ')!,
		]
		logical_x:   [pauli_from_string('XXX')!]
		logical_z:   [pauli_from_string('ZZZ')!]
	}
	code.validate()!
	return code
}

// phase_flip_3 returns the 3-qubit phase-flip repetition code (`n=3, k=1`, Z-distance 3) protecting against single-qubit Z errors.
pub fn phase_flip_3() !StabilizerCode {
	code := StabilizerCode{
		name:        'phase_flip_3'
		n:           3
		k:           1
		d:           1
		stabilizers: [
			pauli_from_string('XXI')!,
			pauli_from_string('IXX')!,
		]
		logical_x:   [pauli_from_string('XXX')!]
		logical_z:   [pauli_from_string('ZZZ')!]
	}
	code.validate()!
	return code
}

// steane_7_1_3 returns the `[[7, 1, 3]]` CSS Steane code correcting any arbitrary single-qubit X, Y, or Z error.
pub fn steane_7_1_3() !StabilizerCode {
	code := StabilizerCode{
		name:        'steane_7_1_3'
		n:           7
		k:           1
		d:           3
		stabilizers: [
			pauli_from_string('XIXIXIX')!,
			pauli_from_string('IXXIIXX')!,
			pauli_from_string('IIIXXXX')!,
			pauli_from_string('ZIZIZIZ')!,
			pauli_from_string('IZZIIZZ')!,
			pauli_from_string('IIIZZZZ')!,
		]
		logical_x:   [pauli_from_string('XXXXXXX')!]
		logical_z:   [pauli_from_string('ZZZZZZZ')!]
	}
	code.validate()!
	return code
}

// surface_distance_3 returns the `[[9, 1, 3]]` rotated distance-3 planar surface code over a 3x3 qubit grid (`0..8`).
pub fn surface_distance_3() !StabilizerCode {
	// 3x3 grid layout:
	//   0  1  2
	//   3  4  5
	//   6  7  8
	code := StabilizerCode{
		name:        'surface_distance_3'
		n:           9
		k:           1
		d:           3
		stabilizers: [
			// Z plaquettes & boundaries
			pauli_from_string('ZZIZZIIII')!, // Z_0 Z_1 Z_3 Z_4
			pauli_from_string('IIIIZZIZZ')!, // Z_4 Z_5 Z_7 Z_8
			pauli_from_string('IZZIIIIII')!, // Z_1 Z_2
			pauli_from_string('IIIIIIZZI')!, // Z_6 Z_7
			// X plaquettes & boundaries
			pauli_from_string('IXXIXXIII')!, // X_1 X_2 X_4 X_5
			pauli_from_string('IIIXXIXXI')!, // X_3 X_4 X_6 X_7
			pauli_from_string('XIIXIIIII')!, // X_0 X_3
			pauli_from_string('IIIIIXIIX')!, // X_5 X_8
		]
		logical_x:   [pauli_from_string('XXXIIIIII')!] // X_0 X_1 X_2
		logical_z:   [pauli_from_string('ZIIZIIZII')!] // Z_0 Z_3 Z_6
	}
	code.validate()!
	return code
}
