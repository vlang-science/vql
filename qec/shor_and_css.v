module qec

// shor_9_1_3 returns Peter Shor's `[[9, 1, 3]]` 9-qubit quantum error-correcting code
// capable of correcting any single-qubit X, Y, or Z error.
pub fn shor_9_1_3() !StabilizerCode {
	code := StabilizerCode{
		name:        'shor_9_1_3'
		n:           9
		k:           1
		d:           3
		stabilizers: [
			pauli_from_string('ZZIIIIIII')!,
			pauli_from_string('IZZIIIIII')!,
			pauli_from_string('IIIZZIIII')!,
			pauli_from_string('IIIIZZIII')!,
			pauli_from_string('IIIIIIZZI')!,
			pauli_from_string('IIIIIIIZZ')!,
			pauli_from_string('XXXXXXIII')!,
			pauli_from_string('IIIXXXXXX')!,
		]
		logical_x:   [pauli_from_string('XXXIIIIII')!]
		logical_z:   [pauli_from_string('ZIIZIIZII')!]
	}
	code.validate()!
	return code
}

// repetition_bit_flip_code builds a distance-`d` (odd `d >= 3`) bit-flip repetition code `[[d, 1, d_X=d]]`.
pub fn repetition_bit_flip_code(distance int) !StabilizerCode {
	if distance < 3 || (distance & 1) == 0 {
		return error('vql.qec: repetition_bit_flip_code requires odd distance >= 3, got ${distance}')
	}
	mut stabilizers := []PauliString{cap: distance - 1}
	for i in 0 .. distance - 1 {
		mut p := pauli_identity(distance)!
		p.set(i, .z)!
		p.set(i + 1, .z)!
		stabilizers << p
	}
	mut lx := pauli_identity(distance)!
	mut lz := pauli_identity(distance)!
	for q in 0 .. distance {
		lx.set(q, .x)!
		lz.set(q, .z)!
	}
	code := StabilizerCode{
		name:        'bit_flip_${distance}'
		n:           distance
		k:           1
		d:           distance
		stabilizers: stabilizers
		logical_x:   [lx]
		logical_z:   [lz]
	}
	code.validate()!
	return code
}

// css_code_from_checks constructs a `[[n, 1, d]]` CSS stabilizer code from binary parity-check rows
// `x_checks` and `z_checks`, enforcing CSS orthogonality `H_X H_Z^T == 0 (mod 2)`.
pub fn css_code_from_checks(name string, n int, d int, x_checks [][]u8, z_checks [][]u8, lx_bits []u8, lz_bits []u8) !StabilizerCode {
	if n <= 0 || d <= 0 {
		return error('vql.qec: CSS code requires positive n and d')
	}
	if x_checks.len + z_checks.len != n - 1 {
		return error('vql.qec: k=1 CSS code requires n-1=${n - 1} total checks, got ${x_checks.len + z_checks.len}')
	}
	if lx_bits.len != n || lz_bits.len != n {
		return error('vql.qec: logical operator bit vectors must have length ${n}')
	}
	// Verify H_X * H_Z^T == 0 mod 2
	for xi, xrow in x_checks {
		if xrow.len != n {
			return error('vql.qec: x_check[${xi}] length ${xrow.len} != ${n}')
		}
		for zi, zrow in z_checks {
			if zrow.len != n {
				return error('vql.qec: z_check[${zi}] length ${zrow.len} != ${n}')
			}
			mut dot := u8(0)
			for q in 0 .. n {
				dot ^= (xrow[q] & 1) & (zrow[q] & 1)
			}
			if dot != 0 {
				return error('vql.qec: CSS orthogonality violated between x_check[${xi}] and z_check[${zi}]')
			}
		}
	}

	mut stabs := []PauliString{cap: n - 1}
	for row in x_checks {
		mut p := pauli_identity(n)!
		for q in 0 .. n {
			if (row[q] & 1) != 0 {
				p.set(q, .x)!
			}
		}
		stabs << p
	}
	for row in z_checks {
		mut p := pauli_identity(n)!
		for q in 0 .. n {
			if (row[q] & 1) != 0 {
				p.set(q, .z)!
			}
		}
		stabs << p
	}

	mut lx := pauli_identity(n)!
	mut lz := pauli_identity(n)!
	for q in 0 .. n {
		if (lx_bits[q] & 1) != 0 {
			lx.set(q, .x)!
		}
		if (lz_bits[q] & 1) != 0 {
			lz.set(q, .z)!
		}
	}

	code := StabilizerCode{
		name:        name
		n:           n
		k:           1
		d:           d
		stabilizers: stabs
		logical_x:   [lx]
		logical_z:   [lz]
	}
	code.validate()!
	return code
}

fn fill_x_errors_recursive(code StabilizerCode, start_q int, rem_weight int, mut cur PauliString, mut table map[string]PauliString) ! {
	if rem_weight == 0 {
		key := syndrome_key(extract_syndrome(code, cur)!)
		if key !in table {
			table[key] = PauliString{
				num_qubits: cur.num_qubits
				x:          cur.x.clone()
				z:          cur.z.clone()
				phase:      cur.phase
			}
		}
		return
	}
	for q in start_q .. code.n - rem_weight + 1 {
		cur.set(q, .x)!
		fill_x_errors_recursive(code, q + 1, rem_weight - 1, mut cur, mut table)!
		cur.set(q, .i)!
	}
}

// new_x_syndrome_decoder builds a minimum-weight X-error syndrome lookup decoder up to `max_weight`
// (for bit-flip / CSS X-channel decoding on repetition codes such as `d = 3, 5, 7`).
pub fn new_x_syndrome_decoder(code StabilizerCode, max_weight int) !SyndromeDecoder {
	code.validate()!
	if max_weight < 1 || max_weight > 4 {
		return error('vql.qec: new_x_syndrome_decoder supports max_weight in [1, 4], got ${max_weight}')
	}
	mut table := map[string]PauliString{}
	mut cur := pauli_identity(code.n)!
	for w in 0 .. max_weight + 1 {
		fill_x_errors_recursive(code, 0, w, mut cur, mut table)!
	}
	return SyndromeDecoder{
		code:  code
		table: table
	}
}

struct QecPrng {
mut:
	state u64
}

fn (mut p QecPrng) next_f64() f64 {
	p.state += u64(0x9e3779b97f4a7c15)
	mut z := p.state
	z = (z ^ (z >> 30)) * u64(0xbf58476d1ce4e5b9)
	z = (z ^ (z >> 27)) * u64(0x94d049bb133111eb)
	return f64((z ^ (z >> 31)) >> 11) * (1.0 / 9007199254740992.0)
}

// logical_error_rate estimates the post-decoding logical failure probability under i.i.d.
// single-qubit depolarizing noise (`X, Y, Z` each with probability `physical_p / 3`).
pub fn logical_error_rate(code StabilizerCode, dec SyndromeDecoder, physical_p f64, trials int, seed u64) !f64 {
	if physical_p < 0.0 || physical_p > 1.0 {
		return error('vql.qec: physical_p must lie in [0, 1], got ${physical_p}')
	}
	if trials <= 0 {
		return error('vql.qec: trials must be positive, got ${trials}')
	}
	mut prng := QecPrng{
		state: if seed == 0 { u64(0x9e3779b97f4a7c15) } else { seed }
	}
	p_third := physical_p / 3.0
	mut failures := 0
	for _ in 0 .. trials {
		mut err_p := pauli_identity(code.n)!
		for q in 0 .. code.n {
			u := prng.next_f64()
			if u < p_third {
				err_p.set(q, .x)!
			} else if u < 2.0 * p_third {
				err_p.set(q, .y)!
			} else if u < physical_p {
				err_p.set(q, .z)!
			}
		}
		_, ok := dec.decode_and_verify(err_p) or {
			failures++
			continue
		}
		if !ok {
			failures++
		}
	}
	return f64(failures) / f64(trials)
}

// x_logical_error_rate estimates post-decoding logical failure probability under i.i.d. bit-flip (`X`) noise `flip_p`.
pub fn x_logical_error_rate(code StabilizerCode, dec SyndromeDecoder, flip_p f64, trials int, seed u64) !f64 {
	if flip_p < 0.0 || flip_p > 1.0 {
		return error('vql.qec: flip_p must lie in [0, 1], got ${flip_p}')
	}
	if trials <= 0 {
		return error('vql.qec: trials must be positive, got ${trials}')
	}
	mut prng := QecPrng{
		state: if seed == 0 { u64(0x9e3779b97f4a7c15) } else { seed }
	}
	mut failures := 0
	for _ in 0 .. trials {
		mut err_p := pauli_identity(code.n)!
		for q in 0 .. code.n {
			if prng.next_f64() < flip_p {
				err_p.set(q, .x)!
			}
		}
		_, ok := dec.decode_and_verify(err_p) or {
			failures++
			continue
		}
		if !ok {
			failures++
		}
	}
	return f64(failures) / f64(trials)
}
