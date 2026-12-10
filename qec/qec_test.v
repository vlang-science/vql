module qec

fn test_pauli_algebra_symplectic_and_commutation() {
	x0 := pauli_from_string('XI') or { panic(err) }
	z0 := pauli_from_string('ZI') or { panic(err) }
	y0 := pauli_from_string('YI') or { panic(err) }

	assert !(x0.commutes_with(z0) or { panic(err) })
	assert x0.commutes_with(pauli_from_string('IX') or { panic(err) }) or { panic(err) }
	assert x0.weight() == 1

	// X * Z = -i Y (phase = 3)
	xz := x0.mul(z0) or { panic(err) }
	assert xz.phase == 3
	assert xz.str() == '-iYI'

	// X * Y = i Z (phase = 1)
	xy := x0.mul(y0) or { panic(err) }
	assert xy.phase == 1
	assert xy.str() == '+iZI'

	// Y * Y = +I
	yy := y0.mul(y0) or { panic(err) }
	assert yy.phase == 0
	assert yy.weight() == 0
}

fn test_bit_flip_and_phase_flip_3_qubit_codes() {
	bf := bit_flip_3() or { panic(err) }
	dec_bf := new_syndrome_decoder(bf, 1) or { panic(err) }
	for q in 0 .. bf.n {
		err_x := pauli_single(bf.n, q, .x) or { panic(err) }
		_, ok := dec_bf.decode_and_verify(err_x) or { panic(err) }
		assert ok
	}

	pf := phase_flip_3() or { panic(err) }
	dec_pf := new_syndrome_decoder(pf, 1) or { panic(err) }
	for q in 0 .. pf.n {
		err_z := pauli_single(pf.n, q, .z) or { panic(err) }
		_, ok := dec_pf.decode_and_verify(err_z) or { panic(err) }
		assert ok
	}
}

fn test_steane_7_1_3_corrects_all_single_qubit_x_y_z_errors() {
	steane := steane_7_1_3() or { panic(err) }
	dec := new_syndrome_decoder(steane, 1) or { panic(err) }

	for q in 0 .. steane.n {
		for op in [Pauli.x, .y, .z] {
			err_p := pauli_single(steane.n, q, op) or { panic(err) }
			syn := extract_syndrome(steane, err_p) or { panic(err) }
			mut non_zero := false
			for b in syn {
				if b != 0 {
					non_zero = true
					break
				}
			}
			assert non_zero
			_, ok := dec.decode_and_verify(err_p) or { panic(err) }
			assert ok
		}
	}
}

fn test_surface_distance_3_corrects_all_single_qubit_x_y_z_errors() {
	surf := surface_distance_3() or { panic(err) }
	dec := new_syndrome_decoder(surf, 2) or { panic(err) }

	for q in 0 .. surf.n {
		for op in [Pauli.x, .y, .z] {
			err_p := pauli_single(surf.n, q, op) or { panic(err) }
			syn := extract_syndrome(surf, err_p) or { panic(err) }
			mut non_zero := false
			for b in syn {
				if b != 0 {
					non_zero = true
					break
				}
			}
			assert non_zero
			_, ok := dec.decode_and_verify(err_p) or { panic(err) }
			assert ok
		}
	}
}
