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

fn test_shor_9_1_3_css_builder_and_logical_error_rates() {
	// 1. Shor [[9,1,3]] corrects all 27 single-qubit X, Y, Z errors
	shor := shor_9_1_3() or { panic(err) }
	dec_shor := new_syndrome_decoder(shor, 1) or { panic(err) }
	for q in 0 .. shor.n {
		for op in [Pauli.x, .y, .z] {
			err_p := pauli_single(shor.n, q, op) or { panic(err) }
			_, ok := dec_shor.decode_and_verify(err_p) or { panic(err) }
			assert ok
		}
	}

	// 2. General CSS constructor builds Steane [[7,1,3]] and enforces orthogonality
	steane_css := css_code_from_checks('steane_css', 7, 3, [
		[u8(1), 0, 1, 0, 1, 0, 1],
		[u8(0), 1, 1, 0, 0, 1, 1],
		[u8(0), 0, 0, 1, 1, 1, 1],
	], [
		[u8(1), 0, 1, 0, 1, 0, 1],
		[u8(0), 1, 1, 0, 0, 1, 1],
		[u8(0), 0, 0, 1, 1, 1, 1],
	], [u8(1), 1, 1, 1, 1, 1, 1], [u8(1), 1, 1, 1, 1, 1, 1]) or { panic(err) }
	dec_css := new_syndrome_decoder(steane_css, 1) or { panic(err) }
	_, ok_y := dec_css.decode_and_verify(pauli_single(7, 4, .y) or { panic(err) }) or { panic(err) }
	assert ok_y

	// 3. Repetition codes d = 3, 5, 7: logical X error rate suppresses sub-threshold noise as distance increases
	p_phys := 0.08
	c3 := repetition_bit_flip_code(3) or { panic(err) }
	c5 := repetition_bit_flip_code(5) or { panic(err) }
	c7 := repetition_bit_flip_code(7) or { panic(err) }
	d3 := new_x_syndrome_decoder(c3, 1) or { panic(err) }
	d5 := new_x_syndrome_decoder(c5, 2) or { panic(err) }
	d7 := new_x_syndrome_decoder(c7, 3) or { panic(err) }

	ler3 := x_logical_error_rate(c3, d3, p_phys, 4000, 11) or { panic(err) }
	ler5 := x_logical_error_rate(c5, d5, p_phys, 4000, 22) or { panic(err) }
	ler7 := x_logical_error_rate(c7, d7, p_phys, 4000, 33) or { panic(err) }
	assert ler3 < p_phys
	assert ler5 < ler3
	assert ler7 < ler5

	// 4. Steane [[7,1,3]] depolarizing logical error rate below physical p at low p
	steane := steane_7_1_3() or { panic(err) }
	dec_st := new_syndrome_decoder(steane, 1) or { panic(err) }
	ler_dep := logical_error_rate(steane, dec_st, 0.02, 2000, 44) or { panic(err) }
	assert ler_dep < 0.02
}
