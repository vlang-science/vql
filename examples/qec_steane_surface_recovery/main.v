module main

import vql.qec

fn main() {
	steane := qec.steane_7_1_3() or { panic(err) }
	dec_st := qec.new_syndrome_decoder(steane, 1) or { panic(err) }
	err_y := qec.pauli_single(steane.n, 3, .y) or { panic(err) }
	rec_y, ok_y := dec_st.decode_and_verify(err_y) or { panic(err) }
	println('Steane [[7,1,3]] error=${err_y}, recovery=${rec_y}, stabilizer_equiv=${ok_y}')

	surf := qec.surface_distance_3() or { panic(err) }
	dec_sf := qec.new_syndrome_decoder(surf, 2) or { panic(err) }
	ler := qec.logical_error_rate(surf, dec_sf, 0.02, 2000, 42) or { panic(err) }
	println('Surface [[9,1,3]] depolarizing p=0.02 logical error rate (2000 trials): ${ler:.4f}')
}
