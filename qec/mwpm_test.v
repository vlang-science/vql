module qec

import math

fn test_mwpm_code_backed_corrects_single_qubit_errors() {
	code := surface_distance_3()!
	mx := new_mwpm_x_decoder(code)!
	mz := new_mwpm_z_decoder(code)!
	for q in 0 .. code.n {
		err_x := pauli_single(code.n, q, .x)!
		syn_x := extract_syndrome(code, err_x)!
		rec_x := mx.decode_pauli(syn_x)!
		res_x := rec_x.mul(err_x)!
		assert is_stabilizer_equivalent(code, res_x)!, 'X error on qubit ${q} was not corrected'
		err_z := pauli_single(code.n, q, .z)!
		syn_z := extract_syndrome(code, err_z)!
		rec_z := mz.decode_pauli(syn_z)!
		res_z := rec_z.mul(err_z)!
		assert is_stabilizer_equivalent(code, res_z)!, 'Z error on qubit ${q} was not corrected'
	}
}

fn test_mwpm_matches_brute_force_on_small_dem() {
	dem := parse_dem('error(0.1) D0 D1 L0\nerror(0.05) D1 D2 L1\nerror(0.02) D0 D2\nerror(0.03) D2 L0')!
	dec := new_mwpm_decoder(dem)!
	// Enumerate every error subset and record the minimum weight and the
	// observable flips of every minimum-weight subset per syndrome.
	mut min_weight := map[string]f64{}
	mut min_obs := map[string][][]u8{}
	for mask in 0 .. (1 << dec.edges.len) {
		mut syn := []u8{len: dec.num_detectors}
		mut obs := []u8{len: dec.num_observables}
		mut weight := f64(0)
		for e_idx in 0 .. dec.edges.len {
			if (mask >> e_idx) & 1 == 0 {
				continue
			}
			e := dec.edges[e_idx]
			weight += e.weight
			syn[e.u] ^= u8(1)
			if e.v != dec.boundary_node {
				syn[e.v] ^= u8(1)
			}
			for l in e.observables {
				obs[l] ^= u8(1)
			}
		}
		key := syndrome_key(syn)
		if key !in min_weight || weight < min_weight[key] - 1e-12 {
			min_weight[key] = weight
			min_obs[key] = [obs]
		} else if math.abs(weight - min_weight[key]) < 1e-12 {
			min_obs[key] << obs
		}
	}
	for key, _ in min_weight {
		mut syn := []u8{len: dec.num_detectors}
		for i in 0 .. key.len {
			if key[i] == `1` {
				syn[i] = u8(1)
			}
		}
		pred := dec.predict_observables(syn)!
		mut found := false
		for obs in min_obs[key] {
			if pred == obs {
				found = true
				break
			}
		}
		assert found, 'syndrome "${key}": MWPM observables ${pred} not among brute-force minima ${min_obs[key]}'
	}
}

fn test_mwpm_deterministic_and_validates_input() {
	dem := parse_dem('error(0.1) D0 D1 L0\nerror(0.05) D1 D2 L1\nerror(0.02) D0 D2\nerror(0.03) D2 L0')!
	dec := new_mwpm_decoder(dem)!
	syn := [u8(1), 1, 0]!
	first := dec.decode_edges(syn)!
	second := dec.decode_edges(syn)!
	assert first == second
	if _ := dec.decode_edges([u8(0)]) {
		assert false, 'wrong syndrome length should fail'
	}
	empty := dec.decode_edges([u8(0), 0, 0]!)!
	assert empty.len == 0
}

fn test_mwpm_surface_codes_improve_with_distance() {
	p := 0.03
	mut rates := []f64{}
	for d in [3, 5, 7] {
		code := rotated_surface_code(d)!
		dem := dem_from_x_noise(code, p)!
		dec := new_mwpm_decoder(dem)!
		batch := dem.sample_detectors(2000, u64(700 + d))!
		ler := dec.decode_dem_batch(batch)!
		rates << ler
	}
	assert rates[0] > 0.0, 'd=3 should have a non-zero logical error rate at p=${p}'
	assert rates[0] > rates[1], 'd=5 (${rates[1]}) should beat d=3 (${rates[0]})'
	assert rates[1] > rates[2], 'd=7 (${rates[2]}) should beat d=5 (${rates[1]})'
}

fn test_mwpm_rejects_non_graph_like_dem() {
	mut dem := new_detector_error_model(3, 0)!
	dem.add_error(0.1, [0, 1, 2], [])!
	if _ := new_mwpm_decoder(dem) {
		assert false, 'errors flipping 3 detectors should be rejected'
	}
}

fn test_mwpm_boundaryless_cycle_preserves_weights() {
	// Closed 4-cycle with no boundary edges (periodic/toric-like topology):
	// edges 0 (D0-D1, p=0.01) & 2 (D2-D3, p=0.01) are much heavier than
	// edges 1 (D1-D2, p=0.10) & 3 (D3-D0, p=0.10).
	dem := parse_dem('error(0.01) D0 D1 L0\nerror(0.1) D1 D2\nerror(0.01) D2 D3\nerror(0.1) D3 D0')!
	dec := new_mwpm_decoder(dem)!
	corr := dec.decode_edges([u8(1), 1, 1, 1]!)!
	assert corr == [1, 3], 'expected lighter matching [1, 3], got ${corr}'
	// Odd number of defects on a boundaryless graph must fail cleanly.
	if _ := dec.decode_edges([u8(1), 0, 0, 0]!) {
		assert false, 'odd defects without boundary should fail'
	}
}

fn test_mwpm_disconnected_component_and_input_validation() {
	// Component A (D0-D1-D2-D3) has no boundary edges; component B (D4) has a boundary edge.
	dem := parse_dem('error(0.01) D0 D1\nerror(0.1) D1 D2\nerror(0.01) D2 D3\nerror(0.1) D3 D0\nerror(0.05) D4 L0')!
	dec := new_mwpm_decoder(dem)!
	corr := dec.decode_edges([u8(1), 1, 1, 1, 1]!)!
	assert corr == [1, 3, 4], 'expected [1, 3, 4], got ${corr}'
	// Non-binary non-zero syndrome entries should normalize consistently.
	corr_nonbin := dec.decode_edges([u8(2), 1, 3, 1, 1]!)!
	assert corr_nonbin == [1, 3, 4]
	// NaN / out-of-range probabilities must be rejected.
	mut bad_dem := new_detector_error_model(2, 0)!
	bad_dem.errors << DemError{
		prob:      math.nan()
		detectors: [0, 1]
	}
	if _ := new_mwpm_decoder(bad_dem) {
		assert false, 'NaN DEM probability should be rejected'
	}
	// Zero-shot batch must be rejected instead of dividing by zero.
	if _ := dec.decode_dem_batch(DemSampleResult{
		num_detectors:   5
		num_observables: 1
		shots:           0
	}) {
		assert false, 'zero-shot batch should be rejected'
	}
}

fn test_mwpm_code_backed_corrects_single_qubit_errors_d5_d7() {
	// The d=3 case above uses the smallest surface code, small enough for a
	// lookup table; d=5 and d=7 exercise the scalable blossom matcher
	// ([25,1,5] and [49,1,7] codes).
	for d in [5, 7] {
		code := rotated_surface_code(d)!
		mx := new_mwpm_x_decoder(code)!
		mz := new_mwpm_z_decoder(code)!
		for q in 0 .. code.n {
			err_x := pauli_single(code.n, q, .x)!
			syn_x := extract_syndrome(code, err_x)!
			rec_x := mx.decode_pauli(syn_x)!
			res_x := rec_x.mul(err_x)!
			assert is_stabilizer_equivalent(code, res_x)!, 'd=${d}: X error on qubit ${q} was not corrected'
			err_z := pauli_single(code.n, q, .z)!
			syn_z := extract_syndrome(code, err_z)!
			rec_z := mz.decode_pauli(syn_z)!
			res_z := rec_z.mul(err_z)!
			assert is_stabilizer_equivalent(code, res_z)!, 'd=${d}: Z error on qubit ${q} was not corrected'
		}
	}
}

fn test_mwpm_corrects_weight_three_error_d7() {
	// Weight-3 X error on the [49,1,7] code: beyond any lookup table, and inside
	// the code's t=3 correction radius.
	code := rotated_surface_code(7)!
	mut err := pauli_identity(code.n)!
	err.set(1, .x)!
	err.set(24, .x)!
	err.set(47, .x)!
	dec := new_mwpm_x_decoder(code)!
	syn := extract_syndrome(code, err)!
	rec := dec.decode_pauli(syn)!
	assert is_stabilizer_equivalent(code, rec.mul(err)!)!, 'weight-3 X error on d=7 was not corrected'
}

fn test_mwpm_combined_xz_dem_improves_with_distance() {
	// dem_from_stabilizer_code carries both X- and Z-noise mechanisms and 2k
	// observables (logical_z flips from X errors, logical_x flips from Z errors).
	p := 0.03
	mut rates := []f64{}
	for d in [3, 5, 7] {
		code := rotated_surface_code(d)!
		dem := dem_from_stabilizer_code(code, p, p)!
		assert dem.num_observables == 2 * code.k
		dec := new_mwpm_decoder(dem)!
		batch := dem.sample_detectors(10000, u64(900 + d))!
		rates << dec.decode_dem_batch(batch)!
	}
	assert rates[0] > 0.0, 'd=3 should have a non-zero logical error rate at p=${p}'
	assert rates[0] > rates[1], 'd=5 (${rates[1]}) should beat d=3 (${rates[0]})'
	assert rates[1] > rates[2], 'd=7 (${rates[2]}) should beat d=5 (${rates[1]})'
}
