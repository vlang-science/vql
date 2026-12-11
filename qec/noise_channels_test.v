module qec

import math
import vql.core
import vql.sim

fn test_kraus_channels_are_cptp_and_preserve_trace() {
	pd := phase_damping_channel(0.35) or { panic(err) }
	assert pd.is_cptp(1e-9)

	cd := combined_damping_channel(0.25, 0.30) or { panic(err) }
	assert cd.is_cptp(1e-9)

	dep2 := two_qubit_depolarizing_channel(0.12) or { panic(err) }
	assert dep2.is_cptp(1e-9)

	cfg := sim.SimulationConfig{
		use_seed: true
		seed:     7
	}
	mut dm := sim.new_density_matrix(2, cfg) or { panic(err) }
	dm.apply_gate(core.gate_h(0) or { panic(err) }) or { panic(err) }
	dm.apply_gate(core.gate_cx(0, 1) or { panic(err) }) or { panic(err) }
	dm.apply_kraus(pd, [0]) or { panic(err) }
	dm.apply_kraus(cd, [1]) or { panic(err) }
	dm.apply_kraus(dep2, [0, 1]) or { panic(err) }
	assert dm.is_valid_state(1e-9)
}

fn test_phase_damping_decays_off_diagonal_coherence() {
	cfg := sim.SimulationConfig{}
	mut dm := sim.new_density_matrix(1, cfg) or { panic(err) }
	dm.apply_gate(core.gate_h(0) or { panic(err) }) or { panic(err) }
	lambda := 0.64
	pd := phase_damping_channel(lambda) or { panic(err) }
	dm.apply_kraus(pd, [0]) or { panic(err) }
	// |+><+| -> off-diagonal scales by sqrt(1 - lambda) = 0.6, diagonals stay 0.5
	assert math.abs(dm.get(0, 0).re - 0.5) < 1e-12
	assert math.abs(dm.get(1, 1).re - 0.5) < 1e-12
	assert math.abs(dm.get(0, 1).re - 0.5 * math.sqrt(1.0 - lambda)) < 1e-12
}

fn test_rejects_out_of_range_noise_probabilities() {
	if _ := phase_damping_channel(-0.1) {
		assert false, 'expected error for negative phase_damping'
	}
	if _ := two_qubit_depolarizing_channel(1.2) {
		assert false, 'expected error for depolarizing > 1'
	}
	bad := CircuitNoiseModel{
		depolarizing_1q: 1.5
	}
	if _ := bad.validate() {
		assert false, 'expected error for invalid CircuitNoiseModel'
	}
}

fn test_noisy_syndrome_density_matrix_bit_flip_3() {
	bf := bit_flip_3() or { panic(err) }
	cfg := sim.SimulationConfig{}
	// Prepare |100> (single X flip on qubit 0) on 3-qubit code -> stabilizers ZZI, IZZ -> syndrome (1, 0)
	mut dm := sim.new_density_matrix(3, cfg) or { panic(err) }
	dm.apply_gate(core.gate_x(0) or { panic(err) }) or { panic(err) }

	noiseless := CircuitNoiseModel{}
	out_clean, probs_clean := simulate_noisy_syndrome_density_matrix(bf, dm, noiseless, cfg) or {
		panic(err)
	}
	assert out_clean.is_valid_state(1e-9)
	assert probs_clean.len == 2
	// ZZI anticommutes with X_0 -> P(1) = 1.0; IZZ commutes with X_0 -> P(0) = 1.0
	assert math.abs(probs_clean[0][1] - 1.0) < 1e-9
	assert math.abs(probs_clean[1][0] - 1.0) < 1e-9

	noisy := CircuitNoiseModel{
		depolarizing_1q:   0.02
		depolarizing_2q:   0.04
		amplitude_damping: 0.05
		phase_damping:     0.05
		meas_flip:         0.03
	}
	out_noisy, probs_noisy := simulate_noisy_syndrome_density_matrix(bf, dm, noisy, cfg) or {
		panic(err)
	}
	assert out_noisy.is_valid_state(1e-9)
	assert probs_noisy[0][1] > 0.7 && probs_noisy[0][1] < 1.0
	assert probs_noisy[1][0] > 0.7 && probs_noisy[1][0] < 1.0
}

fn test_circuit_noise_syndrome_extraction_steane_and_surface() {
	steane := steane_7_1_3() or { panic(err) }
	cfg := sim.SimulationConfig{
		use_seed: true
		seed:     12345
	}
	clean_stats := evaluate_circuit_noise_syndrome(steane, CircuitNoiseModel{}, 256, cfg) or {
		panic(err)
	}
	assert clean_stats.non_zero_syndromes == 0
	assert clean_stats.logical_errors == 0

	low_noise := CircuitNoiseModel{
		depolarizing_1q:   0.001
		depolarizing_2q:   0.002
		amplitude_damping: 0.001
		phase_damping:     0.001
		meas_flip:         0.001
	}
	noisy_stats := evaluate_circuit_noise_syndrome(steane, low_noise, 512, cfg) or { panic(err) }
	assert noisy_stats.non_zero_syndromes > 0
	assert noisy_stats.detector_trigger_rate > 0.0
	assert noisy_stats.logical_error_rate < 0.25

	surf := surface_distance_3() or { panic(err) }
	nc_surf := build_noisy_syndrome_circuit(surf, 3, low_noise) or { panic(err) }
	pf := nc_surf.sample_detectors(128, cfg) or { panic(err) }
	assert pf.num_detectors == 3 * surf.stabilizers.len
	assert pf.shots == 128
}
