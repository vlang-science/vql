module qec

import math
import math.complex
import vql.core
import vql.sim

// CircuitNoiseModel configures circuit-level Pauli and relaxation/dephasing noise rates.
@[params]
pub struct CircuitNoiseModel {
pub:
	depolarizing_1q   f64
	depolarizing_2q   f64
	amplitude_damping f64
	phase_damping     f64
	reset_flip        f64
	meas_flip         f64
}

// CircuitNoiseStats summarizes noisy syndrome extraction and decoding outcomes.
pub struct CircuitNoiseStats {
pub:
	shots                 int
	num_detectors         int
	non_zero_syndromes    int
	decoded_shots         int
	logical_errors        int
	logical_error_rate    f64
	detector_trigger_rate f64
}

fn validate_prob(val f64, label string) ! {
	if math.is_nan(val) || val < 0.0 || val > 1.0 {
		return error('vql.qec: ${label} must lie in [0, 1], got ${val}')
	}
}

// validate checks that every probability parameter in the noise model lies in `[0, 1]`.
pub fn (m CircuitNoiseModel) validate() ! {
	validate_prob(m.depolarizing_1q, 'depolarizing_1q')!
	validate_prob(m.depolarizing_2q, 'depolarizing_2q')!
	validate_prob(m.amplitude_damping, 'amplitude_damping')!
	validate_prob(m.phase_damping, 'phase_damping')!
	validate_prob(m.reset_flip, 'reset_flip')!
	validate_prob(m.meas_flip, 'meas_flip')!
}

// phase_damping_channel constructs the single-qubit Kraus channel for pure phase damping with parameter `lambda in [0, 1]`.
pub fn phase_damping_channel(lambda f64) !sim.KrausChannel {
	validate_prob(lambda, 'phase_damping')!
	c0 := complex.complex(0.0, 0.0)
	c1 := complex.complex(1.0, 0.0)
	k0 := [c1, c0, c0, complex.complex(math.sqrt(1.0 - lambda), 0.0)]
	k1 := [c0, c0, c0, complex.complex(math.sqrt(lambda), 0.0)]
	return sim.KrausChannel{
		name:       'phase_damping'
		num_qubits: 1
		operators:  [k0, k1]
	}
}

fn matmul_2x2(a []complex.Complex, b []complex.Complex) []complex.Complex {
	return [
		a[0] * b[0] + a[1] * b[2],
		a[0] * b[1] + a[1] * b[3],
		a[2] * b[0] + a[3] * b[2],
		a[2] * b[1] + a[3] * b[3],
	]
}

// combined_damping_channel composes amplitude damping (`gamma`) followed by phase damping (`lambda`) into a single CPTP Kraus channel.
pub fn combined_damping_channel(gamma f64, lambda f64) !sim.KrausChannel {
	ad := sim.amplitude_damping_channel(gamma)!
	pd := phase_damping_channel(lambda)!
	mut ops := [][]complex.Complex{cap: ad.operators.len * pd.operators.len}
	for kp in pd.operators {
		for ka in ad.operators {
			ops << matmul_2x2(kp, ka)
		}
	}
	return sim.KrausChannel{
		name:       'combined_amplitude_phase_damping'
		num_qubits: 1
		operators:  ops
	}
}

fn single_pauli_2x2(idx int) []complex.Complex {
	c0 := complex.complex(0.0, 0.0)
	c1 := complex.complex(1.0, 0.0)
	cm1 := complex.complex(-1.0, 0.0)
	ci := complex.complex(0.0, 1.0)
	cmi := complex.complex(0.0, -1.0)
	return match idx {
		0 { [c1, c0, c0, c1] }
		1 { [c0, c1, c1, c0] }
		2 { [c0, cmi, ci, c0] }
		else { [c1, c0, c0, cm1] }
	}
}

fn kron_2x2(a []complex.Complex, b []complex.Complex) []complex.Complex {
	mut out := []complex.Complex{len: 16}
	for r1 in 0 .. 2 {
		for c1 in 0 .. 2 {
			av := a[r1 * 2 + c1]
			for r2 in 0 .. 2 {
				for c2 in 0 .. 2 {
					out[(r1 * 2 + r2) * 4 + (c1 * 2 + c2)] = av * b[r2 * 2 + c2]
				}
			}
		}
	}
	return out
}

// two_qubit_depolarizing_channel constructs the 16-operator CPTP two-qubit depolarizing channel with total error rate `p in [0, 1]`.
pub fn two_qubit_depolarizing_channel(p f64) !sim.KrausChannel {
	validate_prob(p, 'two_qubit_depolarizing')!
	s0 := math.sqrt(1.0 - p)
	sp := math.sqrt(p / 15.0)
	mut ops := [][]complex.Complex{cap: 16}
	for p1 in 0 .. 4 {
		m1 := single_pauli_2x2(p1)
		for p0 in 0 .. 4 {
			m0 := single_pauli_2x2(p0)
			// Little-endian local basis places qubit 1 in the high bit and qubit 0 in the low bit.
			base := kron_2x2(m1, m0)
			weight := if p1 == 0 && p0 == 0 { s0 } else { sp }
			mut scaled := []complex.Complex{len: 16}
			for i, v in base {
				scaled[i] = complex.complex(v.re * weight, v.im * weight)
			}
			ops << scaled
		}
	}
	return sim.KrausChannel{
		name:       'two_qubit_depolarizing'
		num_qubits: 2
		operators:  ops
	}
}

// pauli_twirl_damping_rates returns the Pauli-twirled approximation `(px, py, pz)` for amplitude damping `gamma` and phase damping `lambda`.
pub fn pauli_twirl_damping_rates(gamma f64, lambda f64) !(f64, f64, f64) {
	validate_prob(gamma, 'amplitude_damping')!
	validate_prob(lambda, 'phase_damping')!
	// Pauli twirl of amplitude damping: px = py = gamma / 4, pz_ad = (1 - sqrt(1 - gamma)) / 2 - gamma / 4.
	px := gamma * 0.25
	py := gamma * 0.25
	mut pz_ad := 0.5 * (1.0 - math.sqrt(1.0 - gamma)) - gamma * 0.25
	if pz_ad < 0.0 {
		pz_ad = 0.0
	}
	pz_pd := 0.5 * (1.0 - math.sqrt(1.0 - lambda))
	// Combine independent Z-channel rates: p_z = p1 + p2 - 2*p1*p2.
	mut pz := pz_ad + pz_pd - 2.0 * pz_ad * pz_pd
	if pz < 0.0 {
		pz = 0.0
	} else if pz > 1.0 {
		pz = 1.0
	}
	return px, py, pz
}

fn append_pauli_twirl_idle(mut nc sim.NoisyCliffordCircuit, q int, px f64, py f64, pz f64) ! {
	if px > 0.0 {
		nc.x_error(q, px)!
	}
	if py > 0.0 {
		nc.y_error(q, py)!
	}
	if pz > 0.0 {
		nc.z_error(q, pz)!
	}
}

// build_noisy_syndrome_circuit builds a Stim-style `NoisyCliffordCircuit` performing `rounds` noisy stabilizer syndrome extraction rounds for `code`.
pub fn build_noisy_syndrome_circuit(code StabilizerCode, rounds int, noise CircuitNoiseModel) !sim.NoisyCliffordCircuit {
	code.validate()!
	if rounds <= 0 {
		return error('vql.qec: syndrome extraction rounds must be positive, got ${rounds}')
	}
	noise.validate()!
	num_data := code.n
	num_anc := code.stabilizers.len
	mut nc := sim.new_noisy_clifford_circuit(num_data + num_anc)!
	px, py, pz := pauli_twirl_damping_rates(noise.amplitude_damping, noise.phase_damping)!

	mut prev_round_meas := []int{}
	for r in 0 .. rounds {
		// Idle noise on data qubits between rounds
		for q in 0 .. num_data {
			if noise.depolarizing_1q > 0.0 {
				nc.depolarize1(q, noise.depolarizing_1q)!
			}
			append_pauli_twirl_idle(mut nc, q, px, py, pz)!
		}

		mut cur_round_meas := []int{cap: num_anc}
		for s_idx, stab in code.stabilizers {
			anc := num_data + s_idx
			nc.reset(anc)!
			if noise.reset_flip > 0.0 {
				nc.x_error(anc, noise.reset_flip)!
			}
			nc.h(anc)!
			if noise.depolarizing_1q > 0.0 {
				nc.depolarize1(anc, noise.depolarizing_1q)!
			}
			for q in 0 .. num_data {
				op := stab.get(q)!
				match op {
					.i {}
					.x {
						nc.cx(anc, q)!
						if noise.depolarizing_2q > 0.0 {
							nc.depolarize2(anc, q, noise.depolarizing_2q)!
						}
					}
					.y {
						nc.cy(anc, q)!
						if noise.depolarizing_2q > 0.0 {
							nc.depolarize2(anc, q, noise.depolarizing_2q)!
						}
					}
					.z {
						nc.cz(anc, q)!
						if noise.depolarizing_2q > 0.0 {
							nc.depolarize2(anc, q, noise.depolarizing_2q)!
						}
					}
				}
			}
			nc.h(anc)!
			if noise.depolarizing_1q > 0.0 {
				nc.depolarize1(anc, noise.depolarizing_1q)!
			}
			m_idx := nc.measure(anc, noise.meas_flip)!
			cur_round_meas << m_idx
			if r == 0 {
				nc.detector([m_idx])!
			} else {
				nc.detector([prev_round_meas[s_idx], m_idx])!
			}
		}
		prev_round_meas = cur_round_meas.clone()
	}

	mut data_meas := []int{cap: num_data}
	for q in 0 .. num_data {
		data_meas << nc.measure(q, noise.meas_flip)!
	}
	for l_idx, lz in code.logical_z {
		mut obs_meas := []int{}
		for q in 0 .. num_data {
			op := lz.get(q)!
			if op == .z || op == .y {
				obs_meas << data_meas[q]
			}
		}
		nc.observable(l_idx, obs_meas)!
	}
	return nc
}

// simulate_noisy_syndrome_density_matrix executes one noisy syndrome extraction round on `initial_dm` using exact Kraus channels for depolarizing, amplitude-damping, and phase-damping noise.
pub fn simulate_noisy_syndrome_density_matrix(code StabilizerCode, initial_dm sim.DensityMatrix, noise CircuitNoiseModel, cfg sim.SimulationConfig) !(sim.DensityMatrix, [][]f64) {
	code.validate()!
	noise.validate()!
	if initial_dm.num_qubits != code.n {
		return error('vql.qec: initial_dm has ${initial_dm.num_qubits} qubits, expected ${code.n}')
	}
	total_qubits := code.n + 1
	sim.check_density_matrix_admission(total_qubits, cfg)!
	dim_full := 1 << total_qubits
	dim_data := 1 << code.n
	mut dm := sim.new_density_matrix(total_qubits, cfg)!
	// Embed data density matrix into data qubits `0..n-1` with ancilla qubit `n` in `|0><0|`.
	mut embedded := []complex.Complex{len: dim_full * dim_full, init: complex.complex(0.0, 0.0)}
	for r in 0 .. dim_data {
		for c in 0 .. dim_data {
			embedded[r * dim_full + c] = initial_dm.get(r, c)
		}
	}
	dm.data = embedded

	dep1 := sim.depolarizing_channel(noise.depolarizing_1q)!
	dep2 := two_qubit_depolarizing_channel(noise.depolarizing_2q)!
	damp := combined_damping_channel(noise.amplitude_damping, noise.phase_damping)!

	if noise.depolarizing_1q > 0.0 {
		for q in 0 .. code.n {
			dm.apply_kraus(dep1, [q])!
		}
	}
	if noise.amplitude_damping > 0.0 || noise.phase_damping > 0.0 {
		for q in 0 .. code.n {
			dm.apply_kraus(damp, [q])!
		}
	}

	anc := code.n
	mut stab_probs := [][]f64{cap: code.stabilizers.len}
	for stab in code.stabilizers {
		dm.reset_qubit(anc)!
		if noise.reset_flip > 0.0 {
			dm.apply_kraus(sim.bit_flip_channel(noise.reset_flip)!, [anc])!
		}
		dm.apply_gate(core.gate_h(anc)!)!
		if noise.depolarizing_1q > 0.0 {
			dm.apply_kraus(dep1, [anc])!
		}
		for q in 0 .. code.n {
			op := stab.get(q)!
			match op {
				.i {}
				.x {
					dm.apply_gate(core.gate_cx(anc, q)!)!
					if noise.depolarizing_2q > 0.0 {
						dm.apply_kraus(dep2, [anc, q])!
					}
				}
				.y {
					dm.apply_gate(core.gate_cy(anc, q)!)!
					if noise.depolarizing_2q > 0.0 {
						dm.apply_kraus(dep2, [anc, q])!
					}
				}
				.z {
					dm.apply_gate(core.gate_cz(anc, q)!)!
					if noise.depolarizing_2q > 0.0 {
						dm.apply_kraus(dep2, [anc, q])!
					}
				}
			}
		}
		dm.apply_gate(core.gate_h(anc)!)!
		if noise.depolarizing_1q > 0.0 {
			dm.apply_kraus(dep1, [anc])!
		}
		if noise.meas_flip > 0.0 {
			dm.apply_kraus(sim.bit_flip_channel(noise.meas_flip)!, [anc])!
		}
		// Compute marginal P(anc=0), P(anc=1) before resetting ancilla for the next stabilizer.
		mut p0 := 0.0
		mut p1 := 0.0
		anc_mask := 1 << anc
		for basis in 0 .. dim_full {
			prob := dm.get(basis, basis).re
			if (basis & anc_mask) == 0 {
				p0 += prob
			} else {
				p1 += prob
			}
		}
		stab_probs << [p0, p1]
		// Non-selective projective Z measurement on ancilla to project onto syndrome eigenspace.
		dm.apply_kraus(sim.phase_flip_channel(0.5)!, [anc])!
	}
	return dm, stab_probs
}

// evaluate_circuit_noise_syndrome samples noisy single-round syndrome extraction via `PauliFrame`, decodes syndromes with `SyndromeDecoder`, and returns logical error statistics.
pub fn evaluate_circuit_noise_syndrome(code StabilizerCode, noise CircuitNoiseModel, shots int, cfg sim.SimulationConfig) !CircuitNoiseStats {
	if shots <= 0 {
		return error('vql.qec: shots must be positive, got ${shots}')
	}
	nc := build_noisy_syndrome_circuit(code, 1, noise)!
	dec := new_syndrome_decoder(code, 1)!
	res := nc.sample_detectors(shots, cfg)!

	mut non_zero_syn := 0
	mut decoded_ok := 0
	mut logical_errs := 0
	mut det_triggers := 0

	for s in 0 .. shots {
		syn := res.detector_syndrome(s)!
		mut has_nz := false
		for b in syn {
			if b != 0 {
				has_nz = true
				det_triggers++
			}
		}
		if has_nz {
			non_zero_syn++
		}
		rec := dec.decode(syn) or {
			logical_errs++
			continue
		}
		decoded_ok++
		mut rec_obs := u8(0)
		if code.logical_z.len > 0 {
			if !(rec.commutes_with(code.logical_z[0])!) {
				rec_obs = 1
			}
		}
		actual_obs := if res.num_observables > 0 { res.observable(s, 0)! } else { u8(0) }
		if (rec_obs ^ actual_obs) != 0 {
			logical_errs++
		}
	}

	total_dets := f64(shots) * f64(res.num_detectors)
	return CircuitNoiseStats{
		shots:                 shots
		num_detectors:         res.num_detectors
		non_zero_syndromes:    non_zero_syn
		decoded_shots:         decoded_ok
		logical_errors:        logical_errs
		logical_error_rate:    f64(logical_errs) / f64(shots)
		detector_trigger_rate: if total_dets > 0.0 { f64(det_triggers) / total_dets } else { 0.0 }
	}
}
