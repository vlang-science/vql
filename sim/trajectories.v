module sim

import math
import math.complex
import vql.core

// TrajectoryNoiseOp attaches a Kraus noise channel to a specific circuit instruction index `op_index` on `targets`.
pub struct TrajectoryNoiseOp {
pub:
	op_index int
	channel  KrausChannel
	targets  []int
}

// TrajectoryResult summarizes Monte Carlo wavefunction trajectories over `shots` independent runs.
pub struct TrajectoryResult {
pub:
	num_qubits      int
	shots           int
	counts          map[string]int
	mean_probs      []f64
	avg_density_mat ?DensityMatrix
}

fn apply_single_kraus_to_sv(mut sv StateVector, k_mat []complex.Complex, targets []int) {
	dim := sv.amplitudes.len
	k := targets.len
	local_dim := 1 << k
	mut all_mask := 0
	mut target_masks := []int{len: k}
	for j, q in targets {
		m := 1 << q
		target_masks[j] = m
		all_mask |= m
	}
	mut gather := []complex.Complex{len: local_dim}
	mut indices := []int{len: local_dim}
	for idx in 0 .. dim {
		if (idx & all_mask) != 0 {
			continue
		}
		for b in 0 .. local_dim {
			mut gidx := idx
			for j in 0 .. k {
				if ((b >> j) & 1) != 0 {
					gidx |= target_masks[j]
				}
			}
			indices[b] = gidx
			gather[b] = sv.amplitudes[gidx]
		}
		for row in 0 .. local_dim {
			mut acc := complex.complex(0.0, 0.0)
			row_off := row * local_dim
			for col in 0 .. local_dim {
				acc = acc + k_mat[row_off + col] * gather[col]
			}
			sv.amplitudes[indices[row]] = acc
		}
	}
}

// sample_kraus_branch evolves `sv` along one stochastically sampled Kraus operator `K_m` with probability `<psi|K_m^\dagger K_m|psi>`.
pub fn (mut sv StateVector) sample_kraus_branch(channel KrausChannel, targets []int) ! {
	if targets.len != channel.num_qubits {
		return error('vql.sim: Kraus channel "${channel.name}" expects ${channel.num_qubits} targets, got ${targets.len}')
	}
	for i in 0 .. targets.len {
		q := targets[i]
		if q < 0 || q >= sv.num_qubits {
			return error('vql.sim: trajectory Kraus target ${q} out of range [0, ${sv.num_qubits - 1}]')
		}
		for j in i + 1 .. targets.len {
			if targets[j] == q {
				return error('vql.sim: duplicate target qubit ${q} in Kraus trajectory channel')
			}
		}
	}
	if !channel.is_cptp(1e-9) {
		return error('vql.sim: Kraus channel "${channel.name}" fails CPTP completeness check')
	}

	mut branch_states := [][]complex.Complex{len: channel.operators.len}
	mut branch_probs := []f64{len: channel.operators.len}
	mut total_p := 0.0
	orig := sv.amplitudes.clone()

	for m, k_op in channel.operators {
		sv.amplitudes = orig.clone()
		apply_single_kraus_to_sv(mut sv, k_op, targets)
		mut p_m := 0.0
		for a in sv.amplitudes {
			p_m += a.re * a.re + a.im * a.im
		}
		branch_states[m] = sv.amplitudes.clone()
		branch_probs[m] = p_m
		total_p += p_m
	}

	u := sv.prng.next_f64() * (if total_p > 0.0 { total_p } else { 1.0 })
	mut acc := 0.0
	mut chosen := channel.operators.len - 1
	for m, p_m in branch_probs {
		acc += p_m
		if u <= acc {
			chosen = m
			break
		}
	}

	sv.amplitudes = branch_states[chosen].clone()
	norm_p := branch_probs[chosen]
	if norm_p > 0.0 {
		inv := 1.0 / math.sqrt(norm_p)
		for i in 0 .. sv.amplitudes.len {
			a := sv.amplitudes[i]
			sv.amplitudes[i] = complex.complex(a.re * inv, a.im * inv)
		}
	} else {
		sv.amplitudes = orig
	}
}

// simulate_trajectories runs `shots` stochastic Monte Carlo wavefunction trajectories over `circ`
// with Kraus channels applied after matching `op_index` instructions (`op_index == -1` applies after every gate on `targets`).
pub fn simulate_trajectories(circ core.Circuit, noise_ops []TrajectoryNoiseOp, shots int, build_density bool, cfg SimulationConfig) !TrajectoryResult {
	if shots <= 0 {
		return error('vql.sim: trajectory shots must be positive, got ${shots}')
	}
	check_statevector_admission(circ.num_qubits, cfg)!
	if build_density {
		check_density_matrix_admission(circ.num_qubits, cfg)!
	}

	dim := 1 << circ.num_qubits
	mut prng := new_sim_prng(cfg)!
	mut counts := map[string]int{}
	mut mean_probs := []f64{len: dim, init: 0.0}
	mut dm_acc := []complex.Complex{}
	if build_density {
		dm_acc = []complex.Complex{len: dim * dim, init: complex.complex(0.0, 0.0)}
	}

	for shot in 0 .. shots {
		shot_cfg := SimulationConfig{
			max_memory_bytes: cfg.max_memory_bytes
			respect_host_mem: cfg.respect_host_mem
			use_seed:         true
			seed:             prng.next_u64() ^ u64(shot + 1)
		}
		mut sv := new_statevector(circ.num_qubits, shot_cfg)!
		mut clbits := []int{len: circ.num_clbits, init: 0}
		for op_idx, op in circ.ops {
			match op.kind {
				.gate {
					sv.apply_gate(op.gate)!
				}
				.measure {
					bit := sv.measure_qubit(op.qubits[0])!
					clbits[op.clbits[0]] = bit
				}
				.reset {
					sv.reset_qubit(op.qubits[0])!
				}
				.barrier {}
			}
			for n_op in noise_ops {
				if n_op.op_index == op_idx || (n_op.op_index < 0 && op.kind == .gate) {
					sv.sample_kraus_branch(n_op.channel, n_op.targets)!
				}
			}
		}

		probs := sv.probabilities()
		for i in 0 .. dim {
			mean_probs[i] += probs[i]
		}
		if build_density {
			for r in 0 .. dim {
				ar := sv.amplitudes[r]
				for c in 0 .. dim {
					dm_acc[r * dim + c] = dm_acc[r * dim + c] + ar * sv.amplitudes[c].conjugate()
				}
			}
		}
		// Sample one classical bitstring if circuit had no explicit final measurements
		mut label := ''
		if circ.num_clbits > 0 && circ.ops.any(it.kind == .measure) {
			mut chars := []u8{len: circ.num_clbits}
			for b in 0 .. circ.num_clbits {
				chars[circ.num_clbits - 1 - b] = if clbits[b] == 1 { `1` } else { `0` }
			}
			label = chars.bytestr()
		} else {
			sample_map := sv.sample(1)!
			for k, _ in sample_map {
				label = k
			}
		}
		counts[label] = (counts[label] or { 0 }) + 1
	}

	inv_shots := 1.0 / f64(shots)
	for i in 0 .. dim {
		mean_probs[i] *= inv_shots
	}
	mut avg_dm := ?DensityMatrix(none)
	if build_density {
		for i in 0 .. dim * dim {
			dm_acc[i] = complex.complex(dm_acc[i].re * inv_shots, dm_acc[i].im * inv_shots)
		}
		avg_dm = new_density_matrix_from_data(circ.num_qubits, dm_acc, cfg)!
	}
	return TrajectoryResult{
		num_qubits:      circ.num_qubits
		shots:           shots
		counts:          counts
		mean_probs:      mean_probs
		avg_density_mat: avg_dm
	}
}
