module sim

import math
import vql.core

// NoisyOpKind enumerates operations supported by the 64-shot bit-packed Pauli-frame simulator.
pub enum NoisyOpKind {
	gate
	measure
	reset
	x_error
	y_error
	z_error
	depolarize1
	depolarize2
}

// NoisyOp represents a single Clifford gate, measurement, reset, or Pauli noise channel instruction.
pub struct NoisyOp {
pub:
	kind    NoisyOpKind
	gate    core.Gate
	qubits  []int
	prob    f64
	meas_id int = -1
}

// NoisyCliffordCircuit stores a Clifford circuit interleaved with Pauli noise, measurements,
// resets, and Stim-style detector/observable parity annotations.
pub struct NoisyCliffordCircuit {
pub mut:
	num_qubits       int
	ops              []NoisyOp
	num_measurements int
	detectors        [][]int
	observables      [][]int
}

// PauliFrameResult holds 64-shot bit-packed measurement, detector, and observable samples.
// Each row `r` occupies `words = (shots + 63) / 64` `u64` words in little-endian bit order.
pub struct PauliFrameResult {
pub:
	shots            int
	words            int
	num_measurements int
	num_detectors    int
	num_observables  int
	meas_bits        []u64
	detector_bits    []u64
	observable_bits  []u64
}

// new_noisy_clifford_circuit constructs an empty noisy Clifford circuit over `num_qubits` qubits.
pub fn new_noisy_clifford_circuit(num_qubits int) !NoisyCliffordCircuit {
	if num_qubits <= 0 {
		return error('vql.sim: NoisyCliffordCircuit num_qubits must be positive, got ${num_qubits}')
	}
	return NoisyCliffordCircuit{
		num_qubits: num_qubits
	}
}

fn (c NoisyCliffordCircuit) check_qubit(q int) ! {
	if q < 0 || q >= c.num_qubits {
		return error('vql.sim: qubit ${q} out of range [0, ${c.num_qubits - 1}]')
	}
}

fn check_noise_prob(p f64, label string) ! {
	if math.is_nan(p) || p < 0.0 || p > 1.0 {
		return error('vql.sim: ${label} probability must lie in [0, 1], got ${p}')
	}
}

// add_gate appends a Clifford gate to the noisy circuit and rejects non-Clifford gates.
pub fn (mut c NoisyCliffordCircuit) add_gate(g core.Gate) ! {
	if !g.is_clifford() {
		return error('vql.sim: non-Clifford gate "${g.name()}" is not supported by PauliFrame')
	}
	for q in g.targets {
		c.check_qubit(q)!
	}
	c.ops << NoisyOp{
		kind:   .gate
		gate:   g
		qubits: g.targets.clone()
	}
}

// h appends a Hadamard gate on qubit `q`.
pub fn (mut c NoisyCliffordCircuit) h(q int) ! {
	c.add_gate(core.gate_h(q)!)!
}

// x appends a Pauli-X gate on qubit `q`.
pub fn (mut c NoisyCliffordCircuit) x(q int) ! {
	c.add_gate(core.gate_x(q)!)!
}

// y appends a Pauli-Y gate on qubit `q`.
pub fn (mut c NoisyCliffordCircuit) y(q int) ! {
	c.add_gate(core.gate_y(q)!)!
}

// z appends a Pauli-Z gate on qubit `q`.
pub fn (mut c NoisyCliffordCircuit) z(q int) ! {
	c.add_gate(core.gate_z(q)!)!
}

// s appends a phase S gate on qubit `q`.
pub fn (mut c NoisyCliffordCircuit) s(q int) ! {
	c.add_gate(core.gate_s(q)!)!
}

// sdg appends an S-dagger gate on qubit `q`.
pub fn (mut c NoisyCliffordCircuit) sdg(q int) ! {
	c.add_gate(core.gate_sdg(q)!)!
}

// cx appends a CNOT gate from `ctrl` to `tgt`.
pub fn (mut c NoisyCliffordCircuit) cx(ctrl int, tgt int) ! {
	c.add_gate(core.gate_cx(ctrl, tgt)!)!
}

// cy appends a controlled-Y gate from `ctrl` to `tgt`.
pub fn (mut c NoisyCliffordCircuit) cy(ctrl int, tgt int) ! {
	c.add_gate(core.gate_cy(ctrl, tgt)!)!
}

// cz appends a controlled-Z gate between `q0` and `q1`.
pub fn (mut c NoisyCliffordCircuit) cz(q0 int, q1 int) ! {
	c.add_gate(core.gate_cz(q0, q1)!)!
}

// swap appends a SWAP gate between `q0` and `q1`.
pub fn (mut c NoisyCliffordCircuit) swap(q0 int, q1 int) ! {
	c.add_gate(core.gate_swap(q0, q1)!)!
}

// x_error appends an independent bit-flip (`X`) error with probability `p` on qubit `q`.
pub fn (mut c NoisyCliffordCircuit) x_error(q int, p f64) ! {
	c.check_qubit(q)!
	check_noise_prob(p, 'x_error')!
	c.ops << NoisyOp{
		kind:   .x_error
		qubits: [q]
		prob:   p
	}
}

// y_error appends an independent `Y` error with probability `p` on qubit `q`.
pub fn (mut c NoisyCliffordCircuit) y_error(q int, p f64) ! {
	c.check_qubit(q)!
	check_noise_prob(p, 'y_error')!
	c.ops << NoisyOp{
		kind:   .y_error
		qubits: [q]
		prob:   p
	}
}

// z_error appends an independent phase-flip (`Z`) error with probability `p` on qubit `q`.
pub fn (mut c NoisyCliffordCircuit) z_error(q int, p f64) ! {
	c.check_qubit(q)!
	check_noise_prob(p, 'z_error')!
	c.ops << NoisyOp{
		kind:   .z_error
		qubits: [q]
		prob:   p
	}
}

// depolarize1 appends a single-qubit depolarizing channel (`X, Y, Z` each with probability `p / 3`).
pub fn (mut c NoisyCliffordCircuit) depolarize1(q int, p f64) ! {
	c.check_qubit(q)!
	check_noise_prob(p, 'depolarize1')!
	c.ops << NoisyOp{
		kind:   .depolarize1
		qubits: [q]
		prob:   p
	}
}

// depolarize2 appends a two-qubit depolarizing channel (each of 15 non-identity Paulis with probability `p / 15`).
pub fn (mut c NoisyCliffordCircuit) depolarize2(q0 int, q1 int, p f64) ! {
	c.check_qubit(q0)!
	c.check_qubit(q1)!
	if q0 == q1 {
		return error('vql.sim: depolarize2 qubits must be distinct (${q0})')
	}
	check_noise_prob(p, 'depolarize2')!
	c.ops << NoisyOp{
		kind:   .depolarize2
		qubits: [q0, q1]
		prob:   p
	}
}

// measure appends a Z-basis measurement of `q` with classical readout flip probability `flip_p` and returns its measurement index.
pub fn (mut c NoisyCliffordCircuit) measure(q int, flip_p f64) !int {
	c.check_qubit(q)!
	check_noise_prob(flip_p, 'measure_flip')!
	idx := c.num_measurements
	c.num_measurements++
	c.ops << NoisyOp{
		kind:    .measure
		qubits:  [q]
		prob:    flip_p
		meas_id: idx
	}
	return idx
}

// reset appends a `|0>` reset on qubit `q` (clearing accumulated Pauli frame errors on `q`).
pub fn (mut c NoisyCliffordCircuit) reset(q int) ! {
	c.check_qubit(q)!
	c.ops << NoisyOp{
		kind:   .reset
		qubits: [q]
	}
}

// detector registers a parity detector defined as the XOR of `meas_indices` and returns its detector index.
pub fn (mut c NoisyCliffordCircuit) detector(meas_indices []int) !int {
	for m in meas_indices {
		if m < 0 || m >= c.num_measurements {
			return error('vql.sim: detector measurement index ${m} out of range [0, ${c.num_measurements - 1}]')
		}
	}
	d_idx := c.detectors.len
	c.detectors << meas_indices.clone()
	return d_idx
}

// observable registers or appends measurement parity indices to logical observable `obs_idx`.
pub fn (mut c NoisyCliffordCircuit) observable(obs_idx int, meas_indices []int) ! {
	if obs_idx < 0 || obs_idx > c.observables.len {
		return error('vql.sim: observable index ${obs_idx} must be in [0, ${c.observables.len}]')
	}
	for m in meas_indices {
		if m < 0 || m >= c.num_measurements {
			return error('vql.sim: observable measurement index ${m} out of range [0, ${c.num_measurements - 1}]')
		}
	}
	if obs_idx == c.observables.len {
		c.observables << meas_indices.clone()
	} else {
		c.observables[obs_idx] << meas_indices
	}
}

fn sample_bernoulli_word(mut prng SimPrng, p f64, valid_mask u64) u64 {
	if p <= 0.0 || valid_mask == 0 {
		return u64(0)
	}
	if p >= 1.0 {
		return valid_mask
	}
	if p < 0.18 {
		inv_log := 1.0 / math.log(1.0 - p)
		mut mask := u64(0)
		mut bit := -1
		for {
			// u in (0, 1]
			u := (f64(prng.next_u64() >> 11) + 1.0) * (1.0 / 9007199254740992.0)
			gap := int(math.floor(math.log(u) * inv_log))
			bit += 1 + gap
			if bit >= 64 {
				break
			}
			mask |= u64(1) << u64(bit)
		}
		return mask & valid_mask
	}
	thresh := u64(p * 9007199254740992.0)
	mut mask := u64(0)
	for b in 0 .. 64 {
		bmask := u64(1) << u64(b)
		if (valid_mask & bmask) != 0 && (prng.next_u64() >> 11) < thresh {
			mask |= bmask
		}
	}
	return mask
}

fn sample_depolarize1_words(mut prng SimPrng, p f64, valid_mask u64) (u64, u64) {
	if p <= 0.0 || valid_mask == 0 {
		return u64(0), u64(0)
	}
	mut x_mask := u64(0)
	mut z_mask := u64(0)
	if p < 0.18 {
		inv_log := 1.0 / math.log(1.0 - p)
		mut bit := -1
		for {
			u := (f64(prng.next_u64() >> 11) + 1.0) * (1.0 / 9007199254740992.0)
			gap := int(math.floor(math.log(u) * inv_log))
			bit += 1 + gap
			if bit >= 64 {
				break
			}
			bmask := u64(1) << u64(bit)
			if (valid_mask & bmask) == 0 {
				continue
			}
			choice := prng.next_u64() % u64(3)
			if choice == 0 {
				x_mask |= bmask
			} else if choice == 1 {
				z_mask |= bmask
			} else {
				x_mask |= bmask
				z_mask |= bmask
			}
		}
		return x_mask, z_mask
	}
	p_third := p / 3.0
	t1 := u64(p_third * 9007199254740992.0)
	t2 := u64(2.0 * p_third * 9007199254740992.0)
	t3 := u64(p * 9007199254740992.0)
	for b in 0 .. 64 {
		bmask := u64(1) << u64(b)
		if (valid_mask & bmask) == 0 {
			continue
		}
		r := prng.next_u64() >> 11
		if r < t1 {
			x_mask |= bmask
		} else if r < t2 {
			z_mask |= bmask
		} else if r < t3 {
			x_mask |= bmask
			z_mask |= bmask
		}
	}
	return x_mask, z_mask
}

fn sample_depolarize2_words(mut prng SimPrng, p f64, valid_mask u64) (u64, u64, u64, u64) {
	if p <= 0.0 || valid_mask == 0 {
		return u64(0), u64(0), u64(0), u64(0)
	}
	mut x0 := u64(0)
	mut z0 := u64(0)
	mut x1 := u64(0)
	mut z1 := u64(0)
	if p < 0.18 {
		inv_log := 1.0 / math.log(1.0 - p)
		mut bit := -1
		for {
			u := (f64(prng.next_u64() >> 11) + 1.0) * (1.0 / 9007199254740992.0)
			gap := int(math.floor(math.log(u) * inv_log))
			bit += 1 + gap
			if bit >= 64 {
				break
			}
			bmask := u64(1) << u64(bit)
			if (valid_mask & bmask) == 0 {
				continue
			}
			code := u64(1) + (prng.next_u64() % u64(15))
			if (code & u64(1)) != 0 {
				x0 |= bmask
			}
			if (code & u64(2)) != 0 {
				z0 |= bmask
			}
			if (code & u64(4)) != 0 {
				x1 |= bmask
			}
			if (code & u64(8)) != 0 {
				z1 |= bmask
			}
		}
		return x0, z0, x1, z1
	}
	thresh := u64(p * 9007199254740992.0)
	for b in 0 .. 64 {
		bmask := u64(1) << u64(b)
		if (valid_mask & bmask) == 0 {
			continue
		}
		if (prng.next_u64() >> 11) < thresh {
			code := u64(1) + (prng.next_u64() % u64(15))
			if (code & u64(1)) != 0 {
				x0 |= bmask
			}
			if (code & u64(2)) != 0 {
				z0 |= bmask
			}
			if (code & u64(4)) != 0 {
				x1 |= bmask
			}
			if (code & u64(8)) != 0 {
				z1 |= bmask
			}
		}
	}
	return x0, z0, x1, z1
}

// sample_detectors executes `shots` independent noisy Pauli-frame trajectories 64 shots at a time
// and returns bit-packed measurement, detector, and logical observable outcomes.
@[direct_array_access]
pub fn (c NoisyCliffordCircuit) sample_detectors(shots int, cfg SimulationConfig) !PauliFrameResult {
	if shots <= 0 {
		return error('vql.sim: shots must be positive, got ${shots}')
	}
	words := (shots + 63) / 64
	n := c.num_qubits
	num_m := c.num_measurements
	num_d := c.detectors.len
	num_o := c.observables.len

	mut meas_bits := []u64{len: num_m * words, init: u64(0)}
	mut det_bits := []u64{len: num_d * words, init: u64(0)}
	mut obs_bits := []u64{len: num_o * words, init: u64(0)}

	mut prng := new_sim_prng(cfg)!
	mut fx := []u64{len: n, init: u64(0)}
	mut fz := []u64{len: n, init: u64(0)}
	mut batch_meas := []u64{len: num_m, init: u64(0)}

	for w in 0 .. words {
		rem := shots - w * 64
		valid_mask := if rem >= 64 { ~u64(0) } else { (u64(1) << u64(rem)) - u64(1) }
		for q in 0 .. n {
			fx[q] = u64(0)
			fz[q] = u64(0)
		}
		for op in c.ops {
			match op.kind {
				.gate {
					match op.gate.kind {
						.id, .x, .y, .z {}
						.h {
							q := op.qubits[0]
							tmp := fx[q]
							fx[q] = fz[q]
							fz[q] = tmp
						}
						.s, .sdg {
							q := op.qubits[0]
							fz[q] ^= fx[q]
						}
						.cx {
							a := op.qubits[0]
							b := op.qubits[1]
							fx[b] ^= fx[a]
							fz[a] ^= fz[b]
						}
						.cz {
							a := op.qubits[0]
							b := op.qubits[1]
							fz[a] ^= fx[b]
							fz[b] ^= fx[a]
						}
						.cy {
							a := op.qubits[0]
							b := op.qubits[1]
							fz[a] ^= fz[b] ^ fx[b]
							fx[b] ^= fx[a]
							fz[b] ^= fx[a]
						}
						.swap {
							a := op.qubits[0]
							b := op.qubits[1]
							tx := fx[a]
							fx[a] = fx[b]
							fx[b] = tx
							tz := fz[a]
							fz[a] = fz[b]
							fz[b] = tz
						}
						else {
							return error('vql.sim: unsupported gate "${op.gate.name()}" in PauliFrame')
						}
					}
				}
				.x_error {
					fx[op.qubits[0]] ^= sample_bernoulli_word(mut prng, op.prob, valid_mask)
				}
				.y_error {
					m := sample_bernoulli_word(mut prng, op.prob, valid_mask)
					fx[op.qubits[0]] ^= m
					fz[op.qubits[0]] ^= m
				}
				.z_error {
					fz[op.qubits[0]] ^= sample_bernoulli_word(mut prng, op.prob, valid_mask)
				}
				.depolarize1 {
					mx, mz := sample_depolarize1_words(mut prng, op.prob, valid_mask)
					q := op.qubits[0]
					fx[q] ^= mx
					fz[q] ^= mz
				}
				.depolarize2 {
					mx0, mz0, mx1, mz1 := sample_depolarize2_words(mut prng, op.prob,
						valid_mask)
					q0 := op.qubits[0]
					q1 := op.qubits[1]
					fx[q0] ^= mx0
					fz[q0] ^= mz0
					fx[q1] ^= mx1
					fz[q1] ^= mz1
				}
				.measure {
					q := op.qubits[0]
					flip := sample_bernoulli_word(mut prng, op.prob, valid_mask)
					m_word := (fx[q] ^ flip) & valid_mask
					batch_meas[op.meas_id] = m_word
					meas_bits[op.meas_id * words + w] = m_word
				}
				.reset {
					q := op.qubits[0]
					fx[q] = u64(0)
					fz[q] = u64(0)
				}
			}
		}

		for d_idx, d_list in c.detectors {
			mut acc := u64(0)
			for m_id in d_list {
				acc ^= batch_meas[m_id]
			}
			det_bits[d_idx * words + w] = acc & valid_mask
		}
		for o_idx, o_list in c.observables {
			mut acc := u64(0)
			for m_id in o_list {
				acc ^= batch_meas[m_id]
			}
			obs_bits[o_idx * words + w] = acc & valid_mask
		}
	}

	return PauliFrameResult{
		shots:            shots
		words:            words
		num_measurements: num_m
		num_detectors:    num_d
		num_observables:  num_o
		meas_bits:        meas_bits
		detector_bits:    det_bits
		observable_bits:  obs_bits
	}
}

// measurement returns the measurement bit (`0` or `1`) at `shot` and measurement index `meas_idx`.
pub fn (r PauliFrameResult) measurement(shot int, meas_idx int) !u8 {
	if shot < 0 || shot >= r.shots {
		return error('vql.sim: shot ${shot} out of range [0, ${r.shots - 1}]')
	}
	if meas_idx < 0 || meas_idx >= r.num_measurements {
		return error('vql.sim: meas_idx ${meas_idx} out of range [0, ${r.num_measurements - 1}]')
	}
	w := shot >> 6
	bit := u64(shot & 63)
	return u8((r.meas_bits[meas_idx * r.words + w] >> bit) & u64(1))
}

// detector returns the detector bit (`0` or `1`) at `shot` and detector index `det_idx`.
pub fn (r PauliFrameResult) detector(shot int, det_idx int) !u8 {
	if shot < 0 || shot >= r.shots {
		return error('vql.sim: shot ${shot} out of range [0, ${r.shots - 1}]')
	}
	if det_idx < 0 || det_idx >= r.num_detectors {
		return error('vql.sim: det_idx ${det_idx} out of range [0, ${r.num_detectors - 1}]')
	}
	w := shot >> 6
	bit := u64(shot & 63)
	return u8((r.detector_bits[det_idx * r.words + w] >> bit) & u64(1))
}

// observable returns the logical observable bit (`0` or `1`) at `shot` and observable index `obs_idx`.
pub fn (r PauliFrameResult) observable(shot int, obs_idx int) !u8 {
	if shot < 0 || shot >= r.shots {
		return error('vql.sim: shot ${shot} out of range [0, ${r.shots - 1}]')
	}
	if obs_idx < 0 || obs_idx >= r.num_observables {
		return error('vql.sim: obs_idx ${obs_idx} out of range [0, ${r.num_observables - 1}]')
	}
	w := shot >> 6
	bit := u64(shot & 63)
	return u8((r.observable_bits[obs_idx * r.words + w] >> bit) & u64(1))
}

// detector_syndrome extracts the full `num_detectors`-length binary syndrome vector (`0`/`1`) for `shot`.
pub fn (r PauliFrameResult) detector_syndrome(shot int) ![]u8 {
	if shot < 0 || shot >= r.shots {
		return error('vql.sim: shot ${shot} out of range [0, ${r.shots - 1}]')
	}
	w := shot >> 6
	bit := u64(shot & 63)
	mut syn := []u8{len: r.num_detectors}
	for d in 0 .. r.num_detectors {
		syn[d] = u8((r.detector_bits[d * r.words + w] >> bit) & u64(1))
	}
	return syn
}
