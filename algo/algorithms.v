module algo

import math
import vql.core

// bell_pair builds a 2-qubit (or larger) circuit preparing the Bell state `(|00> + |11>) / sqrt(2)` on `(q0, q1)`.
pub fn bell_pair(q0 int, q1 int) !core.Circuit {
	if q0 < 0 || q1 < 0 || q0 == q1 {
		return error('vql.algo: bell_pair requires distinct non-negative qubits, got (${q0}, ${q1})')
	}
	num_qubits := if q0 > q1 { q0 + 1 } else { q1 + 1 }
	mut c := core.new_named_circuit('bell_pair', num_qubits, num_qubits)!
	c.h(q0)!
	c.cx(q0, q1)!
	return c
}

// ghz_state builds an `n`-qubit GHZ state preparation circuit `(|0...0> + |1...1>) / sqrt(2)`.
pub fn ghz_state(num_qubits int) !core.Circuit {
	if num_qubits <= 0 {
		return error('vql.algo: ghz_state requires num_qubits >= 1, got ${num_qubits}')
	}
	mut c := core.new_named_circuit('ghz_${num_qubits}', num_qubits, num_qubits)!
	c.h(0)!
	for q in 0 .. num_qubits - 1 {
		c.cx(q, q + 1)!
	}
	return c
}

fn append_controlled_phase(mut c core.Circuit, ctrl int, tgt int, theta f64) ! {
	// CP(ctrl, tgt, theta) = diag(1, 1, 1, e^{i*theta}) = Phase(ctrl, theta/2) ; CRZ(ctrl, tgt, theta)
	c.phase(ctrl, theta * 0.5)!
	c.crz(ctrl, tgt, theta)!
}

// qft builds the Quantum Fourier Transform circuit on `num_qubits` qubits in little-endian (`q_0` = LSB) ordering.
pub fn qft(num_qubits int, with_swaps bool) !core.Circuit {
	if num_qubits <= 0 {
		return error('vql.algo: qft requires num_qubits >= 1, got ${num_qubits}')
	}
	mut c := core.new_named_circuit('qft_${num_qubits}', num_qubits, 0)!
	for j := num_qubits - 1; j >= 0; j-- {
		c.h(j)!
		for k := j - 1; k >= 0; k-- {
			angle := math.pi / math.pow(2.0, f64(j - k))
			append_controlled_phase(mut c, k, j, angle)!
		}
	}
	if with_swaps {
		for i in 0 .. num_qubits / 2 {
			c.swap(i, num_qubits - 1 - i)!
		}
	}
	return c
}

// iqft builds the inverse Quantum Fourier Transform circuit on `num_qubits` qubits.
pub fn iqft(num_qubits int, with_swaps bool) !core.Circuit {
	fwd := qft(num_qubits, with_swaps)!
	mut inv := fwd.inverse()!
	inv.name = 'iqft_${num_qubits}'
	return inv
}

// deutsch_jozsa builds a Deutsch-Jozsa circuit over `num_qubits` input qubits (`0..num_qubits-1`) plus 1 ancilla qubit.
// When `balanced` is true, the oracle computes `f(x) = popcount(x & oracle_mask) mod 2` (must be non-zero `oracle_mask`).
pub fn deutsch_jozsa(num_qubits int, balanced bool, oracle_mask int) !core.Circuit {
	if num_qubits <= 0 {
		return error('vql.algo: deutsch_jozsa requires num_qubits >= 1, got ${num_qubits}')
	}
	if balanced && oracle_mask == 0 {
		return error('vql.algo: balanced Deutsch-Jozsa oracle requires non-zero oracle_mask')
	}
	ancilla := num_qubits
	mut c := core.new_named_circuit('deutsch_jozsa_${num_qubits}', num_qubits + 1, num_qubits)!
	// Prepare ancilla in |-> = H X |0>
	c.x(ancilla)!
	for q in 0 .. num_qubits + 1 {
		c.h(q)!
	}
	if balanced {
		for q in 0 .. num_qubits {
			if ((oracle_mask >> q) & 1) != 0 {
				c.cx(q, ancilla)!
			}
		}
	}
	for q in 0 .. num_qubits {
		c.h(q)!
		c.measure(q, q)!
	}
	return c
}

fn append_mcz(mut c core.Circuit, data_qubits int, ancilla_start int) ! {
	if data_qubits == 1 {
		c.z(0)!
		return
	}
	if data_qubits == 2 {
		c.cz(0, 1)!
		return
	}
	if data_qubits == 3 {
		c.h(2)!
		c.ccx(0, 1, 2)!
		c.h(2)!
		return
	}
	// Multi-controlled Z using clean ancilla ladder (uncomputed to |0>)
	// Number of ancillas = data_qubits - 2
	c.ccx(0, 1, ancilla_start)!
	mut cur_anc := ancilla_start
	for q in 2 .. data_qubits - 1 {
		next_anc := cur_anc + 1
		c.ccx(q, cur_anc, next_anc)!
		cur_anc = next_anc
	}
	c.cz(cur_anc, data_qubits - 1)!
	for q := data_qubits - 2; q >= 2; q-- {
		prev_anc := ancilla_start + (q - 2)
		c.ccx(q, prev_anc, prev_anc + 1)!
	}
	c.ccx(0, 1, ancilla_start)!
}

// grover_search builds a Grover search circuit for `marked_state` over `num_qubits` search qubits.
// If `iterations <= 0`, it uses the optimal `round((pi / 4) * sqrt(2^num_qubits))` iterations.
pub fn grover_search(num_qubits int, marked_state i64, iterations int) !core.Circuit {
	if num_qubits < 2 || num_qubits > 20 {
		return error('vql.algo: grover_search requires num_qubits in [2, 20], got ${num_qubits}')
	}
	dim := i64(1) << u64(num_qubits)
	if marked_state < 0 || marked_state >= dim {
		return error('vql.algo: marked_state ${marked_state} out of range [0, ${dim - 1}]')
	}
	num_anc := if num_qubits <= 3 { 0 } else { num_qubits - 2 }
	total_qubits := num_qubits + num_anc
	iters := if iterations > 0 {
		iterations
	} else {
		opt := int(math.round((math.pi / 4.0) * math.sqrt(f64(dim))))
		if opt < 1 { 1 } else { opt }
	}

	mut c := core.new_named_circuit('grover_${num_qubits}', total_qubits, num_qubits)!
	for q in 0 .. num_qubits {
		c.h(q)!
	}
	for _ in 0 .. iters {
		// Phase oracle: flip phase of |marked_state>
		for q in 0 .. num_qubits {
			if ((u64(marked_state) >> u64(q)) & u64(1)) == 0 {
				c.x(q)!
			}
		}
		append_mcz(mut c, num_qubits, num_qubits)!
		for q in 0 .. num_qubits {
			if ((u64(marked_state) >> u64(q)) & u64(1)) == 0 {
				c.x(q)!
			}
		}
		// Diffuser: H^{\otimes n} X^{\otimes n} MCZ X^{\otimes n} H^{\otimes n}
		for q in 0 .. num_qubits {
			c.h(q)!
			c.x(q)!
		}
		append_mcz(mut c, num_qubits, num_qubits)!
		for q in 0 .. num_qubits {
			c.x(q)!
			c.h(q)!
		}
	}
	return c
}

// vqe_hardware_efficient_ansatz builds a RealAmplitudes-style RY + linear-CX variational circuit.
// `params` must contain `num_qubits * (layers + 1)` rotation angles.
pub fn vqe_hardware_efficient_ansatz(num_qubits int, layers int, params []f64) !core.Circuit {
	if num_qubits <= 0 {
		return error('vql.algo: ansatz requires num_qubits >= 1, got ${num_qubits}')
	}
	if layers < 0 {
		return error('vql.algo: ansatz requires layers >= 0, got ${layers}')
	}
	expected := num_qubits * (layers + 1)
	if params.len != expected {
		return error('vql.algo: ansatz expected ${expected} parameters for ${num_qubits} qubits and ${layers} layers, got ${params.len}')
	}
	mut c := core.new_named_circuit('vqe_hea_${num_qubits}_${layers}', num_qubits, 0)!
	mut idx := 0
	for l in 0 .. layers + 1 {
		for q in 0 .. num_qubits {
			c.ry(q, params[idx])!
			idx++
		}
		if l < layers {
			for q in 0 .. num_qubits - 1 {
				c.cx(q, q + 1)!
			}
		}
	}
	return c
}
