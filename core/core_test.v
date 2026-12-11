module core

import math
import math.complex

fn approx_eq(a f64, b f64, tol f64) bool {
	return math.abs(a - b) <= tol
}

fn check_unitary(g Gate) ! {
	m := g.matrix()!
	dim := 1 << g.arity()
	assert m.len == dim * dim
	for r in 0 .. dim {
		for c in 0 .. dim {
			mut sum_re := 0.0
			mut sum_im := 0.0
			for k in 0 .. dim {
				a := m[k * dim + r].conjugate()
				b := m[k * dim + c]
				prod := a * b
				sum_re += prod.re
				sum_im += prod.im
			}
			expected := if r == c { 1.0 } else { 0.0 }
			assert approx_eq(sum_re, expected, 1e-12)
			assert approx_eq(sum_im, 0.0, 1e-12)
		}
	}
}

fn test_canonical_little_endian_ordering() {
	assert bit_mask(0) or { panic(err) } == u64(1)
	assert bit_mask(3) or { panic(err) } == u64(8)
	assert get_qubit_bit(0b0101, 0) == 1
	assert get_qubit_bit(0b0101, 1) == 0
	assert get_qubit_bit(0b0101, 2) == 1
	assert set_qubit_bit(0, 2, 1) == 4
	assert set_qubit_bit(0b111, 1, 0) == 0b101
	assert basis_label_le(0b01, 2) == '01'
	assert basis_label_le(0b10, 2) == '10'
}

fn test_gate_unitarity_and_controlled_little_endian_layout() {
	gates := [
		gate_i(0) or { panic(err) },
		gate_x(0) or { panic(err) },
		gate_y(0) or { panic(err) },
		gate_z(0) or { panic(err) },
		gate_h(0) or { panic(err) },
		gate_s(0) or { panic(err) },
		gate_sdg(0) or { panic(err) },
		gate_t(0) or { panic(err) },
		gate_tdg(0) or { panic(err) },
		gate_rx(0, 0.7) or { panic(err) },
		gate_ry(0, -1.2) or { panic(err) },
		gate_rz(0, 2.1) or { panic(err) },
		gate_phase(0, 0.9) or { panic(err) },
		gate_cx(0, 1) or { panic(err) },
		gate_cy(0, 1) or { panic(err) },
		gate_cz(0, 1) or { panic(err) },
		gate_swap(0, 1) or { panic(err) },
		gate_ccx(0, 1, 2) or { panic(err) },
		gate_crx(0, 1, 0.5) or { panic(err) },
		gate_cry(0, 1, 1.1) or { panic(err) },
		gate_crz(0, 1, -0.4) or { panic(err) },
	]
	for g in gates {
		check_unitary(g) or { panic(err) }
	}

	// CX(ctrl=0, tgt=1): local index 1 (ctrl=1, tgt=0) -> local index 3 (ctrl=1, tgt=1)
	cx_m := (gate_cx(0, 1) or { panic(err) }).matrix() or { panic(err) }
	assert approx_eq(cx_m[3 * 4 + 1].re, 1.0, 1e-12)
	assert approx_eq(cx_m[1 * 4 + 3].re, 1.0, 1e-12)
	assert approx_eq(cx_m[2 * 4 + 2].re, 1.0, 1e-12)
}

fn test_circuit_builder_depth_compose_inverse() {
	mut c := new_circuit(3, 3) or { panic(err) }
	c.h(0) or { panic(err) }
	c.cx(0, 1) or { panic(err) }
	c.rz(2, math.pi / 4.0) or { panic(err) }
	c.ccx(0, 1, 2) or { panic(err) }
	assert c.gate_count() == 4
	assert c.depth() == 3

	inv := c.inverse() or { panic(err) }
	assert inv.gate_count() == 4
	assert inv.ops[0].gate.kind == .ccx
	assert inv.ops[1].gate.kind == .rz
	assert approx_eq(inv.ops[1].gate.params[0], -math.pi / 4.0, 1e-12)

	composed := c.compose(inv) or { panic(err) }
	assert composed.gate_count() == 8
}

fn test_qasm2_and_qasm3_roundtrip() {
	mut c := new_circuit(3, 3) or { panic(err) }
	c.h(0) or { panic(err) }
	c.cx(0, 1) or { panic(err) }
	c.rz(2, math.pi / 2.0) or { panic(err) }
	c.phase(1, 0.25) or { panic(err) }
	c.ccx(0, 1, 2) or { panic(err) }
	c.measure_all() or { panic(err) }

	q2 := c.to_qasm(.qasm2)
	assert q2.contains('OPENQASM 2.0;')
	assert q2.contains('measure q[0] -> c[0];')
	p2 := from_qasm(q2) or { panic(err) }
	assert p2.num_qubits == 3
	assert p2.num_clbits == 3
	assert p2.ops.len == c.ops.len

	q3 := c.to_qasm(.qasm3)
	assert q3.contains('OPENQASM 3.0;')
	assert q3.contains('c[0] = measure q[0];')
	p3 := from_qasm(q3) or { panic(err) }
	assert p3.num_qubits == 3
	assert p3.ops.len == c.ops.len
}

fn test_qasm_bounds_and_arity_validation() {
	// Out-of-bounds qubit register indexing must not alias into next register
	bad_q := 'OPENQASM 2.0;\nqreg a[2];\nqreg b[2];\nx a[2];'
	if _ := from_qasm(bad_q) {
		assert false
	}

	// Out-of-bounds classical register indexing must not alias into next register
	bad_c := 'OPENQASM 2.0;\nqreg q[2];\ncreg c[2];\ncreg d[2];\nmeasure q[0] -> c[2];'
	if _ := from_qasm(bad_c) {
		assert false
	}

	// 1-qubit QASM gates must reject extra qubit arguments
	bad_arity1 := 'OPENQASM 2.0;\nqreg q[2];\nh q[0], q[1];'
	if _ := from_qasm(bad_arity1) {
		assert false
	}
	bad_arity2 := 'OPENQASM 3.0;\nqubit[2] q;\nrx(0.5) q[0], q[1];'
	if _ := from_qasm(bad_arity2) {
		assert false
	}
}

fn circuit_2q_matrix(c Circuit) ![]complex.Complex {
	assert c.num_qubits == 2
	mut full := [
		complex.complex(1.0, 0.0),
		complex.complex(0.0, 0.0),
		complex.complex(0.0, 0.0),
		complex.complex(0.0, 0.0),
		complex.complex(0.0, 0.0),
		complex.complex(1.0, 0.0),
		complex.complex(0.0, 0.0),
		complex.complex(0.0, 0.0),
		complex.complex(0.0, 0.0),
		complex.complex(0.0, 0.0),
		complex.complex(1.0, 0.0),
		complex.complex(0.0, 0.0),
		complex.complex(0.0, 0.0),
		complex.complex(0.0, 0.0),
		complex.complex(0.0, 0.0),
		complex.complex(1.0, 0.0),
	]
	for op in c.ops {
		if op.kind != .gate {
			continue
		}
		gm := op.gate.matrix()!
		mut op4 := []complex.Complex{len: 16, init: complex.complex(0.0, 0.0)}
		if op.gate.arity() == 1 {
			q := op.gate.targets[0]
			for r in 0 .. 4 {
				for col in 0 .. 4 {
					rq := (r >> q) & 1
					cq := (col >> q) & 1
					ro := (r >> (1 - q)) & 1
					co := (col >> (1 - q)) & 1
					if ro == co {
						op4[r * 4 + col] = gm[rq * 2 + cq]
					}
				}
			}
		} else {
			t0 := op.gate.targets[0]
			t1 := op.gate.targets[1]
			for r in 0 .. 4 {
				for col in 0 .. 4 {
					rl := ((r >> t0) & 1) | (((r >> t1) & 1) << 1)
					cl := ((col >> t0) & 1) | (((col >> t1) & 1) << 1)
					op4[r * 4 + col] = gm[rl * 4 + cl]
				}
			}
		}
		mut next := []complex.Complex{len: 16, init: complex.complex(0.0, 0.0)}
		for r in 0 .. 4 {
			for col in 0 .. 4 {
				mut acc := complex.complex(0.0, 0.0)
				for k in 0 .. 4 {
					acc = acc + op4[r * 4 + k] * full[k * 4 + col]
				}
				next[r * 4 + col] = acc
			}
		}
		full = next.clone()
	}
	return full
}

fn assert_same_unitary_up_to_phase(a []complex.Complex, b []complex.Complex, dim int, tol f64) {
	mut tr := complex.complex(0.0, 0.0)
	for r in 0 .. dim {
		for k in 0 .. dim {
			tr = tr + a[k * dim + r].conjugate() * b[k * dim + r]
		}
	}
	// Trace of A^\dagger B must have magnitude == dim
	assert approx_eq(tr.abs(), f64(dim), tol)
}

fn test_euler_zyz_and_kak_decomposition() {
	for g in [
		gate_h(0) or { panic(err) },
		gate_x(0) or { panic(err) },
		gate_y(0) or { panic(err) },
		gate_z(0) or { panic(err) },
		gate_s(0) or { panic(err) },
		gate_t(0) or { panic(err) },
		gate_rx(0, math.pi) or { panic(err) },
		gate_rx(0, 1.23) or { panic(err) },
		gate_ry(0, -0.77) or { panic(err) },
		gate_rz(0, 2.41) or { panic(err) },
	] {
		u := g.matrix() or { panic(err) }
		ez := euler_zyz_from_unitary(u) or { panic(err) }
		rec := ez.matrix()
		for i in 0 .. 4 {
			assert approx_eq(u[i].re, rec[i].re, 1e-11)
			assert approx_eq(u[i].im, rec[i].im, 1e-11)
		}
	}

	// KAK on CX, CZ, SWAP, CRX, and a general composed 2-qubit circuit
	mut gen := new_circuit(2, 0) or { panic(err) }
	gen.rx(0, 0.6) or { panic(err) }
	gen.ry(1, -1.1) or { panic(err) }
	gen.cx(0, 1) or { panic(err) }
	gen.rz(0, 0.9) or { panic(err) }
	gen.ry(1, 0.4) or { panic(err) }
	gen.cx(1, 0) or { panic(err) }
	gen.phase(0, 1.3) or { panic(err) }
	u_gen := circuit_2q_matrix(gen) or { panic(err) }

	for u in [
		(gate_cx(0, 1) or { panic(err) }).matrix() or { panic(err) },
		(gate_cz(0, 1) or { panic(err) }).matrix() or { panic(err) },
		(gate_swap(0, 1) or { panic(err) }).matrix() or { panic(err) },
		(gate_crx(0, 1, 0.85) or { panic(err) }).matrix() or { panic(err) },
		u_gen,
	] {
		kak := kak_decompose_su4(u) or { panic(err) }
		synth := kak_to_circuit(kak, 0, 1) or { panic(err) }
		u_rec := circuit_2q_matrix(synth) or { panic(err) }
		assert_same_unitary_up_to_phase(u, u_rec, 4, 1e-10)
	}
}

fn test_transpile_optimize_cancellation_rotation_merge_and_zyz_fusion() {
	// 1. Nested inverse cancellation across disjoint qubits
	mut c_inv := new_circuit(2, 0) or { panic(err) }
	c_inv.cx(0, 1) or { panic(err) }
	c_inv.h(0) or { panic(err) }
	c_inv.x(1) or { panic(err) }
	c_inv.h(0) or { panic(err) }
	c_inv.x(1) or { panic(err) }
	c_inv.cx(0, 1) or { panic(err) }
	c_inv.cz(0, 1) or { panic(err) }
	c_inv.cz(1, 0) or { panic(err) }
	c_inv.swap(0, 1) or { panic(err) }
	c_inv.swap(1, 0) or { panic(err) }
	opt_inv := transpile_optimize(c_inv) or { panic(err) }
	assert opt_inv.gate_count() == 0

	// 2. Rotation merging modulo 2*pi (and 4*pi for controlled rotations)
	mut c_rot := new_circuit(2, 0) or { panic(err) }
	c_rot.rx(0, 1.2) or { panic(err) }
	c_rot.rx(0, -1.2) or { panic(err) } // cancels to 0
	c_rot.rz(0, 0.8) or { panic(err) }
	c_rot.rz(0, 2.0 * math.pi - 0.8) or { panic(err) } // sums to 2*pi -> 0
	c_rot.phase(1, 0.5) or { panic(err) }
	c_rot.phase(1, 0.75) or { panic(err) } // merges to Phase(1.25)
	c_rot.crz(0, 1, math.pi) or { panic(err) }
	c_rot.crz(0, 1, math.pi) or { panic(err) } // CRZ(2*pi) = Z_0, must NOT vanish!
	opt_rot := transpile_optimize(c_rot) or { panic(err) }
	assert opt_rot.gate_count() == 2
	u_rot_orig := circuit_2q_matrix(c_rot) or { panic(err) }
	u_rot_opt := circuit_2q_matrix(opt_rot) or { panic(err) }
	assert_same_unitary_up_to_phase(u_rot_orig, u_rot_opt, 4, 1e-10)

	// 3. 1-qubit Euler ZYZ chain fusion + exposed outer CX cancellation
	mut c_zyz := new_circuit(2, 0) or { panic(err) }
	c_zyz.cx(0, 1) or { panic(err) }
	c_zyz.h(0) or { panic(err) }
	c_zyz.z(0) or { panic(err) }
	c_zyz.h(0) or { panic(err) }
	c_zyz.x(0) or { panic(err) } // H*Z*H*X = X*X = I
	c_zyz.cx(0, 1) or { panic(err) }
	// Non-trivial chain that reduces gate count via Euler ZYZ
	c_zyz.h(0) or { panic(err) }
	c_zyz.s(0) or { panic(err) }
	c_zyz.rx(0, 0.7) or { panic(err) }
	c_zyz.ry(0, -0.4) or { panic(err) }
	c_zyz.t(0) or { panic(err) }
	c_zyz.cx(0, 1) or { panic(err) }
	c_zyz.ry(1, 0.9) or { panic(err) }
	c_zyz.rz(1, 1.1) or { panic(err) }
	c_zyz.rx(1, -0.3) or { panic(err) }
	c_zyz.h(1) or { panic(err) }
	opt_zyz := transpile_optimize(c_zyz) or { panic(err) }
	assert opt_zyz.gate_count() < c_zyz.gate_count()
	assert opt_zyz.gate_count() <= 7
	u_zyz_orig := circuit_2q_matrix(c_zyz) or { panic(err) }
	u_zyz_opt := circuit_2q_matrix(opt_zyz) or { panic(err) }
	assert_same_unitary_up_to_phase(u_zyz_orig, u_zyz_opt, 4, 1e-10)

	// 4. Barrier prevents cancellation across it
	mut c_bar := new_circuit(1, 0) or { panic(err) }
	c_bar.h(0) or { panic(err) }
	c_bar.barrier([0]) or { panic(err) }
	c_bar.h(0) or { panic(err) }
	opt_bar := transpile_optimize(c_bar) or { panic(err) }
	assert opt_bar.gate_count() == 2
}
