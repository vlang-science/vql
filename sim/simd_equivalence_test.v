module sim

import math
import math.complex
import vql.core

fn simd_approx_eq(a f64, b f64, tol f64) bool {
	return math.abs(a - b) <= tol
}

// Pure scalar reference simulator for exact differential verification against
// SIMD (`simd.F64x2`/`simd.F64x4`) and `sync.parallel_for` state-vector kernels.
fn scalar_ref_apply_1q(mut amps []complex.Complex, q int, m [8]f64) {
	dim := amps.len
	step := 1 << q
	block := step << 1
	for base := 0; base < dim; base += block {
		for offset in 0 .. step {
			i0 := base + offset
			i1 := i0 + step
			a0 := amps[i0]
			a1 := amps[i1]
			amps[i0] = complex.complex((m[0] * a0.re - m[1] * a0.im) + (m[2] * a1.re - m[3] * a1.im),
				(m[0] * a0.im + m[1] * a0.re) + (m[2] * a1.im + m[3] * a1.re))
			amps[i1] = complex.complex((m[4] * a0.re - m[5] * a0.im) + (m[6] * a1.re - m[7] * a1.im),
				(m[4] * a0.im + m[5] * a0.re) + (m[6] * a1.im + m[7] * a1.re))
		}
	}
}

fn scalar_ref_apply_cx(mut amps []complex.Complex, ctrl int, tgt int) {
	ctrl_mask := 1 << ctrl
	tgt_mask := 1 << tgt
	for idx in 0 .. amps.len {
		if (idx & ctrl_mask) != 0 && (idx & tgt_mask) == 0 {
			j := idx | tgt_mask
			tmp := amps[idx]
			amps[idx] = amps[j]
			amps[j] = tmp
		}
	}
}

fn scalar_ref_apply_cz(mut amps []complex.Complex, q0 int, q1 int) {
	both := (1 << q0) | (1 << q1)
	for idx in 0 .. amps.len {
		if (idx & both) == both {
			amps[idx] = complex.complex(-amps[idx].re, -amps[idx].im)
		}
	}
}

fn scalar_ref_simulate(circ core.Circuit) ![]complex.Complex {
	dim := 1 << circ.num_qubits
	mut amps := []complex.Complex{len: dim, init: complex.complex(0.0, 0.0)}
	amps[0] = complex.complex(1.0, 0.0)
	for op in circ.ops {
		if op.kind != .gate {
			continue
		}
		g := op.gate
		if g.targets.len == 1 {
			m := gate_to_stack_1q(g)!
			scalar_ref_apply_1q(mut amps, g.targets[0], m)
		} else if g.kind == .cx {
			scalar_ref_apply_cx(mut amps, g.targets[0], g.targets[1])
		} else if g.kind == .cz {
			scalar_ref_apply_cz(mut amps, g.targets[0], g.targets[1])
		}
	}
	return amps
}

fn test_simd_statevector_exact_equivalence_across_qubit_sizes() {
	// Exercise step==1 (q=0), step==2 (q=1), and step>=4 (q>=2) across qubit counts 1..10.
	for n in [1, 2, 3, 4, 5, 6, 8, 10] {
		mut circ := core.new_circuit(n, 0) or { panic(err) }
		// Layer 1: individual unfused 1q gates (H, Rx, Ry, Rz, Phase, Z, S, T, X, Y)
		for q in 0 .. n {
			circ.h(q) or { panic(err) }
		}
		if n >= 2 {
			for q in 0 .. n - 1 {
				circ.cx(q, q + 1) or { panic(err) }
			}
		}
		// Layer 2: direct rotation & phase gates on every qubit
		for q in 0 .. n {
			theta := 0.31 * f64(q + 1)
			circ.rx(q, theta) or { panic(err) }
			if n >= 2 {
				circ.cz(q, (q + 1) % n) or { panic(err) }
			}
			circ.ry(q, theta * 0.7) or { panic(err) }
			if n >= 2 {
				circ.cx((q + 1) % n, q) or { panic(err) }
			}
			circ.rz(q, -theta * 0.5) or { panic(err) }
			circ.phase(q, theta * 0.9) or { panic(err) }
			// Fused multi-gate sequence on same qubit -> exercises apply_1q_matrix SIMD path
			circ.h(q) or { panic(err) }
			circ.t(q) or { panic(err) }
			circ.ry(q, 0.43 * f64(q + 1)) or { panic(err) }
			circ.rz(q, -0.27 * f64(q + 1)) or { panic(err) }
			circ.z(q) or { panic(err) }
		}

		sv := simulate_statevector(circ, SimulationConfig{
			use_seed: true
			seed:     u64(100 + n)
		}) or { panic(err) }
		ref := scalar_ref_simulate(circ) or { panic(err) }

		assert sv.amplitudes.len == ref.len
		assert simd_approx_eq(sv.norm(), 1.0, 1e-12)

		probs := sv.probabilities()
		for idx in 0 .. ref.len {
			assert simd_approx_eq(sv.amplitudes[idx].re, ref[idx].re, 1e-12)
			assert simd_approx_eq(sv.amplitudes[idx].im, ref[idx].im, 1e-12)
			ref_p := ref[idx].re * ref[idx].re + ref[idx].im * ref[idx].im
			assert simd_approx_eq(probs[idx], ref_p, 1e-12)
		}
	}
}

fn test_simd_parallel_statevector_14q_exact_equivalence() {
	// 14 qubits -> 16384 amplitudes (>= parallel_sv_threshold), exercising sync.parallel_for + SIMD.
	n := 14
	mut circ := core.new_circuit(n, 0) or { panic(err) }
	// Apply H, Rx, Ry, Rz, Phase, and fused chains across qubits 0..13 (low & high steps).
	for q in 0 .. n {
		circ.h(q) or { panic(err) }
	}
	circ.cx(0, 13) or { panic(err) }
	circ.rx(2, 0.45) or { panic(err) }
	circ.ry(5, 0.85) or { panic(err) }
	circ.rz(7, -0.65) or { panic(err) }
	circ.phase(3, 1.15) or { panic(err) }
	// Fused 1q matrix on qubit 4 (step=16, num_blocks=512 >= 4 -> parallel SIMD apply_1q_matrix)
	circ.h(4) or { panic(err) }
	circ.ry(4, 0.6) or { panic(err) }
	circ.rz(4, -0.3) or { panic(err) }

	sv := simulate_statevector(circ, SimulationConfig{
		use_seed: true
		seed:     1414
	}) or { panic(err) }
	ref := scalar_ref_simulate(circ) or { panic(err) }

	assert simd_approx_eq(sv.norm(), 1.0, 1e-12)
	for idx in 0 .. ref.len {
		assert simd_approx_eq(sv.amplitudes[idx].re, ref[idx].re, 1e-12)
		assert simd_approx_eq(sv.amplitudes[idx].im, ref[idx].im, 1e-12)
	}
}

fn test_fused_1q_cx_and_l1_cache_blocking_exact_equivalence() {
	// Exercise all fusion cases (both pending, tgt-only, ctrl-only, standalone CX),
	// adjacent & non-adjacent qubits, reversed CX(ctrl > tgt), and L1 cache blocking (n > 10).
	for n in [4, 8, 12] {
		mut circ := core.new_circuit(n, 0) or { panic(err) }
		for l in 0 .. 3 {
			for q in 0 .. n {
				angle := 0.37 * f64(q + 1) + 0.19 * f64(l + 1)
				circ.ry(q, angle) or { panic(err) }
				circ.rz(q, angle * 0.5) or { panic(err) }
			}
			// Forward linear CX chain (triggers 1q+1q+CX on (0,1) and tgt+CX on (q,q+1))
			for q in 0 .. n - 1 {
				circ.cx(q, q + 1) or { panic(err) }
			}
			// ctrl-only pending + non-adjacent reversed CX
			circ.rx(n - 1, 0.41 * f64(l + 1)) or { panic(err) }
			circ.cx(n - 1, 0) or { panic(err) }
			// Standalone CX (neither pending)
			circ.cx(1, 2) or { panic(err) }
			// Both pending on non-adjacent qubits
			circ.h(0) or { panic(err) }
			circ.t(n - 1) or { panic(err) }
			circ.cx(0, n - 1) or { panic(err) }
		}

		sv := simulate_statevector(circ, SimulationConfig{
			use_seed: true
			seed:     u64(900 + n)
		}) or { panic(err) }
		ref := scalar_ref_simulate(circ) or { panic(err) }

		assert sv.amplitudes.len == ref.len
		assert simd_approx_eq(sv.norm(), 1.0, 1e-12)
		for idx in 0 .. ref.len {
			assert simd_approx_eq(sv.amplitudes[idx].re, ref[idx].re, 1e-12)
			assert simd_approx_eq(sv.amplitudes[idx].im, ref[idx].im, 1e-12)
		}
	}
}
