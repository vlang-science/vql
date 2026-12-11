module core

import math
import math.complex

fn wrap_angle_pm_pi(theta f64) f64 {
	two_pi := 2.0 * math.pi
	mut a := math.fmod(theta, two_pi)
	if a <= -math.pi {
		a += two_pi
	} else if a > math.pi {
		a -= two_pi
	}
	return a
}

fn wrap_angle_pm_2pi(theta f64) f64 {
	four_pi := 4.0 * math.pi
	mut a := math.fmod(theta, four_pi)
	if a <= -2.0 * math.pi {
		a += four_pi
	} else if a > 2.0 * math.pi {
		a -= four_pi
	}
	return a
}

fn same_targets(a []int, b []int) bool {
	if a.len != b.len {
		return false
	}
	for i in 0 .. a.len {
		if a[i] != b[i] {
			return false
		}
	}
	return true
}

fn same_unordered_pair(a []int, b []int) bool {
	if a.len != 2 || b.len != 2 {
		return false
	}
	return (a[0] == b[0] && a[1] == b[1]) || (a[0] == b[1] && a[1] == b[0])
}

fn same_ccx_controls(a []int, b []int) bool {
	if a.len != 3 || b.len != 3 {
		return false
	}
	if a[2] != b[2] {
		return false
	}
	return (a[0] == b[0] && a[1] == b[1]) || (a[0] == b[1] && a[1] == b[0])
}

fn are_inverse_gates(a Gate, b Gate) bool {
	match a.kind {
		.x, .y, .z, .h {
			return b.kind == a.kind && same_targets(a.targets, b.targets)
		}
		.s {
			return b.kind == .sdg && same_targets(a.targets, b.targets)
		}
		.sdg {
			return b.kind == .s && same_targets(a.targets, b.targets)
		}
		.t {
			return b.kind == .tdg && same_targets(a.targets, b.targets)
		}
		.tdg {
			return b.kind == .t && same_targets(a.targets, b.targets)
		}
		.cx, .cy {
			return b.kind == a.kind && same_targets(a.targets, b.targets)
		}
		.cz, .swap {
			return b.kind == a.kind && same_unordered_pair(a.targets, b.targets)
		}
		.ccx {
			return b.kind == .ccx && same_ccx_controls(a.targets, b.targets)
		}
		.rx, .ry, .rz, .phase {
			if b.kind != a.kind || !same_targets(a.targets, b.targets) || a.params.len != 1
				|| b.params.len != 1 {
				return false
			}
			sum := wrap_angle_pm_pi(a.params[0] + b.params[0])
			return math.abs(sum) < 1e-12
		}
		.crx, .cry, .crz {
			if b.kind != a.kind || !same_targets(a.targets, b.targets) || a.params.len != 1
				|| b.params.len != 1 {
				return false
			}
			sum := wrap_angle_pm_2pi(a.params[0] + b.params[0])
			return math.abs(sum) < 1e-12
		}
		else {
			return false
		}
	}
}

fn try_merge_rotation(a Gate, b Gate) ?Gate {
	if a.kind != b.kind || !same_targets(a.targets, b.targets) || a.params.len != 1
		|| b.params.len != 1 {
		return none
	}
	match a.kind {
		.rx, .ry, .rz, .phase {
			ang := wrap_angle_pm_pi(a.params[0] + b.params[0])
			if math.abs(ang) < 1e-12 {
				return Gate{
					kind:    .id
					targets: [a.targets[0]]
				}
			}
			return Gate{
				kind:    a.kind
				targets: a.targets.clone()
				params:  [ang]
			}
		}
		.crx, .cry, .crz {
			ang := wrap_angle_pm_2pi(a.params[0] + b.params[0])
			if math.abs(ang) < 1e-12 {
				return Gate{
					kind:    .id
					targets: [a.targets[0]]
				}
			}
			return Gate{
				kind:    a.kind
				targets: a.targets.clone()
				params:  [ang]
			}
		}
		else {
			return none
		}
	}
}

fn find_prev_common_gate(ops []Instruction, alive []bool, last_op []int, qubits []int) int {
	if qubits.len == 0 {
		return -1
	}
	prev := last_op[qubits[0]]
	if prev < 0 || !alive[prev] || ops[prev].kind != .gate {
		return -1
	}
	for k in 1 .. qubits.len {
		if last_op[qubits[k]] != prev {
			return -1
		}
	}
	return prev
}

fn cancel_and_merge_pass(ops []Instruction, num_qubits int) ([]Instruction, bool) {
	mut cur := ops.clone()
	mut any_changed := false
	for {
		mut pass_changed := false
		mut alive := []bool{len: cur.len, init: true}
		mut last_op := []int{len: num_qubits, init: -1}

		for i in 0 .. cur.len {
			op := cur[i]
			if op.kind != .gate {
				for q in op.qubits {
					if q >= 0 && q < num_qubits {
						last_op[q] = i
					}
				}
				continue
			}
			g := op.gate
			if g.kind == .id {
				alive[i] = false
				pass_changed = true
				continue
			}
			// Drop single-qubit rotations congruent to 0 mod 2*pi (or 4*pi for controlled rotations)
			if g.kind in [.rx, .ry, .rz, .phase] && g.params.len == 1
				&& math.abs(wrap_angle_pm_pi(g.params[0])) < 1e-12 {
				alive[i] = false
				pass_changed = true
				continue
			}
			if g.kind in [.crx, .cry, .crz] && g.params.len == 1
				&& math.abs(wrap_angle_pm_2pi(g.params[0])) < 1e-12 {
				alive[i] = false
				pass_changed = true
				continue
			}

			prev := find_prev_common_gate(cur, alive, last_op, g.targets)
			if prev >= 0 {
				pg := cur[prev].gate
				if are_inverse_gates(pg, g) {
					alive[prev] = false
					alive[i] = false
					pass_changed = true
					for q in g.targets {
						last_op[q] = -1
					}
					continue
				}
				if merged := try_merge_rotation(pg, g) {
					if merged.kind == .id {
						alive[prev] = false
						alive[i] = false
						for q in g.targets {
							last_op[q] = -1
						}
					} else {
						cur[prev] = Instruction{
							kind:   .gate
							gate:   merged
							qubits: merged.targets.clone()
						}
						alive[i] = false
					}
					pass_changed = true
					continue
				}
			}

			for q in g.targets {
				last_op[q] = i
			}
		}

		if !pass_changed {
			break
		}
		any_changed = true
		mut next_ops := []Instruction{cap: cur.len}
		for i, op in cur {
			if alive[i] {
				next_ops << op
			}
		}
		cur = next_ops.clone()
	}
	return cur, any_changed
}

fn fuse_1q_run_zyz(run []Gate, q int) ![]Gate {
	mut acc := [
		complex.complex(1.0, 0.0),
		complex.complex(0.0, 0.0),
		complex.complex(0.0, 0.0),
		complex.complex(1.0, 0.0),
	]
	for g in run {
		m := g.matrix()!
		acc = mat_mul_c(m, acc, 2)
	}
	ez := euler_zyz_from_unitary(acc)!
	lam := wrap_angle_pm_pi(ez.lam)
	theta := wrap_angle_pm_pi(ez.theta)
	phi := wrap_angle_pm_pi(ez.phi)
	mut out := []Gate{cap: 3}
	if math.abs(lam) > 1e-12 {
		out << gate_rz(q, lam)!
	}
	if math.abs(theta) > 1e-12 {
		out << gate_ry(q, theta)!
	}
	if math.abs(phi) > 1e-12 {
		out << gate_rz(q, phi)!
	}
	// If phi and lam collapsed into pure RZ (theta ~ 0), combine them
	if out.len == 2 && out[0].kind == .rz && out[1].kind == .rz {
		comb := wrap_angle_pm_pi(out[0].params[0] + out[1].params[0])
		out.clear()
		if math.abs(comb) > 1e-12 {
			out << gate_rz(q, comb)!
		}
	}
	return out
}

fn flush_1q_chain(q int, mut chains [][]int, mut ops []Instruction, mut alive []bool, mut replacements map[int][]Instruction) !bool {
	indices := chains[q]
	if indices.len < 2 {
		chains[q].clear()
		return false
	}
	mut run := []Gate{cap: indices.len}
	for idx in indices {
		run << ops[idx].gate
	}
	fused := fuse_1q_run_zyz(run, q)!
	chains[q].clear()
	if fused.len >= run.len {
		return false
	}
	// Replace the run at the first instruction index and mark remaining dead
	first_idx := indices[0]
	for k := 1; k < indices.len; k++ {
		alive[indices[k]] = false
	}
	if fused.len == 0 {
		alive[first_idx] = false
	} else {
		mut rep := []Instruction{cap: fused.len}
		for fg in fused {
			rep << Instruction{
				kind:   .gate
				gate:   fg
				qubits: fg.targets.clone()
			}
		}
		replacements[first_idx] = rep
	}
	return true
}

fn fuse_1q_euler_pass(ops []Instruction, num_qubits int) !([]Instruction, bool) {
	mut cur := ops.clone()
	mut chains := [][]int{len: num_qubits, init: []int{}}
	mut alive := []bool{len: cur.len, init: true}
	mut replacements := map[int][]Instruction{}
	mut changed := false

	for i in 0 .. cur.len {
		op := cur[i]
		if op.kind == .gate && op.gate.arity() == 1 {
			chains[op.gate.targets[0]] << i
		} else {
			for q in op.qubits {
				if q >= 0 && q < num_qubits {
					if flush_1q_chain(q, mut chains, mut cur, mut alive, mut replacements)! {
						changed = true
					}
				}
			}
		}
	}
	for q in 0 .. num_qubits {
		if flush_1q_chain(q, mut chains, mut cur, mut alive, mut replacements)! {
			changed = true
		}
	}
	if !changed {
		return cur, false
	}
	mut out := []Instruction{cap: cur.len}
	for i, op in cur {
		if !alive[i] {
			continue
		}
		if rep := replacements[i] {
			out << rep
		} else {
			out << op
		}
	}
	return out, true
}

// transpile_optimize simplifies `c` via iterative DAG-aware inverse gate cancellation,
// consecutive rotation merging, and single-qubit Euler ZYZ chain fusion (`core/decompose.v`).
pub fn transpile_optimize(c Circuit) !Circuit {
	mut cur_ops := c.ops.clone()
	for _ in 0 .. 16 {
		mut changed := false
		c1, ch1 := cancel_and_merge_pass(cur_ops, c.num_qubits)
		cur_ops = c1.clone()
		if ch1 {
			changed = true
		}
		c2, ch2 := fuse_1q_euler_pass(cur_ops, c.num_qubits)!
		cur_ops = c2.clone()
		if ch2 {
			changed = true
		}
		if !changed {
			break
		}
	}
	mut out := new_named_circuit(c.name, c.num_qubits, c.num_clbits)!
	out.qregs = c.qregs.clone()
	out.cregs = c.cregs.clone()
	out.ops = cur_ops
	return out
}
