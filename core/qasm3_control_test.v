module core

fn test_qasm3_for_loop_unroll_and_roundtrip() {
	src := '
OPENQASM 3.0;
include "stdgates.inc";
qubit[4] q;
bit[4] c;
h q[0];
for int i in [0:2] {
  cx q[i], q[i + 1];
}
c = measure q;
'
	prog := parse_qasm3_program(src, Qasm3Limits{}) or { panic(err) }
	circ := prog.unroll_static(Qasm3Limits{}) or { panic(err) }
	assert circ.num_qubits == 4
	assert circ.num_clbits == 4
	assert circ.gate_count() == 4
	assert circ.ops.len == 8 // h + 3 cx + 4 measure
	assert circ.ops[1].gate.targets == [0, 1]
	assert circ.ops[2].gate.targets == [1, 2]
	assert circ.ops[3].gate.targets == [2, 3]

	re_parsed := parse_qasm3_program(prog.to_qasm3(), Qasm3Limits{}) or { panic(err) }
	circ2 := re_parsed.unroll_static(Qasm3Limits{}) or { panic(err) }
	assert circ2.ops.len == circ.ops.len
}

fn test_qasm3_if_else_feedforward_teleportation_style() {
	src := '
OPENQASM 3.0;
qubit[3] q;
bit[2] c;
h q[1];
cx q[1], q[2];
cx q[0], q[1];
h q[0];
c[0] = measure q[0];
c[1] = measure q[1];
if (c[0] == 1) {
  z q[2];
} else {
  id q[2];
}
if (c[1] == 1) x q[2];
'
	prog := parse_qasm3_program(src, Qasm3Limits{}) or { panic(err) }
	c_01 := prog.flatten_with_clbits([u8(1), u8(0)], Qasm3Limits{}) or { panic(err) }
	assert c_01.ops.len == 7 // 4 gates + 2 meas + z q[2]
	assert c_01.ops[6].gate.kind == .z

	c_11 := prog.flatten_with_clbits([u8(1), u8(1)], Qasm3Limits{}) or { panic(err) }
	assert c_11.ops.len == 8 // 4 gates + 2 meas + z q[2] + x q[2]
	assert c_11.ops[7].gate.kind == .x
}

fn test_qasm3_dynamic_execute_updates_clbits_mid_circuit() {
	src := '
OPENQASM 3.0;
qubit[2] q;
bit[2] c;
x q[0];
c[0] = measure q[0];
if (c[0] == 1) {
  x q[1];
}
c[1] = measure q[1];
'
	prog := parse_qasm3_program(src, Qasm3Limits{}) or { panic(err) }
	mut qstate := [u8(0), u8(0)]
	clbits := prog.execute_qasm3(Qasm3Limits{}, fn [mut qstate] (inst Instruction, mut cb []u8) ! {
		match inst.kind {
			.gate {
				if inst.gate.kind == .x {
					qstate[inst.qubits[0]] ^= u8(1)
				}
			}
			.measure {
				cb[inst.clbits[0]] = qstate[inst.qubits[0]]
			}
			.reset {
				qstate[inst.qubits[0]] = u8(0)
			}
			.barrier {}
		}
	}) or { panic(err) }
	assert clbits == [u8(1), u8(1)]
}

fn test_qasm3_rejects_unbounded_loop() {
	src := '
OPENQASM 3.0;
qubit[2] q;
for int i in [0:100] {
  h q[0];
}
'
	if _ := parse_qasm3_program(src, Qasm3Limits{ max_loop_iterations: 16 }) {
		assert false, 'expected error when loop exceeds max_loop_iterations'
	}
}

fn test_qasm3_rejects_unroll_static_with_if_branch() {
	src := '
OPENQASM 3.0;
qubit[1] q;
bit[1] c;
if (c[0] == 1) {
  x q[0];
}
'
	prog := parse_qasm3_program(src, Qasm3Limits{}) or { panic(err) }
	if _ := prog.unroll_static(Qasm3Limits{}) {
		assert false, 'expected error for unroll_static with dynamic if branch'
	}
}
