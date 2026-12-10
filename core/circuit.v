module core

// OpKind distinguishes circuit instructions between unitary gates, measurements, resets, and barriers.
pub enum OpKind {
	gate
	measure
	reset
	barrier
}

// Instruction represents a single scheduled operation inside a quantum `Circuit`.
pub struct Instruction {
pub:
	kind   OpKind
	gate   Gate
	qubits []int
	clbits []int
}

// Circuit stores an ordered sequence of quantum operations over canonical little-endian qubits `0..num_qubits-1`.
pub struct Circuit {
pub mut:
	name       string
	num_qubits int
	num_clbits int
	qregs      []QubitRegister
	cregs      []ClassicalRegister
	ops        []Instruction
}

// new_circuit creates an unnamed quantum circuit with `num_qubits` qubits and `num_clbits` classical bits.
pub fn new_circuit(num_qubits int, num_clbits int) !Circuit {
	return new_named_circuit('circuit', num_qubits, num_clbits)
}

// new_named_circuit creates a named quantum circuit with validated qubit and classical bit counts.
pub fn new_named_circuit(name string, num_qubits int, num_clbits int) !Circuit {
	if num_qubits <= 0 {
		return error('vql.core: circuit num_qubits must be positive, got ${num_qubits}')
	}
	if num_clbits < 0 {
		return error('vql.core: circuit num_clbits must be non-negative, got ${num_clbits}')
	}
	qreg := new_qubit_register('q', num_qubits, 0)!
	mut cregs := []ClassicalRegister{}
	if num_clbits > 0 {
		cregs << new_classical_register('c', num_clbits, 0)!
	}
	return Circuit{
		name:       if name.len > 0 { name } else { 'circuit' }
		num_qubits: num_qubits
		num_clbits: num_clbits
		qregs:      [qreg]
		cregs:      cregs
	}
}

fn (c Circuit) check_qubit(q int) ! {
	if q < 0 || q >= c.num_qubits {
		return error('vql.core: qubit index ${q} out of bounds [0, ${c.num_qubits - 1}]')
	}
}

fn (c Circuit) check_clbit(cl int) ! {
	if cl < 0 || cl >= c.num_clbits {
		return error('vql.core: classical bit index ${cl} out of bounds [0, ${c.num_clbits - 1}]')
	}
}

// add_gate validates and appends a `Gate` instruction to the circuit.
pub fn (mut c Circuit) add_gate(g Gate) ! {
	if g.targets.len != g.arity() {
		return error('vql.core: gate ${g.name()} expects ${g.arity()} qubits, got ${g.targets.len}')
	}
	for q in g.targets {
		c.check_qubit(q)!
	}
	c.ops << Instruction{
		kind:   .gate
		gate:   g
		qubits: g.targets.clone()
	}
}

// i appends an identity gate on qubit `q`.
pub fn (mut c Circuit) i(q int) ! {
	c.add_gate(gate_i(q)!)!
}

// x appends a Pauli-X gate on qubit `q`.
pub fn (mut c Circuit) x(q int) ! {
	c.add_gate(gate_x(q)!)!
}

// y appends a Pauli-Y gate on qubit `q`.
pub fn (mut c Circuit) y(q int) ! {
	c.add_gate(gate_y(q)!)!
}

// z appends a Pauli-Z gate on qubit `q`.
pub fn (mut c Circuit) z(q int) ! {
	c.add_gate(gate_z(q)!)!
}

// h appends a Hadamard gate on qubit `q`.
pub fn (mut c Circuit) h(q int) ! {
	c.add_gate(gate_h(q)!)!
}

// s appends a phase S gate on qubit `q`.
pub fn (mut c Circuit) s(q int) ! {
	c.add_gate(gate_s(q)!)!
}

// sdg appends an S-dagger gate on qubit `q`.
pub fn (mut c Circuit) sdg(q int) ! {
	c.add_gate(gate_sdg(q)!)!
}

// t appends a T gate on qubit `q`.
pub fn (mut c Circuit) t(q int) ! {
	c.add_gate(gate_t(q)!)!
}

// tdg appends a T-dagger gate on qubit `q`.
pub fn (mut c Circuit) tdg(q int) ! {
	c.add_gate(gate_tdg(q)!)!
}

// rx appends an RX(theta) rotation gate on qubit `q`.
pub fn (mut c Circuit) rx(q int, theta f64) ! {
	c.add_gate(gate_rx(q, theta)!)!
}

// ry appends an RY(theta) rotation gate on qubit `q`.
pub fn (mut c Circuit) ry(q int, theta f64) ! {
	c.add_gate(gate_ry(q, theta)!)!
}

// rz appends an RZ(theta) rotation gate on qubit `q`.
pub fn (mut c Circuit) rz(q int, theta f64) ! {
	c.add_gate(gate_rz(q, theta)!)!
}

// phase appends a P(lambda) phase gate on qubit `q`.
pub fn (mut c Circuit) phase(q int, lambda f64) ! {
	c.add_gate(gate_phase(q, lambda)!)!
}

// cx appends a controlled-X (CNOT) gate from `ctrl` to `tgt`.
pub fn (mut c Circuit) cx(ctrl int, tgt int) ! {
	c.add_gate(gate_cx(ctrl, tgt)!)!
}

// cnot is an alias for `cx(ctrl, tgt)`.
pub fn (mut c Circuit) cnot(ctrl int, tgt int) ! {
	c.cx(ctrl, tgt)!
}

// cy appends a controlled-Y gate from `ctrl` to `tgt`.
pub fn (mut c Circuit) cy(ctrl int, tgt int) ! {
	c.add_gate(gate_cy(ctrl, tgt)!)!
}

// cz appends a controlled-Z gate from `ctrl` to `tgt`.
pub fn (mut c Circuit) cz(ctrl int, tgt int) ! {
	c.add_gate(gate_cz(ctrl, tgt)!)!
}

// swap appends a SWAP gate between `q0` and `q1`.
pub fn (mut c Circuit) swap(q0 int, q1 int) ! {
	c.add_gate(gate_swap(q0, q1)!)!
}

// ccx appends a Toffoli (CCX) gate with controls `c0`, `c1` and target `tgt`.
pub fn (mut c Circuit) ccx(c0 int, c1 int, tgt int) ! {
	c.add_gate(gate_ccx(c0, c1, tgt)!)!
}

// toffoli is an alias for `ccx(c0, c1, tgt)`.
pub fn (mut c Circuit) toffoli(c0 int, c1 int, tgt int) ! {
	c.ccx(c0, c1, tgt)!
}

// crx appends a controlled-RX rotation gate from `ctrl` to `tgt`.
pub fn (mut c Circuit) crx(ctrl int, tgt int, theta f64) ! {
	c.add_gate(gate_crx(ctrl, tgt, theta)!)!
}

// cry appends a controlled-RY rotation gate from `ctrl` to `tgt`.
pub fn (mut c Circuit) cry(ctrl int, tgt int, theta f64) ! {
	c.add_gate(gate_cry(ctrl, tgt, theta)!)!
}

// crz appends a controlled-RZ rotation gate from `ctrl` to `tgt`.
pub fn (mut c Circuit) crz(ctrl int, tgt int, theta f64) ! {
	c.add_gate(gate_crz(ctrl, tgt, theta)!)!
}

// measure appends a computational-basis (Z) measurement of `qubit` into `clbit`.
pub fn (mut c Circuit) measure(qubit int, clbit int) ! {
	c.check_qubit(qubit)!
	c.check_clbit(clbit)!
	c.ops << Instruction{
		kind:   .measure
		qubits: [qubit]
		clbits: [clbit]
	}
}

// measure_all appends measurements of every qubit `q` into classical bit `q`.
pub fn (mut c Circuit) measure_all() ! {
	if c.num_clbits < c.num_qubits {
		return error('vql.core: measure_all requires at least ${c.num_qubits} classical bits, got ${c.num_clbits}')
	}
	for q in 0 .. c.num_qubits {
		c.measure(q, q)!
	}
}

// reset appends a computational-basis reset-to-|0> instruction on `qubit`.
pub fn (mut c Circuit) reset(qubit int) ! {
	c.check_qubit(qubit)!
	c.ops << Instruction{
		kind:   .reset
		qubits: [qubit]
	}
}

// barrier appends a scheduling barrier across `qubits` (or all qubits when empty).
pub fn (mut c Circuit) barrier(qubits []int) ! {
	mut targets := qubits.clone()
	if targets.len == 0 {
		for q in 0 .. c.num_qubits {
			targets << q
		}
	} else {
		for q in targets {
			c.check_qubit(q)!
		}
	}
	c.ops << Instruction{
		kind:   .barrier
		qubits: targets
	}
}

// gate_count returns the total number of unitary gate instructions in the circuit.
pub fn (c Circuit) gate_count() int {
	mut count := 0
	for op in c.ops {
		if op.kind == .gate {
			count++
		}
	}
	return count
}

// depth computes the longest critical path across qubits (excluding barriers).
pub fn (c Circuit) depth() int {
	if c.ops.len == 0 {
		return 0
	}
	mut qubit_depth := []int{len: c.num_qubits, init: 0}
	mut max_depth := 0
	for op in c.ops {
		if op.kind == .barrier {
			continue
		}
		mut layer := 0
		for q in op.qubits {
			if qubit_depth[q] > layer {
				layer = qubit_depth[q]
			}
		}
		layer++
		for q in op.qubits {
			qubit_depth[q] = layer
		}
		if layer > max_depth {
			max_depth = layer
		}
	}
	return max_depth
}

// compose returns a new circuit formed by appending `other` after `c`.
pub fn (c Circuit) compose(other Circuit) !Circuit {
	if other.num_qubits > c.num_qubits {
		return error('vql.core: cannot compose ${other.num_qubits}-qubit circuit onto ${c.num_qubits}-qubit circuit')
	}
	if other.num_clbits > c.num_clbits {
		return error('vql.core: cannot compose ${other.num_clbits}-clbit circuit onto ${c.num_clbits}-clbit circuit')
	}
	mut out := new_named_circuit(c.name, c.num_qubits, c.num_clbits)!
	out.ops << c.ops
	out.ops << other.ops
	return out
}

// inverse returns the reversed unitary circuit (gates inverted in reverse order; requires no mid-circuit measurements or resets).
pub fn (c Circuit) inverse() !Circuit {
	mut out := new_named_circuit('${c.name}_inv', c.num_qubits, c.num_clbits)!
	for idx := c.ops.len - 1; idx >= 0; idx-- {
		op := c.ops[idx]
		match op.kind {
			.gate {
				out.add_gate(op.gate.inverse()!)!
			}
			.barrier {
				out.barrier(op.qubits)!
			}
			.measure, .reset {
				return error('vql.core: cannot invert circuit containing measure or reset instructions')
			}
		}
	}
	return out
}
