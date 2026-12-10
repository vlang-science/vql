module core

import math
import math.complex

// GateKind enumerates the canonical quantum gates supported by `vql.core`.
pub enum GateKind {
	id
	x
	y
	z
	h
	s
	sdg
	t
	tdg
	rx
	ry
	rz
	phase
	cx
	cy
	cz
	swap
	ccx
	crx
	cry
	crz
}

// Gate represents a single- or multi-qubit quantum gate with target qubit indices and parameters.
pub struct Gate {
pub:
	kind    GateKind
	targets []int
	params  []f64
}

fn validate_distinct_qubits(qubits []int) ! {
	for i in 0 .. qubits.len {
		if qubits[i] < 0 {
			return error('vql.core: qubit index must be non-negative, got ${qubits[i]}')
		}
		for j in i + 1 .. qubits.len {
			if qubits[i] == qubits[j] {
				return error('vql.core: gate targets must be distinct, duplicate qubit ${qubits[i]}')
			}
		}
	}
}

fn validate_angle(theta f64, label string) ! {
	if math.is_nan(theta) || math.is_inf(theta, 0) {
		return error('vql.core: gate parameter ${label} must be finite')
	}
}

// gate_i constructs an identity gate on qubit `q`.
pub fn gate_i(q int) !Gate {
	validate_distinct_qubits([q])!
	return Gate{
		kind:    .id
		targets: [q]
	}
}

// gate_x constructs a Pauli-X gate on qubit `q`.
pub fn gate_x(q int) !Gate {
	validate_distinct_qubits([q])!
	return Gate{
		kind:    .x
		targets: [q]
	}
}

// gate_y constructs a Pauli-Y gate on qubit `q`.
pub fn gate_y(q int) !Gate {
	validate_distinct_qubits([q])!
	return Gate{
		kind:    .y
		targets: [q]
	}
}

// gate_z constructs a Pauli-Z gate on qubit `q`.
pub fn gate_z(q int) !Gate {
	validate_distinct_qubits([q])!
	return Gate{
		kind:    .z
		targets: [q]
	}
}

// gate_h constructs a Hadamard gate on qubit `q`.
pub fn gate_h(q int) !Gate {
	validate_distinct_qubits([q])!
	return Gate{
		kind:    .h
		targets: [q]
	}
}

// gate_s constructs a phase S (`sqrt(Z)`) gate on qubit `q`.
pub fn gate_s(q int) !Gate {
	validate_distinct_qubits([q])!
	return Gate{
		kind:    .s
		targets: [q]
	}
}

// gate_sdg constructs an inverse phase S-dagger gate on qubit `q`.
pub fn gate_sdg(q int) !Gate {
	validate_distinct_qubits([q])!
	return Gate{
		kind:    .sdg
		targets: [q]
	}
}

// gate_t constructs a pi/8 T gate on qubit `q`.
pub fn gate_t(q int) !Gate {
	validate_distinct_qubits([q])!
	return Gate{
		kind:    .t
		targets: [q]
	}
}

// gate_tdg constructs an inverse T-dagger gate on qubit `q`.
pub fn gate_tdg(q int) !Gate {
	validate_distinct_qubits([q])!
	return Gate{
		kind:    .tdg
		targets: [q]
	}
}

// gate_rx constructs an X-axis rotation `RX(theta)` on qubit `q`.
pub fn gate_rx(q int, theta f64) !Gate {
	validate_distinct_qubits([q])!
	validate_angle(theta, 'theta')!
	return Gate{
		kind:    .rx
		targets: [q]
		params:  [theta]
	}
}

// gate_ry constructs a Y-axis rotation `RY(theta)` on qubit `q`.
pub fn gate_ry(q int, theta f64) !Gate {
	validate_distinct_qubits([q])!
	validate_angle(theta, 'theta')!
	return Gate{
		kind:    .ry
		targets: [q]
		params:  [theta]
	}
}

// gate_rz constructs a Z-axis rotation `RZ(theta)` on qubit `q`.
pub fn gate_rz(q int, theta f64) !Gate {
	validate_distinct_qubits([q])!
	validate_angle(theta, 'theta')!
	return Gate{
		kind:    .rz
		targets: [q]
		params:  [theta]
	}
}

// gate_phase constructs a diagonal phase gate `P(lambda) = diag(1, exp(i * lambda))` on qubit `q`.
pub fn gate_phase(q int, lambda f64) !Gate {
	validate_distinct_qubits([q])!
	validate_angle(lambda, 'lambda')!
	return Gate{
		kind:    .phase
		targets: [q]
		params:  [lambda]
	}
}

// gate_cx constructs a controlled-X (CNOT) gate with control `ctrl` and target `tgt`.
pub fn gate_cx(ctrl int, tgt int) !Gate {
	validate_distinct_qubits([ctrl, tgt])!
	return Gate{
		kind:    .cx
		targets: [ctrl, tgt]
	}
}

// gate_cnot is an alias for `gate_cx(ctrl, tgt)`.
pub fn gate_cnot(ctrl int, tgt int) !Gate {
	return gate_cx(ctrl, tgt)
}

// gate_cy constructs a controlled-Y gate with control `ctrl` and target `tgt`.
pub fn gate_cy(ctrl int, tgt int) !Gate {
	validate_distinct_qubits([ctrl, tgt])!
	return Gate{
		kind:    .cy
		targets: [ctrl, tgt]
	}
}

// gate_cz constructs a controlled-Z gate with control `ctrl` and target `tgt`.
pub fn gate_cz(ctrl int, tgt int) !Gate {
	validate_distinct_qubits([ctrl, tgt])!
	return Gate{
		kind:    .cz
		targets: [ctrl, tgt]
	}
}

// gate_swap constructs a SWAP gate exchanging qubits `q0` and `q1`.
pub fn gate_swap(q0 int, q1 int) !Gate {
	validate_distinct_qubits([q0, q1])!
	return Gate{
		kind:    .swap
		targets: [q0, q1]
	}
}

// gate_ccx constructs a Toffoli (CCX) gate with controls `c0`, `c1` and target `tgt`.
pub fn gate_ccx(c0 int, c1 int, tgt int) !Gate {
	validate_distinct_qubits([c0, c1, tgt])!
	return Gate{
		kind:    .ccx
		targets: [c0, c1, tgt]
	}
}

// gate_toffoli is an alias for `gate_ccx(c0, c1, tgt)`.
pub fn gate_toffoli(c0 int, c1 int, tgt int) !Gate {
	return gate_ccx(c0, c1, tgt)
}

// gate_crx constructs a controlled-RX rotation gate with control `ctrl` and target `tgt`.
pub fn gate_crx(ctrl int, tgt int, theta f64) !Gate {
	validate_distinct_qubits([ctrl, tgt])!
	validate_angle(theta, 'theta')!
	return Gate{
		kind:    .crx
		targets: [ctrl, tgt]
		params:  [theta]
	}
}

// gate_cry constructs a controlled-RY rotation gate with control `ctrl` and target `tgt`.
pub fn gate_cry(ctrl int, tgt int, theta f64) !Gate {
	validate_distinct_qubits([ctrl, tgt])!
	validate_angle(theta, 'theta')!
	return Gate{
		kind:    .cry
		targets: [ctrl, tgt]
		params:  [theta]
	}
}

// gate_crz constructs a controlled-RZ rotation gate with control `ctrl` and target `tgt`.
pub fn gate_crz(ctrl int, tgt int, theta f64) !Gate {
	validate_distinct_qubits([ctrl, tgt])!
	validate_angle(theta, 'theta')!
	return Gate{
		kind:    .crz
		targets: [ctrl, tgt]
		params:  [theta]
	}
}

// name returns the canonical lowercase gate mnemonic (OpenQASM-compatible).
pub fn (g Gate) name() string {
	return match g.kind {
		.id { 'id' }
		.x { 'x' }
		.y { 'y' }
		.z { 'z' }
		.h { 'h' }
		.s { 's' }
		.sdg { 'sdg' }
		.t { 't' }
		.tdg { 'tdg' }
		.rx { 'rx' }
		.ry { 'ry' }
		.rz { 'rz' }
		.phase { 'p' }
		.cx { 'cx' }
		.cy { 'cy' }
		.cz { 'cz' }
		.swap { 'swap' }
		.ccx { 'ccx' }
		.crx { 'crx' }
		.cry { 'cry' }
		.crz { 'crz' }
	}
}

// arity returns the number of qubits acted on by this gate.
pub fn (g Gate) arity() int {
	return match g.kind {
		.id, .x, .y, .z, .h, .s, .sdg, .t, .tdg, .rx, .ry, .rz, .phase { 1 }
		.cx, .cy, .cz, .swap, .crx, .cry, .crz { 2 }
		.ccx { 3 }
	}
}

// is_clifford reports whether the gate belongs to the Clifford group.
pub fn (g Gate) is_clifford() bool {
	return match g.kind {
		.id, .x, .y, .z, .h, .s, .sdg, .cx, .cy, .cz, .swap { true }
		else { false }
	}
}

fn c0() complex.Complex {
	return complex.complex(0.0, 0.0)
}

fn c1() complex.Complex {
	return complex.complex(1.0, 0.0)
}

fn controlled_2q_matrix(u []complex.Complex) []complex.Complex {
	// Little-endian target order: targets = [ctrl, tgt].
	// Local basis index = b_ctrl + 2 * b_tgt:
	//   0: ctrl=0, tgt=0
	//   1: ctrl=1, tgt=0
	//   2: ctrl=0, tgt=1
	//   3: ctrl=1, tgt=1
	mut m := []complex.Complex{len: 16, init: c0()}
	m[0 * 4 + 0] = c1()
	m[2 * 4 + 2] = c1()
	m[1 * 4 + 1] = u[0]
	m[1 * 4 + 3] = u[1]
	m[3 * 4 + 1] = u[2]
	m[3 * 4 + 3] = u[3]
	return m
}

fn single_qubit_matrix(kind GateKind, params []f64) ![]complex.Complex {
	inv_sqrt2 := 1.0 / math.sqrt2
	match kind {
		.id {
			return [c1(), c0(), c0(), c1()]
		}
		.x {
			return [c0(), c1(), c1(), c0()]
		}
		.y {
			return [c0(), complex.complex(0.0, -1.0), complex.complex(0.0, 1.0), c0()]
		}
		.z {
			return [c1(), c0(), c0(), complex.complex(-1.0, 0.0)]
		}
		.h {
			p := complex.complex(inv_sqrt2, 0.0)
			n := complex.complex(-inv_sqrt2, 0.0)
			return [p, p, p, n]
		}
		.s {
			return [c1(), c0(), c0(), complex.complex(0.0, 1.0)]
		}
		.sdg {
			return [c1(), c0(), c0(), complex.complex(0.0, -1.0)]
		}
		.t {
			v := inv_sqrt2
			return [c1(), c0(), c0(), complex.complex(v, v)]
		}
		.tdg {
			v := inv_sqrt2
			return [c1(), c0(), c0(), complex.complex(v, -v)]
		}
		.rx {
			if params.len != 1 {
				return error('vql.core: rx requires 1 parameter')
			}
			half := params[0] * 0.5
			co := math.cos(half)
			si := math.sin(half)
			return [
				complex.complex(co, 0.0),
				complex.complex(0.0, -si),
				complex.complex(0.0, -si),
				complex.complex(co, 0.0),
			]
		}
		.ry {
			if params.len != 1 {
				return error('vql.core: ry requires 1 parameter')
			}
			half := params[0] * 0.5
			co := math.cos(half)
			si := math.sin(half)
			return [
				complex.complex(co, 0.0),
				complex.complex(-si, 0.0),
				complex.complex(si, 0.0),
				complex.complex(co, 0.0),
			]
		}
		.rz {
			if params.len != 1 {
				return error('vql.core: rz requires 1 parameter')
			}
			half := params[0] * 0.5
			co := math.cos(half)
			si := math.sin(half)
			return [
				complex.complex(co, -si),
				c0(),
				c0(),
				complex.complex(co, si),
			]
		}
		.phase {
			if params.len != 1 {
				return error('vql.core: phase requires 1 parameter')
			}
			lam := params[0]
			return [
				c1(),
				c0(),
				c0(),
				complex.complex(math.cos(lam), math.sin(lam)),
			]
		}
		else {
			return error('vql.core: gate ${kind} is not a 1-qubit gate')
		}
	}
}

// matrix returns the row-major `2^k x 2^k` unitary matrix of the gate in little-endian
// local target ordering (`local_idx = sum_{j=0}^{k-1} b_j * (1 << j)` for `targets[j]`).
pub fn (g Gate) matrix() ![]complex.Complex {
	if g.targets.len != g.arity() {
		return error('vql.core: gate ${g.name()} requires ${g.arity()} targets, got ${g.targets.len}')
	}
	match g.kind {
		.id, .x, .y, .z, .h, .s, .sdg, .t, .tdg, .rx, .ry, .rz, .phase {
			return single_qubit_matrix(g.kind, g.params)
		}
		.cx {
			u := single_qubit_matrix(.x, [])!
			return controlled_2q_matrix(u)
		}
		.cy {
			u := single_qubit_matrix(.y, [])!
			return controlled_2q_matrix(u)
		}
		.cz {
			u := single_qubit_matrix(.z, [])!
			return controlled_2q_matrix(u)
		}
		.swap {
			mut m := []complex.Complex{len: 16, init: c0()}
			m[0 * 4 + 0] = c1()
			m[1 * 4 + 2] = c1()
			m[2 * 4 + 1] = c1()
			m[3 * 4 + 3] = c1()
			return m
		}
		.crx {
			u := single_qubit_matrix(.rx, g.params)!
			return controlled_2q_matrix(u)
		}
		.cry {
			u := single_qubit_matrix(.ry, g.params)!
			return controlled_2q_matrix(u)
		}
		.crz {
			u := single_qubit_matrix(.rz, g.params)!
			return controlled_2q_matrix(u)
		}
		.ccx {
			// targets = [c0, c1, tgt]; c0 & c1 active iff bits 0 and 1 are 1 (local_idx 3 vs 7).
			mut m := []complex.Complex{len: 64, init: c0()}
			for idx in 0 .. 8 {
				if idx == 3 {
					m[3 * 8 + 7] = c1()
				} else if idx == 7 {
					m[7 * 8 + 3] = c1()
				} else {
					m[idx * 8 + idx] = c1()
				}
			}
			return m
		}
	}
}

// inverse returns the Hermitian conjugate (`U^\dagger`) gate.
pub fn (g Gate) inverse() !Gate {
	match g.kind {
		.id, .x, .y, .z, .h, .cx, .cy, .cz, .swap, .ccx {
			return Gate{
				kind:    g.kind
				targets: g.targets.clone()
				params:  g.params.clone()
			}
		}
		.s {
			return gate_sdg(g.targets[0])
		}
		.sdg {
			return gate_s(g.targets[0])
		}
		.t {
			return gate_tdg(g.targets[0])
		}
		.tdg {
			return gate_t(g.targets[0])
		}
		.rx, .ry, .rz, .phase {
			if g.params.len != 1 {
				return error('vql.core: parameterized gate requires 1 parameter')
			}
			return Gate{
				kind:    g.kind
				targets: g.targets.clone()
				params:  [-g.params[0]]
			}
		}
		.crx, .cry, .crz {
			if g.params.len != 1 {
				return error('vql.core: controlled rotation requires 1 parameter')
			}
			return Gate{
				kind:    g.kind
				targets: g.targets.clone()
				params:  [-g.params[0]]
			}
		}
	}
}
