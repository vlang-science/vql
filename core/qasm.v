module core

import math
import strconv
import strings

// QasmVersion selects OpenQASM 2.0 or OpenQASM 3.0 output format.
pub enum QasmVersion {
	qasm2
	qasm3
}

fn format_qasm_gate(g Gate, version QasmVersion) string {
	mnemonic := match g.kind {
		.phase {
			if version == .qasm2 { 'u1' } else { 'p' }
		}
		else {
			g.name()
		}
	}
	mut param_str := ''
	if g.params.len > 0 {
		mut pparts := []string{cap: g.params.len}
		for p in g.params {
			pparts << '${p:.12g}'
		}
		param_str = '(${pparts.join(', ')})'
	}
	mut qparts := []string{cap: g.targets.len}
	for q in g.targets {
		qparts << 'q[${q}]'
	}
	return '${mnemonic}${param_str} ${qparts.join(', ')};'
}

// to_qasm serializes the circuit into OpenQASM 2.0 or OpenQASM 3.0 source text using little-endian `q[i]` indexing.
pub fn (c Circuit) to_qasm(version QasmVersion) string {
	mut sb := strings.new_builder(256)
	if version == .qasm2 {
		sb.writeln('OPENQASM 2.0;')
		sb.writeln('include "qelib1.inc";')
		sb.writeln('qreg q[${c.num_qubits}];')
		if c.num_clbits > 0 {
			sb.writeln('creg c[${c.num_clbits}];')
		}
	} else {
		sb.writeln('OPENQASM 3.0;')
		sb.writeln('include "stdgates.inc";')
		sb.writeln('qubit[${c.num_qubits}] q;')
		if c.num_clbits > 0 {
			sb.writeln('bit[${c.num_clbits}] c;')
		}
	}
	for op in c.ops {
		match op.kind {
			.gate {
				sb.writeln(format_qasm_gate(op.gate, version))
			}
			.measure {
				if version == .qasm2 {
					sb.writeln('measure q[${op.qubits[0]}] -> c[${op.clbits[0]}];')
				} else {
					sb.writeln('c[${op.clbits[0]}] = measure q[${op.qubits[0]}];')
				}
			}
			.reset {
				sb.writeln('reset q[${op.qubits[0]}];')
			}
			.barrier {
				mut qparts := []string{cap: op.qubits.len}
				for q in op.qubits {
					qparts << 'q[${q}]'
				}
				sb.writeln('barrier ${qparts.join(', ')};')
			}
		}
	}
	return sb.str()
}

fn parse_qasm_expr(raw string) !f64 {
	s := raw.trim_space().replace(' ', '')
	if s.len == 0 {
		return error('vql.core: empty QASM numeric expression')
	}
	if s.starts_with('+') {
		return parse_qasm_expr(s[1..])
	}
	if s.starts_with('-') {
		return -parse_qasm_expr(s[1..])!
	}
	if s.contains('*') {
		parts := s.split_nth('*', 2)
		return parse_qasm_expr(parts[0])! * parse_qasm_expr(parts[1])!
	}
	if s.contains('/') {
		parts := s.split_nth('/', 2)
		den := parse_qasm_expr(parts[1])!
		if den == 0.0 {
			return error('vql.core: division by zero in QASM parameter "${raw}"')
		}
		return parse_qasm_expr(parts[0])! / den
	}
	if s == 'pi' {
		return math.pi
	}
	if s == 'tau' {
		return 2.0 * math.pi
	}
	return strconv.atof64(s) or {
		return error('vql.core: invalid QASM numeric expression "${raw}"')
	}
}

fn parse_indexed_ref(token string) !(string, int) {
	t := token.trim_space()
	lb := t.index('[') or { return error('vql.core: expected indexed register in "${t}"') }
	rb := t.index(']') or { return error('vql.core: missing closing bracket in "${t}"') }
	if rb <= lb + 1 {
		return error('vql.core: empty index in "${t}"')
	}
	reg := t[..lb].trim_space()
	idx := strconv.atoi(t[lb + 1..rb].trim_space()) or {
		return error('vql.core: invalid register index in "${t}"')
	}
	return reg, idx
}

fn parse_reg_decl_qasm2(stmt string) !(string, int) {
	// e.g., qreg q[3]
	rest := stmt.all_after(' ').trim_space()
	return parse_indexed_ref(rest)
}

fn parse_reg_decl_qasm3(stmt string, prefix string) !(string, int) {
	// e.g., qubit[3] q  OR  bit[3] c
	after_prefix := stmt[prefix.len..].trim_space()
	if after_prefix.starts_with('[') {
		rb := after_prefix.index(']') or {
			return error('vql.core: invalid QASM3 register declaration "${stmt}"')
		}
		size := strconv.atoi(after_prefix[1..rb].trim_space()) or {
			return error('vql.core: invalid QASM3 register size in "${stmt}"')
		}
		name := after_prefix[rb + 1..].trim_space()
		if name.len == 0 {
			return error('vql.core: missing QASM3 register name in "${stmt}"')
		}
		return name, size
	}
	return after_prefix, 1
}

struct QasmRegSpan {
	offset int
	size   int
}

// from_qasm parses a subset of OpenQASM 2.0 and 3.0 source text into a `Circuit`.
pub fn from_qasm(src string) !Circuit {
	mut clean_lines := []string{}
	for raw_line in src.split_into_lines() {
		mut line := raw_line
		if comment_idx := line.index('//') {
			line = line[..comment_idx]
		}
		trimmed := line.trim_space()
		if trimmed.len > 0 {
			clean_lines << trimmed
		}
	}
	joined := clean_lines.join('\n')
	raw_stmts := joined.split(';')

	mut qreg_spans := map[string]QasmRegSpan{}
	mut creg_spans := map[string]QasmRegSpan{}
	mut total_qubits := 0
	mut total_clbits := 0
	mut pending_ops := []string{}

	for raw_stmt in raw_stmts {
		stmt := raw_stmt.trim_space()
		if stmt.len == 0 {
			continue
		}
		if stmt.starts_with('OPENQASM') || stmt.starts_with('include ') {
			continue
		}
		if stmt.starts_with('qreg ') {
			name, size := parse_reg_decl_qasm2(stmt)!
			if size <= 0 {
				return error('vql.core: qreg size must be positive')
			}
			if name in qreg_spans {
				return error('vql.core: duplicate quantum register "${name}"')
			}
			qreg_spans[name] = QasmRegSpan{
				offset: total_qubits
				size:   size
			}
			total_qubits += size
			continue
		}
		if stmt.starts_with('creg ') {
			name, size := parse_reg_decl_qasm2(stmt)!
			if size <= 0 {
				return error('vql.core: creg size must be positive')
			}
			if name in creg_spans {
				return error('vql.core: duplicate classical register "${name}"')
			}
			creg_spans[name] = QasmRegSpan{
				offset: total_clbits
				size:   size
			}
			total_clbits += size
			continue
		}
		if stmt.starts_with('qubit') {
			name, size := parse_reg_decl_qasm3(stmt, 'qubit')!
			if size <= 0 {
				return error('vql.core: qubit register size must be positive')
			}
			if name in qreg_spans {
				return error('vql.core: duplicate quantum register "${name}"')
			}
			qreg_spans[name] = QasmRegSpan{
				offset: total_qubits
				size:   size
			}
			total_qubits += size
			continue
		}
		if stmt.starts_with('bit') {
			name, size := parse_reg_decl_qasm3(stmt, 'bit')!
			if size <= 0 {
				return error('vql.core: bit register size must be positive')
			}
			if name in creg_spans {
				return error('vql.core: duplicate classical register "${name}"')
			}
			creg_spans[name] = QasmRegSpan{
				offset: total_clbits
				size:   size
			}
			total_clbits += size
			continue
		}
		pending_ops << stmt
	}

	if total_qubits <= 0 {
		return error('vql.core: QASM source defines no quantum registers')
	}

	mut circ := new_circuit(total_qubits, total_clbits)!
	resolve_q := fn [qreg_spans] (tok string) !int {
		reg, idx := parse_indexed_ref(tok)!
		span := qreg_spans[reg] or {
			return error('vql.core: unknown quantum register "${reg}"')
		}
		if idx < 0 || idx >= span.size {
			return error('vql.core: qubit index ${idx} out of bounds for register "${reg}" of size ${span.size}')
		}
		return span.offset + idx
	}
	resolve_c := fn [creg_spans] (tok string) !int {
		reg, idx := parse_indexed_ref(tok)!
		span := creg_spans[reg] or {
			return error('vql.core: unknown classical register "${reg}"')
		}
		if idx < 0 || idx >= span.size {
			return error('vql.core: classical bit index ${idx} out of bounds for register "${reg}" of size ${span.size}')
		}
		return span.offset + idx
	}

	for stmt in pending_ops {
		// QASM3 assignment measurement: c[0] = measure q[0]
		if stmt.contains('=') && stmt.contains('measure') {
			eq_parts := stmt.split_nth('=', 2)
			lhs := eq_parts[0].trim_space()
			rhs := eq_parts[1].trim_space()
			if !rhs.starts_with('measure') {
				return error('vql.core: unsupported QASM assignment "${stmt}"')
			}
			qtok := rhs['measure'.len..].trim_space()
			q := resolve_q(qtok)!
			cl := resolve_c(lhs)!
			circ.measure(q, cl)!
			continue
		}
		// QASM2 measurement: measure q[0] -> c[0]
		if stmt.starts_with('measure ') {
			rest := stmt['measure '.len..].trim_space()
			arrow_parts := rest.split_nth('->', 2)
			if arrow_parts.len != 2 {
				return error('vql.core: invalid measure statement "${stmt}"')
			}
			q := resolve_q(arrow_parts[0])!
			cl := resolve_c(arrow_parts[1])!
			circ.measure(q, cl)!
			continue
		}
		if stmt.starts_with('reset ') {
			q := resolve_q(stmt['reset '.len..])!
			circ.reset(q)!
			continue
		}
		if stmt.starts_with('barrier') {
			rest := stmt['barrier'.len..].trim_space()
			if rest.len == 0 {
				circ.barrier([])!
				continue
			}
			mut qs := []int{}
			for tok in rest.split(',') {
				qs << resolve_q(tok)!
			}
			circ.barrier(qs)!
			continue
		}

		// Gate application: name[(params)] qarg0[, qarg1, ...]
		sp_idx := stmt.index(' ') or {
			return error('vql.core: invalid QASM statement "${stmt}"')
		}
		head := stmt[..sp_idx].trim_space()
		args_str := stmt[sp_idx + 1..].trim_space()
		mut gate_name := head
		mut params := []f64{}
		if lp := head.index('(') {
			rp := head.last_index(')') or {
				return error('vql.core: missing closing parenthesis in "${head}"')
			}
			gate_name = head[..lp].trim_space()
			raw_params := head[lp + 1..rp]
			if raw_params.trim_space().len > 0 {
				for p in raw_params.split(',') {
					params << parse_qasm_expr(p)!
				}
			}
		}
		mut qs := []int{}
		for tok in args_str.split(',') {
			qs << resolve_q(tok)!
		}
		match gate_name {
			'id' {
				if qs.len != 1 || params.len != 0 {
					return error('vql.core: id requires 1 qubit and 0 parameters')
				}
				circ.i(qs[0])!
			}
			'x' {
				if qs.len != 1 || params.len != 0 {
					return error('vql.core: x requires 1 qubit and 0 parameters')
				}
				circ.x(qs[0])!
			}
			'y' {
				if qs.len != 1 || params.len != 0 {
					return error('vql.core: y requires 1 qubit and 0 parameters')
				}
				circ.y(qs[0])!
			}
			'z' {
				if qs.len != 1 || params.len != 0 {
					return error('vql.core: z requires 1 qubit and 0 parameters')
				}
				circ.z(qs[0])!
			}
			'h' {
				if qs.len != 1 || params.len != 0 {
					return error('vql.core: h requires 1 qubit and 0 parameters')
				}
				circ.h(qs[0])!
			}
			's' {
				if qs.len != 1 || params.len != 0 {
					return error('vql.core: s requires 1 qubit and 0 parameters')
				}
				circ.s(qs[0])!
			}
			'sdg' {
				if qs.len != 1 || params.len != 0 {
					return error('vql.core: sdg requires 1 qubit and 0 parameters')
				}
				circ.sdg(qs[0])!
			}
			't' {
				if qs.len != 1 || params.len != 0 {
					return error('vql.core: t requires 1 qubit and 0 parameters')
				}
				circ.t(qs[0])!
			}
			'tdg' {
				if qs.len != 1 || params.len != 0 {
					return error('vql.core: tdg requires 1 qubit and 0 parameters')
				}
				circ.tdg(qs[0])!
			}
			'rx' {
				if qs.len != 1 || params.len != 1 {
					return error('vql.core: rx requires 1 qubit and 1 parameter')
				}
				circ.rx(qs[0], params[0])!
			}
			'ry' {
				if qs.len != 1 || params.len != 1 {
					return error('vql.core: ry requires 1 qubit and 1 parameter')
				}
				circ.ry(qs[0], params[0])!
			}
			'rz' {
				if qs.len != 1 || params.len != 1 {
					return error('vql.core: rz requires 1 qubit and 1 parameter')
				}
				circ.rz(qs[0], params[0])!
			}
			'p', 'u1' {
				if qs.len != 1 || params.len != 1 {
					return error('vql.core: ${gate_name} requires 1 qubit and 1 parameter')
				}
				circ.phase(qs[0], params[0])!
			}
			'cx', 'cnot' {
				if qs.len != 2 || params.len != 0 {
					return error('vql.core: cx requires 2 qubits and 0 parameters')
				}
				circ.cx(qs[0], qs[1])!
			}
			'cy' {
				if qs.len != 2 || params.len != 0 {
					return error('vql.core: cy requires 2 qubits and 0 parameters')
				}
				circ.cy(qs[0], qs[1])!
			}
			'cz' {
				if qs.len != 2 || params.len != 0 {
					return error('vql.core: cz requires 2 qubits and 0 parameters')
				}
				circ.cz(qs[0], qs[1])!
			}
			'swap' {
				if qs.len != 2 || params.len != 0 {
					return error('vql.core: swap requires 2 qubits and 0 parameters')
				}
				circ.swap(qs[0], qs[1])!
			}
			'ccx' {
				if qs.len != 3 || params.len != 0 {
					return error('vql.core: ccx requires 3 qubits and 0 parameters')
				}
				circ.ccx(qs[0], qs[1], qs[2])!
			}
			'crx' {
				if qs.len != 2 || params.len != 1 {
					return error('vql.core: crx requires 1 parameter and 2 qubits')
				}
				circ.crx(qs[0], qs[1], params[0])!
			}
			'cry' {
				if qs.len != 2 || params.len != 1 {
					return error('vql.core: cry requires 1 parameter and 2 qubits')
				}
				circ.cry(qs[0], qs[1], params[0])!
			}
			'crz' {
				if qs.len != 2 || params.len != 1 {
					return error('vql.core: crz requires 1 parameter and 2 qubits')
				}
				circ.crz(qs[0], qs[1], params[0])!
			}
			else {
				return error('vql.core: unsupported QASM gate "${gate_name}"')
			}
		}
	}
	return circ
}
