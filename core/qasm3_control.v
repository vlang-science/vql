module core

import math
import strconv
import strings

// Qasm3Limits bounds OpenQASM 3.0 parsing and unrolling to prevent runaway loops or OOM.
@[params]
pub struct Qasm3Limits {
pub:
	max_nesting_depth   int = 8
	max_loop_iterations int = 1024
	max_unrolled_ops    int = 16384
}

// Qasm3StmtKind classifies statements in a bounded OpenQASM 3.0 control-flow AST.
pub enum Qasm3StmtKind {
	gate
	measure
	measure_all
	reset
	barrier
	if_branch
	for_loop
}

// Qasm3Index represents either a constant integer index or a loop-variable offset (`var + offset`).
pub struct Qasm3Index {
pub:
	is_var   bool
	var_name string
	offset   int
}

// Qasm3Cond represents a classical bit or register equality predicate (`reg[idx] == val` or `reg == val`).
pub struct Qasm3Cond {
pub:
	reg_name string
	has_idx  bool
	index    Qasm3Index
	expected int
	negated  bool
}

// Qasm3ForSpec describes a bounded `for int <var> in [start:step:end]` range (inclusive endpoint per OpenQASM 3.0).
pub struct Qasm3ForSpec {
pub:
	var_name string
	start    int
	step     int
	end      int
}

// Qasm3Stmt represents one AST statement in an OpenQASM 3.0 program.
pub struct Qasm3Stmt {
pub:
	kind      Qasm3StmtKind
	gate_name string
	params    []f64
	reg_args  []string
	idx_args  []Qasm3Index
	cl_reg    string
	cl_idx    Qasm3Index
	cond      Qasm3Cond
	then_body []Qasm3Stmt
	else_body []Qasm3Stmt
	for_spec  Qasm3ForSpec
	loop_body []Qasm3Stmt
}

// Qasm3Program represents a parsed OpenQASM 3.0 program with quantum/classical registers and bounded control flow.
pub struct Qasm3Program {
pub:
	num_qubits int
	num_clbits int
	qregs      map[string]QasmRegSpan
	cregs      map[string]QasmRegSpan
	qreg_order []string
	creg_order []string
	stmts      []Qasm3Stmt
}

fn strip_qasm3_comments(src string) !string {
	mut sb := strings.new_builder(src.len)
	mut i := 0
	for i < src.len {
		if i + 1 < src.len && src[i] == `/` && src[i + 1] == `/` {
			i += 2
			for i < src.len && src[i] != `\n` {
				i++
			}
			continue
		}
		if i + 1 < src.len && src[i] == `/` && src[i + 1] == `*` {
			i += 2
			mut closed := false
			for i + 1 < src.len {
				if src[i] == `*` && src[i + 1] == `/` {
					i += 2
					closed = true
					break
				}
				i++
			}
			if !closed {
				return error('vql.core: unterminated block comment in OpenQASM 3.0 source')
			}
			sb.write_u8(` `)
			continue
		}
		sb.write_u8(src[i])
		i++
	}
	return sb.str()
}

fn skip_ws(s string, start int) int {
	mut i := start
	for i < s.len && s[i] in [` `, `\t`, `\r`, `\n`] {
		i++
	}
	return i
}

fn find_matching_delim(s string, open_idx int, open_ch u8, close_ch u8) !int {
	mut depth := 0
	for i := open_idx; i < s.len; i++ {
		if s[i] == open_ch {
			depth++
		} else if s[i] == close_ch {
			depth--
			if depth == 0 {
				return i
			}
		}
	}
	return error('vql.core: unmatched "${rune(open_ch)}" in OpenQASM 3.0 source')
}

fn parse_qasm3_index_expr(raw string) !Qasm3Index {
	expr := raw.trim_space().replace(' ', '')
	if expr.len == 0 {
		return error('vql.core: empty index expression')
	}
	if val := strconv.atoi(expr) {
		return Qasm3Index{
			is_var: false
			offset: val
		}
	}
	if plus_idx := expr.index('+') {
		var_name := expr[..plus_idx]
		off := strconv.atoi(expr[plus_idx + 1..]) or {
			return error('vql.core: invalid index offset in "${raw}"')
		}
		return Qasm3Index{
			is_var:   true
			var_name: var_name
			offset:   off
		}
	}
	if minus_idx := expr.index('-') {
		if minus_idx > 0 {
			var_name := expr[..minus_idx]
			off := strconv.atoi(expr[minus_idx + 1..]) or {
				return error('vql.core: invalid index offset in "${raw}"')
			}
			return Qasm3Index{
				is_var:   true
				var_name: var_name
				offset:   -off
			}
		}
	}
	for ch in expr {
		if !((ch >= `a` && ch <= `z`) || (ch >= `A` && ch <= `Z`)
			|| (ch >= `0` && ch <= `9`) || ch == `_`) {
			return error('vql.core: invalid index identifier "${raw}"')
		}
	}
	return Qasm3Index{
		is_var:   true
		var_name: expr
		offset:   0
	}
}

fn parse_qasm3_reg_ref(tok string) !(string, Qasm3Index) {
	t := tok.trim_space()
	lb := t.index('[') or { return error('vql.core: expected indexed register in "${t}"') }
	rb := t.last_index(']') or {
		return error('vql.core: missing closing bracket in "${t}"')
	}
	if rb <= lb + 1 {
		return error('vql.core: empty index in "${t}"')
	}
	reg := t[..lb].trim_space()
	idx := parse_qasm3_index_expr(t[lb + 1..rb])!
	return reg, idx
}

fn parse_qasm3_condition(raw string) !Qasm3Cond {
	mut s := raw.trim_space()
	if s.len == 0 {
		return error('vql.core: empty if condition')
	}
	mut negated := false
	if s.starts_with('!') {
		negated = true
		s = s[1..].trim_space()
	}
	if s.contains('==') {
		parts := s.split_nth('==', 2)
		lhs := parts[0].trim_space()
		rhs := parts[1].trim_space()
		val := strconv.atoi(rhs) or {
			return error('vql.core: invalid comparison literal "${rhs}" in condition "${raw}"')
		}
		if lhs.contains('[') {
			reg, idx := parse_qasm3_reg_ref(lhs)!
			return Qasm3Cond{
				reg_name: reg
				has_idx:  true
				index:    idx
				expected: val
				negated:  negated
			}
		}
		return Qasm3Cond{
			reg_name: lhs
			has_idx:  false
			expected: val
			negated:  negated
		}
	}
	if s.contains('!=') {
		parts := s.split_nth('!=', 2)
		lhs := parts[0].trim_space()
		rhs := parts[1].trim_space()
		val := strconv.atoi(rhs) or {
			return error('vql.core: invalid comparison literal "${rhs}" in condition "${raw}"')
		}
		if lhs.contains('[') {
			reg, idx := parse_qasm3_reg_ref(lhs)!
			return Qasm3Cond{
				reg_name: reg
				has_idx:  true
				index:    idx
				expected: val
				negated:  !negated
			}
		}
		return Qasm3Cond{
			reg_name: lhs
			has_idx:  false
			expected: val
			negated:  !negated
		}
	}
	if s.contains('[') {
		reg, idx := parse_qasm3_reg_ref(s)!
		return Qasm3Cond{
			reg_name: reg
			has_idx:  true
			index:    idx
			expected: if negated { 0 } else { 1 }
			negated:  false
		}
	}
	return Qasm3Cond{
		reg_name: s
		has_idx:  false
		expected: if negated { 0 } else { 1 }
		negated:  false
	}
}

fn parse_qasm3_for_header(header string, limits Qasm3Limits) !Qasm3ForSpec {
	// Supported: `for int i in [start:end]` or `for int i in [start:step:end]` (also `uint`)
	rest := header['for'.len..].trim_space()
	in_idx := rest.index(' in ') or {
		return error('vql.core: expected "in" in OpenQASM 3.0 for loop header "${header}"')
	}
	lhs := rest[..in_idx].trim_space()
	rhs := rest[in_idx + 4..].trim_space()
	lhs_fields := lhs.fields()
	if lhs_fields.len == 0 {
		return error('vql.core: missing loop variable in "${header}"')
	}
	var_name := lhs_fields[lhs_fields.len - 1]
	if !rhs.starts_with('[') || !rhs.ends_with(']') {
		return error('vql.core: expected range "[start:end]" in "${header}"')
	}
	range_parts := rhs[1..rhs.len - 1].split(':')
	if range_parts.len < 2 || range_parts.len > 3 {
		return error('vql.core: invalid OpenQASM 3.0 range "${rhs}"')
	}
	start := strconv.atoi(range_parts[0].trim_space()) or {
		return error('vql.core: invalid loop start in "${rhs}"')
	}
	mut step := 1
	mut end := 0
	if range_parts.len == 2 {
		end = strconv.atoi(range_parts[1].trim_space()) or {
			return error('vql.core: invalid loop end in "${rhs}"')
		}
		if end < start {
			step = -1
		}
	} else {
		step = strconv.atoi(range_parts[1].trim_space()) or {
			return error('vql.core: invalid loop step in "${rhs}"')
		}
		end = strconv.atoi(range_parts[2].trim_space()) or {
			return error('vql.core: invalid loop end in "${rhs}"')
		}
	}
	if step == 0 {
		return error('vql.core: OpenQASM 3.0 for loop step cannot be zero')
	}
	mut count := 0
	if (step > 0 && end >= start) || (step < 0 && end <= start) {
		count = (math.abs(end - start) / math.abs(step)) + 1
	}
	if count > limits.max_loop_iterations {
		return error('vql.core: OpenQASM 3.0 loop iteration count ${count} exceeds max_loop_iterations (${limits.max_loop_iterations})')
	}
	return Qasm3ForSpec{
		var_name: var_name
		start:    start
		step:     step
		end:      end
	}
}

fn is_keyword_at(s string, pos int, kw string) bool {
	if pos + kw.len > s.len {
		return false
	}
	if s[pos..pos + kw.len] != kw {
		return false
	}
	if pos + kw.len == s.len {
		return true
	}
	next := s[pos + kw.len]
	return next in [` `, `\t`, `\r`, `\n`, `(`, `{`, `;`]
}

fn parse_qasm3_simple_stmt(stmt string) !Qasm3Stmt {
	// Measurement: c[0] = measure q[0]  OR  c = measure q
	if stmt.contains('=') && stmt.contains('measure') {
		parts := stmt.split_nth('=', 2)
		lhs := parts[0].trim_space()
		rhs := parts[1].trim_space()
		if !rhs.starts_with('measure') {
			return error('vql.core: unsupported QASM3 assignment "${stmt}"')
		}
		qtok := rhs['measure'.len..].trim_space()
		if lhs.contains('[') || qtok.contains('[') {
			qreg, qidx := parse_qasm3_reg_ref(qtok)!
			creg, cidx := parse_qasm3_reg_ref(lhs)!
			return Qasm3Stmt{
				kind:     .measure
				reg_args: [qreg]
				idx_args: [qidx]
				cl_reg:   creg
				cl_idx:   cidx
			}
		}
		return Qasm3Stmt{
			kind:     .measure_all
			reg_args: [qtok]
			cl_reg:   lhs
		}
	}
	if stmt.starts_with('measure ') {
		rest := stmt['measure '.len..].trim_space()
		arrow := rest.split_nth('->', 2)
		if arrow.len != 2 {
			return error('vql.core: invalid measure statement "${stmt}"')
		}
		qreg, qidx := parse_qasm3_reg_ref(arrow[0])!
		creg, cidx := parse_qasm3_reg_ref(arrow[1])!
		return Qasm3Stmt{
			kind:     .measure
			reg_args: [qreg]
			idx_args: [qidx]
			cl_reg:   creg
			cl_idx:   cidx
		}
	}
	if stmt.starts_with('reset ') {
		qreg, qidx := parse_qasm3_reg_ref(stmt['reset '.len..])!
		return Qasm3Stmt{
			kind:     .reset
			reg_args: [qreg]
			idx_args: [qidx]
		}
	}
	if stmt.starts_with('barrier') {
		rest := stmt['barrier'.len..].trim_space()
		if rest.len == 0 {
			return Qasm3Stmt{
				kind: .barrier
			}
		}
		mut rargs := []string{}
		mut iargs := []Qasm3Index{}
		for tok in rest.split(',') {
			r, idx := parse_qasm3_reg_ref(tok)!
			rargs << r
			iargs << idx
		}
		return Qasm3Stmt{
			kind:     .barrier
			reg_args: rargs
			idx_args: iargs
		}
	}
	sp_idx := stmt.index(' ') or {
		return error('vql.core: invalid OpenQASM 3.0 statement "${stmt}"')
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
	mut rargs := []string{}
	mut iargs := []Qasm3Index{}
	for tok in args_str.split(',') {
		r, idx := parse_qasm3_reg_ref(tok)!
		rargs << r
		iargs << idx
	}
	return Qasm3Stmt{
		kind:      .gate
		gate_name: gate_name
		params:    params
		reg_args:  rargs
		idx_args:  iargs
	}
}

fn parse_qasm3_block(src string, limits Qasm3Limits, depth int) !([]Qasm3Stmt, []string) {
	if depth > limits.max_nesting_depth {
		return error('vql.core: OpenQASM 3.0 control-flow nesting exceeds max_nesting_depth (${limits.max_nesting_depth})')
	}
	mut stmts := []Qasm3Stmt{}
	mut decls := []string{}
	mut pos := 0
	for pos < src.len {
		pos = skip_ws(src, pos)
		if pos >= src.len {
			break
		}
		if src[pos] == `;` {
			pos++
			continue
		}
		if is_keyword_at(src, pos, 'if') {
			lp := skip_ws(src, pos + 2)
			if lp >= src.len || src[lp] != `(` {
				return error('vql.core: expected "(" after "if"')
			}
			rp := find_matching_delim(src, lp, `(`, `)`)!
			cond := parse_qasm3_condition(src[lp + 1..rp])!
			mut after := skip_ws(src, rp + 1)
			mut then_stmts := []Qasm3Stmt{}
			if after < src.len && src[after] == `{` {
				rb := find_matching_delim(src, after, `{`, `}`)!
				inner, inner_decls := parse_qasm3_block(src[after + 1..rb], limits, depth + 1)!
				if inner_decls.len > 0 {
					return error('vql.core: register declarations are not permitted inside if blocks')
				}
				then_stmts = inner.clone()
				pos = rb + 1
			} else {
				semi := src.index_after(';', after) or {
					return error('vql.core: missing ";" after single-statement if branch')
				}
				then_stmts = [parse_qasm3_simple_stmt(src[after..semi].trim_space())!]
				pos = semi + 1
			}
			mut else_stmts := []Qasm3Stmt{}
			else_pos := skip_ws(src, pos)
			if is_keyword_at(src, else_pos, 'else') {
				e_after := skip_ws(src, else_pos + 4)
				if e_after < src.len && src[e_after] == `{` {
					erb := find_matching_delim(src, e_after, `{`, `}`)!
					e_inner, e_decls := parse_qasm3_block(src[e_after + 1..erb], limits, depth + 1)!
					if e_decls.len > 0 {
						return error('vql.core: register declarations are not permitted inside else blocks')
					}
					else_stmts = e_inner.clone()
					pos = erb + 1
				} else {
					esemi := src.index_after(';', e_after) or {
						return error('vql.core: missing ";" after single-statement else branch')
					}
					else_stmts = [parse_qasm3_simple_stmt(src[e_after..esemi].trim_space())!]
					pos = esemi + 1
				}
			}
			stmts << Qasm3Stmt{
				kind:      .if_branch
				cond:      cond
				then_body: then_stmts
				else_body: else_stmts
			}
			continue
		}
		if is_keyword_at(src, pos, 'for') {
			lb := src.index_after('{', pos) or {
				return error('vql.core: expected "{" after OpenQASM 3.0 for loop header')
			}
			rb := find_matching_delim(src, lb, `{`, `}`)!
			spec := parse_qasm3_for_header(src[pos..lb].trim_space(), limits)!
			inner, inner_decls := parse_qasm3_block(src[lb + 1..rb], limits, depth + 1)!
			if inner_decls.len > 0 {
				return error('vql.core: register declarations are not permitted inside for loops')
			}
			stmts << Qasm3Stmt{
				kind:      .for_loop
				for_spec:  spec
				loop_body: inner
			}
			pos = rb + 1
			continue
		}
		semi := src.index_after(';', pos) or {
			return error('vql.core: missing ";" in OpenQASM 3.0 statement near "${src[pos..]}"')
		}
		stmt := src[pos..semi].trim_space()
		pos = semi + 1
		if stmt.len == 0 || stmt.starts_with('OPENQASM') || stmt.starts_with('include ') {
			continue
		}
		if stmt.starts_with('qreg ') || stmt.starts_with('creg ')
			|| stmt.starts_with('qubit') || stmt.starts_with('bit') {
			if depth > 0 {
				return error('vql.core: register declarations must appear at top level')
			}
			decls << stmt
			continue
		}
		stmts << parse_qasm3_simple_stmt(stmt)!
	}
	return stmts, decls
}

// parse_qasm3_program parses an OpenQASM 3.0 program with bounded `for` loops, `if`/`else` classical branches, and measurement statements.
pub fn parse_qasm3_program(src string, limits Qasm3Limits) !Qasm3Program {
	if limits.max_nesting_depth <= 0 || limits.max_loop_iterations <= 0 || limits.max_unrolled_ops <= 0 {
		return error('vql.core: Qasm3Limits fields must be positive')
	}
	cleaned := strip_qasm3_comments(src)!
	stmts, decls := parse_qasm3_block(cleaned, limits, 0)!

	mut qregs := map[string]QasmRegSpan{}
	mut cregs := map[string]QasmRegSpan{}
	mut q_order := []string{}
	mut c_order := []string{}
	mut total_qubits := 0
	mut total_clbits := 0

	for decl in decls {
		if decl.starts_with('qreg ') {
			name, size := parse_reg_decl_qasm2(decl)!
			if size <= 0 || name in qregs {
				return error('vql.core: invalid or duplicate quantum register "${name}"')
			}
			qregs[name] = QasmRegSpan{
				offset: total_qubits
				size:   size
			}
			q_order << name
			total_qubits += size
		} else if decl.starts_with('creg ') {
			name, size := parse_reg_decl_qasm2(decl)!
			if size <= 0 || name in cregs {
				return error('vql.core: invalid or duplicate classical register "${name}"')
			}
			cregs[name] = QasmRegSpan{
				offset: total_clbits
				size:   size
			}
			c_order << name
			total_clbits += size
		} else if decl.starts_with('qubit') {
			name, size := parse_reg_decl_qasm3(decl, 'qubit')!
			if size <= 0 || name in qregs {
				return error('vql.core: invalid or duplicate quantum register "${name}"')
			}
			qregs[name] = QasmRegSpan{
				offset: total_qubits
				size:   size
			}
			q_order << name
			total_qubits += size
		} else if decl.starts_with('bit') {
			name, size := parse_reg_decl_qasm3(decl, 'bit')!
			if size <= 0 || name in cregs {
				return error('vql.core: invalid or duplicate classical register "${name}"')
			}
			cregs[name] = QasmRegSpan{
				offset: total_clbits
				size:   size
			}
			c_order << name
			total_clbits += size
		}
	}
	if total_qubits <= 0 {
		return error('vql.core: OpenQASM 3.0 program defines no quantum registers')
	}
	return Qasm3Program{
		num_qubits: total_qubits
		num_clbits: total_clbits
		qregs:      qregs
		cregs:      cregs
		qreg_order: q_order
		creg_order: c_order
		stmts:      stmts
	}
}

fn (idx Qasm3Index) resolve(env map[string]int) !int {
	if !idx.is_var {
		return idx.offset
	}
	base := env[idx.var_name] or {
		return error('vql.core: unbound loop variable "${idx.var_name}"')
	}
	return base + idx.offset
}

fn (idx Qasm3Index) str() string {
	if !idx.is_var {
		return '${idx.offset}'
	}
	if idx.offset == 0 {
		return idx.var_name
	}
	if idx.offset > 0 {
		return '${idx.var_name} + ${idx.offset}'
	}
	return '${idx.var_name} - ${-idx.offset}'
}

fn format_stmts_qasm3(stmts []Qasm3Stmt, indent string, mut sb strings.Builder) {
	for s in stmts {
		match s.kind {
			.gate {
				mut pstr := ''
				if s.params.len > 0 {
					mut pparts := []string{cap: s.params.len}
					for p in s.params {
						pparts << '${p:.12g}'
					}
					pstr = '(${pparts.join(', ')})'
				}
				mut qparts := []string{cap: s.reg_args.len}
				for i in 0 .. s.reg_args.len {
					qparts << '${s.reg_args[i]}[${s.idx_args[i].str()}]'
				}
				sb.writeln('${indent}${s.gate_name}${pstr} ${qparts.join(', ')};')
			}
			.measure {
				sb.writeln('${indent}${s.cl_reg}[${s.cl_idx.str()}] = measure ${s.reg_args[0]}[${s.idx_args[0].str()}];')
			}
			.measure_all {
				sb.writeln('${indent}${s.cl_reg} = measure ${s.reg_args[0]};')
			}
			.reset {
				sb.writeln('${indent}reset ${s.reg_args[0]}[${s.idx_args[0].str()}];')
			}
			.barrier {
				if s.reg_args.len == 0 {
					sb.writeln('${indent}barrier;')
				} else {
					mut qparts := []string{cap: s.reg_args.len}
					for i in 0 .. s.reg_args.len {
						qparts << '${s.reg_args[i]}[${s.idx_args[i].str()}]'
					}
					sb.writeln('${indent}barrier ${qparts.join(', ')};')
				}
			}
			.if_branch {
				cond_str := if s.cond.has_idx {
					'${s.cond.reg_name}[${s.cond.index.str()}] == ${s.cond.expected}'
				} else {
					'${s.cond.reg_name} == ${s.cond.expected}'
				}
				prefix := if s.cond.negated { '!' } else { '' }
				sb.writeln('${indent}if (${prefix}(${cond_str})) {')
				format_stmts_qasm3(s.then_body, indent + '  ', mut sb)
				if s.else_body.len > 0 {
					sb.writeln('${indent}} else {')
					format_stmts_qasm3(s.else_body, indent + '  ', mut sb)
				}
				sb.writeln('${indent}}')
			}
			.for_loop {
				sp := s.for_spec
				sb.writeln('${indent}for int ${sp.var_name} in [${sp.start}:${sp.step}:${sp.end}] {')
				format_stmts_qasm3(s.loop_body, indent + '  ', mut sb)
				sb.writeln('${indent}}')
			}
		}
	}
}

// to_qasm3 formats the `Qasm3Program` back into OpenQASM 3.0 source text.
pub fn (p Qasm3Program) to_qasm3() string {
	mut sb := strings.new_builder(256)
	sb.writeln('OPENQASM 3.0;')
	sb.writeln('include "stdgates.inc";')
	for qname in p.qreg_order {
		span := p.qregs[qname]
		sb.writeln('qubit[${span.size}] ${qname};')
	}
	for cname in p.creg_order {
		span := p.cregs[cname]
		sb.writeln('bit[${span.size}] ${cname};')
	}
	format_stmts_qasm3(p.stmts, '', mut sb)
	return sb.str()
}

fn (p Qasm3Program) resolve_q(reg string, idx Qasm3Index, env map[string]int) !int {
	span := p.qregs[reg] or {
		return error('vql.core: unknown quantum register "${reg}"')
	}
	resolved := idx.resolve(env)!
	if resolved < 0 || resolved >= span.size {
		return error('vql.core: qubit index ${resolved} out of bounds for "${reg}"[${span.size}]')
	}
	return span.offset + resolved
}

fn (p Qasm3Program) resolve_c(reg string, idx Qasm3Index, env map[string]int) !int {
	span := p.cregs[reg] or {
		return error('vql.core: unknown classical register "${reg}"')
	}
	resolved := idx.resolve(env)!
	if resolved < 0 || resolved >= span.size {
		return error('vql.core: classical bit index ${resolved} out of bounds for "${reg}"[${span.size}]')
	}
	return span.offset + resolved
}

fn eval_qasm3_cond(p Qasm3Program, cond Qasm3Cond, clbits []u8, env map[string]int) !bool {
	span := p.cregs[cond.reg_name] or {
		return error('vql.core: unknown classical register "${cond.reg_name}" in if condition')
	}
	mut matched := false
	if cond.has_idx {
		idx := cond.index.resolve(env)!
		if idx < 0 || idx >= span.size {
			return error('vql.core: classical bit index ${idx} out of bounds for "${cond.reg_name}"[${span.size}]')
		}
		matched = int(clbits[span.offset + idx]) == cond.expected
	} else {
		mut reg_val := 0
		for b in 0 .. span.size {
			if b < 30 && clbits[span.offset + b] != 0 {
				reg_val |= 1 << b
			}
		}
		matched = reg_val == cond.expected
	}
	return if cond.negated { !matched } else { matched }
}

fn append_gate_stmt(mut c Circuit, name string, params []f64, qs []int) ! {
	match name {
		'id' {
			if qs.len != 1 || params.len != 0 {
				return error('vql.core: id requires 1 qubit and 0 parameters')
			}
			c.i(qs[0])!
		}
		'x' {
			if qs.len != 1 || params.len != 0 {
				return error('vql.core: x requires 1 qubit and 0 parameters')
			}
			c.x(qs[0])!
		}
		'y' {
			if qs.len != 1 || params.len != 0 {
				return error('vql.core: y requires 1 qubit and 0 parameters')
			}
			c.y(qs[0])!
		}
		'z' {
			if qs.len != 1 || params.len != 0 {
				return error('vql.core: z requires 1 qubit and 0 parameters')
			}
			c.z(qs[0])!
		}
		'h' {
			if qs.len != 1 || params.len != 0 {
				return error('vql.core: h requires 1 qubit and 0 parameters')
			}
			c.h(qs[0])!
		}
		's' {
			if qs.len != 1 || params.len != 0 {
				return error('vql.core: s requires 1 qubit and 0 parameters')
			}
			c.s(qs[0])!
		}
		'sdg' {
			if qs.len != 1 || params.len != 0 {
				return error('vql.core: sdg requires 1 qubit and 0 parameters')
			}
			c.sdg(qs[0])!
		}
		't' {
			if qs.len != 1 || params.len != 0 {
				return error('vql.core: t requires 1 qubit and 0 parameters')
			}
			c.t(qs[0])!
		}
		'tdg' {
			if qs.len != 1 || params.len != 0 {
				return error('vql.core: tdg requires 1 qubit and 0 parameters')
			}
			c.tdg(qs[0])!
		}
		'rx' {
			if qs.len != 1 || params.len != 1 {
				return error('vql.core: rx requires 1 qubit and 1 parameter')
			}
			c.rx(qs[0], params[0])!
		}
		'ry' {
			if qs.len != 1 || params.len != 1 {
				return error('vql.core: ry requires 1 qubit and 1 parameter')
			}
			c.ry(qs[0], params[0])!
		}
		'rz' {
			if qs.len != 1 || params.len != 1 {
				return error('vql.core: rz requires 1 qubit and 1 parameter')
			}
			c.rz(qs[0], params[0])!
		}
		'p', 'u1' {
			if qs.len != 1 || params.len != 1 {
				return error('vql.core: ${name} requires 1 qubit and 1 parameter')
			}
			c.phase(qs[0], params[0])!
		}
		'cx', 'cnot' {
			if qs.len != 2 || params.len != 0 {
				return error('vql.core: cx requires 2 qubits and 0 parameters')
			}
			c.cx(qs[0], qs[1])!
		}
		'cy' {
			if qs.len != 2 || params.len != 0 {
				return error('vql.core: cy requires 2 qubits and 0 parameters')
			}
			c.cy(qs[0], qs[1])!
		}
		'cz' {
			if qs.len != 2 || params.len != 0 {
				return error('vql.core: cz requires 2 qubits and 0 parameters')
			}
			c.cz(qs[0], qs[1])!
		}
		'swap' {
			if qs.len != 2 || params.len != 0 {
				return error('vql.core: swap requires 2 qubits and 0 parameters')
			}
			c.swap(qs[0], qs[1])!
		}
		'ccx' {
			if qs.len != 3 || params.len != 0 {
				return error('vql.core: ccx requires 3 qubits and 0 parameters')
			}
			c.ccx(qs[0], qs[1], qs[2])!
		}
		'crx' {
			if qs.len != 2 || params.len != 1 {
				return error('vql.core: crx requires 2 qubits and 1 parameter')
			}
			c.crx(qs[0], qs[1], params[0])!
		}
		'cry' {
			if qs.len != 2 || params.len != 1 {
				return error('vql.core: cry requires 2 qubits and 1 parameter')
			}
			c.cry(qs[0], qs[1], params[0])!
		}
		'crz' {
			if qs.len != 2 || params.len != 1 {
				return error('vql.core: crz requires 2 qubits and 1 parameter')
			}
			c.crz(qs[0], qs[1], params[0])!
		}
		else {
			return error('vql.core: unsupported OpenQASM 3.0 gate "${name}"')
		}
	}
}

fn (p Qasm3Program) flatten_stmts(stmts []Qasm3Stmt, allow_if bool, clbits []u8, env map[string]int, limits Qasm3Limits, mut circ Circuit) ! {
	for s in stmts {
		if circ.ops.len >= limits.max_unrolled_ops {
			return error('vql.core: unrolled OpenQASM 3.0 circuit exceeds max_unrolled_ops (${limits.max_unrolled_ops})')
		}
		match s.kind {
			.gate {
				mut qs := []int{cap: s.reg_args.len}
				for i in 0 .. s.reg_args.len {
					qs << p.resolve_q(s.reg_args[i], s.idx_args[i], env)!
				}
				append_gate_stmt(mut circ, s.gate_name, s.params, qs)!
			}
			.measure {
				q := p.resolve_q(s.reg_args[0], s.idx_args[0], env)!
				c := p.resolve_c(s.cl_reg, s.cl_idx, env)!
				circ.measure(q, c)!
			}
			.measure_all {
				qspan := p.qregs[s.reg_args[0]] or {
					return error('vql.core: unknown quantum register "${s.reg_args[0]}"')
				}
				cspan := p.cregs[s.cl_reg] or {
					return error('vql.core: unknown classical register "${s.cl_reg}"')
				}
				if qspan.size != cspan.size {
					return error('vql.core: measure register size mismatch (${qspan.size} vs ${cspan.size})')
				}
				for idx in 0 .. qspan.size {
					circ.measure(qspan.offset + idx, cspan.offset + idx)!
				}
			}
			.reset {
				q := p.resolve_q(s.reg_args[0], s.idx_args[0], env)!
				circ.reset(q)!
			}
			.barrier {
				mut qs := []int{cap: s.reg_args.len}
				for i in 0 .. s.reg_args.len {
					qs << p.resolve_q(s.reg_args[i], s.idx_args[i], env)!
				}
				circ.barrier(qs)!
			}
			.if_branch {
				if !allow_if {
					return error('vql.core: dynamic if/else requires classical bit evaluation (use flatten_with_clbits or execute_qasm3)')
				}
				cond_ok := eval_qasm3_cond(p, s.cond, clbits, env)!
				branch := if cond_ok { s.then_body } else { s.else_body }
				p.flatten_stmts(branch, allow_if, clbits, env, limits, mut circ)!
			}
			.for_loop {
				sp := s.for_spec
				if sp.var_name in env {
					return error('vql.core: shadowed loop variable "${sp.var_name}"')
				}
				mut next_env := env.clone()
				mut iters := 0
				mut val := sp.start
				for (sp.step > 0 && val <= sp.end) || (sp.step < 0 && val >= sp.end) {
					iters++
					if iters > limits.max_loop_iterations {
						return error('vql.core: OpenQASM 3.0 loop exceeded max_loop_iterations (${limits.max_loop_iterations})')
					}
					next_env[sp.var_name] = val
					p.flatten_stmts(s.loop_body, allow_if, clbits, next_env, limits, mut circ)!
					val += sp.step
				}
			}
		}
	}
}

// unroll_static expands bounded `for` loops in a `Qasm3Program` without dynamic `if` branches into a flat `Circuit`.
pub fn (p Qasm3Program) unroll_static(limits Qasm3Limits) !Circuit {
	mut circ := new_circuit(p.num_qubits, p.num_clbits)!
	p.flatten_stmts(p.stmts, false, []u8{}, map[string]int{}, limits, mut circ)!
	return circ
}

// flatten_with_clbits expands bounded `for` loops and resolves `if`/`else` branches against the provided classical bit array `clbits`.
pub fn (p Qasm3Program) flatten_with_clbits(clbits []u8, limits Qasm3Limits) !Circuit {
	if clbits.len != p.num_clbits {
		return error('vql.core: expected ${p.num_clbits} classical bits, got ${clbits.len}')
	}
	mut circ := new_circuit(p.num_qubits, p.num_clbits)!
	p.flatten_stmts(p.stmts, true, clbits, map[string]int{}, limits, mut circ)!
	return circ
}

struct Qasm3ExecCounter {
mut:
	count int
}

fn (p Qasm3Program) exec_stmts(stmts []Qasm3Stmt, mut clbits []u8, env map[string]int, limits Qasm3Limits, mut counter Qasm3ExecCounter, handler fn (Instruction, mut []u8) !) ! {
	for s in stmts {
		if counter.count >= limits.max_unrolled_ops {
			return error('vql.core: OpenQASM 3.0 dynamic execution exceeded max_unrolled_ops (${limits.max_unrolled_ops})')
		}
		match s.kind {
			.gate {
				mut qs := []int{cap: s.reg_args.len}
				for i in 0 .. s.reg_args.len {
					qs << p.resolve_q(s.reg_args[i], s.idx_args[i], env)!
				}
				mut tmp := new_circuit(p.num_qubits, p.num_clbits)!
				append_gate_stmt(mut tmp, s.gate_name, s.params, qs)!
				handler(tmp.ops[0], mut clbits)!
				counter.count++
			}
			.measure {
				q := p.resolve_q(s.reg_args[0], s.idx_args[0], env)!
				c := p.resolve_c(s.cl_reg, s.cl_idx, env)!
				handler(Instruction{
					kind:   .measure
					qubits: [q]
					clbits: [c]
				}, mut clbits)!
				counter.count++
			}
			.measure_all {
				qspan := p.qregs[s.reg_args[0]] or {
					return error('vql.core: unknown quantum register "${s.reg_args[0]}"')
				}
				cspan := p.cregs[s.cl_reg] or {
					return error('vql.core: unknown classical register "${s.cl_reg}"')
				}
				if qspan.size != cspan.size {
					return error('vql.core: measure register size mismatch (${qspan.size} vs ${cspan.size})')
				}
				for idx in 0 .. qspan.size {
					handler(Instruction{
						kind:   .measure
						qubits: [qspan.offset + idx]
						clbits: [cspan.offset + idx]
					}, mut clbits)!
					counter.count++
				}
			}
			.reset {
				q := p.resolve_q(s.reg_args[0], s.idx_args[0], env)!
				handler(Instruction{
					kind:   .reset
					qubits: [q]
				}, mut clbits)!
				counter.count++
			}
			.barrier {
				mut qs := []int{cap: s.reg_args.len}
				for i in 0 .. s.reg_args.len {
					qs << p.resolve_q(s.reg_args[i], s.idx_args[i], env)!
				}
				handler(Instruction{
					kind:   .barrier
					qubits: qs
				}, mut clbits)!
				counter.count++
			}
			.if_branch {
				cond_ok := eval_qasm3_cond(p, s.cond, clbits, env)!
				branch := if cond_ok { s.then_body } else { s.else_body }
				p.exec_stmts(branch, mut clbits, env, limits, mut counter, handler)!
			}
			.for_loop {
				sp := s.for_spec
				if sp.var_name in env {
					return error('vql.core: shadowed loop variable "${sp.var_name}"')
				}
				mut next_env := env.clone()
				mut iters := 0
				mut val := sp.start
				for (sp.step > 0 && val <= sp.end) || (sp.step < 0 && val >= sp.end) {
					iters++
					if iters > limits.max_loop_iterations {
						return error('vql.core: OpenQASM 3.0 loop exceeded max_loop_iterations (${limits.max_loop_iterations})')
					}
					next_env[sp.var_name] = val
					p.exec_stmts(s.loop_body, mut clbits, next_env, limits, mut counter, handler)!
					val += sp.step
				}
			}
		}
	}
}

// execute_qasm3 evaluates a parsed `Qasm3Program` dynamically step-by-step using `handler`, enabling mid-circuit measurement feed-forward.
pub fn (p Qasm3Program) execute_qasm3(limits Qasm3Limits, handler fn (Instruction, mut []u8) !) ![]u8 {
	mut clbits := []u8{len: p.num_clbits, init: u8(0)}
	mut counter := Qasm3ExecCounter{}
	p.exec_stmts(p.stmts, mut clbits, map[string]int{}, limits, mut counter, handler)!
	return clbits
}
