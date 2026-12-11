module qec

import math

// MwpmEdge is one weighted error mechanism in the matching graph, connecting
// detectors `u` and `v` (`v == boundary_node` for a boundary edge) and flipping
// `observables`.
pub struct MwpmEdge {
pub:
	u           int
	v           int
	weight      f64
	observables []int
	qubit       int = -1
	pauli       Pauli
}

// MwpmDecoder is a minimum-weight perfect matching decoder over a graph-like
// detector error model (or a stabilizer code's single-qubit error graph). It
// finds a shortest-path metric between the defects of a syndrome and pairs
// them with a minimum-weight perfect matching, then applies the edges along
// the matched paths as the recovery.
pub struct MwpmDecoder {
pub:
	num_detectors   int
	num_observables int
	boundary_node   int
	code_n          int
	edges           []MwpmEdge
	adj             [][]int
}

fn build_mwpm_adjacency(num_nodes int, edges []MwpmEdge) [][]int {
	mut adj := [][]int{len: num_nodes, init: []int{}}
	for e_idx, e in edges {
		adj[e.u] << e_idx
		if e.v != e.u {
			adj[e.v] << e_idx
		}
	}
	return adj
}

// error_weight converts an error probability into a non-negative matching
// weight. Probabilities at or above one half are clamped to zero weight, which
// keeps the detector graph metric usable with Dijkstra while preserving order
// for all physically meaningful (p < 0.5) mechanisms.
fn error_weight(prob f64) f64 {
	p := math.max(1e-12, math.min(1.0 - 1e-12, prob))
	return math.max(0, math.log((1.0 - p) / p))
}

// new_mwpm_decoder constructs an MwpmDecoder from a graph-like
// DetectorErrorModel where every error mechanism flips 1 or 2 detectors.
pub fn new_mwpm_decoder(dem DetectorErrorModel) !MwpmDecoder {
	if dem.num_detectors <= 0 {
		return error('vql.qec: MwpmDecoder requires at least 1 detector')
	}
	boundary := dem.num_detectors
	mut edges := []MwpmEdge{cap: dem.errors.len}
	for e in dem.errors {
		if math.is_nan(e.prob) || e.prob < 0.0 || e.prob > 1.0 {
			return error('vql.qec: DEM error probability must be in [0, 1], got ${e.prob}')
		}
		for d in e.detectors {
			if d < 0 || d >= dem.num_detectors {
				return error('vql.qec: DEM detector index ${d} out of range [0, ${dem.num_detectors})')
			}
		}
		for l in e.observables {
			if l < 0 || l >= dem.num_observables {
				return error('vql.qec: DEM observable index ${l} out of range [0, ${dem.num_observables})')
			}
		}
		if e.detectors.len == 0 || e.prob <= 0.0 {
			continue
		}
		if e.detectors.len == 1 {
			edges << MwpmEdge{
				u:           e.detectors[0]
				v:           boundary
				weight:      error_weight(e.prob)
				observables: e.observables.clone()
			}
		} else if e.detectors.len == 2 {
			edges << MwpmEdge{
				u:           e.detectors[0]
				v:           e.detectors[1]
				weight:      error_weight(e.prob)
				observables: e.observables.clone()
			}
		} else {
			return error('vql.qec: MwpmDecoder requires graph-like DEM edges (<= 2 detectors per error), got ${e.detectors.len}')
		}
	}
	adj := build_mwpm_adjacency(dem.num_detectors + 1, edges)
	return MwpmDecoder{
		num_detectors:   dem.num_detectors
		num_observables: dem.num_observables
		boundary_node:   boundary
		code_n:          0
		edges:           edges
		adj:             adj
	}
}

fn build_code_mwpm_decoder(code StabilizerCode, err_op Pauli) !MwpmDecoder {
	code.validate()!
	m := code.stabilizers.len
	boundary := m
	mut edges := []MwpmEdge{cap: code.n}
	for q in 0 .. code.n {
		err_p := pauli_single(code.n, q, err_op)!
		mut dets := []int{}
		for s_idx, stab in code.stabilizers {
			if !(err_p.commutes_with(stab)!) {
				dets << s_idx
			}
		}
		if dets.len == 0 {
			continue
		}
		if dets.len > 2 {
			return error('vql.qec: stabilizer code "${code.name}" qubit ${q} flips ${dets.len} stabilizers under ${err_op} (not graph-like)')
		}
		mut obs := []int{}
		if err_op == .x {
			for l_idx, lz in code.logical_z {
				if !(err_p.commutes_with(lz)!) {
					obs << l_idx
				}
			}
		} else {
			for l_idx, lx in code.logical_x {
				if !(err_p.commutes_with(lx)!) {
					obs << l_idx
				}
			}
		}
		u := dets[0]
		v := if dets.len == 2 { dets[1] } else { boundary }
		edges << MwpmEdge{
			u:           u
			v:           v
			weight:      1.0
			observables: obs
			qubit:       q
			pauli:       err_op
		}
	}
	adj := build_mwpm_adjacency(m + 1, edges)
	return MwpmDecoder{
		num_detectors:   m
		num_observables: code.k
		boundary_node:   boundary
		code_n:          code.n
		edges:           edges
		adj:             adj
	}
}

// new_mwpm_x_decoder builds an MWPM decoder for single-qubit X errors on
// `code` (such as `d=3, 5, 7` repetition and rotated surface codes). Every
// error mechanism has unit weight, so the matching minimizes the number of
// error mechanisms.
pub fn new_mwpm_x_decoder(code StabilizerCode) !MwpmDecoder {
	return build_code_mwpm_decoder(code, .x)
}

// new_mwpm_z_decoder builds an MWPM decoder for single-qubit Z errors on
// `code`, with unit weight per error mechanism.
pub fn new_mwpm_z_decoder(code StabilizerCode) !MwpmDecoder {
	return build_code_mwpm_decoder(code, .z)
}

// shortest_paths runs Dijkstra over the matching graph from `source`,
// returning per-node distances and the edge index used to reach each node.
fn (dec MwpmDecoder) shortest_paths(source int) ([]f64, []int) {
	total := dec.num_detectors + 1
	inf := f64(1e100)
	mut dist := []f64{len: total, init: inf}
	mut prev := []int{len: total, init: -1}
	mut done := []bool{len: total}
	dist[source] = 0
	for _ in 0 .. total {
		mut u := -1
		mut best := inf
		for v in 0 .. total {
			if !done[v] && dist[v] < best {
				best = dist[v]
				u = v
			}
		}
		if u == -1 {
			break
		}
		done[u] = true
		for e_idx in dec.adj[u] {
			e := dec.edges[e_idx]
			w := if e.u == u { e.v } else { e.u }
			if done[w] {
				continue
			}
			nd := dist[u] + e.weight
			if nd < dist[w] {
				dist[w] = nd
				prev[w] = e_idx
			}
		}
	}
	return dist, prev
}

// path_edges reconstructs the edge indices along the shortest path from
// `source` to `target` using the predecessor array from `shortest_paths`.
fn (dec MwpmDecoder) path_edges(prev []int, source int, target int) ![]int {
	mut out := []int{}
	mut cur := target
	mut guard := 0
	for cur != source {
		guard++
		if guard > prev.len {
			return error('vql.qec: shortest-path reconstruction did not reach its source')
		}
		e_idx := prev[cur]
		if e_idx == -1 {
			return error('vql.qec: detector ${target} is unreachable from detector ${source}')
		}
		out << e_idx
		e := dec.edges[e_idx]
		cur = if e.u == cur { e.v } else { e.u }
	}
	return out
}

// decode_edges decodes `syndrome`, returning the indices of edges in
// `dec.edges` forming the minimum-weight recovery. It fails when the syndrome
// is uncorrectable or the correction does not reproduce the syndrome.
pub fn (dec MwpmDecoder) decode_edges(syndrome []u8) ![]int {
	if syndrome.len != dec.num_detectors {
		return error('vql.qec: syndrome length ${syndrome.len} != num_detectors (${dec.num_detectors})')
	}
	mut defects := []int{}
	for i in 0 .. syndrome.len {
		if syndrome[i] != 0 {
			defects << i
		}
	}
	if defects.len == 0 {
		return []int{}
	}
	k := defects.len
	inf := f64(1e100)
	mut dists := [][]f64{cap: k}
	mut prevs := [][]int{cap: k}
	for d in defects {
		dist, prev := dec.shortest_paths(d)
		dists << dist
		prevs << prev
	}
	mut max_finite := f64(0.0)
	mut any_boundary := false
	for i in 0 .. k {
		for j in i + 1 .. k {
			d := dists[i][defects[j]]
			if d < inf / 2 && d > max_finite {
				max_finite = d
			}
		}
		db := dists[i][dec.boundary_node]
		if db < inf / 2 {
			any_boundary = true
			if db > max_finite {
				max_finite = db
			}
		}
	}
	if !any_boundary && k % 2 != 0 {
		return error('vql.qec: uncorrectable syndrome: odd number of defects (${k}) with no path to the boundary')
	}
	// Use a bounded big-M sentinel for unreachable pairs so `maxcost - cost`
	// retains full IEEE-754 precision on finite weights even on boundaryless
	// (e.g. periodic/toric) or disconnected detector graphs.
	big_m := (f64(k) + 1.0) * math.max(1.0, max_finite) + 1.0
	total := if any_boundary { 2 * k } else { k }
	// Defect-to-defect costs come from the shortest-path metric; when any
	// defect can reach the boundary, add `k` interchangeable boundary copies
	// with zero mutual cost so any even/odd subset of defects may pair with
	// the boundary.
	mut cost := [][]f64{len: total, init: []f64{len: total, init: big_m}}
	for i in 0 .. total {
		cost[i][i] = 0
	}
	for i in 0 .. k {
		for j in i + 1 .. k {
			d := dists[i][defects[j]]
			c_ij := if d < inf / 2 { d } else { big_m }
			cost[i][j] = c_ij
			cost[j][i] = c_ij
		}
		if any_boundary {
			db := dists[i][dec.boundary_node]
			c_ib := if db < inf / 2 { db } else { big_m }
			for c in k .. total {
				cost[i][c] = c_ib
				cost[c][i] = c_ib
			}
		}
	}
	if any_boundary {
		for c1 in k .. total {
			for c2 in c1 + 1 .. total {
				cost[c1][c2] = 0
				cost[c2][c1] = 0
			}
		}
	}
	mate := min_weight_perfect_matching(total, cost)!
	mut parity := []u8{len: dec.edges.len}
	for i in 0 .. k {
		target := mate[i]
		if target < i {
			continue
		}
		if target < k {
			d := dists[i][defects[target]]
			if d >= inf / 2 {
				return error('vql.qec: uncorrectable syndrome: no path between detectors ${defects[i]} and ${defects[target]}')
			}
			for e_idx in dec.path_edges(prevs[i], defects[i], defects[target])! {
				parity[e_idx] ^= u8(1)
			}
		} else {
			d := dists[i][dec.boundary_node]
			if d >= inf / 2 {
				return error('vql.qec: uncorrectable syndrome: detector ${defects[i]} cannot reach the boundary')
			}
			for e_idx in dec.path_edges(prevs[i], defects[i], dec.boundary_node)! {
				parity[e_idx] ^= u8(1)
			}
		}
	}
	mut correction := []int{}
	for e_idx, p in parity {
		if p != 0 {
			correction << e_idx
		}
	}
	mut residual := []u8{len: dec.num_detectors}
	for e_idx in correction {
		e := dec.edges[e_idx]
		residual[e.u] ^= u8(1)
		if e.v != dec.boundary_node {
			residual[e.v] ^= u8(1)
		}
	}
	for i, r in residual {
		expected := if syndrome[i] != 0 { u8(1) } else { u8(0) }
		if r != expected {
			return error('vql.qec: MWPM correction does not reproduce the syndrome at detector ${i}')
		}
	}
	return correction
}

// predict_observables decodes `syndrome` and returns the predicted logical
// observable flip vector.
pub fn (dec MwpmDecoder) predict_observables(syndrome []u8) ![]u8 {
	corr := dec.decode_edges(syndrome)!
	mut obs := []u8{len: dec.num_observables, init: u8(0)}
	for e_idx in corr {
		for l in dec.edges[e_idx].observables {
			obs[l] ^= u8(1)
		}
	}
	return obs
}

// decode_pauli decodes `syndrome` into a PauliString recovery operator when
// built from a StabilizerCode.
pub fn (dec MwpmDecoder) decode_pauli(syndrome []u8) !PauliString {
	if dec.code_n <= 0 {
		return error('vql.qec: decode_pauli requires a code-backed MwpmDecoder')
	}
	corr := dec.decode_edges(syndrome)!
	mut rec := pauli_identity(dec.code_n)!
	for e_idx in corr {
		e := dec.edges[e_idx]
		if e.qubit >= 0 && e.pauli != .i {
			cur := rec.get(e.qubit)!
			if cur == .i {
				rec.set(e.qubit, e.pauli)!
			} else if cur == e.pauli {
				rec.set(e.qubit, .i)!
			} else {
				rec.set(e.qubit, .y)!
			}
		}
	}
	return rec
}

// decode_dem_batch decodes all shots in `batch` and returns the post-decoding
// logical failure rate.
pub fn (dec MwpmDecoder) decode_dem_batch(batch DemSampleResult) !f64 {
	if batch.num_detectors != dec.num_detectors {
		return error('vql.qec: batch num_detectors (${batch.num_detectors}) != decoder (${dec.num_detectors})')
	}
	if batch.num_observables != dec.num_observables {
		return error('vql.qec: batch num_observables (${batch.num_observables}) != decoder (${dec.num_observables})')
	}
	if batch.shots <= 0 {
		return error('vql.qec: decode_dem_batch requires at least 1 shot, got ${batch.shots}')
	}
	mut failures := 0
	for shot in 0 .. batch.shots {
		syn := batch.detector_syndrome(shot)!
		pred := dec.predict_observables(syn)!
		actual := batch.observable_flips(shot)!
		for l in 0 .. dec.num_observables {
			if pred[l] != actual[l] {
				failures++
				break
			}
		}
	}
	return f64(failures) / f64(batch.shots)
}
