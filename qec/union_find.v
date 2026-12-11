module qec

// UfEdge represents a graph-like error mechanism connecting detectors `u` and `v`
// (where `v == boundary_node` denotes a boundary edge) and flipping `observables`.
pub struct UfEdge {
pub:
	u           int
	v           int
	observables []int
	qubit       int = -1
	pauli       Pauli
}

// UnionFindDecoder implements the $O(n \alpha(n))$ Delfosse-Nickerson Union-Find
// cluster-growth and spanning-forest peeling decoder on syndrome and DEM graphs.
pub struct UnionFindDecoder {
pub:
	num_detectors   int
	num_observables int
	boundary_node   int
	code_n          int
	edges           []UfEdge
	adj             [][]int
}

fn build_uf_adjacency(num_nodes int, edges []UfEdge) [][]int {
	mut adj := [][]int{len: num_nodes, init: []int{}}
	for e_idx, e in edges {
		adj[e.u] << e_idx
		if e.v != e.u {
			adj[e.v] << e_idx
		}
	}
	return adj
}

// new_union_find_decoder constructs a UnionFindDecoder from a graph-like DetectorErrorModel
// where every error mechanism flips 1 or 2 detectors.
pub fn new_union_find_decoder(dem DetectorErrorModel) !UnionFindDecoder {
	if dem.num_detectors <= 0 {
		return error('vql.qec: UnionFindDecoder requires at least 1 detector')
	}
	boundary := dem.num_detectors
	mut edges := []UfEdge{cap: dem.errors.len}
	for e in dem.errors {
		if e.detectors.len == 0 {
			continue
		}
		if e.detectors.len == 1 {
			edges << UfEdge{
				u:           e.detectors[0]
				v:           boundary
				observables: e.observables.clone()
			}
		} else if e.detectors.len == 2 {
			edges << UfEdge{
				u:           e.detectors[0]
				v:           e.detectors[1]
				observables: e.observables.clone()
			}
		} else {
			return error('vql.qec: UnionFindDecoder requires graph-like DEM edges (<= 2 detectors per error), got ${e.detectors.len}')
		}
	}
	adj := build_uf_adjacency(dem.num_detectors + 1, edges)
	return UnionFindDecoder{
		num_detectors:   dem.num_detectors
		num_observables: dem.num_observables
		boundary_node:   boundary
		code_n:          0
		edges:           edges
		adj:             adj
	}
}

fn build_code_uf_decoder(code StabilizerCode, err_op Pauli) !UnionFindDecoder {
	code.validate()!
	m := code.stabilizers.len
	boundary := m
	mut edges := []UfEdge{cap: code.n}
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
		edges << UfEdge{
			u:           u
			v:           v
			observables: obs
			qubit:       q
			pauli:       err_op
		}
	}
	adj := build_uf_adjacency(m + 1, edges)
	return UnionFindDecoder{
		num_detectors:   m
		num_observables: code.k
		boundary_node:   boundary
		code_n:          code.n
		edges:           edges
		adj:             adj
	}
}

// new_union_find_x_decoder builds an $O(n \alpha(n))$ Union-Find decoder for single-qubit X errors on `code`
// (such as `d=3, 5, 7` repetition and rotated surface codes).
pub fn new_union_find_x_decoder(code StabilizerCode) !UnionFindDecoder {
	return build_code_uf_decoder(code, .x)
}

// new_union_find_z_decoder builds an $O(n \alpha(n))$ Union-Find decoder for single-qubit Z errors on `code`.
pub fn new_union_find_z_decoder(code StabilizerCode) !UnionFindDecoder {
	return build_code_uf_decoder(code, .z)
}

@[direct_array_access]
fn uf_find(mut parent []int, x int) int {
	mut r := x
	for parent[r] != r {
		r = parent[r]
	}
	mut cur := x
	for cur != r {
		nxt := parent[cur]
		parent[cur] = r
		cur = nxt
	}
	return r
}

// decode_edges executes Union-Find cluster growth and spanning-forest peeling on `syndrome`,
// returning the indices of edges in `dec.edges` forming the recovery correction.
@[direct_array_access]
pub fn (dec UnionFindDecoder) decode_edges(syndrome []u8) ![]int {
	if syndrome.len != dec.num_detectors {
		return error('vql.qec: syndrome length ${syndrome.len} != num_detectors (${dec.num_detectors})')
	}
	m := dec.num_detectors
	total_nodes := m + 1
	boundary := dec.boundary_node

	mut parent := []int{len: total_nodes}
	mut size := []int{len: total_nodes, init: 1}
	mut parity := []u8{len: total_nodes, init: u8(0)}
	mut has_boundary := []bool{len: total_nodes, init: false}

	// Singly-linked active boundary vertex lists per cluster root (O(1) append on union)
	mut head := []int{len: total_nodes}
	mut tail := []int{len: total_nodes}
	mut next_v := []int{len: total_nodes, init: -1}

	mut odd_roots := []int{}
	for v in 0 .. total_nodes {
		parent[v] = v
		head[v] = v
		tail[v] = v
		if v < m {
			p := if syndrome[v] != 0 { u8(1) } else { u8(0) }
			parity[v] = p
			if p == 1 {
				odd_roots << v
			}
		} else {
			has_boundary[v] = true
		}
	}

	if odd_roots.len == 0 {
		return []int{}
	}

	mut edge_support := []u8{len: dec.edges.len, init: u8(0)}
	mut in_forest := []bool{len: dec.edges.len, init: false}
	mut root_stamp := []int{len: total_nodes, init: 0}
	mut stamp := 0

	mut active_roots := []int{}
	mut to_grow := []int{}
	mut fusion_edges := []int{}
	mut next_odd := []int{}

	for odd_roots.len > 0 {
		stamp++
		active_roots.clear()
		for candidate in odd_roots {
			r := uf_find(mut parent, candidate)
			if parity[r] == 1 && !has_boundary[r] && root_stamp[r] != stamp {
				root_stamp[r] = stamp
				active_roots << r
			}
		}
		if active_roots.len == 0 {
			break
		}

		to_grow.clear()
		for r in active_roots {
			// Prune internal/saturated vertices while collecting external unsaturated edges
			mut new_head := -1
			mut new_tail := -1
			mut cur := head[r]
			for cur != -1 {
				nxt := next_v[cur]
				next_v[cur] = -1
				mut keep_cur := false
				for e_idx in dec.adj[cur] {
					if edge_support[e_idx] < 2 {
						e := dec.edges[e_idx]
						other := if e.u == cur { e.v } else { e.u }
						if uf_find(mut parent, other) == r {
							edge_support[e_idx] = 2
						} else {
							keep_cur = true
							to_grow << e_idx
						}
					}
				}
				if keep_cur {
					if new_head == -1 {
						new_head = cur
						new_tail = cur
					} else {
						next_v[new_tail] = cur
						new_tail = cur
					}
				}
				cur = nxt
			}
			head[r] = new_head
			tail[r] = new_tail
		}

		if to_grow.len == 0 {
			return error('vql.qec: uncorrectable syndrome (odd cluster cannot reach partner or boundary)')
		}

		fusion_edges.clear()
		for e_idx in to_grow {
			if edge_support[e_idx] < 2 {
				edge_support[e_idx]++
				if edge_support[e_idx] == 2 {
					fusion_edges << e_idx
				}
			}
		}

		next_odd.clear()
		for e_idx in fusion_edges {
			e := dec.edges[e_idx]
			mut ru := uf_find(mut parent, e.u)
			mut rv := uf_find(mut parent, e.v)
			if ru != rv {
				in_forest[e_idx] = true
				if size[ru] < size[rv] {
					ru, rv = rv, ru
				}
				parent[rv] = ru
				size[ru] += size[rv]
				parity[ru] ^= parity[rv]
				has_boundary[ru] = has_boundary[ru] || has_boundary[rv]
				if head[rv] != -1 {
					if head[ru] == -1 {
						head[ru] = head[rv]
						tail[ru] = tail[rv]
					} else {
						next_v[tail[ru]] = head[rv]
						tail[ru] = tail[rv]
					}
					head[rv] = -1
					tail[rv] = -1
				}
				if parity[ru] == 1 && !has_boundary[ru] {
					next_odd << ru
				}
			}
		}
		for r in active_roots {
			rr := uf_find(mut parent, r)
			if parity[rr] == 1 && !has_boundary[rr] {
				next_odd << rr
			}
		}
		odd_roots = next_odd.clone()
	}

	// Phase 2: O(n) Spanning-Forest Peeling from leaves to roots / boundary
	mut deg := []int{len: total_nodes, init: 0}
	mut cur_parity := []u8{len: total_nodes, init: u8(0)}
	for v in 0 .. m {
		cur_parity[v] = if syndrome[v] != 0 { u8(1) } else { u8(0) }
	}
	for e_idx, active in in_forest {
		if active {
			e := dec.edges[e_idx]
			deg[e.u]++
			deg[e.v]++
		}
	}

	mut leaves := []int{}
	for v in 0 .. m {
		if deg[v] == 1 {
			leaves << v
		}
	}

	mut peeled := []bool{len: dec.edges.len, init: false}
	mut correction := []int{}
	mut head_idx := 0
	for head_idx < leaves.len {
		u := leaves[head_idx]
		head_idx++
		if u == boundary || deg[u] != 1 {
			continue
		}
		for e_idx in dec.adj[u] {
			if !in_forest[e_idx] || peeled[e_idx] {
				continue
			}
			peeled[e_idx] = true
			e := dec.edges[e_idx]
			w := if e.u == u { e.v } else { e.u }
			deg[u]--
			deg[w]--
			if cur_parity[u] == 1 {
				correction << e_idx
				cur_parity[u] = 0
				cur_parity[w] ^= 1
			}
			if w != boundary && deg[w] == 1 {
				leaves << w
			}
			break
		}
	}

	for v in 0 .. m {
		if cur_parity[v] != 0 {
			return error('vql.qec: peeling left non-zero residual parity at detector ${v}')
		}
	}
	return correction
}

// predict_observables decodes `syndrome` and returns the predicted logical observable flip vector.
pub fn (dec UnionFindDecoder) predict_observables(syndrome []u8) ![]u8 {
	corr := dec.decode_edges(syndrome)!
	mut obs := []u8{len: dec.num_observables, init: u8(0)}
	for e_idx in corr {
		for l in dec.edges[e_idx].observables {
			obs[l] ^= u8(1)
		}
	}
	return obs
}

// decode_pauli decodes `syndrome` into a PauliString recovery operator when built from a StabilizerCode.
pub fn (dec UnionFindDecoder) decode_pauli(syndrome []u8) !PauliString {
	if dec.code_n <= 0 {
		return error('vql.qec: decode_pauli requires a code-backed UnionFindDecoder')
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

// decode_dem_batch decodes all shots in `batch` and returns the post-decoding logical failure rate.
pub fn (dec UnionFindDecoder) decode_dem_batch(batch DemSampleResult) !f64 {
	if batch.num_detectors != dec.num_detectors {
		return error('vql.qec: batch num_detectors (${batch.num_detectors}) != decoder (${dec.num_detectors})')
	}
	if batch.num_observables != dec.num_observables {
		return error('vql.qec: batch num_observables (${batch.num_observables}) != decoder (${dec.num_observables})')
	}
	mut failures := 0
	for s in 0 .. batch.shots {
		syn := batch.detector_syndrome(s)!
		pred := dec.predict_observables(syn)!
		actual := batch.observable_flips(s)!
		for l in 0 .. dec.num_observables {
			if pred[l] != actual[l] {
				failures++
				break
			}
		}
	}
	return f64(failures) / f64(batch.shots)
}
