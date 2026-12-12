module qec

import math

// ---------------------------------------------------------------------------
// Primal-dual blossom algorithm for maximum-weight general matching.
//
// The algorithm is Edmonds' blossom method combined with the primal-dual
// scheme for weighted matching, as described in:
//   Zvi Galil, "Efficient Algorithms for Finding Maximum Matching in Graphs",
//   ACM Computing Surveys 18(1), 1986.
//
// The bookkeeping follows NetworkX's BSD-3-Clause `max_weight_matching`
// (networkx/algorithms/matching.py, v3.7) as an algorithmic reference; this
// file is an independent V implementation of the same algorithm.
// ---------------------------------------------------------------------------

// Blossom is a non-trivial blossom or sub-blossom in the blossom forest.
// `childs` lists sub-blossoms starting at the base and going round the
// blossom, and `edges[i]` connects `childs[i]` with the next child.
struct Blossom {
mut:
	childs        []int
	edges         [][2]int
	mybestedges   [][2]int
	has_bestedges bool
	deleted       bool
}

// MwMatching holds the primal-dual state of one weighted matching run.
// Vertices use ids `0..n`; blossoms use ids `n..n+blossoms.len` and keep
// their own entries in the parallel state arrays.
struct MwMatching {
mut:
	n              int
	w              [][]f64
	maxcardinality bool
	mate           []int
	label          []int
	labeledge_v    []int
	labeledge_w    []int
	inblossom      []int
	blossomparent  []int
	blossombase    []int
	bestedge_v     []int
	bestedge_w     []int
	dualvar        []f64
	blossomdual    []f64
	allowed        [][]bool
	blossoms       []Blossom
	queue          []int
	maxweight      f64
	tol            f64
}

fn new_mwmatching(n int, w [][]f64, maxcardinality bool) MwMatching {
	mut mate := []int{len: n, init: -1}
	mut inblossom := []int{len: n}
	mut blossombase := []int{len: n}
	for v in 0 .. n {
		inblossom[v] = v
		blossombase[v] = v
	}
	return MwMatching{
		n:              n
		w:              w
		maxcardinality: maxcardinality
		mate:           mate
		label:          []int{len: n}
		labeledge_v:    []int{len: n, init: -1}
		labeledge_w:    []int{len: n, init: -1}
		inblossom:      inblossom
		blossomparent:  []int{len: n, init: -1}
		blossombase:    blossombase
		bestedge_v:     []int{len: n, init: -1}
		bestedge_w:     []int{len: n, init: -1}
		dualvar:        []f64{len: n}
		blossomdual:    []f64{len: n}
		allowed:        [][]bool{len: n, init: []bool{len: n}}
	}
}

fn (s &MwMatching) active(b int) bool {
	if b < s.n {
		return true
	}
	return !s.blossoms[b - s.n].deleted
}

fn (s &MwMatching) child_count(b int) int {
	return s.blossoms[b - s.n].childs.len
}

fn (s &MwMatching) child_at(b int, i int) int {
	c := s.blossoms[b - s.n].childs
	j := if i < 0 { i + c.len } else { i }
	return c[j]
}

fn (s &MwMatching) child_index(b int, t int) int {
	return s.blossoms[b - s.n].childs.index(t)
}

fn (s &MwMatching) edge_at(b int, i int) [2]int {
	e := s.blossoms[b - s.n].edges
	j := if i < 0 { i + e.len } else { i }
	return e[j]
}

fn (s &MwMatching) leaves(b int) []int {
	mut out := []int{}
	mut stack := s.blossoms[b - s.n].childs.clone()
	for stack.len > 0 {
		t := stack.pop()
		if t >= s.n {
			stack << s.blossoms[t - s.n].childs
		} else {
			out << t
		}
	}
	return out
}

fn (s &MwMatching) slack(v int, w int) f64 {
	return s.dualvar[v] + s.dualvar[w] - 2 * s.w[v][w]
}

fn (mut s MwMatching) enqueue_leaves(b int) {
	if b < s.n {
		s.queue << b
		return
	}
	for v in s.leaves(b) {
		s.queue << v
	}
}

// assign_label labels the top-level blossom containing w with t, reached
// through an edge from v (-1 when w is a free root).
fn (mut s MwMatching) assign_label(w int, t int, v int) {
	b := s.inblossom[w]
	assert s.label[w] == 0 && s.label[b] == 0
	s.label[w] = t
	s.label[b] = t
	if v == -1 {
		s.labeledge_v[w] = -1
		s.labeledge_w[w] = -1
		s.labeledge_v[b] = -1
		s.labeledge_w[b] = -1
	} else {
		s.labeledge_v[w] = v
		s.labeledge_w[w] = w
		s.labeledge_v[b] = v
		s.labeledge_w[b] = w
	}
	s.bestedge_v[w] = -1
	s.bestedge_w[w] = -1
	s.bestedge_v[b] = -1
	s.bestedge_w[b] = -1
	if t == 1 {
		s.enqueue_leaves(b)
	} else if t == 2 {
		base := s.blossombase[b]
		s.assign_label(s.mate[base], 1, base)
	}
}

// scan_blossom traces back from v and w looking for a common S-blossom
// ancestor. It returns the base of the new blossom, or -1 when the two paths
// meet through an augmenting path instead.
fn (mut s MwMatching) scan_blossom(v_ int, w_ int) int {
	mut v := v_
	mut w := w_
	mut path := []int{}
	mut base := -1
	for v != -1 {
		b := s.inblossom[v]
		if s.label[b] & 4 != 0 {
			base = s.blossombase[b]
			break
		}
		assert s.label[b] == 1
		path << b
		s.label[b] = 5
		if s.labeledge_v[b] == -1 {
			assert s.mate[s.blossombase[b]] == -1
			v = -1
		} else {
			assert s.labeledge_v[b] == s.mate[s.blossombase[b]]
			v = s.labeledge_v[b]
			b2 := s.inblossom[v]
			assert s.label[b2] == 2
			v = s.labeledge_v[b2]
		}
		if w != -1 {
			t := v
			v = w
			w = t
		}
	}
	for b in path {
		s.label[b] = 1
	}
	return base
}

// add_blossom contracts the odd alternating cycle through v and w into a new
// S-blossom with base `base`.
fn (mut s MwMatching) add_blossom(base int, v_ int, w_ int) {
	mut v := v_
	mut w := w_
	bb := s.inblossom[base]
	mut bv := s.inblossom[v]
	mut bw := s.inblossom[w]
	b := s.n + s.blossoms.len
	s.blossoms << Blossom{}
	s.label << 0
	s.labeledge_v << -1
	s.labeledge_w << -1
	s.blossomparent << -1
	s.blossombase << base
	s.bestedge_v << -1
	s.bestedge_w << -1
	s.blossomdual << 0
	s.blossomparent[bb] = b
	mut path := []int{}
	mut edgs := [][2]int{cap: 8}
	edgs << [v, w]!
	for bv != bb {
		s.blossomparent[bv] = b
		path << bv
		edgs << [s.labeledge_v[bv], s.labeledge_w[bv]]!
		assert s.label[bv] == 2 || (s.label[bv] == 1
			&& s.labeledge_v[bv] == s.mate[s.blossombase[bv]])
		v = s.labeledge_v[bv]
		bv = s.inblossom[v]
	}
	path << bb
	path.reverse_in_place()
	edgs.reverse_in_place()
	for bw != bb {
		s.blossomparent[bw] = b
		path << bw
		edgs << [s.labeledge_w[bw], s.labeledge_v[bw]]!
		assert s.label[bw] == 2 || (s.label[bw] == 1
			&& s.labeledge_v[bw] == s.mate[s.blossombase[bw]])
		w = s.labeledge_v[bw]
		bw = s.inblossom[w]
	}
	s.blossoms[b - s.n].childs = path
	s.blossoms[b - s.n].edges = edgs
	assert s.label[bb] == 1
	s.label[b] = 1
	s.labeledge_v[b] = s.labeledge_v[bb]
	s.labeledge_w[b] = s.labeledge_w[bb]
	// Relabel the vertices of the new blossom.
	for leaf in s.leaves(b) {
		if s.label[s.inblossom[leaf]] == 2 {
			s.queue << leaf
		}
		s.inblossom[leaf] = b
	}
	// Compute the least-slack edges to neighboring S-blossoms.
	mut bestedgeto := []int{}
	mut bestedge_val := map[int][2]int{}
	for pbv in path {
		mut nblist := [][2]int{}
		if pbv >= s.n {
			if s.blossoms[pbv - s.n].has_bestedges {
				nblist = s.blossoms[pbv - s.n].mybestedges
				s.blossoms[pbv - s.n].has_bestedges = false
			} else {
				for leaf in s.leaves(pbv) {
					for j in 0 .. s.n {
						if leaf != j {
							nblist << [leaf, j]!
						}
					}
				}
			}
		} else {
			for j in 0 .. s.n {
				if pbv != j {
					nblist << [pbv, j]!
				}
			}
		}
		for k in nblist {
			mut i := k[0]
			mut j := k[1]
			if s.inblossom[j] == b {
				i, j = j, i
			}
			bj := s.inblossom[j]
			if bj != b && s.label[bj] == 1 {
				mut better := false
				if bj !in bestedge_val {
					better = true
					bestedgeto << bj
				} else {
					cur := bestedge_val[bj]
					if s.slack(i, j) < s.slack(cur[0], cur[1]) {
						better = true
					}
				}
				if better {
					bestedge_val[bj] = [i, j]!
				}
			}
		}
		s.bestedge_v[pbv] = -1
		s.bestedge_w[pbv] = -1
	}
	for bj in bestedgeto {
		s.blossoms[b - s.n].mybestedges << bestedge_val[bj]
	}
	s.blossoms[b - s.n].has_bestedges = true
	mut mybestedge := [-1, -1]!
	mut mybestslack := f64(0)
	for k in s.blossoms[b - s.n].mybestedges {
		kslack := s.slack(k[0], k[1])
		if mybestedge[0] == -1 || kslack < mybestslack {
			mybestedge = k
			mybestslack = kslack
		}
	}
	if mybestedge[0] != -1 {
		s.bestedge_v[b] = mybestedge[0]
		s.bestedge_w[b] = mybestedge[1]
	}
}

// expand_blossom turns b's sub-blossoms back into top-level blossoms. Before
// the end of a stage, a T-blossom's sub-blossoms are relabeled along the path
// from the entry sub-blossom back to the base.
fn (mut s MwMatching) expand_blossom(b int, endstage bool) {
	childs := s.blossoms[b - s.n].childs.clone()
	for ch in childs {
		s.blossomparent[ch] = -1
		if ch >= s.n {
			if endstage && s.blossomdual[ch] <= s.tol {
				s.expand_blossom(ch, endstage)
			} else {
				for leaf in s.leaves(ch) {
					s.inblossom[leaf] = ch
				}
			}
		} else {
			s.inblossom[ch] = ch
		}
	}
	if !endstage && s.label[b] == 2 {
		entrychild := s.inblossom[s.labeledge_w[b]]
		mut j := s.child_index(b, entrychild)
		mut jstep := -1
		if j & 1 != 0 {
			j -= s.child_count(b)
			jstep = 1
		}
		mut v := s.labeledge_v[b]
		mut w := s.labeledge_w[b]
		for j != 0 {
			mut p := 0
			mut q := 0
			if jstep == 1 {
				e := s.edge_at(b, j)
				p = e[0]
				q = e[1]
			} else {
				e := s.edge_at(b, j - 1)
				q = e[0]
				p = e[1]
			}
			s.label[w] = 0
			s.label[q] = 0
			s.assign_label(w, 2, v)
			s.allowed[p][q] = true
			s.allowed[q][p] = true
			j += jstep
			if jstep == 1 {
				e := s.edge_at(b, j)
				v = e[0]
				w = e[1]
			} else {
				e := s.edge_at(b, j - 1)
				w = e[0]
				v = e[1]
			}
			s.allowed[v][w] = true
			s.allowed[w][v] = true
			j += jstep
		}
		bw := s.child_at(b, j)
		s.label[w] = 2
		s.label[bw] = 2
		s.labeledge_v[w] = v
		s.labeledge_w[w] = w
		s.labeledge_v[bw] = v
		s.labeledge_w[bw] = w
		s.bestedge_v[bw] = -1
		s.bestedge_w[bw] = -1
		j += jstep
		for s.child_at(b, j) != entrychild {
			bv := s.child_at(b, j)
			if s.label[bv] == 1 {
				j += jstep
				continue
			}
			mut v2 := -1
			if bv >= s.n {
				for leaf in s.leaves(bv) {
					if s.label[leaf] != 0 {
						v2 = leaf
						break
					}
				}
			} else {
				v2 = bv
			}
			if v2 != -1 && s.label[v2] != 0 {
				assert s.label[v2] == 2
				assert s.inblossom[v2] == bv
				s.label[v2] = 0
				s.label[s.mate[s.blossombase[bv]]] = 0
				s.assign_label(v2, 2, s.labeledge_v[v2])
			}
			j += jstep
		}
	}
	s.label[b] = 0
	s.labeledge_v[b] = -1
	s.labeledge_w[b] = -1
	s.bestedge_v[b] = -1
	s.bestedge_w[b] = -1
	s.blossomparent[b] = -2
	s.blossomdual[b] = 0
	s.blossoms[b - s.n].deleted = true
}

// augment_blossom swaps matched and unmatched edges along the alternating
// path between v and b's base, rotating b so that v becomes the new base.
fn (mut s MwMatching) augment_blossom(b int, v int) {
	mut t := v
	for s.blossomparent[t] != b {
		t = s.blossomparent[t]
	}
	if t >= s.n {
		s.augment_blossom(t, v)
	}
	mut i := s.child_index(b, t)
	mut j := i
	mut jstep := -1
	if i & 1 != 0 {
		j -= s.child_count(b)
		jstep = 1
	}
	for j != 0 {
		j += jstep
		t = s.child_at(b, j)
		mut w := 0
		mut x := 0
		if jstep == 1 {
			e := s.edge_at(b, j)
			w = e[0]
			x = e[1]
		} else {
			e := s.edge_at(b, j - 1)
			x = e[0]
			w = e[1]
		}
		if t >= s.n {
			s.augment_blossom(t, w)
		}
		j += jstep
		t = s.child_at(b, j)
		if t >= s.n {
			s.augment_blossom(t, x)
		}
		s.mate[w] = x
		s.mate[x] = w
	}
	childs := s.blossoms[b - s.n].childs
	mut rotated_childs := childs[i..].clone()
	rotated_childs << childs[..i]
	s.blossoms[b - s.n].childs = rotated_childs
	edges := s.blossoms[b - s.n].edges
	mut rotated_edges := edges[i..].clone()
	rotated_edges << edges[..i]
	s.blossoms[b - s.n].edges = rotated_edges
	s.blossombase[b] = s.blossombase[s.blossoms[b - s.n].childs[0]]
	assert s.blossombase[b] == v
}

// augment_matching flips matched/unmatched edges along the augmenting path
// between the two single S-vertices v and w.
fn (mut s MwMatching) augment_matching(v_ int, w_ int) {
	mut pair_v := v_
	mut pair_w := w_
	for step in 0 .. 2 {
		mut sv := pair_v
		mut jv := pair_w
		for {
			bs := s.inblossom[sv]
			assert s.label[bs] == 1
			assert (s.labeledge_v[bs] == -1 && s.mate[s.blossombase[bs]] == -1)
				|| s.labeledge_v[bs] == s.mate[s.blossombase[bs]]
			if bs >= s.n {
				s.augment_blossom(bs, sv)
			}
			s.mate[sv] = jv
			if s.labeledge_v[bs] == -1 {
				break
			}
			t := s.labeledge_v[bs]
			bt := s.inblossom[t]
			assert s.label[bt] == 2
			sv = s.labeledge_v[bt]
			jv = s.labeledge_w[bt]
			assert s.blossombase[bt] == t
			if bt >= s.n {
				s.augment_blossom(bt, jv)
			}
			s.mate[jv] = sv
		}
		if step == 0 {
			pair_v, pair_w = pair_w, pair_v
		}
	}
}

// verify_optimum checks the primal-dual optimality conditions. Asserts are
// compiled out in production builds.
fn (s &MwMatching) verify_optimum() {
	// Keep the optimality check meaningful at every weight scale: an absolute
	// floor would be far larger than every slack when maxweight << 1. s.tol is
	// maxweight * 1e-12 and 64 * machine epsilon is far below 1e-9, so the
	// tolerance is 1e-9 * maxweight.
	scale := math.abs(s.maxweight)
	vtol := 1e-9 * scale
	mut vdualoffset := f64(0)
	if s.maxcardinality {
		mut min_d := s.dualvar[0]
		for v in 1 .. s.n {
			if s.dualvar[v] < min_d {
				min_d = s.dualvar[v]
			}
		}
		vdualoffset = math.max(0, -min_d)
	}
	mut min_d := s.dualvar[0]
	for v in 1 .. s.n {
		if s.dualvar[v] < min_d {
			min_d = s.dualvar[v]
		}
	}
	assert min_d + vdualoffset >= -vtol
	for b in s.n .. s.n + s.blossoms.len {
		if s.active(b) {
			assert s.blossomdual[b] >= -vtol
		}
	}
	for i in 0 .. s.n {
		for j in 0 .. s.n {
			if i == j {
				continue
			}
			mut sl := s.slack(i, j)
			mut iblossoms := []int{}
			mut jblossoms := []int{}
			mut t := i
			for {
				iblossoms << t
				if s.blossomparent[t] == -1 {
					break
				}
				t = s.blossomparent[t]
			}
			t = j
			for {
				jblossoms << t
				if s.blossomparent[t] == -1 {
					break
				}
				t = s.blossomparent[t]
			}
			iblossoms.reverse_in_place()
			jblossoms.reverse_in_place()
			for idx in 0 .. math.min(iblossoms.len, jblossoms.len) {
				if iblossoms[idx] != jblossoms[idx] {
					break
				}
				sl += 2 * s.blossomdual[iblossoms[idx]]
			}
			assert sl >= -vtol
			if s.mate[i] == j || s.mate[j] == i {
				assert s.mate[i] == j && s.mate[j] == i
				assert math.abs(sl) <= vtol
			}
		}
	}
	for v in 0 .. s.n {
		assert s.mate[v] != -1 || math.abs(s.dualvar[v] + vdualoffset) <= vtol
	}
	for b in s.n .. s.n + s.blossoms.len {
		if !s.active(b) {
			continue
		}
		if s.blossomdual[b] > s.tol {
			assert s.blossoms[b - s.n].edges.len % 2 == 1
			for idx in 1 .. s.blossoms[b - s.n].edges.len {
				if idx % 2 == 1 {
					e := s.blossoms[b - s.n].edges[idx]
					assert s.mate[e[0]] == e[1] && s.mate[e[1]] == e[0]
				}
			}
		}
	}
}

// run executes the primal-dual matching loop, updating `mate` in place.
fn (mut s MwMatching) run() {
	mut maxweight := f64(0)
	for i in 0 .. s.n {
		for j in 0 .. s.n {
			if i != j && s.w[i][j] > maxweight {
				maxweight = s.w[i][j]
			}
		}
	}
	s.maxweight = maxweight
	s.tol = if maxweight > 0.0 { maxweight * 1e-12 } else { 0.0 }
	for v in 0 .. s.n {
		s.dualvar[v] = maxweight
	}
	for {
		// Start a stage: reset labels and allowable-edge bookkeeping.
		for idx in 0 .. s.label.len {
			s.label[idx] = 0
			s.labeledge_v[idx] = -1
			s.labeledge_w[idx] = -1
			s.bestedge_v[idx] = -1
			s.bestedge_w[idx] = -1
		}
		for b in 0 .. s.blossoms.len {
			s.blossoms[b].has_bestedges = false
		}
		for i in 0 .. s.n {
			for j in 0 .. s.n {
				s.allowed[i][j] = false
			}
		}
		s.queue.clear()
		for v in 0 .. s.n {
			if s.mate[v] == -1 && s.label[s.inblossom[v]] == 0 {
				s.assign_label(v, 1, -1)
			}
		}
		mut augmented := false
		for {
			for s.queue.len > 0 && !augmented {
				v := s.queue.pop()
				assert s.label[s.inblossom[v]] == 1
				for w in 0 .. s.n {
					if w == v {
						continue
					}
					bv := s.inblossom[v]
					bw := s.inblossom[w]
					if bv == bw {
						continue
					}
					mut kslack := f64(0)
					if !s.allowed[v][w] {
						kslack = s.slack(v, w)
						if kslack <= s.tol {
							s.allowed[v][w] = true
							s.allowed[w][v] = true
						}
					}
					if s.allowed[v][w] {
						if s.label[bw] == 0 {
							s.assign_label(w, 2, v)
						} else if s.label[bw] == 1 {
							base := s.scan_blossom(v, w)
							if base != -1 {
								s.add_blossom(base, v, w)
							} else {
								s.augment_matching(v, w)
								augmented = true
								break
							}
						} else if s.label[w] == 0 {
							assert s.label[bw] == 2
							s.label[w] = 2
							s.labeledge_v[w] = v
							s.labeledge_w[w] = w
						}
					} else if s.label[bw] == 1 {
						if s.bestedge_v[bv] == -1
							|| kslack < s.slack(s.bestedge_v[bv], s.bestedge_w[bv]) {
							s.bestedge_v[bv] = v
							s.bestedge_w[bv] = w
						}
					} else if s.label[w] == 0 {
						if s.bestedge_v[w] == -1
							|| kslack < s.slack(s.bestedge_v[w], s.bestedge_w[w]) {
							s.bestedge_v[w] = v
							s.bestedge_w[w] = w
						}
					}
				}
			}
			if augmented {
				break
			}
			// No augmenting path under the current duals: compute the
			// minimum delta and update the dual variables.
			mut deltatype := -1
			mut delta := f64(0)
			mut deltaedge_v := -1
			mut deltaedge_w := -1
			mut deltablossom := -1
			if !s.maxcardinality {
				deltatype = 1
				delta = s.dualvar[0]
				for v in 1 .. s.n {
					if s.dualvar[v] < delta {
						delta = s.dualvar[v]
					}
				}
			}
			for v in 0 .. s.n {
				if s.label[s.inblossom[v]] == 0 && s.bestedge_v[v] != -1 {
					d := s.slack(s.bestedge_v[v], s.bestedge_w[v])
					if deltatype == -1 || d < delta {
						delta = d
						deltatype = 2
						deltaedge_v = s.bestedge_v[v]
						deltaedge_w = s.bestedge_w[v]
					}
				}
			}
			for b in 0 .. s.n + s.blossoms.len {
				if !s.active(b) || s.blossomparent[b] != -1 {
					continue
				}
				if s.label[b] == 1 && s.bestedge_v[b] != -1 {
					kslack := s.slack(s.bestedge_v[b], s.bestedge_w[b])
					d := kslack / 2.0
					if deltatype == -1 || d < delta {
						delta = d
						deltatype = 3
						deltaedge_v = s.bestedge_v[b]
						deltaedge_w = s.bestedge_w[b]
					}
				}
			}
			for b in s.n .. s.n + s.blossoms.len {
				if !s.active(b) || s.blossomparent[b] != -1 {
					continue
				}
				if s.label[b] == 2 && (deltatype == -1 || s.blossomdual[b] < delta) {
					delta = s.blossomdual[b]
					deltatype = 4
					deltablossom = b
				}
			}
			if deltatype == -1 {
				assert s.maxcardinality
				deltatype = 1
				mut min_d := s.dualvar[0]
				for v in 1 .. s.n {
					if s.dualvar[v] < min_d {
						min_d = s.dualvar[v]
					}
				}
				delta = math.max(0, min_d)
			} else {
				delta = math.max(0.0, delta)
			}
			for v in 0 .. s.n {
				if s.label[s.inblossom[v]] == 1 {
					s.dualvar[v] -= delta
				} else if s.label[s.inblossom[v]] == 2 {
					s.dualvar[v] += delta
				}
			}
			for b in s.n .. s.n + s.blossoms.len {
				if !s.active(b) || s.blossomparent[b] != -1 {
					continue
				}
				if s.label[b] == 1 {
					s.blossomdual[b] += delta
				} else if s.label[b] == 2 {
					s.blossomdual[b] -= delta
				}
			}
			if deltatype == 1 {
				break
			} else if deltatype == 2 || deltatype == 3 {
				s.allowed[deltaedge_v][deltaedge_w] = true
				s.allowed[deltaedge_w][deltaedge_v] = true
				s.queue << deltaedge_v
			} else if deltatype == 4 {
				s.expand_blossom(deltablossom, false)
			}
		}
		for v in 0 .. s.n {
			if s.mate[v] != -1 {
				assert s.mate[s.mate[v]] == v
			}
		}
		if !augmented {
			break
		}
		// End of stage: expand S-blossoms with zero dual.
		for b in s.n .. s.n + s.blossoms.len {
			if s.active(b) && s.blossomparent[b] == -1 && s.label[b] == 1
				&& s.blossomdual[b] <= s.tol {
				s.expand_blossom(b, true)
			}
		}
	}
	s.verify_optimum()
}

// min_weight_perfect_matching returns a minimum-weight perfect matching of a
// complete graph on `n` (even, non-negative) vertices with a symmetric,
// non-negative `cost` matrix. Entry `i` of the result is the vertex matched
// with `i`; an error is returned if the input is invalid or no perfect
// matching exists.
pub fn min_weight_perfect_matching(n int, cost [][]f64) ![]int {
	if n < 0 || n % 2 != 0 {
		return error('vql.qec: min_weight_perfect_matching requires a non-negative even vertex count, got ${n}')
	}
	if n == 0 {
		return []int{}
	}
	if cost.len != n {
		return error('vql.qec: cost matrix has ${cost.len} rows, expected ${n}')
	}
	mut maxcost := f64(0)
	for i in 0 .. n {
		if cost[i].len != n {
			return error('vql.qec: cost row ${i} has ${cost[i].len} entries, expected ${n}')
		}
		for j in 0 .. n {
			if cost[i][j] < 0 || math.is_nan(cost[i][j]) || math.is_inf(cost[i][j], 0) {
				return error('vql.qec: cost[${i}][${j}] must be finite and non-negative')
			}
			if i != j && cost[i][j] > maxcost {
				maxcost = cost[i][j]
			}
		}
	}
	for i in 0 .. n {
		for j in i + 1 .. n {
			sym_tol := 1e-12 * math.max(1.0, math.max(cost[i][j], cost[j][i]))
			if math.abs(cost[i][j] - cost[j][i]) > sym_tol {
				return error('vql.qec: cost matrix must be symmetric (cost[${i}][${j}]=${cost[i][j]} != cost[${j}][${i}]=${cost[j][i]})')
			}
		}
	}
	mut weights := [][]f64{len: n, init: []f64{len: n}}
	for i in 0 .. n {
		for j in 0 .. n {
			if i != j {
				weights[i][j] = maxcost - cost[i][j]
			}
		}
	}
	mut m := new_mwmatching(n, weights, true)
	m.run()
	for v in 0 .. n {
		if m.mate[v] == -1 {
			return error('vql.qec: no perfect matching exists on ${n} vertices')
		}
	}
	return m.mate
}
