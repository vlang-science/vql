module qec

import rand

fn brute_force_min_weight_matching(cost [][]f64) f64 {
	n := cost.len
	if n == 0 {
		return 0
	}
	mut best := f64(1e100)
	for j in 1 .. n {
		mut sub := [][]f64{}
		for i in 1 .. n {
			if i == j {
				continue
			}
			mut row := []f64{}
			for l in 1 .. n {
				if l == j {
					continue
				}
				row << cost[i][l]
			}
			sub << row
		}
		c := cost[0][j] + brute_force_min_weight_matching(sub)
		if c < best {
			best = c
		}
	}
	return best
}

fn matching_cost(mate []int, cost [][]f64) f64 {
	mut total := f64(0)
	for i, j in mate {
		if j > i {
			total += cost[i][j]
		}
	}
	return total
}

fn test_min_weight_perfect_matching_matches_brute_force() {
	rand.seed([u32(42), u32(43)])
	for n in [2, 4, 6, 8] {
		for trial in 0 .. 50 {
			mut cost := [][]f64{len: n, init: []f64{len: n}}
			for i in 0 .. n {
				for j in i + 1 .. n {
					c := f64(rand.intn(1000) or { 0 }) / 100.0
					cost[i][j] = c
					cost[j][i] = c
				}
			}
			mate := min_weight_perfect_matching(n, cost)!
			got := matching_cost(mate, cost)
			want := brute_force_min_weight_matching(cost)
			assert (got - want) < 1e-9, 'n=${n} trial=${trial}: got ${got}, want ${want}'
			for i, j in mate {
				assert mate[j] == i, 'matching is not symmetric for ${i}'
			}
		}
	}
}

fn test_min_weight_perfect_matching_rejects_invalid_input() {
	if _ := min_weight_perfect_matching(3, [][]f64{len: 3, init: []f64{len: 3}}) {
		assert false, 'odd vertex count should fail'
	}
	if _ := min_weight_perfect_matching(2, [][]f64{len: 1, init: []f64{len: 1}}) {
		assert false, 'wrong matrix size should fail'
	}
	mut negative := [][]f64{len: 2, init: []f64{len: 2}}
	negative[0][1] = -1
	negative[1][0] = -1
	if _ := min_weight_perfect_matching(2, negative) {
		assert false, 'negative cost should fail'
	}
}

fn test_min_weight_perfect_matching_trivial() {
	assert min_weight_perfect_matching(0, [][]f64{})!.len == 0
	mate := min_weight_perfect_matching(2, [[0.0, 3.5]!, [3.5, 0.0]!])!
	assert mate == [1, 0]
}

fn test_min_weight_perfect_matching_extreme_scales_and_symmetry() {
	// Small-scale weights (below 1e-12) must not collapse to an unweighted matching.
	for scale in [1e-15, 1e8] {
		cost := [
			[0.0, 1.0 * scale, 10.0 * scale, 10.0 * scale],
			[1.0 * scale, 0.0, 10.0 * scale, 10.0 * scale],
			[10.0 * scale, 10.0 * scale, 0.0, 2.0 * scale],
			[10.0 * scale, 10.0 * scale, 2.0 * scale, 0.0],
		]
		mate := min_weight_perfect_matching(4, cost)!
		assert mate == [1, 0, 3, 2], 'scale=${scale}: expected [1,0,3,2], got ${mate}'
	}
	// Asymmetric cost matrices must be rejected explicitly.
	asym := [
		[0.0, 1.0],
		[2.0, 0.0],
	]
	if _ := min_weight_perfect_matching(2, asym) {
		assert false, 'asymmetric cost matrix should fail'
	}
}
