module vsl

import vql.sim
import vsl.la as vsl_la
import vsl.stats as vsl_stats

// vsl_adapter_enabled reports whether the optional `-d vql_vsl` bridge is compiled in.
pub fn vsl_adapter_enabled() bool {
	return true
}

// vsl_density_matrix_purity computes `Tr(rho^2)` via `vsl.la` dense matrix multiplication on `Re(rho)` and `Im(rho)`.
pub fn vsl_density_matrix_purity(dm sim.DensityMatrix) !f64 {
	validate_density_matrix_for_bridge(dm)!
	d := dm.dim
	mut re := vsl_la.Matrix.new[f64](d, d)
	mut im := vsl_la.Matrix.new[f64](d, d)
	for r in 0 .. d {
		for c in 0 .. d {
			entry := dm.get(r, c)
			re.set(r, c, entry.re)
			im.set(r, c, entry.im)
		}
	}
	mut re2 := vsl_la.Matrix.new[f64](d, d)
	mut im2 := vsl_la.Matrix.new[f64](d, d)
	vsl_la.matrix_matrix_mul(mut re2, 1.0, re, re)
	vsl_la.matrix_matrix_mul(mut im2, 1.0, im, im)
	// For Hermitian rho = A + iB, Tr(rho^2) = Tr(A^2 - B^2).
	return vsl_la.trace(re2) - vsl_la.trace(im2)
}

// vsl_density_matrix_spectrum computes the real eigenvalues of a Hermitian `DensityMatrix` using `vsl.la.jacobi` on its `2d x 2d` symmetric real embedding.
pub fn vsl_density_matrix_spectrum(dm sim.DensityMatrix) ![]f64 {
	validate_density_matrix_for_bridge(dm)!
	if !dm.is_hermitian(1e-9) {
		return error('vql.adapters.vsl: density matrix must be Hermitian within 1e-9')
	}
	d := dm.dim
	n2 := 2 * d
	mut sym := vsl_la.Matrix.new[f64](n2, n2)
	for r in 0 .. d {
		for c in 0 .. d {
			z := dm.get(r, c)
			sym.set(r, c, z.re)
			sym.set(r + d, c + d, z.re)
			sym.set(r, c + d, -z.im)
			sym.set(r + d, c, z.im)
		}
	}
	mut q := vsl_la.Matrix.new[f64](n2, n2)
	mut raw_vals := []f64{len: n2}
	vsl_la.jacobi(mut q, mut raw_vals, mut sym)!
	raw_vals.sort(b < a)
	// Each eigenvalue of the dxd Hermitian matrix appears twice in the 2dx2d real embedding.
	mut evals := []f64{cap: d}
	for i := 0; i < n2; i += 2 {
		evals << 0.5 * (raw_vals[i] + raw_vals[i + 1])
	}
	return evals
}

// vsl_statevector_prob_stats computes summary statistics over a `StateVector`'s computational-basis probabilities using `vsl.stats.summarize`.
pub fn vsl_statevector_prob_stats(sv sim.StateVector) !ProbSummary {
	probs := sv.probabilities()
	if probs.len == 0 {
		return error('vql.adapters.vsl: statevector probabilities are empty')
	}
	s := vsl_stats.summarize(probs, 0)!
	return ProbSummary{
		count:    s.count
		mean:     s.mean
		variance: s.variance
		stddev:   s.stddev
		min:      s.min
		max:      s.max
	}
}
