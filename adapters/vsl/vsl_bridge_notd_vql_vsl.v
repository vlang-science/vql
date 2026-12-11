module vsl

import vql.sim

// vsl_adapter_enabled reports whether the optional `-d vql_vsl` bridge is compiled in.
pub fn vsl_adapter_enabled() bool {
	return false
}

// vsl_density_matrix_purity computes `Tr(rho^2)` via `vsl.la` when compiled with `-d vql_vsl`.
pub fn vsl_density_matrix_purity(dm sim.DensityMatrix) !f64 {
	validate_density_matrix_for_bridge(dm)!
	return error('vql.adapters.vsl: optional VSL adapter is disabled; recompile with -d vql_vsl')
}

// vsl_density_matrix_spectrum computes the eigenvalues of `dm` via `vsl.la.jacobi` when compiled with `-d vql_vsl`.
pub fn vsl_density_matrix_spectrum(dm sim.DensityMatrix) ![]f64 {
	validate_density_matrix_for_bridge(dm)!
	return error('vql.adapters.vsl: optional VSL adapter is disabled; recompile with -d vql_vsl')
}

// vsl_statevector_prob_stats computes probability summary statistics via `vsl.stats` when compiled with `-d vql_vsl`.
pub fn vsl_statevector_prob_stats(sv sim.StateVector) !ProbSummary {
	if sv.amplitudes.len == 0 {
		return error('vql.adapters.vsl: empty statevector')
	}
	return error('vql.adapters.vsl: optional VSL adapter is disabled; recompile with -d vql_vsl')
}
