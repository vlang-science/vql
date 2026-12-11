module vsl

import vql.sim

// ProbSummary holds summary statistics over computational-basis outcome probabilities.
pub struct ProbSummary {
pub:
	count    int
	mean     f64
	variance f64
	stddev   f64
	min      f64
	max      f64
}

fn validate_density_matrix_for_bridge(dm sim.DensityMatrix) ! {
	if dm.dim <= 0 || dm.data.len != dm.dim * dm.dim {
		return error('vql.adapters.vsl: malformed density matrix dimensions (${dm.dim}x${dm.dim})')
	}
}
