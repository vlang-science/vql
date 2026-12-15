module compute

import vql.core
import vql.sim

// vsl_backend_info reports the optional VSL compute backend; without `-d vql_vsl` it is not compiled in.
pub fn vsl_backend_info() BackendInfo {
	return BackendInfo{
		kind:        .vsl
		name:        'vsl'
		enabled:     false
		available:   false
		accelerated: false
	}
}

// vsl_simulate executes `circ` on the VSL compute backend when compiled with `-d vql_vsl`.
pub fn vsl_simulate(circ core.Circuit, cfg sim.SimulationConfig) !sim.StateVector {
	return error('vql.adapters.compute: optional VSL compute adapter is disabled; recompile with -d vql_vsl')
}

// vsl_sample_shots draws `shots` bitstring samples on the VSL compute backend when compiled with `-d vql_vsl`.
pub fn vsl_sample_shots(circ core.Circuit, shots int, cfg sim.SimulationConfig) !map[string]int {
	return error('vql.adapters.compute: optional VSL compute adapter is disabled; recompile with -d vql_vsl')
}
