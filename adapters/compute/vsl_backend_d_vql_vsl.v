module compute

import vsl.compute as vsl_compute
import vql.core
import vql.sim

// vsl_backend_info reports the optional VSL compute backend compiled in with `-d vql_vsl`.
// The backend is enabled but not yet available: this slice wires capability detection only and
// leaves state-vector and batch-sampling kernels to a later slice.
pub fn vsl_backend_info() BackendInfo {
	return BackendInfo{
		kind:        .vsl
		name:        'vsl'
		enabled:     true
		available:   false
		accelerated: vsl_has_accelerated_backend()
	}
}

// vsl_has_accelerated_backend reports whether `vsl.compute` exposes a non-CPU device in this build.
fn vsl_has_accelerated_backend() bool {
	for backend in vsl_compute.available_backends() {
		name := backend.str()
		if name != 'cpu' && name != 'auto' {
			return true
		}
	}
	return false
}

// vsl_simulate executes `circ` on the VSL compute backend when compiled with `-d vql_vsl`.
pub fn vsl_simulate(circ core.Circuit, cfg sim.SimulationConfig) !sim.StateVector {
	if vsl_has_accelerated_backend() {
		return error('vql.adapters.compute: VSL compute state-vector kernels are not implemented in this slice; use the CPU backend')
	}
	return error('vql.adapters.compute: no accelerated VSL compute backend is available; use the CPU backend')
}

// vsl_sample_shots draws `shots` bitstring samples on the VSL compute backend when compiled with `-d vql_vsl`.
pub fn vsl_sample_shots(circ core.Circuit, shots int, cfg sim.SimulationConfig) !map[string]int {
	if vsl_has_accelerated_backend() {
		return error('vql.adapters.compute: VSL compute batch-sampling kernels are not implemented in this slice; use the CPU backend')
	}
	return error('vql.adapters.compute: no accelerated VSL compute backend is available; use the CPU backend')
}
