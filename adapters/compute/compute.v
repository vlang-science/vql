module compute

import vql.core
import vql.sim

// BackendKind identifies a compute backend for state-vector execution and batch shot sampling.
pub enum BackendKind {
	cpu
	vsl
}

// BackendInfo reports the capabilities of one compute backend in the current build.
pub struct BackendInfo {
pub:
	kind BackendKind
	name string
	// enabled reports whether the backend is compiled into this build (always true for CPU,
	// opt-in through `-d vql_vsl` for VSL).
	enabled bool
	// available reports whether the backend can execute state-vector simulation today.
	available bool
	// accelerated reports whether the underlying runtime exposes a non-CPU compute device.
	accelerated bool
}

// ComputeAdapter executes state-vector simulation and batch sampling on a selected backend.
pub struct ComputeAdapter {
pub:
	kind BackendKind
}

// cpu_backend_info returns the always-available pure-V CPU backend description.
pub fn cpu_backend_info() BackendInfo {
	return BackendInfo{
		kind:        .cpu
		name:        'cpu'
		enabled:     true
		available:   true
		accelerated: false
	}
}

// backend_info returns the capability description for `kind`.
pub fn backend_info(kind BackendKind) BackendInfo {
	return match kind {
		.cpu { cpu_backend_info() }
		.vsl { vsl_backend_info() }
	}
}

// detect_backends returns every backend known to this build with its capabilities.
pub fn detect_backends() []BackendInfo {
	return [cpu_backend_info(), vsl_backend_info()]
}

// backend_enabled reports whether `kind` is compiled into this build.
pub fn backend_enabled(kind BackendKind) bool {
	return backend_info(kind).enabled
}

// backend_available reports whether `kind` can execute state-vector simulation in this build.
pub fn backend_available(kind BackendKind) bool {
	return backend_info(kind).available
}

// default_backend returns the backend used when the caller has no preference; it is always the CPU backend.
pub fn default_backend() BackendKind {
	return .cpu
}

// select_backend returns `preferred` when it is available and otherwise falls back to the CPU backend.
pub fn select_backend(preferred BackendKind) BackendKind {
	if backend_available(preferred) {
		return preferred
	}
	return default_backend()
}

// new_adapter creates an adapter for `kind` without fallback; an unavailable backend reports an error on execution.
pub fn new_adapter(kind BackendKind) ComputeAdapter {
	return ComputeAdapter{
		kind: kind
	}
}

// simulate runs `circ` and returns the final state vector on the adapter's backend.
pub fn (a ComputeAdapter) simulate(circ core.Circuit, cfg sim.SimulationConfig) !sim.StateVector {
	if a.kind == .vsl {
		return vsl_simulate(circ, cfg)
	}
	return cpu_simulate(circ, cfg)
}

// sample_shots runs `circ` and draws `shots` measurement bitstrings (`q_{n-1}...q_0`) on the adapter's backend.
pub fn (a ComputeAdapter) sample_shots(circ core.Circuit, shots int, cfg sim.SimulationConfig) !map[string]int {
	if a.kind == .vsl {
		return vsl_sample_shots(circ, shots, cfg)
	}
	return cpu_sample_shots(circ, shots, cfg)
}
