module compute

import math
import vql.algo
import vql.core
import vql.sim

fn seeded_cfg() sim.SimulationConfig {
	return sim.SimulationConfig{
		respect_host_mem: false
		seed:             12345
		use_seed:         true
	}
}

fn assert_statevectors_match(a sim.StateVector, b sim.StateVector) {
	assert a.num_qubits == b.num_qubits
	assert a.amplitudes.len == b.amplitudes.len
	for i in 0 .. a.amplitudes.len {
		amp_a := a.amplitudes[i]
		amp_b := b.amplitudes[i]
		assert math.abs(amp_a.re - amp_b.re) < 1e-12
		assert math.abs(amp_a.im - amp_b.im) < 1e-12
	}
}

fn test_cpu_backend_matches_sim_on_bell_pair() {
	circ := algo.bell_pair(0, 1) or { panic(err) }
	cfg := seeded_cfg()
	direct := sim.simulate_statevector(circ, cfg) or { panic(err) }
	via_adapter := new_adapter(.cpu).simulate(circ, cfg) or { panic(err) }
	assert_statevectors_match(direct, via_adapter)
	assert math.abs((via_adapter.probability_of(0) or { panic(err) }) - 0.5) < 1e-12
	assert math.abs((via_adapter.probability_of(3) or { panic(err) }) - 0.5) < 1e-12
}

fn test_cpu_backend_matches_sim_on_ghz_sampling() {
	circ := algo.ghz_state(3) or { panic(err) }
	cfg := seeded_cfg()
	mut direct_sv := sim.simulate_statevector(circ, cfg) or { panic(err) }
	direct_counts := direct_sv.sample(64) or { panic(err) }
	adapter_counts := new_adapter(.cpu).sample_shots(circ, 64, cfg) or { panic(err) }
	assert direct_counts.len == adapter_counts.len
	for key, count in direct_counts {
		assert (adapter_counts[key] or { -1 }) == count
	}
	assert (direct_counts['000'] or { 0 }) + (direct_counts['111'] or { 0 }) == 64
}

fn test_cpu_backend_matches_sim_on_mixed_circuit() {
	mut circ := core.new_named_circuit('mixed', 3, 3) or { panic(err) }
	circ.h(0) or { panic(err) }
	circ.cx(0, 2) or { panic(err) }
	circ.rz(1, 0.37) or { panic(err) }
	circ.ry(2, -0.81) or { panic(err) }
	circ.cz(1, 2) or { panic(err) }
	circ.t(0) or { panic(err) }
	circ.cy(2, 0) or { panic(err) }
	circ.measure(1, 0) or { panic(err) }
	cfg := seeded_cfg()
	direct := sim.simulate_statevector(circ, cfg) or { panic(err) }
	via_adapter := new_adapter(.cpu).simulate(circ, cfg) or { panic(err) }
	assert_statevectors_match(direct, via_adapter)
}

fn test_backend_detection_and_fallback() {
	assert default_backend() == .cpu
	cpu := backend_info(.cpu)
	assert cpu.enabled
	assert cpu.available
	assert !cpu.accelerated
	assert backend_enabled(.cpu)
	assert backend_available(.cpu)
	assert select_backend(.cpu) == .cpu
	vsl := backend_info(.vsl)
	$if vql_vsl ? {
		assert vsl.enabled
	} $else {
		assert !vsl.enabled
	}
	assert !vsl.available
	assert select_backend(.vsl) == .cpu
	all := detect_backends()
	assert all.len == 2
	assert all[0].kind == .cpu
	assert all[1].kind == .vsl
}

fn test_vsl_backend_reports_clear_error() {
	circ := algo.bell_pair(0, 1) or { panic(err) }
	cfg := seeded_cfg()
	mut simulate_error := ''
	new_adapter(.vsl).simulate(circ, cfg) or { simulate_error = err.msg() }
	assert simulate_error != ''
	assert simulate_error.contains('vql.adapters.compute')
	$if vql_vsl ? {
		assert simulate_error.contains('VSL')
	} $else {
		assert simulate_error.contains('-d vql_vsl')
	}
	mut sample_error := ''
	new_adapter(.vsl).sample_shots(circ, 8, cfg) or { sample_error = err.msg() }
	assert sample_error != ''
	assert sample_error.contains('vql.adapters.compute')
}

fn test_cpu_backend_rejects_over_budget_circuit() {
	circ := algo.ghz_state(4) or { panic(err) }
	cfg := sim.SimulationConfig{
		max_memory_bytes: 64
		respect_host_mem: false
	}
	mut message := ''
	new_adapter(.cpu).simulate(circ, cfg) or { message = err.msg() }
	assert message != ''
	assert message.contains('memory') || message.contains('exceeds limit')
}
