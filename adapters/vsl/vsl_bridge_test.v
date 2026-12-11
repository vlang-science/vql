module vsl

import math
import vql.core
import vql.qis
import vql.sim

fn test_vsl_adapter_flag_and_behavior() {
	cfg := sim.SimulationConfig{}
	mut dm := sim.new_density_matrix(2, cfg) or { panic(err) }
	dm.apply_gate(core.gate_h(0) or { panic(err) }) or { panic(err) }
	dm.apply_gate(core.gate_cx(0, 1) or { panic(err) }) or { panic(err) }
	dm.apply_kraus(sim.depolarizing_channel(0.2) or { panic(err) }, [0]) or { panic(err) }

	sv := sim.new_statevector(2, cfg) or { panic(err) }

	$if vql_vsl ? {
		assert vsl_adapter_enabled()
		pur := vsl_density_matrix_purity(dm) or { panic(err) }
		assert math.abs(pur - qis.purity(dm)) < 1e-11
		evals := vsl_density_matrix_spectrum(dm) or { panic(err) }
		assert evals.len == 4
		mut eval_sum := 0.0
		for ev in evals {
			eval_sum += ev
		}
		assert math.abs(eval_sum - 1.0) < 1e-9
		st := vsl_statevector_prob_stats(sv) or { panic(err) }
		assert st.count == 4
		assert math.abs(st.mean - 0.25) < 1e-12
		assert math.abs(st.max - 1.0) < 1e-12
	} $else {
		assert !vsl_adapter_enabled()
		if _ := vsl_density_matrix_purity(dm) {
			assert false, 'expected error when built without -d vql_vsl'
		}
		if _ := vsl_density_matrix_spectrum(dm) {
			assert false, 'expected error when built without -d vql_vsl'
		}
		if _ := vsl_statevector_prob_stats(sv) {
			assert false, 'expected error when built without -d vql_vsl'
		}
	}
}
