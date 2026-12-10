module qis

import math
import vql.core
import vql.sim

fn approx_eq(a f64, b f64, tol f64) bool {
	return math.abs(a - b) <= tol
}

fn test_bell_partial_trace_purity_and_entropy() {
	mut bell := core.new_circuit(2, 0) or { panic(err) }
	bell.h(0) or { panic(err) }
	bell.cx(0, 1) or { panic(err) }
	dm := sim.simulate_density_matrix(bell, sim.SimulationConfig{}) or { panic(err) }

	assert approx_eq(purity(dm), 1.0, 1e-12)
	assert approx_eq(von_neumann_entropy(dm) or { panic(err) }, 0.0, 1e-11)

	// Trace out qubit 1 -> maximally mixed single-qubit state I/2
	reduced := partial_trace(dm, [1], sim.SimulationConfig{}) or { panic(err) }
	assert reduced.num_qubits == 1
	assert approx_eq(purity(reduced), 0.5, 1e-12)
	assert approx_eq(von_neumann_entropy(reduced) or { panic(err) }, 1.0, 1e-11)
}

fn test_fidelity_trace_distance_and_pauli_expectations() {
	mut c0 := core.new_circuit(2, 0) or { panic(err) }
	c0.h(0) or { panic(err) }
	c0.cx(0, 1) or { panic(err) }

	mut c1 := core.new_circuit(2, 0) or { panic(err) }
	c1.x(0) or { panic(err) }
	c1.h(0) or { panic(err) }
	c1.cx(0, 1) or { panic(err) }

	sv0 := sim.simulate_statevector(c0, sim.SimulationConfig{}) or { panic(err) }
	sv1 := sim.simulate_statevector(c1, sim.SimulationConfig{}) or { panic(err) }
	dm0 := sim.density_matrix_from_statevector(sv0, sim.SimulationConfig{}) or { panic(err) }
	dm1 := sim.density_matrix_from_statevector(sv1, sim.SimulationConfig{}) or { panic(err) }

	// Identical states: F = 1, D = 0
	assert approx_eq(statevector_fidelity(sv0, sv0) or { panic(err) }, 1.0, 1e-12)
	assert approx_eq(fidelity(dm0, dm0) or { panic(err) }, 1.0, 1e-10)
	assert approx_eq(trace_distance(dm0, dm0) or { panic(err) }, 0.0, 1e-10)

	// Orthogonal Bell states: F = 0, D = 1
	assert approx_eq(statevector_fidelity(sv0, sv1) or { panic(err) }, 0.0, 1e-12)
	assert approx_eq(fidelity(dm0, dm1) or { panic(err) }, 0.0, 1e-10)
	assert approx_eq(trace_distance(dm0, dm1) or { panic(err) }, 1.0, 1e-10)

	// Bell pair (|00> + |11>)/sqrt(2) has <XX> = +1, <YY> = -1, <ZZ> = +1, <ZI> = 0
	assert approx_eq(statevector_expectation_pauli(sv0, 'XX') or { panic(err) }, 1.0, 1e-12)
	assert approx_eq(statevector_expectation_pauli(sv0, 'YY') or { panic(err) }, -1.0, 1e-12)
	assert approx_eq(statevector_expectation_pauli(sv0, 'ZZ') or { panic(err) }, 1.0, 1e-12)
	assert approx_eq(statevector_expectation_pauli(sv0, 'ZI') or { panic(err) }, 0.0, 1e-12)

	assert approx_eq(expectation_pauli(dm0, 'XX') or { panic(err) }, 1.0, 1e-12)
	assert approx_eq(expectation_pauli(dm0, 'YY') or { panic(err) }, -1.0, 1e-12)
	assert approx_eq(expectation_pauli(dm0, 'ZZ') or { panic(err) }, 1.0, 1e-12)

	// Verify qubit-specific ordering: |01> (q0=1, q1=0) -> <ZI> = -1, <IZ> = +1
	mut basis := core.new_circuit(2, 0) or { panic(err) }
	basis.x(0) or { panic(err) }
	sv_b := sim.simulate_statevector(basis, sim.SimulationConfig{}) or { panic(err) }
	assert approx_eq(statevector_expectation_pauli(sv_b, 'ZI') or { panic(err) }, -1.0, 1e-12)
	assert approx_eq(statevector_expectation_pauli(sv_b, 'IZ') or { panic(err) }, 1.0, 1e-12)
}

fn test_asymmetric_noisy_density_matrix_entropy_and_fidelity() {
	// General non-degenerate asymmetric 2-qubit state with amplitude damping + depolarizing noise
	mut c := core.new_circuit(2, 0) or { panic(err) }
	c.ry(0, 0.9) or { panic(err) }
	c.rz(0, 0.7) or { panic(err) }
	c.cx(0, 1) or { panic(err) }

	sv := sim.simulate_statevector(c, sim.SimulationConfig{}) or { panic(err) }
	dm_clean := sim.density_matrix_from_statevector(sv, sim.SimulationConfig{}) or { panic(err) }
	mut dm_noisy := sim.density_matrix_from_statevector(sv, sim.SimulationConfig{}) or { panic(err) }
	dm_noisy.apply_kraus(sim.amplitude_damping_channel(0.4) or { panic(err) }, [0]) or {
		panic(err)
	}
	dm_noisy.apply_kraus(sim.depolarizing_channel(0.2) or { panic(err) }, [1]) or { panic(err) }

	ent := von_neumann_entropy(dm_noisy) or { panic(err) }
	assert ent > 0.5 && ent < 2.0
	fid := fidelity(dm_clean, dm_noisy) or { panic(err) }
	td := trace_distance(dm_clean, dm_noisy) or { panic(err) }
	// Fuchs-van de Graaf inequality: 1 - sqrt(F) <= D <= sqrt(1 - F)
	assert 1.0 - math.sqrt(fid) <= td + 1e-10
	assert td <= math.sqrt(1.0 - fid) + 1e-10
}

fn test_pauli_tomography_schmidt_concurrence_and_negativity() {
	// Bell state: Schmidt = [1/sqrt(2), 1/sqrt(2)], entropy = 1.0, concurrence = 1.0, negativity = 0.5
	mut bell := core.new_circuit(2, 0) or { panic(err) }
	bell.h(0) or { panic(err) }
	bell.cx(0, 1) or { panic(err) }
	sv_bell := sim.simulate_statevector(bell, sim.SimulationConfig{}) or { panic(err) }
	dm_bell := sim.density_matrix_from_statevector(sv_bell, sim.SimulationConfig{}) or {
		panic(err)
	}

	sch := schmidt_coefficients(sv_bell, [0]) or { panic(err) }
	assert approx_eq(sch[0], 1.0 / math.sqrt2, 1e-10)
	assert approx_eq(sch[1], 1.0 / math.sqrt2, 1e-10)
	assert approx_eq(entanglement_entropy(sv_bell, [0]) or { panic(err) }, 1.0, 1e-10)
	assert approx_eq(concurrence(dm_bell) or { panic(err) }, 1.0, 1e-10)
	assert approx_eq(negativity(dm_bell, [0], sim.SimulationConfig{}) or { panic(err) },
		0.5, 1e-10)

	// Product state |+0> has zero entanglement
	mut prod := core.new_circuit(2, 0) or { panic(err) }
	prod.h(0) or { panic(err) }
	sv_prod := sim.simulate_statevector(prod, sim.SimulationConfig{}) or { panic(err) }
	dm_prod := sim.density_matrix_from_statevector(sv_prod, sim.SimulationConfig{}) or {
		panic(err)
	}
	assert approx_eq(entanglement_entropy(sv_prod, [0]) or { panic(err) }, 0.0, 1e-10)
	assert approx_eq(concurrence(dm_prod) or { panic(err) }, 0.0, 1e-10)
	assert approx_eq(negativity(dm_prod, [0], sim.SimulationConfig{}) or { panic(err) },
		0.0, 1e-10)

	// Tomography roundtrip on noisy mixed state
	mut dm_noisy := sim.density_matrix_from_statevector(sv_bell, sim.SimulationConfig{}) or {
		panic(err)
	}
	dm_noisy.apply_kraus(sim.depolarizing_channel(0.2) or { panic(err) }, [0]) or { panic(err) }
	dm_noisy.apply_kraus(sim.amplitude_damping_channel(0.15) or { panic(err) }, [1]) or {
		panic(err)
	}
	exps := pauli_tomography_expectations(dm_noisy) or { panic(err) }
	dm_rec := reconstruct_density_matrix_from_pauli(2, exps, sim.SimulationConfig{}) or {
		panic(err)
	}
	assert dm_rec.is_valid_state(1e-10)
	assert approx_eq(fidelity(dm_noisy, dm_rec) or { panic(err) }, 1.0, 1e-9)
}
