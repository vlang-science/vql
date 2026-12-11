module main

import vql.qec
import vql.sim

fn main() {
	// 1. 64-shot bit-packed Pauli-frame circuit sampling on a 3-qubit bit-flip syndrome circuit
	mut nc := sim.new_noisy_clifford_circuit(5) or { panic(err) }
	for q in 0 .. 3 {
		nc.depolarize1(q, 0.01) or { panic(err) }
	}
	nc.cx(0, 3) or { panic(err) }
	nc.cx(1, 3) or { panic(err) }
	nc.cx(1, 4) or { panic(err) }
	nc.cx(2, 4) or { panic(err) }
	m0 := nc.measure(3, 0.005) or { panic(err) }
	m1 := nc.measure(4, 0.005) or { panic(err) }
	nc.detector([m0]) or { panic(err) }
	nc.detector([m1]) or { panic(err) }
	pf := nc.sample_detectors(2048, sim.SimulationConfig{
		use_seed: true
		seed:     42
	}) or { panic(err) }
	mut triggered := 0
	for s in 0 .. pf.shots {
		if (pf.detector(s, 0) or { panic(err) }) == 1 || (pf.detector(s, 1) or { panic(err) }) == 1 {
			triggered++
		}
	}
	println('Pauli-frame 2048 shots: ${triggered} shots triggered a syndrome detector')

	// 2. O(n alpha(n)) Union-Find decoding across d = 3, 5, 7 rotated surface codes
	p_phys := 0.03
	for d in [3, 5, 7] {
		code := qec.rotated_surface_code(d) or { panic(err) }
		dem := qec.dem_from_x_noise(code, p_phys) or { panic(err) }
		uf := qec.new_union_find_decoder(dem) or { panic(err) }
		batch := dem.sample_detectors(4000, u64(900 + d)) or { panic(err) }
		ler := uf.decode_dem_batch(batch) or { panic(err) }
		println('Surface [[${code.n},1,${d}]] Union-Find LER (p_X=${p_phys}): ${ler:.4f}')
	}
}
