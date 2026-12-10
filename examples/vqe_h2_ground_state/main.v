module main

import math
import vql.algo

fn main() {
	res := algo.vqe_optimize_h2(0.735, 120) or { panic(err) }
	println('VQE H2 (STO-3G, R=0.735 A) converged in ${res.iterations} iterations')
	println('  VQE energy:   ${res.energy:.8f} Ha')
	println('  Exact energy: ${res.exact_energy:.8f} Ha')
	println('  Error:        ${math.abs(res.energy - res.exact_energy):.2e} Ha')
	println('  Params:       ${res.params}')
}
