module main

import vql.algo
import vql.sim

fn main() {
	bell := algo.bell_pair(0, 1) or { panic(err) }
	dep := sim.depolarizing_channel(0.25) or { panic(err) }
	ad := sim.amplitude_damping_channel(0.30) or { panic(err) }

	mut dm := sim.simulate_density_matrix(bell, sim.SimulationConfig{}) or { panic(err) }
	dm.apply_kraus(dep, [0]) or { panic(err) }
	dm.apply_kraus(ad, [1]) or { panic(err) }

	noise_ops := [
		sim.TrajectoryNoiseOp{
			op_index: 1
			channel:  dep
			targets:  [0]
		},
		sim.TrajectoryNoiseOp{
			op_index: 1
			channel:  ad
			targets:  [1]
		},
	]
	traj := sim.simulate_trajectories(bell, noise_ops, 4000, false, sim.SimulationConfig{
		use_seed: true
		seed:     2026
	}) or { panic(err) }

	println('Exact DensityMatrix probs:       ${dm.probabilities()}')
	println('4000-Trajectory ensemble probs:  ${traj.mean_probs}')
}
