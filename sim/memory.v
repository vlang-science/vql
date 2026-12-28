module sim

import os
import strconv

// default_max_memory_bytes is the workstation-safe default memory budget (512 MiB) for simulators.
pub const default_max_memory_bytes = i64(512 * 1024 * 1024)

// max_statevector_qubits is the hard upper bound on qubit count for StateVector memory estimation.
pub const max_statevector_qubits = 60

// max_statevector_slice_qubits is the maximum StateVector qubit count whose 2^n length fits in V's 32-bit slice length.
pub const max_statevector_slice_qubits = 30

// max_density_matrix_qubits is the hard upper bound on qubit count for DensityMatrix memory estimation.
pub const max_density_matrix_qubits = 30

// max_density_matrix_slice_qubits is the maximum DensityMatrix qubit count whose 4^n length fits in V's 32-bit slice length.
pub const max_density_matrix_slice_qubits = 15

// max_stabilizer_qubits is the hard upper bound on qubit count for StabilizerTableau estimation.
pub const max_stabilizer_qubits = 32768

// max_mps_qubits is the hard upper bound on qubit count for MatrixProductState estimation.
pub const max_mps_qubits = 100000

// max_mps_bond_dim is the hard upper bound on MPS bond dimension chi for checked estimation.
pub const max_mps_bond_dim = 4096

const max_i64 = i64(9223372036854775807)
const max_i32 = i64(2147483647)
// Allocations up to 4 MiB are checked against cfg.max_memory_bytes directly without
// invoking a per-call /proc/meminfo syscall; larger allocations always clamp to host MemAvailable.
const host_mem_check_threshold = i64(4 * 1024 * 1024)

// SimulationConfig controls memory admission limits, host RAM clamping, and PRNG reproducibility.
pub struct SimulationConfig {
pub:
	max_memory_bytes i64  = default_max_memory_bytes
	respect_host_mem bool = true
	seed             u64
	use_seed         bool
}

// available_host_memory_bytes reads Linux `/proc/meminfo` `MemAvailable` and returns available RAM in bytes.
pub fn available_host_memory_bytes() !i64 {
	content := os.read_file('/proc/meminfo') or {
		return error('vql.sim: failed to read /proc/meminfo: ${err}')
	}
	for line in content.split_into_lines() {
		if line.starts_with('MemAvailable:') {
			fields := line.fields()
			if fields.len < 2 {
				return error('vql.sim: malformed MemAvailable line in /proc/meminfo')
			}
			kb := strconv.parse_int(fields[1], 10, 64) or {
				return error('vql.sim: invalid MemAvailable value in /proc/meminfo')
			}
			if kb < 0 || kb > max_i64 / 1024 {
				return error('vql.sim: MemAvailable value out of i64 range')
			}
			return kb * 1024
		}
	}
	return error('vql.sim: MemAvailable entry not found in /proc/meminfo')
}

// effective_memory_limit returns the active byte budget after optionally clamping to Linux host MemAvailable.
pub fn effective_memory_limit(cfg SimulationConfig) i64 {
	mut limit := cfg.max_memory_bytes
	if limit <= 0 {
		return 0
	}
	if cfg.respect_host_mem {
		if host_avail := available_host_memory_bytes() {
			if host_avail < limit {
				limit = host_avail
			}
		}
	}
	return limit
}

// estimate_statevector_bytes computes exact `16 * 2^num_qubits` bytes using checked `i64` arithmetic.
pub fn estimate_statevector_bytes(num_qubits int) !i64 {
	if num_qubits < 0 || num_qubits > max_statevector_qubits {
		return error('vql.sim: state-vector num_qubits=${num_qubits} outside allowed range [0, ${max_statevector_qubits}]')
	}
	elems := i64(1) << u64(num_qubits)
	if elems > max_i64 / 16 {
		return error('vql.sim: estimated state-vector memory overflows i64 for ${num_qubits} qubits')
	}
	return i64(16) * elems
}

// estimate_density_matrix_bytes computes exact `16 * 4^num_qubits` bytes using checked `i64` arithmetic.
pub fn estimate_density_matrix_bytes(num_qubits int) !i64 {
	if num_qubits < 0 || num_qubits > max_density_matrix_qubits {
		return error('vql.sim: density-matrix num_qubits=${num_qubits} outside allowed range [0, ${max_density_matrix_qubits}]')
	}
	elems := i64(1) << u64(2 * num_qubits)
	if elems > max_i64 / 16 {
		return error('vql.sim: estimated density-matrix memory overflows i64 for ${num_qubits} qubits')
	}
	return i64(16) * elems
}

// estimate_stabilizer_bytes computes `(2*num_qubits + 1)^2` bytes for the Aaronson-Gottesman tableau.
pub fn estimate_stabilizer_bytes(num_qubits int) !i64 {
	if num_qubits < 0 || num_qubits > max_stabilizer_qubits {
		return error('vql.sim: stabilizer num_qubits=${num_qubits} outside allowed range [0, ${max_stabilizer_qubits}]')
	}
	side := i64(2) * i64(num_qubits) + 1
	if side > max_i64 / side {
		return error('vql.sim: estimated stabilizer tableau memory overflows i64 for ${num_qubits} qubits')
	}
	return side * side
}

// check_statevector_admission verifies that `estimate_statevector_bytes(num_qubits)` fits within `cfg` and 32-bit slice limits.
pub fn check_statevector_admission(num_qubits int, cfg SimulationConfig) !i64 {
	required := estimate_statevector_bytes(num_qubits)!
	if num_qubits > max_statevector_slice_qubits {
		return error('vql.sim: state-vector element count 2^${num_qubits} exceeds 32-bit slice element limit (${max_i32})')
	}
	if cfg.max_memory_bytes <= 0 || required > cfg.max_memory_bytes {
		return error('vql.sim: estimated state-vector memory ${required} bytes exceeds limit ${cfg.max_memory_bytes} bytes for ${num_qubits} qubits')
	}
	if cfg.respect_host_mem && required > host_mem_check_threshold {
		limit := effective_memory_limit(cfg)
		if limit <= 0 || required > limit {
			return error('vql.sim: estimated state-vector memory ${required} bytes exceeds limit ${limit} bytes for ${num_qubits} qubits')
		}
	}
	return required
}

// check_density_matrix_admission verifies that `estimate_density_matrix_bytes(num_qubits)` fits within `cfg` and 32-bit slice limits.
pub fn check_density_matrix_admission(num_qubits int, cfg SimulationConfig) !i64 {
	required := estimate_density_matrix_bytes(num_qubits)!
	if num_qubits > max_density_matrix_slice_qubits {
		return error('vql.sim: density-matrix element count 4^${num_qubits} exceeds 32-bit slice element limit (${max_i32})')
	}
	limit := effective_memory_limit(cfg)
	if limit <= 0 || required > limit {
		return error('vql.sim: estimated density-matrix memory ${required} bytes exceeds limit ${limit} bytes for ${num_qubits} qubits')
	}
	return required
}

// check_stabilizer_admission verifies that `estimate_stabilizer_bytes(num_qubits)` fits within `cfg` and 32-bit slice limits.
pub fn check_stabilizer_admission(num_qubits int, cfg SimulationConfig) !i64 {
	required := estimate_stabilizer_bytes(num_qubits)!
	tableau_elems := (i64(2) * i64(num_qubits) + 1) * i64(num_qubits)
	if tableau_elems > max_i32 {
		return error('vql.sim: stabilizer tableau element count ${tableau_elems} exceeds 32-bit slice element limit (${max_i32})')
	}
	limit := effective_memory_limit(cfg)
	if limit <= 0 || required > limit {
		return error('vql.sim: estimated stabilizer memory ${required} bytes exceeds limit ${limit} bytes for ${num_qubits} qubits')
	}
	return required
}

// estimate_mps_bytes computes worst-case `O(num_qubits * max_bond_dim^2)` bytes for an MPS plus SVD workspace.
pub fn estimate_mps_bytes(num_qubits int, max_bond_dim int) !i64 {
	if num_qubits <= 0 || num_qubits > max_mps_qubits {
		return error('vql.sim: mps num_qubits=${num_qubits} outside allowed range [1, ${max_mps_qubits}]')
	}
	if max_bond_dim <= 0 || max_bond_dim > max_mps_bond_dim {
		return error('vql.sim: mps max_bond_dim=${max_bond_dim} outside allowed range [1, ${max_mps_bond_dim}]')
	}
	chi2 := i64(max_bond_dim) * i64(max_bond_dim)
	if chi2 > max_i64 / (i64(32) * i64(num_qubits) + 128) {
		return error('vql.sim: estimated MPS memory overflows i64 for ${num_qubits} qubits and chi=${max_bond_dim}')
	}
	return (i64(32) * i64(num_qubits) + 128) * chi2
}

// check_mps_admission verifies that `estimate_mps_bytes(num_qubits, max_bond_dim)` fits within `cfg` and 32-bit slice limits.
pub fn check_mps_admission(num_qubits int, max_bond_dim int, cfg SimulationConfig) !i64 {
	required := estimate_mps_bytes(num_qubits, max_bond_dim)!
	svd_elems := i64(4) * i64(max_bond_dim) * i64(max_bond_dim)
	if svd_elems > max_i32 {
		return error('vql.sim: MPS SVD workspace element count ${svd_elems} exceeds 32-bit slice element limit (${max_i32})')
	}
	limit := effective_memory_limit(cfg)
	if limit <= 0 || required > limit {
		return error('vql.sim: estimated MPS memory ${required} bytes exceeds limit ${limit} bytes for ${num_qubits} qubits (chi=${max_bond_dim})')
	}
	return required
}
