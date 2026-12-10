module core

// QubitRegister represents a contiguous named slice of quantum bits in little-endian order (`q_0` = LSB).
pub struct QubitRegister {
pub:
	name  string
	size  int
	start int
}

// ClassicalRegister represents a contiguous named slice of classical measurement bits.
pub struct ClassicalRegister {
pub:
	name  string
	size  int
	start int
}

// new_qubit_register constructs a validated QubitRegister starting at `start` with `size` qubits.
pub fn new_qubit_register(name string, size int, start int) !QubitRegister {
	if name.len == 0 {
		return error('vql.core: qubit register name cannot be empty')
	}
	if size <= 0 {
		return error('vql.core: qubit register size must be positive, got ${size}')
	}
	if start < 0 {
		return error('vql.core: qubit register start index must be non-negative, got ${start}')
	}
	return QubitRegister{
		name:  name
		size:  size
		start: start
	}
}

// new_classical_register constructs a validated ClassicalRegister starting at `start` with `size` bits.
pub fn new_classical_register(name string, size int, start int) !ClassicalRegister {
	if name.len == 0 {
		return error('vql.core: classical register name cannot be empty')
	}
	if size <= 0 {
		return error('vql.core: classical register size must be positive, got ${size}')
	}
	if start < 0 {
		return error('vql.core: classical register start index must be non-negative, got ${start}')
	}
	return ClassicalRegister{
		name:  name
		size:  size
		start: start
	}
}

// bit_mask returns the canonical little-endian bitmask `1 << qubit` for qubit index `qubit`.
pub fn bit_mask(qubit int) !u64 {
	if qubit < 0 || qubit > 62 {
		return error('vql.core: qubit index ${qubit} out of shift range [0, 62]')
	}
	return u64(1) << u64(qubit)
}

// get_qubit_bit extracts the 0/1 bit of `qubit` from little-endian computational basis index `basis_index`.
pub fn get_qubit_bit(basis_index i64, qubit int) int {
	if qubit < 0 || qubit > 62 {
		return 0
	}
	return int((u64(basis_index) >> u64(qubit)) & u64(1))
}

// set_qubit_bit returns `basis_index` with `qubit` set to `bit` (0 or 1) under little-endian ordering.
pub fn set_qubit_bit(basis_index i64, qubit int, bit int) i64 {
	if qubit < 0 || qubit > 62 {
		return basis_index
	}
	mask := u64(1) << u64(qubit)
	if (bit & 1) == 1 {
		return i64(u64(basis_index) | mask)
	}
	return i64(u64(basis_index) & ~mask)
}

// basis_label_le formats a little-endian basis index as `q_{n-1}...q_1 q_0` (MSB on left, `q_0` on right).
pub fn basis_label_le(basis_index i64, num_qubits int) string {
	if num_qubits <= 0 {
		return ''
	}
	mut chars := []u8{len: num_qubits}
	for q in 0 .. num_qubits {
		bit := get_qubit_bit(basis_index, q)
		chars[num_qubits - 1 - q] = if bit == 1 { `1` } else { `0` }
	}
	return chars.bytestr()
}
