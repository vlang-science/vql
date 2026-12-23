#!/usr/bin/env -S v run

// Reproducible benchmark runner comparing VQL (-prod AVX2/FMA) against NumPy and C11 baselines.
import os
import x.json2

const py_numpy_bench = r'
import json, math, os, platform, sys, time
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np

if hasattr(os, "sched_setaffinity"):
    try:
        os.sched_setaffinity(0, {0})
    except OSError:
        pass

def bench_sv(num_qubits, layers, iters):
    def run_once():
        state = np.zeros(1 << num_qubits, dtype=np.complex128)
        state[0] = 1.0
        for l in range(layers):
            for q in range(num_qubits):
                angle = 0.37 * (q + 1) + 0.19 * (l + 1)
                c_y, s_y = math.cos(angle * 0.5), math.sin(angle * 0.5)
                ry = np.array([[c_y, -s_y], [s_y, c_y]], dtype=np.complex128)
                c_z, s_z = math.cos(angle * 0.25), math.sin(angle * 0.25)
                rz = np.array([[c_z - 1j * s_z, 0], [0, c_z + 1j * s_z]], dtype=np.complex128)
                u = rz @ ry
                shape = (1 << (num_qubits - 1 - q), 2, 1 << q)
                sv = state.reshape(shape)
                state = np.einsum("ab,ibj->iaj", u, sv).reshape(-1)
            for q in range(num_qubits - 1):
                hi = num_qubits - 2 - q
                lo = q
                sv = state.reshape(1 << hi, 2, 2, 1 << lo).copy()
                tmp = sv[:, 0, 1, :].copy()
                sv[:, 0, 1, :] = sv[:, 1, 1, :]
                sv[:, 1, 1, :] = tmp
                state = sv.reshape(-1)
        return state[0]
    _ = run_once()
    t0 = time.perf_counter()
    for _ in range(iters):
        _ = run_once()
    return ((time.perf_counter() - t0) * 1000.0) / iters

if sys.argv[1] == "--info":
    print(f"{platform.python_version()}|{np.__version__}")
else:
    specs = json.loads(sys.argv[1])
    out = {str(s["n"]): bench_sv(s["n"], s["layers"], s["iters"]) for s in specs}
    print(json.dumps(out))
'

fn pinned_cmd(cmd []string) []string {
	if _ := os.find_abs_path_of_executable('taskset') {
		mut full := ['taskset', '-c', '0']
		full << cmd
		return full
	}
	return cmd
}

fn run_cmd(cmd []string) !string {
	res := os.exec(cmd)
	if res.exit_code != 0 {
		return error('command ${cmd.join(' ')} failed (exit=${res.exit_code}): ${res.output}')
	}
	return res.output
}

fn compile_and_run_benchmarks(vql_root string) !([]map[string]json2.Any, map[int]f64) {
	tmp_path := os.join_path(os.temp_dir(), 'vql_bench_${os.getpid()}')
	os.mkdir_all(tmp_path)!
	defer {
		os.rmdir_all(tmp_path) or {}
	}

	vmod_dir := os.join_path(tmp_path, 'vmods')
	os.mkdir_all(vmod_dir)!
	os.symlink(vql_root, os.join_path(vmod_dir, 'vql'))!
	vql_bin := os.join_path(tmp_path, 'vql_bench.bin')
	c_bin := os.join_path(tmp_path, 'c_ref.bin')

	v_cmd := [
		'v',
		'-no-parallel',
		'-prod',
		'-no-prod-options',
		'-cc',
		'gcc',
		'-cflags',
		'-O3',
		'-cflags',
		'-march=native',
		'-cflags',
		'-mavx2',
		'-cflags',
		'-mfma',
		'-cflags',
		'-fno-lto',
		'-o',
		vql_bin,
		os.join_path(vmod_dir, 'vql', 'benchmarks', 'vql_bench.v'),
	]
	vmod_env := '${vmod_dir}:${os.join_path(os.home_dir(), '.vmodules')}'
	os.setenv('VJOBS', '1', true)
	os.setenv('VMODULES', vmod_env, true)

	mut compile_cmd := v_cmd.clone()
	if os.getenv('CI') != 'true' {
		if _ := os.find_abs_path_of_executable('systemd-run') {
			compile_cmd = [
				'flock',
				'-x',
				'/tmp/vlang_science_v.lock',
				'systemd-run',
				'--user',
				'--scope',
				'--quiet',
				'--working-directory=${tmp_path}',
				'-p',
				'MemoryHigh=1G',
				'-p',
				'MemoryMax=1536M',
				'-p',
				'MemorySwapMax=0',
				'-p',
				'CPUQuota=150%',
				'-p',
				'TasksMax=64',
				'/usr/bin/env',
				'VJOBS=1',
				'VMODULES=${vmod_env}',
			]
			compile_cmd << v_cmd
		}
	}
	run_cmd(compile_cmd)!

	gcc_cmd := [
		'gcc',
		'-std=c11',
		'-O3',
		'-march=native',
		'-mavx2',
		'-mfma',
		'-Wall',
		'-Wextra',
		os.join_path(vql_root, 'benchmarks', 'c_ref.c'),
		'-lm',
		'-o',
		c_bin,
	]
	run_cmd(gcc_cmd)!

	vql_out := run_cmd(pinned_cmd([vql_bin]))!
	c_out := run_cmd(pinned_cmd([c_bin]))!

	mut vql_rows := []map[string]json2.Any{}
	for line in vql_out.split_into_lines() {
		trimmed := line.trim_space()
		if trimmed.len > 0 {
			vql_rows << json2.decode[json2.Any](trimmed)!.as_map()
		}
	}
	mut c_map := map[int]f64{}
	for line in c_out.split_into_lines() {
		trimmed := line.trim_space()
		if trimmed.len > 0 {
			row := json2.decode[json2.Any](trimmed)!.as_map()
			n := (row['n'] or { json2.Any(0) }).int()
			c_map[n] = (row['mean_ms'] or { json2.Any(0.0) }).f64()
		}
	}
	return vql_rows, c_map
}

fn print_help() {
	println('Usage: run_benchmarks.vsh')
	println('')
	println('Reproducible benchmark runner comparing VQL (-prod AVX2/FMA) against NumPy and C11 baselines.')
}

fn main() {
	for arg in os.args[1..] {
		if arg == '-h' || arg == '--help' {
			print_help()
			exit(0)
		} else {
			eprintln('Unknown option: ${arg}')
			exit(2)
		}
	}

	os.setenv('OPENBLAS_NUM_THREADS', '1', true)
	os.setenv('OMP_NUM_THREADS', '1', true)

	vql_root := os.real_path(os.dir(@DIR))
	v_ver := (os.exec(['v', '--version'])).output.trim_space()
	gcc_lines := (os.exec(['gcc', '--version'])).output.split_into_lines()
	gcc_ver := if gcc_lines.len > 0 { gcc_lines[0].trim_space() } else { 'unknown' }
	u := os.uname()

	py_info_res := os.exec(['python3', '-c', py_numpy_bench, '--info'])
	mut py_ver := 'unavailable'
	mut np_ver := 'unavailable'
	if py_info_res.exit_code == 0 {
		parts := py_info_res.output.trim_space().split('|')
		if parts.len == 2 {
			py_ver = parts[0]
			np_ver = parts[1]
		}
	}

	println('Host: ${u.machine} / ${u.sysname} ${u.release}')
	println('V: ${v_ver} | GCC: ${gcc_ver}')
	println('Python: ${py_ver} | NumPy: ${np_ver}')
	println('Flags: -O3 -march=native -mavx2 -mfma -fno-lto (taskset -c 0, VJOBS=1, OPENBLAS_NUM_THREADS=1)')
	println('')

	rows, c_map := compile_and_run_benchmarks(vql_root) or {
		eprintln('Error: ${err}')
		exit(1)
	}

	mut sv_specs := []map[string]int{}
	for row in rows {
		if (row['kind'] or { json2.Any('') }).str() == 'statevector' {
			sv_specs << {
				'n':      (row['n'] or { json2.Any(0) }).int()
				'layers': (row['layers'] or { json2.Any(0) }).int()
				'iters':  (row['iters'] or { json2.Any(0) }).int()
			}
		}
	}

	mut np_map := map[string]f64{}
	if sv_specs.len > 0 && np_ver != 'unavailable' {
		np_out := run_cmd(pinned_cmd(['python3', '-c', py_numpy_bench, json2.encode(sv_specs)])) or {
			eprintln('Error running NumPy baseline: ${err}')
			exit(1)
		}
		decoded := json2.decode[json2.Any](np_out.trim_space()) or {
			eprintln('Error decoding NumPy output: ${err}')
			exit(1)
		}
		for k, v in decoded.as_map() {
			np_map[k] = v.f64()
		}
	}

	for row in rows {
		kind := (row['kind'] or { json2.Any('') }).str()
		if kind == 'statevector' {
			n := (row['n'] or { json2.Any(0) }).int()
			iters := (row['iters'] or { json2.Any(0) }).int()
			mean_ms := (row['mean_ms'] or { json2.Any(0.0) }).f64()
			c_ms := c_map[n] or { 0.0 }
			np_ms := np_map['${n}'] or { 0.0 }
			vs_np := if mean_ms > 0 && np_ms > 0 { np_ms / mean_ms } else { 0.0 }
			vs_c := if c_ms > 0 { mean_ms / c_ms } else { 0.0 }
			println('StateVector n=${n:2} (4L, ${iters:2} iters): VQL=${mean_ms:.3} ms | C11=${c_ms:.3} ms | NumPy=${np_ms:.3} ms | vs_NumPy=${vs_np:.2}x | VQL/C11=${vs_c:.2}x')
		} else if kind == 'stabilizer_ghz' {
			n := (row['n'] or { json2.Any(0) }).int()
			iters := (row['iters'] or { json2.Any(0) }).int()
			mean_ms := (row['mean_ms'] or { json2.Any(0.0) }).f64()
			println('Stabilizer GHZ n=${n:3} (${iters:2} iters): VQL=${mean_ms:.3} ms')
		} else if kind == 'pauli_frame' {
			d := (row['d'] or { json2.Any(0) }).int()
			shots := (row['shots'] or { json2.Any(0) }).int()
			ops := (row['ops'] or { json2.Any(0) }).int()
			mean_ms := (row['mean_ms'] or { json2.Any(0.0) }).f64()
			mps := (row['m_shot_gates_per_sec'] or { json2.Any(0.0) }).f64()
			println('PauliFrame Surface d=${d} (${shots} shots, ${ops} ops/shot): VQL=${mean_ms:.3} ms | ${mps:.2} M shot-gates/s')
		} else if kind == 'adjoint' {
			n := (row['n'] or { json2.Any(0) }).int()
			adj_ms := (row['adjoint_ms'] or { json2.Any(0.0) }).f64()
			ps_ms := (row['param_shift_ms'] or { json2.Any(0.0) }).f64()
			sp := (row['speedup'] or { json2.Any(0.0) }).f64()
			println('Adjoint Diff n=${n:2} (4L): Adjoint=${adj_ms:.3} ms | ParamShift=${ps_ms:.3} ms | speedup=${sp:.2}x')
		} else if kind == 'lindblad_rk4' {
			n := (row['n'] or { json2.Any(0) }).int()
			steps := (row['steps'] or { json2.Any(0) }).int()
			mean_ms := (row['mean_ms'] or { json2.Any(0.0) }).f64()
			println('Lindblad RK4 n=${n} (${steps} steps): VQL=${mean_ms:.3} ms')
		} else if kind == 'mps_ghz' {
			n := (row['n'] or { json2.Any(0) }).int()
			chi := (row['chi'] or { json2.Any(0) }).int()
			iters := (row['iters'] or { json2.Any(0) }).int()
			mean_ms := (row['mean_ms'] or { json2.Any(0.0) }).f64()
			println('MPS GHZ+RZ n=${n:2} chi=${chi} (${iters} iters): VQL=${mean_ms:.3} ms')
		}
	}
}
