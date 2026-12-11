#!/usr/bin/env python3
"""Reproducible benchmark runner comparing VQL (-prod AVX2/FMA) against NumPy and C11 baselines."""

from __future__ import annotations

import json
import math
import os
import platform
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

VQL_ROOT = Path(__file__).resolve().parent.parent


def pinned_cmd(cmd: list[str]) -> list[str]:
    if shutil.which("taskset"):
        return ["taskset", "-c", "0", *cmd]
    return cmd


def pin_self_cpu0() -> None:
    if hasattr(os, "sched_setaffinity"):
        try:
            os.sched_setaffinity(0, {0})
        except OSError:
            pass


def numpy_statevector_bench(num_qubits: int, layers: int, iters: int) -> float:
    def run_once() -> complex:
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


def compile_and_run_benchmarks() -> tuple[list[dict], dict[int, float]]:
    with tempfile.TemporaryDirectory(prefix="vql_bench_") as tmp:
        tmp_path = Path(tmp)
        vmod_dir = tmp_path / "vmods"
        vmod_dir.mkdir(parents=True, exist_ok=True)
        (vmod_dir / "vql").symlink_to(VQL_ROOT)
        vql_bin = tmp_path / "vql_bench.bin"
        c_bin = tmp_path / "c_ref.bin"

        v_cmd = [
            "v",
            "-no-parallel",
            "-prod",
            "-no-prod-options",
            "-cc",
            "gcc",
            "-cflags",
            "-O3",
            "-cflags",
            "-march=native",
            "-cflags",
            "-mavx2",
            "-cflags",
            "-mfma",
            "-cflags",
            "-fno-lto",
            "-o",
            str(vql_bin),
            str(vmod_dir / "vql" / "benchmarks" / "vql_bench.v"),
        ]
        vmod_env = f"{vmod_dir}:{Path.home() / '.vmodules'}"
        if shutil.which("systemd-run") and os.environ.get("CI") != "true":
            cmd = [
                "flock",
                "-x",
                "/tmp/vlang_science_v.lock",
                "systemd-run",
                "--user",
                "--scope",
                "--quiet",
                f"--working-directory={tmp_path}",
                "-p",
                "MemoryHigh=1G",
                "-p",
                "MemoryMax=1536M",
                "-p",
                "MemorySwapMax=0",
                "-p",
                "CPUQuota=150%",
                "-p",
                "TasksMax=64",
                "/usr/bin/env",
                "VJOBS=1",
                f"VMODULES={vmod_env}",
                *v_cmd,
            ]
        else:
            cmd = v_cmd
        env = os.environ.copy()
        env["VJOBS"] = "1"
        env["VMODULES"] = vmod_env
        subprocess.run(cmd, cwd=tmp_path, env=env, check=True)

        gcc_cmd = [
            "gcc",
            "-std=c11",
            "-O3",
            "-march=native",
            "-mavx2",
            "-mfma",
            "-Wall",
            "-Wextra",
            str(VQL_ROOT / "benchmarks" / "c_ref.c"),
            "-lm",
            "-o",
            str(c_bin),
        ]
        subprocess.run(gcc_cmd, cwd=tmp_path, check=True)

        vql_res = subprocess.run(pinned_cmd([str(vql_bin)]), capture_output=True, text=True, check=True)
        c_res = subprocess.run(pinned_cmd([str(c_bin)]), capture_output=True, text=True, check=True)

        vql_rows = [json.loads(line) for line in vql_res.stdout.strip().splitlines() if line.strip()]
        c_map = {}
        for line in c_res.stdout.strip().splitlines():
            if line.strip():
                row = json.loads(line)
                c_map[row["n"]] = row["mean_ms"]
        return vql_rows, c_map


def main() -> int:
    pin_self_cpu0()
    v_ver = subprocess.check_output(["v", "--version"], text=True).strip()
    gcc_ver = subprocess.check_output(["gcc", "--version"], text=True).splitlines()[0].strip()
    print(f"Host: {platform.machine()} / {platform.platform()}")
    print(f"V: {v_ver} | GCC: {gcc_ver}")
    print(f"Python: {platform.python_version()} | NumPy: {np.__version__}")
    print("Flags: -O3 -march=native -mavx2 -mfma -fno-lto (taskset -c 0, VJOBS=1, OPENBLAS_NUM_THREADS=1)")
    print()

    rows, c_map = compile_and_run_benchmarks()
    for row in rows:
        kind = row["kind"]
        if kind == "statevector":
            n = row["n"]
            np_ms = numpy_statevector_bench(n, row["layers"], row["iters"])
            c_ms = c_map.get(n, 0.0)
            vs_np = np_ms / row["mean_ms"] if row["mean_ms"] > 0 else 0.0
            vs_c = c_ms / row["mean_ms"] if row["mean_ms"] > 0 else 0.0
            print(
                f"StateVector n={n:2d} (4L, {row['iters']:2d} iters): "
                f"VQL={row['mean_ms']:.3f} ms | C11={c_ms:.3f} ms | NumPy={np_ms:.3f} ms | "
                f"vs_NumPy={vs_np:.2f}x | VQL/C11={row['mean_ms']/c_ms:.2f}x"
            )
        elif kind == "stabilizer_ghz":
            print(
                f"Stabilizer GHZ n={row['n']:3d} ({row['iters']:2d} iters): "
                f"VQL={row['mean_ms']:.3f} ms"
            )
        elif kind == "pauli_frame":
            print(
                f"PauliFrame Surface d={row['d']} ({row['shots']} shots, {row['ops']} ops/shot): "
                f"VQL={row['mean_ms']:.3f} ms | {row['m_shot_gates_per_sec']:.2f} M shot-gates/s"
            )
        elif kind == "adjoint":
            print(
                f"Adjoint Diff n={row['n']:2d} (4L): "
                f"Adjoint={row['adjoint_ms']:.3f} ms | ParamShift={row['param_shift_ms']:.3f} ms | "
                f"speedup={row['speedup']:.2f}x"
            )
        elif kind == "lindblad_rk4":
            print(
                f"Lindblad RK4 n={row['n']} ({row['steps']} steps): "
                f"VQL={row['mean_ms']:.3f} ms"
            )
        elif kind == "mps_ghz":
            print(
                f"MPS GHZ+RZ n={row['n']:2d} chi={row['chi']} ({row['iters']} iters): "
                f"VQL={row['mean_ms']:.3f} ms"
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
