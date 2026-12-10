#!/usr/bin/env python3
"""Reproducible benchmark runner comparing VQL (-prod) against NumPy single-threaded baselines."""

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
VMODULES_PARENT = VQL_ROOT.parent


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
                # Apply single-qubit gate via reshape along little-endian qubit q
                shape = (1 << (num_qubits - 1 - q), 2, 1 << q)
                sv = state.reshape(shape)
                state = np.einsum("ab,ibj->iaj", u, sv).reshape(-1)
            for q in range(num_qubits - 1):
                # CX(q, q+1)
                hi = num_qubits - 2 - q
                lo = q
                sv = state.reshape(1 << hi, 2, 2, 1 << lo).copy()
                # When ctrl (q, bit 0 -> inner axis 2) == 1, swap target (q+1, outer axis 1)
                tmp = sv[:, 0, 1, :].copy()
                sv[:, 0, 1, :] = sv[:, 1, 1, :]
                sv[:, 1, 1, :] = tmp
                state = sv.reshape(-1)
        return state[0]

    # Warmup
    _ = run_once()
    t0 = time.perf_counter()
    for _ in range(iters):
        _ = run_once()
    return ((time.perf_counter() - t0) * 1000.0) / iters


def compile_and_run_vql_bench() -> list[dict]:
    with tempfile.TemporaryDirectory(prefix="vql_bench_") as tmp:
        tmp_path = Path(tmp)
        vmod_dir = tmp_path / "vmods"
        vmod_dir.mkdir(parents=True, exist_ok=True)
        (vmod_dir / "vql").symlink_to(VQL_ROOT)
        bin_path = tmp_path / "vql_bench.bin"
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
            "-fno-lto",
            "-o",
            str(bin_path),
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
        res = subprocess.run([str(bin_path)], capture_output=True, text=True, check=True)
        return [json.loads(line) for line in res.stdout.strip().splitlines() if line.strip()]


def main() -> int:
    v_ver = subprocess.check_output(["v", "--version"], text=True).strip()
    print(f"Host: {platform.machine()} / {platform.platform()}")
    print(f"V: {v_ver}")
    print(f"Python: {platform.python_version()} | NumPy: {np.__version__}")
    print("Flags: v -no-parallel -prod -no-prod-options -cc gcc -cflags -O3 -cflags -fno-lto (VJOBS=1, OPENBLAS_NUM_THREADS=1)")
    print()

    rows = compile_and_run_vql_bench()
    for row in rows:
        if row["kind"] == "statevector":
            np_ms = numpy_statevector_bench(row["n"], row["layers"], row["iters"])
            speedup = np_ms / row["mean_ms"] if row["mean_ms"] > 0 else 0.0
            print(
                f"StateVector n={row['n']:2d} (4 layers, {row['iters']} iters): "
                f"VQL={row['mean_ms']:.3f} ms | NumPy={np_ms:.3f} ms | speedup={speedup:.2f}x"
            )
        elif row["kind"] == "stabilizer_ghz":
            print(
                f"Stabilizer GHZ n={row['n']:3d} ({row['iters']} iters): "
                f"VQL={row['mean_ms']:.3f} ms"
            )
        elif row["kind"] == "mps_ghz":
            print(
                f"MPS GHZ+RZ n={row['n']:2d} chi={row['chi']} ({row['iters']} iters): "
                f"VQL={row['mean_ms']:.3f} ms"
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
