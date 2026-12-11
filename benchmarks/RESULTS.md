# VQL v0.3.0 Benchmark Results

Measured on **2026-12-11** with pinned single-core execution (`taskset -c 0`) and AVX2/FMA
production builds.

## Environment & Flags

- **Host:** `x86_64` AMD Ryzen 9 5900X (`Linux-7.3.8-arch1-1-x86_64-with-glibc2.44`)
- **Compiler:** `V 0.5.3 60dc762` / `gcc (GCC) 16.2.1 20260810`
- **Python / NumPy:** `Python 3.14.10` / `NumPy 2.5.5`
- **VQL build flags:**
  `v -no-parallel -prod -no-prod-options -cc gcc` with
  `-cflags -O3 -cflags -march=native -cflags -mavx2 -cflags -mfma -cflags -fno-lto`
- **C11 build flags:** `gcc -std=c11 -O3 -march=native -mavx2 -mfma -lm`
- **Pinning:** `taskset -c 0`, `VJOBS=1`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`
- **Reproduce:** `python3 benchmarks/run_benchmarks.py`

## 1. StateVector (4-layer RY + RZ + linear CX)

| Qubits (`n`) | Iters | VQL v0.2.0 (ms) | VQL v0.3.0 (ms) | C11 Ref (ms) | NumPy 2.5.5 (ms) | VQL vs NumPy | VQL / C11 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `n = 8` | 30 | 0.206 | **0.028** | 0.004 | 0.344 | **12.48x** | 6.57x |
| `n = 12` | 15 | 3.727 | **0.136** | 0.089 | 2.640 | **19.41x** | 1.52x |
| `n = 14` | 8 | 17.661 | **0.548** | 0.397 | 11.442 | **20.86x** | 1.38x |
| `n = 16` | 4 | — | **2.393** | 1.942 | 49.063 | **20.50x** | 1.23x |

*Note: VQL v0.2.0 baseline at `n = 8, 12, 14` was measured on the same host prior to the
zero-alloc kernel, 1-qubit gate fusion, and AVX2/FMA optimizations
(`n = 14`: `17.661 ms -> 0.548 ms`, **32.2x faster**).*

## 2. StabilizerTableau GHZ + Measurement

| Qubits (`n`) | Iters | VQL v0.2.0 (ms) | VQL v0.3.0 (ms) | Speedup vs v0.2.0 |
|---|---:|---:|---:|---:|
| `n = 100` | 10 | 2.649 | **0.090** | **29.4x** |
| `n = 200` | 10 | 19.419 | **0.348** | **55.8x** |
| `n = 500` | 3 | — | **2.694** | — |

## 3. Pauli-Frame QEC Batch Sampler (10,000 Shots, Rotated Surface Code)

| Distance (`d`) | Total Qubits | Ops / Shot | Mean Time (ms) | Throughput (M shot-gates/s) |
|---|---:|---:|---:|---:|
| `d = 5` | 49 | 1,285 | **3.809** | **3,373.35** |
| `d = 7` | 97 | 3,703 | **10.214** | **3,625.26** |

## 4. Reverse-Mode Adjoint Differentiation vs Parameter-Shift (4-layer HEA, TFIM)

| Qubits (`n`) | Params (`P`) | Adjoint (ms) | Parameter-Shift (ms) | Speedup |
|---|---:|---:|---:|---:|
| `n = 8` | 40 | **0.083** | 3.601 | **43.45x** |
| `n = 10` | 50 | **0.160** | 6.790 | **42.39x** |
| `n = 12` | 60 | **0.566** | 25.596 | **45.21x** |

## 5. Lindblad Master Equation RK4 & Matrix Product State

| Workload | Size | Steps / Chi | Mean Time (ms) |
|---|---|---|---:|
| Lindblad RK4 | `n = 2` | 20 steps | **0.042** |
| Lindblad RK4 | `n = 4` | 20 steps | **0.314** |
| MPS GHZ + RZ | `n = 30` | `chi = 8` | **0.040** |
| MPS GHZ + RZ | `n = 50` | `chi = 8` | **0.059** |
