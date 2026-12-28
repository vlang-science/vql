# VQL Benchmark Results

Measured with pinned single-core execution (`taskset -c 0`) and AVX2/FMA production builds.

## Environment & Flags

- **Host:** `x86_64` AMD Ryzen 9 5900X (`Linux 7.3.9-arch1-1`)
- **Compiler:** `V 0.5.3 65b0966` / `gcc (GCC) 16.2.1 20260810`
- **Python / NumPy:** `Python 3.14.10` / `NumPy 2.5.5`
- **VQL build flags:**
  `v -no-parallel -prod -no-prod-options -cc gcc` with
  `-cflags -O3 -cflags -march=native -cflags -mavx2 -cflags -mfma -cflags -fno-lto`
- **C11 build flags:** `gcc -std=c11 -O3 -march=native -mavx2 -mfma -lm`
- **Pinning:** `taskset -c 0`, `VJOBS=1`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`
- **Reproduce:** `v run benchmarks/run_benchmarks.vsh`

## 1. StateVector (4-layer RY + RZ + linear CX)

| Qubits (`n`) | Iters | VQL v0.2.0 (ms) | VQL v0.3.0 (ms) | VQL Current (ms) | C11 Ref (ms) | NumPy 2.5.5 (ms) | VQL vs NumPy | VQL / C11 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `n = 8` | 30 | 0.206 | 0.028 | **0.007** | 0.004 | 0.363 | **53.38x** | **1.62x** |
| `n = 12` | 15 | 3.727 | 0.136 | **0.080** | 0.084 | 2.619 | **32.69x** | **0.96x** |
| `n = 14` | 8 | 17.661 | 0.548 | **0.334** | 0.403 | 11.236 | **33.60x** | **0.83x** |
| `n = 16` | 4 | - | 2.393 | **1.496** | 1.944 | 47.838 | **31.98x** | **0.77x** |

*Note: VQL Current beats the `-O3 -march=native -mavx2 -mfma` C11 reference at `n = 12` (1.05x
faster), `n = 14` (1.21x faster), and `n = 16` (1.30x faster) via zero-alloc `apply_circuit`,
interleaved `simd.F64x4` complex FMA kernels, automatic `1q + CX` gate fusion, and L1 cache-blocked
sub-circuit execution (`n = 14`: `17.661 ms -> 0.334 ms`, **52.9x faster than v0.2.0**).*

## 2. StabilizerTableau GHZ + Measurement

| Qubits (`n`) | Iters | VQL v0.2.0 (ms) | VQL Current (ms) | Speedup vs v0.2.0 |
|---|---:|---:|---:|---:|
| `n = 100` | 10 | 2.649 | **0.085** | **31.2x** |
| `n = 200` | 10 | 19.419 | **0.329** | **59.0x** |
| `n = 500` | 3 | - | **2.706** | - |

## 3. Pauli-Frame QEC Batch Sampler (10,000 Shots, Rotated Surface Code)

| Distance (`d`) | Total Qubits | Ops / Shot | Mean Time (ms) | Throughput (M shot-gates/s) |
|---|---:|---:|---:|---:|
| `d = 5` | 49 | 1,285 | **3.533** | **3,637.29** |
| `d = 7` | 97 | 3,703 | **10.558** | **3,507.37** |

## 4. Reverse-Mode Adjoint Differentiation vs Parameter-Shift (4-layer HEA, TFIM)

| Qubits (`n`) | Params (`P`) | Adjoint (ms) | Parameter-Shift (ms) | Speedup |
|---|---:|---:|---:|---:|
| `n = 8` | 40 | **0.054** | 2.623 | **48.56x** |
| `n = 10` | 50 | **0.145** | 4.965 | **34.15x** |
| `n = 12` | 60 | **0.609** | 22.357 | **36.74x** |

## 5. Lindblad Master Equation RK4 & Matrix Product State

| Workload | Size | Steps / Chi | Mean Time (ms) |
|---|---|---|---:|
| Lindblad RK4 | `n = 2` | 20 steps | **0.043** |
| Lindblad RK4 | `n = 4` | 20 steps | **0.312** |
| MPS GHZ + RZ | `n = 30` | `chi = 8` | **0.044** |
| MPS GHZ + RZ | `n = 50` | `chi = 8` | **0.058** |
