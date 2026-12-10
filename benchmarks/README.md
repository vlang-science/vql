# VQL Reproducible Benchmarks

This directory provides reproducible benchmarks comparing `vql` compiled in production mode
against single-threaded Python/NumPy baselines on identical circuits and warm-up procedures.

## Methodology

- **V compiler flags:** `v -no-parallel -prod -no-prod-options -cc gcc -cflags -O3 -cflags -fno-lto`
- **Thread pinning:** `VJOBS=1`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`
- **Warm-up:** One full circuit evaluation per size runs outside the timing loop.
- **Workloads:**
  - `StateVector`: 4-layer `RY` + `RZ` + linear `CX` entangling circuits (`n = 8, 10, 12, 14`).
  - `StabilizerTableau`: `n`-qubit GHZ + full computational-basis measurement (`n = 100, 200`).
  - `MatrixProductState`: `n`-qubit GHZ + `RZ` layer + `<Z_0 Z_{n-1}>` expectation
    (`n = 30, 50`, `chi = 8`).

## Running

```bash
python3 benchmarks/run_benchmarks.py
```

## Measured Results (2026-12-10)

- **Host:** `x86_64` AMD Ryzen 9 5900X (`Linux-7.3.8-arch1-1-x86_64-with-glibc2.44`)
- **Software:** `V 0.5.3 60dc762`, `Python 3.14.10`, `NumPy 2.5.5`

| Benchmark | Size | Iters | VQL (`-prod`) ms | NumPy ms | Ratio (`NumPy / VQL`) |
|---|---|---|---|---|---|
| StateVector (4 layers) | `n = 8` | 20 | 0.219 | 0.423 | 1.93x |
| StateVector (4 layers) | `n = 10` | 20 | 0.833 | 0.791 | 0.95x |
| StateVector (4 layers) | `n = 12` | 10 | 3.683 | 2.612 | 0.71x |
| StateVector (4 layers) | `n = 14` | 5 | 17.648 | 11.170 | 0.63x |
| Stabilizer GHZ | `n = 100` | 5 | 2.799 | — | — |
| Stabilizer GHZ | `n = 200` | 5 | 19.932 | — | — |
| MPS GHZ + RZ (`chi = 8`) | `n = 30` | 3 | 0.052 | — | — |
| MPS GHZ + RZ (`chi = 8`) | `n = 50` | 3 | 0.059 | — | — |
