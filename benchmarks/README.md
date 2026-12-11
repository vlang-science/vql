# VQL Reproducible Benchmarks

This directory provides reproducible benchmarks comparing `vql` compiled in production mode
against single-threaded Python/NumPy and C11 (`gcc -O3 -march=native -mavx2 -mfma`) baselines
on identical circuits and warm-up procedures.

## Methodology

- **V compiler flags:**
  `v -no-parallel -prod -no-prod-options -cc gcc` with
  `-cflags -O3 -cflags -march=native -cflags -mavx2 -cflags -mfma -cflags -fno-lto`
- **C11 compiler flags:** `gcc -std=c11 -O3 -march=native -mavx2 -mfma -lm`
- **Thread & CPU pinning:** `taskset -c 0`, `VJOBS=1`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`
- **Warm-up:** One full circuit evaluation per size runs outside the timing loop.
- **Workloads:**
  - `StateVector`: 4-layer `RY` + `RZ` + linear `CX` entangling circuits (`n = 8, 12, 14, 16`).
  - `StabilizerTableau`: `n`-qubit GHZ + full computational-basis measurement (`n = 100, 200, 500`).
  - `PauliFrame`: 10,000-shot 64-way bit-packed noisy rotated surface-code stabilizer rounds
    (`d = 5, 7`).
  - `Adjoint`: $O(1)$-memory reverse-mode Adjoint Differentiation vs Parameter-Shift
    (`n = 8, 10, 12`, `L = 4`).
  - `Lindblad`: Continuous-time Lindblad RK4 open-system integration (`n = 2, 4`, `20` steps).
  - `MatrixProductState`: `n`-qubit GHZ + `RZ` layer + `<Z_0 Z_{n-1}>` expectation
    (`n = 30, 50`, `chi = 8`).

## Running

```bash
python3 benchmarks/run_benchmarks.py
```

See [`RESULTS.md`](RESULTS.md) for the full measured v0.3.0 comparison tables.
