#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

typedef struct {
    double re;
    double im;
} c64_t;

static double now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
}

static void apply_1q_fused(c64_t *restrict amps, size_t dim, int q, double u00r, double u00i,
                           double u01r, double u01i, double u10r, double u10i,
                           double u11r, double u11i) {
    size_t step = (size_t)1 << q;
    size_t block = step << 1;
    if (step == 1) {
        for (size_t i = 0; i < dim; i += 2) {
            double a0r = amps[i].re, a0i = amps[i].im;
            double a1r = amps[i + 1].re, a1i = amps[i + 1].im;
            amps[i].re = (u00r * a0r - u00i * a0i) + (u01r * a1r - u01i * a1i);
            amps[i].im = (u00r * a0i + u00i * a0r) + (u01r * a1i + u01i * a1r);
            amps[i + 1].re = (u10r * a0r - u10i * a0i) + (u11r * a1r - u11i * a1i);
            amps[i + 1].im = (u10r * a0i + u10i * a0r) + (u11r * a1i + u11i * a1r);
        }
        return;
    }
    for (size_t base = 0; base < dim; base += block) {
        c64_t *restrict p0 = amps + base;
        c64_t *restrict p1 = amps + base + step;
        for (size_t off = 0; off < step; off++) {
            double a0r = p0[off].re, a0i = p0[off].im;
            double a1r = p1[off].re, a1i = p1[off].im;
            p0[off].re = (u00r * a0r - u00i * a0i) + (u01r * a1r - u01i * a1i);
            p0[off].im = (u00r * a0i + u00i * a0r) + (u01r * a1i + u01i * a1r);
            p1[off].re = (u10r * a0r - u10i * a0i) + (u11r * a1r - u11i * a1i);
            p1[off].im = (u10r * a0i + u10i * a0r) + (u11r * a1i + u11i * a1r);
        }
    }
}

static void apply_cx_adj(c64_t *restrict amps, size_t dim, int ctrl) {
    size_t step_lo = (size_t)1 << ctrl;
    size_t block_hi = step_lo << 2;
    size_t tgt_mask = step_lo << 1;
    for (size_t hi = 0; hi < dim; hi += block_hi) {
        c64_t *restrict p0 = amps + hi + step_lo;
        c64_t *restrict p1 = p0 + tgt_mask;
        for (size_t off = 0; off < step_lo; off++) {
            c64_t tmp = p0[off];
            p0[off] = p1[off];
            p1[off] = tmp;
        }
    }
}

static double run_once(int n, int layers) {
    size_t dim = (size_t)1 << n;
    c64_t *amps = (c64_t *)calloc(dim, sizeof(c64_t));
    amps[0].re = 1.0;
    for (int l = 0; l < layers; l++) {
        for (int q = 0; q < n; q++) {
            double angle = 0.37 * (double)(q + 1) + 0.19 * (double)(l + 1);
            double cy = cos(angle * 0.5), sy = sin(angle * 0.5);
            double cz = cos(angle * 0.25), sz = sin(angle * 0.25);
            // U = RZ(angle*0.5) * RY(angle)
            // RZ = [[cz - i*sz, 0], [0, cz + i*sz]], RY = [[cy, -sy], [sy, cy]]
            double u00r = cz * cy, u00i = -sz * cy;
            double u01r = -cz * sy, u01i = sz * sy;
            double u10r = cz * sy, u10i = sz * sy;
            double u11r = cz * cy, u11i = sz * cy;
            apply_1q_fused(amps, dim, q, u00r, u00i, u01r, u01i, u10r, u10i, u11r, u11i);
        }
        for (int q = 0; q < n - 1; q++) {
            apply_cx_adj(amps, dim, q);
        }
    }
    double out = amps[0].re;
    free(amps);
    return out;
}

int main(void) {
    const int sizes[] = {8, 12, 14, 16};
    const int iters[] = {30, 15, 8, 4};
    for (int idx = 0; idx < 4; idx++) {
        int n = sizes[idx];
        int it = iters[idx];
        volatile double sink = run_once(n, 4);
        double t0 = now_ns();
        for (int i = 0; i < it; i++) {
            sink += run_once(n, 4);
        }
        double mean_ms = ((now_ns() - t0) / 1e6) / (double)it;
        if (isnan(sink)) {
            return 1;
        }
        printf("{\"kind\":\"c11_statevector\",\"n\":%d,\"layers\":4,\"iters\":%d,\"mean_ms\":%.4f}\n",
               n, it, mean_ms);
    }
    return 0;
}
