// Periodic positive faces, component/z/y/x. FFTW 3 double precision C ABI.
#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <omp.h>
#include <string>
#include <vector>
extern "C" {
typedef double fftw_complex[2];
typedef struct fftw_plan_s *fftw_plan;
int fftw_init_threads();
void fftw_plan_with_nthreads(int);
fftw_plan fftw_plan_dft_r2c_3d(int, int, int, double *, fftw_complex *, unsigned);
fftw_plan fftw_plan_dft_c2r_3d(int, int, int, fftw_complex *, double *, unsigned);
void fftw_execute(fftw_plan);
}
constexpr int n = 64, l = n * n * n, nc = n * n * (n / 2 + 1), strides[] = {1, n, n * n};
constexpr double nu = .004, ih = n / (2 * 3.14159265358979323846);
using Field = std::array<double, 3 * l>;
using Cell = std::array<double, l>;
static Cell pressure;
static fftw_complex spectrum[nc];
static double factor[nc];
static fftw_plan fw, bw;
void init() {
    fftw_init_threads();
    fftw_plan_with_nthreads(omp_get_max_threads());
    fw = fftw_plan_dft_r2c_3d(n, n, n, pressure.data(), spectrum, 64);
    bw = fftw_plan_dft_c2r_3d(n, n, n, spectrum, pressure.data(), 64);
    double k[n];
    for (int x = 0; x < n; x++)
        k[x] = std::pow(2 * ih * std::sin(x * .5 / ih), 2);
    for (int i = 1; i < nc; i++)
        factor[i] = -1. / (l * (k[i % 33] + k[i / 33 % 64] + k[i / (33 * 64)]));
}
inline int plus(int i, int s) { return i + s - ((i & (63 * s)) == 63 * s ? 64 * s : 0); }
inline int minus(int i, int s) { return i - s + ((i & (63 * s)) == 0 ? 64 * s : 0); }
inline double L(const double *u, int i) {
    return ih * ih *
           (6 * u[i] - u[plus(i, 1)] - u[minus(i, 1)] - u[plus(i, n)] - u[minus(i, n)] -
            u[plus(i, n * n)] - u[minus(i, n * n)]);
}
void project(Field &f) {
#pragma omp parallel for
    for (int i = 0; i < l; i++)
        pressure[i] = ih * ((f[i] - f[minus(i, 1)]) + (f[l + i] - f[l + minus(i, n)]) +
                            (f[2 * l + i] - f[2 * l + minus(i, n * n)]));
    fftw_execute(fw);
#pragma omp parallel for
    for (int i = 0; i < nc; i++) {
        spectrum[i][0] *= factor[i];
        spectrum[i][1] *= factor[i];
    }
    fftw_execute(bw);
#pragma omp parallel for
    for (int i = 0; i < l; i++) {
        for (int a = 0; a < 3; a++)
            f[a * l + i] -= ih * (pressure[plus(i, strides[a])] - pressure[i]);
    }
}
// Flux derivative by the product rule. Each component lies on its own face.
template <int a, int b, bool tangent> inline double flux(const Field &u, const Field &v, int i) {
    double ua = u[a * l + i] + u[a * l + plus(i, strides[b])];
    double ub = u[b * l + i] + u[b * l + plus(i, strides[a])];
    if constexpr (tangent) {
        return ua * (v[b * l + i] + v[b * l + plus(i, strides[a])]) +
               ub * (v[a * l + i] + v[a * l + plus(i, strides[b])]);
    }
    return ua * ub;
}
template <int a, int b, bool tangent> inline double divpart(const Field &u, const Field &v, int i) {
    return flux<a, b, tangent>(u, v, i) - flux<a, b, tangent>(u, v, minus(i, strides[b]));
}
template <int a, bool tangent> inline double raw(const Field &u, const Field &v, int i) {
    return .25 * ih *
           (divpart<a, 0, tangent>(u, v, i) + divpart<a, 1, tangent>(u, v, i) +
            divpart<a, 2, tangent>(u, v, i));
}
template <bool tangent = false>
void rhs(const Field &u, const Field &v, Field &out, Field *G = nullptr) {
#pragma omp parallel for
    for (int i = 0; i < l; i++) {
        double g[3] = {raw<0, tangent>(u, v, i), raw<1, tangent>(u, v, i),
                       raw<2, tangent>(u, v, i)};
        for (int a = 0; a < 3; a++) {
            if (G)
                (*G)[a * l + i] = g[a];
            out[a * l + i] = -g[a] - nu * L((tangent ? v : u).data() + a * l, i);
        }
    }
    project(out);
}
void read_faces(const std::string &path, Field &u) {
    std::vector<float> f(3 * l);
    std::ifstream in(path, std::ios::binary);
    in.read((char *)f.data(), sizeof(float) * f.size());
    assert(in);
    std::copy(f.begin(), f.end(), u.begin());
}
void advance(Field &u, Field &stage, Field &v, double h) {
    rhs(u, u, v);
#pragma omp parallel for
    for (int i = 0; i < 3 * l; i++)
        stage[i] = u[i] + h * v[i];
    rhs(stage, stage, v);
#pragma omp parallel for
    for (int i = 0; i < 3 * l; i++)
        stage[i] = .75 * u[i] + .25 * (stage[i] + h * v[i]);
    rhs(stage, stage, v);
#pragma omp parallel for
    for (int i = 0; i < 3 * l; i++)
        u[i] = (u[i] + 2 * (stage[i] + h * v[i])) / 3;
}
