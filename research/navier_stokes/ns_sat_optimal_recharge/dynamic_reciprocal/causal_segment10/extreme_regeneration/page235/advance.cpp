// Unforced Fourier Galerkin RK4, compact Cartesian support, normalized forward.
// FFTW3 double ABI declarations for hosts with only the runtime library.
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <vector>
using C = std::complex<double>;
using Field = std::vector<C>;
extern "C" {
struct fftw_plan_s;
using Plan = fftw_plan_s *;
Plan fftw_plan_dft_c2r_3d(int, int, int, C *, double *, unsigned);
Plan fftw_plan_dft_r2c_3d(int, int, int, double *, C *, unsigned);
void fftw_execute_dft_c2r(Plan, C *, double *);
void fftw_execute_dft_r2c(Plan, double *, C *);
void fftw_destroy_plan(Plan);
}
struct Mode {
  int index;
  double k[3], l, il;
};
struct Grid {
  int n, count, vol;
  std::vector<Mode> modes;
  Field scratch, tmp, k1, k2, k3, k4;
  std::vector<double> x;
  Plan inv, fr;
  Grid(int N) : n(N), vol(n * n * n), scratch(n * n * (n / 2 + 1)), x(6 * vol) {
    int K = (n - 1) / 3;
    for (int i = -K; i <= K; i++)
      for (int j = -K; j <= K; j++)
        for (int k = 0; k <= K; k++) {
          double l = i * i + j * j + k * k;
          modes.push_back({(((i + n) % n) * n + (j + n) % n) * (n / 2 + 1) + k,
                           {double(i), double(j), double(k)},
                           l,
                           l ? 1 / l : 0});
        }
    count = modes.size();
    for (Field *a : {&tmp, &k1, &k2, &k3, &k4})
      a->resize(3 * count);
    inv = fftw_plan_dft_c2r_3d(n, n, n, scratch.data(), x.data(), 64);
    fr = fftw_plan_dft_r2c_3d(n, n, n, x.data(), scratch.data(), 64);
  }
  ~Grid() {
    fftw_destroy_plan(inv);
    fftw_destroy_plan(fr);
  }
  void rhs(const C *a, C *b, double nu) {
    for (int i = 0; i < 6; i++) {
      int j = (i + 1) % 3, k = (i + 2) % 3;
      std::fill(scratch.begin(), scratch.end(), C{});
      for (int r = 0; r < count; r++) {
        auto &m = modes[r];
        scratch[m.index] = i < 3 ? a[i * count + r]
                                 : C(0, 1) * (m.k[j] * a[k * count + r] -
                                              m.k[k] * a[j * count + r]);
      }
      fftw_execute_dft_c2r(inv, scratch.data(), x.data() + i * vol);
    }
    for (int p = 0; p < vol; p++) {
      double u = x[p], v = x[p + vol], w = x[p + 2 * vol], d = x[p + 3 * vol],
             e = x[p + 4 * vol], f = x[p + 5 * vol];
      x[p] = v * f - w * e;
      x[p + vol] = w * d - u * f;
      x[p + 2 * vol] = u * e - v * d;
    }
    for (int i = 0; i < 3; i++) {
      fftw_execute_dft_r2c(fr, x.data() + i * vol, scratch.data());
      for (int r = 0; r < count; r++)
        b[i * count + r] = scratch[modes[r].index];
    }
    double norm = 1. / vol;
    for (int r = 0; r < count; r++) {
      auto &m = modes[r];
      C q =
          (m.k[0] * b[r] + m.k[1] * b[r + count] + m.k[2] * b[r + 2 * count]) *
          m.il;
      for (int j = 0; j < 3; j++) {
        int l = r + j * count;
        b[l] = (b[l] - m.k[j] * q) * norm - (nu * m.l) * a[l];
      }
    }
  }
  void step(C *a, double h, double nu) {
    rhs(a, k1.data(), nu);
    for (int i = 0; i < 3 * count; i++)
      tmp[i] = a[i] + (.5 * h) * k1[i];
    rhs(tmp.data(), k2.data(), nu);
    for (int i = 0; i < 3 * count; i++)
      tmp[i] = a[i] + (.5 * h) * k2[i];
    rhs(tmp.data(), k3.data(), nu);
    for (int i = 0; i < 3 * count; i++)
      tmp[i] = a[i] + h * k3[i];
    rhs(tmp.data(), k4.data(), nu);
    for (int i = 0; i < 3 * count; i++)
      a[i] += (h / 6) * (k1[i] + 2. * (k2[i] + k3[i]) + k4[i]);
  }
};
extern "C" Grid *create_grid(int n) { return new Grid(n); }
extern "C" void advance(Grid *g, C *a, double h, double nu) {
  g->step(a, h, nu);
}
extern "C" void release_grid(Grid *g) { delete g; }
