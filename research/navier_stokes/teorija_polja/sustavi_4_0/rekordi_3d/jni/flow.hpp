// DRNAS • periodic unforced 3D Navier–Stokes. No forcing or damping filter.
#pragma once
#define POCKETFFT_CACHE_SIZE 12
#include "pocketfft_hdronly.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>
namespace drnas {
using namespace std;
using C = complex<double>;
using V = array<C, 3>;
using Field = vector<V>;
using Space = array<vector<double>, 3>;
constexpr C I{0, 1};
constexpr int S = 7;
constexpr double pi = 3.14159265358979323846;
struct Mode {
  int x, y, z, j, band;
  double l, m;
};
inline double ip(const V &a, const V &b) {
  return real(conj(a[0]) * b[0] + conj(a[1]) * b[1] + conj(a[2]) * b[2]);
}
inline C longitudinal(const Mode &k, const V &u) {
  return double(k.x) * u[0] + double(k.y) * u[1] + double(k.z) * u[2];
}
inline void project(const Mode &k, V &u) {
  if (!k.l) {
    u = {};
    return;
  }
  C p = longitudinal(k, u) / k.l;
  u[0] -= double(k.x) * p;
  u[1] -= double(k.y) * p;
  u[2] -= double(k.z) * p;
}
inline V curl(const Mode &k, const V &v) {
  return {I * (double(k.y) * v[2] - double(k.z) * v[1]),
          I * (double(k.z) * v[0] - double(k.x) * v[2]),
          I * (double(k.x) * v[1] - double(k.y) * v[0])};
}
struct Band {
  double U = 0, Z = 0, F = 0, N2 = 0, R2 = 0, Fdot = 0, Y = 0;
};
struct Sample {
  double t = 0, Z = 0, U = 0, P = 0, D = 0, Y = 0, Ydot = 0, div = 0, flux = 0,
         B = 0, R = 0, tail = 0, maxW = 0, p2 = 0;
  array<Band, S> b{};
};
struct Solver {
  const int n, K, nn, L, T;
  const double nu;
  vector<Mode> ks;
  Field u, f, tmp, k2, k3, dn;
  vector<C> pk, buf;
  Space U, W, A, B;
  vector<double> raw;
  pocketfft::shape_t shape, axes{0, 1, 2};
  pocketfft::stride_t rs, cs;
  double vmax = 0, omax = 0;
  Solver(int cells, double visc, int threads = 2)
      : n(cells), K((n - 1) / 3), nn(n * n * n), L(n / 2 + 1), T(threads),
        nu(visc) {
    if (n < 16 || n > 160 || n % 2 || !(nu > 0) || T < 1 || T > 4)
      throw runtime_error("Neispravna mreža ili viskoznost.");
    shape = {size_t(n), size_t(n), size_t(n)};
    rs = {8 * n * n, 8 * n, 8};
    cs = {16 * n * L, 16 * L, 16};
    for (int z = -K; z <= K; z++)
      for (int y = -K; y <= K; y++)
        for (int x = 0; x <= K; x++) {
          int l = x * x + y * y + z * z, b = 0;
          while (b < S - 1 && l >= (4 << (2 * b)))
            b++;
          ks.push_back({x, y, z, (((z + n) % n) * n + (y + n) % n) * L + x, b,
                        double(l), x ? 2. : 1.});
        }
    for (auto *v : {&u, &f, &tmp, &k2, &k3, &dn})
      v->resize(ks.size());
    for (auto *v : {&U, &W, &A, &B})
      for (auto &a : *v)
        a.resize(nn);
    pk.resize(ks.size());
    buf.resize(n * n * L);
    raw.resize(nn);
  }
  void fft(const vector<double> &a) {
    pocketfft::r2c(shape, rs, cs, axes, true, a.data(), buf.data(), 1. / nn, T);
  }
  void physical(const Field &v, Space &q, Space &r) {
    for (int i = 0; i < 3; i++) {
      fill(buf.begin(), buf.end(), C{});
      for (size_t j = 0; j < ks.size(); j++)
        buf[ks[j].j] = v[j][i];
      pocketfft::c2r(shape, cs, rs, axes, false, buf.data(), q[i].data(), 1.,
                     T);
      for (size_t j = 0; j < ks.size(); j++)
        buf[ks[j].j] = curl(ks[j], v[j])[i];
      pocketfft::c2r(shape, cs, rs, axes, false, buf.data(), r[i].data(), 1.,
                     T);
    }
  }
  void init(int scene) {
    // Smooth exactly solenoidal trigonometric data. All components are evolved.
    for (int z = 0, j = 0; z < n; z++)
      for (int y = 0; y < n; y++)
        for (int x = 0; x < n; x++, j++) {
          double a = 2 * pi * x / n, b = 2 * pi * y / n, c = 2 * pi * z / n;
          if (scene == 0) {
            U[0][j] = sin(b) + .12 * cos(c);
            U[1][j] = .12 * sin(c);
            U[2][j] = cos(a) + .12 * cos(b);
          } else if (scene == 1) {
            double h[3] = {a, b, c};
            for (int i = 0; i < 3; i++) {
              double r = h[(i + 1) % 3], s = h[(i + 2) % 3];
              U[i][j] = (sin(s) + cos(r) + .8 * sin(3 * r) * cos(2 * s)) * 5 /
                        sqrt(87.);
            }
          } else if (scene == 2 || scene == 3) {
            double s = cos(a - b - c), t = cos(b + c),
                   r = (scene == 2 ? 1 : -1) * cos(a - b),
                   d = sin(a - 2 * b - 2 * c) / 10;
            U[0][j] = -s + cos(b) - 2 * r;
            U[1][j] = -2 * s - t - 2 * r - d;
            U[2][j] = s + t + 2 * r + d;
          } else if (scene == 4) {
            U[0][j] = sin(a) * cos(b) * cos(c);
            U[1][j] = -cos(a) * sin(b) * cos(c);
            U[2][j] = 0;
          } else {
            U[0][j] = sin(b);
            U[1][j] = 0;
            U[2][j] = 0;
          }
        }
    for (int i = 0; i < 3; i++) {
      fft(U[i]);
      for (size_t j = 0; j < ks.size(); j++)
        u[j][i] = buf[ks[j].j];
    }
    for (size_t j = 0; j < ks.size(); j++)
      project(ks[j], u[j]);
  }
  void rhs(const Field &v, Field &out, bool report = false) {
    physical(v, U, W);
    for (int i = 0; i < 3; i++) {
      int a = (i + 1) % 3, b = (i + 2) % 3;
      for (int j = 0; j < nn; j++)
        raw[j] = U[a][j] * W[b][j] - U[b][j] * W[a][j];
      fft(raw);
      for (size_t j = 0; j < ks.size(); j++)
        out[j][i] = buf[ks[j].j];
    }
    if (report) {
      vmax = omax = 0;
      for (int j = 0; j < nn; j++) {
        double v1 = 0, o = 0, e = 0;
        for (int i = 0; i < 3; i++) {
          v1 += abs(U[i][j]);
          o += W[i][j] * W[i][j];
          e += U[i][j] * U[i][j];
        }
        vmax = max(vmax, v1);
        omax = max(omax, o);
        raw[j] = e / 2;
      }
      omax = sqrt(omax);
      fft(raw);
    }
    for (size_t j = 0; j < ks.size(); j++) {
      auto &k = ks[j];
      if (report)
        pk[j] = k.l ? -I * longitudinal(k, out[j]) / k.l - buf[k.j] : C{};
      project(k, out[j]);
      for (int i = 0; i < 3; i++)
        out[j][i] -= nu * k.l * v[j][i];
    }
  }
  // DN(u)[f] = P(f × curl u + u × curl f).
  void tangent() {
    physical(f, A, B);
    for (int i = 0; i < 3; i++) {
      int a = (i + 1) % 3, b = (i + 2) % 3;
      for (int j = 0; j < nn; j++)
        raw[j] = A[a][j] * W[b][j] - A[b][j] * W[a][j] + U[a][j] * B[b][j] -
                 U[b][j] * B[a][j];
      fft(raw);
      for (size_t j = 0; j < ks.size(); j++)
        dn[j][i] = buf[ks[j].j];
    }
    for (size_t j = 0; j < ks.size(); j++)
      project(ks[j], dn[j]);
  }
  Sample measure(double t) {
    rhs(u, f, true);
    tangent();
    Sample s;
    s.t = t;
    s.maxW = omax;
    for (size_t j = 0; j < ks.size(); j++) {
      auto &k = ks[j];
      auto &b = s.b[k.band];
      V N, R;
      for (int i = 0; i < 3; i++) {
        N[i] = f[j][i] + nu * k.l * u[j][i];
        R[i] = f[j][i] - nu * k.l * u[j][i];
      }
      double m = k.m, l = k.l, h = m * ip(u[j], u[j]), F = m * ip(u[j], N),
             Y = 2 * m * l * ip(u[j], f[j]);
      double Fp = m * (ip(f[j], N) + ip(u[j], dn[j]));
      double B2 = m * ip(N, N), R2 = m * ip(R, R);
      b.U += h;
      b.Z += l * h;
      b.F += F;
      b.N2 += B2;
      b.R2 += R2;
      b.Fdot += Fp;
      b.Y += Y;
      s.Z += l * h;
      s.U += h;
      s.P += l * F;
      s.D += nu * l * l * h;
      s.Y += Y;
      s.Ydot += 2 * l * Fp - 2 * nu * l * Y;
      s.div += m * norm(longitudinal(k, u[j]));
      s.flux += F;
      s.B += B2;
      s.R += R2;
      s.p2 += m * norm(pk[j]);
      if (5 * max({abs(k.x), abs(k.y), abs(k.z)}) >= 4 * K)
        s.tail += l * h;
    }
    s.div = sqrt(s.div);
    s.tail /= max(1e-100, s.Z);
    if (!isfinite(s.U + s.Z + s.Y + s.Ydot + s.R + s.div + s.tail) ||
        s.Z <= 0 || s.div > 1e-7 * sqrt(s.Z))
      throw runtime_error("Provjera konačnosti ili divergencije nije prošla.");
    return s;
  }
  double dt(int divisor) const {
    return min({.045, .79 / (K * max(1e-9, vmax)), .4 / (nu * K * K)}) /
           divisor;
  }
  // SSP RK3, f already available. Result in tmp, input u and f untouched.
  double trial(double h) {
    for (size_t j = 0; j < ks.size(); j++)
      for (int i = 0; i < 3; i++)
        tmp[j][i] = u[j][i] + h * f[j][i];
    rhs(tmp, k2);
    for (size_t j = 0; j < ks.size(); j++)
      for (int i = 0; i < 3; i++)
        tmp[j][i] = u[j][i] + .25 * h * (f[j][i] + k2[j][i]);
    rhs(tmp, k3);
    double z = 0;
    for (size_t j = 0; j < ks.size(); j++) {
      for (int i = 0; i < 3; i++)
        tmp[j][i] = u[j][i] + (h / 6) * (f[j][i] + k2[j][i] + 4. * k3[j][i]);
      project(ks[j], tmp[j]);
      z += ks[j].l * ks[j].m * ip(tmp[j], tmp[j]);
    }
    if (!isfinite(z))
      throw runtime_error("Prekinuto zbog nevaljanog koraka.");
    return z;
  }
};
} // namespace drnas
