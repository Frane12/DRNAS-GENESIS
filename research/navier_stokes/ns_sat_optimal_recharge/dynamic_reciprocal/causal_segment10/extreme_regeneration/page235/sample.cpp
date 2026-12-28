// Second diagnostic implementation for large grids and the refined search.
// Build together with the FFTW and time stepping definitions in advance.cpp.
#include "advance.cpp"
#include <array>
using Vec = std::array<double, 3>;
using Mat = std::array<Vec, 3>;
double dot(const Vec &a, const Vec &b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
struct Point {
  Vec u, G, Bu, BTu, Q;
  Mat V;
  double g, a2, speed2, b2, visc, full, low, pt1, clip;
};
struct Sampler {
  int m, vol, nm;
  Plan inv, fr;
  std::vector<Point> pts;
  std::vector<double> temp;
  Field scratch, scalar;
  std::vector<Vec> k;
  Sampler(int M)
      : m(M), vol(m * m * m), nm(m * m * (m / 2 + 1)), pts(vol), temp(vol),
        scratch(nm), scalar(nm), k(nm) {
    inv = fftw_plan_dft_c2r_3d(m, m, m, scratch.data(), temp.data(), 64);
    fr = fftw_plan_dft_r2c_3d(m, m, m, temp.data(), scratch.data(), 64);
    auto freq = [&](int i) {
      return double(i == m / 2 ? 0 : i > m / 2 ? i - m : i);
    };
    for (int p = 0; p < nm; p++) {
      int xy = p / (m / 2 + 1);
      k[p] = {freq(xy / m), freq(xy % m), freq(p % (m / 2 + 1))};
    }
  }
  ~Sampler() {
    fftw_destroy_plan(inv);
    fftw_destroy_plan(fr);
  }
  void forward() { fftw_execute_dft_r2c(fr, temp.data(), scratch.data()); }
  void inverse() { fftw_execute_dft_c2r(inv, scratch.data(), temp.data()); }

  // Q on the clipped donor. The zero mode of Q is zero.
  void project(double cap) {
    for (auto &p : pts)
      p.clip = p.g > cap ? cap / p.g : 1.;
    std::fill(scalar.begin(), scalar.end(), C{});
    for (int i = 0; i < 3; i++) {
      for (int r = 0; r < vol; r++)
        temp[r] = pts[r].G[i] * pts[r].clip;
      forward();
      for (int h = 0; h < nm; h++)
        scalar[h] += scratch[h] * k[h][i];
    }
    for (int h = 0; h < nm; h++)
      scalar[h] /= vol * std::max(1., dot(k[h], k[h]));
    for (int i = 0; i < 3; i++) {
      for (int h = 0; h < nm; h++)
        scratch[h] = scalar[h] * k[h][i];
      inverse();
      for (int r = 0; r < vol; r++)
        pts[r].Q[i] = temp[r];
    }
  }
  static double pt(const Point &p) {
    return p.clip * dot(p.G, p.BTu) - dot(p.Q, p.BTu) - dot(p.Q, p.Bu);
  }
  void calc(const C *a, int K, double nu, double *ref, double *out) {
    int count = (2 * K + 1) * (2 * K + 1) * (K + 1);
    // Precompute locations of the compact coefficients on the padded grid.
    std::vector<int> idx;
    for (int i = -K; i <= K; i++)
      for (int j = -K; j <= K; j++)
        for (int l = 0; l <= K; l++)
          idx.push_back((((i + m) % m) * m + (j + m) % m) * (m / 2 + 1) + l);
    // V stores the velocity gradient until the mixed tensor is formed.
    for (int i = 0; i < 3; i++)
      for (int j = -1; j < 3; j++) {
        std::fill(scratch.begin(), scratch.end(), C{});
        for (int r = 0; r < count; r++) {
          int h = idx[r];
          scratch[h] = a[i * count + r] * (j < 0 ? C(1.) : C(0., k[h][j]));
        }
        inverse();
        if (j < 0)
          for (int r = 0; r < vol; r++)
            pts[r].u[i] = temp[r];
        else
          for (int r = 0; r < vol; r++)
            pts[r].V[i][j] = temp[r];
      }
    double U = 0, Z = 0, g2 = 0, div = 0, vmax = 0;
    for (auto &p : pts) {
      Mat A = p.V;
      div = std::max(div, std::abs(A[0][0] + A[1][1] + A[2][2]));
      vmax = std::max(vmax,
                      std::abs(p.u[0]) + std::abs(p.u[1]) + std::abs(p.u[2]));
      p.a2 = 0;
      for (int i = 0; i < 3; i++) {
        p.a2 += dot(A[i], A[i]);
        p.G[i] = dot(A[i], p.u);
        for (int j = 0; j < 3; j++)
          p.V[i][j] = 2 * nu * dot(A[i], A[j]);
      }
      p.speed2 = dot(p.u, p.u);
      p.g = std::sqrt(dot(p.G, p.G));
      U += p.speed2;
      Z += p.a2;
      g2 += dot(p.G, p.G);
    }
    U /= vol;
    Z /= vol;
    if (!ref[0]) {
      ref[0] = std::sqrt(g2 / vol);
      ref[1] = U;
      ref[2] = Z;
    }
    double b = ref[0], z = 1 + Z / ref[2];
    // Compute all columns of grad G. Replace each by B in the contraction.
    std::vector<Mat> D(vol);
    for (int i = 0; i < 3; i++) {
      for (int r = 0; r < vol; r++)
        temp[r] = pts[r].G[i];
      forward();
      scalar = scratch;
      for (int j = 0; j < 3; j++) {
        for (int h = 0; h < nm; h++)
          scratch[h] = C(0, k[h][j] / vol) * scalar[h];
        inverse();
        for (int r = 0; r < vol; r++)
          D[r][j][i] = temp[r];
      }
    }
    double phi = 0, rad = 0, ang = 0, flux = 0;
    for (int r = 0; r < vol; r++) {
      Point &p = pts[r];
      double g = p.g, L = std::log1p(g / b), f = g ? L / g : 1 / b;
      phi += (g + b) * L - g;
      p.Bu = {};
      p.BTu = {};
      p.b2 = 0;
      p.visc = 0;
      for (int j = 0; j < 3; j++) {
        Vec d = D[r][j];
        double gr = g ? dot(d, p.G) / g : 0;
        rad += gr * gr / (b + g);
        for (int i = 0; i < 3; i++) {
          double parallel = g ? gr * p.G[i] / g : 0;
          double perp = d[i] - parallel;
          double bij = parallel / (b + g) + f * perp;
          ang += f * perp * perp;
          p.b2 += bij * bij;
          p.Bu[i] += bij * p.u[j];
          p.BTu[j] += bij * p.u[i];
          p.visc += p.V[i][j] * bij;
        }
      }
    }
    std::vector<Mat>().swap(D);
    project(INFINITY);
    for (auto &p : pts) {
      p.full = pt(p);
      flux += p.full + p.visc;
    }
    rad *= nu / vol;
    ang *= nu / vol;
    flux /= vol;
    *out++ = Z;
    *out++ = U;
    *out++ = phi / vol;
    *out++ = rad;
    *out++ = ang;
    *out++ = flux - ang;
    *out++ = flux;
    *out++ = div;
    *out++ = vmax;
    for (double c : {.25, .5, 1., 2., 4.}) {
      double cap = c * c * ref[2], lambda2 = cap / ref[1],
             h2 = c * c * ref[1] * std::pow(z, .75);
      double low = 0, mid = 0, absmid = 0, price = 0, high = 0;
      project(c * b * std::pow(z, .2));
      for (auto &p : pts) {
        p.pt1 = pt(p);
        p.low = p.pt1 + (p.a2 <= cap ? p.visc : 0);
        low += p.low;
        for (int i = 0; i < 3; i++)
          for (int j = 0; j < 3; j++) {
            double l = p.u[i] * (p.G[j] * p.clip - p.Q[j]) - p.Q[i] * p.u[j] +
                       (p.a2 <= cap ? p.V[i][j] : 0);
            price += l * l;
          }
      }
      project(c * b * std::sqrt(z));
      for (auto &p : pts) {
        double extra = 0;
        if (p.b2 <= lambda2)
          extra = (p.a2 > cap ? p.visc : 0) +
                  (p.speed2 <= h2 ? p.full : pt(p)) - p.pt1;
        mid += extra;
        absmid += std::abs(extra);
        high += p.full + p.visc - p.low - extra;
      }
      *out++ = high / vol - .75 * ang;
      *out++ = low / vol;
      *out++ = mid / vol;
      *out++ = absmid / vol;
      *out++ = price / (vol * nu * b);
      *out++ = (low + mid) / vol - .25 * (rad + ang);
      *out++ = flux - (low + mid + high) / vol;
    }
  }
};
extern "C" Sampler *create_sampler(int m) { return new Sampler(m); }
extern "C" void measure(Sampler *g, const C *a, int K, double nu, double *ref,
                        double *out) {
  g->calc(a, K, nu, ref, out);
}
extern "C" void release_sampler(Sampler *g) { delete g; }
