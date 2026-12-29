#pragma once
#include "flow.hpp"
#include <sstream>
namespace drnas {
inline void opened(ofstream &out, const string &name) {
  out.exceptions(ios::badbit | ios::failbit);
  out.open(name, ios::out | ios::binary);
  out << setprecision(17);
}
struct Episode {
  Solver a;
  const int scene, divisor;
  const double end;
  const string dir;
  ofstream his, bands, events, pairs, files;
  vector<Sample> samples;
  vector<size_t> hits;
  Field left, center;
  double initial, top, worstTail = 0, action = 0, reverse = 0, work = 0,
                       topTime = 0;
  int records = 0;
  Episode(string path, int n, int seed, double nu, int div, double target,
          int threads = 2)
      : a(n, nu, threads), scene(seed), divisor(div), end(target),
        dir(path + "/") {
    if (div < 1 || div > 8 || target <= 0 || target > 20 || seed < 0 ||
        seed > 5)
      throw runtime_error("Pogrešne postavke");
    a.init(scene);
    auto s = a.measure(0);
    initial = top = s.Z;
    opened(his, dir + "history.csv");
    opened(bands, dir + "bands.csv");
    opened(events, dir + "records.csv");
    opened(pairs, dir + "pairs.csv");
    opened(files, dir + "fields.csv");
    ofstream params;
    opened(params, dir + "parameters.txt");
    params << "DRNAS Record Lab 1.0\nN=" << n << "\nK=" << a.K
           << "\nscene=" << scene << "\nnu=" << nu << "\ndt_divisor=" << div
           << "\ntarget=" << end << "\ninitial_Z=" << initial
           << "\n"
              "T3 periodic 2pi, FP64, zero mean, spatial averages, no force\n"
              "SSPRK3, Galerkin cube, 3K<N, CPU, pocketfft\n"
              "Stored complex Fourier coefficients of u,v,w,p. Physical "
              "pressure, zero mean.\n"
              "Normalized forward FFT, little endian f64, shape "
              "[2K+1,2K+1,K+1,4,2], order kz=-K..K ky=-K..K kx=0..K component "
              "real/imag\n"
              "Full Z=||grad u||^2, energy U/2. Band 0 [0,2), 1 [2,4), ..., 6 "
              "[64,infinity).\n"
              "Numerical crossings of accepted trajectory. Bracket from "
              "one-step RK reruns. Never a PDE certificate.\n";
    params.close();
    his << "k,t,dt,U,Z,Z_ratio,Y,Zpp,P,D,N2,R2,div_l2,energy_flux,outer_Z_"
           "fraction,omega_max,pressure_rms,energy_balance,linear_Y_error,"
           "action,residual_action,action_balance,record\n";
    bands << "k,t,band,U,Z,F,N2,R2,Fdot,Zdot\n";
    events << "record,k,t,target_Z,lo_t,hi_t,lo_Z,hi_Z,h_scaled,integral_N2,"
              "integral_R2,A_over_nuZj,R_over_nuZj,defect\n";
    pairs << "record,band,t_a,t_x,t_b,J,q,polarization_error,W_three,W_tangent,"
             "difference\n";
    files << "file,k,t,Z\n";
    add(s, 0, true);
    hits.push_back(0);
    center = a.u;
    save("record_0", s);
    events << "0,0,0," << initial << ",0,0," << initial << "," << initial
           << ",0,0,0,0,0,0\n";
  }
  void save(const string &name, const Sample &s) {
    string file = dir + name + ".f64";
    ofstream stream;
    opened(stream, file + ".part");
    static_assert(sizeof(C) == 16);
    vector<C> block;
    block.reserve(4096);
    for (size_t j = 0; j < a.ks.size(); j++) {
      block.insert(block.end(), a.u[j].begin(), a.u[j].end());
      block.push_back(a.pk[j]);
      if (block.size() == 4096 || j + 1 == a.ks.size()) {
        stream.write((char *)block.data(), block.size() * sizeof(C));
        block.clear();
      }
    }
    stream.close();
    if (rename((file + ".part").c_str(), file.c_str()) != 0)
      throw runtime_error("Problem spremanja polja.");
    files << name << ".f64," << samples.size() - 1 << "," << s.t << "," << s.Z
          << "\n";
    files.flush();
  }
  void add(const Sample &s, double dt, bool hit) {
    double err = 0;
    if (!samples.empty()) {
      const auto &o = samples.back();
      work += dt * a.nu * .5 * (s.Z + o.Z);
      action += dt * .5 * (s.B + o.B);
      reverse += dt * .5 * (s.R + o.R);
      err = s.Y - o.Y - dt * o.Ydot;
    }
    size_t k = samples.size();
    if (s.Z > top) {
      top = s.Z;
      topTime = s.t;
    }
    worstTail = max(worstTail, s.tail);
    samples.push_back(s);
    his << k << "," << s.t << "," << dt << "," << s.U << "," << s.Z << ","
        << s.Z / initial << "," << s.Y << "," << s.Ydot << "," << s.P << ","
        << s.D << "," << s.B << "," << s.R << "," << s.div << "," << s.flux
        << "," << s.tail << "," << s.maxW << "," << sqrt(s.p2) << ","
        << (s.U - samples.front().U) * .5 + work << "," << err << "," << action
        << "," << reverse << ","
        << action - reverse - 2 * a.nu * (s.Z - initial) << ","
        << (hit ? records : -1) << "\n";
    for (int i = 0; i < S; i++) {
      auto &b = s.b[i];
      bands << k << "," << s.t << "," << i << "," << b.U << "," << b.Z << ","
            << b.F << "," << b.N2 << "," << b.R2 << "," << b.Fdot << "," << b.Y
            << "\n";
    }
    if (k % 16 == 0 || hit) {
      his.flush();
      bands.flush();
    }
  }
  void pairTest() {
    auto r = hits.size() - 1;
    size_t ia = hits[r - 2], ix = hits[r - 1], ib = hits[r];
    double ta = samples[ia].t, tx = samples[ix].t, tb = samples[ib].t,
           D = tx - ta, H = tb - tx;
    array<double, S> J{}, q{};
    for (size_t j = 0; j < a.ks.size(); j++) {
      auto k = a.ks[j];
      int i = k.band;
      V l, u;
      for (int c = 0; c < 3; c++) {
        l[c] = center[j][c] - left[j][c];
        u[c] = a.u[j][c] - center[j][c];
      }
      J[i] += k.m * (ip(center[j], l) / D - ip(center[j], u) / H);
      q[i] += .5 * k.m * (ip(l, l) / D + ip(u, u) / H);
    }
    for (int i = 0; i < S; i++) {
      double z = 0, R = 0, direct = 0;
      for (size_t j = ia; j < ib; j++) {
        double dt = samples[j + 1].t - samples[j].t;
        for (size_t m = j; m <= j + 1; m++) {
          double t = samples[m].t, w = m <= ix ? (t - ta) / D : (tb - t) / H;
          auto &b = samples[m].b[i];
          z += .5 * dt * b.Z * (j < ix ? -1 / D : 1 / H);
          R += .5 * dt * w * b.R2;
          direct += .5 * dt * w * (2 * a.nu * b.Y - b.Fdot + b.R2);
        }
      }
      double pol = .5 * ((samples[ix].b[i].U - samples[ia].b[i].U) / D -
                         (samples[ib].b[i].U - samples[ix].b[i].U) / H);
      double W = J[i] - q[i] + a.nu * z + R;
      pairs << records << "," << i << "," << ta << "," << tx << "," << tb << ","
            << J[i] << "," << q[i] << "," << J[i] - q[i] - pol << "," << W
            << "," << direct << "," << W - direct << "\n";
    }
    pairs.flush();
  }
  void record(double tl, double zl, double goal) {
    auto &s = samples.back();
    size_t k = samples.size() - 1, h = hits.back();
    auto &start = samples[h];
    double B = 0, R = 0;
    for (size_t j = h; j < k; j++) {
      auto &a0 = samples[j], &a1 = samples[j + 1];
      double d = (a1.t - a0.t) / 2;
      B += d * (a0.B + a1.B);
      R += d * (a0.R + a1.R);
    }
    double prior = goal / 2;
    events << records << "," << k << "," << s.t << "," << goal << "," << tl
           << "," << s.t << "," << zl << "," << s.Z << ","
           << prior * prior * (s.t - start.t) / pow(a.nu, 3) << "," << B << ","
           << R << "," << B / (a.nu * prior) << "," << R / (a.nu * prior) << ","
           << B - R - 2 * a.nu * (s.Z - start.Z) << "\n";
    events.flush();
    save("record_" + to_string(records), s);
    hits.push_back(k);
    if (records >= 2)
      pairTest();
    left.swap(center);
    center = a.u;
  }
  bool done() const { return samples.back().t >= end - 1e-13; }
  void step() {
    if (done())
      return;
    auto &old = samples.back();
    double t = old.t, h = min(end - t, a.dt(divisor));
    if (h < 1e-14 || samples.size() > 50000)
      throw runtime_error("Ograničenje broja koraka.");
    double target = ldexp(initial, records + 1), z = a.trial(h), lo = 0,
           zlo = old.Z;
    bool hit = z >= target;
    if (hit) {
      for (int j = 0; j < 16; j++) {
        double m = (h + lo) / 2, zm = a.trial(m);
        if (zm >= target)
          h = m;
        else {
          lo = m;
          zlo = zm;
        }
      }
      a.trial(h);
      records++;
    }
    a.u.swap(a.tmp);
    auto s = a.measure(t + h);
    if (hit && !(zlo < target && s.Z >= target))
      throw runtime_error("Nepouzdan prijelaz.");
    add(s, h, hit);
    if (hit)
      record(t + lo, zlo, target);
  }
  void finish() {
    save("end", samples.back());
    his.close();
    events.close();
    files.close();
    bands.close();
    pairs.close();
    ofstream out;
    opened(out, dir + "summary.txt");
    out << "DRNAS Record Lab 1.0\nstatus=" << (done() ? "COMPLETE" : "STOPPED")
        << "\nrecords=" << records << "\nlast_time=" << samples.back().t
        << "\nsteps=" << samples.size() - 1 << "\nmax_Z_ratio=" << top / initial
        << "\nmax_Z_time=" << topTime << "\nmax_outer_Z_fraction=" << worstTail
        << "\n";
    out << "First sampled hits with RK3 bisection. No continuum certificate. "
           "Check dt/2 and finer N.\n";
    out.close();
  }
};
} // namespace drnas
