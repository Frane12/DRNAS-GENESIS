#include "mac64.hpp"
#include <complex>
// Diagonal and two-time MAC heat pairings. Each archived position shares the
// physical MAC origin with its own component of every other vector.
using Complex = std::complex<double>;
using Transform = std::array<Complex, nc>;
static Transform base[3], a, b, c;
static Field u, v, j;
static double lam[nc], wt[nc];
static int id[nc];
void transform(const Field &f, int component, Transform &dest) {
    std::copy_n(f.data() + component * l, l, pressure.begin());
    fftw_execute(fw);
    for (int q = 0; q < nc; q++)
        dest[q] = Complex(spectrum[q][0], spectrum[q][1]) / double(l);
}
double dot(const Complex &x, const Complex &y) { return (x * conj(y)).real(); }
struct Block {
    double rho = 0, Q = 0, B2 = 0, CY = 0, CY0 = 0;
};
int main(int argc, char **argv) {
    assert(argc == 3);
    std::string dir = argv[1];
    const int count = atoi(argv[2]);
    init();
    std::array<int, 33 * 33 * 33> table{};
    int size = 0;
    for (int q = 0; q < nc; q++) {
        int i = q % 33, m = q / 33 % 64, p = q / (33 * 64);
        int sortkey[] = {i, std::min(m, 64 - m), std::min(p, 64 - p)};
        std::sort(sortkey, sortkey + 3);
        auto &key = table[sortkey[0] + 33 * sortkey[1] + 1089 * sortkey[2]];
        if (!key)
            key = ++size;
        id[q] = key - 1;
        double z = 0;
        for (int x : sortkey)
            z += pow(2 * ih * sin(.5 * x / ih), 2);
        lam[q] = z;
        wt[q] = (i == 0 || i == 32 ? 1. : 2.) * z * z;
    }
    std::ifstream schedule("times.txt");
    std::vector<double> times(count + 1);
    for (int i = 0; i <= count; i++) {
        int k;
        double dt;
        schedule >> k >> times[i] >> dt;
        assert(i == k);
    }
    std::ofstream out(dir + ".heat.csv");
    out << "ks,kt,Q,B2,CY,CY0,A2,Ain,cross,fresh\n" << std::setprecision(17);
    for (int s = 1; s <= count; s++) {
        std::ifstream f(dir + "/" + std::to_string(s) + ".raw", std::ios::binary);
        f.read((char *)u.data(), sizeof(u));
        assert(f);
        rhs(u, u, v);
        rhs<true>(u, v, j);
        std::vector<Block> shell(size);
        double A2 = 0, Ain = 0, cross = 0, fresh = 0;
        for (int d = 0; d < 3; d++) {
            transform(u, d, a);
            transform(v, d, b);
            transform(j, d, c);
            if (s == 1)
                base[d] = a;
            for (int q = 0; q < nc; q++) {
                double z = nu * lam[q], w = wt[q];
                Complex donor = b[q] + z * a[q], feedback = c[q] + z * (b[q] + donor);
                Complex old = exp(-z * (times[s] - times[1])) * base[d][q], delta = a[q] - old;
                A2 += w * norm(a[q]);
                Ain += w * norm(old);
                cross += 2 * w * dot(old, delta);
                fresh += w * norm(delta);
                auto &r = shell[id[q]];
                r.rho = z;
                r.Q += w * dot(donor, a[q]);
                r.B2 += w * norm(donor);
                r.CY += w * dot(feedback, a[q]);
                r.CY0 += w * dot(feedback, old);
            }
        }
        for (int t = s; t <= count; t++) {
            double Q = 0, B2 = 0, CY = 0, CY0 = 0;
            for (auto &r : shell) {
                double h = exp(-2 * r.rho * (times[t] - times[s]));
                Q += h * r.Q;
                B2 += h * r.B2;
                CY += h * r.CY;
                CY0 += h * r.CY0;
            }
            out << s << ',' << t << ',' << Q << ',' << B2 << ',' << CY << ',' << CY0 << ',' << A2
                << ',' << Ain << ',' << cross << ',' << fresh << '\n';
        }
    }
}
