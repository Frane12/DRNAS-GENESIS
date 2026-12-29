#include "mac64.hpp"
#include <sstream>
static Field u, v, j, g, gt, gj, gv;
static double b = 0;
constexpr double U0 = 2 * .17656394611308446, Z0 = 2 * 2.9118721913247305;
inline double center(const Field &f, int a, int i) {
    return .5 * (f[a * l + i] + f[a * l + minus(i, strides[a])]);
}
void diagnose(int k, double t, double initialPeak, std::ostream &out) {
    rhs(u, u, v, &g);
    rhs<true>(u, v, j, &gt);
    // Grad p_t from Poisson projection of the differentiated RHS.
    double U = 0, Z = 0, Y = 0, Yj = 0, Yv = 0, V2 = 0, J2 = 0, VJ = 0, VJvis = 0, Pt2 = 0, err = 0,
           vis = 0, ga = 0;
#pragma omp parallel for reduction(+ : U, Z, Y, Yj, Yv, V2, J2, VJ, VJvis, Pt2, err, vis, ga)
    for (int i = 0; i < l; i++) {
        gj[i] = raw<0, true>(u, j, i);
        gj[l + i] = raw<1, true>(u, j, i);
        gj[2 * l + i] = raw<2, true>(u, j, i);
        gv[i] = raw<0, false>(v, v, i);
        gv[l + i] = raw<1, false>(v, v, i);
        gv[2 * l + i] = raw<2, false>(v, v, i);
        for (int a = 0; a < 3; a++) {
            int p = a * l + i;
            double lu = L(u.data(), p), lv = L(v.data(), p);
            double grad = ih * (pressure[plus(i, strides[a])] - pressure[i]);
            double e = j[p] + gt[p] + nu * lv + grad;
            U += u[p] * u[p];
            Z += u[p] * lu;
            Y += lu * v[p];
            Yj += lu * j[p];
            Yv += v[p] * lv;
            V2 += v[p] * v[p];
            J2 += j[p] * j[p];
            VJ += v[p] * j[p];
            VJvis -= nu * v[p] * lv;
            Pt2 += grad * grad;
            err += e * e;
            vis -= nu * lu * lv;
            ga += center(g, a, i) * center(g, a, i);
        }
    }
    U /= l;
    Z /= l;
    Y /= l;
    if (!b)
        b = sqrt(ga / l);
    double peak = std::max(initialPeak, Z), X = peak / Z0, z = 1 + Z / Z0;
    double rate = (Z >= initialPeak && Y > 0) ? 2 * Y / Z : 0;
    double f1 = .25 * b * pow(X, .4) * z, f2 = .25 * b * pow(z, 1.25) * pow(U0 / U, .25);
    double F = f1 + f2,
           Fp = f1 * (.4 * rate + 2 * Y / (Z0 + Z)) + f2 * (2.5 * Y / (Z0 + Z) + .5 * nu * Z / U);
    double bar = .25 * b * (pow(X, .4) * (1 + X) + pow(1 + X, 1.25) * pow(U0 / U, .25));
    double A = 0, E = 0, Ebar = 0, H = 0, AJ = 0, C2 = 0, Qr = 0, Qa = 0, M = 0, rel = 0,
           active = 0, gmax = 0;
#pragma omp parallel for reduction(+ : A, E, Ebar, H, AJ, C2, Qr, Qa, M, rel, active)              \
    reduction(max : gmax)
    for (int i = 0; i < l; i++) {
        double r = 0, rt = 0, rv = 0, c = 0, s = 0;
        for (int a = 0; a < 3; a++) {
            double x = center(g, a, i), y = center(gt, a, i);
            r += x * x;
            rt += x * y;
            rv += y * y;
            s += x * center(gj, a, i);
            c += 2 * x * center(gv, a, i);
        }
        r = sqrt(r);
        gmax = std::max(r, gmax);
        if (r <= F)
            continue;
        active += 1;
        double ell = log1p((r - F) / (F + b)), rd = rt / r;
        double ang = ell * std::max(0., rv - rd * rd) / r, alpha = Fp / (F + b);
        A += ell * rd;
        E += (r + b) * ell - (r - F);
        H += (r - F) / (F + b);
        if (r > bar)
            Ebar += (r + b) * log1p((r - bar) / (bar + b)) - (r - bar);
        AJ -= s * ell / r;
        C2 -= c * ell / r;
        Qr += rd * rd / (r + b);
        Qa += ang;
        M += alpha * rd;
        rel += std::pow(rd - alpha * (r + b), 2) / (r + b) + ang;
    }
    out << k << ',' << t;
    for (double x : {U,
                     Z,
                     Y,
                     Yj / l,
                     Yv / l,
                     (Yj + Yv) / l,
                     vis / l,
                     V2 / l,
                     J2 / l,
                     VJ / l,
                     VJvis / l,
                     Pt2 / l,
                     std::sqrt(err / J2),
                     b,
                     X,
                     rate,
                     F,
                     Fp,
                     gmax,
                     active / l,
                     E / l,
                     Ebar / l,
                     H / l,
                     A / l,
                     AJ / l,
                     C2 / l,
                     Qr / l,
                     Qa / l,
                     M / l,
                     rel / l})
        out << ',' << x;
    out << std::endl;
}
int main(int argc, char **argv) {
    assert(argc == 3 || argc == 4);
    init();
    std::string dir = argv[1];
    bool original = dir == "native";
    std::ifstream in(original ? "native_index.csv" : dir + "/replay.csv");
    bool append = argc == 4;
    std::ofstream out(dir + ".csv.jet", append ? std::ios::app : std::ios::out);
    if (!append)
        out << "k,t,U,Z,Y,LuJ,grad_v2,Ydot,LuJ_visc,v2,J2,vJ,vJ_visc,gradPt2,jet_resid,b,X,ellp,F,"
               "Fp,gmax,active,E,Ebar,h,A,Aj,C2,Qr,Qa,M,Qrel\n";
    out << std::setprecision(17);
    std::string line;
    std::getline(in, line);
    double peak = Z0;
    while (std::getline(in, line)) {
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream row(line);
        int k;
        double t, U, Z;
        row >> k >> t >> U >> Z;
        if (k > atoi(argv[2]))
            break;
        bool has = k == 1 || k == 7 || k == 11 || k == 21 || k == 5579;
        if (append && k <= atoi(argv[3])) {
            if (k == 1) {
                std::ifstream f(dir + "/1.raw", std::ios::binary);
                f.read((char *)u.data(), sizeof(u));
                assert(f);
                std::ostringstream sink;
                diagnose(k, t, peak, sink);
            }
        } else if (original ? has : line.back() == '1') {
            if (original) {
                read_faces(k == 5579 ? "state.bin" : "field_" + std::to_string(k) + ".bin", u);
                project(u);
            } else {
                std::ifstream f(dir + "/" + std::to_string(k) + ".raw", std::ios::binary);
                f.read((char *)u.data(), sizeof(u));
                assert(f);
            }
            diagnose(k, t, peak, out);
        }
        peak = std::max(peak, Z);
    }
}
