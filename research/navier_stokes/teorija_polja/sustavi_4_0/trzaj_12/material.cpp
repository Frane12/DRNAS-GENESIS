// Discrete analogues of CORE (1). Keep the transport chain defect on every cell.
#include "mac64.hpp"
#include <sstream>
static Field u, v, fluxG, fluxT, G, Gt;
static Cell g, ell, ent, ellbar, entbar;
constexpr double U0 = 2 * .17656394611308446, Z0 = 2 * 2.9118721913247305;
inline double phi(double x, double f, double b) { return x > f ? log1p((x - f) / (f + b)) : 0.; }
struct Measures {
    double dr, da, K, m, neg, pos, raw, mraw, bar_prime, q, defect, defect_abs, ctr_d, ctr_K, ctr_m;
};
static Measures compute(int k, const std::string &dir, double U, double Z, double b, double X,
                        double ellp, double F, double gmax) {
    Measures result{};
    if (gmax <= F)
        return result;
    std::ifstream bin(dir + "/" + std::to_string(k) + ".raw", std::ios::binary);
    bin.read((char *)u.data(), sizeof(u));
    assert(bin);
    rhs(u, u, v, &fluxG);
    const double b1 = .25 * b * pow(X, .4) * (1 + X),
                 b2 = .25 * b * pow(1 + X, 1.25) * pow(U0 / U, .25);
    const double bar = b1 + b2, bp = b1 * (.4 + X / (1 + X)) * ellp +
                                     b2 * (1.25 * X / (1 + X) * ellp + .5 * nu * Z / U);
    for (int i = 0; i < l; i++) {
        fluxT[i] = raw<0, true>(u, v, i);
        fluxT[i + l] = raw<1, true>(u, v, i);
        fluxT[i + 2 * l] = raw<2, true>(u, v, i);
    }
    for (int i = 0; i < l; i++) {
        double r = 0;
        for (int a = 0; a < 3; a++) {
            int p = a * l + i, m = a * l + minus(i, strides[a]);
            G[p] = .5 * (fluxG[p] + fluxG[m]);
            Gt[p] = .5 * (fluxT[p] + fluxT[m]);
            r += G[p] * G[p];
        }
        g[i] = sqrt(r);
        ell[i] = phi(g[i], F, b);
        ent[i] = (g[i] + b) * ell[i] - std::max(g[i] - F, 0.);
        ellbar[i] = phi(g[i], bar, b);
        entbar[i] = (g[i] + b) * ellbar[i] - std::max(g[i] - bar, 0.);
    }
    const double coeff = nu * ih * ih;
    for (int i = 0; i < l; i++) {
        if (g[i] <= F && g[plus(i, 1)] <= F && g[minus(i, 1)] <= F && g[plus(i, n)] <= F &&
            g[minus(i, n)] <= F && g[plus(i, n * n)] <= F && g[minus(i, n * n)] <= F)
            continue;
        double dr = 0, da = 0, db = 0, adv = 0, advE = 0, lap = 0, gt = 0, rg = 0, ag = 0;
        double inv = g[i] > 0 ? 1 / g[i] : 0;
        for (int a = 0; a < 3; a++)
            gt += G[a * l + i] * Gt[a * l + i] * inv;
        for (int a = 0; a < 3; a++) {
            int left = minus(i, strides[a]), right = plus(i, strides[a]);
            double rd = 0, d2 = 0;
            for (int c = 0; c < 3; c++) {
                double d = .5 * ih * (G[c * l + right] - G[c * l + left]);
                rd += G[c * l + i] * inv * d;
                d2 += d * d;
            }
            rg += rd * rd;
            ag += std::max(0., d2 - rd * rd);
            for (int y : {left, right}) {
                double proj = 0;
                for (int c = 0; c < 3; c++)
                    proj += G[c * l + i] * G[c * l + y] * inv;
                dr += coeff * (ent[y] - ent[i] - ell[i] * (g[y] - g[i]));
                da += coeff * ell[i] * (g[y] - proj);
                db += coeff * (entbar[y] - entbar[i] - ellbar[i] * (proj - g[i]));
                double vel = .5 * ih * (y == left ? -u[a * l + left] : u[a * l + i]);
                adv += vel * (proj + g[i]);
                advE += vel * (entbar[y] + entbar[i]);
                lap += coeff * (g[i] - proj);
            }
        }
        double q = ellbar[i] * (gt + adv + lap);
        double defect = ellbar[i] * adv - advE;
        double migration = bp * std::max(g[i] - bar, 0.) / (bar + b);
        double rawK = q - migration + dr + .25 * da - db;
        double K = rawK - defect;
        double hstar = nu * sqrt(Z0 / U0) * pow(g[i], 1.5) / sqrt(Z);
        auto cap = [&](double r) { return std::min(hstar, std::max(r, 0.)); };
        double dc = nu * ((g[i] > F ? rg / (g[i] + b) : 0.) + .25 * ell[i] * ag * inv);
        double kc =
            q - migration + dc - nu * ((g[i] > bar ? rg / (g[i] + b) : 0.) + ellbar[i] * ag * inv);
        result.dr += dr;
        result.da += da;
        result.K += K;
        result.m += cap(K);
        result.neg += std::min(K, 0.);
        result.pos += std::max(K, 0.);
        result.raw += rawK;
        result.mraw += cap(rawK);
        result.bar_prime += ellbar[i] * gt - migration;
        result.q += q;
        result.defect += defect;
        result.defect_abs += fabs(defect);
        result.ctr_d += dc;
        result.ctr_K += kc;
        result.ctr_m += cap(kc);
    }
    return result;
}
int main(int argc, char **argv) {
    assert(argc == 2);
    init();
    std::string dir = argv[1], line;
    std::ifstream in(dir + ".csv.jet");
    std::ofstream out(dir + ".material.csv");
    out << "k,t,dr,da,K,m,neg,pos,raw,mraw,bar_prime,q,defect,defect_abs,ctr_d,ctr_K,ctr_m\n"
        << std::setprecision(17);
    std::getline(in, line);
    while (std::getline(in, line)) {
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream row(line);
        double a[21];
        for (double &x : a)
            row >> x;
        assert(row);
        auto r = compute(int(a[0]), dir, a[2], a[3], a[15], a[16], a[17], a[18], a[20]);
        out << a[0] << ',' << a[1];
        for (double x : {r.dr, r.da, r.K, r.m, r.neg, r.pos, r.raw, r.mraw, r.bar_prime, r.q,
                         r.defect, r.defect_abs, r.ctr_d, r.ctr_K, r.ctr_m})
            out << ',' << x / l;
        out << std::endl;
    }
}
