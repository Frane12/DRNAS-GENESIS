#include "mac64.hpp"
static Field u, v, j, stage, reference;
int main(int argc, char **argv) {
    assert(argc == 4);
    int left = atoi(argv[1]), right = atoi(argv[2]), sub = atoi(argv[3]);
    init();
    std::ifstream f("main/" + std::to_string(left) + ".raw", std::ios::binary);
    f.read((char *)u.data(), sizeof(u));
    assert(f);
    std::ifstream schedule("times.txt");
    int k;
    double t, h;
    std::cout << "k,t,Y,Ydot,LuJ,grad_v2,J2,vJ,LuJ_visc\n" << std::setprecision(17);
    while (schedule >> k >> t >> h && k <= right) {
        if (k < left)
            continue;
        if (k > left)
            for (int i = 0; i < sub; i++)
                advance(u, stage, v, h / sub);
        rhs(u, u, v);
        rhs<true>(u, v, j);
        double y = 0, b = 0, q = 0, j2 = 0, vj = 0, vis = 0;
#pragma omp parallel for reduction(+ : y, b, q, j2, vj, vis)
        for (int p = 0; p < 3 * l; p++) {
            double lu = L(u.data(), p), lv = L(v.data(), p);
            y += lu * v[p];
            b += lu * j[p];
            q += lv * v[p];
            j2 += j[p] * j[p];
            vj += v[p] * j[p];
            vis -= nu * lu * lv;
        }
        std::cout << k << ',' << t << ',' << y / l << ',' << (b + q) / l << ',' << b / l << ','
                  << q / l << ',' << j2 / l << ',' << vj / l << ',' << vis / l << std::endl;
    }
    std::ifstream checkpoint("main/" + std::to_string(right) + ".raw", std::ios::binary);
    checkpoint.read((char *)reference.data(), sizeof(reference));
    assert(checkpoint);
    double e = 0, d = 0;
    for (int p = 0; p < 3 * l; p++) {
        d += reference[p] * reference[p];
        e += pow(reference[p] - u[p], 2);
    }
    std::cerr << "relative L2 vs saved endpoint " << std::setprecision(14) << sqrt(e / d)
              << std::endl;
    if (sub == 1)
        assert(sqrt(e / d) < 1e-12);
}
