#include "mac64.hpp"
static Field u, v, stage, reference;
int main(int argc, char **argv) {
    assert(argc == 4);
    int end = atoi(argv[1]), sub = atoi(argv[2]);
    std::string dir = argv[3];
    init();
    read_faces("field_1.bin", u);
    project(u);
    std::ifstream schedule("times.txt");
    std::ofstream out(dir + "/replay.csv");
    out << "k,t,U,Z,A2,rel_L2,rel_H2,saved\n" << std::setprecision(17);
    double t, h, start = omp_get_wtime();
    int k;
    while (schedule >> k >> t >> h && k <= end) {
        if (!k)
            continue;
        if (k > 1)
            for (int j = 0; j < sub; j++)
                advance(u, stage, v, h / sub);
        bool has = k == 1 || k == 7 || k == 11 || k == 21 || k == 5579;
        if (has)
            read_faces(k == 5579 ? "state.bin" : "field_" + std::to_string(k) + ".bin", reference);
        double U = 0, Z = 0, A = 0, ef = 0, eh = 0, nh = 0;
#pragma omp parallel for reduction(+ : U, Z, A, ef, eh, nh)
        for (int i = 0; i < 3 * l; i++) {
            double b = L(u.data(), i);
            U += u[i] * u[i];
            Z += u[i] * b;
            A += b * b;
            if (has) {
                double x = u[i] - reference[i], y = reference[i] + L(reference.data(), i);
                ef += x * x;
                eh += (u[i] + b - y) * (u[i] + b - y);
                nh += y * y;
            }
        }
        bool save = k <= 320 || (k <= 800 && k % 4 == 0) || k % 32 == 0 || has;
        if (save) {
            std::ofstream bin(dir + "/" + std::to_string(k) + ".raw", std::ios::binary);
            bin.write((const char *)u.data(), sizeof(u));
            assert(bin);
        }
        out << k << ',' << t << ',' << U / l << ',' << Z / l << ',' << A / l << ',';
        if (has)
            out << sqrt(ef / U) << ',' << sqrt(eh / nh);
        else
            out << ',';
        out << ',' << save << std::endl;
        if (has || k % 100 == 0)
            std::cerr << k << " t=" << t << " Z=" << Z / l << " rel=" << sqrt(ef / U)
                      << " elapsed=" << omp_get_wtime() - start << std::endl;
    }
}
