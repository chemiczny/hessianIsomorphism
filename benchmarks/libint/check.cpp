// Determine the mapping between automateusz blocks and libint's 78 second-derivative buffers.
#include <cstdio>
#include <random>
#include "common.hpp"

int main() {
    libint2::initialize();
    libint2::FmEval_Chebyshev7<double> fm(MMAX);
    LibintSetup L;
    std::mt19937_64 gen(3);
    std::uniform_real_distribution<double> ex(0.3, 2.0), xyz(-1.0, 1.0);
    Quartet q{ex(gen), ex(gen), ex(gen), ex(gen), {xyz(gen), xyz(gen), xyz(gen)}, {xyz(gen), xyz(gen), xyz(gen)},
              {xyz(gen), xyz(gen), xyz(gen)}, {xyz(gen), xyz(gen), xyz(gen)}};

    static AutoHessian H;
    automateusz_hessian(fm, q, H);
    auto s = shells(q);
    L.engine.compute(s[0], s[1], s[2], s[3]);
    const auto& res = L.engine.results();
    std::printf("libint buffers: %zu\n", res.size());

    // hypothesis: block (c1,c2), array k1*3+k2 = d/d(c1,k1) d/d(c2,k2); element order identical
    for (int swap = 0; swap < 2; ++swap) {
        double ratio_min = 1e300, ratio_max = -1e300, worst = 0;
        int n = 0;
        for (int b = 0; b < 10; ++b)
            for (int k1 = 0; k1 < 3; ++k1)
                for (int k2 = 0; k2 < 3; ++k2) {
                    int i = 3 * BLOCKS[b].c1 + (swap ? k2 : k1), j = 3 * BLOCKS[b].c2 + (swap ? k1 : k2);
                    if (i > j) std::swap(i, j);
                    const double* lb = res[pair_index(i, j)];
                    for (int e = 0; e < NELEM; ++e) {
                        const double a = H.h[b][k1 * 3 + k2][e], l = lb[e];
                        if (std::abs(l) < 1e-12 && std::abs(a) < 1e-12) continue;
                        if (std::abs(l) < 1e-14) { worst = 1e300; continue; }
                        const double r = a / l;
                        ratio_min = std::min(ratio_min, r);
                        ratio_max = std::max(ratio_max, r);
                        ++n;
                    }
                }
        std::printf("hypothesis %s: %d values, ratio auto/libint in [%.12g, %.12g]%s\n",
                    swap ? "(xy = d/dc1_y d/dc2_x)" : "(xy = d/dc1_x d/dc2_y)", n, ratio_min, ratio_max,
                    worst > 0 ? "  (some libint zeros where auto nonzero)" : "");
    }
    // expected ratio if automateusz uses unnormalized primitives: 1 / prod N(alpha, l)
    auto N = [](double a, int l) {
        return std::pow(2 * a / M_PI, 0.75) * std::pow(4 * a, l / 2.0);  // (2l-1)!! = 1 for l<=1
    };
    std::printf("1/prod(N) = %.12g\n", 1.0 / (N(q.a, 1) * N(q.b, 1) * N(q.c, 1) * N(q.d, 0)));
    libint2::finalize();
}
