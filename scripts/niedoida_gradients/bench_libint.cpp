// Full gradient (all 12 components) of a contracted shell quartet: niedoida's gto_d1_kit against libint.
// usage: bench_libint K     (K primitives per shell); link with one build of libgto_d1_kit, libmisc_kit and libint2
// Both sides get the pair in the better of the two bra/ket orders; libint also gets precomputed shell pairs.
#include "gto_d1_kit/gto_d1_kit.hpp"
#include "misc_kit/special_functions.hpp"
#include <chrono>
#include <cstdio>
#include <libint2.hpp>
#include <random>
#include <string>
using Clock = std::chrono::steady_clock;

template <class F> double time_us(F f)
{
    auto run = [&](int m) {
        auto t = Clock::now();
        for (int i = 0; i < m; ++i)
            f(i % 16);
        return std::chrono::duration<double>(Clock::now() - t).count();
    };
    int m = 16;
    while (run(m) < 0.006)
        m *= 2;
    double best = 1e9;
    for (int r = 0; r < 9; ++r)
        best = std::min(best, run(m) / m);
    return best * 1e6;
}

int main(int argc, char** argv)
{
    libint2::initialize();
    std::mt19937_64 g(5);
    std::uniform_real_distribution<double> exponent(0.2, 3), coordinate(-2, 2), coefficient(0.2, 1);
    const int K = atoi(argv[1]);
    for (std::string q : {"ssss", "psss", "psps", "ppss", "ppps", "pppp", "dsss", "dsps", "dspp", "dsds", "dpss",
                          "dpps", "dppp", "dpds", "dpdp", "ddss", "ddps", "ddpp", "ddds", "dddp", "dddd"}) {
        double ours = 1e9, lib = 1e9, worst = 0;
        for (int order = 0; order < 2; ++order) {
            const std::string s = order ? q.substr(2) + q.substr(0, 2) : q;
            int l[4];
            size_t n = 1;
            for (int i = 0; i < 4; ++i) {
                l[i] = std::string("spd").find(s[i]);
                n *= 2 * l[i] + 1;
            }
            libint2::Engine engine(libint2::Operator::coulomb, K, 2, 1);
            engine.set_precision(0.);
            std::vector<std::vector<libint2::Shell>> shells(16);
            std::vector<libint2::ShellPair> bra(16), ket(16);
            for (int c = 0; c < 16; ++c) {
                for (int i = 0; i < 4; ++i) {
                    libint2::svector<double> e, d;
                    for (int k = 0; k < K; ++k) {
                        e.push_back(exponent(g));
                        d.push_back(coefficient(g));
                    }
                    shells[c].push_back(libint2::Shell{
                        e, {{l[i], l[i] > 1, d}}, {{coordinate(g), coordinate(g), coordinate(g)}}});
                }
                bra[c].init(shells[c][0], shells[c][1], -1000.);
                ket[c].init(shells[c][2], shells[c][3], -1000.);
            }
            std::vector<double> h(12 * n);
            const int N = l[0] + l[1] + l[2] + l[3];
            auto niedoida = [&](int c) {
                std::fill(h.begin(), h.end(), 0.);
                const auto& v = shells[c];
                const auto &A = v[0].O, &B = v[1].O, &C = v[2].O, &D = v[3].O;
                double bs[12];
                for (int i = 0; i < K; ++i)
                    for (int j = 0; j < K; ++j)
                        for (int k = 0; k < K; ++k)
                            for (int m = 0; m < K; ++m) {
                                const double a = v[0].alpha[i], b = v[1].alpha[j], cc = v[2].alpha[k],
                                             d = v[3].alpha[m], p = a + b, r = cc + d;
                                double R2 = 0;
                                for (int x = 0; x < 3; ++x) {
                                    const double w = (a * A[x] + b * B[x]) / p - (cc * C[x] + d * D[x]) / r;
                                    R2 += w * w;
                                }
                                niedoida::misc::fast_boys.generalized_boys(
                                    N + 1, p * r / (p + r) * R2,
                                    v[0].contr[0].coeff[i] * v[1].contr[0].coeff[j] * v[2].contr[0].coeff[k] *
                                        v[3].contr[0].coeff[m],
                                    bs);
                                for (int atom = 0; atom < 4; ++atom)
                                    gto_two_electrons_gradient(atom, l[0], l[1], l[2], l[3], a, A[0], A[1], A[2], b,
                                                               B[0], B[1], B[2], cc, C[0], C[1], C[2], d, D[0], D[1],
                                                               D[2], bs, &h[3 * atom * n], &h[(3 * atom + 1) * n],
                                                               &h[(3 * atom + 2) * n]);
                            }
            };
            auto libint = [&](int c) {
                const auto& v = shells[c];
                engine.compute2<libint2::Operator::coulomb, libint2::BraKet::xx_xx, 1>(v[0], v[1], v[2], v[3], &bra[c],
                                                                                       &ket[c]);
            };
            ours = std::min(ours, time_us(niedoida));
            lib = std::min(lib, time_us(libint));
            niedoida(3);
            libint(3);
            // the kits order and normalize the functions differently, so compare per function up to order and factor:
            // the sum of squares over the functions is only comparable for s and p
            if (N == l[0] + l[1] + l[2] + l[3] && q.find('d') == std::string::npos) {
                double scale = 0, w = 0;
                for (double t : h)
                    scale = std::max(scale, std::abs(t));
                double ratio = 0;
                for (int i = 0; i < 12; ++i)
                    for (size_t e = 0; e < n; ++e)
                        if (std::abs(h[i * n + e]) > 0.5 * scale)
                            ratio = engine.results()[i][e] / h[i * n + e];
                for (int i = 0; i < 12; ++i)
                    for (size_t e = 0; e < n; ++e)
                        w = std::max(w, std::abs(engine.results()[i][e] - ratio * h[i * n + e]) / (ratio * scale));
                worst = std::max(worst, std::abs(w));
            }
        }
        printf("%s %d %.3f %.3f %.1e\n", q.c_str(), K, ours, lib, worst);
        fflush(stdout);
    }
    libint2::finalize();
}
