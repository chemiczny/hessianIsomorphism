// Full gradient (4 centers x 3 components x NELEM elements) of the ERIs of one primitive quartet:
// niedoida-generated functions (as linked into this binary) vs libint2 Engine (deriv_order = 1).
// The quartet (sizes, generated functions, how niedoida calls them) comes from quartet.hpp (generate.py).
// Modes: four   - every center computed by its niedoida call (function + center order + element scatter)
//        three  - the same without INVARIANCE_CENTER, which comes from translational invariance
//        merged - the generated merged function (the 3 calls inlined), INVARIANCE_CENTER from invariance
//        libint - libint only
// Prints JSON: correctness vs libint and median time per quartet (us).
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <random>
#include <string>
#include <vector>
#include <libint2.hpp>
#include <libint2/boys.h>
#include "quartet.hpp"

struct Quartet {
    double e[4];                       // exponents of A, B, C, D
    std::array<double, 3> R[4];        // centers
};
struct Gradient { double g[4][3][NELEM]; };  // [center][component][element]

static void boys_values(const libint2::FmEval_Chebyshev7<double>& fm, const Quartet& q, double* bs) {
    const double p = q.e[0] + q.e[1], qq = q.e[2] + q.e[3], rho = p * qq / (p + qq);
    double T = 0;
    for (int i = 0; i < 3; ++i) {
        const double P = (q.e[0] * q.R[0][i] + q.e[1] * q.R[1][i]) / p;
        const double Q = (q.e[2] * q.R[2][i] + q.e[3] * q.R[3][i]) / qq;
        T += (P - Q) * (P - Q);
    }
    fm.eval(bs, rho * T, MMAX);
}

// raw output of one niedoida call (in the function's element order) -> ABCD order, as niedoida's dispatchers do
static void scatter(const Call& c, double (*t)[NELEM], double (*g)[NELEM]) {
    for (int k = 0; k < 3; ++k)
        for (int e = 0; e < NELEM; ++e) g[k][c.perm[e]] += t[k][e];
}

static void call(const Call& c, const Quartet& q, const double* bs, double (*g)[NELEM]) {
    const int* o = c.order;
    double t[3][NELEM];
    double(*out)[NELEM] = g;
    if (!c.identity) {
        std::memset(t, 0, sizeof(t));
        out = t;
    }
    c.fn(q.e[o[0]], q.R[o[0]][0], q.R[o[0]][1], q.R[o[0]][2], q.e[o[1]], q.R[o[1]][0], q.R[o[1]][1], q.R[o[1]][2],
         q.e[o[2]], q.R[o[2]][0], q.R[o[2]][1], q.R[o[2]][2], q.e[o[3]], q.R[o[3]][0], q.R[o[3]][1], q.R[o[3]][2], bs,
         out[0], out[1], out[2]);
    if (!c.identity) scatter(c, t, g);
}

static void invariance(Gradient& G) {
    auto& g = G.g;
    const int x = INVARIANCE_CENTER;
    for (int k = 0; k < 3; ++k)
        for (int e = 0; e < NELEM; ++e) {
            double s = 0;
            for (int c = 0; c < 4; ++c)
                if (c != x) s += g[c][k][e];
            g[x][k][e] = -s;
        }
}

static void gradient(const std::string& mode, const libint2::FmEval_Chebyshev7<double>& fm, const Quartet& q,
                     Gradient& G) {
    double bs[MMAX + 1];
    boys_values(fm, q, bs);
    std::memset(&G, 0, sizeof(G));
    if (mode == "merged") {
        static double raw[3][3][NELEM];
        double(*o[3])[NELEM];
        for (int i = 0; i < 3; ++i) {
            const Call& c = CALLS[MERGED_CENTERS[i]];
            o[i] = c.identity ? G.g[MERGED_CENTERS[i]] : raw[i];
            if (!c.identity) std::memset(raw[i], 0, sizeof(raw[i]));
        }
        MERGED_FN(q.e[0], q.R[0][0], q.R[0][1], q.R[0][2], q.e[1], q.R[1][0], q.R[1][1], q.R[1][2], q.e[2], q.R[2][0],
                  q.R[2][1], q.R[2][2], q.e[3], q.R[3][0], q.R[3][1], q.R[3][2], bs, o[0][0], o[0][1], o[0][2],
                  o[1][0], o[1][1], o[1][2], o[2][0], o[2][1], o[2][2]);
        for (int i = 0; i < 3; ++i)
            if (!CALLS[MERGED_CENTERS[i]].identity) scatter(CALLS[MERGED_CENTERS[i]], raw[i], G.g[MERGED_CENTERS[i]]);
        invariance(G);
        return;
    }
    for (int c = 0; c < 4; ++c)
        if (mode == "four" || c != INVARIANCE_CENTER) call(CALLS[c], q, bs, G.g[c]);
    if (mode == "three") invariance(G);
}

int main(int argc, char** argv) {
    const std::string mode = argc > 1 ? argv[1] : "four";
    if (mode == "merged" && !MERGED_FN) {
        std::fprintf(stderr, "merged function not linked\n");
        return 2;
    }
    const bool run_libint = mode == "libint";
    libint2::initialize();
    libint2::FmEval_Chebyshev7<double> fm(MMAX);
    libint2::Engine engine(libint2::Operator::coulomb, 1, 1, 1);
    engine.set_precision(0.0);

    const int M = 1024;
    std::mt19937_64 gen(11);
    std::uniform_real_distribution<double> ex(0.2, 3.0), xyz(-2.0, 2.0);
    std::vector<Quartet> qs(M);
    std::vector<std::array<libint2::Shell, 4>> sh(M);
    for (int t = 0; t < M; ++t) {
        Quartet& q = qs[t];
        for (int c = 0; c < 4; ++c) q.e[c] = ex(gen);
        for (int c = 0; c < 4; ++c) q.R[c] = {xyz(gen), xyz(gen), xyz(gen)};
        using libint2::Shell;
        for (int c = 0; c < 4; ++c) sh[t][c] = Shell{{q.e[c]}, {{SHELL_L[c], false, {1.0}}}, q.R[c]};
    }
    static Gradient G;

    // correctness vs libint (libint results: shell set index = 3 * center + component), after removing
    // libint's primitive normalization N = (2a/pi)^(3/4) (4a)^(l/2)
    long compared = 0, failures = 0;
    double max_rel = 0;
    if (!run_libint)
        for (int t = 0; t < M; ++t) {
            const Quartet& q = qs[t];
            gradient(mode, fm, q, G);
            engine.compute(sh[t][0], sh[t][1], sh[t][2], sh[t][3]);
            const auto& res = engine.results();
            double norm = 1;
            for (int c = 0; c < 4; ++c)
                norm *= std::pow(2 * q.e[c] / M_PI, 0.75) * std::pow(4 * q.e[c], SHELL_L[c] / 2.0);
            double scale = 1e-300;
            for (auto& c : G.g) for (auto& k : c) for (double v : k) scale = std::max(scale, std::abs(v));
            for (int c = 0; c < 4; ++c)
                for (int k = 0; k < 3; ++k)
                    for (int e = 0; e < NELEM; ++e) {
                        const double a = G.g[c][k][e], l = res[3 * c + k][e] / norm, d = std::abs(a - l);
                        if (std::abs(a) > 1e-10 * scale) {
                            ++compared;
                            max_rel = std::max(max_rel, d / std::abs(a));
                            if (d > 1e-8 * std::abs(a)) ++failures;
                        } else if (d > 1e-10 * scale) {
                            ++failures;
                        }
                    }
        }

    double sink = 0;
    auto run = [&](int n) {
        auto start = std::chrono::steady_clock::now();
        for (int t = 0; t < n; ++t) {
            const int k = t % M;
            if (run_libint) {
                engine.compute(sh[k][0], sh[k][1], sh[k][2], sh[k][3]);
                sink += engine.results()[t % 12][t % NELEM];
            } else {
                gradient(mode, fm, qs[k], G);
                sink += G.g[t % 4][t % 3][t % NELEM];
            }
        }
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    };
    int n = 1;
    while (run(n) < 0.02) n *= 2;
    n = std::max(1, int(n * 0.3 / run(n)));
    std::vector<double> times;
    for (int rep = 0; rep < 7; ++rep) times.push_back(run(n) / n * 1e6);
    std::sort(times.begin(), times.end());
    std::printf("{\"compared\": %ld, \"failures\": %ld, \"max_rel\": %.2e, \"us\": %.3f, \"us_min\": %.3f, \"sink\": %d}\n",
                compared, failures, max_rel, times[3], times[0], sink == 42.0);
    libint2::finalize();
}
