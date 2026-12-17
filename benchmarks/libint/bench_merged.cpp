// Full second-derivative (Hessian) block set of one primitive (pp|ps) quartet:
// automateusz-style (10 blocks + Boys) vs libint2 Engine (deriv_order = 2).
// Prints JSON: correctness vs libint and median time per quartet (us).
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <random>
#include <string>
#include <vector>
#include "common.hpp"

void merged_ppps_hessian(double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, const double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*, double*);

// One call of the merged function = raw outputs of the 6 generated-block calls (AA AB AC BB BC CC),
// then the same index remaps as the derived block files, then translational invariance for D blocks.
inline void merged_hessian(const libint2::FmEval_Chebyshev7<double>& fm, const Quartet& q, AutoHessian& H) {
    static double T[6][9][NELEM];
    double bs[MMAX + 1];
    boys_values(fm, q, bs);
    std::memset(T, 0, sizeof(T));
    std::memset(&H, 0, sizeof(H));
    double* o[54];
    for (int c = 0; c < 6; ++c) for (int k = 0; k < 9; ++k) o[c * 9 + k] = T[c][k];
    merged_ppps_hessian(q.a, q.A[0], q.A[1], q.A[2], q.b, q.B[0], q.B[1], q.B[2], q.c, q.C[0], q.C[1], q.C[2],
        q.d, q.D[0], q.D[1], q.D[2], bs, o[0], o[1], o[2], o[3], o[4], o[5], o[6], o[7], o[8], o[9], o[10], o[11], o[12], o[13], o[14], o[15], o[16], o[17], o[18], o[19], o[20], o[21], o[22], o[23], o[24], o[25], o[26], o[27], o[28], o[29], o[30], o[31], o[32], o[33], o[34], o[35], o[36], o[37], o[38], o[39], o[40], o[41], o[42], o[43], o[44], o[45], o[46], o[47], o[48], o[49], o[50], o[51], o[52], o[53]);
    for (int k = 0; k < 9; ++k)
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) for (int l = 0; l < 3; ++l) {
            const int dst = (i * 3 + j) * 3 + l;
            H.h[0][k][dst] = T[0][k][dst];
            H.h[1][k][dst] = T[1][k][dst];
            H.h[2][k][dst] = T[2][k][dst];
            H.h[4][k][dst] = T[3][k][(j * 3 + i) * 3 + l];   // BB: AA with A<->B
            H.h[5][k][dst] = T[4][k][(j * 3 + i) * 3 + l];   // BC: AC with A<->B
            H.h[7][k][dst] = T[5][k][(l * 3 + i) * 3 + j];   // CC: (ps|pp) AA with (CDAB)
        }
    invariance_d_blocks(H);
}

int main(int argc, char** argv) {
    const std::string mode = argc > 1 ? argv[1] : "ten";
    const bool run_libint = mode == "libint";
    auto hessian = mode == "merged" ? merged_hessian : mode == "six" ? automateusz_hessian_invariance : automateusz_hessian;
    libint2::initialize();
    libint2::FmEval_Chebyshev7<double> fm(MMAX);
    LibintSetup L;
    const int M = 1024;
    std::mt19937_64 gen(11);
    std::uniform_real_distribution<double> ex(0.2, 3.0), xyz(-2.0, 2.0);
    std::vector<Quartet> qs(M);
    std::vector<std::array<libint2::Shell, 4>> sh(M);
    for (int t = 0; t < M; ++t) {
        qs[t] = Quartet{ex(gen), ex(gen), ex(gen), ex(gen), {xyz(gen), xyz(gen), xyz(gen)},
                        {xyz(gen), xyz(gen), xyz(gen)}, {xyz(gen), xyz(gen), xyz(gen)},
                        {xyz(gen), xyz(gen), xyz(gen)}};
        sh[t] = shells(qs[t]);
    }
    static AutoHessian H;

    // correctness: automateusz (this build) vs libint, after removing the primitive normalization
    long compared = 0, failures = 0;
    double max_rel = 0;
    for (int t = 0; t < M; ++t) {
        const Quartet& q = qs[t];
        hessian(fm, q, H);
        L.engine.compute(sh[t][0], sh[t][1], sh[t][2], sh[t][3]);
        const auto& res = L.engine.results();
        auto N = [](double a, int l) { return std::pow(2 * a / M_PI, 0.75) * std::pow(4 * a, l / 2.0); };
        const double norm = N(q.a, 1) * N(q.b, 1) * N(q.c, 1) * N(q.d, 0);
        double scale = 1e-300;
        for (int b = 0; b < 10; ++b) for (int k = 0; k < 9; ++k) for (int e = 0; e < NELEM; ++e)
            scale = std::max(scale, std::abs(H.h[b][k][e]));
        for (int b = 0; b < 10; ++b)
            for (int k1 = 0; k1 < 3; ++k1)
                for (int k2 = 0; k2 < 3; ++k2) {
                    int i = 3 * BLOCKS[b].c1 + k1, j = 3 * BLOCKS[b].c2 + k2;
                    if (i > j) std::swap(i, j);
                    const double* lb = res[pair_index(i, j)];
                    for (int e = 0; e < NELEM; ++e) {
                        const double a = H.h[b][k1 * 3 + k2][e], l = lb[e] / norm;
                        const double d = std::abs(a - l);
                        if (std::abs(a) > 1e-10 * scale) {
                            ++compared;
                            max_rel = std::max(max_rel, d / std::abs(a));
                            if (d > 1e-8 * std::abs(a)) ++failures;
                        } else if (d > 1e-10 * scale) {
                            ++failures;
                        }
                    }
                }
    }

    double sink = 0;
    auto run = [&](int n) {
        auto start = std::chrono::steady_clock::now();
        for (int t = 0; t < n; ++t) {
            const int k = t % M;
            if (run_libint) {
                L.engine.compute(sh[k][0], sh[k][1], sh[k][2], sh[k][3]);
                sink += L.engine.results()[t % 78][t % NELEM];
            } else {
                hessian(fm, qs[k], H);
                sink += H.h[t % 10][t % 9][t % NELEM];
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
