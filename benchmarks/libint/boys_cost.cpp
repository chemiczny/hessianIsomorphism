#include <algorithm>
#include <chrono>
#include <cstdio>
#include <random>
#include <vector>
#include "common.hpp"
int main() {
    libint2::FmEval_Chebyshev7<double> fm(MMAX);
    const int M = 1024; std::mt19937_64 gen(11);
    std::uniform_real_distribution<double> ex(0.2, 3.0), xyz(-2.0, 2.0);
    std::vector<Quartet> qs(M);
    for (auto& q : qs) q = Quartet{ex(gen), ex(gen), ex(gen), ex(gen), {xyz(gen), xyz(gen), xyz(gen)},
        {xyz(gen), xyz(gen), xyz(gen)}, {xyz(gen), xyz(gen), xyz(gen)}, {xyz(gen), xyz(gen), xyz(gen)}};
    double sink = 0, bs[MMAX + 1];
    auto run = [&](int n) { auto s = std::chrono::steady_clock::now();
        for (int t = 0; t < n; ++t) { boys_values(fm, qs[t % M], bs); sink += bs[t % (MMAX + 1)]; }
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - s).count(); };
    int n = 1; while (run(n) < 0.02) n *= 2; n = int(n * 0.3 / run(n));
    std::vector<double> t; for (int r = 0; r < 7; ++r) t.push_back(run(n) / n * 1e6);
    std::sort(t.begin(), t.end()); std::printf("Boys F0..F%d incl. T: %.4f us %d\n", MMAX, t[3], sink == 42.0);
}
