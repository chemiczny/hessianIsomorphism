// Shared pieces: automateusz full Hessian of a primitive (pp|ps) quartet, and libint's.
#pragma once
#include <array>
#include <cmath>
#include <cstring>
#include <libint2.hpp>
#include <libint2/boys.h>

#define AUTOMATEUSZ_ARGS                                                                        \
    const double, const double, const double, const double, const double, const double,       \
        const double, const double, const double, const double, const double, const double,   \
        const double, const double, const double, const double, const double* const,          \
        double* const, double* const, double* const, double* const, double* const,            \
        double* const, double* const, double* const, double* const

void second_derivative_ee_1110_11(AUTOMATEUSZ_ARGS);
void second_derivative_ee_1110_12(AUTOMATEUSZ_ARGS);
void second_derivative_ee_1110_13(AUTOMATEUSZ_ARGS);
void second_derivative_ee_1110_14(AUTOMATEUSZ_ARGS);
void second_derivative_ee_1110_22(AUTOMATEUSZ_ARGS);
void second_derivative_ee_1110_23(AUTOMATEUSZ_ARGS);
void second_derivative_ee_1110_24(AUTOMATEUSZ_ARGS);
void second_derivative_ee_1110_33(AUTOMATEUSZ_ARGS);
void second_derivative_ee_1110_34(AUTOMATEUSZ_ARGS);
void second_derivative_ee_1110_44(AUTOMATEUSZ_ARGS);

using BlockFn = void (*)(AUTOMATEUSZ_ARGS);
// blocks X<=Y over centers A,B,C,D (0..3)
struct Block { int c1, c2; BlockFn fn; };
static const Block BLOCKS[10] = {
    {0, 0, second_derivative_ee_1110_11}, {0, 1, second_derivative_ee_1110_12},
    {0, 2, second_derivative_ee_1110_13}, {0, 3, second_derivative_ee_1110_14},
    {1, 1, second_derivative_ee_1110_22}, {1, 2, second_derivative_ee_1110_23},
    {1, 3, second_derivative_ee_1110_24}, {2, 2, second_derivative_ee_1110_33},
    {2, 3, second_derivative_ee_1110_34}, {3, 3, second_derivative_ee_1110_44}};

constexpr int NELEM = 27;   // (p p | p s) = 3*3*3*1
constexpr int MMAX = 5;     // Boys F_0..F_5

struct Quartet {
    double a, b, c, d;               // exponents
    std::array<double, 3> A, B, C, D;  // centers
};

// H[block][k1*3+k2][elem], k1 = coordinate of first center, k2 = of second
struct AutoHessian { double h[10][9][NELEM]; };

inline void boys_values(const libint2::FmEval_Chebyshev7<double>& fm, const Quartet& q, double* bs) {
    const double p = q.a + q.b, qq = q.c + q.d, rho = p * qq / (p + qq);
    double T = 0;
    for (int i = 0; i < 3; ++i) {
        const double P = (q.a * q.A[i] + q.b * q.B[i]) / p, Q = (q.c * q.C[i] + q.d * q.D[i]) / qq;
        T += (P - Q) * (P - Q);
    }
    fm.eval(bs, rho * T, MMAX);
}

inline void automateusz_hessian(const libint2::FmEval_Chebyshev7<double>& fm, const Quartet& q, AutoHessian& H) {
    double bs[MMAX + 1];
    boys_values(fm, q, bs);
    std::memset(&H, 0, sizeof(H));
    for (int b = 0; b < 10; ++b) {
        double* o[9];
        for (int k = 0; k < 9; ++k) o[k] = H.h[b][k];
        BLOCKS[b].fn(q.a, q.A[0], q.A[1], q.A[2], q.b, q.B[0], q.B[1], q.B[2], q.c, q.C[0], q.C[1], q.C[2],
                     q.d, q.D[0], q.D[1], q.D[2], bs, o[0], o[1], o[2], o[3], o[4], o[5], o[6], o[7], o[8]);
    }
}

struct LibintSetup {
    libint2::Engine engine{libint2::Operator::coulomb, 1, 1, 2};
    LibintSetup() { engine.set_precision(0.0); }
};

inline std::array<libint2::Shell, 4> shells(const Quartet& q) {
    using libint2::Shell;
    return {Shell{{q.a}, {{1, false, {1.0}}}, q.A}, Shell{{q.b}, {{1, false, {1.0}}}, q.B},
            Shell{{q.c}, {{1, false, {1.0}}}, q.C}, Shell{{q.d}, {{0, false, {1.0}}}, q.D}};
}

// index of the (i<=j) pair among 12 coordinates, upper triangle row-major
inline int pair_index(int i, int j) { return i * 12 - i * (i - 1) / 2 + (j - i); }

// The 4 blocks involving D from translational invariance (sum of derivatives over all centers = 0).
// Block index: AA0 AB1 AC2 AD3 BB4 BC5 BD6 CC7 CD8 DD9; T(b,k1,k2) = H[b][k2][k1] (swap center roles).
inline void invariance_d_blocks(AutoHessian& H) {
    auto& h = H.h;
    for (int k1 = 0; k1 < 3; ++k1)
        for (int k2 = 0; k2 < 3; ++k2) {
            const int k = k1 * 3 + k2, t = k2 * 3 + k1;
            for (int e = 0; e < NELEM; ++e) {
                h[3][k][e] = -(h[0][k][e] + h[1][k][e] + h[2][k][e]);
                h[6][k][e] = -(h[1][t][e] + h[4][k][e] + h[5][k][e]);
                h[8][k][e] = -(h[2][t][e] + h[5][t][e] + h[7][k][e]);
            }
        }
    for (int k = 0; k < 9; ++k)
        for (int e = 0; e < NELEM; ++e) h[9][k][e] = -(h[3][k][e] + h[6][k][e] + h[8][k][e]);
}

inline void automateusz_hessian_invariance(const libint2::FmEval_Chebyshev7<double>& fm, const Quartet& q,
                                           AutoHessian& H) {
    static const int SIX[6] = {0, 1, 2, 4, 5, 7};
    double bs[MMAX + 1];
    boys_values(fm, q, bs);
    std::memset(&H, 0, sizeof(H));
    for (int b : SIX) {
        double* o[9];
        for (int k = 0; k < 9; ++k) o[k] = H.h[b][k];
        BLOCKS[b].fn(q.a, q.A[0], q.A[1], q.A[2], q.b, q.B[0], q.B[1], q.B[2], q.c, q.C[0], q.C[1], q.C[2],
                     q.d, q.D[0], q.D[1], q.D[2], bs, o[0], o[1], o[2], o[3], o[4], o[5], o[6], o[7], o[8]);
    }
    invariance_d_blocks(H);
}
