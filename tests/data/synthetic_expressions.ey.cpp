#include <cmath>
namespace {
    const double Pi = M_PI;
}
void synthetic_expressions(
    const double ae,
    const double be,
    const double ce,
    const double* const bs,
    double* const out)
{
    const double C1 = ae * be + be * ae;
    const double C2 = ( ae + be ) * ( ae + be );
    const double C3 = ae * ae + 2 * ae * be + be * be;
    const double C4 =  - ae / be;
    const double C5 = std::pow(ae, 2) - std::pow(be, -1);
    const double C6 = std::exp( - ( std::pow(ae - be, 2) * ce)  / ( ae + ce) );
    const double C7 = std::sqrt(Pi) * bs[0] / bs[1];
    const double C8 = 0.5 * ae - 1.5 * be;
    const double C9 = ae - ( be - ce );
    const double C10 =  - ( 2 * ae * ( be - ce)  * C6)  / C2;
    const double C11 = ( C1 * C3 * -2 * ce *
        C4) / 2.0 + C5;
    const double C12 = ( - ( 2 * ae * be)  / ce)  / ( 2 * ce) ;
    out[0] = C1 + C2;
    out[1] = C3 - C1;
    out[2] = C4 * C5;
    out[3] = C6 * C7;
    out[4] = C8 + C9;
    out[5] = C10 + C11;
    out[6] = C12 - C1 / C3;
    out[7] += C2 * C2 - C1 * C3;
    out[8] += C11;
}
