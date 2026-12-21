#include <cmath>
namespace {
    const double Pi = M_PI;
}
void synthetic_expressions(
const double ae , 
const double be , 
const double ce , 
const double* const bs , 
double* const out ) 
{
    double cnst0 = -1;
    double cnst3 = ae*be;
    double cnst4 = ae+be;
    double cnst6 = ae-be;
    double cnst10 = be-ce;
    double C1 = cnst3+cnst3;
    double C3 = cnst4*cnst4;
    double C5 =  ( ae*ae ) - ( std::pow(be , cnst0) ) ;
    double cnst26 = C1*C3;
    out[0] = C1+C3;
    out[1] = C3-C1;
    double cnst27 = 1/C3;
    double C4 = - ( ae* ( 1/be )  ) ;
    out[4] =  (  ( 0.5*ae ) - ( 1.5*be )  ) + ( ae-cnst10 ) ;
    out[7] +=  ( C3*C3 ) -cnst26;
    out[2] = C4*C5;
    out[6] =  (  ( - ( C1* ( 1/ce )  )  ) * ( 1/ ( 2*ce )  )  ) - ( C1*cnst27 ) ;
    double C6 = std::exp( ( - (  (  ( cnst6*cnst6 ) *ce ) * ( 1/ ( ae+ce )  )  )  ) );
    out[3] = C6* (  (  ( std::sqrt(Pi) ) * ( bs[0] )  ) * ( 1/ ( bs[1] )  )  ) ;
    const double C11 =  (  (  (  (  ( cnst26*cnst0 ) *2 ) *ce ) *C4 ) * ( 1.0/2 )  ) +C5;
    out[8] += C11;
    out[5] =  ( - (  (  (  ( 2*ae ) *cnst10 ) *C6 ) *cnst27 )  ) +C11;
}
