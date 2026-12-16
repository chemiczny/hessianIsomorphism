#include "gto_d2_kit/d2_ne_ss_AA.hpp"
#include <cmath>
/*

*/
namespace {
    const double Pi = M_PI;
}
//
    // Automatically generated, do not edit
void vne_second_derivative_00_11(
double ae , 
double be , 
double xA , 
double yA , 
double zA , 
double xB , 
double yB , 
double zB , 
double xC , 
double yC , 
double zC , 
const double* bs , 
double* const d2nexx , 
double* const d2nexy , 
double* const d2nexz , 
double* const d2neyx , 
double* const d2neyy , 
double* const d2neyz , 
double* const d2nezx , 
double* const d2nezy , 
double* const d2nezz , 
std::size_t matrix_size , 
std::size_t Ai , 
std::size_t Bi ) 
{
    double C64 = ae+be;
    double C66 = ae*be;
    double C67 = xA-xB;
    double C70 = std::pow(ae , 2);
    double cnst0 = 2*Pi;
    double C76 = zA-zB;
    double C73 = yA-yB;
    double C69 = bs[2];
    double C68 = bs[0];
    double C65 = bs[1];
    double C80 = 2*C64;
    double cnst1 = 1/C64;
    double C79 = 2*C66;
    double cnst5 = 1/ ( std::pow(C64 , 2) ) ;
    double C89 = C65*C80;
    double C88 = std::pow(C80 , 2);
    double C94 =  (  (  ( ae*xA ) + ( be*xB )  ) *cnst1 ) -xC;
    double C98 =  (  (  ( ae*zA ) + ( be*zB )  ) *cnst1 ) -zC;
    double C96 =  (  (  ( ae*yA ) + ( be*yB )  ) *cnst1 ) -yC;
    double C59 = std::exp( ( - (  (  ( std::pow(C67 , 2) ) *C66 ) *cnst1 )  ) );
    double C106 =  ( ae*C94 ) *C65;
    double C60 = std::exp( ( - (  (  ( std::pow(C76 , 2) ) *C66 ) *cnst1 )  ) );
    double C109 =  ( ae*C98 ) *C65;
    double C61 = std::exp( ( - (  (  ( std::pow(C73 , 2) ) *C66 ) *cnst1 )  ) );
    double C107 =  ( ae*C96 ) *C65;
    double C114 = 2*C109;
    double C113 = 2*C107;
    double C95 = 2* (  ( C66*C67 ) *C59 ) ;
    double cnst26 =  ( C59*C88 ) *C69;
    double C99 = 2* (  ( C66*C76 ) *C60 ) ;
    double C97 = 2* (  ( C66*C73 ) *C61 ) ;
    double C127 =  ( C59* ( 2*C106 )  ) + (  ( C68*C95 ) *cnst1 ) ;
    double C124 =  ( 2* ( C106*C95 )  ) *cnst1;
    double C129 =  ( 2* ( C109*C99 )  ) *cnst1;
    double C128 =  ( 2* ( C107*C97 )  ) *cnst1;
    double cnst80 =  (  ( C113*C99 ) *cnst1 ) + (  (  (  (  (  ( C60*C88 ) *C69 ) *C96 ) *C98 ) *C70 ) *cnst5 ) ;
    double cnst83 =  (  (  ( C113*C95 ) *cnst1 ) + (  (  (  ( cnst26*C96 ) *C94 ) *C70 ) *cnst5 )  ) *C61;
    double cnst84 =  (  (  ( C114*C95 ) *cnst1 ) + (  (  (  ( cnst26*C98 ) *C94 ) *C70 ) *cnst5 )  ) *C60;
    double cnst92 =  (  (  (  ( C60*C114 ) + (  ( C68*C99 ) *cnst1 )  ) *C97 ) *cnst1 ) + ( cnst80*C61 ) ;
    double cnst94 =  ( C124- (  (  ( C68* ( C59- (  ( C67*C95 ) *cnst1 )  )  ) *C79 ) *cnst1 )  ) +C124;
    double cnst97 =  ( C129- (  (  ( C68* ( C60- (  ( C76*C99 ) *cnst1 )  )  ) *C79 ) *cnst1 )  ) +C129;
    double cnst99 =  ( C128- (  (  ( C68* ( C61- (  ( C73*C97 ) *cnst1 )  )  ) *C79 ) *cnst1 )  ) +C128;
    double cnst100 = cnst94+ (  (  ( C59* (  (  (  ( std::pow(C94 , 2) ) *C69 ) *C88 ) -C89 )  ) *C70 ) *cnst5 ) ;
    double cnst103 = cnst97+ (  (  ( C60* (  (  (  ( std::pow(C98 , 2) ) *C69 ) *C88 ) -C89 )  ) *C70 ) *cnst5 ) ;
    double cnst105 = cnst99+ (  (  ( C61* (  (  (  ( std::pow(C96 , 2) ) *C69 ) *C88 ) -C89 )  ) *C70 ) *cnst5 ) ;
    const double d2nexy000000 =  (  ( cnst0* (  (  ( C127*C97 ) *cnst1 ) +cnst83 )  ) *C60 ) *cnst1;
    d2neyx[ (Ai + 0)*matrix_size + Bi +0] += d2nexy000000;
    d2nexy[ (Ai + 0)*matrix_size + Bi +0] += d2nexy000000;
    const double d2nexz000000 =  (  ( cnst0* (  (  ( C127*C99 ) *cnst1 ) +cnst84 )  ) *C61 ) *cnst1;
    d2nezx[ (Ai + 0)*matrix_size + Bi +0] += d2nexz000000;
    d2nexz[ (Ai + 0)*matrix_size + Bi +0] += d2nexz000000;
    const double d2nezy000000 =  (  ( cnst0*cnst92 ) *C59 ) *cnst1;
    d2neyz[ (Ai + 0)*matrix_size + Bi +0] += d2nezy000000;
    d2nezy[ (Ai + 0)*matrix_size + Bi +0] += d2nezy000000;
    d2nexx[ (Ai + 0)*matrix_size + Bi +0] +=  (  (  ( cnst0*cnst100 ) *C60 ) *C61 ) *cnst1;
    d2nezz[ (Ai + 0)*matrix_size + Bi +0] +=  (  (  ( cnst0*cnst103 ) *C61 ) *C59 ) *cnst1;
    d2neyy[ (Ai + 0)*matrix_size + Bi +0] +=  (  (  ( cnst0*cnst105 ) *C59 ) *C60 ) *cnst1;
}
