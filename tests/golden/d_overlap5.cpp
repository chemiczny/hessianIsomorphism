/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */

#include "gto_d1_kit/gto_d1.hpp"
#include <cmath>

namespace {
    static const double Pi = M_PI;
}

void overlap_gradient_11(
double ae , 
double be , 
double cc , 
double xAB , 
double yAB , 
double zAB , 
double* const gx , 
double* const gy , 
double* const gz , 
std::size_t matrix_size , 
std::size_t Ai , 
std::size_t Bi ) 
{
    double C805 = ae+be;
    double C859 = ae*zAB;
    double C857 = be*zAB;
    double C858 = ae*yAB;
    double C856 = be*yAB;
    double C854 = ae*xAB;
    double C852 = be*xAB;
    double cnst0 = 1/C805;
    double cnst1 = 1/ ( std::pow(C805 , 2) ) ;
    double cnst2 = 1/ ( 2.*C805 ) ;
    double C798 = std::sqrt( ( Pi*cnst0 ) );
    double C863 = C798*C857;
    double C862 = C798*C856;
    double C861 = C798*cnst2;
    double cnst4 = C854*C798;
    double C817 = cnst4*cnst0;
    double C811 =  ( C798*C858 ) *cnst0;
    double C814 =  ( C798*C859 ) *cnst0;
    double C804 = - ( C863*cnst0 ) ;
    double C803 = - ( C862*cnst0 ) ;
    double C799 = - (  ( C798*C852 ) *cnst0 ) ;
    double C893 =  ( 2.* ( ae*C798 )  ) *cnst2;
    double C832 = ae*C804;
    double C831 = C861- (  ( C859*C863 ) *cnst1 ) ;
    double C821 = ae*C803;
    double C820 = C861- (  ( C858*C862 ) *cnst1 ) ;
    double C806 = ae*C799;
    double C802 = C861- (  ( cnst4*C852 ) *cnst1 ) ;
    double C900 =  ( - ( 2* ( be*C798 )  )  ) *cnst2;
    double C871 = 2*C832;
    double C870 = 2*C821;
    double cnst26 = 2*C806;
    gz[(Ai + 1) * matrix_size + Bi + 1] += cc* (  ( C798*C820 ) *C871 ) ;
    gz[(Ai + 0) * matrix_size + Bi + 0] += cc* (  ( C802*C798 ) *C871 ) ;
    double C907 = C900- (  ( 2* ( C832*C857 )  ) *cnst0 ) ;
    double C902 =  (  ( 2* ( C832*C859 )  ) *cnst0 ) +C893;
    double C906 = C900- (  ( 2* ( C821*C856 )  ) *cnst0 ) ;
    double C901 =  (  ( 2* ( C821*C858 )  ) *cnst0 ) +C893;
    gy[(Ai + 0) * matrix_size + Bi + 0] += cc* (  ( C802*C870 ) *C798 ) ;
    const double res0 = cc* (  ( C817*C870 ) *C804 ) ;
    gy[(Ai + 2) * matrix_size + Bi + 0] += res0;
    gz[(Ai + 1) * matrix_size + Bi + 0] += res0;
    gx[(Ai + 1) * matrix_size + Bi + 2] += res0;
    gy[(Ai + 0) * matrix_size + Bi + 2] += res0;
    gx[(Ai + 2) * matrix_size + Bi + 1] += res0;
    gz[(Ai + 0) * matrix_size + Bi + 1] += res0;
    gy[(Ai + 2) * matrix_size + Bi + 2] += cc* (  ( C798*C870 ) *C831 ) ;
    double C903 =  (  ( 2* ( C806*C854 )  ) *cnst0 ) +C893;
    double C905 = C900- (  ( 2* ( C806*C852 )  ) *cnst0 ) ;
    gx[(Ai + 1) * matrix_size + Bi + 1] += cc* (  ( cnst26*C820 ) *C798 ) ;
    gx[(Ai + 2) * matrix_size + Bi + 2] += cc* (  ( cnst26*C798 ) *C831 ) ;
    gz[(Ai + 2) * matrix_size + Bi + 0] += cc* (  ( C817*C798 ) *C907 ) ;
    gz[(Ai + 2) * matrix_size + Bi + 1] += cc* (  ( C798*C811 ) *C907 ) ;
    gz[(Ai + 0) * matrix_size + Bi + 2] += cc* (  ( C799*C798 ) *C902 ) ;
    gz[(Ai + 1) * matrix_size + Bi + 2] += cc* (  ( C798*C803 ) *C902 ) ;
    gy[(Ai + 1) * matrix_size + Bi + 0] += cc* (  ( C817*C906 ) *C798 ) ;
    gy[(Ai + 1) * matrix_size + Bi + 2] += cc* (  ( C798*C906 ) *C814 ) ;
    gy[(Ai + 0) * matrix_size + Bi + 1] += cc* (  ( C799*C901 ) *C798 ) ;
    gy[(Ai + 2) * matrix_size + Bi + 1] += cc* (  ( C798*C901 ) *C804 ) ;
    gx[(Ai + 1) * matrix_size + Bi + 0] += cc* (  ( C903*C803 ) *C798 ) ;
    gx[(Ai + 2) * matrix_size + Bi + 0] += cc* (  ( C903*C798 ) *C804 ) ;
    gx[(Ai + 0) * matrix_size + Bi + 1] += cc* (  ( C905*C811 ) *C798 ) ;
    gx[(Ai + 0) * matrix_size + Bi + 2] += cc* (  ( C905*C798 ) *C814 ) ;
    double gx100100 =  (  (  ( C905*C854 ) *cnst0 ) + (  ( 4.*C806 ) *cnst2 )  ) * ( std::pow(C798 , 2) ) ;
    gz[(Ai + 2) * matrix_size + Bi + 2] += cc* (  ( C798*C798 ) * (  (  ( C907*C859 ) *cnst0 ) + (  ( 4.*C832 ) *cnst2 )  )  ) ;
    gx[(Ai + 0) * matrix_size + Bi + 0] += cc*gx100100;
    gy[(Ai + 1) * matrix_size + Bi + 1] += cc* (  ( C798* (  (  ( C906*C858 ) *cnst0 ) + (  ( 4.*C821 ) *cnst2 )  )  ) *C798 ) ;
}
