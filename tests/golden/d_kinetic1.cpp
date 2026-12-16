/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */

#include "gto_d1_kit/gto_d1.hpp"
#include <cmath>

namespace {
    static const double Pi = M_PI;
}

void kinetic_gradient_01(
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
    double cnst0 = -1;
    double C124 = ae+be;
    double C129 = be*xAB;
    double C123 = ae*xAB;
    double C127 = be*yAB;
    double C187 = ae*yAB;
    double C130 = be*zAB;
    double C216 = ae*zAB;
    double C126 = std::pow(ae , 2);
    double cnst2 = 1/2.0;
    double cnst3 = 1/C124;
    double cnst4 =  ( 6.*ae ) *2;
    double cnst5 = 1/ ( std::pow(C124 , 2) ) ;
    double C148 = 1/ ( 2.*C124 ) ;
    double C149 = std::sqrt( ( Pi*cnst3 ) );
    double C218 = C149*be;
    double C217 = C149*ae;
    double cnst6 = std::pow(C149 , 2);
    double C160 = C217*xAB;
    double C192 = C217*yAB;
    double C221 = C217*zAB;
    double C120 = C160*cnst3;
    double C186 = C192*cnst3;
    double C229 =  ( 2.*C217 ) *C148;
    double C234 =  ( - ( 2*C218 )  ) *C148;
    double cnst13 = C149*C120;
    double cnst14 = C149*C186;
    double cnst15 =  ( C221*cnst3 ) *C149;
    double C122 = ae* ( - (  ( C218*xAB ) *cnst3 )  ) ;
    double C131 = ae* ( - (  ( C218*yAB ) *cnst3 )  ) ;
    double C132 = ae* ( - (  ( C218*zAB ) *cnst3 )  ) ;
    double C178 =  ( ae- ( 2* ( C126* (  ( std::pow( ( C129*cnst3 )  , 2) ) +C148 )  )  )  ) *C149;
    double C176 =  ( ae- ( 2* ( C126* (  ( std::pow( ( C127*cnst3 )  , 2) ) +C148 )  )  )  ) *C149;
    double C177 =  ( ae- ( 2* ( C126* (  ( std::pow( ( C130*cnst3 )  , 2) ) +C148 )  )  )  ) *C149;
    double C260 = 2*C122;
    double C143 = 2*C131;
    double C144 = 2*C132;
    double cnst28 =  ( C178*C186 ) *C144;
    double cnst29 =  ( C120*C176 ) *C144;
    double cnst30 =  ( C260*C186 ) *C177;
    double C182 =  (  ( C178*C123 ) *cnst3 ) + (  ( ae* ( 2* ( be*C160 )  )  ) *cnst5 ) ;
    double C211 =  (  ( C176*C187 ) *cnst3 ) + (  ( ae* ( 2* ( be*C192 )  )  ) *cnst5 ) ;
    double C240 =  (  ( C177*C216 ) *cnst3 ) + (  ( ae* ( 2* ( be*C221 )  )  ) *cnst5 ) ;
    double C161 =  (  ( 2* ( C122*C123 )  ) *cnst3 ) +C229;
    double C207 =  (  ( 2* ( C131*C187 )  ) *cnst3 ) +C229;
    double C236 =  (  ( 2* ( C132*C216 )  ) *cnst3 ) +C229;
    double C168 = ae* ( C234- (  ( 2* ( C122*C129 )  ) *cnst3 )  ) ;
    double C210 = ae* ( C234- (  ( 2* ( C131*C127 )  ) *cnst3 )  ) ;
    double C270 = ae* ( C234- (  ( 2* ( C132*C130 )  ) *cnst3 )  ) ;
    double C284 =  (  ( - ( 4* ( be*C143 )  )  ) *C148 ) - (  ( 2* ( C210*C127 )  ) *cnst3 ) ;
    double C288 = ae* (  (  ( - ( 4* ( be*C260 )  )  ) *C148 ) - (  ( 2* ( C168*C129 )  ) *cnst3 )  ) ;
    double C287 = ae*C284;
    double C289 = ae* (  (  ( - ( 4* ( be*C144 )  )  ) *C148 ) - (  ( 2* ( C270*C130 )  ) *cnst3 )  ) ;
    double cnst61 = 2*C288;
    double cnst65 = 2*C289;
    double C291 = -cnst61;
    double cnst69 =  (  ( C182*C143 ) *C149 ) + (  (  (  (  ( cnst13*cnst0 ) *2 ) *ae ) *C284 ) *cnst2 ) ;
    double C290 = -cnst65;
    double gy000001 =  ( cnst28+ (  (  (  ( cnst15*cnst0 ) *2 ) *C287 ) *cnst2 )  ) + (  ( C149*C143 ) *C240 ) ;
    gy[(Ai + 0) * matrix_size + Bi + 0] += cc* ( cnst69+cnst30 ) ;
    gy[(Ai + 0) * matrix_size + Bi + 2] += cc*gy000001;
    double cnst91 =  (  (  (  ( cnst61*C123 ) *cnst3 ) + (  ( cnst4*C168 ) *C148 )  ) *cnst6 ) *cnst2;
    double cnst92 =  (  (  (  (  ( 2*C287 ) *C187 ) *cnst3 ) + (  ( cnst4*C210 ) *C148 )  ) *cnst6 ) *cnst2;
    gz[(Ai + 0) * matrix_size + Bi + 0] += cc* (  (  (  ( C182*C149 ) *C144 ) +cnst29 ) + (  ( cnst13*C290 ) *cnst2 )  ) ;
    gz[(Ai + 0) * matrix_size + Bi + 1] += cc* (  ( cnst28+ (  ( C149*C211 ) *C144 )  ) + (  ( cnst14*C290 ) *cnst2 )  ) ;
    double cnst93 =  ( cnst6* (  (  ( cnst65*C216 ) *cnst3 ) + (  ( cnst4*C270 ) *C148 )  )  ) *cnst2;
    gx[(Ai + 0) * matrix_size + Bi + 1] += cc* (  (  (  ( cnst14*C291 ) *cnst2 ) + (  ( C260*C211 ) *C149 )  ) +cnst30 ) ;
    gx[(Ai + 0) * matrix_size + Bi + 2] += cc* (  (  (  ( cnst15*C291 ) *cnst2 ) +cnst29 ) + (  ( C260*C149 ) *C240 )  ) ;
    gz[(Ai + 0) * matrix_size + Bi + 2] += cc* (  (  (  ( C178*C149 ) *C236 ) + (  ( C149*C176 ) *C236 )  ) -cnst93 ) ;
    gx[(Ai + 0) * matrix_size + Bi + 0] += cc* (  (  (  ( C161*C176 ) *C149 ) -cnst91 ) + (  ( C161*C149 ) *C177 )  ) ;
    gy[(Ai + 0) * matrix_size + Bi + 1] += cc* (  (  (  ( C178*C207 ) *C149 ) -cnst92 ) + (  ( C149*C207 ) *C177 )  ) ;
}
