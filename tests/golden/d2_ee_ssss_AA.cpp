#include "gto_d2_kit/d2_ee_ssss_AA.hpp"
#include <cmath>
/*

*/
namespace { 
    const double Pi = M_PI;
}
#pragma GCC optimize ("O0")
 
void second_derivative_ee_0000_11(
const double ae , 
const double xA , 
const double yA , 
const double zA , 
const double be , 
const double xB , 
const double yB , 
const double zB , 
const double ce , 
const double xC , 
const double yC , 
const double zC , 
const double de , 
const double xD , 
const double yD , 
const double zD , 
const double* const bs , 
double* const d2eexx , 
double* const d2eexy , 
double* const d2eexz , 
double* const d2eeyx , 
double* const d2eeyy , 
double* const d2eeyz , 
double* const d2eezx , 
double* const d2eezy , 
double* const d2eezz ) 
{
    double cnst0 = ae*ae;
    double C126 = ae+be;
    double C125 = ae*be;
    double C169 = ce+de;
    double C168 = ce*de;
    double C124 = xA-xB;
    double C135 = yA-yB;
    double C138 = zA-zB;
    double cnst9 = xC-xD;
    double cnst12 = yC-yD;
    double cnst15 = zC-zD;
    double C53 = bs[0];
    double cnst16 = bs[2];
    double cnst17 = bs[1];
    double cnst19 = 1/C126;
    double cnst20 = 2*C125;
    double C141 = C126+C169;
    double C140 = C126*C169;
    double cnst21 = 1/C169;
    double cnst35 = 2* ( std::pow(Pi , 2.5) ) ;
    double cnst36 = 1/ ( C126*C126 ) ;
    double cnst37 = cnst20*C135;
    double cnst38 = cnst20*C138;
    double cnst39 = 1/C141;
    double C142 = 2*C140;
    double cnst41 =  ( C124*2 ) *C125;
    double cnst49 = C142*cnst39;
    double cnst55 =  (  (  ( ae*xA ) + ( be*xB )  ) *cnst19 ) - (  (  ( ce*xC ) + ( de*xD )  ) *cnst21 ) ;
    double cnst57 =  (  (  ( ae*yA ) + ( be*yB )  ) *cnst19 ) - (  (  ( ce*yC ) + ( de*yD )  ) *cnst21 ) ;
    double cnst59 =  (  (  ( ae*zA ) + ( be*zB )  ) *cnst19 ) - (  (  ( ce*zC ) + ( de*zD )  ) *cnst21 ) ;
    double cnst61 = 1/ ( C140* ( std::sqrt(C141) )  ) ;
    double cnst62 = cnst49*cnst49;
    double cnst63 =  ( cnst17*C142 ) *cnst39;
    double cnst76 = cnst62*cnst16;
    double C45 = std::exp( ( - (  (  ( C124*C124 ) *C125 ) *cnst19 )  ) );
    double C47 = std::exp( ( - (  (  ( C135*C135 ) *C125 ) *cnst19 )  ) );
    double C46 = std::exp( ( - (  (  ( C138*C138 ) *C125 ) *cnst19 )  ) );
    double C50 = std::exp( ( - (  (  ( cnst9*cnst9 ) *C168 ) *cnst21 )  ) );
    double C49 = std::exp( ( - (  (  ( cnst12*cnst12 ) *C168 ) *cnst21 )  ) );
    double C48 = std::exp( ( - (  (  ( cnst15*cnst15 ) *C168 ) *cnst21 )  ) );
    double cnst83 = cnst76*cnst55;
    double C52 = - (  ( cnst41*C45 ) *cnst19 ) ;
    double C63 = - (  ( cnst37*C47 ) *cnst19 ) ;
    double C72 = - (  ( cnst38*C46 ) *cnst19 ) ;
    double C54 =  ( - (  (  (  ( cnst17*cnst55 ) *ae ) *C142 ) *cnst39 )  ) *cnst19;
    double C64 =  ( - (  (  (  ( cnst17*cnst57 ) *ae ) *C142 ) *cnst39 )  ) *cnst19;
    double C73 =  ( - (  (  (  ( cnst17*cnst59 ) *ae ) *C142 ) *cnst39 )  ) *cnst19;
    double cnst133 = C45* (  (  (  (  (  ( cnst55*cnst55 ) *cnst16 ) *cnst62 ) -cnst63 ) *cnst0 ) *cnst36 ) ;
    double C57 = C52*C54;
    double cnst136 = C47* (  (  (  (  (  ( cnst57*cnst57 ) *cnst16 ) *cnst62 ) -cnst63 ) *cnst0 ) *cnst36 ) ;
    double C91 = C63*C64;
    double cnst138 = C46* (  (  (  (  (  ( cnst59*cnst59 ) *cnst16 ) *cnst62 ) -cnst63 ) *cnst0 ) *cnst36 ) ;
    double C121 = C72*C73;
    double cnst144 =  ( C72*C64 ) + ( C46* (  (  (  ( cnst76*cnst57 ) *cnst59 ) *cnst0 ) *cnst36 )  ) ;
    double C186 =  ( C72*C53 ) + ( C46*C73 ) ;
    double C51 = - (  (  (  ( C45- (  (  ( cnst41*C124 ) *C45 ) *cnst19 )  ) *2 ) *C125 ) *cnst19 ) ;
    double C88 = - (  (  (  ( C47- (  (  ( cnst37*C135 ) *C47 ) *cnst19 )  ) *2 ) *C125 ) *cnst19 ) ;
    double C118 = - (  (  (  ( C46- (  (  ( cnst38*C138 ) *C46 ) *cnst19 )  ) *2 ) *C125 ) *cnst19 ) ;
    double cnst154 =  (  (  ( C63*C53 ) + ( C47*C64 )  ) *C52 ) + (  (  ( C63*C54 ) + ( C47* (  (  ( cnst83*cnst57 ) *cnst0 ) *cnst36 )  )  ) *C45 ) ;
    double cnst155 =  ( C186*C52 ) + (  (  ( C72*C54 ) + ( C46* (  (  ( cnst83*cnst59 ) *cnst0 ) *cnst36 )  )  ) *C45 ) ;
    double cnst186 =  (  (  (  ( cnst35* (  ( C186*C63 ) + ( cnst144*C47 )  )  ) *C45 ) *C48 ) *C49 ) *C50;
    const double res0 =  (  (  (  (  ( cnst35*cnst154 ) *C46 ) *C48 ) *C49 ) *C50 ) *cnst61;
    d2eexy[0] += res0;
    d2eeyx[0] += res0;
    const double res1 =  (  (  (  (  ( cnst35*cnst155 ) *C47 ) *C48 ) *C49 ) *C50 ) *cnst61;
    d2eexz[0] += res1;
    d2eezx[0] += res1;
    const double res2 = cnst186*cnst61;
    d2eeyz[0] += res2;
    d2eezy[0] += res2;
    double cnst190 =  (  (  ( cnst35* (  (  (  ( C51*C53 ) +C57 ) +C57 ) +cnst133 )  ) *C46 ) *C47 ) *C48;
    double cnst191 =  (  (  ( cnst35* (  (  (  ( C88*C53 ) +C91 ) +C91 ) +cnst136 )  ) *C45 ) *C46 ) *C48;
    double cnst192 =  (  (  ( cnst35* (  (  (  ( C118*C53 ) +C121 ) +C121 ) +cnst138 )  ) *C47 ) *C45 ) *C48;
    d2eexx[0] +=  (  ( cnst190*C49 ) *C50 ) *cnst61;
    d2eeyy[0] +=  (  ( cnst191*C49 ) *C50 ) *cnst61;
    d2eezz[0] +=  (  ( cnst192*C49 ) *C50 ) *cnst61;
}
