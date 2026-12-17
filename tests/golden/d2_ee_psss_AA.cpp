#include "gto_d2_kit/d2_ee_psss_AA.hpp"
#include <cmath>
/*

*/
namespace { 
    const double Pi = M_PI;
}
#pragma GCC optimize ("O0")
 
void second_derivative_ee_1000_11(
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
    double cnst1 = ae*ae;
    double C411 = ae+be;
    double C409 = ae*be;
    double C545 = ce+de;
    double C544 = ce*de;
    double C410 = xA-xB;
    double C426 = yA-yB;
    double C429 = zA-zB;
    double cnst10 = xC-xD;
    double cnst13 = yC-yD;
    double cnst16 = zC-zD;
    double C460 = bs[2];
    double C60 = bs[0];
    double cnst17 = bs[1];
    double cnst18 = bs[3];
    double C541 = 2*C411;
    double cnst21 = 1/C411;
    double cnst22 = 2*C409;
    double C456 = C411+C545;
    double C455 = C411*C545;
    double cnst23 = 1/C545;
    double cnst35 = 2* ( std::pow(Pi , 2.5) ) ;
    double C547 = std::pow(C541 ,  ( -1 ) );
    double cnst36 = 1/C541;
    double cnst37 = 1/ ( C411*C411 ) ;
    double cnst38 = cnst22*C426;
    double cnst39 = cnst22*C429;
    double cnst41 = 1/C456;
    double C457 = 2*C455;
    double C459 = C457*cnst41;
    double C461 =  (  (  ( ae*xA ) + ( be*xB )  ) *cnst21 ) - (  (  ( ce*xC ) + ( de*xD )  ) *cnst23 ) ;
    double C465 =  (  (  ( ae*yA ) + ( be*yB )  ) *cnst21 ) - (  (  ( ce*yC ) + ( de*yD )  ) *cnst23 ) ;
    double C468 =  (  (  ( ae*zA ) + ( be*zB )  ) *cnst21 ) - (  (  ( ce*zC ) + ( de*zD )  ) *cnst23 ) ;
    double cnst53 = 1/ ( C455* ( std::sqrt(C456) )  ) ;
    double C462 = C459*C459;
    double cnst55 =  ( cnst17*C457 ) *cnst41;
    double cnst56 =  (  ( ae*cnst17 ) *C457 ) * ( 1/ ( C456*C411 )  ) ;
    double cnst57 = C461*C461;
    double cnst58 = cnst17*C461;
    double cnst60 = cnst17*C465;
    double cnst61 = C465*C465;
    double cnst63 = cnst17*C468;
    double cnst64 = C468*C468;
    double cnst67 = C460*C462;
    double cnst69 = std::pow( ( -C459 )  , 3);
    double C556 = std::exp( ( - (  (  ( C410*C410 ) *C409 ) *cnst21 )  ) );
    double C558 = std::exp( ( - (  (  ( C426*C426 ) *C409 ) *cnst21 )  ) );
    double C557 = std::exp( ( - (  (  ( C429*C429 ) *C409 ) *cnst21 )  ) );
    double C55 = std::exp( ( - (  (  ( cnst10*cnst10 ) *C544 ) *cnst23 )  ) );
    double C54 = std::exp( ( - (  (  ( cnst13*cnst13 ) *C544 ) *cnst23 )  ) );
    double C53 = std::exp( ( - (  (  ( cnst16*cnst16 ) *C544 ) *cnst23 )  ) );
    double cnst82 =  (  ( 2*ae ) *C462 ) *C460;
    double cnst83 = cnst67*C461;
    double cnst85 =  ( ae*C462 ) *C460;
    double C413 =  ( C409*C410 ) *C556;
    double C50 = C547*C556;
    double C188 = C547*C558;
    double C304 = C547*C557;
    double cnst94 =  ( cnst57*C460 ) *C462;
    double cnst95 =  ( cnst57*cnst18 ) *cnst69;
    double cnst100 =  ( cnst61*C460 ) *C462;
    double cnst101 =  ( cnst61*cnst18 ) *cnst69;
    double cnst104 =  ( cnst64*C460 ) *C462;
    double cnst109 = cnst83*C465;
    double cnst110 = cnst83*C468;
    double cnst111 =  ( cnst67*C465 ) *C468;
    double C61 = - (  ( cnst58*C457 ) *cnst41 ) ;
    double C191 = - (  ( cnst60*C457 ) *cnst41 ) ;
    double cnst136 = cnst67+cnst101;
    double C305 = - (  ( cnst63*C457 ) *cnst41 ) ;
    double cnst141 = cnst67+ (  ( cnst64*cnst18 ) *cnst69 ) ;
    double cnst152 =  ( cnst85*C468 ) *ae;
    double C78 = - (  ( cnst38*C558 ) *cnst21 ) ;
    double cnst159 = C558- (  (  ( cnst38*C426 ) *C558 ) *cnst21 ) ;
    double C93 = - (  ( cnst39*C557 ) *cnst21 ) ;
    double cnst162 = C557- (  (  ( cnst39*C429 ) *C557 ) *cnst21 ) ;
    double C108 =  ( cnst109*cnst1 ) *cnst37;
    double C192 =  ( cnst109*ae ) *cnst21;
    double C147 =  ( cnst110*cnst1 ) *cnst37;
    double C306 =  ( cnst110*ae ) *cnst21;
    double C159 =  ( cnst111*cnst1 ) *cnst37;
    double C319 =  ( cnst111*ae ) *cnst21;
    double cnst184 = C556- (  (  ( C410*2 ) *C413 ) *cnst21 ) ;
    double C190 = - (  ( 2*C413 ) *cnst21 ) ;
    double C49 = - (  (  ( C556*C410 ) *be ) *cnst21 ) ;
    double C207 = C78*cnst36;
    double C187 = - (  (  ( C558*C426 ) *be ) *cnst21 ) ;
    double C332 = C93*cnst36;
    double C303 = - (  (  ( C557*C429 ) *be ) *cnst21 ) ;
    double C64 =  (  ( cnst94-cnst55 ) *cnst1 ) *cnst37;
    double C63 =  (  ( cnst94*ae ) *cnst21 ) -cnst56;
    double C62 =  ( - (  (  ( cnst58*ae ) *C457 ) *cnst41 )  ) *cnst21;
    double C79 =  ( - (  (  ( cnst60*ae ) *C457 ) *cnst41 )  ) *cnst21;
    double C121 =  (  ( cnst100-cnst55 ) *cnst1 ) *cnst37;
    double C208 =  (  ( cnst100*ae ) *cnst21 ) -cnst56;
    double C94 =  ( - (  (  ( cnst63*ae ) *C457 ) *cnst41 )  ) *cnst21;
    double C172 =  (  ( cnst104-cnst55 ) *cnst1 ) *cnst37;
    double C333 =  (  ( cnst104*ae ) *cnst21 ) -cnst56;
    double C125 = C78*C192;
    double C176 = C93*C306;
    double C358 = C78*C319;
    double C293 = C93*C319;
    double C59 = C190*cnst36;
    double C196 = C190*C192;
    double C309 = C190*C306;
    double C193 =  (  (  ( cnst85*C465 ) *ae ) + (  ( cnst95*C465 ) *cnst1 )  ) *cnst37;
    double C307 =  ( cnst152+ (  ( cnst95*C468 ) *cnst1 )  ) *cnst37;
    double C195 = C190*C62;
    double C124 = C78*C79;
    double C248 = C207*C208;
    double C232 =  (  ( C461*cnst136 ) *cnst1 ) *cnst37;
    double C356 =  ( cnst152+ (  ( cnst101*C468 ) *cnst1 )  ) *cnst37;
    double C175 = C93*C94;
    double C406 = C332*C333;
    double C379 =  (  ( C461*cnst141 ) *cnst1 ) *cnst37;
    double C390 =  (  ( C465*cnst141 ) *cnst1 ) *cnst37;
    double C621 =  ( C93*C61 ) + ( C557*C306 ) ;
    double C631 =  ( C93*C191 ) + ( C557*C319 ) ;
    double C345 =  (  (  (  (  ( C461*cnst69 ) *cnst18 ) *C465 ) *C468 ) *cnst1 ) *cnst37;
    double C68 = C59*C63;
    double C206 = - (  ( cnst159*be ) *cnst21 ) ;
    double C331 = - (  ( cnst162*be ) *cnst21 ) ;
    double C65 =  (  (  ( cnst82*C461 ) *ae ) + (  ( C461* ( cnst67+cnst95 )  ) *cnst1 )  ) *cnst37;
    double C617 =  ( C78*C62 ) + ( C558*C108 ) ;
    double C620 =  ( C93*C62 ) + ( C557*C147 ) ;
    double C616 =  ( C78*C60 ) + ( C558*C79 ) ;
    double C625 =  ( C93*C79 ) + ( C557*C159 ) ;
    double C619 =  ( C93*C60 ) + ( C557*C94 ) ;
    double C57 = - (  ( cnst184*be ) *cnst21 ) ;
    double C120 = - (  (  ( cnst159*2 ) *C409 ) *cnst21 ) ;
    double C247 = C206*C79;
    double C171 = - (  (  ( cnst162*2 ) *C409 ) *cnst21 ) ;
    double C405 = C331*C94;
    double cnst273 = C188* (  (  (  ( cnst82*C465 ) *ae ) + (  ( C465*cnst136 ) *cnst1 )  ) *cnst37 ) ;
    double cnst278 = C304* (  (  (  ( cnst82*C468 ) *ae ) + (  ( C468*cnst141 ) *cnst1 )  ) *cnst37 ) ;
    double cnst279 =  ( C93*C192 ) + ( C557*C345 ) ;
    double C67 = C57*C62;
    double C189 = - (  (  ( cnst184*2 ) *C409 ) *cnst21 ) ;
    double cnst287 =  (  ( - ( 4* (  ( C409*C426 ) *C558 )  )  ) *cnst21 ) - (  (  (  ( C426*cnst159 ) *2 ) *C409 ) *cnst21 ) ;
    double cnst292 =  (  ( - ( 4* (  ( C409*C429 ) *C557 )  )  ) *cnst21 ) - (  (  (  ( C429*cnst162 ) *2 ) *C409 ) *cnst21 ) ;
    double cnst303 =  (  ( - ( 4*C413 )  ) *cnst21 ) - (  (  (  ( C410*cnst184 ) *2 ) *C409 ) *cnst21 ) ;
    double C645 =  (  ( C331*C60 ) + ( C303*C94 )  ) + (  ( C332*C305 ) + ( C304*C333 )  ) ;
    double cnst325 =  (  (  ( C78*C305 ) + ( C558*C319 )  ) *C190 ) + (  (  ( C78*C306 ) + ( C558*C345 )  ) *C556 ) ;
    double cnst327 =  (  ( C616*C57 ) + ( C617*C49 )  ) + (  (  ( C78*C61 ) + ( C558*C192 )  ) *C59 ) ;
    double cnst334 =  (  (  ( C206*C60 ) + ( C187*C79 )  ) + (  ( C207*C191 ) + ( C188*C208 )  )  ) *C190;
    double cnst344 =  (  (  ( C619*C206 ) + ( C625*C187 )  ) + ( C631*C207 )  ) + (  (  ( C93*C208 ) + ( C557*C356 )  ) *C188 ) ;
    double cnst350 =  (  (  ( C619*C57 ) + ( C620*C49 )  ) + ( C621*C59 )  ) + (  (  ( C93*C63 ) + ( C557*C307 )  ) *C50 ) ;
    double C646 =  (  (  ( C120*C60 ) +C124 ) +C124 ) + ( C558*C121 ) ;
    double cnst355 =  (  (  (  ( C206*C62 ) + ( C187*C108 )  ) + ( C207*C192 )  ) + ( C188*C232 )  ) *C556;
    double C647 =  (  (  ( C171*C60 ) +C175 ) +C175 ) + ( C557*C172 ) ;
    double cnst358 =  (  (  (  ( C331*C62 ) + ( C303*C147 )  ) + ( C332*C306 )  ) + ( C304*C379 )  ) *C556;
    double cnst359 =  (  (  (  ( C331*C79 ) + ( C303*C159 )  ) + ( C332*C319 )  ) + ( C304*C390 )  ) *C558;
    double cnst361 =  (  (  ( C619*C78 ) + ( C625*C558 )  ) *C49 ) + (  (  ( C621*C78 ) + ( cnst279*C558 )  ) *C50 ) ;
    double cnst362 =  (  (  ( C619*C190 ) + ( C620*C556 )  ) *C187 ) + (  (  ( C631*C190 ) + ( cnst279*C556 )  ) *C188 ) ;
    double C648 =  (  (  ( C189*C60 ) +C195 ) +C195 ) + ( C556*C64 ) ;
    double cnst393 =  ( C646*C49 ) + (  (  (  (  ( C120*C61 ) +C125 ) +C125 ) + ( C558*C232 )  ) *C50 ) ;
    double cnst399 =  ( C647*C187 ) + (  (  (  (  ( C171*C191 ) +C293 ) +C293 ) + ( C557*C390 )  ) *C188 ) ;
    double cnst406 =  ( cnst35* (  (  (  ( C616*C190 ) + ( C617*C556 )  ) *C303 ) + ( cnst325*C304 )  )  ) *C53;
    double cnst408 =  (  ( cnst35* ( cnst327+ (  (  ( C78*C63 ) + ( C558*C193 )  ) *C50 )  )  ) *C557 ) *C53;
    double cnst412 =  ( C648*C303 ) + (  (  (  (  ( C189*C305 ) +C309 ) +C309 ) + ( C556*C307 )  ) *C304 ) ;
    double cnst414 =  (  ( C646*C556 ) *C303 ) + (  (  (  (  (  ( C120*C305 ) +C358 ) +C358 ) + ( C558*C356 )  ) *C556 ) *C304 ) ;
    double cnst417 =  (  ( C647*C558 ) *C49 ) + (  (  (  (  (  ( C171*C61 ) +C176 ) +C176 ) + ( C557*C379 )  ) *C558 ) *C50 ) ;
    double cnst429 =  (  ( C648*C557 ) *C187 ) + (  (  (  (  (  ( C189*C191 ) +C196 ) +C196 ) + ( C556*C193 )  ) *C557 ) *C188 ) ;
    double cnst434 =  (  (  (  ( - (  ( cnst287*be ) *cnst21 )  ) *C60 ) +C247 ) +C247 ) + ( C187*C121 ) ;
    double cnst439 =  (  (  (  ( - (  ( cnst292*be ) *cnst21 )  ) *C60 ) +C405 ) +C405 ) + ( C303*C172 ) ;
    const double res0 =  (  (  (  (  ( cnst35*cnst344 ) *C556 ) *C53 ) *C54 ) *C55 ) *cnst53;
    d2eeyz[1] += res0;
    d2eezy[1] += res0;
    const double res1 =  (  (  (  ( cnst35*cnst361 ) *C53 ) *C54 ) *C55 ) *cnst53;
    d2eeyz[0] += res1;
    d2eezy[0] += res1;
    const double res2 =  (  (  (  ( cnst35*cnst362 ) *C53 ) *C54 ) *C55 ) *cnst53;
    d2eexz[1] += res2;
    d2eezx[1] += res2;
    const double res3 =  (  ( cnst406*C54 ) *C55 ) *cnst53;
    d2eexy[2] += res3;
    d2eeyx[2] += res3;
    double cnst458 =  (  (  (  (  ( - (  ( cnst303*be ) *cnst21 )  ) *C60 ) +C67 ) +C67 ) + ( C49*C64 )  ) + (  ( C189*cnst36 ) *C61 ) ;
    const double res4 =  (  ( cnst408*C54 ) *C55 ) *cnst53;
    d2eexy[0] += res4;
    d2eeyx[0] += res4;
    const double res5 =  (  (  (  (  ( cnst35*cnst350 ) *C558 ) *C53 ) *C54 ) *C55 ) *cnst53;
    d2eexz[0] += res5;
    d2eezx[0] += res5;
    const double res6 =  (  (  (  (  ( cnst35* ( cnst334+cnst355 )  ) *C557 ) *C53 ) *C54 ) *C55 ) *cnst53;
    d2eexy[1] += res6;
    d2eeyx[1] += res6;
    const double res7 =  (  (  (  (  ( cnst35* (  ( C645*C190 ) +cnst358 )  ) *C558 ) *C53 ) *C54 ) *C55 ) *cnst53;
    d2eexz[2] += res7;
    d2eezx[2] += res7;
    const double res8 =  (  (  (  (  ( cnst35* (  ( C645*C78 ) +cnst359 )  ) *C556 ) *C53 ) *C54 ) *C55 ) *cnst53;
    d2eeyz[2] += res8;
    d2eezy[2] += res8;
    d2eeyy[0] +=  (  (  (  (  ( cnst35*cnst393 ) *C557 ) *C53 ) *C54 ) *C55 ) *cnst53;
    d2eeyy[2] +=  (  (  (  ( cnst35*cnst414 ) *C53 ) *C54 ) *C55 ) *cnst53;
    d2eezz[0] +=  (  (  (  ( cnst35*cnst417 ) *C53 ) *C54 ) *C55 ) *cnst53;
    d2eezz[1] +=  (  (  (  (  ( cnst35*cnst399 ) *C556 ) *C53 ) *C54 ) *C55 ) *cnst53;
    d2eexx[1] +=  (  (  (  ( cnst35*cnst429 ) *C53 ) *C54 ) *C55 ) *cnst53;
    d2eexx[2] +=  (  (  (  (  ( cnst35*cnst412 ) *C558 ) *C53 ) *C54 ) *C55 ) *cnst53;
    double cnst485 = cnst35* (  (  (  ( cnst434+ (  ( C120*cnst36 ) *C191 )  ) +C248 ) +C248 ) +cnst273 ) ;
    double cnst486 = cnst35* (  (  (  ( cnst439+ (  ( C171*cnst36 ) *C305 )  ) +C406 ) +C406 ) +cnst278 ) ;
    double cnst496 =  (  (  ( cnst35* (  (  ( cnst458+C68 ) +C68 ) + ( C50*C65 )  )  ) *C557 ) *C558 ) *C53;
    d2eeyy[1] +=  (  (  (  (  ( cnst485*C556 ) *C557 ) *C53 ) *C54 ) *C55 ) *cnst53;
    d2eezz[2] +=  (  (  (  (  ( cnst486*C558 ) *C556 ) *C53 ) *C54 ) *C55 ) *cnst53;
    d2eexx[0] +=  (  ( cnst496*C54 ) *C55 ) *cnst53;
}
