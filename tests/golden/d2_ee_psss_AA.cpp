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
    double C411 = ae+be;
    double C409 = ae*be;
    double C545 = ce+de;
    double C544 = ce*de;
    double C410 = xA-xB;
    double C426 = yA-yB;
    double C429 = zA-zB;
    double C460 = bs[2];
    double C60 = bs[0];
    double cnst16 = bs[1];
    double cnst17 = bs[3];
    double cnst18 = std::pow(ae , 2);
    double C541 = 2*C411;
    double cnst21 = 1/C411;
    double cnst22 = 2*C409;
    double C456 = C411+C545;
    double C455 = C411*C545;
    double cnst23 = 1/C545;
    double cnst35 = 2* ( std::pow(Pi , 2.5) ) ;
    double C547 = std::pow(C541 ,  ( -1 ) );
    double cnst36 = 1/C541;
    double cnst37 = 1/ ( std::pow(C411 , 2) ) ;
    double cnst38 = cnst22*C426;
    double cnst39 = cnst22*C429;
    double cnst41 = 1/C456;
    double C457 = 2*C455;
    double C459 = C457*cnst41;
    double C461 =  (  (  ( ae*xA ) + ( be*xB )  ) *cnst21 ) - (  (  ( ce*xC ) + ( de*xD )  ) *cnst23 ) ;
    double C465 =  (  (  ( ae*yA ) + ( be*yB )  ) *cnst21 ) - (  (  ( ce*yC ) + ( de*yD )  ) *cnst23 ) ;
    double C468 =  (  (  ( ae*zA ) + ( be*zB )  ) *cnst21 ) - (  (  ( ce*zC ) + ( de*zD )  ) *cnst23 ) ;
    double cnst53 = 1/ ( C455* ( std::sqrt(C456) )  ) ;
    double C462 = std::pow(C459 , 2);
    double cnst55 =  ( cnst16*C457 ) *cnst41;
    double cnst56 =  (  ( ae*cnst16 ) *C457 ) * ( 1/ ( C456*C411 )  ) ;
    double cnst57 = std::pow(C461 , 2);
    double cnst58 = cnst16*C461;
    double cnst60 = cnst16*C465;
    double cnst61 = std::pow(C465 , 2);
    double cnst63 = cnst16*C468;
    double cnst64 = std::pow(C468 , 2);
    double cnst67 = C460*C462;
    double cnst69 = std::pow( ( -C459 )  , 3);
    double C556 = std::exp( ( - (  (  ( std::pow(C410 , 2) ) *C409 ) *cnst21 )  ) );
    double C558 = std::exp( ( - (  (  ( std::pow(C426 , 2) ) *C409 ) *cnst21 )  ) );
    double C557 = std::exp( ( - (  (  ( std::pow(C429 , 2) ) *C409 ) *cnst21 )  ) );
    double C55 = std::exp( ( - (  (  ( std::pow( ( xC-xD )  , 2) ) *C544 ) *cnst23 )  ) );
    double C54 = std::exp( ( - (  (  ( std::pow( ( yC-yD )  , 2) ) *C544 ) *cnst23 )  ) );
    double C53 = std::exp( ( - (  (  ( std::pow( ( zC-zD )  , 2) ) *C544 ) *cnst23 )  ) );
    double cnst82 =  (  ( 2*ae ) *C462 ) *C460;
    double cnst83 = cnst67*C461;
    double cnst84 = cnst67*C465;
    double cnst86 =  ( ae*C462 ) *C460;
    double C413 =  ( C409*C410 ) *C556;
    double C50 = C547*C556;
    double C188 = C547*C558;
    double C304 = C547*C557;
    double cnst111 = cnst83*C465;
    double cnst112 = cnst83*C468;
    double cnst114 = cnst84*C468;
    double cnst120 =  ( C461*cnst69 ) *cnst17;
    double cnst121 =  ( C465*cnst69 ) *cnst17;
    double cnst135 = cnst67+ (  ( cnst57*cnst17 ) *cnst69 ) ;
    double C61 = - (  ( cnst58*C457 ) *cnst41 ) ;
    double C191 = - (  ( cnst60*C457 ) *cnst41 ) ;
    double cnst139 = cnst67+ (  ( cnst61*cnst17 ) *cnst69 ) ;
    double C305 = - (  ( cnst63*C457 ) *cnst41 ) ;
    double cnst142 = cnst67+ (  ( cnst64*cnst17 ) *cnst69 ) ;
    double cnst155 =  ( cnst86*C465 ) *ae;
    double cnst156 =  ( cnst86*C468 ) *ae;
    double cnst157 =  ( cnst86*C461 ) *ae;
    double cnst158 = cnst120*C465;
    double cnst160 = cnst120*C461;
    double C78 = - (  ( cnst38*C558 ) *cnst21 ) ;
    double cnst168 = C558- (  (  ( cnst38*C426 ) *C558 ) *cnst21 ) ;
    double C93 = - (  ( cnst39*C557 ) *cnst21 ) ;
    double cnst171 = C557- (  (  ( cnst39*C429 ) *C557 ) *cnst21 ) ;
    double C108 =  ( cnst111*cnst18 ) *cnst37;
    double C192 =  ( cnst111*ae ) *cnst21;
    double C147 =  ( cnst112*cnst18 ) *cnst37;
    double C306 =  ( cnst112*ae ) *cnst21;
    double C159 =  ( cnst114*cnst18 ) *cnst37;
    double C319 =  ( cnst114*ae ) *cnst21;
    double cnst199 = C556- (  (  ( C410*2 ) *C413 ) *cnst21 ) ;
    double C190 = - (  ( 2*C413 ) *cnst21 ) ;
    double C49 = - (  (  ( C556*C410 ) *be ) *cnst21 ) ;
    double C207 = C78*cnst36;
    double C187 = - (  (  ( C558*C426 ) *be ) *cnst21 ) ;
    double C332 = C93*cnst36;
    double C303 = - (  (  ( C557*C429 ) *be ) *cnst21 ) ;
    double C64 =  (  (  (  ( cnst57*C460 ) *C462 ) -cnst55 ) *cnst18 ) *cnst37;
    double C62 =  ( - (  (  ( cnst58*ae ) *C457 ) *cnst41 )  ) *cnst21;
    double C79 =  ( - (  (  ( cnst60*ae ) *C457 ) *cnst41 )  ) *cnst21;
    double C121 =  (  (  (  ( cnst61*C460 ) *C462 ) -cnst55 ) *cnst18 ) *cnst37;
    double C94 =  ( - (  (  ( cnst63*ae ) *C457 ) *cnst41 )  ) *cnst21;
    double C172 =  (  (  (  ( cnst64*C460 ) *C462 ) -cnst55 ) *cnst18 ) *cnst37;
    double C125 = C78*C192;
    double C176 = C93*C306;
    double C63 =  (  (  ( cnst83*C461 ) *ae ) *cnst21 ) -cnst56;
    double C358 = C78*C319;
    double C293 = C93*C319;
    double C208 =  (  (  ( cnst84*C465 ) *ae ) *cnst21 ) -cnst56;
    double C333 =  (  (  (  ( cnst67*C468 ) *C468 ) *ae ) *cnst21 ) -cnst56;
    double C59 = C190*cnst36;
    double C196 = C190*C192;
    double C309 = C190*C306;
    double C195 = C190*C62;
    double C124 = C78*C79;
    double C175 = C93*C94;
    double C621 =  ( C93*C61 ) + ( C557*C306 ) ;
    double C631 =  ( C93*C191 ) + ( C557*C319 ) ;
    double C248 = C207*C208;
    double C406 = C332*C333;
    double C345 =  (  ( cnst158*C468 ) *cnst18 ) *cnst37;
    double C68 = C59*C63;
    double C206 = - (  ( cnst168*be ) *cnst21 ) ;
    double C331 = - (  ( cnst171*be ) *cnst21 ) ;
    double C617 =  ( C78*C62 ) + ( C558*C108 ) ;
    double C620 =  ( C93*C62 ) + ( C557*C147 ) ;
    double C616 =  ( C78*C60 ) + ( C558*C79 ) ;
    double C625 =  ( C93*C79 ) + ( C557*C159 ) ;
    double C619 =  ( C93*C60 ) + ( C557*C94 ) ;
    double C57 = - (  ( cnst199*be ) *cnst21 ) ;
    double C120 = - (  (  ( cnst168*2 ) *C409 ) *cnst21 ) ;
    double C247 = C206*C79;
    double C171 = - (  (  ( cnst171*2 ) *C409 ) *cnst21 ) ;
    double C405 = C331*C94;
    double cnst284 = C50* (  (  (  ( cnst82*C461 ) *ae ) + (  ( C461*cnst135 ) *cnst18 )  ) *cnst37 ) ;
    double cnst292 = C188* (  (  (  ( cnst82*C465 ) *ae ) + (  ( C465*cnst139 ) *cnst18 )  ) *cnst37 ) ;
    double cnst296 = C304* (  (  (  ( cnst82*C468 ) *ae ) + (  ( C468*cnst142 ) *cnst18 )  ) *cnst37 ) ;
    double cnst297 =  ( C93*C192 ) + ( C557*C345 ) ;
    double C67 = C57*C62;
    double C189 = - (  (  ( cnst199*2 ) *C409 ) *cnst21 ) ;
    double cnst311 =  (  ( - ( 4* (  ( C409*C426 ) *C558 )  )  ) *cnst21 ) - (  (  (  ( C426*cnst168 ) *2 ) *C409 ) *cnst21 ) ;
    double cnst316 =  (  ( - ( 4* (  ( C409*C429 ) *C557 )  )  ) *cnst21 ) - (  (  (  ( C429*cnst171 ) *2 ) *C409 ) *cnst21 ) ;
    double cnst324 =  ( C78*C63 ) + ( C558* (  ( cnst155+ (  ( cnst160*C465 ) *cnst18 )  ) *cnst37 )  ) ;
    double cnst325 =  ( C93*C63 ) + ( C557* (  ( cnst156+ (  ( cnst160*C468 ) *cnst18 )  ) *cnst37 )  ) ;
    double cnst326 =  ( C93*C208 ) + ( C557* (  ( cnst156+ (  (  ( cnst121*C465 ) *C468 ) *cnst18 )  ) *cnst37 )  ) ;
    double cnst327 =  (  ( - ( 4*C413 )  ) *cnst21 ) - (  (  (  ( C410*cnst199 ) *2 ) *C409 ) *cnst21 ) ;
    double C645 =  (  ( C331*C60 ) + ( C303*C94 )  ) + (  ( C332*C305 ) + ( C304*C333 )  ) ;
    double cnst349 =  (  (  ( C78*C305 ) + ( C558*C319 )  ) *C190 ) + (  (  ( C78*C306 ) + ( C558*C345 )  ) *C556 ) ;
    double cnst354 =  (  ( C616*C57 ) + ( C617*C49 )  ) + (  (  ( C78*C61 ) + ( C558*C192 )  ) *C59 ) ;
    double cnst361 =  (  (  ( C206*C60 ) + ( C187*C79 )  ) + (  ( C207*C191 ) + ( C188*C208 )  )  ) *C190;
    double cnst362 =  (  (  ( C206*C62 ) + ( C187*C108 )  ) + ( C207*C192 )  ) + ( C188* (  ( cnst157+ (  ( cnst158*C465 ) *cnst18 )  ) *cnst37 )  ) ;
    double cnst368 =  (  (  ( C331*C62 ) + ( C303*C147 )  ) + ( C332*C306 )  ) + ( C304* (  ( cnst157+ (  (  ( cnst120*C468 ) *C468 ) *cnst18 )  ) *cnst37 )  ) ;
    double cnst369 =  (  (  ( C331*C79 ) + ( C303*C159 )  ) + ( C332*C319 )  ) + ( C304* (  ( cnst155+ (  (  ( cnst121*C468 ) *C468 ) *cnst18 )  ) *cnst37 )  ) ;
    double C646 =  (  (  ( C120*C60 ) +C124 ) +C124 ) + ( C558*C121 ) ;
    double cnst380 =  (  (  ( C120*C61 ) +C125 ) +C125 ) + ( C558* (  (  ( C461*cnst139 ) *cnst18 ) *cnst37 )  ) ;
    double cnst381 =  (  (  ( C120*C305 ) +C358 ) +C358 ) + ( C558* (  (  ( C468*cnst139 ) *cnst18 ) *cnst37 )  ) ;
    double C647 =  (  (  ( C171*C60 ) +C175 ) +C175 ) + ( C557*C172 ) ;
    double cnst383 =  (  (  ( C171*C61 ) +C176 ) +C176 ) + ( C557* (  (  ( C461*cnst142 ) *cnst18 ) *cnst37 )  ) ;
    double cnst384 =  (  (  ( C171*C191 ) +C293 ) +C293 ) + ( C557* (  (  ( C465*cnst142 ) *cnst18 ) *cnst37 )  ) ;
    double cnst387 =  (  (  ( C619*C78 ) + ( C625*C558 )  ) *C49 ) + (  (  ( C621*C78 ) + ( cnst297*C558 )  ) *C50 ) ;
    double cnst388 =  (  (  ( C619*C190 ) + ( C620*C556 )  ) *C187 ) + (  (  ( C631*C190 ) + ( cnst297*C556 )  ) *C188 ) ;
    double cnst390 = cnst35* (  (  (  ( C619*C206 ) + ( C625*C187 )  ) + ( C631*C207 )  ) + ( cnst326*C188 )  ) ;
    double cnst392 = cnst35* (  (  (  ( C619*C57 ) + ( C620*C49 )  ) + ( C621*C59 )  ) + ( cnst325*C50 )  ) ;
    double C648 =  (  (  ( C189*C60 ) +C195 ) +C195 ) + ( C556*C64 ) ;
    double cnst393 =  (  (  ( C189*C191 ) +C196 ) +C196 ) + ( C556* (  (  ( C465*cnst135 ) *cnst18 ) *cnst37 )  ) ;
    double cnst394 =  (  (  ( C189*C305 ) +C309 ) +C309 ) + ( C556* (  (  ( C468*cnst135 ) *cnst18 ) *cnst37 )  ) ;
    double cnst432 =  ( cnst35* (  (  (  ( C616*C190 ) + ( C617*C556 )  ) *C303 ) + ( cnst349*C304 )  )  ) *C53;
    double cnst461 =  (  (  (  ( - (  ( cnst311*be ) *cnst21 )  ) *C60 ) +C247 ) +C247 ) + ( C187*C121 ) ;
    double cnst466 =  (  (  (  ( - (  ( cnst316*be ) *cnst21 )  ) *C60 ) +C405 ) +C405 ) + ( C303*C172 ) ;
    const double res0 =  (  (  (  ( cnst35*cnst387 ) *C53 ) *C54 ) *C55 ) *cnst53;
    d2eeyz[0] += res0;
    d2eezy[0] += res0;
    const double res1 =  (  (  (  ( cnst35*cnst388 ) *C53 ) *C54 ) *C55 ) *cnst53;
    d2eexz[1] += res1;
    d2eezx[1] += res1;
    const double res2 =  (  ( cnst432*C54 ) *C55 ) *cnst53;
    d2eexy[2] += res2;
    d2eeyx[2] += res2;
    const double res3 =  (  (  (  ( cnst390*C556 ) *C53 ) *C54 ) *C55 ) *cnst53;
    d2eeyz[1] += res3;
    d2eezy[1] += res3;
    double cnst485 =  (  (  (  (  ( - (  ( cnst327*be ) *cnst21 )  ) *C60 ) +C67 ) +C67 ) + ( C49*C64 )  ) + (  ( C189*cnst36 ) *C61 ) ;
    const double res4 =  (  (  (  (  ( cnst35* ( cnst354+ ( cnst324*C50 )  )  ) *C557 ) *C53 ) *C54 ) *C55 ) *cnst53;
    d2eexy[0] += res4;
    d2eeyx[0] += res4;
    const double res5 =  (  (  (  ( cnst392*C558 ) *C53 ) *C54 ) *C55 ) *cnst53;
    d2eexz[0] += res5;
    d2eezx[0] += res5;
    double cnst489 =  (  ( cnst35* (  (  ( C646*C556 ) *C303 ) + (  ( cnst381*C556 ) *C304 )  )  ) *C53 ) *C54;
    double cnst492 =  (  ( cnst35* (  (  ( C647*C558 ) *C49 ) + (  ( cnst383*C558 ) *C50 )  )  ) *C53 ) *C54;
    double cnst494 =  (  (  (  ( cnst35* (  ( C645*C190 ) + ( cnst368*C556 )  )  ) *C558 ) *C53 ) *C54 ) *C55;
    double cnst495 =  (  (  (  ( cnst35* (  ( C645*C78 ) + ( cnst369*C558 )  )  ) *C556 ) *C53 ) *C54 ) *C55;
    double cnst498 =  (  ( cnst35* (  (  ( C648*C557 ) *C187 ) + (  ( cnst393*C557 ) *C188 )  )  ) *C53 ) *C54;
    double cnst500 =  (  (  (  ( cnst35* (  ( C646*C49 ) + ( cnst380*C50 )  )  ) *C557 ) *C53 ) *C54 ) *C55;
    const double res6 =  (  (  (  (  ( cnst35* ( cnst361+ ( cnst362*C556 )  )  ) *C557 ) *C53 ) *C54 ) *C55 ) *cnst53;
    d2eexy[1] += res6;
    d2eeyx[1] += res6;
    double cnst504 =  (  (  (  ( cnst35* (  ( C647*C187 ) + ( cnst384*C188 )  )  ) *C556 ) *C53 ) *C54 ) *C55;
    const double res7 = cnst494*cnst53;
    d2eexz[2] += res7;
    d2eezx[2] += res7;
    const double res8 = cnst495*cnst53;
    d2eeyz[2] += res8;
    d2eezy[2] += res8;
    double cnst508 =  (  (  (  ( cnst35* (  ( C648*C303 ) + ( cnst394*C304 )  )  ) *C558 ) *C53 ) *C54 ) *C55;
    d2eeyy[0] += cnst500*cnst53;
    d2eeyy[2] +=  ( cnst489*C55 ) *cnst53;
    d2eezz[0] +=  ( cnst492*C55 ) *cnst53;
    d2eezz[1] += cnst504*cnst53;
    d2eexx[1] +=  ( cnst498*C55 ) *cnst53;
    d2eexx[2] += cnst508*cnst53;
    double cnst512 = cnst35* (  (  (  ( cnst461+ (  ( C120*cnst36 ) *C191 )  ) +C248 ) +C248 ) +cnst292 ) ;
    double cnst513 = cnst35* (  (  (  ( cnst466+ (  ( C171*cnst36 ) *C305 )  ) +C406 ) +C406 ) +cnst296 ) ;
    double cnst526 =  (  (  (  ( cnst35* (  (  ( cnst485+C68 ) +C68 ) +cnst284 )  ) *C557 ) *C558 ) *C53 ) *C54;
    d2eeyy[1] +=  (  (  (  (  ( cnst512*C556 ) *C557 ) *C53 ) *C54 ) *C55 ) *cnst53;
    d2eezz[2] +=  (  (  (  (  ( cnst513*C558 ) *C556 ) *C53 ) *C54 ) *C55 ) *cnst53;
    d2eexx[0] +=  ( cnst526*C55 ) *cnst53;
}
