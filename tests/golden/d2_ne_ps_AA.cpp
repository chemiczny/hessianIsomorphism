#include "gto_d2_kit/d2_ne_ps_AA.hpp"
#include <cmath>
/*

*/
namespace {
    const double Pi = M_PI;
}
//
    // Automatically generated, do not edit
void vne_second_derivative_10_11(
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
    double C66 = ae+be;
    double C69 = ae*be;
    double C68 = xA-xB;
    double C76 = yA-yB;
    double C79 = zA-zB;
    double C72 = std::pow(ae , 2);
    double cnst1 = 2*Pi;
    double C73 = bs[3];
    double C71 = bs[2];
    double C70 = bs[0];
    double C67 = bs[1];
    double C83 = 2*C66;
    double C84 = std::pow(C66 , 2);
    double cnst2 = 1/C66;
    double C82 = 2*C69;
    double C343 = std::pow(C83 ,  ( -1 ) );
    double C92 = C67*C83;
    double C91 = std::pow(C83 , 2);
    double cnst3 = 1/C84;
    double C103 = std::pow( ( -C83 )  , 3);
    double C102 = C71*C91;
    double cnst4 = 1/ ( 2*C84 ) ;
    double C99 =  (  (  ( ae*xA ) + ( be*xB )  ) *cnst2 ) -xC;
    double C104 =  (  (  ( ae*yA ) + ( be*yB )  ) *cnst2 ) -yC;
    double C106 =  (  (  ( ae*zA ) + ( be*zB )  ) *cnst2 ) -zC;
    double C111 = C99*C92;
    double C110 = std::pow(C99 , 2);
    double C108 = ae*C99;
    double C121 = std::pow(C104 , 2);
    double C113 = ae*C104;
    double C229 = C104*C92;
    double C126 = std::pow(C106 , 2);
    double C116 = ae*C106;
    double C291 = C106*C92;
    double C129 =  ( - ( C92*ae )  ) *cnst2;
    double C59 = std::exp( ( - (  (  ( std::pow(C68 , 2) ) *C69 ) *cnst2 )  ) );
    double C127 = C108*C67;
    double C63 = std::exp( ( - (  (  ( std::pow(C76 , 2) ) *C69 ) *cnst2 )  ) );
    double C133 =  ( C104*C99 ) *C72;
    double C131 = C113*C67;
    double C62 = std::exp( ( - (  (  ( std::pow(C79 , 2) ) *C69 ) *cnst2 )  ) );
    double C144 =  ( C106*C104 ) *C72;
    double C138 =  ( C106*C99 ) *C72;
    double C136 = C116*C67;
    double C61 = C343*C59;
    double C90 =  ( C69*C68 ) *C59;
    double C149 =  ( C108*C71 ) *C83;
    double C227 = C343*C63;
    double C96 =  ( C69*C76 ) *C63;
    double cnst9 = C63*C106;
    double C152 =  ( C113*C71 ) *C83;
    double C290 = C343*C62;
    double C98 =  ( C69*C79 ) *C62;
    double cnst12 = C62*C104;
    double C155 =  ( C116*C71 ) *C83;
    double C100 = 2*C90;
    double C232 = C149*ae;
    double C105 = 2*C96;
    double C390 = C103* ( C73*C133 ) ;
    double C389 = C91* ( C71*C133 ) ;
    double C167 = C152*ae;
    double C107 = 2*C98;
    double C401 = C103* ( C73*C144 ) ;
    double C400 = C91* ( C71*C144 ) ;
    double C393 = C103* ( C73*C138 ) ;
    double C392 = C91* ( C71*C138 ) ;
    double C170 = C155*ae;
    double C435 =  ( C102+ (  ( C110*C73 ) *C103 )  ) *C72;
    double C434 =  (  (  ( C110*C71 ) *C91 ) -C92 ) *C72;
    double C440 =  ( C102+ (  ( C121*C73 ) *C103 )  ) *C72;
    double C439 =  (  (  ( C121*C71 ) *C91 ) -C92 ) *C72;
    double C166 = - ( 2*C152 ) ;
    double C445 =  ( C102+ (  ( C126*C73 ) *C103 )  ) *C72;
    double C444 =  (  (  ( C126*C71 ) *C91 ) -C92 ) *C72;
    double C169 = - ( 2*C155 ) ;
    double C60 = - (  (  ( C59*C68 ) *be ) *cnst2 ) ;
    double C226 = - (  (  ( C63*C76 ) *be ) *cnst2 ) ;
    double C230 = C99*C166;
    double C289 = - (  (  ( C62*C79 ) *be ) *cnst2 ) ;
    double C292 = C99*C169;
    double C293 = C104*C169;
    double C148 = C59- (  ( C68*C100 ) *cnst2 ) ;
    double C257 =  ( C59* ( 2*C127 )  ) + (  ( C70*C100 ) *cnst2 ) ;
    double C251 =  ( 2* ( C127*C100 )  ) *cnst2;
    double C188 = C129- ( C99* ( - ( 2*C149 )  )  ) ;
    double C252 =  ( - ( 2*C232 )  ) *cnst2;
    double C159 = C63- (  ( C76*C105 ) *cnst2 ) ;
    double C178 =  ( C63* ( 2*C131 )  ) + (  ( C70*C105 ) *cnst2 ) ;
    double C185 =  ( 2* ( C131*C105 )  ) *cnst2;
    double C190 =  ( - ( 2*C167 )  ) *cnst2;
    double C194 = C230*C105;
    double C239 = C230*C100;
    double C243 = C129- ( C104*C166 ) ;
    double C161 = C62- (  ( C79*C107 ) *cnst2 ) ;
    double C181 =  ( C62* ( 2*C136 )  ) + (  ( C70*C107 ) *cnst2 ) ;
    double C186 =  ( 2* ( C136*C107 )  ) *cnst2;
    double C192 =  ( - ( 2*C170 )  ) *cnst2;
    double C195 = C292*C107;
    double C297 = C292*C100;
    double C250 = C293*C107;
    double C305 = C293*C105;
    double C302 = C129- ( C106*C169 ) ;
    double C163 = C148*C82;
    double C162 = C148*be;
    double C457 =  (  ( 2* ( C136*C100 )  ) *cnst2 ) + (  ( C59*C392 ) *cnst3 ) ;
    double C456 =  (  ( 2* ( C131*C100 )  ) *cnst2 ) + (  ( C59*C389 ) *cnst3 ) ;
    double C173 = C159*C82;
    double C231 = C159*be;
    double C453 =  (  ( 2* ( C136*C105 )  ) *cnst2 ) + (  ( C63*C400 ) *cnst3 ) ;
    double C175 = C161*C82;
    double C294 = C161*be;
    double C199 =  (  ( C111*C107 ) *cnst2 ) - ( C62*C292 ) ;
    double C262 =  (  ( C229*C107 ) *cnst2 ) - ( C62*C293 ) ;
    double C314 =  (  ( C291*C105 ) *cnst2 ) - ( C63*C293 ) ;
    double C202 =  ( C188*C100 ) *cnst4;
    double cnst135 =  (  ( C230*C107 ) *cnst2 ) + (  ( cnst12*C393 ) *cnst3 ) ;
    double C265 =  ( C243*C105 ) *cnst4;
    double C318 =  ( C302*C107 ) *cnst4;
    double C196 =  ( 2* ( C127*C162 )  ) *cnst2;
    double cnst201 =  (  ( C178*C162 ) *cnst2 ) + (  (  (  ( 2* ( C127*C105 )  ) *cnst2 ) + (  ( C63*C389 ) *cnst3 )  ) *C60 ) ;
    double cnst202 =  (  ( C181*C162 ) *cnst2 ) + (  (  (  ( 2* ( C127*C107 )  ) *cnst2 ) + (  ( C62*C392 ) *cnst3 )  ) *C60 ) ;
    double C264 =  ( 2* ( C131*C231 )  ) *cnst2;
    double cnst209 =  (  ( C181*C231 ) *cnst2 ) + (  (  (  ( 2* ( C131*C107 )  ) *cnst2 ) + (  ( C62*C400 ) *cnst3 )  ) *C226 ) ;
    double cnst211 =  (  ( C63* (  (  ( C99*C390 ) *cnst3 ) -C190 )  ) - (  ( C188*C105 ) *cnst2 )  ) *C61;
    double cnst212 =  (  ( C59* (  (  ( C104*C390 ) *cnst3 ) -C252 )  ) - (  ( C243*C100 ) *cnst2 )  ) *C227;
    double C317 =  ( 2* ( C136*C294 )  ) *cnst2;
    double cnst218 =  (  ( C62* (  (  ( C99*C393 ) *cnst3 ) -C192 )  ) - (  ( C188*C107 ) *cnst2 )  ) *C61;
    double cnst219 =  (  ( C62* (  (  ( C104*C401 ) *cnst3 ) -C192 )  ) - (  ( C243*C107 ) *cnst2 )  ) *C227;
    double cnst222 =  (  (  (  ( C292*C105 ) *cnst2 ) + (  ( cnst9*C390 ) *cnst3 )  ) *C59 ) - (  ( C314*C100 ) *cnst2 ) ;
    double cnst223 =  (  ( C59* (  (  ( C106*C393 ) *cnst3 ) -C252 )  ) - (  ( C302*C100 ) *cnst2 )  ) *C290;
    double cnst224 =  (  ( C63* (  (  ( C106*C401 ) *cnst3 ) -C190 )  ) - (  ( C302*C105 ) *cnst2 )  ) *C290;
    double cnst233 =  (  (  ( C257*C231 ) *cnst2 ) + ( C456*C226 )  ) - (  (  (  (  ( C229*C100 ) *cnst2 ) - ( C59*C230 )  ) *C105 ) *cnst4 ) ;
    double cnst238 =  (  (  ( C257*C294 ) *cnst2 ) + ( C457*C289 )  ) - (  (  (  (  ( C291*C100 ) *cnst2 ) - ( C59*C292 )  ) *C107 ) *cnst4 ) ;
    double C463 =  (  ( C251- (  ( C70*C163 ) *cnst2 )  ) +C251 ) + (  ( C59*C434 ) *cnst3 ) ;
    double cnst244 =  (  (  (  ( C229*C163 ) +C239 ) +C239 ) *cnst2 ) + (  (  ( C59*C104 ) *C435 ) *cnst3 ) ;
    double cnst245 =  (  (  (  ( C291*C163 ) +C297 ) +C297 ) *cnst2 ) + (  (  ( C59*C106 ) *C435 ) *cnst3 ) ;
    double cnst246 =  ( cnst201- (  (  (  (  ( C111*C105 ) *cnst2 ) - ( C63*C230 )  ) *C100 ) *cnst4 )  ) +cnst211;
    double C461 =  (  ( C185- (  ( C70*C173 ) *cnst2 )  ) +C185 ) + (  ( C63*C439 ) *cnst3 ) ;
    double cnst248 =  (  (  (  ( C111*C173 ) +C194 ) +C194 ) *cnst2 ) + (  (  ( C63*C99 ) *C440 ) *cnst3 ) ;
    double C462 =  (  ( C186- (  ( C70*C175 ) *cnst2 )  ) +C186 ) + (  ( C62*C444 ) *cnst3 ) ;
    double cnst253 =  (  (  (  ( C111*C175 ) +C195 ) +C195 ) *cnst2 ) + (  (  ( C62*C99 ) *C445 ) *cnst3 ) ;
    double cnst257 =  (  (  (  ( C178*C294 ) *cnst2 ) + ( C453*C289 )  ) - (  ( C314*C107 ) *cnst4 )  ) +cnst224;
    double cnst258 =  (  (  (  ( C178*C107 ) *cnst2 ) + ( C453*C62 )  ) *C60 ) + (  (  ( cnst135*C63 ) - (  ( C199*C105 ) *cnst2 )  ) *C61 ) ;
    double cnst259 =  (  (  (  ( C257*C107 ) *cnst2 ) + ( C457*C62 )  ) *C226 ) + (  (  ( cnst135*C59 ) - (  ( C262*C100 ) *cnst2 )  ) *C227 ) ;
    double cnst263 =  (  ( C70* (  (  ( - ( 4*C90 )  ) *cnst2 ) - (  ( C68*C163 ) *cnst2 )  )  ) *be ) *cnst2;
    double cnst271 =  (  ( C70* (  (  ( - ( 4*C96 )  ) *cnst2 ) - (  ( C76*C173 ) *cnst2 )  )  ) *be ) *cnst2;
    double cnst272 =  (  (  (  (  ( C291*C173 ) +C305 ) +C305 ) *cnst2 ) + (  ( cnst9*C440 ) *cnst3 )  ) *C59;
    double cnst278 =  (  (  (  (  ( C229*C175 ) +C250 ) +C250 ) *cnst2 ) + (  ( cnst12*C445 ) *cnst3 )  ) *C227;
    double cnst279 =  (  ( C70* (  (  ( - ( 4*C98 )  ) *cnst2 ) - (  ( C79*C175 ) *cnst2 )  )  ) *be ) *cnst2;
    double cnst284 = cnst1* (  (  (  (  ( C257*C105 ) *cnst2 ) + ( C456*C63 )  ) *C289 ) + ( cnst222*C290 )  ) ;
    const double d2nezy100000 =  ( cnst1*cnst258 ) *cnst2;
    d2neyz[ (Ai + 0)*matrix_size + Bi +0] += d2nezy100000;
    d2nezy[ (Ai + 0)*matrix_size + Bi +0] += d2nezy100000;
    const double d2nezx010000 =  ( cnst1*cnst259 ) *cnst2;
    d2nexz[ (Ai + 1)*matrix_size + Bi +0] += d2nezx010000;
    d2nezx[ (Ai + 1)*matrix_size + Bi +0] += d2nezx010000;
    const double d2neyx001000 = cnst284*cnst2;
    d2nexy[ (Ai + 2)*matrix_size + Bi +0] += d2neyx001000;
    d2neyx[ (Ai + 2)*matrix_size + Bi +0] += d2neyx001000;
    const double d2neyx100000 =  (  ( cnst1*cnst246 ) *C62 ) *cnst2;
    d2nexy[ (Ai + 0)*matrix_size + Bi +0] += d2neyx100000;
    d2neyx[ (Ai + 0)*matrix_size + Bi +0] += d2neyx100000;
    const double d2nezx100000 =  (  ( cnst1* (  ( cnst202- (  ( C199*C100 ) *cnst4 )  ) +cnst218 )  ) *C63 ) *cnst2;
    d2nexz[ (Ai + 0)*matrix_size + Bi +0] += d2nezx100000;
    d2nezx[ (Ai + 0)*matrix_size + Bi +0] += d2nezx100000;
    const double d2nexy010000 =  (  ( cnst1* ( cnst233+cnst212 )  ) *C62 ) *cnst2;
    d2neyx[ (Ai + 1)*matrix_size + Bi +0] += d2nexy010000;
    d2nexy[ (Ai + 1)*matrix_size + Bi +0] += d2nexy010000;
    const double d2nezy010000 =  (  ( cnst1* (  ( cnst209- (  ( C262*C105 ) *cnst4 )  ) +cnst219 )  ) *C59 ) *cnst2;
    d2neyz[ (Ai + 1)*matrix_size + Bi +0] += d2nezy010000;
    d2nezy[ (Ai + 1)*matrix_size + Bi +0] += d2nezy010000;
    const double d2nexz001000 =  (  ( cnst1* ( cnst238+cnst223 )  ) *C63 ) *cnst2;
    d2nezx[ (Ai + 2)*matrix_size + Bi +0] += d2nexz001000;
    d2nexz[ (Ai + 2)*matrix_size + Bi +0] += d2nexz001000;
    const double d2neyz001000 =  (  ( cnst1*cnst257 ) *C59 ) *cnst2;
    d2nezy[ (Ai + 2)*matrix_size + Bi +0] += d2neyz001000;
    d2neyz[ (Ai + 2)*matrix_size + Bi +0] += d2neyz001000;
    double cnst321 =  (  (  ( C196-cnst263 ) +C196 ) + (  ( C60*C434 ) *cnst3 )  ) + (  ( C111*C163 ) *cnst4 ) ;
    d2nexx[ (Ai + 1)*matrix_size + Bi +0] +=  ( cnst1* (  (  ( C463*C62 ) *C226 ) + (  ( cnst244*C62 ) *C227 )  )  ) *cnst2;
    d2nexx[ (Ai + 2)*matrix_size + Bi +0] +=  (  ( cnst1* (  ( C463*C289 ) + ( cnst245*C290 )  )  ) *C63 ) *cnst2;
    d2neyy[ (Ai + 0)*matrix_size + Bi +0] +=  (  ( cnst1* (  ( C461*C60 ) + ( cnst248*C61 )  )  ) *C62 ) *cnst2;
    double cnst322 =  (  (  ( C264-cnst271 ) +C264 ) + (  ( C226*C439 ) *cnst3 )  ) + (  ( C229*C173 ) *cnst4 ) ;
    d2neyy[ (Ai + 2)*matrix_size + Bi +0] +=  ( cnst1* (  (  ( C461*C59 ) *C289 ) + ( cnst272*C290 )  )  ) *cnst2;
    d2nezz[ (Ai + 0)*matrix_size + Bi +0] +=  ( cnst1* (  (  ( C462*C63 ) *C60 ) + (  ( cnst253*C63 ) *C61 )  )  ) *cnst2;
    d2nezz[ (Ai + 1)*matrix_size + Bi +0] +=  (  ( cnst1* (  ( C462*C226 ) +cnst278 )  ) *C59 ) *cnst2;
    double cnst323 =  (  (  ( C317-cnst279 ) +C317 ) + (  ( C289*C444 ) *cnst3 )  ) + (  ( C291*C175 ) *cnst4 ) ;
    double cnst330 =  (  ( cnst321-C202 ) -C202 ) + ( C61* (  (  ( 4*C232 ) *cnst2 ) + (  ( C99*C435 ) *cnst3 )  )  ) ;
    double cnst331 =  (  ( cnst322-C265 ) -C265 ) + ( C227* (  (  ( 4*C167 ) *cnst2 ) + (  ( C104*C440 ) *cnst3 )  )  ) ;
    double cnst332 =  (  ( cnst323-C318 ) -C318 ) + ( C290* (  (  ( 4*C170 ) *cnst2 ) + (  ( C106*C445 ) *cnst3 )  )  ) ;
    d2nexx[ (Ai + 0)*matrix_size + Bi +0] +=  (  (  ( cnst1*cnst330 ) *C62 ) *C63 ) *cnst2;
    d2neyy[ (Ai + 1)*matrix_size + Bi +0] +=  (  (  ( cnst1*cnst331 ) *C59 ) *C62 ) *cnst2;
    d2nezz[ (Ai + 2)*matrix_size + Bi +0] +=  (  (  ( cnst1*cnst332 ) *C63 ) *C59 ) *cnst2;
}
