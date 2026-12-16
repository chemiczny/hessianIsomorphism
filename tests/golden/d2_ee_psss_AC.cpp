#include "gto_d2_kit/d2_ee_psss_AC.hpp"
#include <cmath>
/*

*/
namespace { 
    const double Pi = M_PI;
}
#pragma GCC optimize ("O0")
 
void second_derivative_ee_1000_13(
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
    double C401 = ae+be;
    double C527 = ae*be;
    double C434 = ce+de;
    double C529 = ce*de;
    double C400 = xA-xB;
    double C418 = yA-yB;
    double C423 = zA-zB;
    double cnst9 = xC-xD;
    double cnst12 = yC-yD;
    double cnst15 = zC-zD;
    double C432 = bs[2];
    double C59 = bs[0];
    double cnst16 = bs[1];
    double cnst17 = bs[3];
    double C528 = 2*C401;
    double cnst20 = 1/C401;
    double C428 = C401+C434;
    double C436 = C401*C434;
    double cnst21 = 1/C434;
    double cnst34 = 2* ( std::pow(Pi , 2.5) ) ;
    double cnst35 =  ( 2*ce ) *de;
    double cnst36 =  ( 2*ae ) *be;
    double C533 = std::pow(C528 ,  ( -1 ) );
    double cnst37 = 1/C528;
    double cnst40 = 1/C428;
    double C429 = 2*C436;
    double cnst41 = 1/C436;
    double cnst49 = cnst36*C418;
    double cnst50 = cnst36*C423;
    double cnst51 = 1/ ( C428*C434 ) ;
    double C431 = C429*cnst40;
    double cnst56 =  (  ( C400*2 ) *ae ) *be;
    double C433 =  (  (  ( ae*xA ) + ( be*xB )  ) *cnst20 ) - (  (  ( ce*xC ) + ( de*xD )  ) *cnst21 ) ;
    double C439 =  (  (  ( ae*yA ) + ( be*yB )  ) *cnst20 ) - (  (  ( ce*yC ) + ( de*yD )  ) *cnst21 ) ;
    double C442 =  (  (  ( ae*zA ) + ( be*zB )  ) *cnst20 ) - (  (  ( ce*zC ) + ( de*zD )  ) *cnst21 ) ;
    double cnst62 = 1/ ( C436* ( std::sqrt(C428) )  ) ;
    double C435 = std::pow(C431 , 2);
    double cnst64 =  ( cnst16*C429 ) *cnst40;
    double cnst65 =  (  ( ae*cnst16 ) *C429 ) * ( 1/ ( C428*C401 )  ) ;
    double cnst66 =  (  ( ce*cnst16 ) *C429 ) *cnst51;
    double cnst68 = std::pow(C433 , 2);
    double cnst69 = cnst16*C433;
    double cnst71 = cnst16*C439;
    double cnst72 = std::pow(C439 , 2);
    double cnst74 = cnst16*C442;
    double cnst75 = std::pow(C442 , 2);
    double cnst77 = C435*C432;
    double cnst79 = std::pow( ( -C431 )  , 3);
    double C542 = std::exp( ( - (  (  ( std::pow(C400 , 2) ) *C527 ) *cnst20 )  ) );
    double C543 = std::exp( ( - (  (  ( std::pow(C418 , 2) ) *C527 ) *cnst20 )  ) );
    double C544 = std::exp( ( - (  (  ( std::pow(C423 , 2) ) *C527 ) *cnst20 )  ) );
    double C51 = std::exp( ( - (  (  ( std::pow(cnst9 , 2) ) *C529 ) *cnst21 )  ) );
    double C55 = std::exp( ( - (  (  ( std::pow(cnst12 , 2) ) *C529 ) *cnst21 )  ) );
    double C54 = std::exp( ( - (  (  ( std::pow(cnst15 , 2) ) *C529 ) *cnst21 )  ) );
    double cnst95 = cnst77*C433;
    double cnst96 = cnst77*C439;
    double cnst98 =  ( ae*C435 ) *C432;
    double C50 = C533*C542;
    double C187 = C533*C543;
    double C298 = C533*C544;
    double cnst129 = cnst95*C439;
    double cnst130 = cnst95*C442;
    double cnst131 = cnst95*C433;
    double cnst132 = cnst96*C442;
    double cnst133 = cnst96*C439;
    double cnst134 =  ( cnst77*C442 ) *C442;
    double cnst137 =  ( C433*cnst79 ) *cnst17;
    double cnst138 =  ( C439*cnst79 ) *cnst17;
    double cnst149 = cnst77+ (  ( cnst68*cnst17 ) *cnst79 ) ;
    double C63 =  (  ( cnst69*ce ) *C429 ) *cnst51;
    double C60 = - (  ( cnst69*C429 ) *cnst40 ) ;
    double C78 =  (  ( cnst71*ce ) *C429 ) *cnst51;
    double C189 = - (  ( cnst71*C429 ) *cnst40 ) ;
    double cnst154 = cnst77+ (  ( cnst72*cnst17 ) *cnst79 ) ;
    double C93 =  (  ( cnst74*ce ) *C429 ) *cnst51;
    double C299 = - (  ( cnst74*C429 ) *cnst40 ) ;
    double cnst158 = cnst77+ (  ( cnst75*cnst17 ) *cnst79 ) ;
    double cnst160 =  ( cnst95*ae ) *ce;
    double cnst161 = cnst129*ae;
    double cnst163 = cnst130*ae;
    double cnst167 = cnst132*ae;
    double cnst173 =  ( cnst98*C439 ) *ce;
    double cnst174 =  ( cnst98*C442 ) *ce;
    double cnst175 = cnst137*C439;
    double cnst177 = cnst137*C433;
    double C188 = - (  ( cnst56*C542 ) *cnst20 ) ;
    double C107 = - (  ( cnst49*C543 ) *cnst20 ) ;
    double C146 = - (  ( cnst50*C544 ) *cnst20 ) ;
    double C58 = - (  (  ( cnst35*cnst9 ) *C51 ) *cnst21 ) ;
    double C77 = - (  (  ( cnst35*cnst12 ) *C55 ) *cnst21 ) ;
    double C92 = - (  (  ( cnst35*cnst15 ) *C54 ) *cnst21 ) ;
    double cnst202 = cnst160*cnst41;
    double C190 = cnst161*cnst20;
    double C300 = cnst163*cnst20;
    double C337 = cnst167*cnst20;
    double cnst215 = cnst173*cnst41;
    double cnst217 = cnst174*cnst41;
    double C57 = C188*cnst37;
    double C49 = - (  (  ( C542*C400 ) *be ) *cnst20 ) ;
    double C228 = C107*cnst37;
    double C186 = - (  (  ( C543*C418 ) *be ) *cnst20 ) ;
    double C372 = C146*cnst37;
    double C297 = - (  (  ( C544*C423 ) *be ) *cnst20 ) ;
    double C61 =  ( - (  (  ( cnst69*ae ) *C429 ) *cnst40 )  ) *cnst20;
    double C108 =  ( - (  (  ( cnst71*ae ) *C429 ) *cnst40 )  ) *cnst20;
    double C147 =  ( - (  (  ( cnst74*ae ) *C429 ) *cnst40 )  ) *cnst20;
    double C191 = - (  ( cnst129*ce ) *cnst21 ) ;
    double C301 = - (  ( cnst130*ce ) *cnst21 ) ;
    double C64 = cnst66- (  ( cnst131*ce ) *cnst21 ) ;
    double C313 = - (  ( cnst132*ce ) *cnst21 ) ;
    double C203 = cnst66- (  ( cnst133*ce ) *cnst21 ) ;
    double C325 = cnst66- (  ( cnst134*ce ) *cnst21 ) ;
    double C616 =  ( C188*C189 ) + ( C542*C190 ) ;
    double C606 =  ( C107*C60 ) + ( C543*C190 ) ;
    double C622 =  ( C188*C299 ) + ( C542*C300 ) ;
    double C611 =  ( C146*C60 ) + ( C544*C300 ) ;
    double C623 =  ( C107*C299 ) + ( C543*C337 ) ;
    double C621 =  ( C146*C189 ) + ( C544*C337 ) ;
    double C56 = - (  (  ( C542- (  (  ( cnst56*C400 ) *C542 ) *cnst20 )  ) *be ) *cnst20 ) ;
    double C227 = - (  (  ( C543- (  (  ( cnst49*C418 ) *C543 ) *cnst20 )  ) *be ) *cnst20 ) ;
    double C371 = - (  (  ( C544- (  (  ( cnst50*C423 ) *C544 ) *cnst20 )  ) *be ) *cnst20 ) ;
    double C614 =  ( C188*C59 ) + ( C542*C61 ) ;
    double C604 =  ( C107*C59 ) + ( C543*C108 ) ;
    double C609 =  ( C146*C59 ) + ( C544*C147 ) ;
    double C110 =  ( - (  ( cnst161*ce ) *cnst21 )  ) *cnst20;
    double C149 =  ( - (  ( cnst163*ce ) *cnst21 )  ) *cnst20;
    double C161 =  ( - (  ( cnst167*ce ) *cnst21 )  ) *cnst20;
    double C65 =  ( - (  (  (  (  (  ( cnst68*C432 ) *C435 ) -cnst64 ) *ae ) *ce ) *cnst21 )  ) *cnst20;
    double C122 =  ( - (  (  (  (  (  ( cnst72*C432 ) *C435 ) -cnst64 ) *ae ) *ce ) *cnst21 )  ) *cnst20;
    double C173 =  ( - (  (  (  (  (  ( cnst75*C432 ) *C435 ) -cnst64 ) *ae ) *ce ) *cnst21 )  ) *cnst20;
    double C66 =  (  (  ( - ( cnst160*cnst21 )  ) *cnst20 ) -cnst202 ) - (  (  (  ( C433*cnst149 ) *ae ) *ce ) *cnst41 ) ;
    double C241 =  (  (  ( - ( cnst173*cnst21 )  ) *cnst20 ) -cnst215 ) - (  (  (  ( C439*cnst154 ) *ae ) *ce ) *cnst41 ) ;
    double C396 =  (  (  ( - ( cnst174*cnst21 )  ) *cnst20 ) -cnst217 ) - (  (  (  ( C442*cnst158 ) *ae ) *ce ) *cnst41 ) ;
    double C338 =  ( - (  (  (  ( cnst175*C442 ) *ae ) *ce ) *cnst21 )  ) *cnst20;
    double C626 =  (  ( C56*C59 ) + ( C49*C61 )  ) + (  ( C57*C60 ) + ( C50* (  (  ( cnst131*ae ) *cnst20 ) -cnst65 )  )  ) ;
    double C645 =  (  ( C227*C59 ) + ( C186*C108 )  ) + (  ( C228*C189 ) + ( C187* (  (  ( cnst133*ae ) *cnst20 ) -cnst65 )  )  ) ;
    double C646 =  (  ( C371*C59 ) + ( C297*C147 )  ) + (  ( C372*C299 ) + ( C298* (  (  ( cnst134*ae ) *cnst20 ) -cnst65 )  )  ) ;
    double C230 =  (  ( - (  (  (  ( cnst175*C439 ) *ae ) *ce ) *cnst21 )  ) *cnst20 ) -cnst202;
    double C374 =  (  ( - (  (  (  (  ( cnst137*C442 ) *C442 ) *ae ) *ce ) *cnst21 )  ) *cnst20 ) -cnst202;
    double C111 =  (  ( - (  (  (  ( cnst177*C439 ) *ae ) *ce ) *cnst21 )  ) *cnst20 ) -cnst215;
    double C150 =  (  ( - (  (  (  ( cnst177*C442 ) *ae ) *ce ) *cnst21 )  ) *cnst20 ) -cnst217;
    double C385 =  (  ( - (  (  (  (  ( cnst138*C442 ) *C442 ) *ae ) *ce ) *cnst21 )  ) *cnst20 ) -cnst215;
    double C275 =  (  ( - (  (  (  (  ( cnst138*C439 ) *C442 ) *ae ) *ce ) *cnst21 )  ) *cnst20 ) -cnst217;
    double cnst420 =  ( C188*C191 ) + ( C542* (  ( - (  (  (  ( C439*cnst149 ) *ae ) *ce ) *cnst21 )  ) *cnst20 )  ) ;
    double cnst421 =  ( C188*C301 ) + ( C542* (  ( - (  (  (  ( C442*cnst149 ) *ae ) *ce ) *cnst21 )  ) *cnst20 )  ) ;
    double cnst423 =  ( C107*C191 ) + ( C543* (  ( - (  (  (  ( C433*cnst154 ) *ae ) *ce ) *cnst21 )  ) *cnst20 )  ) ;
    double cnst424 =  ( C107*C313 ) + ( C543* (  ( - (  (  (  ( C442*cnst154 ) *ae ) *ce ) *cnst21 )  ) *cnst20 )  ) ;
    double cnst426 =  ( C146*C301 ) + ( C544* (  ( - (  (  (  ( C433*cnst158 ) *ae ) *ce ) *cnst21 )  ) *cnst20 )  ) ;
    double cnst427 =  ( C146*C313 ) + ( C544* (  ( - (  (  (  ( C439*cnst158 ) *ae ) *ce ) *cnst21 )  ) *cnst20 )  ) ;
    double C654 =  ( C614*C77 ) + (  (  ( C188*C78 ) + ( C542*C110 )  ) *C55 ) ;
    double C647 =  ( C604*C58 ) + (  (  ( C107*C63 ) + ( C543*C110 )  ) *C51 ) ;
    double C655 =  ( C614*C92 ) + (  (  ( C188*C93 ) + ( C542*C149 )  ) *C54 ) ;
    double C650 =  ( C609*C58 ) + (  (  ( C146*C63 ) + ( C544*C149 )  ) *C51 ) ;
    double C649 =  ( C604*C92 ) + (  (  ( C107*C93 ) + ( C543*C161 )  ) *C54 ) ;
    double C651 =  ( C609*C77 ) + (  (  ( C146*C78 ) + ( C544*C161 )  ) *C55 ) ;
    double cnst428 =  ( C107*C301 ) + ( C543*C338 ) ;
    double cnst429 =  ( C146*C191 ) + ( C544*C338 ) ;
    double cnst430 =  ( C188*C313 ) + ( C542*C338 ) ;
    double C653 =  ( C614*C58 ) + (  (  ( C188*C63 ) + ( C542*C65 )  ) *C51 ) ;
    double C648 =  ( C604*C77 ) + (  (  ( C107*C78 ) + ( C543*C122 )  ) *C55 ) ;
    double C652 =  ( C609*C92 ) + (  (  ( C146*C93 ) + ( C544*C173 )  ) *C54 ) ;
    double cnst489 =  (  (  (  ( C227*C78 ) + ( C186*C122 )  ) + ( C228*C203 )  ) + ( C187*C241 )  ) *C55;
    double cnst494 =  (  (  (  ( C371*C93 ) + ( C297*C173 )  ) + ( C372*C325 )  ) + ( C298*C396 )  ) *C54;
    double cnst510 =  (  (  (  ( C227*C63 ) + ( C186*C110 )  ) + ( C228*C191 )  ) + ( C187*C230 )  ) *C51;
    double cnst512 =  (  (  (  ( C371*C63 ) + ( C297*C149 )  ) + ( C372*C301 )  ) + ( C298*C374 )  ) *C51;
    double cnst518 =  (  (  (  ( C371*C78 ) + ( C297*C161 )  ) + ( C372*C313 )  ) + ( C298*C385 )  ) *C55;
    double cnst519 =  (  (  (  ( C227*C93 ) + ( C186*C161 )  ) + ( C228*C313 )  ) + ( C187*C275 )  ) *C54;
    double cnst522 =  ( C626*C58 ) + (  (  (  (  ( C56*C63 ) + ( C49*C65 )  ) + ( C57*C64 )  ) + ( C50*C66 )  ) *C51 ) ;
    double cnst543 =  ( C626*C77 ) + (  (  (  (  ( C56*C78 ) + ( C49*C110 )  ) + ( C57*C191 )  ) + ( C50*C111 )  ) *C55 ) ;
    double cnst545 =  ( C626*C92 ) + (  (  (  (  ( C56*C93 ) + ( C49*C149 )  ) + ( C57*C301 )  ) + ( C50*C150 )  ) *C54 ) ;
    double cnst580 =  (  ( C653*C543 ) *C297 ) + (  (  (  ( C622*C58 ) + ( cnst421*C51 )  ) *C543 ) *C298 ) ;
    double cnst582 =  (  ( C648*C544 ) *C49 ) + (  (  (  ( C606*C77 ) + ( cnst423*C55 )  ) *C544 ) *C50 ) ;
    double cnst586 =  (  ( C652*C542 ) *C186 ) + (  (  (  ( C621*C92 ) + ( cnst427*C54 )  ) *C542 ) *C187 ) ;
    double cnst587 =  (  ( C649*C544 ) *C49 ) + (  (  (  ( C606*C92 ) + ( cnst428*C54 )  ) *C544 ) *C50 ) ;
    double cnst590 =  (  ( C650*C542 ) *C186 ) + (  (  (  ( C621*C58 ) + ( cnst429*C51 )  ) *C542 ) *C187 ) ;
    double cnst592 =  (  ( C654*C543 ) *C297 ) + (  (  (  ( C622*C77 ) + ( cnst430*C55 )  ) *C543 ) *C298 ) ;
    double cnst593 =  ( C654*C186 ) + (  (  ( C616*C77 ) + (  (  ( C188*C203 ) + ( C542*C230 )  ) *C55 )  ) *C187 ) ;
    double cnst595 =  (  (  ( C622*C92 ) + (  (  ( C188*C325 ) + ( C542*C374 )  ) *C54 )  ) *C543 ) *C298;
    double cnst598 =  (  (  ( C606*C58 ) + (  (  ( C107*C64 ) + ( C543*C111 )  ) *C51 )  ) *C544 ) *C50;
    double cnst600 =  ( C650*C49 ) + (  (  ( C611*C58 ) + (  (  ( C146*C64 ) + ( C544*C150 )  ) *C51 )  ) *C50 ) ;
    double cnst601 =  ( C649*C297 ) + (  (  ( C623*C92 ) + (  (  ( C107*C325 ) + ( C543*C385 )  ) *C54 )  ) *C298 ) ;
    double cnst604 =  (  (  ( C621*C77 ) + (  (  ( C146*C203 ) + ( C544*C275 )  ) *C55 )  ) *C542 ) *C187;
    double cnst606 =  ( cnst34* (  ( C653*C186 ) + (  (  ( C616*C58 ) + ( cnst420*C51 )  ) *C187 )  )  ) *C544;
    double cnst610 =  ( cnst34* (  ( C648*C297 ) + (  (  ( C623*C77 ) + ( cnst424*C55 )  ) *C298 )  )  ) *C542;
    double cnst612 =  ( cnst34* (  ( C652*C49 ) + (  (  ( C611*C92 ) + ( cnst426*C54 )  ) *C50 )  )  ) *C543;
    double cnst615 =  ( cnst34* (  ( C647*C297 ) + (  (  ( C623*C58 ) + ( cnst428*C51 )  ) *C298 )  )  ) *C542;
    double cnst616 =  ( cnst34* (  ( C651*C49 ) + (  (  ( C611*C77 ) + ( cnst429*C55 )  ) *C50 )  )  ) *C543;
    double cnst618 =  ( cnst34* (  ( C655*C186 ) + (  (  ( C616*C92 ) + ( cnst430*C54 )  ) *C187 )  )  ) *C544;
    d2eexx[0] +=  (  (  (  (  ( cnst34*cnst522 ) *C543 ) *C544 ) *C54 ) *C55 ) *cnst62;
    d2eexx[1] +=  (  ( cnst606*C54 ) *C55 ) *cnst62;
    d2eexx[2] +=  (  (  ( cnst34*cnst580 ) *C54 ) *C55 ) *cnst62;
    d2eeyy[1] +=  (  (  (  (  ( cnst34* (  ( C645*C77 ) +cnst489 )  ) *C544 ) *C542 ) *C51 ) *C54 ) *cnst62;
    d2eeyy[0] +=  (  (  ( cnst34*cnst582 ) *C51 ) *C54 ) *cnst62;
    d2eeyy[2] +=  (  ( cnst610*C51 ) *C54 ) *cnst62;
    d2eezz[2] +=  (  (  (  (  ( cnst34* (  ( C646*C92 ) +cnst494 )  ) *C542 ) *C543 ) *C55 ) *C51 ) *cnst62;
    d2eezz[0] +=  (  ( cnst612*C55 ) *C51 ) *cnst62;
    d2eezz[1] +=  (  (  ( cnst34*cnst586 ) *C55 ) *C51 ) *cnst62;
    d2eeyz[0] +=  (  (  ( cnst34*cnst587 ) *C55 ) *C51 ) *cnst62;
    d2eeyx[2] +=  (  ( cnst615*C54 ) *C55 ) *cnst62;
    d2eezy[0] +=  (  ( cnst616*C51 ) *C54 ) *cnst62;
    d2eezx[1] +=  (  (  ( cnst34*cnst590 ) *C54 ) *C55 ) *cnst62;
    d2eexz[1] +=  (  ( cnst618*C55 ) *C51 ) *cnst62;
    d2eexy[2] +=  (  (  ( cnst34*cnst592 ) *C51 ) *C54 ) *cnst62;
    d2eeyx[1] +=  (  (  (  (  ( cnst34* (  ( C645*C58 ) +cnst510 )  ) *C544 ) *C542 ) *C54 ) *C55 ) *cnst62;
    d2eezx[2] +=  (  (  (  (  ( cnst34* (  ( C646*C58 ) +cnst512 )  ) *C542 ) *C543 ) *C54 ) *C55 ) *cnst62;
    d2eexy[0] +=  (  (  (  (  ( cnst34*cnst543 ) *C543 ) *C544 ) *C51 ) *C54 ) *cnst62;
    d2eexz[0] +=  (  (  (  (  ( cnst34*cnst545 ) *C543 ) *C544 ) *C55 ) *C51 ) *cnst62;
    d2eezy[2] +=  (  (  (  (  ( cnst34* (  ( C646*C77 ) +cnst518 )  ) *C542 ) *C543 ) *C51 ) *C54 ) *cnst62;
    d2eeyz[1] +=  (  (  (  (  ( cnst34* (  ( C645*C92 ) +cnst519 )  ) *C544 ) *C542 ) *C55 ) *C51 ) *cnst62;
    d2eexy[1] +=  (  (  (  ( cnst34*cnst593 ) *C544 ) *C51 ) *C54 ) *cnst62;
    d2eexz[2] +=  (  (  ( cnst34* (  (  ( C655*C543 ) *C297 ) +cnst595 )  ) *C55 ) *C51 ) *cnst62;
    d2eeyx[0] +=  (  (  ( cnst34* (  (  ( C647*C544 ) *C49 ) +cnst598 )  ) *C54 ) *C55 ) *cnst62;
    d2eezx[0] +=  (  (  (  ( cnst34*cnst600 ) *C543 ) *C54 ) *C55 ) *cnst62;
    d2eeyz[2] +=  (  (  (  ( cnst34*cnst601 ) *C542 ) *C55 ) *C51 ) *cnst62;
    d2eezy[1] +=  (  (  ( cnst34* (  (  ( C651*C542 ) *C186 ) +cnst604 )  ) *C51 ) *C54 ) *cnst62;
}
