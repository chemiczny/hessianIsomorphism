#include "gto_d2_kit/d2_ee_psss_AC.hpp"
#include <cmath>
/*

*/
namespace { 
    const double Pi = M_PI;
}
//#pragma GCC optimize ("O0")
 
void second_derivative_ee_1000_13(
    const double ae,
    const double xA,
    const double yA,
    const double zA,
    const double be,
    const double xB,
    const double yB,
    const double zB,
    const double ce,
    const double xC,
    const double yC,
    const double zC,
    const double de,
    const double xD,
    const double yD,
    const double zD,
    const double* const bs,
    double* const d2eexx,
    double* const d2eexy,
    double* const d2eexz,
    double* const d2eeyx,
    double* const d2eeyy,
    double* const d2eeyz,
    double* const d2eezx,
    double* const d2eezy,
    double* const d2eezz)
{
    const double p = ae + be;
    const double q = ce + de;
    const double xP = (ae * xA + be * xB) / p;
    const double yP = (ae * yA + be * yB) / p;
    const double zP = (ae * zA + be * zB) / p;
    const double xQ = (ce * xC + de * xD) / q;
    const double yQ = (ce * yC + de * yD) / q;
    const double zQ = (ce * zC + de * zD) / q;
    const double C401 = ae + be;
    const double C400 = xA - xB;
    const double C418 = yA - yB;
    const double C423 = zA - zB;
    const double C428 = p + q;
    const double C427 = p * q;
    const double C434 = ce + de;
    const double C433 = xP - xQ;
    const double C432 = bs[2];
    const double C439 = yP - yQ;
    const double C442 = zP - zQ;
    const double C59 = bs[0];
    const double C529 = ce * de;
    const double C527 = ae * be;
    const double C551 = std::pow(Pi, 2.5);
    const double C528 = 2 * C401;
    const double C526 = std::pow(C400, 2);
    const double C530 = std::pow(C418, 2);
    const double C531 = std::pow(C423, 2);
    const double C556 = std::sqrt(C428);
    const double C429 = 2 * C427;
    const double C436 = C434 * C401;
    const double C51 = std::exp( - ( std::pow(xC - xD, 2) * C529)  / C434);
    const double C54 = std::exp( - ( std::pow(zC - zD, 2) * C529)  / C434);
    const double C55 = std::exp( - ( std::pow(yC - yD, 2) * C529)  / C434);
    const double C533 = std::pow(C528, -1);
    const double C532 = C526 * C527;
    const double C534 = C530 * C527;
    const double C535 = C531 * C527;
    const double C603 = C427 * C556;
    const double C431 = C429 / C428;
    const double C65 = (  - ( ( std::pow(xP - xQ, 2) * bs[2] * std::pow(C429 / C428, 2) - ( bs[1] * C429)  / C428)  * ae * ce)  / ( ce + de) )  / C401;
    const double C61 = (  - ( bs[1] * C433 * ae * C429)  / C428)  / C401;
    const double C63 = ( bs[1] * C433 * ce * C429)  / ( C428 * C434) ;
    const double C78 = ( bs[1] * C439 * ce * C429)  / ( C428 * C434) ;
    const double C93 = ( bs[1] * C442 * ce * C429)  / ( C428 * C434) ;
    const double C108 = (  - ( bs[1] * C439 * ae * C429)  / C428)  / C401;
    const double C147 = (  - ( bs[1] * C442 * ae * C429)  / C428)  / C401;
    const double C60 =  - ( C433 * bs[1] * C429)  / C428;
    const double C189 =  - ( C439 * bs[1] * C429)  / C428;
    const double C299 =  - ( C442 * bs[1] * C429)  / C428;
    const double C58 =  - ( 2 * ce * de * ( xC - xD)  * C51)  / ( ce + de) ;
    const double C92 =  - ( 2 * ce * de * ( zC - zD)  * C54)  / ( ce + de) ;
    const double C77 =  - ( 2 * ce * de * ( yC - yD)  * C55)  / ( ce + de) ;
    const double C536 = C532 / C401;
    const double C537 = C534 / C401;
    const double C538 = C535 / C401;
    const double C435 = std::pow(C431, 2);
    const double C135 = (  - ( C433 * std::pow( - C431, 3) * bs[3] * C439 * C442 * ae * ce)  / C434)  / C401;
    const double C162 = (  - ( C433 * std::pow( - C431, 3) * bs[3] * C442 * C439 * ae * ce)  / C434)  / C401;
    const double C216 = (  - ( C439 * std::pow( - C431, 3) * bs[3] * C433 * C442 * ae * ce)  / C434)  / C401;
    const double C264 = (  - ( C439 * std::pow( - C431, 3) * bs[3] * C442 * C433 * ae * ce)  / C434)  / C401;
    const double C314 = (  - ( C442 * std::pow( - C431, 3) * bs[3] * C433 * C439 * ae * ce)  / C434)  / C401;
    const double C338 = (  - ( C442 * std::pow( - C431, 3) * bs[3] * C439 * C433 * ae * ce)  / C434)  / C401;
    const double C539 =  - C536;
    const double C540 =  - C537;
    const double C541 =  - C538;
    const double C66 = (  - ( C435 * C432 * C433 * ae * ce)  / C434)  / C401 - ( ae * C435 * C432 * C433 * ce)  / C436 - ( C433 * ( C432 * C435 + std::pow(C433, 2) * bs[3] * std::pow( - C431, 3))  * ae * ce)  / C436;
    const double C80 = (  - ( C435 * C432 * C433 * ( yP - yQ)  * ae * ce)  / C434)  / C401;
    const double C81 = (  - ( C433 * std::pow( - C431, 3) * bs[3] * C433 * C439 * ae * ce)  / C434)  / C401 - ( ae * C435 * C432 * C439 * ce)  / C436;
    const double C95 = (  - ( C435 * C432 * C433 * ( zP - zQ)  * ae * ce)  / C434)  / C401;
    const double C96 = (  - ( C433 * std::pow( - C431, 3) * bs[3] * C433 * C442 * ae * ce)  / C434)  / C401 - ( ae * C435 * C432 * C442 * ce)  / C436;
    const double C110 = (  - ( C435 * C432 * C439 * C433 * ae * ce)  / C434)  / C401;
    const double C111 = (  - ( C433 * std::pow( - C431, 3) * bs[3] * C439 * C433 * ae * ce)  / C434)  / C401 - ( C435 * C432 * C439 * ae * ce)  / C436;
    const double C122 = (  - ( ( std::pow(C439, 2) * C432 * C435 - ( bs[1] * C429)  / C428)  * ae * ce)  / C434)  / C401;
    const double C123 = (  - ( C433 * ( C432 * C435 + std::pow(C439, 2) * bs[3] * std::pow( - C431, 3))  * ae * ce)  / C434)  / C401;
    const double C134 = (  - ( C435 * C432 * C439 * C442 * ae * ce)  / C434)  / C401;
    const double C149 = (  - ( C435 * C432 * C442 * C433 * ae * ce)  / C434)  / C401;
    const double C150 = (  - ( C433 * std::pow( - C431, 3) * bs[3] * C442 * C433 * ae * ce)  / C434)  / C401 - ( C435 * C432 * C442 * ae * ce)  / C436;
    const double C161 = (  - ( C435 * C432 * C442 * C439 * ae * ce)  / C434)  / C401;
    const double C173 = (  - ( ( std::pow(C442, 2) * C432 * C435 - ( bs[1] * C429)  / C428)  * ae * ce)  / C434)  / C401;
    const double C174 = (  - ( C433 * ( C432 * C435 + std::pow(C442, 2) * bs[3] * std::pow( - C431, 3))  * ae * ce)  / C434)  / C401;
    const double C192 = (  - ( C439 * ( C432 * C435 + std::pow(C433, 2) * bs[3] * std::pow( - C431, 3))  * ae * ce)  / C434)  / C401;
    const double C204 = (  - ( C439 * std::pow( - C431, 3) * bs[3] * C433 * C439 * ae * ce)  / C434)  / C401 - ( C435 * C432 * C433 * ae * ce)  / C436;
    const double C230 = (  - ( C439 * std::pow( - C431, 3) * bs[3] * C439 * C433 * ae * ce)  / C434)  / C401 - ( ae * C435 * C432 * C433 * ce)  / C436;
    const double C241 = (  - ( C435 * C432 * C439 * ae * ce)  / C434)  / C401 - ( ae * C435 * C432 * C439 * ce)  / C436 - ( C439 * ( C432 * C435 + std::pow(C439, 2) * bs[3] * std::pow( - C431, 3))  * ae * ce)  / C436;
    const double C252 = (  - ( C439 * std::pow( - C431, 3) * bs[3] * C439 * C442 * ae * ce)  / C434)  / C401 - ( ae * C435 * C432 * C442 * ce)  / C436;
    const double C275 = (  - ( C439 * std::pow( - C431, 3) * bs[3] * C442 * C439 * ae * ce)  / C434)  / C401 - ( C435 * C432 * C442 * ae * ce)  / C436;
    const double C286 = (  - ( C439 * ( C432 * C435 + std::pow(C442, 2) * bs[3] * std::pow( - C431, 3))  * ae * ce)  / C434)  / C401;
    const double C302 = (  - ( C442 * ( C432 * C435 + std::pow(C433, 2) * bs[3] * std::pow( - C431, 3))  * ae * ce)  / C434)  / C401;
    const double C326 = (  - ( C442 * std::pow( - C431, 3) * bs[3] * C433 * C442 * ae * ce)  / C434)  / C401 - ( C435 * C432 * C433 * ae * ce)  / C436;
    const double C349 = (  - ( C442 * ( C432 * C435 + std::pow(C439, 2) * bs[3] * std::pow( - C431, 3))  * ae * ce)  / C434)  / C401;
    const double C360 = (  - ( C442 * std::pow( - C431, 3) * bs[3] * C439 * C442 * ae * ce)  / C434)  / C401 - ( C435 * C432 * C439 * ae * ce)  / C436;
    const double C374 = (  - ( C442 * std::pow( - C431, 3) * bs[3] * C442 * C433 * ae * ce)  / C434)  / C401 - ( ae * C435 * C432 * C433 * ce)  / C436;
    const double C385 = (  - ( C442 * std::pow( - C431, 3) * bs[3] * C442 * C439 * ae * ce)  / C434)  / C401 - ( ae * C435 * C432 * C439 * ce)  / C436;
    const double C396 = (  - ( C435 * C432 * C442 * ae * ce)  / C434)  / C401 - ( ae * C435 * C432 * C442 * ce)  / C436 - ( C442 * ( C432 * C435 + std::pow(C442, 2) * bs[3] * std::pow( - C431, 3))  * ae * ce)  / C436;
    const double C62 = ( C433 * C435 * C432 * C433 * ae)  / C401 - ( ae * bs[1] * C429)  / ( C428 * C401) ;
    const double C64 = ( ce * bs[1] * C429)  / ( C428 * C434)  - ( C433 * C435 * C432 * C433 * ce)  / C434;
    const double C79 =  - ( C433 * C435 * C432 * C439 * ce)  / C434;
    const double C94 =  - ( C433 * C435 * C432 * C442 * ce)  / C434;
    const double C109 = ( C433 * C435 * C432 * C439 * ae)  / C401;
    const double C148 = ( C433 * C435 * C432 * C442 * ae)  / C401;
    const double C190 = ( C439 * C435 * C432 * C433 * ae)  / C401;
    const double C191 =  - ( C439 * C435 * C432 * C433 * ce)  / C434;
    const double C203 = ( ce * bs[1] * C429)  / ( C428 * C434)  - ( C439 * C435 * C432 * C439 * ce)  / C434;
    const double C215 =  - ( C439 * C435 * C432 * C442 * ce)  / C434;
    const double C229 = ( C439 * C435 * C432 * C439 * ae)  / C401 - ( ae * bs[1] * C429)  / ( C428 * C401) ;
    const double C263 = ( C439 * C435 * C432 * C442 * ae)  / C401;
    const double C300 = ( C442 * C435 * C432 * C433 * ae)  / C401;
    const double C301 =  - ( C442 * C435 * C432 * C433 * ce)  / C434;
    const double C313 =  - ( C442 * C435 * C432 * C439 * ce)  / C434;
    const double C325 = ( ce * bs[1] * C429)  / ( C428 * C434)  - ( C442 * C435 * C432 * C442 * ce)  / C434;
    const double C337 = ( C442 * C435 * C432 * C439 * ae)  / C401;
    const double C373 = ( C442 * C435 * C432 * C442 * ae)  / C401 - ( ae * bs[1] * C429)  / ( C428 * C401) ;
    const double C542 = std::exp(C539);
    const double C543 = std::exp(C540);
    const double C544 = std::exp(C541);
    const double C56 =  - ( ( C542 - ( C400 * 2 * ae * be * C400 * C542)  / C401)  * be)  / C401;
    const double C57 = (  - ( 2 * ae * be * C400 * C542)  / C401)  / ( 2 * C401) ;
    const double C188 =  - ( 2 * ae * be * C400 * C542)  / C401;
    const double C49 =  - ( C542 * C400 * be)  / C401;
    const double C50 = C533 * C542;
    const double C594 = C542 * C300;
    const double C586 = C542 * C95;
    const double C584 = C542 * C80;
    const double C582 = C542 * C190;
    const double C580 = C542 * C65;
    const double C578 = C542 * C61;
    const double C107 =  - ( 2 * ae * be * ( yA - yB)  * C543)  / C401;
    const double C227 =  - ( ( C543 - ( C418 * 2 * ae * be * C418 * C543)  / C401)  * be)  / C401;
    const double C228 = (  - ( 2 * ae * be * C418 * C543)  / C401)  / ( 2 * C401) ;
    const double C186 =  - ( C543 * C418 * be)  / C401;
    const double C187 = C533 * C543;
    const double C596 = C543 * C337;
    const double C566 = C543 * C134;
    const double C564 = C543 * C122;
    const double C562 = C543 * C109;
    const double C560 = C543 * C110;
    const double C558 = C543 * C108;
    const double C146 =  - ( 2 * ae * be * ( zA - zB)  * C544)  / C401;
    const double C371 =  - ( ( C544 - ( C423 * 2 * ae * be * C423 * C544)  / C401)  * be)  / C401;
    const double C372 = (  - ( 2 * ae * be * C423 * C544)  / C401)  / ( 2 * C401) ;
    const double C297 =  - ( C544 * C423 * be)  / C401;
    const double C298 = C533 * C544;
    const double C592 = C544 * C263;
    const double C576 = C544 * C173;
    const double C574 = C544 * C161;
    const double C572 = C544 * C148;
    const double C570 = C544 * C149;
    const double C568 = C544 * C147;
    const double C552 = C56 * C59;
    const double C554 = C57 * C60;
    const double C593 = C188 * C299;
    const double C585 = C188 * C93;
    const double C583 = C188 * C78;
    const double C581 = C188 * C189;
    const double C579 = C188 * C63;
    const double C577 = C188 * C59;
    const double C553 = C49 * C61;
    const double C555 = C50 * C62;
    const double C595 = C107 * C299;
    const double C565 = C107 * C93;
    const double C563 = C107 * C78;
    const double C561 = C107 * C60;
    const double C559 = C107 * C63;
    const double C557 = C107 * C59;
    const double C587 = C227 * C59;
    const double C589 = C228 * C189;
    const double C588 = C186 * C108;
    const double C590 = C187 * C229;
    const double C591 = C146 * C189;
    const double C575 = C146 * C93;
    const double C573 = C146 * C78;
    const double C571 = C146 * C60;
    const double C569 = C146 * C63;
    const double C567 = C146 * C59;
    const double C597 = C371 * C59;
    const double C599 = C372 * C299;
    const double C598 = C297 * C147;
    const double C600 = C298 * C373;
    const double C622 = C593 + C594;
    const double C618 = C585 + C586;
    const double C617 = C583 + C584;
    const double C616 = C581 + C582;
    const double C615 = C579 + C580;
    const double C614 = C577 + C578;
    const double C601 = C552 + C553;
    const double C602 = C554 + C555;
    const double C623 = C595 + C596;
    const double C608 = C565 + C566;
    const double C607 = C563 + C564;
    const double C606 = C561 + C562;
    const double C605 = C559 + C560;
    const double C604 = C557 + C558;
    const double C619 = C587 + C588;
    const double C620 = C589 + C590;
    const double C621 = C591 + C592;
    const double C613 = C575 + C576;
    const double C612 = C573 + C574;
    const double C611 = C571 + C572;
    const double C610 = C569 + C570;
    const double C609 = C567 + C568;
    const double C624 = C597 + C598;
    const double C625 = C599 + C600;
    const double C644 = C618 * C54;
    const double C642 = C617 * C55;
    const double C640 = C615 * C51;
    const double C643 = C614 * C92;
    const double C641 = C614 * C77;
    const double C639 = C614 * C58;
    const double C626 = C601 + C602;
    const double C632 = C608 * C54;
    const double C630 = C607 * C55;
    const double C628 = C605 * C51;
    const double C631 = C604 * C92;
    const double C629 = C604 * C77;
    const double C627 = C604 * C58;
    const double C645 = C619 + C620;
    const double C638 = C613 * C54;
    const double C636 = C612 * C55;
    const double C634 = C610 * C51;
    const double C637 = C609 * C92;
    const double C635 = C609 * C77;
    const double C633 = C609 * C58;
    const double C646 = C624 + C625;
    const double C655 = C643 + C644;
    const double C654 = C641 + C642;
    const double C653 = C639 + C640;
    const double C649 = C631 + C632;
    const double C648 = C629 + C630;
    const double C647 = C627 + C628;
    const double C652 = C637 + C638;
    const double C651 = C635 + C636;
    const double C650 = C633 + C634;
//Bez transformacji do sferycznych
    d2eexx[0] += ( 2 * C551 * ( C626 * C58 + ( C56 * C63 + C49 * C65 + C57 * C64 + C50 * C66)  * C51)  * C543 * C544 * C54 * C55)  / C603;
    d2eexy[0] += ( 2 * C551 * ( C626 * C77 + ( C56 * C78 + C49 * C80 + C57 * C79 + C50 * C81)  * C55)  * C543 * C544 * C51 * C54)  / C603;
    d2eexz[0] += ( 2 * C551 * ( C626 * C92 + ( C56 * C93 + C49 * C95 + C57 * C94 + C50 * C96)  * C54)  * C543 * C544 * C55 * C51)  / C603;
    d2eeyx[0] += ( 2 * C551 * ( C647 * C544 * C49 + ( C606 * C58 + ( C107 * C64 + C543 * C111)  * C51)  * C544 * C50)  * C54 * C55)  / C603;
    d2eeyy[0] += ( 2 * C551 * ( C648 * C544 * C49 + ( C606 * C77 + ( C107 * C79 + C543 * C123)  * C55)  * C544 * C50)  * C51 * C54)  / C603;
    d2eeyz[0] += ( 2 * C551 * ( C649 * C544 * C49 + ( C606 * C92 + ( C107 * C94 + C543 * C135)  * C54)  * C544 * C50)  * C55 * C51)  / C603;
    d2eezx[0] += ( 2 * C551 * ( C650 * C49 + ( C611 * C58 + ( C146 * C64 + C544 * C150)  * C51)  * C50)  * C543 * C54 * C55)  / C603;
    d2eezy[0] += ( 2 * C551 * ( C651 * C49 + ( C611 * C77 + ( C146 * C79 + C544 * C162)  * C55)  * C50)  * C543 * C51 * C54)  / C603;
    d2eezz[0] += ( 2 * C551 * ( C652 * C49 + ( C611 * C92 + ( C146 * C94 + C544 * C174)  * C54)  * C50)  * C543 * C55 * C51)  / C603;
    d2eexx[1] += ( 2 * C551 * ( C653 * C186 + ( C616 * C58 + ( C188 * C191 + C542 * C192)  * C51)  * C187)  * C544 * C54 * C55)  / C603;
    d2eexy[1] += ( 2 * C551 * ( C654 * C186 + ( C616 * C77 + ( C188 * C203 + C542 * C204)  * C55)  * C187)  * C544 * C51 * C54)  / C603;
    d2eexz[1] += ( 2 * C551 * ( C655 * C186 + ( C616 * C92 + ( C188 * C215 + C542 * C216)  * C54)  * C187)  * C544 * C55 * C51)  / C603;
    d2eeyx[1] += ( 2 * C551 * ( C645 * C58 + ( C227 * C63 + C186 * C110 + C228 * C191 + C187 * C230)  * C51)  * C544 * C542 * C54 * C55)  / C603;
    d2eeyy[1] += ( 2 * C551 * ( C645 * C77 + ( C227 * C78 + C186 * C122 + C228 * C203 + C187 * C241)  * C55)  * C544 * C542 * C51 * C54)  / C603;
    d2eeyz[1] += ( 2 * C551 * ( C645 * C92 + ( C227 * C93 + C186 * C134 + C228 * C215 + C187 * C252)  * C54)  * C544 * C542 * C55 * C51)  / C603;
    d2eezx[1] += ( 2 * C551 * ( C650 * C542 * C186 + ( C621 * C58 + ( C146 * C191 + C544 * C264)  * C51)  * C542 * C187)  * C54 * C55)  / C603;
    d2eezy[1] += ( 2 * C551 * ( C651 * C542 * C186 + ( C621 * C77 + ( C146 * C203 + C544 * C275)  * C55)  * C542 * C187)  * C51 * C54)  / C603;
    d2eezz[1] += ( 2 * C551 * ( C652 * C542 * C186 + ( C621 * C92 + ( C146 * C215 + C544 * C286)  * C54)  * C542 * C187)  * C55 * C51)  / C603;
    d2eexx[2] += ( 2 * C551 * ( C653 * C543 * C297 + ( C622 * C58 + ( C188 * C301 + C542 * C302)  * C51)  * C543 * C298)  * C54 * C55)  / C603;
    d2eexy[2] += ( 2 * C551 * ( C654 * C543 * C297 + ( C622 * C77 + ( C188 * C313 + C542 * C314)  * C55)  * C543 * C298)  * C51 * C54)  / C603;
    d2eexz[2] += ( 2 * C551 * ( C655 * C543 * C297 + ( C622 * C92 + ( C188 * C325 + C542 * C326)  * C54)  * C543 * C298)  * C55 * C51)  / C603;
    d2eeyx[2] += ( 2 * C551 * ( C647 * C297 + ( C623 * C58 + ( C107 * C301 + C543 * C338)  * C51)  * C298)  * C542 * C54 * C55)  / C603;
    d2eeyy[2] += ( 2 * C551 * ( C648 * C297 + ( C623 * C77 + ( C107 * C313 + C543 * C349)  * C55)  * C298)  * C542 * C51 * C54)  / C603;
    d2eeyz[2] += ( 2 * C551 * ( C649 * C297 + ( C623 * C92 + ( C107 * C325 + C543 * C360)  * C54)  * C298)  * C542 * C55 * C51)  / C603;
    d2eezx[2] += ( 2 * C551 * ( C646 * C58 + ( C371 * C63 + C297 * C149 + C372 * C301 + C298 * C374)  * C51)  * C542 * C543 * C54 * C55)  / C603;
    d2eezy[2] += ( 2 * C551 * ( C646 * C77 + ( C371 * C78 + C297 * C161 + C372 * C313 + C298 * C385)  * C55)  * C542 * C543 * C51 * C54)  / C603;
    d2eezz[2] += ( 2 * C551 * ( C646 * C92 + ( C371 * C93 + C297 * C173 + C372 * C325 + C298 * C396)  * C54)  * C542 * C543 * C55 * C51)  / C603;
}

