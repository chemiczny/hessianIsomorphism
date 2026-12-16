#include "gto_d2_kit/d2_ee_psss_AA.hpp"
#include <cmath>
/*

*/
namespace { 
    const double Pi = M_PI;
}
//#pragma GCC optimize ("O0")
 
void second_derivative_ee_1000_11(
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
    const double C411 = ae + be;
    const double C410 = xA - xB;
    const double C409 = ae * be;
    const double C426 = yA - yB;
    const double C429 = zA - zB;
    const double C456 = p + q;
    const double C455 = p * q;
    const double C461 = xP - xQ;
    const double C460 = bs[2];
    const double C465 = yP - yQ;
    const double C468 = zP - zQ;
    const double C60 = bs[0];
    const double C545 = ce + de;
    const double C544 = ce * de;
    const double C565 = std::pow(Pi, 2.5);
    const double C541 = 2 * C411;
    const double C540 = std::pow(C410, 2);
    const double C412 = C409 * C410;
    const double C440 = C409 * C426;
    const double C543 = std::pow(C426, 2);
    const double C450 = C409 * C429;
    const double C542 = std::pow(C429, 2);
    const double C566 = std::sqrt(C456);
    const double C457 = 2 * C455;
    const double C53 = std::exp( - ( std::pow(zC - zD, 2) * C544)  / C545);
    const double C54 = std::exp( - ( std::pow(yC - yD, 2) * C544)  / C545);
    const double C55 = std::exp( - ( std::pow(xC - xD, 2) * C544)  / C545);
    const double C547 = std::pow(C541, -1);
    const double C546 = C540 * C409;
    const double C549 = C543 * C409;
    const double C548 = C542 * C409;
    const double C615 = C455 * C566;
    const double C459 = C457 / C456;
    const double C64 = ( ( std::pow(xP - xQ, 2) * bs[2] * std::pow(C457 / C456, 2) - ( bs[1] * C457)  / C456)  * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C62 = (  - ( bs[1] * C461 * ae * C457)  / C456)  / C411;
    const double C79 = (  - ( bs[1] * C465 * ae * C457)  / C456)  / C411;
    const double C94 = (  - ( bs[1] * C468 * ae * C457)  / C456)  / C411;
    const double C61 =  - ( C461 * bs[1] * C457)  / C456;
    const double C191 =  - ( C465 * bs[1] * C457)  / C456;
    const double C305 =  - ( C468 * bs[1] * C457)  / C456;
    const double C550 = C546 / C411;
    const double C552 = C549 / C411;
    const double C551 = C548 / C411;
    const double C462 = std::pow(C459, 2);
    const double C136 = ( C461 * std::pow( - C459, 3) * bs[3] * C465 * C468 * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C160 = ( C461 * std::pow( - C459, 3) * bs[3] * C468 * C465 * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C221 = ( C465 * std::pow( - C459, 3) * bs[3] * C461 * C468 * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C269 = ( C465 * std::pow( - C459, 3) * bs[3] * C468 * C461 * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C320 = ( C468 * std::pow( - C459, 3) * bs[3] * C461 * C465 * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C345 = ( C468 * std::pow( - C459, 3) * bs[3] * C465 * C461 * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C553 =  - C550;
    const double C555 =  - C552;
    const double C554 =  - C551;
    const double C65 = ( 2 * ae * C462 * C460 * C461 * ae + C461 * ( C460 * C462 + std::pow(C461, 2) * bs[3] * std::pow( - C459, 3))  * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C81 = ( C462 * C460 * C461 * ( yP - yQ)  * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C82 = ( ae * C462 * C460 * C465 * ae + C461 * std::pow( - C459, 3) * bs[3] * C461 * C465 * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C96 = ( C462 * C460 * C461 * ( zP - zQ)  * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C97 = ( ae * C462 * C460 * C468 * ae + C461 * std::pow( - C459, 3) * bs[3] * C461 * C468 * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C108 = ( C462 * C460 * C465 * C461 * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C109 = ( ae * C462 * C460 * C465 * ae + C461 * std::pow( - C459, 3) * bs[3] * C465 * C461 * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C121 = ( ( std::pow(C465, 2) * C460 * C462 - ( bs[1] * C457)  / C456)  * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C122 = ( C461 * ( C460 * C462 + std::pow(C465, 2) * bs[3] * std::pow( - C459, 3))  * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C135 = ( C462 * C460 * C465 * C468 * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C147 = ( C462 * C460 * C468 * C461 * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C148 = ( ae * C462 * C460 * C468 * ae + C461 * std::pow( - C459, 3) * bs[3] * C468 * C461 * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C159 = ( C462 * C460 * C468 * C465 * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C172 = ( ( std::pow(C468, 2) * C460 * C462 - ( bs[1] * C457)  / C456)  * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C173 = ( C461 * ( C460 * C462 + std::pow(C468, 2) * bs[3] * std::pow( - C459, 3))  * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C193 = ( C465 * ( C460 * C462 + std::pow(C461, 2) * bs[3] * std::pow( - C459, 3))  * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C209 = ( ae * C462 * C460 * C461 * ae + C465 * std::pow( - C459, 3) * bs[3] * C461 * C465 * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C232 = ( ae * C462 * C460 * C461 * ae + C465 * std::pow( - C459, 3) * bs[3] * C465 * C461 * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C245 = ( 2 * ae * C462 * C460 * C465 * ae + C465 * ( C460 * C462 + std::pow(C465, 2) * bs[3] * std::pow( - C459, 3))  * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C258 = ( ae * C462 * C460 * C468 * ae + C465 * std::pow( - C459, 3) * bs[3] * C465 * C468 * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C280 = ( ae * C462 * C460 * C468 * ae + C465 * std::pow( - C459, 3) * bs[3] * C468 * C465 * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C291 = ( C465 * ( C460 * C462 + std::pow(C468, 2) * bs[3] * std::pow( - C459, 3))  * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C307 = ( C468 * ( C460 * C462 + std::pow(C461, 2) * bs[3] * std::pow( - C459, 3))  * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C334 = ( ae * C462 * C460 * C461 * ae + C468 * std::pow( - C459, 3) * bs[3] * C461 * C468 * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C356 = ( C468 * ( C460 * C462 + std::pow(C465, 2) * bs[3] * std::pow( - C459, 3))  * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C368 = ( ae * C462 * C460 * C465 * ae + C468 * std::pow( - C459, 3) * bs[3] * C465 * C468 * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C379 = ( ae * C462 * C460 * C461 * ae + C468 * std::pow( - C459, 3) * bs[3] * C468 * C461 * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C390 = ( ae * C462 * C460 * C465 * ae + C468 * std::pow( - C459, 3) * bs[3] * C468 * C465 * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C403 = ( 2 * ae * C462 * C460 * C468 * ae + C468 * ( C460 * C462 + std::pow(C468, 2) * bs[3] * std::pow( - C459, 3))  * std::pow(ae, 2))  / std::pow(C411, 2);
    const double C63 = ( C461 * C462 * C460 * C461 * ae)  / C411 - ( ae * bs[1] * C457)  / ( C456 * C411) ;
    const double C80 = ( C461 * C462 * C460 * C465 * ae)  / C411;
    const double C95 = ( C461 * C462 * C460 * C468 * ae)  / C411;
    const double C192 = ( C465 * C462 * C460 * C461 * ae)  / C411;
    const double C208 = ( C465 * C462 * C460 * C465 * ae)  / C411 - ( ae * bs[1] * C457)  / ( C456 * C411) ;
    const double C220 = ( C465 * C462 * C460 * C468 * ae)  / C411;
    const double C306 = ( C468 * C462 * C460 * C461 * ae)  / C411;
    const double C319 = ( C468 * C462 * C460 * C465 * ae)  / C411;
    const double C333 = ( C468 * C462 * C460 * C468 * ae)  / C411 - ( ae * bs[1] * C457)  / ( C456 * C411) ;
    const double C556 = std::exp(C553);
    const double C558 = std::exp(C555);
    const double C557 = std::exp(C554);
    const double C413 = C412 * C556;
    const double C49 =  - ( C556 * C410 * be)  / C411;
    const double C50 = C547 * C556;
    const double C614 = C556 * C306;
    const double C606 = C556 * C147;
    const double C604 = C556 * C192;
    const double C602 = C556 * C108;
    const double C600 = C556 * C62;
    const double C592 = C556 * C64;
    const double C441 = C440 * C558;
    const double C78 =  - ( 2 * C409 * ( yA - yB)  * C558)  / C411;
    const double C120 =  - ( ( C558 - ( C426 * 2 * C409 * C426 * C558)  / C411)  * 2 * C409)  / C411;
    const double C206 =  - ( ( C558 - ( C426 * 2 * C409 * C426 * C558)  / C411)  * be)  / C411;
    const double C207 = (  - ( 2 * C409 * C426 * C558)  / C411)  / ( 2 * C411) ;
    const double C187 =  - ( C558 * C426 * be)  / C411;
    const double C188 = C547 * C558;
    const double C608 = C558 * C319;
    const double C588 = C558 * C159;
    const double C584 = C558 * C121;
    const double C572 = C558 * C80;
    const double C570 = C558 * C81;
    const double C568 = C558 * C79;
    const double C451 = C450 * C557;
    const double C93 =  - ( 2 * C409 * ( zA - zB)  * C557)  / C411;
    const double C171 =  - ( ( C557 - ( C429 * 2 * C409 * C429 * C557)  / C411)  * 2 * C409)  / C411;
    const double C331 =  - ( ( C557 - ( C429 * 2 * C409 * C429 * C557)  / C411)  * be)  / C411;
    const double C332 = (  - ( 2 * C409 * C429 * C557)  / C411)  / ( 2 * C411) ;
    const double C303 =  - ( C557 * C429 * be)  / C411;
    const double C304 = C547 * C557;
    const double C598 = C557 * C220;
    const double C590 = C557 * C172;
    const double C586 = C557 * C135;
    const double C578 = C557 * C95;
    const double C576 = C557 * C96;
    const double C574 = C557 * C94;
    const double C56 =  - ( ( ( -4 * C413)  / C411 - ( C410 * ( C556 - ( C410 * 2 * C413)  / C411)  * 2 * C409)  / C411)  * be)  / C411;
    const double C57 =  - ( ( C556 - ( C410 * 2 * C413)  / C411)  * be)  / C411;
    const double C58 = (  - ( ( C556 - ( C410 * 2 * C413)  / C411)  * 2 * C409)  / C411)  / ( 2 * C411) ;
    const double C59 = (  - ( 2 * C413)  / C411)  / ( 2 * C411) ;
    const double C189 =  - ( ( C556 - ( C410 * 2 * C413)  / C411)  * 2 * C409)  / C411;
    const double C190 =  - ( 2 * C413)  / C411;
    const double C580 = C49 * C62;
    const double C582 = C50 * C63;
    const double C243 =  - ( ( ( -4 * C441)  / C411 - ( C426 * ( C558 - ( C426 * 2 * C441)  / C411)  * 2 * C409)  / C411)  * be)  / C411;
    const double C244 = (  - ( ( C558 - ( C426 * 2 * C441)  / C411)  * 2 * C409)  / C411)  / ( 2 * C411) ;
    const double C125 = C78 * C80;
    const double C124 = C78 * C79;
    const double C358 = C78 * C319;
    const double C607 = C78 * C305;
    const double C587 = C78 * C94;
    const double C571 = C78 * C61;
    const double C569 = C78 * C62;
    const double C567 = C78 * C60;
    const double C583 = C120 * C60;
    const double C247 = C206 * C79;
    const double C593 = C206 * C60;
    const double C248 = C207 * C208;
    const double C595 = C207 * C191;
    const double C594 = C187 * C79;
    const double C596 = C188 * C208;
    const double C401 =  - ( ( ( -4 * C451)  / C411 - ( C429 * ( C557 - ( C429 * 2 * C451)  / C411)  * 2 * C409)  / C411)  * be)  / C411;
    const double C402 = (  - ( ( C557 - ( C429 * 2 * C451)  / C411)  * 2 * C409)  / C411)  / ( 2 * C411) ;
    const double C176 = C93 * C95;
    const double C175 = C93 * C94;
    const double C293 = C93 * C220;
    const double C597 = C93 * C191;
    const double C585 = C93 * C79;
    const double C577 = C93 * C61;
    const double C575 = C93 * C62;
    const double C573 = C93 * C60;
    const double C589 = C171 * C60;
    const double C405 = C331 * C94;
    const double C609 = C331 * C60;
    const double C406 = C332 * C333;
    const double C611 = C332 * C305;
    const double C610 = C303 * C94;
    const double C612 = C304 * C333;
    const double C67 = C57 * C62;
    const double C579 = C57 * C60;
    const double C68 = C59 * C63;
    const double C581 = C59 * C61;
    const double C591 = C189 * C60;
    const double C196 = C190 * C192;
    const double C195 = C190 * C62;
    const double C309 = C190 * C306;
    const double C613 = C190 * C305;
    const double C605 = C190 * C94;
    const double C603 = C190 * C191;
    const double C601 = C190 * C79;
    const double C599 = C190 * C60;
    const double C636 = C607 + C608;
    const double C626 = C587 + C588;
    const double C618 = C571 + C572;
    const double C617 = C569 + C570;
    const double C616 = C567 + C568;
    const double C624 = C583 + C124;
    const double C629 = C593 + C594;
    const double C630 = C595 + C596;
    const double C631 = C597 + C598;
    const double C625 = C585 + C586;
    const double C621 = C577 + C578;
    const double C620 = C575 + C576;
    const double C619 = C573 + C574;
    const double C627 = C589 + C175;
    const double C637 = C609 + C610;
    const double C638 = C611 + C612;
    const double C622 = C579 + C580;
    const double C623 = C581 + C582;
    const double C628 = C591 + C195;
    const double C639 = C613 + C614;
    const double C635 = C605 + C606;
    const double C634 = C603 + C604;
    const double C633 = C601 + C602;
    const double C632 = C599 + C600;
    const double C641 = C624 + C124;
    const double C644 = C629 + C630;
    const double C642 = C627 + C175;
    const double C645 = C637 + C638;
    const double C640 = C622 + C623;
    const double C643 = C628 + C195;
    const double C646 = C641 + C584;
    const double C647 = C642 + C590;
    const double C648 = C643 + C592;
//Bez transformacji do sferycznych
    d2eexx[0] += ( 2 * C565 * ( C56 * C60 + C67 + C67 + C49 * C64 + C58 * C61 + C68 + C68 + C50 * C65)  * C557 * C558 * C53 * C54 * C55)  / C615;
    d2eexy[0] += ( 2 * C565 * ( C616 * C57 + C617 * C49 + C618 * C59 + ( C78 * C63 + C558 * C82)  * C50)  * C557 * C53 * C54 * C55)  / C615;
    d2eexz[0] += ( 2 * C565 * ( C619 * C57 + C620 * C49 + C621 * C59 + ( C93 * C63 + C557 * C97)  * C50)  * C558 * C53 * C54 * C55)  / C615;
    d2eeyx[0] += ( 2 * C565 * ( C640 * C78 + ( C57 * C79 + C49 * C108 + C59 * C80 + C50 * C109)  * C558)  * C557 * C53 * C54 * C55)  / C615;
    d2eeyy[0] += ( 2 * C565 * ( C646 * C49 + ( C120 * C61 + C125 + C125 + C558 * C122)  * C50)  * C557 * C53 * C54 * C55)  / C615;
    d2eeyz[0] += ( 2 * C565 * ( ( C619 * C78 + C625 * C558)  * C49 + ( C621 * C78 + ( C93 * C80 + C557 * C136)  * C558)  * C50)  * C53 * C54 * C55)  / C615;
    d2eezx[0] += ( 2 * C565 * ( C640 * C93 + ( C57 * C94 + C49 * C147 + C59 * C95 + C50 * C148)  * C557)  * C558 * C53 * C54 * C55)  / C615;
    d2eezy[0] += ( 2 * C565 * ( ( C616 * C93 + C626 * C557)  * C49 + ( C618 * C93 + ( C78 * C95 + C558 * C160)  * C557)  * C50)  * C53 * C54 * C55)  / C615;
    d2eezz[0] += ( 2 * C565 * ( C647 * C558 * C49 + ( C171 * C61 + C176 + C176 + C557 * C173)  * C558 * C50)  * C53 * C54 * C55)  / C615;
    d2eexx[1] += ( 2 * C565 * ( C648 * C557 * C187 + ( C189 * C191 + C196 + C196 + C556 * C193)  * C557 * C188)  * C53 * C54 * C55)  / C615;
    d2eexy[1] += ( 2 * C565 * ( C644 * C190 + ( C206 * C62 + C187 * C81 + C207 * C192 + C188 * C209)  * C556)  * C557 * C53 * C54 * C55)  / C615;
    d2eexz[1] += ( 2 * C565 * ( ( C619 * C190 + C620 * C556)  * C187 + ( C631 * C190 + ( C93 * C192 + C557 * C221)  * C556)  * C188)  * C53 * C54 * C55)  / C615;
    d2eeyx[1] += ( 2 * C565 * ( C632 * C206 + C633 * C187 + C634 * C207 + ( C190 * C208 + C556 * C232)  * C188)  * C557 * C53 * C54 * C55)  / C615;
    d2eeyy[1] += ( 2 * C565 * ( C243 * C60 + C247 + C247 + C187 * C121 + C244 * C191 + C248 + C248 + C188 * C245)  * C556 * C557 * C53 * C54 * C55)  / C615;
    d2eeyz[1] += ( 2 * C565 * ( C619 * C206 + C625 * C187 + C631 * C207 + ( C93 * C208 + C557 * C258)  * C188)  * C556 * C53 * C54 * C55)  / C615;
    d2eezx[1] += ( 2 * C565 * ( ( C632 * C93 + C635 * C557)  * C187 + ( C634 * C93 + ( C190 * C220 + C556 * C269)  * C557)  * C188)  * C53 * C54 * C55)  / C615;
    d2eezy[1] += ( 2 * C565 * ( C644 * C93 + ( C206 * C94 + C187 * C159 + C207 * C220 + C188 * C280)  * C557)  * C556 * C53 * C54 * C55)  / C615;
    d2eezz[1] += ( 2 * C565 * ( C647 * C187 + ( C171 * C191 + C293 + C293 + C557 * C291)  * C188)  * C556 * C53 * C54 * C55)  / C615;
    d2eexx[2] += ( 2 * C565 * ( C648 * C303 + ( C189 * C305 + C309 + C309 + C556 * C307)  * C304)  * C558 * C53 * C54 * C55)  / C615;
    d2eexy[2] += ( 2 * C565 * ( ( C616 * C190 + C617 * C556)  * C303 + ( C636 * C190 + ( C78 * C306 + C558 * C320)  * C556)  * C304)  * C53 * C54 * C55)  / C615;
    d2eexz[2] += ( 2 * C565 * ( C645 * C190 + ( C331 * C62 + C303 * C96 + C332 * C306 + C304 * C334)  * C556)  * C558 * C53 * C54 * C55)  / C615;
    d2eeyx[2] += ( 2 * C565 * ( ( C632 * C78 + C633 * C558)  * C303 + ( C639 * C78 + ( C190 * C319 + C556 * C345)  * C558)  * C304)  * C53 * C54 * C55)  / C615;
    d2eeyy[2] += ( 2 * C565 * ( C646 * C556 * C303 + ( C120 * C305 + C358 + C358 + C558 * C356)  * C556 * C304)  * C53 * C54 * C55)  / C615;
    d2eeyz[2] += ( 2 * C565 * ( C645 * C78 + ( C331 * C79 + C303 * C135 + C332 * C319 + C304 * C368)  * C558)  * C556 * C53 * C54 * C55)  / C615;
    d2eezx[2] += ( 2 * C565 * ( C632 * C331 + C635 * C303 + C639 * C332 + ( C190 * C333 + C556 * C379)  * C304)  * C558 * C53 * C54 * C55)  / C615;
    d2eezy[2] += ( 2 * C565 * ( C616 * C331 + C626 * C303 + C636 * C332 + ( C78 * C333 + C558 * C390)  * C304)  * C556 * C53 * C54 * C55)  / C615;
    d2eezz[2] += ( 2 * C565 * ( C401 * C60 + C405 + C405 + C303 * C172 + C402 * C305 + C406 + C406 + C304 * C403)  * C558 * C556 * C53 * C54 * C55)  / C615;
}

