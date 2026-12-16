/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */

#include "gto_d1_kit/gto_d1.hpp"
#include <cmath>

namespace {
    static const double Pi = M_PI;
}

void eri_gradient_1110_1(const double ae,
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
                         double* const gx,
                         double* const gy,
                         double* const gz)
{
    const double xAB = xA - xB;
    const double yAB = yA - yB;
    const double zAB = zA - zB;
    const double xCD = xC - xD;
    const double yCD = yC - yD;
    const double zCD = zC - zD;
    const double p = ae + be;
    const double q = ce + de;
    const double xP = (ae * xA + be * xB) / p;
    const double yP = (ae * yA + be * yB) / p;
    const double zP = (ae * zA + be * zB) / p;
    const double xQ = (ce * xC + de * xD) / q;
    const double yQ = (ce * yC + de * yD) / q;
    const double zQ = (ce * zC + de * zD) / q;
    const double muab = ae * be / p;
    const double mucd = ce * de / q;
    const double rAB2 = xAB * xAB + yAB * yAB + zAB * zAB;
    const double rCD2 = xCD * xCD + yCD * yCD + zCD * zCD;
    const double kab = std::exp(-muab * rAB2);
    const double kcd = std::exp(-mucd * rCD2);
    const double C3760 = de * zCD;
    const double C3759 = be * zAB;
    const double C3757 = de * yCD;
    const double C3756 = be * yAB;
    const double C3755 = de * xCD;
    const double C3754 = be * xAB;
    const double C3753 = 2 * q;
    const double C3778 = p + q;
    const double C3902 = p * q;
    const double C3901 = std::pow(Pi, 2.5);
    const double C3900 = zP - zQ;
    const double C3899 = yP - yQ;
    const double C3898 = xP - xQ;
    const double C3897 = 2 * p;
    const double C3766 = C3759 + C3760;
    const double C3765 = C3756 + C3757;
    const double C3764 = C3754 + C3755;
    const double C3903 = std::sqrt(C3778);
    const double C3909 = C3901 * kab;
    const double C3908 = C3900 * q;
    const double C3907 = C3899 * q;
    const double C3906 = C3898 * q;
    const double C3910 = C3902 * C3903;
    const double C3913 = C3909 * kcd;
    const double C2221 = (2. * C3913 * bs[0]) / C3910;
    const double C2222 = (2. * C3913 * bs[1]) / C3910;
    const double C2521 = (2. * C3913 * bs[2]) / C3910;
    const double C2632 = (2. * C3913 * bs[3]) / C3910;
    const double C3763 = C2221 / C3753;
    const double C3896 = C2222 * q;
    const double C978 = -((C2221 * C3754) / p + (C2222 * C3906) / C3778);
    const double C1145 = -((C2221 * C3756) / p + (C2222 * C3907) / C3778);
    const double C1278 = -((C2221 * C3759) / p + (C2222 * C3908) / C3778);
    const double C3904 = C2521 * q;
    const double C2240 = -((C2222 * C3754) / p + (C2521 * C3906) / C3778);
    const double C2294 = -((C2222 * C3756) / p + (C2521 * C3907) / C3778);
    const double C2324 = -((C2222 * C3759) / p + (C2521 * C3908) / C3778);
    const double C2537 = -((C2521 * C3754) / p + (C2632 * C3906) / C3778);
    const double C3029 = -((C2521 * C3756) / p + (C2632 * C3907) / C3778);
    const double C3045 = -((C2521 * C3759) / p + (C2632 * C3908) / C3778);
    const double C3905 = C3896 / C3778;
    const double C3911 = C3904 / C3778;
    const double C1054 = -((C1145 * C3754) / p + (C2294 * C3906) / C3778);
    const double C1100 = -((C1278 * C3754) / p + (C2324 * C3906) / C3778);
    const double C1234 = -((C1278 * C3756) / p + (C2324 * C3907) / C3778);
    const double C2370 = -((C2324 * C3756) / p + (C3045 * C3907) / C3778);
    const double C3912 = C2221 - C3905;
    const double C3914 = C2222 - C3911;
    const double C3758 = C1054 * p;
    const double C3761 = C1100 * p;
    const double C3762 = C1234 * p;
    const double C3915 = C3912 / C3897;
    const double C3916 = C3914 / C3897;
    const double C245 = -(C978 * C3765 + C3758) / q;
    const double C320 = -(C1145 * C3764 + C3758) / q;
    const double C255 = -(C978 * C3766 + C3761) / q;
    const double C401 = -(C1278 * C3764 + C3761) / q;
    const double C340 = -(C1145 * C3766 + C3762) / q;
    const double C411 = -(C1278 * C3765 + C3762) / q;
    const double C961 = C3915 - ((C978 * C3754) / p + (C2240 * C3906) / C3778);
    const double C1189 =
        C3915 - ((C1145 * C3756) / p + (C2294 * C3907) / C3778);
    const double C1321 =
        C3915 - ((C1278 * C3759) / p + (C2324 * C3908) / C3778);
    const double C2257 =
        C3916 - ((C2240 * C3754) / p + (C2537 * C3906) / C3778);
    const double C2354 =
        C3916 - ((C2294 * C3756) / p + (C3029 * C3907) / C3778);
    const double C2400 =
        C3916 - ((C2324 * C3759) / p + (C3045 * C3908) / C3778);
    const double C235 = C3763 - (C978 * C3764) / q - (C961 * p) / q;
    const double C330 = C3763 - (C1145 * C3765) / q - (C1189 * p) / q;
    const double C421 = C3763 - (C1278 * C3766) / q - (C1321 * p) / q;
    const double C2225 = p + q;
    const double C2224 = p * q;
    const double C3593 = bs[4];
    const double C3592 = bs[3];
    const double C3590 = bs[2];
    const double C3589 = zP - zQ;
    const double C3588 = be * zAB;
    const double C3587 = yP - yQ;
    const double C3586 = be * yAB;
    const double C3584 = std::pow(Pi, 2.5);
    const double C3581 = bs[1];
    const double C3580 = ae * be;
    const double C3579 = bs[0];
    const double C3578 = 2 * p;
    const double C3576 = xP - xQ;
    const double C3575 = std::pow(p, 2);
    const double C3573 = be * xAB;
    const double C3572 = ae / p;
    const double C2242 = C2225 * p;
    const double C3585 = std::sqrt(C2225);
    const double C3583 = p * C2225;
    const double C3582 = kab * C2224;
    const double C3574 = ae * C2224;
    const double C3610 = C3589 * C2224;
    const double C3608 = C3587 * C2224;
    const double C3606 = 4 * C3584;
    const double C3604 = kab * C3580;
    const double C3601 = C3576 * C2224;
    const double C3600 = C2225 * C3575;
    const double C3598 = C3572 - 1;
    const double C3607 = C2224 * C3585;
    const double C3605 = kcd * C3582;
    const double C3619 = C3045 * C3574;
    const double C3616 = C2632 * C3574;
    const double C3614 = C2521 * C3574;
    const double C3613 = C2400 * C3574;
    const double C3612 = C2354 * C3574;
    const double C3611 = C2324 * C3574;
    const double C3609 = C2294 * C3574;
    const double C3603 = C2257 * C3574;
    const double C3599 = C2222 * C3574;
    const double C3627 = kcd * C3604;
    const double C3647 = C3598 * C2324;
    const double C3642 = C3598 * C2521;
    const double C3638 = C3598 * C2222;
    const double C3635 = C3598 * C1321;
    const double C3633 = C3598 * C1189;
    const double C3631 = C3598 * C1278;
    const double C3629 = C3598 * C1145;
    const double C3625 = C3598 * C961;
    const double C3622 = C3598 * C2221;
    const double C3644 = C3593 * C3605;
    const double C3641 = C3592 * C3605;
    const double C3637 = C3590 * C3605;
    const double C3628 = C3581 * C3605;
    const double C3648 = C3619 / C3600;
    const double C3643 = C3616 / C3600;
    const double C3639 = C3614 / C3600;
    const double C3636 = C3613 / C3600;
    const double C3634 = C3612 / C3600;
    const double C3632 = C3611 / C3600;
    const double C3630 = C3609 / C3600;
    const double C3626 = C3603 / C3600;
    const double C3623 = C3599 / C3600;
    const double C3659 = C3592 * C3627;
    const double C3657 = C3590 * C3627;
    const double C3654 = C3581 * C3627;
    const double C3652 = C3579 * C3627;
    const double C3660 = C3644 * ae;
    const double C3658 = C3641 * ae;
    const double C3655 = C3637 * ae;
    const double C3653 = C3628 * ae;
    const double C2636 =
        -(((xAB * C3659) / p + (C3576 * C3660) / C3583) * C3606) / C3607;
    const double C3086 =
        -(((yAB * C3659) / p + (C3587 * C3660) / C3583) * C3606) / C3607;
    const double C3534 =
        -(((zAB * C3659) / p + (C3589 * C3660) / C3583) * C3606) / C3607;
    const double C2525 =
        -(((xAB * C3657) / p + (C3576 * C3658) / C3583) * C3606) / C3607;
    const double C2975 =
        -(((yAB * C3657) / p + (C3587 * C3658) / C3583) * C3606) / C3607;
    const double C3425 =
        -(((zAB * C3657) / p + (C3589 * C3658) / C3583) * C3606) / C3607;
    const double C2228 =
        -(((xAB * C3654) / p + (C3576 * C3655) / C3583) * C3606) / C3607;
    const double C2687 =
        -(((yAB * C3654) / p + (C3587 * C3655) / C3583) * C3606) / C3607;
    const double C3137 =
        -(((zAB * C3654) / p + (C3589 * C3655) / C3583) * C3606) / C3607;
    const double C982 =
        -(((xAB * C3652) / p + (C3576 * C3653) / C3583) * C3606) / C3607;
    const double C1385 =
        -(((yAB * C3652) / p + (C3587 * C3653) / C3583) * C3606) / C3607;
    const double C1781 =
        -(((zAB * C3652) / p + (C3589 * C3653) / C3583) * C3606) / C3607;
    const double C3591 = C2525 * C2224;
    const double C2541 =
        C3642 - (C2525 * C3573) / p - C3643 - (C2636 * C3601) / C2242;
    const double C2584 = -((C2525 * C3586) / p + (C2636 * C3608) / C2242);
    const double C2599 = -((C2525 * C3588) / p + (C2636 * C3610) / C2242);
    const double C3595 = C2975 * C2224;
    const double C2990 = -((C2975 * C3573) / p + (C3086 * C3601) / C2242);
    const double C3034 =
        C3642 - (C2975 * C3586) / p - C3643 - (C3086 * C3608) / C2242;
    const double C3050 = -((C2975 * C3588) / p + (C3086 * C3610) / C2242);
    const double C3597 = C3425 * C2224;
    const double C3440 = -((C3425 * C3573) / p + (C3534 * C3601) / C2242);
    const double C3483 = -((C3425 * C3586) / p + (C3534 * C3608) / C2242);
    const double C3498 =
        C3642 - (C3425 * C3588) / p - C3643 - (C3534 * C3610) / C2242;
    const double C3577 = C2228 * C2224;
    const double C2245 =
        C3638 - (C2228 * C3573) / p - C3639 - (C2525 * C3601) / C2242;
    const double C2298 = -((C2228 * C3586) / p + (C2525 * C3608) / C2242);
    const double C2328 = -((C2228 * C3588) / p + (C2525 * C3610) / C2242);
    const double C3594 = C2687 * C2224;
    const double C2702 = -((C2687 * C3573) / p + (C2975 * C3601) / C2242);
    const double C2753 =
        C3638 - (C2687 * C3586) / p - C3639 - (C2975 * C3608) / C2242;
    const double C2782 = -((C2687 * C3588) / p + (C2975 * C3610) / C2242);
    const double C3596 = C3137 * C2224;
    const double C3152 = -((C3137 * C3573) / p + (C3425 * C3601) / C2242);
    const double C3203 = -((C3137 * C3586) / p + (C3425 * C3608) / C2242);
    const double C3232 =
        C3638 - (C3137 * C3588) / p - C3639 - (C3425 * C3610) / C2242;
    const double C965 =
        C3622 - (C982 * C3573) / p - C3623 - (C2228 * C3601) / C2242;
    const double C1058 = -((C982 * C3586) / p + (C2228 * C3608) / C2242);
    const double C1104 = -((C982 * C3588) / p + (C2228 * C3610) / C2242);
    const double C1369 = -((C1385 * C3573) / p + (C2687 * C3601) / C2242);
    const double C1460 =
        C3622 - (C1385 * C3586) / p - C3623 - (C2687 * C3608) / C2242;
    const double C1505 = -((C1385 * C3588) / p + (C2687 * C3610) / C2242);
    const double C1765 = -((C1781 * C3573) / p + (C3137 * C3601) / C2242);
    const double C1856 = -((C1781 * C3586) / p + (C3137 * C3608) / C2242);
    const double C1901 =
        C3622 - (C1781 * C3588) / p - C3623 - (C3137 * C3610) / C2242;
    const double C3615 = C3591 / C2242;
    const double C3618 = C3595 / C2242;
    const double C3621 = C3597 / C2242;
    const double C3602 = C3577 / C2242;
    const double C2374 = -((C2328 * C3586) / p + (C2599 * C3608) / C2242);
    const double C3617 = C3594 / C2242;
    const double C2826 =
        C3647 - (C2782 * C3586) / p - C3648 - (C3050 * C3608) / C2242;
    const double C3620 = C3596 / C2242;
    const double C3276 = -((C3232 * C3586) / p + (C3498 * C3608) / C2242);
    const double C1012 =
        C3629 - (C1058 * C3573) / p - C3630 - (C2298 * C3601) / C2242;
    const double C1042 =
        C3631 - (C1104 * C3573) / p - C3632 - (C2328 * C3601) / C2242;
    const double C1177 = -((C1104 * C3586) / p + (C2328 * C3608) / C2242);
    const double C1415 = -((C1460 * C3573) / p + (C2753 * C3601) / C2242);
    const double C1445 = -((C1505 * C3573) / p + (C2782 * C3601) / C2242);
    const double C1577 =
        C3631 - (C1505 * C3586) / p - C3632 - (C2782 * C3608) / C2242;
    const double C1811 = -((C1856 * C3573) / p + (C3203 * C3601) / C2242);
    const double C1841 = -((C1901 * C3573) / p + (C3232 * C3601) / C2242);
    const double C1973 = -((C1901 * C3586) / p + (C3232 * C3608) / C2242);
    const double C3640 = C2228 - C3615;
    const double C3646 = C2687 - C3618;
    const double C3650 = C3137 - C3621;
    const double C3624 = C982 - C3602;
    const double C3645 = C1385 - C3617;
    const double C3649 = C1781 - C3620;
    const double C1088 = C3598 * C1234 - (C1177 * C3573) / p -
                         (C2370 * C3574) / C3600 - (C2374 * C3601) / C2242;
    const double C1490 = -((C1577 * C3573) / p + (C2826 * C3601) / C2242);
    const double C1886 = -((C1973 * C3573) / p + (C3276 * C3601) / C2242);
    const double C3656 = C3640 / C3578;
    const double C3662 = C3646 / C3578;
    const double C3664 = C3650 / C3578;
    const double C3651 = C3624 / C3578;
    const double C3661 = C3645 / C3578;
    const double C3663 = C3649 / C3578;
    const double C2261 = C3598 * C2240 - (C2245 * C3573) / p -
                         (C2537 * C3574) / C3600 - (C2541 * C3601) / C2242 +
                         C3656;
    const double C2358 =
        C3656 - ((C2298 * C3586) / p + (C2584 * C3608) / C2242);
    const double C2404 =
        C3656 - ((C2328 * C3588) / p + (C2599 * C3610) / C2242);
    const double C2717 =
        C3662 - ((C2702 * C3573) / p + (C2990 * C3601) / C2242);
    const double C2811 = C3598 * C2294 - (C2753 * C3586) / p -
                         (C3029 * C3574) / C3600 - (C3034 * C3608) / C2242 +
                         C3662;
    const double C2855 =
        C3662 - ((C2782 * C3588) / p + (C3050 * C3610) / C2242);
    const double C3167 =
        C3664 - ((C3152 * C3573) / p + (C3440 * C3601) / C2242);
    const double C3261 =
        C3664 - ((C3203 * C3586) / p + (C3483 * C3608) / C2242);
    const double C3305 =
        C3647 - (C3232 * C3588) / p - C3648 - (C3498 * C3610) / C2242 + C3664;
    const double C966 = C3598 * C978 - (C965 * C3573) / p -
                        (C2240 * C3574) / C3600 - (C2245 * C3601) / C2242 +
                        C3651;
    const double C1162 =
        C3651 - ((C1058 * C3586) / p + (C2298 * C3608) / C2242);
    const double C1309 =
        C3651 - ((C1104 * C3588) / p + (C2328 * C3610) / C2242);
    const double C1370 =
        C3661 - ((C1369 * C3573) / p + (C2702 * C3601) / C2242);
    const double C1562 =
        C3629 - (C1460 * C3586) / p - C3630 - (C2753 * C3608) / C2242 + C3661;
    const double C1706 =
        C3661 - ((C1505 * C3588) / p + (C2782 * C3610) / C2242);
    const double C1766 =
        C3663 - ((C1765 * C3573) / p + (C3152 * C3601) / C2242);
    const double C1958 =
        C3663 - ((C1856 * C3586) / p + (C3203 * C3608) / C2242);
    const double C2102 =
        C3631 - (C1901 * C3588) / p - C3632 - (C3232 * C3610) / C2242 + C3663;
    const double C967 = C3625 - (C966 * C3573) / p - C3626 -
                        (C2261 * C3601) / C2242 +
                        (C965 - (C2245 * C2224) / C2242) / p;
    const double C997 = -((C966 * C3586) / p + (C2261 * C3608) / C2242);
    const double C1027 = -((C966 * C3588) / p + (C2261 * C3610) / C2242);
    const double C1073 =
        C3633 - (C1162 * C3573) / p - C3634 - (C2358 * C3601) / C2242;
    const double C1207 = (C1058 - (C2298 * C2224) / C2242) / p -
                         ((C1162 * C3586) / p + (C2358 * C3608) / C2242);
    const double C1222 = -((C1162 * C3588) / p + (C2358 * C3610) / C2242);
    const double C1133 =
        C3635 - (C1309 * C3573) / p - C3636 - (C2404 * C3601) / C2242;
    const double C1266 = -((C1309 * C3586) / p + (C2404 * C3608) / C2242);
    const double C1353 = (C1104 - (C2328 * C2224) / C2242) / p -
                         ((C1309 * C3588) / p + (C2404 * C3610) / C2242);
    const double C1371 = (C1369 - (C2702 * C2224) / C2242) / p -
                         ((C1370 * C3573) / p + (C2717 * C3601) / C2242);
    const double C1400 =
        C3625 - (C1370 * C3586) / p - C3626 - (C2717 * C3608) / C2242;
    const double C1430 = -((C1370 * C3588) / p + (C2717 * C3610) / C2242);
    const double C1475 = -((C1562 * C3573) / p + (C2811 * C3601) / C2242);
    const double C1606 = C3633 - (C1562 * C3586) / p - C3634 -
                         (C2811 * C3608) / C2242 +
                         (C1460 - (C2753 * C2224) / C2242) / p;
    const double C1621 = -((C1562 * C3588) / p + (C2811 * C3610) / C2242);
    const double C1534 = -((C1706 * C3573) / p + (C2855 * C3601) / C2242);
    const double C1664 =
        C3635 - (C1706 * C3586) / p - C3636 - (C2855 * C3608) / C2242;
    const double C1749 = (C1505 - (C2782 * C2224) / C2242) / p -
                         ((C1706 * C3588) / p + (C2855 * C3610) / C2242);
    const double C1767 = (C1765 - (C3152 * C2224) / C2242) / p -
                         ((C1766 * C3573) / p + (C3167 * C3601) / C2242);
    const double C1796 = -((C1766 * C3586) / p + (C3167 * C3608) / C2242);
    const double C1826 =
        C3625 - (C1766 * C3588) / p - C3626 - (C3167 * C3610) / C2242;
    const double C1871 = -((C1958 * C3573) / p + (C3261 * C3601) / C2242);
    const double C2002 = (C1856 - (C3203 * C2224) / C2242) / p -
                         ((C1958 * C3586) / p + (C3261 * C3608) / C2242);
    const double C2017 =
        C3633 - (C1958 * C3588) / p - C3634 - (C3261 * C3610) / C2242;
    const double C1930 = -((C2102 * C3573) / p + (C3305 * C3601) / C2242);
    const double C2060 = -((C2102 * C3586) / p + (C3305 * C3608) / C2242);
    const double C2145 = C3635 - (C2102 * C3588) / p - C3636 -
                         (C3305 * C3610) / C2242 +
                         (C1901 - (C3232 * C2224) / C2242) / p;
    const double C2164 = C1266 * p;
    const double C2163 = C1222 * p;
    const double C2162 = C1177 * p;
    const double C2161 = C1133 * p;
    const double C2160 = C1088 * p;
    const double C2159 = C1073 * p;
    const double C2158 = C1042 * p;
    const double C2157 = C1027 * p;
    const double C2156 = de * zCD;
    const double C2155 = be * zAB;
    const double C2154 = C1012 * p;
    const double C2153 = C997 * p;
    const double C2152 = de * yCD;
    const double C2151 = be * yAB;
    const double C2150 = 2 * q;
    const double C2149 = de * xCD;
    const double C2148 = be * xAB;
    const double C2189 = C1664 * p;
    const double C2188 = C1621 * p;
    const double C2187 = C1577 * p;
    const double C2186 = C1534 * p;
    const double C2184 = C1490 * p;
    const double C2183 = C1475 * p;
    const double C2180 = C1445 * p;
    const double C2179 = C1430 * p;
    const double C2178 = C1415 * p;
    const double C2177 = C1400 * p;
    const double C2207 = C2060 * p;
    const double C2206 = C2017 * p;
    const double C2205 = C1973 * p;
    const double C2204 = C1930 * p;
    const double C2202 = C1886 * p;
    const double C2201 = C1871 * p;
    const double C2198 = C1841 * p;
    const double C2197 = C1826 * p;
    const double C2196 = C1811 * p;
    const double C2195 = C1796 * p;
    const double C2168 = C2155 + C2156;
    const double C2167 = C2151 + C2152;
    const double C2171 = C1104 / C2150;
    const double C2170 = C965 / C2150;
    const double C2169 = C1058 / C2150;
    const double C2166 = C982 / C2150;
    const double C2185 = C1505 / C2150;
    const double C2182 = C1369 / C2150;
    const double C2181 = C1460 / C2150;
    const double C2176 = C1385 / C2150;
    const double C2203 = C1901 / C2150;
    const double C2200 = C1765 / C2150;
    const double C2199 = C1856 / C2150;
    const double C2194 = C1781 / C2150;
    const double C2165 = C2148 + C2149;
    const double C258 = -(C966 * C2168 + C2157) / q;
    const double C259 = -(C965 * C2168 + C2158) / q;
    const double C286 = -(C1012 * C2168 + C2160) / q;
    const double C343 = -(C1058 * C2168 + C2162) / q;
    const double C367 = -(C1162 * C2168 + C2163) / q;
    const double C472 = C1104 / q - (C1309 * C2168) / q - (C1353 * p) / q;
    const double C498 = -(C1370 * C2168 + C2179) / q;
    const double C499 = -(C1369 * C2168 + C2180) / q;
    const double C526 = -(C1415 * C2168 + C2184) / q;
    const double C580 = -(C1460 * C2168 + C2187) / q;
    const double C604 = -(C1562 * C2168 + C2188) / q;
    const double C706 = C1505 / q - (C1706 * C2168) / q - (C1749 * p) / q;
    const double C732 = -(C961 * be + C1766 * C2168 + C2197) / q;
    const double C733 = -(C978 * be + C1765 * C2168 + C2198) / q;
    const double C760 = -(C1054 * be + C1811 * C2168 + C2202) / q;
    const double C814 = -(C1145 * be + C1856 * C2168 + C2205) / q;
    const double C838 = -(C1189 * be + C1958 * C2168 + C2206) / q;
    const double C940 =
        C1901 / q - (C1321 * be + C2102 * C2168) / q - (C2145 * p) / q;
    const double C248 = -(C966 * C2167 + C2153) / q;
    const double C249 = -(C965 * C2167 + C2154) / q;
    const double C304 = -(C1042 * C2167 + C2160) / q;
    const double C359 = C1058 / q - (C1162 * C2167) / q - (C1207 * p) / q;
    const double C414 = -(C1104 * C2167 + C2162) / q;
    const double C464 = -(C1309 * C2167 + C2164) / q;
    const double C489 = -(C961 * be + C1370 * C2167 + C2177) / q;
    const double C490 = -(C978 * be + C1369 * C2167 + C2178) / q;
    const double C544 = -(C1100 * be + C1445 * C2167 + C2184) / q;
    const double C596 =
        C1460 / q - (C1189 * be + C1562 * C2167) / q - (C1606 * p) / q;
    const double C649 = -(C1278 * be + C1505 * C2167 + C2187) / q;
    const double C698 = -(C1321 * be + C1706 * C2167 + C2189) / q;
    const double C723 = -(C1766 * C2167 + C2195) / q;
    const double C724 = -(C1765 * C2167 + C2196) / q;
    const double C778 = -(C1841 * C2167 + C2202) / q;
    const double C830 = C1856 / q - (C1958 * C2167) / q - (C2002 * p) / q;
    const double C883 = -(C1901 * C2167 + C2205) / q;
    const double C932 = -(C2102 * C2167 + C2207) / q;
    const double C385 = C2171 - (C1177 * C2167) / q - C2163 / q;
    const double C277 = C2170 - (C1012 * C2167) / q - C2159 / q;
    const double C313 = C2170 - (C1042 * C2168) / q - C2161 / q;
    const double C394 = C2169 - (C1177 * C2168) / q - C2164 / q;
    const double C333 = C2166 - (C1058 * C2167) / q - (C1162 * p) / q;
    const double C424 = C2166 - (C1104 * C2168) / q - (C1309 * p) / q;
    const double C622 = C2185 - (C1234 * be + C1577 * C2167) / q - C2188 / q;
    const double C517 = C2182 - (C1054 * be + C1415 * C2167) / q - C2183 / q;
    const double C553 = C2182 - (C1445 * C2168) / q - C2186 / q;
    const double C631 = C2181 - (C1577 * C2168) / q - C2189 / q;
    const double C571 =
        C2176 - (C1145 * be + C1460 * C2167) / q - (C1562 * p) / q;
    const double C658 = C2176 - (C1505 * C2168) / q - (C1706 * p) / q;
    const double C856 = C2203 - (C1973 * C2167) / q - C2206 / q;
    const double C751 = C2200 - (C1811 * C2167) / q - C2201 / q;
    const double C787 = C2200 - (C1100 * be + C1841 * C2168) / q - C2204 / q;
    const double C865 = C2199 - (C1234 * be + C1973 * C2168) / q - C2207 / q;
    const double C805 = C2194 - (C1856 * C2167) / q - (C1958 * p) / q;
    const double C892 =
        C2194 - (C1278 * be + C1901 * C2168) / q - (C2102 * p) / q;
    const double C238 =
        C965 / q - (C961 * be + C966 * C2165) / q - (C967 * p) / q;
    const double C239 = C2166 - (C978 * be + C965 * C2165) / q - (C966 * p) / q;
    const double C268 = C2169 - (C1054 * be + C1012 * C2165) / q - C2153 / q;
    const double C295 = C2171 - (C1100 * be + C1042 * C2165) / q - C2157 / q;
    const double C323 = -(C1145 * be + C1058 * C2165 + C2154) / q;
    const double C351 = -(C1189 * be + C1162 * C2165 + C2159) / q;
    const double C376 = -(C1234 * be + C1177 * C2165 + C2160) / q;
    const double C404 = -(C1278 * be + C1104 * C2165 + C2158) / q;
    const double C456 = -(C1321 * be + C1309 * C2165 + C2161) / q;
    const double C480 = C1369 / q - (C1370 * C2165) / q - (C1371 * p) / q;
    const double C481 = C2176 - (C1369 * C2165) / q - (C1370 * p) / q;
    const double C508 = C2181 - (C1415 * C2165) / q - C2177 / q;
    const double C535 = C2185 - (C1445 * C2165) / q - C2179 / q;
    const double C562 = -(C1460 * C2165 + C2178) / q;
    const double C588 = -(C1562 * C2165 + C2183) / q;
    const double C613 = -(C1577 * C2165 + C2184) / q;
    const double C640 = -(C1505 * C2165 + C2180) / q;
    const double C690 = -(C1706 * C2165 + C2186) / q;
    const double C714 = C1765 / q - (C1766 * C2165) / q - (C1767 * p) / q;
    const double C715 = C2194 - (C1765 * C2165) / q - (C1766 * p) / q;
    const double C742 = C2199 - (C1811 * C2165) / q - C2195 / q;
    const double C769 = C2203 - (C1841 * C2165) / q - C2197 / q;
    const double C796 = -(C1856 * C2165 + C2196) / q;
    const double C822 = -(C1958 * C2165 + C2201) / q;
    const double C847 = -(C1973 * C2165 + C2202) / q;
    const double C874 = -(C1901 * C2165 + C2198) / q;
    const double C924 = -(C2102 * C2165 + C2204) / q;
    const double C40 = C238 + C235 + xAB * C239;
    const double C49 = C248 + C245 + xAB * C249;
    const double C56 = C258 + C255 + xAB * C259;
    const double C63 = C268 + yAB * C239;
    const double C70 = C277 + yAB * C249;
    const double C77 = C286 + yAB * C259;
    const double C84 = C295 + zAB * C239;
    const double C91 = C304 + zAB * C249;
    const double C98 = C313 + zAB * C259;
    const double C105 = C268 + C320 + xAB * C323;
    const double C112 = C277 + C330 + xAB * C333;
    const double C119 = C286 + C340 + xAB * C343;
    const double C126 = C351 + yAB * C323;
    const double C133 = C359 + yAB * C333;
    const double C140 = C367 + yAB * C343;
    const double C147 = C376 + zAB * C323;
    const double C154 = C385 + zAB * C333;
    const double C161 = C394 + zAB * C343;
    const double C168 = C295 + C401 + xAB * C404;
    const double C175 = C304 + C411 + xAB * C414;
    const double C182 = C313 + C421 + xAB * C424;
    const double C189 = C376 + yAB * C404;
    const double C196 = C385 + yAB * C414;
    const double C203 = C394 + yAB * C424;
    const double C210 = C456 + zAB * C404;
    const double C217 = C464 + zAB * C414;
    const double C224 = C472 + zAB * C424;
    const double C44 = C480 + xAB * C481;
    const double C51 = C489 + xAB * C490;
    const double C58 = C498 + xAB * C499;
    const double C65 = C508 + C235 + yAB * C481;
    const double C72 = C517 + C245 + yAB * C490;
    const double C79 = C526 + C255 + yAB * C499;
    const double C86 = C535 + zAB * C481;
    const double C93 = C544 + zAB * C490;
    const double C100 = C553 + zAB * C499;
    const double C107 = C508 + xAB * C562;
    const double C114 = C517 + xAB * C571;
    const double C121 = C526 + xAB * C580;
    const double C128 = C588 + C320 + yAB * C562;
    const double C135 = C596 + C330 + yAB * C571;
    const double C142 = C604 + C340 + yAB * C580;
    const double C149 = C613 + zAB * C562;
    const double C156 = C622 + zAB * C571;
    const double C163 = C631 + zAB * C580;
    const double C170 = C535 + xAB * C640;
    const double C177 = C544 + xAB * C649;
    const double C184 = C553 + xAB * C658;
    const double C191 = C613 + C401 + yAB * C640;
    const double C198 = C622 + C411 + yAB * C649;
    const double C205 = C631 + C421 + yAB * C658;
    const double C212 = C690 + zAB * C640;
    const double C219 = C698 + zAB * C649;
    const double C226 = C706 + zAB * C658;
    const double C46 = C714 + xAB * C715;
    const double C53 = C723 + xAB * C724;
    const double C60 = C732 + xAB * C733;
    const double C67 = C742 + yAB * C715;
    const double C74 = C751 + yAB * C724;
    const double C81 = C760 + yAB * C733;
    const double C88 = C769 + C235 + zAB * C715;
    const double C95 = C778 + C245 + zAB * C724;
    const double C102 = C787 + C255 + zAB * C733;
    const double C109 = C742 + xAB * C796;
    const double C116 = C751 + xAB * C805;
    const double C123 = C760 + xAB * C814;
    const double C130 = C822 + yAB * C796;
    const double C137 = C830 + yAB * C805;
    const double C144 = C838 + yAB * C814;
    const double C151 = C847 + C320 + zAB * C796;
    const double C158 = C856 + C330 + zAB * C805;
    const double C165 = C865 + C340 + zAB * C814;
    const double C172 = C769 + xAB * C874;
    const double C179 = C778 + xAB * C883;
    const double C186 = C787 + xAB * C892;
    const double C193 = C847 + yAB * C874;
    const double C200 = C856 + yAB * C883;
    const double C207 = C865 + yAB * C892;
    const double C214 = C924 + C401 + zAB * C874;
    const double C221 = C932 + C411 + zAB * C883;
    const double C228 = C940 + C421 + zAB * C892;
    gx[0] += C40;
    gy[0] += C44;
    gz[0] += C46;
    gx[1] += C49;
    gy[1] += C51;
    gz[1] += C53;
    gx[2] += C56;
    gy[2] += C58;
    gz[2] += C60;
    gx[3] += C63;
    gy[3] += C65;
    gz[3] += C67;
    gx[4] += C70;
    gy[4] += C72;
    gz[4] += C74;
    gx[5] += C77;
    gy[5] += C79;
    gz[5] += C81;
    gx[6] += C84;
    gy[6] += C86;
    gz[6] += C88;
    gx[7] += C91;
    gy[7] += C93;
    gz[7] += C95;
    gx[8] += C98;
    gy[8] += C100;
    gz[8] += C102;
    gx[9] += C105;
    gy[9] += C107;
    gz[9] += C109;
    gx[10] += C112;
    gy[10] += C114;
    gz[10] += C116;
    gx[11] += C119;
    gy[11] += C121;
    gz[11] += C123;
    gx[12] += C126;
    gy[12] += C128;
    gz[12] += C130;
    gx[13] += C133;
    gy[13] += C135;
    gz[13] += C137;
    gx[14] += C140;
    gy[14] += C142;
    gz[14] += C144;
    gx[15] += C147;
    gy[15] += C149;
    gz[15] += C151;
    gx[16] += C154;
    gy[16] += C156;
    gz[16] += C158;
    gx[17] += C161;
    gy[17] += C163;
    gz[17] += C165;
    gx[18] += C168;
    gy[18] += C170;
    gz[18] += C172;
    gx[19] += C175;
    gy[19] += C177;
    gz[19] += C179;
    gx[20] += C182;
    gy[20] += C184;
    gz[20] += C186;
    gx[21] += C189;
    gy[21] += C191;
    gz[21] += C193;
    gx[22] += C196;
    gy[22] += C198;
    gz[22] += C200;
    gx[23] += C203;
    gy[23] += C205;
    gz[23] += C207;
    gx[24] += C210;
    gy[24] += C212;
    gz[24] += C214;
    gx[25] += C217;
    gy[25] += C219;
    gz[25] += C221;
    gx[26] += C224;
    gy[26] += C226;
    gz[26] += C228;
}
