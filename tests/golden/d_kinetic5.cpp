/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */

#include "gto_d1_kit/gto_d1.hpp"
#include <cmath>

namespace {
    static const double Pi = M_PI;
}

void kinetic_gradient_11(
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
    double C1605 = ae+be;
    double C1719 = ae*zAB;
    double C1611 = be*zAB;
    double C1690 = ae*yAB;
    double C1610 = be*yAB;
    double C1609 = std::pow(ae , 2);
    double C1608 = ae*xAB;
    double C1607 = be*xAB;
    double cnst0 = 1/2.0;
    double cnst1 = 1/C1605;
    double cnst2 = 1/ ( std::pow(C1605 , 2) ) ;
    double C1630 = 1/ ( 2.*C1605 ) ;
    double C1631 = std::sqrt( ( Pi*cnst1 ) );
    double C1806 = C1631*C1611;
    double C1642 = C1631*C1630;
    double C1640 = C1631*C1607;
    double C1753 = C1608*C1631;
    double C1695 = C1631*C1690;
    double C1724 = C1631*C1719;
    double cnst4 = C1631*C1631;
    double C1747 = C1753*cnst1;
    double C1689 = C1695*cnst1;
    double C1718 = C1724*cnst1;
    double C1603 = - ( C1806*cnst1 ) ;
    double C1598 = - ( C1640*cnst1 ) ;
    double C1763 = 2* ( ae*C1640 ) ;
    double C1601 = - (  ( C1631*C1610 ) *cnst1 ) ;
    double cnst8 = C1631*C1747;
    double cnst9 = C1631*C1689;
    double C1706 = 2* ( be*C1695 ) ;
    double cnst10 = C1718*C1631;
    double C1735 = 2* ( be*C1724 ) ;
    double C1761 =  ( 2.* ( ae*C1631 )  ) *C1630;
    double C1613 = ae*C1603;
    double cnst11 = C1603*C1631;
    double C1834 = C1642- (  ( C1719*C1806 ) *cnst2 ) ;
    double C1606 = ae*C1598;
    double cnst14 = C1631*C1598;
    double C1612 = ae*C1601;
    double cnst16 = C1631*C1601;
    double C1664 = C1642- (  ( C1753*C1607 ) *cnst2 ) ;
    double C1789 = C1642- (  ( C1695*C1610 ) *cnst2 ) ;
    double C1737 =  ( - ( 2* ( be*C1631 )  )  ) *C1630;
    double C1625 = 2*C1613;
    double cnst17 = C1834*C1631;
    double C1620 = 2*C1606;
    double C1624 = 2*C1612;
    double cnst18 = C1631*C1664;
    double cnst19 = C1631*C1789;
    double C1668 =  ( ae- ( 2* ( C1609* (  ( std::pow( ( C1611*cnst1 )  , 2) ) +C1630 )  )  )  ) *C1631;
    double C1666 =  ( ae- ( 2* ( C1609* (  ( std::pow( ( C1610*cnst1 )  , 2) ) +C1630 )  )  )  ) *C1631;
    double C1670 =  ( ae- ( 2* ( C1609* (  ( std::pow( ( C1607*cnst1 )  , 2) ) +C1630 )  )  )  ) *C1631;
    double C1884 = C1737- (  ( 2* ( C1613*C1611 )  ) *cnst1 ) ;
    double C1739 =  (  ( 2* ( C1613*C1719 )  ) *cnst1 ) +C1761;
    double C1643 = C1737- (  ( 2* ( C1606*C1607 )  ) *cnst1 ) ;
    double C1764 =  (  ( 2* ( C1606*C1608 )  ) *cnst1 ) +C1761;
    double C1711 = C1737- (  ( 2* ( C1612*C1610 )  ) *cnst1 ) ;
    double C1710 =  (  ( 2* ( C1612*C1690 )  ) *cnst1 ) +C1761;
    double C1743 =  (  ( C1668*C1719 ) *cnst1 ) + (  ( ae*C1735 ) *cnst2 ) ;
    double C1813 =  (  ( be* ( -C1735 )  ) *cnst2 ) - (  ( C1668*C1611 ) *cnst1 ) ;
    double C1714 =  (  ( C1666*C1690 ) *cnst1 ) + (  ( ae*C1706 ) *cnst2 ) ;
    double C1769 =  (  ( be* ( -C1706 )  ) *cnst2 ) - (  ( C1666*C1610 ) *cnst1 ) ;
    double C1680 =  (  ( be* ( -C1763 )  ) *cnst2 ) - (  ( C1670*C1607 ) *cnst1 ) ;
    double C1770 =  (  ( C1670*C1608 ) *cnst1 ) + (  ( ae*C1763 ) *cnst2 ) ;
    double C1896 = ae*C1884;
    double C1652 = ae*C1643;
    double C1713 = ae*C1711;
    double cnst57 =  ( C1620*C1601 ) *C1743;
    double C1888 = 2*C1896;
    double C1881 = 2*C1652;
    double C1886 = 2*C1713;
    double cnst81 =  ( C1620*C1714 ) *C1603;
    double cnst86 =  ( C1680*C1624 ) *C1718;
    double C1835 =  (  ( C1884*C1719 ) *cnst1 ) + (  ( 4.*C1613 ) *C1630 ) ;
    double C1665 =  (  ( C1643*C1608 ) *cnst1 ) + (  ( 4.*C1606 ) *C1630 ) ;
    double C1790 =  (  ( C1711*C1690 ) *cnst1 ) + (  ( 4.*C1612 ) *C1630 ) ;
    double C1845 =  (  (  ( C1813*C1719 ) *cnst1 ) + ( C1668*C1630 )  ) + (  ( 2* (  ( be*C1834 ) *ae )  ) *cnst1 ) ;
    double C1800 =  (  (  ( C1769*C1690 ) *cnst1 ) + ( C1666*C1630 )  ) + (  ( 2* (  ( be*C1789 ) *ae )  ) *cnst1 ) ;
    double C1685 =  (  (  ( C1680*C1608 ) *cnst1 ) + ( C1670*C1630 )  ) + (  ( 2* (  ( be*C1664 ) *ae )  ) *cnst1 ) ;
    double C1938 = ae* (  (  ( - ( 4* ( be*C1625 )  )  ) *C1630 ) - (  ( 2* ( C1896*C1611 )  ) *cnst1 )  ) ;
    double C1933 =  ( - ( 6* ( be*C1888 )  )  ) *C1630;
    double C1679 = ae* (  (  ( - ( 4* ( be*C1620 )  )  ) *C1630 ) - (  ( 2* ( C1652*C1607 )  ) *cnst1 )  ) ;
    double C1927 =  ( - ( 6* ( be*C1881 )  )  ) *C1630;
    double C1798 = ae* (  (  ( - ( 4* ( be*C1624 )  )  ) *C1630 ) - (  ( 2* ( C1713*C1610 )  ) *cnst1 )  ) ;
    double C1932 =  ( - ( 6* ( be*C1886 )  )  ) *C1630;
    double cnst116 = 2*C1938;
    double cnst118 = 2*C1679;
    double cnst120 = 2*C1798;
    double C1939 = -cnst116;
    double C1892 = -cnst118;
    double C1883 = -cnst120;
    double C1918 =  ( 2* ( C1938*C1611 )  ) *cnst1;
    double C1908 =  ( 2* ( C1679*C1607 )  ) *cnst1;
    double C1916 =  ( 2* ( C1798*C1610 )  ) *cnst1;
    double C1937 = C1918-C1933;
    double C1930 =  (  ( 2* ( C1938*C1719 )  ) *cnst1 ) + (  ( 6.* ( ae*C1888 )  ) *C1630 ) ;
    double C1931 =  (  ( 2* ( C1679*C1608 )  ) *cnst1 ) + (  ( 6.* ( ae*C1881 )  ) *C1630 ) ;
    double C1935 = C1908-C1927;
    double C1936 = C1916-C1932;
    double C1929 =  (  ( 2* ( C1798*C1690 )  ) *cnst1 ) + (  ( 6.* ( ae*C1886 )  ) *C1630 ) ;
    double gz100100 =  (  (  ( C1685*C1631 ) *C1625 ) + (  ( C1664*C1666 ) *C1625 )  ) + (  ( cnst18*C1939 ) *cnst0 ) ;
    double gz010010 =  (  (  ( C1670*C1789 ) *C1625 ) + (  ( C1631*C1800 ) *C1625 )  ) + (  ( cnst19*C1939 ) *cnst0 ) ;
    gz[(Ai + 0) * matrix_size + Bi + 0] += cc*gz100100;
    const double res0 = cc* (  ( cnst86+cnst81 ) + (  (  ( C1598*C1689 ) *C1939 ) *cnst0 )  ) ;
    gz[(Ai + 0) * matrix_size + Bi + 1] += res0;
    gz[(Ai + 1) * matrix_size + Bi + 0] += res0;
    gz[(Ai + 1) * matrix_size + Bi + 1] += cc*gz010010;
    double gx010010 =  (  (  ( cnst19*C1892 ) *cnst0 ) + (  ( C1620*C1800 ) *C1631 )  ) + (  ( C1620*C1789 ) *C1668 ) ;
    double gx001001 =  (  (  ( cnst17*C1892 ) *cnst0 ) + (  ( C1620*C1666 ) *C1834 )  ) + (  ( C1620*C1631 ) *C1845 ) ;
    double gy100100 =  (  (  ( C1685*C1624 ) *C1631 ) + (  ( cnst18*C1883 ) *cnst0 )  ) + (  ( C1664*C1624 ) *C1668 ) ;
    double gy001001 =  (  (  ( C1670*C1624 ) *C1834 ) + (  ( cnst17*C1883 ) *cnst0 )  ) + (  ( C1631*C1624 ) *C1845 ) ;
    double gz001100 =  (  (  ( C1770*C1631 ) *C1884 ) + (  ( C1747*C1666 ) *C1884 )  ) + (  ( cnst8*C1937 ) *cnst0 ) ;
    double gz001010 =  (  (  ( C1670*C1689 ) *C1884 ) + (  ( C1631*C1714 ) *C1884 )  ) + (  ( cnst9*C1937 ) *cnst0 ) ;
    double cnst187 =  (  (  ( C1933-C1918 ) *C1719 ) *cnst1 ) + (  ( cnst116+ ( 6*C1938 )  ) *C1630 ) ;
    double gz100001 =  (  (  ( C1680*C1631 ) *C1739 ) + (  ( C1598*C1666 ) *C1739 )  ) - (  ( cnst14*C1930 ) *cnst0 ) ;
    double gz010001 =  (  (  ( C1670*C1601 ) *C1739 ) + (  ( C1631*C1769 ) *C1739 )  ) - (  ( cnst16*C1930 ) *cnst0 ) ;
    gx[(Ai + 1) * matrix_size + Bi + 1] += cc*gx010010;
    const double res1 = cc* (  (  (  (  ( C1603*C1689 ) *C1892 ) *cnst0 ) +cnst81 ) +cnst57 ) ;
    gx[(Ai + 1) * matrix_size + Bi + 2] += res1;
    gx[(Ai + 2) * matrix_size + Bi + 1] += res1;
    gx[(Ai + 2) * matrix_size + Bi + 2] += cc*gx001001;
    double cnst192 =  (  (  ( C1927-C1908 ) *C1608 ) *cnst1 ) + (  ( cnst118+ ( 6*C1679 )  ) *C1630 ) ;
    double cnst195 =  (  (  ( C1932-C1916 ) *C1690 ) *cnst1 ) + (  ( cnst120+ ( 6*C1798 )  ) *C1630 ) ;
    gy[(Ai + 0) * matrix_size + Bi + 0] += cc*gy100100;
    const double res2 = cc* (  ( cnst86+ (  (  ( C1603*C1747 ) *C1883 ) *cnst0 )  ) +cnst57 ) ;
    gy[(Ai + 0) * matrix_size + Bi + 2] += res2;
    gy[(Ai + 2) * matrix_size + Bi + 0] += res2;
    gy[(Ai + 2) * matrix_size + Bi + 2] += cc*gy001001;
    gz[(Ai + 2) * matrix_size + Bi + 0] += cc*gz001100;
    gz[(Ai + 2) * matrix_size + Bi + 1] += cc*gz001010;
    gz[(Ai + 0) * matrix_size + Bi + 2] += cc*gz100001;
    gz[(Ai + 1) * matrix_size + Bi + 2] += cc*gz010001;
    double gx010100 =  (  (  ( C1764*C1769 ) *C1631 ) - (  ( cnst16*C1931 ) *cnst0 )  ) + (  ( C1764*C1601 ) *C1668 ) ;
    double gx001100 =  (  (  ( C1764*C1666 ) *C1603 ) - (  ( cnst11*C1931 ) *cnst0 )  ) + (  ( C1764*C1631 ) *C1813 ) ;
    double gx100010 =  (  (  ( cnst9*C1935 ) *cnst0 ) + (  ( C1643*C1714 ) *C1631 )  ) + (  ( C1643*C1689 ) *C1668 ) ;
    double gx100001 =  (  (  ( cnst10*C1935 ) *cnst0 ) + (  ( C1643*C1666 ) *C1718 )  ) + (  ( C1643*C1631 ) *C1743 ) ;
    double gy010100 =  (  (  ( C1770*C1711 ) *C1631 ) + (  ( cnst8*C1936 ) *cnst0 )  ) + (  ( C1747*C1711 ) *C1668 ) ;
    double gy010001 =  (  (  ( C1670*C1711 ) *C1718 ) + (  ( cnst10*C1936 ) *cnst0 )  ) + (  ( C1631*C1711 ) *C1743 ) ;
    double gy100010 =  (  (  ( C1680*C1710 ) *C1631 ) - (  ( cnst14*C1929 ) *cnst0 )  ) + (  ( C1598*C1710 ) *C1668 ) ;
    double gy001010 =  (  (  ( C1670*C1710 ) *C1603 ) - (  ( cnst11*C1929 ) *cnst0 )  ) + (  ( C1631*C1710 ) *C1813 ) ;
    gx[(Ai + 1) * matrix_size + Bi + 0] += cc*gx010100;
    gx[(Ai + 2) * matrix_size + Bi + 0] += cc*gx001100;
    gx[(Ai + 0) * matrix_size + Bi + 1] += cc*gx100010;
    gx[(Ai + 0) * matrix_size + Bi + 2] += cc*gx100001;
    gy[(Ai + 1) * matrix_size + Bi + 0] += cc*gy010100;
    gy[(Ai + 1) * matrix_size + Bi + 2] += cc*gy010001;
    gy[(Ai + 0) * matrix_size + Bi + 1] += cc*gy100010;
    gy[(Ai + 2) * matrix_size + Bi + 1] += cc*gy001010;
    double gz001001 =  (  (  ( C1670*C1631 ) *C1835 ) + (  ( C1631*C1666 ) *C1835 )  ) - (  ( cnst4*cnst187 ) *cnst0 ) ;
    double cnst204 =  (  ( C1665*C1666 ) *C1631 ) - (  ( cnst192* ( std::pow(C1631 , 2) )  ) *cnst0 ) ;
    gz[(Ai + 2) * matrix_size + Bi + 2] += cc*gz001001;
    double gy010010 =  (  (  ( C1670*C1790 ) *C1631 ) - (  ( cnst4*cnst195 ) *cnst0 )  ) + (  ( C1631*C1790 ) *C1668 ) ;
    gx[(Ai + 0) * matrix_size + Bi + 0] += cc* ( cnst204+ (  ( C1665*C1631 ) *C1668 )  ) ;
    gy[(Ai + 1) * matrix_size + Bi + 1] += cc*gy010010;
}
