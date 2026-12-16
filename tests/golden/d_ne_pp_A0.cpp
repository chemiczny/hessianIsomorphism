/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */

#include "gto_d1_kit/gto_d1.hpp"
#include <cmath>

namespace {
    static const double Pi = M_PI;
}

void vne_gradient_11_1(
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
double* const gx , 
double* const gy , 
double* const gz , 
std::size_t matrix_size , 
std::size_t Ai , 
std::size_t Bi ) 
{
    double C98 = ae+be;
    double C104 = ae*be;
    double C107 = zA-zB;
    double C106 = yA-yB;
    double C103 = xA-xB;
    double C102 = bs[0];
    double C105 = bs[1];
    double C110 = bs[2];
    double C111 = bs[3];
    double cnst0 = 1/C98;
    double C690 = be*C107;
    double C127 = C107*C104;
    double C687 = be*C106;
    double C125 = C106*C104;
    double C682 = be*C103;
    double C118 = C103*C104;
    double cnst1 = 1/ ( 2*C98 ) ;
    double C138 =  (  ( ae*zA ) + ( be*zB )  ) *cnst0;
    double C135 =  (  ( ae*yA ) + ( be*yB )  ) *cnst0;
    double C129 =  (  ( ae*xA ) + ( be*xB )  ) *cnst0;
    double cnst2 = 1/ ( 2* ( std::pow(C98 , 2) )  ) ;
    double C149 = C138-zC;
    double C321 = C138-zB;
    double C146 = C135-yC;
    double C249 = C135-yB;
    double C142 = C129-xC;
    double C140 = C129-xB;
    double C154 = ae*C149;
    double C153 = ae*C146;
    double C152 =  (  (  ( std::pow(C103 , 2) ) + ( std::pow(C106 , 2) )  ) + ( std::pow(C107 , 2) )  ) *C104;
    double C151 = ae*C142;
    double C169 = std::exp( ( - ( C152*cnst0 )  ) );
    double C669 = C169* ( 2.*Pi ) ;
    double C170 = C169* ( 4*Pi ) ;
    double C670 = C102*C669;
    double C694 = C105*C669;
    double C695 = C110*C669;
    double C176 =  (  (  ( C102*C127 ) *cnst0 ) + ( C105*C154 )  ) *C170;
    double C175 =  (  (  ( C105*C127 ) *cnst0 ) + ( C110*C154 )  ) *C170;
    double C174 =  (  (  ( C102*C125 ) *cnst0 ) + ( C105*C153 )  ) *C170;
    double C173 =  (  (  ( C105*C125 ) *cnst0 ) + ( C110*C153 )  ) *C170;
    double C172 =  (  (  ( C105*C118 ) *cnst0 ) + ( C110*C151 )  ) *C170;
    double C171 =  (  (  ( C102*C118 ) *cnst0 ) + ( C105*C151 )  ) *C170;
    double C770 =  (  (  ( C110*C127 ) *cnst0 ) + ( C111*C154 )  ) *C170;
    double C769 =  (  (  ( C110*C125 ) *cnst0 ) + ( C111*C153 )  ) *C170;
    double C768 =  (  (  ( C110*C118 ) *cnst0 ) + ( C111*C151 )  ) *C170;
    double C717 = C176*cnst2;
    double C713 = C174*cnst2;
    double C708 = C171*cnst2;
    double C117 =  (  ( C670*cnst0 ) *ae ) *cnst0;
    double C122 =  (  ( C694*cnst0 ) *ae ) *cnst0;
    double C740 =  (  ( C695*cnst0 ) *ae ) *cnst0;
    double C191 =  (  ( C142*C175 ) *cnst0 ) - (  ( C140*C176 ) *cnst0 ) ;
    double C263 =  (  ( C146*C175 ) *cnst0 ) - (  ( C249*C176 ) *cnst0 ) ;
    double C762 =  ( - ( C175*cnst0 )  ) *cnst1;
    double C190 =  (  ( C142*C173 ) *cnst0 ) - (  ( C140*C174 ) *cnst0 ) ;
    double C334 =  (  ( C149*C173 ) *cnst0 ) - (  ( C321*C174 ) *cnst0 ) ;
    double C760 =  ( - ( C173*cnst0 )  ) *cnst1;
    double C758 =  ( - ( C172*cnst0 )  ) *cnst1;
    double C261 =  (  ( C146*C172 ) *cnst0 ) - (  ( C249*C171 ) *cnst0 ) ;
    double C333 =  (  ( C149*C172 ) *cnst0 ) - (  ( C321*C171 ) *cnst0 ) ;
    double C790 =  (  ( C146*C770 ) *cnst0 ) - (  ( C249*C175 ) *cnst0 ) ;
    double C792 =  (  ( C149*C769 ) *cnst0 ) - (  ( C321*C173 ) *cnst0 ) ;
    double C791 =  (  ( C149*C768 ) *cnst0 ) - (  ( C321*C172 ) *cnst0 ) ;
    double C788 =  (  ( C146*C768 ) *cnst0 ) - (  ( C249*C172 ) *cnst0 ) ;
    double C805 =  ( C140*C263 ) - ( C142*C790 ) ;
    double C807 =  ( C140*C334 ) - ( C142*C792 ) ;
    double C809 =  ( C249*C333 ) - ( C146*C791 ) ;
    double C93 =  (  (  ( - (  ( C670*C682 ) *cnst0 )  ) *cnst0 ) - (  ( C142*C694 ) *cnst0 )  ) + (  ( C103*C670 ) *cnst0 ) ;
    double C193 =  (  ( C117- (  ( C140*C171 ) *cnst0 )  ) -C122 ) + (  ( C142*C172 ) *cnst0 ) ;
    double C265 =  (  ( C117- (  ( C249*C174 ) *cnst0 )  ) -C122 ) + (  ( C146*C173 ) *cnst0 ) ;
    double C337 =  (  ( C117- (  ( C321*C176 ) *cnst0 )  ) -C122 ) + (  ( C149*C175 ) *cnst0 ) ;
    double C246 =  (  (  ( - (  ( C670*C687 ) *cnst0 )  ) *cnst0 ) - (  ( C146*C694 ) *cnst0 )  ) + (  ( C106*C670 ) *cnst0 ) ;
    double C318 =  (  (  ( - (  ( C670*C690 ) *cnst0 )  ) *cnst0 ) - (  ( C149*C694 ) *cnst0 )  ) + (  ( C107*C670 ) *cnst0 ) ;
    double C793 =  (  ( C122- (  ( C321*C175 ) *cnst0 )  ) -C740 ) + (  ( C149*C770 ) *cnst0 ) ;
    double C789 =  (  ( C122- (  ( C249*C173 ) *cnst0 )  ) -C740 ) + (  ( C146*C769 ) *cnst0 ) ;
    double C96 =  (  (  ( - (  ( C694*C682 ) *cnst0 )  ) *cnst0 ) - (  ( C142*C695 ) *cnst0 )  ) + (  ( C103*C694 ) *cnst0 ) ;
    double C247 =  (  (  ( - (  ( C694*C687 ) *cnst0 )  ) *cnst0 ) - (  ( C146*C695 ) *cnst0 )  ) + (  ( C106*C694 ) *cnst0 ) ;
    double C319 =  (  (  ( - (  ( C694*C690 ) *cnst0 )  ) *cnst0 ) - (  ( C149*C695 ) *cnst0 )  ) + (  ( C107*C694 ) *cnst0 ) ;
    double cnst110 =  (  ( C140*C191 ) -C717 ) - ( C142* (  (  ( C142*C770 ) *cnst0 ) - (  ( C140*C175 ) *cnst0 )  )  ) ;
    double cnst112 =  (  ( C140*C190 ) -C713 ) - ( C142* (  (  ( C142*C769 ) *cnst0 ) - (  ( C140*C173 ) *cnst0 )  )  ) ;
    gz[(Ai + 0) * matrix_size + Bi + 1] += C805- ( C103*C263 ) ;
    gz[(Ai + 1) * matrix_size + Bi + 0] += C805- ( C106*C191 ) ;
    gy[(Ai + 0) * matrix_size + Bi + 2] += C807- ( C103*C334 ) ;
    gy[(Ai + 2) * matrix_size + Bi + 0] += C807- ( C107*C190 ) ;
    gx[(Ai + 1) * matrix_size + Bi + 2] += C809- ( C106*C333 ) ;
    gx[(Ai + 2) * matrix_size + Bi + 1] += C809- ( C107*C261 ) ;
    double cnst131 = C142* (  (  ( C122- (  ( C140*C172 ) *cnst0 )  ) -C740 ) + (  ( C142*C768 ) *cnst0 )  ) ;
    double C747 =  ( C246*ae ) *cnst0;
    double C752 =  ( C318*ae ) *cnst0;
    double C811 =  ( C249*C337 ) - ( C146*C793 ) ;
    double C808 =  ( C140*C337 ) - ( C142*C793 ) ;
    double C804 =  ( C140*C265 ) - ( C142*C789 ) ;
    double C748 =  ( C247*ae ) *cnst0;
    double C753 =  ( C319*ae ) *cnst0;
    gz[(Ai + 0) * matrix_size + Bi + 0] +=  ( cnst110-C762 ) - ( C103*C191 ) ;
    gz[(Ai + 1) * matrix_size + Bi + 1] +=  (  (  (  ( C249*C263 ) -C717 ) - ( C146*C790 )  ) -C762 ) - ( C106*C263 ) ;
    gy[(Ai + 0) * matrix_size + Bi + 0] +=  ( cnst112-C760 ) - ( C103*C190 ) ;
    gy[(Ai + 2) * matrix_size + Bi + 2] +=  (  (  (  ( C321*C334 ) -C713 ) - ( C149*C792 )  ) -C760 ) - ( C107*C334 ) ;
    gx[(Ai + 1) * matrix_size + Bi + 1] +=  (  (  (  ( C249*C261 ) -C708 ) - ( C146*C788 )  ) -C758 ) - ( C106*C261 ) ;
    gx[(Ai + 2) * matrix_size + Bi + 2] +=  (  (  (  ( C321*C333 ) -C708 ) - ( C149*C791 )  ) -C758 ) - ( C107*C333 ) ;
    gz[(Ai + 1) * matrix_size + Bi + 2] += C811- ( C106*C337 ) ;
    gz[(Ai + 0) * matrix_size + Bi + 2] += C808- ( C103*C337 ) ;
    gy[(Ai + 0) * matrix_size + Bi + 1] += C804- ( C103*C265 ) ;
    gz[(Ai + 2) * matrix_size + Bi + 1] +=  ( C811-C246 ) - ( C107*C263 ) ;
    gz[(Ai + 2) * matrix_size + Bi + 0] +=  ( C808-C93 ) - ( C107*C191 ) ;
    gy[(Ai + 1) * matrix_size + Bi + 0] +=  ( C804-C93 ) - ( C106*C190 ) ;
    double cnst150 =  (  (  (  ( C93*ae ) *cnst0 ) + ( C140*C193 )  ) -C708 ) - (  ( C96*ae ) *cnst0 ) ;
    double C803 =  (  ( C747+ ( C140*C261 )  ) -C748 ) - ( C142*C788 ) ;
    double C810 =  (  ( C752+ ( C249*C334 )  ) -C753 ) - ( C146*C792 ) ;
    double C806 =  (  ( C752+ ( C140*C333 )  ) -C753 ) - ( C142*C791 ) ;
    gx[(Ai + 1) * matrix_size + Bi + 0] += C803- ( C106*C193 ) ;
    gy[(Ai + 2) * matrix_size + Bi + 1] += C810- ( C107*C265 ) ;
    gx[(Ai + 2) * matrix_size + Bi + 0] += C806- ( C107*C193 ) ;
    gx[(Ai + 0) * matrix_size + Bi + 1] +=  ( C803-C246 ) - ( C103*C261 ) ;
    gy[(Ai + 1) * matrix_size + Bi + 2] +=  ( C810-C318 ) - ( C106*C334 ) ;
    gx[(Ai + 0) * matrix_size + Bi + 2] +=  ( C806-C318 ) - ( C103*C333 ) ;
    double cnst163 =  (  (  (  (  ( C747+ ( C249*C265 )  ) -C713 ) -C748 ) - ( C146*C789 )  ) -C760 ) -C246;
    double cnst164 =  (  (  (  (  ( C752+ ( C321*C337 )  ) -C717 ) -C753 ) - ( C149*C793 )  ) -C762 ) -C318;
    gx[(Ai + 0) * matrix_size + Bi + 0] +=  (  (  ( cnst150-cnst131 ) -C758 ) -C93 ) - ( C103*C193 ) ;
    gy[(Ai + 1) * matrix_size + Bi + 1] += cnst163- ( C106*C265 ) ;
    gz[(Ai + 2) * matrix_size + Bi + 2] += cnst164- ( C107*C337 ) ;
}
