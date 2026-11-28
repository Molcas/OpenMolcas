!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!***********************************************************************

! density matrix formation : vector2=ci*<i|epq,rs|j>*cj and dm1=ci*<i|e
! for norb_act/=0         mg1,mg2,mg3,mg4,mg5:
! idb=1  in dbl_space      ity_up=0-5               0 ,jpad,iwdl,iwdr,
! idb=2  in act_space      ity_up=0-5,itdown=0,3      jph, jpe,iwal,iwa
! idb=3  between dbl and act   ity_up=0-5,itdown=0,3      jpe,iwdl,iwdr,

! this subroutine prodab_1 does the dm1 part, which corresponds to voin

subroutine prodab_1(idb,mg1,mg2,mg3,mg4,mg5,wl,jpr,mg6,mg7)

use gugaci_global, only: log_prod
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: idb, mg1, mg2, mg3, mg4, mg5, jpr, mg6, mg7
real(kind=wp), intent(in) :: wl

if (log_prod == 1) call prodab_h_1(idb,mg1,mg2,mg3,mg4,mg5,wl,jpr,mg6,mg7)
if (log_prod == 2) call prodab_h0_1(idb,mg1,mg2,mg3,mg4,mg5,wl,jpr,mg6,mg7)

end subroutine prodab_1
