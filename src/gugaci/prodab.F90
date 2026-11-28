!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!                                                                      *
! Copyright (C) 2007, Bingbing Suo                                     *
!***********************************************************************

subroutine prodab(idb,mg1,mg2,mg3,mg4,mg5,wl,jpr)

use gugaci_global, only: log_prod
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: idb, mg1, mg2, mg3, mg4, mg5, jpr
real(kind=wp), intent(in) :: wl

select case (log_prod)
  case (1)
    call prodab_h(idb,mg1,mg2,mg3,mg4,mg5,wl,jpr)
  case (2)  ! save H0 CI matrix, use for mrci
    call prodab_h0(idb,mg1,mg2,mg3,mg4,mg5,wl,jpr)
  case (3)
    call prodab_h0_t(idb,mg1,mg2,mg3,mg4,mg5,wl,jpr)
  case (4)  ! H0C, use for mrpt2
    call prodab_h0_d(idb,mg1,mg2,mg3,mg4,mg5,wl,jpr)
  case default ! HC, use for mrci
end select

end subroutine prodab
