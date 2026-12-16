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
! Copyright (C) 2009, Yubin Wang                                       *
!               2009, Bingbing Suo                                     *
!***********************************************************************

subroutine tail_drr_at_given_orb(mh)       !d^r^r(3,0):locc=

use gugaci_global, only: iy, iyl, ja, jb, jj_sub, jjl_sub, jm, lp_head, lp_ltail, lp_lwei, lp_rtail, lp_rwei, lpnew_head, &
                         lpnew_ltail, lpnew_lwei, lpnew_rtail, lpnew_rwei, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(inout) :: mh
integer(kind=iwp) :: iactploop, idb, ilstep, ind0, irstep, lphead, lpltail, lplwei, lplwei0, lpnew, lpnextltail, lpnextrtail, &
                     lprtail, lprwei, lprwei0
real(kind=wp) :: w, w0, w1, ww
integer(kind=iwp), parameter :: isld6 = 45

lpnew = 0
do iactploop=1,mh
  lphead = lp_head(iactploop)
  lpltail = lp_ltail(iactploop)
  lprtail = lp_rtail(iactploop)
  lplwei0 = lp_lwei(iactploop)
  lprwei0 = lp_rwei(iactploop)
  w0 = vplp_w0(iactploop)
  w1 = vplp_w1(iactploop)
  idb = jb(lprtail)-jb(lpltail)
  ilstep = 4
  lpnextltail = jjl_sub(ilstep,lpltail)
  if (lpnextltail == 0) cycle
  irstep = 1
  lpnextrtail = jj_sub(irstep,lprtail)
  if (lpnextrtail == 0) cycle

  if (ja(lpnextltail) /= ja(lpnextrtail)) cycle
  if (jb(lpnextltail) /= jb(lpnextrtail)) cycle
  if (jm(lpnextltail) /= jm(lpnextrtail)) cycle

  ind0 = (idb+2)*16+(ilstep-1)*4+irstep
  if (ind0 /= isld6) cycle
  call stermld6(w,ww)
  lpnew = lpnew+1
  lpnew_head(lpnew) = lphead
  lpnew_ltail(lpnew) = lpnextltail
  lpnew_rtail(lpnew) = lpnextrtail
  lplwei = lplwei0
  lprwei = lprwei0
  if (ilstep /= 1) lplwei = lplwei+iyl(ilstep,lpltail)
  if (irstep /= 1) lprwei = lprwei+iy(irstep,lprtail)
  lpnew_lwei(lpnew) = lplwei
  lpnew_rwei(lpnew) = lprwei
  vplpnew_w0(lpnew) = w0*w
  vplpnew_w1(lpnew) = w1*ww
  if ((vplpnew_w0(lpnew) == 0) .and. (vplpnew_w1(lpnew) == 0)) lpnew = lpnew-1
end do
mh = lpnew
!call change_vplp_pointer_arrays()

end subroutine tail_drr_at_given_orb
