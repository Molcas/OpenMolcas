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

subroutine link_c2_to_given_orb(mh,lrsta,lrend)

use gugaci_global, only: istep_occ, iy, iyl, jb, jj_sub, jjl_sub, jpad, jpadl, logic_br, logic_newbr, lp_head, lp_ltail, lp_lwei, &
                         lp_rtail, lp_rwei, lpnew_head, lpnew_ltail, lpnew_lwei, lpnew_rtail, lpnew_rwei, norb_act, norb_dz, &
                         vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1
use Constants, only: One
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(inout) :: mh
integer(kind=iwp), intent(in) :: lrsta, lrend
integer(kind=iwp) :: iactploop, idb, ilc, ilstep, ind0, iorb, irc, irstep, jbr, lphead, lpltail, lplwei, lplwei0, lpnew, &
                     lpnextltail, lpnextrtail, lprtail, lprwei, lprwei0, ni
real(kind=wp) :: w, w0, w1, ww
logical(kind=iwp) :: logic_plbr
integer(kind=iwp), parameter :: ismc2(16) = [1,6,7,11,16,33,38,39,42,43,48,65,70,74,75,80]

if ((norb_act == 0) .or. (lrsta == norb_dz+1)) then
  mh = 1
  lp_head(mh) = 0
  lp_ltail(mh) = jpadl
  lp_rtail(mh) = jpad
  lp_lwei(mh) = 0
  lp_rwei(mh) = 0
  vplp_w0(mh) = One
  vplp_w1(mh) = One
  !logic_br(mh) = .true.
end if
if (norb_act == 0) return
do iorb=lrsta,lrend
  lpnew = 0
  do iactploop=1,mh
    lphead = lp_head(iactploop)
    lpltail = lp_ltail(iactploop)
    lprtail = lp_rtail(iactploop)
    lplwei0 = lp_lwei(iactploop)
    lprwei0 = lp_rwei(iactploop)
    w0 = vplp_w0(iactploop)
    w1 = vplp_w1(iactploop)
    logic_plbr = logic_br(iactploop)
    idb = jb(lprtail)-jb(lpltail)
    do ilstep=1,4
      ilc = istep_occ(ilstep)
      lpnextltail = jjl_sub(ilstep,lpltail)
      if (lpnextltail == 0) cycle
      do irstep=1,4
        irc = istep_occ(irstep)
        if (ilc /= irc) cycle
        lpnextrtail = jj_sub(irstep,lprtail)
        if (lpnextrtail == 0) cycle
        jbr = jb(lprtail)
        ind0 = (idb+2)*16+(ilstep-1)*4+irstep
        if ((ilstep == 3) .and. (irstep == 2) .and. (.not. logic_plbr)) cycle
        do ni=1,16
          if (ind0 /= ismc2(ni)) cycle
          call segmidc2(w,ww,ni,jbr)
          lpnew = lpnew+1
          !if (lpnew == 57) write(u6,*) 'bbs_tmp'
          lpnew_head(lpnew) = lphead
          lpnew_ltail(lpnew) = lpnextltail
          lpnew_rtail(lpnew) = lpnextrtail
          lplwei = lplwei0
          lprwei = lprwei0
          if (ilstep /= 1) lplwei = lplwei+iyl(ilstep,lpltail)
          if (irstep /= 1) lprwei = lprwei+iy(irstep,lprtail)
          lpnew_lwei(lpnew) = lplwei
          lpnew_rwei(lpnew) = lprwei
          logic_newbr(lpnew) = logic_plbr
          if (irstep > ilstep) logic_newbr(lpnew) = .true.
          vplpnew_w0(lpnew) = w0*w
          vplpnew_w1(lpnew) = w1*ww
          if ((vplpnew_w0(lpnew) == 0) .and. (vplpnew_w1(lpnew) == 0)) then
            lpnew = lpnew-1
            cycle
          end if
        end do
      end do
    end do
  end do
  mh = lpnew
  call change_vplp_pointer_arrays()
  call change_br_pointer_arrays()
end do

end subroutine link_c2_to_given_orb
