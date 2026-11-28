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

subroutine link_c1_to_given_orb_coe(mh,lrsta,lrend)

use gugaci_global, only: istep_occ, iy, iyl, jb, jj_sub, jjl_sub, jpad, jpadl, lp_coe, lp_head, lp_ltail, lp_lwei, lp_rtail, &
                         lp_rwei, lpnew_coe, lpnew_head, lpnew_ltail, lpnew_lwei, lpnew_rtail, lpnew_rwei, norb_act, norb_dz, &
                         vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1
use Constants, only: One
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(inout) :: mh
integer(kind=iwp), intent(in) :: lrsta, lrend
integer(kind=iwp) :: iactploop, idb, ilc, ilstep, ind0, iorb, irc, irstep, jbl, jbr, lphead, lpltail, lplwei, lplwei0, lpnew, &
                     lpnextltail, lpnextrtail, lprtail, lprwei, lprwei0, lr, ni
real(kind=wp) :: w, w0, w1, ww
integer(kind=iwp), parameter :: ismc1(10) = [17,22,23,27,32,49,54,58,59,64]
integer(kind=iwp), external :: k_coe

if ((norb_act == 0) .or. (lrsta == norb_dz+1)) then
  mh = 1
  lp_head(mh) = 0
  lp_ltail(mh) = jpadl
  lp_rtail(mh) = jpad
  lp_lwei(mh) = 0
  lp_rwei(mh) = 0
  vplp_w0(mh) = One
  vplp_w1(mh) = One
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
    jbl = jb(lpltail)
    jbr = jb(lprtail)
    idb = jbr-jbl
    !iposib = jb(lprtail)*80
    do ilstep=1,4
      ilc = istep_occ(ilstep)
      lpnextltail = jjl_sub(ilstep,lpltail)
      if (lpnextltail == 0) cycle
      do irstep=1,4
        irc = istep_occ(irstep)
        if (ilc /= irc) cycle
        lpnextrtail = jj_sub(irstep,lprtail)
        if (lpnextrtail == 0) cycle
        ind0 = (idb+2)*16+(ilstep-1)*4+irstep
        do ni=1,10
          if (ind0 /= ismc1(ni)) cycle
          call segmidc1(w,ww,ni,jbr)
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
          if ((vplpnew_w0(lpnew) /= 0) .or. (vplpnew_w1(lpnew) /= 0)) then
            do lr=norb_dz+1,iorb-1
              lpnew_coe(lr,lpnew) = lp_coe(lr,iactploop)
            end do
            lpnew_coe(iorb,lpnew) = k_coe(jbl,jbr,ilstep,irstep)
            exit
          end if
          lpnew = lpnew-1
        end do
      end do
    end do
  end do
  mh = lpnew
  call change_vplp_pointer_arrays()
  call change_coe_pointer_arrays()
end do

end subroutine link_c1_to_given_orb_coe
