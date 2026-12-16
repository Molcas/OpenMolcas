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

subroutine head_drl_at_given_orb(mh,lri)

use gugaci_global, only: istep_occ, iy, iyl, jb, jj_sub, jjl_sub, logic_br, lp_head, lp_ltail, lp_lwei, lp_rtail, lp_rwei, no, &
                         vplp_w0, vplp_w1
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(out) :: mh
integer(kind=iwp), intent(in) :: lri
integer(kind=iwp) :: iactploop, ind0, jbr, jdl, jdr, jl, jp, jpend, jpsta, jr, ndl, ndr, ni
real(kind=wp) :: w, ww
integer(kind=iwp), parameter :: ishd1(4) = [38,39,43,48]

jpsta = no(lri-1)+1
jpend = no(lri)
iactploop = 0
do jp=jpsta,jpend
  if ((iy(1,jp) == 0) .or. (iyl(1,jp) == 0)) cycle
  do jdl=2,4
    jl = jjl_sub(jdl,jp)
    if (jl == 0) cycle
    ndl = istep_occ(jdl)
    do jdr=jdl,4
      ndr = istep_occ(jdr)
      if (ndr /= ndl) cycle
      jr = jj_sub(jdr,jp)
      if (jr == 0) cycle
      jbr = jb(jp)
      ind0 = 32+(jdl-1)*4+jdr
      !start '^'
      do ni=1,4
        if (ind0 /= ishd1(ni)) cycle
        call stermhd1(w,ww,ni,jbr)
        iactploop = iactploop+1
        lp_head(iactploop) = jp
        lp_ltail(iactploop) = jl
        lp_rtail(iactploop) = jr
        vplp_w0(iactploop) = w
        vplp_w1(iactploop) = ww
        lp_lwei(iactploop) = 0
        lp_rwei(iactploop) = 0
        if (jdl /= 1) lp_lwei(iactploop) = iyl(jdl,jp)
        if (jdr /= 1) lp_rwei(iactploop) = iy(jdr,jp)
        logic_br(iactploop) = .false.
        if (jdr > jdl) logic_br(iactploop) = .true.
      end do
    end do
  end do
end do
mh = iactploop

end subroutine head_drl_at_given_orb
