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

subroutine head_ar_at_given_orb(mh,lri)

use gugaci_global, only: istep_occ, iy, iyl, jb, jj_sub, jjl_sub, lp_coe, lp_head, lp_ltail, lp_lwei, lp_rtail, lp_rwei, no, &
                         vplp_w0, vplp_w1
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(out) :: mh
integer(kind=iwp), intent(in) :: lri
integer(kind=iwp) :: iactploop, ind0, jbr, jd_occ, jdl, jdl_occ, jdr, jdr_occ, jl, jp, jpend, jpsta, jr, ni
real(kind=wp) :: w, ww
logical(kind=iwp) :: found
integer(kind=iwp), parameter :: isha4(4) = [34,35,40,44]

iactploop = 0
jpsta = no(lri-1)+1
jpend = no(lri)
do jp=jpsta,jpend
  if ((iy(1,jp) == 0) .or. (iyl(1,jp) == 0)) cycle
  do jdl=1,3
    jl = jjl_sub(jdl,jp)
    if (jl == 0) cycle
    jdl_occ = istep_occ(jdl)
    do jdr=jdl+1,4
      jr = jj_sub(jdr,jp)
      if (jr == 0) cycle
      jdr_occ = istep_occ(jdr)
      jd_occ = jdr_occ-jdl_occ
      if (jd_occ /= 1) cycle
      jbr = jb(jp)
      ind0 = 32+(jdl-1)*4+jdr
      !start '^'
      found = .false.
      do ni=1,4
        if (ind0 == isha4(ni)) then
          call stermha4(w,ww,ni,jbr)
          found = .true.
          exit
        end if
      end do
      if (.not. found) cycle
      iactploop = iactploop+1
      !if (iactploop == 4) write(u6,*) 'bbs_tmp'
      lp_head(iactploop) = jp
      lp_ltail(iactploop) = jl
      lp_rtail(iactploop) = jr
      lp_coe(lri,iactploop) = 0
      if (jdr_occ == 2) lp_coe(lri,iactploop) = 100
      vplp_w0(iactploop) = w
      vplp_w1(iactploop) = ww
      lp_lwei(iactploop) = 0
      lp_rwei(iactploop) = 0
      if (jdl /= 1) lp_lwei(iactploop) = iyl(jdl,jp)
      if (jdr /= 1) lp_rwei(iactploop) = iy(jdr,jp)
    end do
  end do
end do
mh = iactploop

end subroutine head_ar_at_given_orb
