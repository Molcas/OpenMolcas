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

subroutine save_lp(line,mh,lg1,lg2)

use gugaci_global, only: idisk_lp, ihy, ihyl, iml, imr, jml, jmr, jpadlr, jphy, jphyl, lp_count, lpnew_coe, lpnew_head, &
                         lpnew_lwei, lpnew_rwei, LuLoop, mhlpmax, mhsum, mtype, norb_dz, norb_inn, ns_sm, nstaval, nvalue, &
                         vplpnew_w0, vplpnew_w1
use Symmetry_Info, only: Mul
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: line, mh, lg1, lg2
integer(kind=iwp) :: idum(1), in_, info(10), jhyl, jhyr, jph, jpml, jpmr, lenw, m

if (mh > mhlpmax) mhlpmax = mh
mhsum = mhsum+mh
lp_count(line) = lp_count(line)+1
if (((line == 14) .or. (line == 15) .or. (line == 16)) .and. (lg2 == 1)) then
  mhsum = mhsum-mh
  lp_count(line) = lp_count(line)-1
end if
info(:) = 0
!=======================================================================
!jpml = Mul(jml,ns_sm)
!jpmr = Mul(jmr,ns_sm)
!write(200,'(2x,10i8)') line,iml,imr,jpml,jpmr,jpadlr,mtype,mh,lg1,lg2
!write(200,*) vplpnew_w0(1:mtype)
!write(200,*) vplpnew_w1(1:mtype)
!write(200,*) nstaval(1:mtype)
!write(200,*) nvalue(1:mtype)
!write(200,*) lpnew_lwei(1:mh)
!write(200,*) lpnew_rwei(1:mh)
!=======================================================================
jpml = Mul(jml,ns_sm)
jpmr = Mul(jmr,ns_sm)
info(1) = line
info(2) = iml
info(3) = imr
info(4) = jpml
info(5) = jpmr
info(6) = jpadlr
info(7) = mtype
info(8) = mh
info(9) = lg1
info(10) = lg2
call idafile(luloop,1,info,10,idisk_lp)
!write(u6,*) 'in save_lp, linelp',line,idisk_lp,mh,mtype
call ddafile(luloop,1,vplpnew_w0,mtype,idisk_lp)
call ddafile(luloop,1,vplpnew_w1,mtype,idisk_lp)
call idafile(luloop,1,nstaval,mtype,idisk_lp)
call idafile(luloop,1,nvalue,mtype,idisk_lp)
call idafile(luloop,1,lpnew_lwei,mh,idisk_lp)
call idafile(luloop,1,lpnew_rwei,mh,idisk_lp)
if (line <= 12) then
  do m=1,mh
    jph = lpnew_head(m)
    jhyl = jphyl(jph)
    jhyr = jphy(jph)
    in_ = ihyl(jhyl)
    idum(1) = in_
    call idafile(luloop,1,idum,1,idisk_lp)
    call idafile(luloop,1,ihyl(jhyl+1:jhyl+in_),in_,idisk_lp)
    call idafile(luloop,1,ihy(jhyr+1:jhyr+in_),in_,idisk_lp)
    !write(20) in,ihyl(jhyl+1:jhyl+in),ihy(jhyr+1:jhyr+in)
  end do
end if
if ((line /= 1) .and. (line /= 13)) return
!write(u6,*) 'in read_lp, write coe',idisk_lp,norb_inn-norb_dz
! coe_record
lenw = norb_inn-norb_dz
do m=1,mh
  call idafile(luloop,1,lpnew_coe(norb_dz+1:norb_inn,m),lenw,idisk_lp)
end do

end subroutine save_lp
