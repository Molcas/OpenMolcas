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

subroutine read_lp()

use gugaci_global, only: idisk_lp, ihy, ihyl, iml, imr, jml, jmr, jpadlr, jphy, linelp, lpnew_coe, lpnew_lwei, lpnew_rwei, LuLoop, &
                         mhlp, mtype, ndim, nlg1, nlg2, norb_dz, norb_inn, nstaval, nvalue, vplpnew_w0, vplpnew_w1
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: ihypos, info(10), lenr, m

call idafile(luloop,2,info,10,idisk_lp)
linelp = info(1)
iml = info(2)
imr = info(3)
jml = info(4)
jmr = info(5)
jpadlr = info(6)
mtype = info(7)
mhlp = info(8)
nlg1 = info(9)
nlg2 = info(10)
call ddafile(luloop,2,vplpnew_w0,mtype,idisk_lp)
call ddafile(luloop,2,vplpnew_w1,mtype,idisk_lp)
call idafile(luloop,2,nstaval,mtype,idisk_lp)
call idafile(luloop,2,nvalue,mtype,idisk_lp)
call idafile(luloop,2,lpnew_lwei,mhlp,idisk_lp)
call idafile(luloop,2,lpnew_rwei,mhlp,idisk_lp)
!=======================================================================

if (linelp <= 12) then
  ! upwei_read
  ihypos = 1
  do m=1,mhlp
    jphy(m) = ihypos
    call idafile(luloop,2,info,1,idisk_lp)
    ndim = info(1)
    call idafile(luloop,2,ihyl(ihypos+1:ihypos+ndim),ndim,idisk_lp)
    call idafile(luloop,2,ihy(ihypos+1:ihypos+ndim),ndim,idisk_lp)
    ihy(ihypos) = ndim
    ihypos = ihypos+ndim+1
  end do
end if
if ((linelp /= 1) .and. (linelp /= 13)) return
!write(u6,*) 'in read_lp, read coe',idisk_lp,norb_inn-norb_dz
! coe_read
lenr = norb_inn-norb_dz
do m=1,mhlp
  call idafile(luloop,2,lpnew_coe(norb_dz+1:norb_inn,m),lenr,idisk_lp)
end do

end subroutine read_lp
