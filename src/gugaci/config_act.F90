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

subroutine config_act()

use gugaci_global, only: iy, jj_sub, no, norb_dz, norb_inn
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: idl, jp, jp0, jp1, jw, lr, lr0, mpe

!write(u6,*) '               ***** start h-diaelm *****'
!write(u6,*) '   diagonal_act_d:',jpad,ipae
do lr=norb_dz+1,norb_inn
  jp0 = no(lr-1)+1
  jp1 = no(lr)
  lr0 = lr
  do jp=jp0,jp1
    if (iy(1,jp) == 0) cycle
    ! 800
    do idl=2,3
      mpe = jj_sub(idl,jp)
      if (mpe == 0) cycle
      !wt = voint(lr0,lr0)    ! hnil=1
      jw = iy(idl,jp)
      !call prodel(3,wt,jp,mpe,jw)
      call prodel_conf(3,jp,mpe,jw,lr0,0,idl-1)
    end do
    mpe = jj_sub(4,jp)
    if (mpe /= 0) then
      !wt = vdint(lr0,lr0)+Two*voint(lr0,lr0)     !idl=4 hnil=2
      jw = iy(4,jp)
      !call prodel(3,wt,jp,mpe,jw)
      call prodel_conf(3,jp,mpe,jw,lr0,0,3)
    end if
  end do
end do

end subroutine config_act
