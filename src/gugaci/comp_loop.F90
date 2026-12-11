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

subroutine comp_loop(line,lr0,lrg,lrs,lr,vlop0,vlop1,wl)

use gugaci_global, only: vint_ci, voint
use Constants, only: Two, Half
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: line, lr0, lrg, lrs, lr
real(kind=wp), intent(in) :: vlop0, vlop1
real(kind=wp), intent(out) :: wl
integer(kind=iwp) :: list
integer(kind=iwp), external :: list3, list4

select case (line)
  case default ! (1)
    !do l=norb_dz+1,lr-1
    ! lpcoe(l) = lp_coe(l,mpl)
    !end do
    !lpcoe(lr) = kcoe
    !wl = voint(lr0,lr)
    !do l=lr0,lr
    !  list = list3(lr0,lr,l)
    !  kcoe = lpcoe(l)
    !  call neoc(kcoe,nocc,tcoe)
    !  wl = wl+nocc*(vint_ci(list+1)+tcoe*vint_ci(list))
    !end do
    !wl = wl*vlop0

  case (2)
    list = list3(lr0,lr,lrs)   ! lrg
    wl = vlop0*vint_ci(list)

  case (3)
    list = list3(lr0,lrg,lr)
    wl = (vlop0+vlop1)*vint_ci(list)

  case (4)
    list = list4(lr0,lrg,lrs,lr)
    wl = vlop0*(vint_ci(list+2)+vint_ci(list))-vlop1*(vint_ci(list+2)-vint_ci(list))

  case (5)
    list = list3(lr0,lrg,lr)
    wl = vlop0*(vint_ci(list)-Two*vint_ci(list+1))-vlop1*vint_ci(list)

  case (6)
    list = list4(lr0,lrg,lrs,lr)
    wl = vlop0*(vint_ci(list)-Two*vint_ci(list+1))-vlop1*vint_ci(list)

  case (7)
    list = list4(lr0,lrg,lrs,lr)
    wl = vlop0*(vint_ci(list+2)-Two*vint_ci(list+1))-vlop1*vint_ci(list+2)

  case (8)
    wl = vlop0*voint(lr,lr0)*Half

  case (9)
    wl = (vlop0-vlop1)*voint(lr,lr0)

  case (10)
    list = list3(lrs,lr,lr0)      ! lrg
    wl = (vlop0+vlop1)*vint_ci(list)

  case (11)
    list = list3(lrs,lr,lr0)      ! lrg
    wl = (vlop0-vlop1)*vint_ci(list)

  case (12)
    list = list3(lrs,lr,lr0)      ! lrg
    wl = vlop0*(vint_ci(list)-Two*vint_ci(list+1))-vlop1*vint_ci(list)

end select

end subroutine comp_loop
