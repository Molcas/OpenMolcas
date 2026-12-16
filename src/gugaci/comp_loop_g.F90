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

subroutine comp_loop_g(line,lr0,lrg,lrs,lr,vlop0,vlop1,wl0,list0,wl1,list1)

use Constants, only: Zero, Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: line, lr0, lrg, lrs, lr
real(kind=wp), intent(in) :: vlop0, vlop1
real(kind=wp), intent(out) :: wl0, wl1
integer(kind=iwp), intent(out) :: list0, list1
integer(kind=iwp) :: nxo

wl0 = Zero
list0 = 0
wl1 = Zero
list1 = 0
select case (line)
  case default ! (1)
    !-------------------------------------------------------------------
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
    !-------------------------------------------------------------------
    wl0 = vlop0
    !lis = =list3(lr0,lr,lrs)   ! lrg
    !wl = vlop0*vint_ci(list)
    !write(nf2,*) 'ar-cw-ar'
    call trans_ijkl_intpos(lr,lrs,lr0,lrs,nxo)
    list0 = nxo

  case (3)
    !-------------------------------------------------------------------
    wl0 = vlop0+vlop1
    !list = list3(lr0,lrg,lr)
    !wl = (vlop0+vlop1)*vint_ci(list)

    call trans_ijkl_intpos(lrg,lr,lr0,lr,nxo)
    list0 = nxo

  case (4)
    !-----------------------------------------------------------
    wl0 = vlop0-vlop1
    !list = list4(lr0,lrg,lrs,lr)
    !wl = vlop0*(vint_ci(list+2)+vint_ci(list))-vlop1*(vint_ci(list+2)-vint_ci(list))

    call trans_ijkl_intpos(lr,lr0,lrg,lrs,nxo)
    list0 = nxo

    wl1 = vlop0+vlop1
    call trans_ijkl_intpos(lr,lrg,lrs,lr0,nxo)
    list1 = nxo

  case (5)
    !-------------------------------------------------------------------
    wl0 = vlop0-vlop1
    !list = list3(lr0,lrg,lr)
    !wl = vlop0*(vint_ci(list)-Two*vint_ci(list+1))-vlop1*vint_ci(list)

    call trans_ijkl_intpos(lrg,lr,lr0,lr,nxo)
    list0 = nxo

    wl1 = -Two*vlop0
    call trans_ijkl_intpos(lrg,lr0,lr,lr,nxo)
    list1 = nxo

  case (6)
    !-------------------------------------------------------------------
    wl0 = vlop0-vlop1
    !list = list4(lr0,lrg,lrs,lr)
    !wl = vlop0*(vint_ci(list)-Two*vint_ci(list+1))-vlop1*vint_ci(list)

    call trans_ijkl_intpos(lr,lrg,lrs,lr0,nxo)
    list0 = nxo
    wl1 = -Two*vlop0
    call trans_ijkl_intpos(lr,lrs,lrg,lr0,nxo)
    list1 = nxo

  case (7)
    !-----------------------------------------------------------
    wl0 = vlop0-vlop1
    !list = list4(lr0,lrg,lrs,lr)
    !wl = vlop0*(vint_ci(list+2)-Two*vint_ci(list+1))-vlop1*vint_ci(list+2)

    call trans_ijkl_intpos(lr,lr0,lrg,lrs,nxo)
    list0 = nxo
    wl1 = -Two*vlop0
    call trans_ijkl_intpos(lr,lrs,lrg,lr0,nxo)
    list1 = nxo

  case (8)
    !-------------------------------------------------------------------
    ! drr-drr
    ! w0lp=Two*w0lp but not One*w0lp is based on that the non-diagonal
    ! just uses the non-triangle <ci|h|cj> which designates that i > j.
    wl0 = vlop0
    !wl = vlop0*voint(lr,lr0)*Half

    call trans_ijkl_intpos(lr,lr0,lr,lr0,nxo)
    list0 = nxo

  case (9)
    !-------------------------------------------------------------------
    wl0 = (vlop0-vlop1)*Two
    !wl = (vlop0-vlop1)*voint(lr,lr0)

    call trans_ijkl_intpos(lr,lr0,lr,lr0,nxo)
    list0 = nxo

  case (10)
    !-------------------------------------------------------------------
    wl0 = vlop0+vlop1
    !list = list3(lrs,lr,lr0)      ! lrg
    !wl = (vlop0+vlop1)*vint_ci(list)

    call trans_ijkl_intpos(lr,lr0,lrs,lr0,nxo)
    list0 = nxo

  case (11)
    !-------------------------------------------------------------------
    wl0 = vlop0-vlop1
    !list = list3(lrs,lr,lr0)      ! lrg
    !wl = (vlop0-vlop1)*vint_ci(list)

    call trans_ijkl_intpos(lr,lr0,lrs,lr0,nxo)
    list0 = nxo

  case (12)
    !-------------------------------------------------------------------
    wl0 = vlop0-vlop1
    !list = list3(lrs,lr,lr0)      ! lrg
    !wl = vlop0*(vint_ci(list)-Two*vint_ci(list+1))-vlop1*vint_ci(list)

    call trans_ijkl_intpos(lr,lr0,lrs,lr0,nxo)
    list0 = nxo

    wl1 = -Two*vlop0
    call trans_ijkl_intpos(lr,lrs,lr0,lr0,nxo)
    list1 = nxo
end select

end subroutine comp_loop_g
