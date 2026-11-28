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

subroutine act_cloop(lin,mh,lr0,lr,lrg0,lrs0)

use gugaci_global, only: jpel, jper, jph_, jwl, jwr, line, lpnew_coe, lpnew_head, lpnew_ltail, lpnew_lwei, lpnew_rtail, &
                         lpnew_rwei, lrg, lrs, mhlp, norb_dz, norb_inn, vint_ci, voint, vplpnew_w0, vplpnew_w1
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Two, Half
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin, mh, lr0, lr, lrg0, lrs0
integer(kind=iwp) :: kcoe, l, list, mhlp_, nocc
real(kind=wp) :: tcoe, vlop0, vlop1, wl
integer(kind=iwp), allocatable :: lpcoe(:)
integer(kind=iwp), external :: list3, list4

line = lin
lrg = lrg0
lrs = lrs0
do mhlp_=1,mh
  mhlp = mhlp_ ! mhlp is in global module, is this necessary?
  jph_ = lpnew_head(mhlp)
  jpel = lpnew_ltail(mhlp)
  jper = lpnew_rtail(mhlp)
  jwl = lpnew_lwei(mhlp)
  jwr = lpnew_rwei(mhlp)
  vlop0 = vplpnew_w0(mhlp)
  vlop1 = vplpnew_w1(mhlp)

  select case (line)
    case default ! (1)
      call mma_allocate(lpcoe,[norb_dz+1,norb_inn],label='lpcoe')
      do l=norb_dz+1,lr
        lpcoe(l) = lpnew_coe(l,mhlp)
      end do
      wl = voint(lr0,lr)
      do l=lr0,lr
        list = list3(lr0,lr,l)
        kcoe = lpcoe(l)
        call neoc(kcoe,nocc,tcoe)
        wl = wl+nocc*(vint_ci(list+1)+tcoe*vint_ci(list))
      end do
      wl = wl*vlop0
      call mma_deallocate(lpcoe)

    case (2)
      list = list3(lr0,lr,lrg)
      wl = vlop0*vint_ci(list)

    case (3)
      !list = list3(lr0,lrg,lrg)
      list = list3(lr0,lr,lrg)
      wl = (vlop0+vlop1)*vint_ci(list)

    case (4)
      list = list4(lr0,lrg,lrs,lr)
      wl = vlop0*(vint_ci(list+2)+vint_ci(list))-vlop1*(vint_ci(list+2)-vint_ci(list))

    case (5)
      !list = list3(lr0,lrg,lr)
      list = list3(lr0,lr,lrg)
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
      !list = list3(lrg,lr,lr0)
      list = list3(lr0,lr,lrg)
      wl = (vlop0+vlop1)*vint_ci(list)

    case (11)
      !list = list3(lrg,lr,lr0)
      list = list3(lr0,lr,lrg)
      wl = (vlop0-vlop1)*vint_ci(list)

    case (12)
      !list = list3(lrg,lr,lr0)
      list = list3(lr0,lr,lrg)
      wl = vlop0*(vint_ci(list)-Two*vint_ci(list+1))-vlop1*vint_ci(list)
  end select
  call prodab(2,jph_,jpel,jwl,jwr,0,wl,jper)
end do

end subroutine act_cloop
