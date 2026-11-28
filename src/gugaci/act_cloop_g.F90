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

subroutine act_cloop_g(lin,mh,lr0,lr,lrg0,lrs0)

use gugaci_global, only: jpel, jper, jph_, jwl, jwr, line, lpnew_coe, lpnew_head, lpnew_ltail, lpnew_lwei, lpnew_rtail, &
                         lpnew_rwei, lrg, lrs, mhlp, norb_dz, norb_inn, vplpnew_w0, vplpnew_w1
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin, mh, lr0, lr, lrg0, lrs0
integer(kind=iwp) :: kcoe, l, mhlp_, nocc, nxo
real(kind=wp) :: tcoe, vlop0, vlop1, wl
integer(kind=iwp), allocatable :: lpcoe(:)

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
      !-----------------------------------------------------------------
      call mma_allocate(lpcoe,[norb_dz+1,norb_inn],label='lpcoe')
      do l=norb_dz+1,lr
        lpcoe(l) = lpnew_coe(l,mhlp)
      end do
      !wl = voint(lr0,lr)
      wl = vlop0
      !write(nf2,*) 'ar-ar'
      call prodab_1(2,jph_,jpel,jwl,jwr,0,wl,jper,lr0,lr)
      do l=lr0,lr
        !list = list3(lr0,lr,l)
        kcoe = lpcoe(l)
        !write(nf2,*) 'arw-c-arw'
        call neoc(kcoe,nocc,tcoe)
        !wl = wl+nocc*(vint_ci(list+1)+tcoe*vint_ci(list))
        wl = vlop0*nocc
        call trans_ijkl_intpos(lr,lr0,l,l,nxo)
        !write(nf2,'(4i4)') lr,lr0,l,l
        call prodab_2(2,jph_,jpel,jwl,jwr,0,wl,jper,nxo)
        wl = vlop0*nocc*tcoe
        call trans_ijkl_intpos(lr,l,lr0,l,nxo)
        call prodab_2(2,jph_,jpel,jwl,jwr,0,wl,jper,nxo)

      end do
      !wl = wl*vlop0
      call mma_deallocate(lpcoe)

    case (2)
      !-----------------------------------------------------------------
      wl = vlop0
      !write(nf2,*) 'ar-drl-al'
      !list = list3(lr0,lr,lrg)
      !wl = vlop0*vint_ci(list)
      call trans_ijkl_intpos(lr,lrg,lr0,lrg,nxo)
      call prodab_2(2,jph_,jpel,jwl,jwr,0,wl,jper,nxo)

    case (3)
      !-----------------------------------------------------------------
      wl = vlop0+vlop1
      !write(nf2,*) 'ar-br-drr'
      !list = list3(lr0,lr,lrg)
      !wl = (vlop0+vlop1)*vint_ci(list)

      call trans_ijkl_intpos(lr,lrg,lr0,lrg,nxo)
      call prodab_2(2,jph_,jpel,jwl,jwr,0,wl,jper,nxo)

    case (4)
      !-----------------------------------------------------------------
      wl = vlop0+vlop1
      !write(nf2,*) 'ar-br-br-ar'
      !list = list4(lr0,lrg,lrs,lr)
      !wl = vlop0*(vint_ci(list+2)+vint_ci(list))-vlop1*(vint_ci(list+2)-vint_ci(list))

      call trans_ijkl_intpos(lr,lrg,lrs,lr0,nxo)
      call prodab_2(2,jph_,jpel,jwl,jwr,0,wl,jper,nxo)
      wl = vlop0-vlop1
      call trans_ijkl_intpos(lr,lr0,lrg,lrs,nxo)
      call prodab_2(2,jph_,jpel,jwl,jwr,0,wl,jper,nxo)

    case (5)
      !-----------------------------------------------------------------
      wl = vlop0-vlop1
      !write(nf2,*) 'ar-bl-drl'
      !list = list3(lr0,lr,lrg)
      !wl = vlop0*(vint_ci(list)-Two*vint_ci(list+1))-vlop1*vint_ci(list)

      call trans_ijkl_intpos(lr,lrg,lr0,lrg,nxo)
      call prodab_2(2,jph_,jpel,jwl,jwr,0,wl,jper,nxo)
      wl = -vlop0*Two
      call trans_ijkl_intpos(lr,lr0,lrg,lrg,nxo)
      call prodab_2(2,jph_,jpel,jwl,jwr,0,wl,jper,nxo)

    case (6)
      !-----------------------------------------------------------------
      wl = vlop0-vlop1
      !list = list4(lr0,lrg,lrs,lr)
      !wl = vlop0*(vint_ci(list)-Two*vint_ci(list+1))-vlop1*vint_ci(list)
      !vint_ci(numb) = vfutei(la,lc,lb,ld)
      !vint_ci(numb+1) = vfutei(la,lb,lc,ld)
      !vint_ci(numb+2) = vfutei(la,ld,lc,lb)
      !write(nf2,*) 'ar-bl-br-al'
      call trans_ijkl_intpos(lr,lrg,lrs,lr0,nxo)
      call prodab_2(2,jph_,jpel,jwl,jwr,0,wl,jper,nxo)
      wl = -vlop0*Two
      call trans_ijkl_intpos(lr,lrs,lrg,lr0,nxo)
      call prodab_2(2,jph_,jpel,jwl,jwr,0,wl,jper,nxo)

    case (7)
      !-----------------------------------------------------------------
      wl = vlop0-vlop1
      !list = list4(lr0,lrg,lrs,lr)
      !wl = vlop0*(vint_ci(list+2)-Two*vint_ci(list+1))-vlop1*vint_ci(list+2)
      !write(nf2,*) 'ar-bl-bl-ar'
      call trans_ijkl_intpos(lr,lr0,lrg,lrs,nxo)
      call prodab_2(2,jph_,jpel,jwl,jwr,0,wl,jper,nxo)
      wl = -vlop0*Two
      call trans_ijkl_intpos(lr,lrs,lrg,lr0,nxo)
      call prodab_2(2,jph_,jpel,jwl,jwr,0,wl,jper,nxo)

    case (8)
      !-----------------------------------------------------------------
      ! drr-drr
      ! wl=vlop0 but not Half*vlop0 is based on that the non-diagonal
      ! just uses the non-triangle <ci|h|cj> which designates that i > j.
      wl = vlop0

      !wl = vlop0*voint(lr,lr0)*Half
      call trans_ijkl_intpos(lr,lr0,lr,lr0,nxo)
      !write(nf2,*) 'drr-drr'
      call prodab_2(2,jph_,jpel,jwl,jwr,0,wl,jper,nxo)

    case (9)
      !-----------------------------------------------------------------
      wl = (vlop0-vlop1)*Two

      ! drl-drl
      !wl = (vlop0-vlop1)*voint(lr,lr0)
      call trans_ijkl_intpos(lr,lr0,lr,lr0,nxo)
      !write(nf2,'(a7,2i4,f18.10)') 'drl-drl',lr,lr0,wl
      call prodab_2(2,jph_,jpel,jwl,jwr,0,wl,jper,nxo)

    case (10)
      !-----------------------------------------------------------------
      wl = vlop0+vlop1
      !write(nf2,*) 'drr-br-ar'
      !list = list3(lr0,lr,lrg)
      !wl = (vlop0+vlop1)*vint_ci(list)

      call trans_ijkl_intpos(lr,lrg,lr0,lrg,nxo)
      call prodab_2(2,jph_,jpel,jwl,jwr,0,wl,jper,nxo)

    case (11)
      !-----------------------------------------------------------------
      wl = vlop0-vlop1
      !write(nf2,*) 'drl-br-al'
      !list = list3(lr0,lr,lrg)
      !wl = (vlop0-vlop1)*vint_ci(list)

      call trans_ijkl_intpos(lr,lrg,lr0,lrg,nxo)
      call prodab_2(2,jph_,jpel,jwl,jwr,0,wl,jper,nxo)

    case (12)
      !-----------------------------------------------------------------
      wl = vlop0-vlop1
      !write(nf2,*) 'drl-bl-ar'
      !list = list3(lr0,lr,lrg)
      !wl = vlop0*(vint_ci(list)-Two*vint_ci(list+1))-vlop1*vint_ci(list)

      call trans_ijkl_intpos(lr,lrg,lr0,lrg,nxo)
      call prodab_2(2,jph_,jpel,jwl,jwr,0,wl,jper,nxo)
      wl = -vlop0*Two
      call trans_ijkl_intpos(lr,lr0,lrg,lrg,nxo)
      call prodab_2(2,jph_,jpel,jwl,jwr,0,wl,jper,nxo)
  end select
end do

end subroutine act_cloop_g
