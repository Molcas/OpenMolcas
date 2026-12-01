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

subroutine cloop_in_act_g()

use gugaci_global, only: logic_br, lsm_inn, norb_dz, norb_inn
use Symmetry_Info, only: Mul
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: lmi, lmij, lmj, lmk, lml, lrai, lraj, lrak, lral, lsmij, mh

do lrai=norb_dz+1,norb_inn-1
  lmi = lsm_inn(lrai)
  do lraj=lrai+1,norb_inn
    lmj = lsm_inn(lraj)
    lmij = Mul(lmi,lmj)
    !-------------------------------------------------------------------
    ! line=8 d&r&r--d^r^r
    call head_drr_at_given_orb(mh,lrai)
    logic_br(1:mh) = .true.
    call link_c2_to_given_orb(mh,lrai+1,lraj-1)
    call tail_drr_at_given_orb(mh)
    !write(u6,'(6i6)') 8,mh,lrai,lraj,0,0
    if (mh /= 0) call act_cloop_g(8,mh,lrai,lraj,0,0)
    !-------------------------------------------------------------------
    ! line=9 d&r&l--d^r^l
    call head_drl_at_given_orb(mh,lrai)
    call link_c2_to_given_orb(mh,lrai+1,lraj-1)
    call tail_drl_at_given_orb(mh)
    !write(u6,'(6i6)') 9,mh,lrai,lraj,0,0
    if (mh /= 0) call act_cloop_g(9,mh,lrai,lraj,0,0)
    lsmij = Mul(lmi,lmj)
    !-------------------------------------------------------------------
    if (lsmij == 1) then
      !-----------------------------------------------------------------
      ! line=1 a&r--a^r
      call head_ar_at_given_orb(mh,lrai)
      call link_c1_to_given_orb_coe(mh,lrai+1,lraj-1)
      call tail_ar_at_given_orb_coe(mh,lraj)
      !write(u6,'(6i6)') 1,mh,lrai,lraj,0,0
      if (mh /= 0) call act_cloop_g(1,mh,lrai,lraj,0,0)
      !call save_clp(1,mh,lra,0)
      !-----------------------------------------------------------------
      ! line=2 a&r-d^r&l-a^l
      do lrak=lrai+1,lraj-1
        call head_ar_at_given_orb(mh,lrai)
        call link_c1_to_given_orb(mh,lrai+1,lrak-1)
        call link_d10_at_given_orb(mh)
        call link_c1_to_given_orb(mh,lrak+1,lraj-1)
        call tail_al_at_given_orb(mh)
        !write(u6,'(6i6)') 2,mh,lrai,lraj,lrak,0
        if (mh /= 0) call act_cloop_g(2,mh,lrai,lraj,lrak,0)
      end do
      !-----------------------------------------------------------------
      ! line=3 a&r-b&r-d^r^r
      do lrak=lraj+1,norb_inn
        call head_ar_at_given_orb(mh,lrai)
        call link_c1_to_given_orb(mh,lrai+1,lraj-1)
        call link_b4_at_given_orb(mh)
        logic_br(1:mh) = .true.
        call link_c2_to_given_orb(mh,lraj+1,lrak-1)
        call tail_drr_at_given_orb(mh)
        !write(u6,'(6i6)') 3,mh,lrai,lraj,lrak,0
        if (mh /= 0) call act_cloop_g(3,mh,lrai,lraj,lrak,0)
        !---------------------------------------------------------------
        ! line=5 a&r-b&l-d^r^l
        call head_ar_at_given_orb(mh,lrai)
        call link_c1_to_given_orb(mh,lrai+1,lraj-1)
        call link_b3_at_given_orb(mh)
        logic_br(1:mh) = .true.
        call link_c2_to_given_orb(mh,lraj+1,lrak-1)
        call tail_drl_at_given_orb(mh)
        !write(u6,'(6i6)') 5,mh,lrai,lraj,lrak,0
        if (mh /= 0) call act_cloop_g(5,mh,lrai,lraj,lrak,0)
      end do
      !-----------------------------------------------------------------
      do lrak=norb_dz+1,lrai-1
        ! line=10 d&rr--b^r--a^r
        call head_drr_at_given_orb(mh,lrak)
        logic_br(1:mh) = .true.
        call link_c2_to_given_orb(mh,lrak+1,lrai-1)
        call link_b2_at_given_orb(mh)
        call link_c1_to_given_orb(mh,lrai+1,lraj-1)
        call tail_ar_at_given_orb(mh)
        !write(u6,'(6i6)') 10,mh,lrai,lraj,lrak,0
        if (mh /= 0) call act_cloop_g(10,mh,lrai,lraj,lrak,0)
        !---------------------------------------------------------------
        ! line=11 d&r&l-b^r-a^l
        call head_drl_at_given_orb(mh,lrak)
        call link_c2_to_given_orb(mh,lrak+1,lrai-1)
        call link_b2_at_given_orb(mh)
        call link_c1_to_given_orb(mh,lrai+1,lraj-1)
        call tail_al_at_given_orb(mh)
        !write(u6,'(6i6)') 11,mh,lrai,lraj,lrak,0
        if (mh /= 0) call act_cloop_g(11,mh,lrai,lraj,lrak,0)
        !---------------------------------------------------------------
        ! line=12 d&r&l-b^l-a^r
        call head_drl_at_given_orb(mh,lrak)
        call link_c2_to_given_orb(mh,lrak+1,lrai-1)
        call link_b1_at_given_orb(mh)
        call link_c1_to_given_orb(mh,lrai+1,lraj-1)
        call tail_ar_at_given_orb(mh)
        !write(u6,'(6i6)') 12,mh,lrai,lraj,lrak,0
        if (mh /= 0) call act_cloop_g(12,mh,lrai,lraj,lrak,0)
      end do
    end if
    if (lraj > norb_inn-2) cycle
    do lrak=lraj+1,norb_inn
      lmk = lsm_inn(lrak)
      lmk = Mul(lmij,lmk)
      do lral=lrak+1,norb_inn
        lml = lsm_inn(lral)
        lml = Mul(lmk,lml)
        if (lml /= 1) cycle
        ! line=4  a&r--b&r--b^r--a^r
        call head_ar_at_given_orb(mh,lrai)
        call link_c1_to_given_orb(mh,lrai+1,lraj-1)
        call link_b4_at_given_orb(mh)
        logic_br(1:mh) = .true.
        call link_c2_to_given_orb(mh,lraj+1,lrak-1)
        call link_b2_at_given_orb(mh)
        call link_c1_to_given_orb(mh,lrak+1,lral-1)
        call tail_ar_at_given_orb(mh)
        !  write(u6,'(6i6)') 4,mh,lrai,lral,lraj,lrak
        if (mh /= 0) call act_cloop_g(4,mh,lrai,lral,lraj,lrak)
        !---------------------------------------------------------------
        ! line=6  a&r--b&l--b^r--a^l
        call head_ar_at_given_orb(mh,lrai)
        call link_c1_to_given_orb(mh,lrai+1,lraj-1)
        call link_b3_at_given_orb(mh)
        logic_br(1:mh) = .true.
        call link_c2_to_given_orb(mh,lraj+1,lrak-1)
        call link_b2_at_given_orb(mh)
        call link_c1_to_given_orb(mh,lrak+1,lral-1)
        call tail_al_at_given_orb(mh)
        !  write(u6,'(6i6)') 6,mh,lrai,lral,lraj,lrak
        if (mh /= 0) call act_cloop_g(6,mh,lrai,lral,lraj,lrak)
        !---------------------------------------------------------------
        ! line=7 a&r--b&l--b^l--a^r
        call head_ar_at_given_orb(mh,lrai)
        call link_c1_to_given_orb(mh,lrai+1,lraj-1)
        call link_b3_at_given_orb(mh)
        logic_br(1:mh) = .true.
        call link_c2_to_given_orb(mh,lraj+1,lrak-1)
        call link_b1_at_given_orb(mh)
        call link_c1_to_given_orb(mh,lrak+1,lral-1)
        call tail_ar_at_given_orb(mh)
        !  write(u6,'(6i6)') 7,mh,lrai,lral,lraj,lrak
        if (mh /= 0) call act_cloop_g(7,mh,lrai,lral,lraj,lrak)
        !---------------------------------------------------------------
      end do
    end do
  end do
end do

end subroutine cloop_in_act_g
