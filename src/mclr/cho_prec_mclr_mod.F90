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
! Copyright (C) Mickael G. Delcey                                      *
!               2026, Roland Lindh                                     *
!***********************************************************************

!***********************************************************************
! Module Cho_Prec_MCLR_Mod: the 2-electron integrals of the Cholesky preconditioner of MCLR.
!***********************************************************************

module Cho_Prec_MCLR_Mod

use Fock_Builder, only: Ext_IntJK2, Fock_Build, Fock_Dens, Fock_ErrMem, Fock_Extra, Fock_Extra_Size, Fock_Extra_Work, &
                        Fock_JK2_MemFrac, Fock_OK, Fock_Opt, JK2_Pairs_Diag, JK2_Pairs_Lower
use Cholesky, only: nBas, nSym
use Data_structures, only: Allocate_DT, Deallocate_DT, DSBA_Type
use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
private

public :: CHO_Prec_MCLR

contains

!***********************************************************************
subroutine CHO_Prec_MCLR(CMO,nCMO,nIsh,nAsh,nOrb,LuChoInt)
! The integrals read by preci_cho and preca_cho:
!   LuChoInt(1): (ii|pq) and (ip|iq), i inactive, p, q non-inactive
!   LuChoInt(2): (tu|pq) and (tp|uq), t <= u active, p, q all orbitals
! computed by Fock_Build as two Ext_IntJK2 extras (inactive: JK2_Pairs_Diag, active:
! JK2_Pairs_Lower) in one pass over the Cholesky vectors; the records of Res (module Cho_JK2)
! are the records the readers expect. If the results and accumulators do not fit
! (Fock_Extra_Size + Fock_Extra_Work against Fock_JK2_MemFrac of the free memory, the rule of the
! backend), the pairs are split into consecutive u ranges (Ext%iU0) over several passes, inactive
! orbitals first; each pass appends its slice of the records.
!   CMO (in)  MO coefficients, per irrep nBas x nOrb (nCMO = sum nBas*nOrb)
!   nIsh, nAsh, nOrb (in) per irrep; LuChoInt (in) the two units
! The readers assume nBas columns per irrep (records of nBas^2); MCLR stops for deleted orbitals
! (setup_mclr), so nOrb = nBas here; P is filled from the nOrb columns of CMO and zero beyond.

  integer(kind=iwp), intent(in) :: nCMO, nIsh(8), nAsh(8), nOrb(8), LuChoInt(2)
  real(kind=wp), intent(in) :: CMO(nCMO)
# include "warnings.h"
  integer(kind=iwp) :: iAdr(2), iOff, irc, iS, iX, LWORK, nDone(8,2), nPass, nTot(8,2)
  real(kind=wp) :: Budget, cJ(0,0), cK(0,0)
  logical(kind=iwp) :: Added
  character(len=20) :: Txt
  type(DSBA_Type), target :: AF(2), AP(2), P
  type(Fock_Dens) :: Dens(0)
  type(DSBA_Type) :: F(0)
  type(Fock_Extra) :: Ext(2)
  type(Fock_Opt) :: Opt
  real(kind=wp), allocatable, target :: Res1(:), Res2(:)

  ! the MO set p, q: all nBas columns (zero beyond nOrb)
  call Allocate_DT(P,nBas,nBas,nSym,Label='P')
  P%A0(:) = Zero
  iOff = 0
  do iS=1,nSym
    P%SB(iS)%A2(:,1:nOrb(iS)) = reshape(CMO(iOff+1:iOff+nBas(iS)*nOrb(iS)),[nBas(iS),nOrb(iS)])
    iOff = iOff+nBas(iS)*nOrb(iS)
  end do

  ! the full orbital sets t, u (orbital first): 1 inactive, 2 active
  nTot(:,:) = 0
  nTot(1:nSym,1) = nIsh(1:nSym)
  nTot(1:nSym,2) = nAsh(1:nSym)
  call Allocate_DT(AF(1),nTot(:,1),nBas,nSym,Label='AF1')
  call Allocate_DT(AF(2),nTot(:,2),nBas,nSym,Label='AF2')
  do iS=1,nSym
    AF(1)%SB(iS)%A2(:,:) = transpose(P%SB(iS)%A2(:,1:nIsh(iS)))
    AF(2)%SB(iS)%A2(:,:) = transpose(P%SB(iS)%A2(:,nIsh(iS)+1:nIsh(iS)+nAsh(iS)))
  end do

  ! the two extras: inactive (diagonal pairs, non-inactive columns), active (t <= u, all columns)
  Ext(1)%Kind = Ext_IntJK2
  Ext(1)%Pairs = JK2_Pairs_Diag
  Ext(1)%P => P
  Ext(1)%iP0(1:nSym) = nIsh(1:nSym)
  Ext(1)%nP(1:nSym) = nBas(1:nSym)-nIsh(1:nSym)
  Ext(2)%Kind = Ext_IntJK2
  Ext(2)%Pairs = JK2_Pairs_Lower
  Ext(2)%P => P
  Ext(2)%iP0(:) = 0
  Ext(2)%nP(1:nSym) = nBas(1:nSym)

  nDone(:,:) = 0
  iAdr(:) = 0
  nPass = 0
  do while (any(nDone(1:nSym,:) < nTot(1:nSym,:)))

    ! the u ranges of this pass (see Pass_Ranges), sized with the backend's memory rule
    ! (the free memory as the backend will see it: without the copies AP of this pass)
    call mma_maxDBLE(LWORK)
    Budget = Fock_JK2_MemFrac*real(LWORK-sum(nTot(1:nSym,:)*spread(nBas(1:nSym),2,2)),kind=wp)
    do iX=1,2
      Ext(iX)%A => AF(iX)
      Ext(iX)%nA(:) = 0
      Ext(iX)%iU0(:) = 0
    end do
    Added = .false.
    do iX=1,2
      call Pass_Ranges(Ext,iX,nTot(:,iX),nDone(:,iX),Budget,Added)
    end do
    if (.not. Added) then
      write(u6,*) 'CHO_Prec_MCLR: insufficient memory for one orbital pair of the preconditioner integrals'
      write(u6,*) 'free memory (words) = ',LWORK,', usable fraction = ',Fock_JK2_MemFrac
      call Quit(_RC_MEMORY_ERROR_)
    end if

    ! orbitals 1..nA of each set for this pass, and the results
    do iX=1,2
      call Allocate_DT(AP(iX),Ext(iX)%nA,nBas,nSym,Label='AP')
      do iS=1,nSym
        AP(iX)%SB(iS)%A2(:,:) = AF(iX)%SB(iS)%A2(1:Ext(iX)%nA(iS),:)
      end do
      Ext(iX)%A => AP(iX)
    end do
    call mma_allocate(Res1,max(1,Fock_Extra_Size(Ext(1))),Label='Res1')
    call mma_allocate(Res2,max(1,Fock_Extra_Size(Ext(2))),Label='Res2')
    Ext(1)%Res => Res1(1:Fock_Extra_Size(Ext(1)))
    Ext(2)%Res => Res2(1:Fock_Extra_Size(Ext(2)))

    call Fock_Build(irc,Dens,F,cJ,cK,Opt,Ext)
    nPass = nPass+1
    if (irc == Fock_ErrMem) then
      write(u6,*) 'CHO_Prec_MCLR: insufficient memory in Fock_Build (see the message above)'
      call Quit(_RC_MEMORY_ERROR_)
    else if (irc /= Fock_OK) then
      write(Txt,'(A,I3)') 'rc = ',irc
      call SysAbendMsg('CHO_Prec_MCLR','Fock_Build failed',Txt)
    end if

    ! append the slices of the records
    if (size(Ext(1)%Res,kind=iwp) > 0) call DDAFILE(LuChoInt(1),1,Ext(1)%Res,size(Ext(1)%Res,kind=iwp),iAdr(1))
    if (size(Ext(2)%Res,kind=iwp) > 0) call DDAFILE(LuChoInt(2),1,Ext(2)%Res,size(Ext(2)%Res,kind=iwp),iAdr(2))

    call mma_deallocate(Res2)
    call mma_deallocate(Res1)
    do iX=1,2
      call Deallocate_DT(AP(iX))
      nDone(1:nSym,iX) = nDone(1:nSym,iX)+(Ext(iX)%nA(1:nSym)-Ext(iX)%iU0(1:nSym))
    end do
  end do

  if (nPass > 1) then
    write(u6,'(1X,A,I4,A)') 'CHO_Prec_MCLR: the preconditioner integrals were computed in ',nPass, &
                            ' passes over the Cholesky vectors (memory)'
    ! checked by the test of the multi-pass path (only recorded then, so that the references of
    ! the one-pass runs do not change)
    call Add_Info('CHOPREC_NPASS',[real(nPass,kind=wp)],1,0)
  end if

  call Deallocate_DT(AF(2))
  call Deallocate_DT(AF(1))
  call Deallocate_DT(P)

end subroutine CHO_Prec_MCLR

!***********************************************************************
subroutine Pass_Ranges(Ext,iX,nTot,nDone,Budget,Added)
! Extends the u range of extra iX for the current pass, one u at a time while the results and
! accumulators of both extras (Fock_Extra_Size + Fock_Extra_Work) stay within Budget. The records
! are ordered by irrep, so irrep iS gets a range only when the irreps before it are complete, and
! the range starts where the previous passes stopped (iU0 = nDone).
!   Ext (inout)  the extras; Ext(iX)%nA and %iU0 are set, Ext(iX)%A must hold >= nTot orbitals
!   iX (in); nTot, nDone (in) orbitals per irrep in all and done; Budget (in) words
!   Added (inout) set to .true. if at least one pair was added

  type(Fock_Extra), intent(inout) :: Ext(2)
  integer(kind=iwp), intent(in) :: iX, nTot(8), nDone(8)
  real(kind=wp), intent(in) :: Budget
  logical(kind=iwp), intent(inout) :: Added
  integer(kind=iwp) :: iS

  do iS=1,nSym
    if (nDone(iS) == nTot(iS)) cycle
    Ext(iX)%iU0(iS) = nDone(iS)
    Ext(iX)%nA(iS) = nDone(iS)
    do while (Ext(iX)%nA(iS) < nTot(iS))
      Ext(iX)%nA(iS) = Ext(iX)%nA(iS)+1
      if (real(Cost(Ext),kind=wp) > Budget) then
        Ext(iX)%nA(iS) = Ext(iX)%nA(iS)-1
        exit
      end if
      Added = .true.
    end do
    if (Ext(iX)%nA(iS) == Ext(iX)%iU0(iS)) then
      ! nothing of this irrep fits: no range here
      Ext(iX)%nA(iS) = 0
      Ext(iX)%iU0(iS) = 0
    end if
    if (Ext(iX)%nA(iS) < nTot(iS)) exit
  end do

end subroutine Pass_Ranges

!***********************************************************************
function Cost(Ext)
! Words of results and accumulators of both extras (the quantities of the backend's memory rule).

  integer(kind=iwp) :: Cost
  type(Fock_Extra), intent(in) :: Ext(2)
  integer(kind=iwp) :: iX

  Cost = 0
  do iX=1,2
    Cost = Cost+Fock_Extra_Size(Ext(iX))+Fock_Extra_Work(Ext(iX),nBas)
  end do

end function Cost

end module Cho_Prec_MCLR_Mod
