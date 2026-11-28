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
! Copyright (C) 2026, Roland Lindh                                     *
!***********************************************************************
!  SO_Integrals
!
!> @brief
!>   Two-electron integrals of the second-order (Werner-Meyer-Knowles)
!>   MCSCF optimizer.
!>
!> @details
!> For the current orbitals, the operator matrices
!>   J^kl_rs = (rs|kl)   and   K^kl_rs = (rk|sl),
!> k, l occupied (inactive and active), r, s all (correlated) orbitals,
!> are made, for conventional integrals, by the integral transformation of
!> CASPT2/MCLR (transform_util, written to MOLINT) and read back block by
!> block with COUL and EXCH; with Cholesky (or RI) vectors from the MO
!> Cholesky vectors L^J_pq (all orbitals, kept in memory):
!>   J^kl_rs = sum_J L^J_rs L^J_kl,   K^kl_rs = sum_J L^J_rk L^J_sl.
!> Frozen orbitals are included as (non-rotated) inactive orbitals, so that
!> their Coulomb and exchange contributions are there: per irrep the
!> orbitals are 1..nOrbSO = nFro+nOrb (frozen, inactive, active,
!> secondary; deleted excluded), occupied ones 1..nOccSO = nFro+nIsh+nAsh.

module SO_Integrals

use Symmetry_Info, only: Mul
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
private

integer(kind=iwp) :: LuIntM_SO = -1, LuHlf(3) = -1
real(kind=wp), allocatable, target :: CMO_SO(:)
real(kind=wp), allocatable :: Scr(:)
!> orbitals and occupied orbitals per irrep of the transformation (with frozen ones)
integer(kind=iwp) :: nOrbSO(8) = 0, nOccSO(8) = 0
!> MO Cholesky vectors, per compound irrep JSym: LMO(JSym)%A(pq,J), p in irrep
!> i, q in irrep Mul(i,JSym), pq = iOffPQ(i,JSym)+p+nOrbSO(i)*(q-1)
type LMO_Block
  real(kind=wp), allocatable :: A(:,:)
end type LMO_Block
type(LMO_Block) :: LMO(8)
integer(kind=iwp) :: iOffPQ(8,8) = 0, nPQ(8) = 0
logical(kind=iwp) :: Use_Cho = .false.

public :: nOccSO, nOrbSO, SO_Get_J, SO_Get_K, SO_Integrals_Free, SO_Integrals_Need, SO_Spaces, SO_Transform

contains

!> Transform the integrals for the orbitals CMO (square, per irrep, as in RASSCF)
subroutine SO_Transform(CMO)
  use transform_procedures, only: SetUp_CASPT2_Tra
  use caspt2_module, only: OutFmt
  use Orbital_Spaces, only: nAsh, nBas, nDel, nFro, nIsh, nSym, nTot2
  use stdalloc, only: mma_allocate
  real(kind=wp), intent(in) :: CMO(nTot2)
  integer(kind=iwp) :: MaxOrb, nIshF(8), nNoFro(8)
  integer(kind=iwp), external :: IsFreeUnit

  call SO_Integrals_Free()
  call SO_Spaces()
  call DecideOnCholesky(Use_Cho)
  if (Use_Cho) then
    call SO_Cho_MO(CMO)
    return
  end if
  call mma_allocate(CMO_SO,nTot2,Label='CMO_SO')
  CMO_SO(:) = CMO(:)
  LuIntM_SO = IsFreeUnit(80)
  call DaName_MF_wa(LuIntM_SO,'MOLINT')
  LuHlf(1) = IsFreeUnit(LuIntM_SO+1)
  LuHlf(2) = IsFreeUnit(LuHlf(1)+1)
  LuHlf(3) = IsFreeUnit(LuHlf(2)+1)
  ! frozen orbitals as inactive ones
  nNoFro(:) = 0
  nIshF(1:nSym) = nIsh(1:nSym)+nFro(1:nSym)
  call SetUp_CASPT2_Tra(nSym,nBas,nOrbSO,nIshF,nAsh,nNoFro,nDel,CMO_SO,nTot2,LuIntM_SO,LuHlf(1),LuHlf(2),LuHlf(3))
  OutFmt = 'DEFAULT '
  ! (rs|kl) and (rk|sl), the latter also for r, s virtual (Exch-2)
  call TraCtl_Drv(2,.true.,1)
  MaxOrb = max(1,maxval(nOrbSO(1:nSym)))
  call mma_allocate(Scr,MaxOrb**2,Label='SO_Scr')
end subroutine SO_Transform

!> Memory (number of reals) that SO_Transform keeps for the integrals: the MO
!> Cholesky vectors LMO (all pq, all vectors), or nothing for conventional
!> integrals (on MOLINT, read block by block)
function SO_Integrals_Need() result(nNeed)
  use Cholesky, only: NumCho
  use Orbital_Spaces, only: nSym
  integer(kind=iwp) :: nNeed
  integer(kind=iwp) :: i, JSym
  logical(kind=iwp) :: Cho
  call SO_Spaces()
  call DecideOnCholesky(Cho)
  nNeed = 0
  if (.not. Cho) return
  do JSym=1,nSym
    do i=1,nSym
      nNeed = nNeed+nOrbSO(i)*nOrbSO(Mul(i,JSym))*NumCho(JSym)
    end do
  end do
end function SO_Integrals_Need

!> The orbital spaces of the transformation (frozen orbitals included)
subroutine SO_Spaces()
  use Orbital_Spaces, only: nAsh, nFro, nIsh, nOrb, nSym
  nOrbSO(:) = 0
  nOccSO(:) = 0
  nOrbSO(1:nSym) = nFro(1:nSym)+nOrb(1:nSym)
  nOccSO(1:nSym) = nFro(1:nSym)+nIsh(1:nSym)+nAsh(1:nSym)
end subroutine SO_Spaces

!> J(r,s) = (rs|kl), r in irrep iSymR, s in irrep iSymS, k (l) the
!> kk-th (ll-th) occupied orbital of irrep iSymK (iSymL)
subroutine SO_Get_J(iSymR,iSymS,iSymK,iSymL,kk,ll,J)
  integer(kind=iwp), intent(in) :: iSymR, iSymS, iSymK, iSymL, kk, ll
  real(kind=wp), intent(out) :: J(nOrbSO(iSymR),nOrbSO(iSymS))
  integer(kind=iwp) :: JS, nR, nS
  if (size(J) == 0) return
  if (Use_Cho) then
    JS = Mul(iSymK,iSymL)
    nR = nOrbSO(iSymR)
    nS = nOrbSO(iSymS)
    if ((Mul(iSymR,iSymS) /= JS) .or. (.not. allocated(LMO(JS)%A))) then
      J(:,:) = Zero
      return
    end if
    call DGEMV_('N',nR*nS,size(LMO(JS)%A,2),One,LMO(JS)%A(iOffPQ(iSymR,JS)+1,1),nPQ(JS), &
                LMO(JS)%A(iOffPQ(iSymK,JS)+kk+nOrbSO(iSymK)*(ll-1),1),nPQ(JS),Zero,J,1)
    ! in parallel runs each process has its own vectors
    call GAdGOp(J,size(J),'+')
  else
    call COUL(iSymR,iSymS,iSymK,iSymL,kk,ll,J,Scr)
  end if
end subroutine SO_Get_J

!> K(r,s) = (rk|sl)
subroutine SO_Get_K(iSymR,iSymS,iSymK,iSymL,kk,ll,K)
  integer(kind=iwp), intent(in) :: iSymR, iSymS, iSymK, iSymL, kk, ll
  real(kind=wp), intent(out) :: K(nOrbSO(iSymR),nOrbSO(iSymS))
  integer(kind=iwp) :: JS, nR, nS
  if (size(K) == 0) return
  if (Use_Cho) then
    JS = Mul(iSymR,iSymK)
    nR = nOrbSO(iSymR)
    nS = nOrbSO(iSymS)
    if ((Mul(iSymS,iSymL) /= JS) .or. (.not. allocated(LMO(JS)%A))) then
      K(:,:) = Zero
      return
    end if
    call DGEMM_('N','T',nR,nS,size(LMO(JS)%A,2),One,LMO(JS)%A(iOffPQ(iSymR,JS)+1+nR*(kk-1),1),nPQ(JS), &
                LMO(JS)%A(iOffPQ(iSymS,JS)+1+nS*(ll-1),1),nPQ(JS),Zero,K,nR)
    call GAdGOp(K,size(K),'+')
  else
    call EXCH(iSymR,iSymK,iSymS,iSymL,kk,ll,K,Scr)
  end if
end subroutine SO_Get_K

subroutine SO_Integrals_Free()
  use stdalloc, only: mma_deallocate
  integer(kind=iwp) :: i
  if (LuIntM_SO > 0) then
    call DaClos(LuIntM_SO)
    LuIntM_SO = -1
  end if
  do i=1,3
    if (LuHlf(i) > 0) then
      call DaClos(LuHlf(i))
      LuHlf(i) = -1
    end if
  end do
  call mma_deallocate(CMO_SO,safe='*')
  call mma_deallocate(Scr,safe='*')
  do i=1,8
    if (allocated(LMO(i)%A)) deallocate(LMO(i)%A)
  end do
  nPQ(:) = 0
  iOffPQ(:,:) = 0
  Use_Cho = .false.
end subroutine SO_Integrals_Free

!> The MO Cholesky vectors of all orbitals (frozen ones included) in memory
subroutine SO_Cho_MO(CMO)
  use Cholesky, only: InfVec, nDimRS, NumCho
  use Data_Structures, only: Allocate_DT, Deallocate_DT, DSBA_Type, SBA_Type
  use Orbital_Spaces, only: nBas, nSym, nTot2
  use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
  real(kind=wp), intent(in) :: CMO(nTot2)
  integer(kind=iwp) :: i, iBatch, iOffC, irc, IREDC, iSym, iVrs, IVEC2, jv, JNUM, JRED, JSym, JVEC, k, LRead, LWork, MUSED, &
                       mVec, nBatch, nRS, NUMV, nVec, nVrs, p_
  type(DSBA_Type) :: CMOT(1)
  type(SBA_Type) :: ChoT(1)
  real(kind=wp), allocatable :: Lrs(:)
  integer(kind=iwp), parameter :: iLoc = 3

  ! transposed orbitals C(p,mu), p = 1..nOrbSO (frozen first)
  call Allocate_DT(CMOT(1),nOrbSO,nBas,nSym)
  iOffC = 0
  do iSym=1,nSym
    do p_=1,nOrbSO(iSym)
      CMOT(1)%SB(iSym)%A2(p_,:) = CMO(iOffC+nBas(iSym)*(p_-1)+1:iOffC+nBas(iSym)*p_)
    end do
    iOffC = iOffC+nBas(iSym)**2
  end do
  do JSym=1,nSym
    nPQ(JSym) = 0
    do i=1,nSym
      iOffPQ(i,JSym) = nPQ(JSym)
      nPQ(JSym) = nPQ(JSym)+nOrbSO(i)*nOrbSO(Mul(i,JSym))
    end do
    if ((NumCho(JSym) < 1) .or. (nPQ(JSym) == 0)) cycle
    allocate(LMO(JSym)%A(nPQ(JSym),NumCho(JSym)))
    LMO(JSym)%A(:,:) = Zero
    mVec = 0
    do i=1,nSym
      mVec = mVec+nOrbSO(i)*nBas(Mul(i,JSym))
    end do
    IREDC = -1
    do JRED=InfVec(1,2,JSym),InfVec(NumCho(JSym),2,JSym)
      call Cho_X_nVecRS(JRED,JSym,iVrs,nVrs)
      if (nVrs == 0) cycle
      if (nVrs < 0) call SO_Cho_Error('Cho_X_nVecRS',nVrs)
      call Cho_X_SetRed(irc,iLoc,JRED)
      if (irc /= 0) call SO_Cho_Error('Cho_X_SetRed',irc)
      IREDC = JRED
      nRS = nDimRS(JSym,JRED)
      call mma_maxDBLE(LWork)
      nVec = min((LWork/2)/(nRS+mVec+1),nVrs)
      if (nVec < 1) call SO_Cho_Error('memory',LWork)
      LRead = nRS*nVec
      call mma_allocate(Lrs,LRead,Label='SO_Lrs')
      nBatch = (nVrs-1)/nVec+1
      do iBatch=1,nBatch
        if (iBatch == nBatch) then
          JNUM = nVrs-nVec*(nBatch-1)
        else
          JNUM = nVec
        end if
        JVEC = nVec*(iBatch-1)+iVrs
        IVEC2 = JVEC-1+JNUM
        call CHO_VECRD(Lrs,LRead,JVEC,IVEC2,JSym,NUMV,IREDC,MUSED)
        if ((NUMV <= 0) .or. (NUMV /= JNUM)) call SO_Cho_Error('CHO_VECRD',NUMV)
        ! L(p,b,J), p in irrep i, b in irrep Mul(i,JSym)
        call Allocate_DT(ChoT(1),nOrbSO,nBas,JNUM,JSym,nSym,0)
        ChoT(1)%A0(:) = Zero
        call Cho_X_getVtra(irc,Lrs,LRead,JVEC,JNUM,JSym,0,IREDC,1,1,CMOT,ChoT,.false.)
        if (irc /= 0) call SO_Cho_Error('Cho_X_getVtra',irc)
        do i=1,nSym
          k = Mul(i,JSym)
          if (nOrbSO(i)*nOrbSO(k)*nBas(k) == 0) cycle
          do jv=1,JNUM
            call DGEMM_('N','T',nOrbSO(i),nOrbSO(k),nBas(k),One,ChoT(1)%SB(i)%A3(:,:,jv),nOrbSO(i),CMOT(1)%SB(k)%A2,nOrbSO(k), &
                        Zero,LMO(JSym)%A(iOffPQ(i,JSym)+1,JVEC-1+jv),nOrbSO(i))
          end do
        end do
        call Deallocate_DT(ChoT(1))
      end do
      call mma_deallocate(Lrs)
    end do
  end do
  call Deallocate_DT(CMOT(1))

end subroutine SO_Cho_MO

subroutine SO_Cho_Error(What,iCode)
  character(len=*), intent(in) :: What
  integer(kind=iwp), intent(in) :: iCode
  write(u6,*) 'SO_Cho_MO: error in '//What//', code',iCode
  call Abend()
end subroutine SO_Cho_Error

end module SO_Integrals
