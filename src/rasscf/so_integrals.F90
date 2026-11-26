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
!> are made by the integral transformation of CASPT2/MCLR
!> (transform_util: conventional or Cholesky, written to MOLINT) and
!> read back block by block with COUL and EXCH.
!> Frozen orbitals are included as (non-rotated) inactive orbitals, so that
!> their Coulomb and exchange contributions are there: per irrep the
!> orbitals are 1..nOrbSO = nFro+nOrb (frozen, inactive, active,
!> secondary; deleted excluded), occupied ones 1..nOccSO = nFro+nIsh+nAsh.

module SO_Integrals

use Definitions, only: wp, iwp, u6

implicit none
private

integer(kind=iwp) :: LuIntM_SO = -1, LuHlf(3) = -1
real(kind=wp), allocatable, target :: CMO_SO(:)
real(kind=wp), allocatable :: Scr(:)
!> orbitals and occupied orbitals per irrep of the transformation (with frozen ones)
integer(kind=iwp) :: nOrbSO(8) = 0, nOccSO(8) = 0

public :: nOccSO, nOrbSO, SO_Get_J, SO_Get_K, SO_Integrals_Free, SO_Spaces, SO_Transform

contains

!> Transform the integrals for the orbitals CMO (square, per irrep, as in RASSCF)
subroutine SO_Transform(CMO)
  use transform_procedures, only: SetUp_CASPT2_Tra
  use caspt2_module, only: OutFmt
  use Orbital_Spaces, only: nAsh, nBas, nDel, nFro, nIsh, nSym, nTot2
  use stdalloc, only: mma_allocate
  use Cholesky, only: ChFracMem
  real(kind=wp), intent(in) :: CMO(nTot2)
  integer(kind=iwp) :: iRc, MaxOrb, nData, nDelPT_Save(8), nFroPT_Save(8), nIsh_Save(8), nIshF(8), nNoFro(8)
  logical(kind=iwp) :: DoCholesky, Have_DelPT, Have_FroPT
  integer(kind=iwp), external :: IsFreeUnit

  call SO_Integrals_Free()
  call SO_Spaces()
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
  ! the Cholesky transformation takes the orbital spaces from the runfile
  call DecideOnCholesky(DoCholesky)
  if (DoCholesky) then
    call qpg_iArray('nFroPT',Have_FroPT,nData)
    if (Have_FroPT) call Get_iArray('nFroPT',nFroPT_Save,nSym)
    call qpg_iArray('nDelPT',Have_DelPT,nData)
    if (Have_DelPT) call Get_iArray('nDelPT',nDelPT_Save,nSym)
    call Get_iArray('nIsh',nIsh_Save,nSym)
    call Put_iArray('nFroPT',nNoFro,nSym)
    call Put_iArray('nDelPT',nDel,nSym)
    call Put_iArray('nIsh',nIshF,nSym)
  end if
  ! (rs|kl) and (rk|sl), the latter also for r, s virtual (Exch-2)
  call TraCtl_Drv(2,.true.,1)
  ! the Cholesky transformation finalizes the Cholesky information
  ! (Cho_X_Final) that RASSCF still needs: initialize it again
  if (DoCholesky) then
    if (Have_FroPT) call Put_iArray('nFroPT',nFroPT_Save,nSym)
    if (Have_DelPT) call Put_iArray('nDelPT',nDelPT_Save,nSym)
    call Put_iArray('nIsh',nIsh_Save,nSym)
    call Cho_X_Init(iRc,ChFracMem)
    if (iRc /= 0) then
      write(u6,*) 'SO_Transform: Cho_X_Init failed, rc =',iRc
      call Abend()
    end if
  end if
  MaxOrb = max(1,maxval(nOrbSO(1:nSym)))
  call mma_allocate(Scr,MaxOrb**2,Label='SO_Scr')
end subroutine SO_Transform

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
  if (size(J) == 0) return
  call COUL(iSymR,iSymS,iSymK,iSymL,kk,ll,J,Scr)
end subroutine SO_Get_J

!> K(r,s) = (rk|sl)
subroutine SO_Get_K(iSymR,iSymS,iSymK,iSymL,kk,ll,K)
  integer(kind=iwp), intent(in) :: iSymR, iSymS, iSymK, iSymL, kk, ll
  real(kind=wp), intent(out) :: K(nOrbSO(iSymR),nOrbSO(iSymS))
  if (size(K) == 0) return
  call EXCH(iSymR,iSymK,iSymS,iSymL,kk,ll,K,Scr)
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
end subroutine SO_Integrals_Free

end module SO_Integrals
