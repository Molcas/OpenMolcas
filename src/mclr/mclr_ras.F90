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

!> RAS- and GAS-specific parts of the MCLR response: the orbital types
!> (Set_Orb_Types, Orb_Type, Num_Orb_Type, Num_Orb_Below) and whether
!> active-active rotations exist (Has_RAS_Rotations), and the orbital-CI
!> block of the metric S[2] of the time-dependent (TD) linear response.
!>
!> The TD response solves (E[2] - omega S[2]) x = b, x = (kappa, c, cbar),
!> with the orbital rotations kappa_pq (both p,q orders, see Compress) and
!> the two halves c, cbar of the CI part. For CASSCF every rotation kept in
!> kappa leads out of the CI space, and the orbital-CI block of S[2],
!>   S[2](pq,c) = <0|[E_pq^+, |c><0|]|0> = <0|E_qp|c>,
!>   S[2](pq,cbar) = -<c|E_qp|0>,
!> vanishes, so WfCtl_td applies omega only in the orbital-orbital block
!> (RInt_td) and in the CI-CI block. For RAS the rotations between active
!> orbitals of different RAS spaces stay largely inside the RAS CI space
!> (e.g. RAS1 -> RAS3 single excitations), and the block is not zero.
!> Without it the pencil (E[2],S[2]) has spurious poles far below the
!> excitation energies, E[2] - omega S[2] is indefinite already at small
!> omega, and the PCG does not converge.
!>
!> Only the active-active part of kappa contributes; the routines are
!> called only if some symmetry has RAS1 or RAS3 orbitals
!> (Has_RAS_Rotations), so
!> CASSCF is unchanged. The factor -2 omega (and its sign per half)
!> follows the scaling of the other two omega terms of WfCtl_td.

module MCLR_RAS

use Symmetry_Info, only: Mul
use MCLR_Data, only: ipMat, nA, nDens, nNA
use Orbital_Spaces, only: nAsh, nIsh, nSym
use CI_Input, only: nRs1, nRs2, nRs3
use CI_Lib_Info, only: CI_Lib_Space
use CI_Space_Def, only: Space_Binding
use input_mclr, only: nBas
use Molcas, only: MxGAS, MxSym
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, Two
use Definitions, only: wp, iwp, u6

implicit none
private

! the orbital types of Orb_Type: inactive, the active spaces 1..nAct_Types,
! secondary. The rotations between orbitals of the same type are redundant.
! The active spaces (Set_Orb_Types; nOrb_Act(iS,iT): the orbitals of
! symmetry iS): RAS1, RAS2, RAS3, or for GAS the partitions of the CI space.
integer(kind=iwp), parameter :: Orb_Inact = 0
integer(kind=iwp), protected :: nAct_Types = 0, Orb_Sec = 1
! Act_Rot: see Has_RAS_Rotations
integer(kind=iwp) :: nOrb_Act(MxSym,MxGAS) = 0
logical(kind=iwp) :: Act_Rot = .false.

public :: Has_RAS_Rotations, nAct_Types, Num_Orb_Below, Num_Orb_Type, Orb_Inact, Orb_Sec, Orb_Type, Set_Orb_Types, &
          TD_RAS_Act_Kappa, TD_RAS_Metric_Kappa

contains

!> The active spaces of the CI state iState, once after the reference has
!> been read: RAS1, RAS2 and RAS3, or for GAS and for HEXS/DEXS
!> (CI_Lib_Space(iState)%Space filled) the partitions of the CI space.
!> Partitions with a boundary that removes no CSF are one space: the
!> rotations between them are redundant and would make the orbital Hessian
!> singular. Stops if two partitions that are not neighbours are equivalent.
subroutine Set_Orb_Types(iState)
  integer(kind=iwp), intent(in) :: iState
  integer(kind=iwp) :: k, nPart
  real(kind=wp) :: nCSF
  logical(kind=iwp) :: Apart
  logical(kind=iwp), allocatable :: Binding(:)
  nOrb_Act(:,:) = 0
  nPart = CI_Lib_Space(iState)%Space%nPart
  if ((CI_Lib_Space(iState)%iRel == 0) .and. (CI_Lib_Space(iState)%Space%nRem == 0)) then
    nAct_Types = 3
    nOrb_Act(1:nSym,1) = nRs1(1:nSym)
    nOrb_Act(1:nSym,2) = nRs2(1:nSym)
    nOrb_Act(1:nSym,3) = nRs3(1:nSym)
    Act_Rot = any(nRs1(1:nSym) /= 0) .or. any(nRs3(1:nSym) /= 0)
  else
    call mma_allocate(Binding,nPart,Label='Binding')
    call Space_Binding(CI_Lib_Space(iState)%Space,CI_Lib_Space(iState)%STSym,Binding,nCSF,Apart)
    if (Apart) then
      call WarningMessage(2,'MCLR: equivalent active spaces, separated only by HEXS or DEXS of a space between them.')
      write(u6,'(1X,A)') 'The rotations between their orbitals are redundant, which MCLR cannot treat in this case.'
      write(u6,'(1X,A)') 'Reorder the spaces, or use the keyword NUMErical of ALASKA for the gradient.'
      call Quit_OnUserError()
    end if
    if (nint(nCSF,kind=iwp) /= CI_Lib_Space(iState)%nCSF(CI_Lib_Space(iState)%STSym)) &
      call SysAbendMsg('Set_Orb_Types','the count of the CSFs differs from the CI length','')
    nAct_Types = 1
    do k=1,nPart
      nOrb_Act(1:nSym,nAct_Types) = nOrb_Act(1:nSym,nAct_Types)+CI_Lib_Space(iState)%Space%nOrb(1:nSym,k)
      if (Binding(k) .and. (k < nPart)) nAct_Types = nAct_Types+1
    end do
    call mma_deallocate(Binding)
    Act_Rot = (nAct_Types > 1)
  end if
  Orb_Sec = nAct_Types+1
end subroutine Set_Orb_Types

!> .true. if rotations between active orbitals (of different active spaces)
!> are part of the orbital response (static and TD): for RAS if some
!> symmetry has RAS1 or RAS3 orbitals, for GAS if there is more than one
!> space (Set_Orb_Types).
function Has_RAS_Rotations() result(RAS)
  logical(kind=iwp) :: RAS
  RAS = Act_Rot
end function Has_RAS_Rotations

!> The type of orbital iOrb (1..nOrb, inactive orbitals first) of symmetry
!> iS: Orb_Inact, its active space (1..nAct_Types) or Orb_Sec (secondary,
!> including any orbital beyond the active ones).
function Orb_Type(iS,iOrb) result(iT)
  integer(kind=iwp), intent(in) :: iS, iOrb
  integer(kind=iwp) :: iT, n
  n = 0
  do iT=Orb_Inact,nAct_Types
    n = n+Num_Orb_Type(iS,iT)
    if (iOrb <= n) return
  end do
  iT = Orb_Sec
end function Orb_Type

!> The number of orbitals of type iT (Orb_Inact or an active space) in
!> symmetry iS.
function Num_Orb_Type(iS,iT) result(n)
  integer(kind=iwp), intent(in) :: iS, iT
  integer(kind=iwp) :: n
  if (iT == Orb_Inact) then
    n = nIsh(iS)
  else if ((iT > Orb_Inact) .and. (iT <= nAct_Types)) then
    n = nOrb_Act(iS,iT)
  else
    n = 0
    call SysAbendMsg('Num_Orb_Type','not an occupied orbital type',' ')
  end if
end function Num_Orb_Type

!> The number of orbitals of symmetry iS with a type lower than iT (they
!> come first): 0 for the inactive orbitals, nIsh(iS) for the first active
!> space.
function Num_Orb_Below(iS,iT) result(n)
  integer(kind=iwp), intent(in) :: iS, iT
  integer(kind=iwp) :: jT, n
  n = 0
  do jT=Orb_Inact,iT-1
    n = n+Num_Orb_Type(iS,jT)
  end do
end function Num_Orb_Below

!> The active-active part of the orbital rotation matrix.
!> dKappa(nDens) (in): kappa of symmetry iSym in the ipMat layout (full
!> square blocks over the basis functions of each symmetry pair).
!> KapAA(nDens) (out): its elements with both indices active, zero else.
subroutine TD_RAS_Act_Kappa(dKappa,KapAA,iSym)
  real(kind=wp), intent(in) :: dKappa(nDens)
  real(kind=wp), intent(out) :: KapAA(nDens)
  integer(kind=iwp), intent(in) :: iSym
  integer(kind=iwp) :: iS, jS, k, t, u
  KapAA(:) = Zero
  do iS=1,nSym
    jS = Mul(iS,iSym)
    do u=1,nAsh(jS)
      do t=1,nAsh(iS)
        k = ipMat(iS,jS)+(nIsh(jS)+u-1)*nBas(iS)+nIsh(iS)+t-1
        KapAA(k) = dKappa(k)
      end do
    end do
  end do
end subroutine TD_RAS_Act_Kappa

!> CI -> kappa part of the orbital-CI metric block: Sc3(t,u) +=
!> -2 omega D(u,t) for the active orbitals t (symmetry iS) and u (symmetry
!> Mul(iS,iSym)).
!> Dens(nNA,nNA) (in): the transition one-particle density of CIDens_TD,
!> <0|E_tu|c> - <cbar|E_tu|0>, over the symmetry-ordered active orbitals
!> (index nA(iS)+t).
!> Sc3(nDens) (inout): the orbital part of the response vector (ipMat
!> layout), Omega (in) the frequency.
subroutine TD_RAS_Metric_Kappa(Dens,Sc3,iSym,Omega)
  real(kind=wp), intent(in) :: Dens(nNA,nNA), Omega
  real(kind=wp), intent(inout) :: Sc3(nDens)
  integer(kind=iwp), intent(in) :: iSym
  integer(kind=iwp) :: iS, jS, k, t, u
  do iS=1,nSym
    jS = Mul(iS,iSym)
    do u=1,nAsh(jS)
      do t=1,nAsh(iS)
        k = ipMat(iS,jS)+(nIsh(jS)+u-1)*nBas(iS)+nIsh(iS)+t-1
        Sc3(k) = Sc3(k)-Two*Omega*Dens(u+nA(jS),t+nA(iS))
      end do
    end do
  end do
end subroutine TD_RAS_Metric_Kappa

end module MCLR_RAS
