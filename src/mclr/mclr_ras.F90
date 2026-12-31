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

!> RAS-specific parts of the MCLR response: the orbital types (Orb_Type,
!> Num_Orb_Type, Num_Orb_Below) and whether active-active rotations exist
!> (Has_RAS_Rotations), and the orbital-CI block of the metric S[2] of the
!> time-dependent (TD) linear response.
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
use input_mclr, only: nBas
use Constants, only: Zero, Two
use Definitions, only: wp, iwp

implicit none
private

! the orbital types of Orb_Type: inactive, the active spaces 1..nAct_Types
! (RAS1, RAS2, RAS3), secondary. The rotations between orbitals of the same
! type are redundant.
integer(kind=iwp), parameter :: nAct_Types = 3, Orb_Inact = 0, Orb_Sec = nAct_Types+1

public :: Has_RAS_Rotations, nAct_Types, Num_Orb_Below, Num_Orb_Type, Orb_Inact, Orb_Sec, Orb_Type, TD_RAS_Act_Kappa, &
          TD_RAS_Metric_Kappa

contains

!> .true. if some symmetry has RAS1 or RAS3 orbitals, i.e. if rotations
!> between active orbitals (of different RAS spaces) are part of the
!> orbital response (static and TD).
function Has_RAS_Rotations() result(RAS)
  logical(kind=iwp) :: RAS
  RAS = any(nRs1(1:nSym) /= 0) .or. any(nRs3(1:nSym) /= 0)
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
  select case (iT)
    case (Orb_Inact)
      n = nIsh(iS)
    case (1)
      n = nRs1(iS)
    case (2)
      n = nRs2(iS)
    case (3)
      n = nRs3(iS)
    case default
      n = 0
      call SysAbendMsg('Num_Orb_Type','not an occupied orbital type',' ')
  end select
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
