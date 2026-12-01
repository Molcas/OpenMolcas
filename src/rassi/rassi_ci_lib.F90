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

!> RASSI through the generic CI library (ci_lib_util): the transition
!> densities of two CI states from CI_Lib_Dens. The states of one CI graph
!> (same number of active electrons, spin and RAS restrictions, any
!> symmetries) with the library of the keyword CILIbrary (SGUGA or
!> Faroald); the spin pairs (S, S+-1) from a common determinant space of
!> Faroald. Under MOLCAS_CI_VERIFY=SIGMA they are compared with the
!> densities of RASSI's determinant code (rassi_sd_util).
module RASSI_CI_Lib

use Definitions, only: wp, iwp

implicit none
private

! Lib_Ready: the CI library is selected and has the orbital spaces;
! nLib_Pairs: the state pairs whose densities came from the library;
! nFaro_Vec: the CI vectors of pairs of one CI graph given to Faroald
integer(kind=iwp) :: nFaro_Vec = 0, nLib_Pairs = 0
logical(kind=iwp) :: Lib_Ready = .false.

public :: RASSI_CI_Check_Det_TDM1, RASSI_CI_Check_TDM1, RASSI_CI_Check_TDM2, RASSI_CI_Count_Pair, RASSI_CI_Det_Setup, &
          RASSI_CI_Det_TDM1, RASSI_CI_Overlap, RASSI_CI_Pair_Close, RASSI_CI_Pair_Setup, RASSI_CI_Report, RASSI_CI_Same_Graph, &
          RASSI_CI_Spin_Pair, RASSI_CI_TDM1, RASSI_CI_TDM2, RASSI_CI_To_Basis

contains

!> Select the CI library of RASSI (keyword CILIbrary: SGUGA, whose
!> split-graph basis is that of the CI vectors on the files, or Faroald)
!> and hand it the active orbital spaces
subroutine RASSI_CI_Lib_Init()

  use CI_Lib_Defs, only: CI_Lib_Faroald, CI_Lib_Select, CI_Lib_SGUGA
  use Cntrl, only: CILib
  use Orbital_Spaces, only: NSYM, OS_nAsh => NASH
  use rassi_data, only: NASH
  use Symmetry_Info, only: nIrrep

  if (Lib_Ready) return
  if (CILib == 'FAROALD') then
    call CI_Lib_Select(CI_Lib_Faroald)
  else
    call CI_Lib_Select(CI_Lib_SGUGA)
  end if
  NSYM = nIrrep
  OS_nAsh(1:nIrrep) = NASH(1:nIrrep)
  Lib_Ready = .true.

end subroutine RASSI_CI_Lib_Init

!> Do the wave functions of the two JobIphs live in one CI graph (the
!> graph of the bra serves the ket too)?
function RASSI_CI_Same_Graph(NActE1,MPlet1,nHole11,nEle31,WfTp1,NActE2,MPlet2,nHole12,nEle32,WfTp2) result(Same)

  logical(kind=iwp) :: Same
  integer(kind=iwp), intent(in) :: NActE1, MPlet1, nHole11, nEle31, NActE2, MPlet2, nHole12, nEle32
  character(len=*), intent(in) :: WfTp1, WfTp2

  Same = (NActE1 == NActE2) .and. (MPlet1 == MPlet2) .and. (nHole11 == nHole12) .and. (nEle31 == nEle32) .and. &
         (WfTp1 == 'GENERAL') .and. (WfTp2 == 'GENERAL')

end function RASSI_CI_Same_Graph

!> Are the wave functions of the two JobIphs a pair of spins S and S+-1 with
!> the same electrons and RAS restrictions (the spin-orbit pairs, whose
!> 1-TDMs come from a common determinant space, RASSI_CI_Det_Setup)?
function RASSI_CI_Spin_Pair(NActE1,MPlet1,nHole11,nEle31,WfTp1,NActE2,MPlet2,nHole12,nEle32,WfTp2) result(Pair)

  logical(kind=iwp) :: Pair
  integer(kind=iwp), intent(in) :: NActE1, MPlet1, nHole11, nEle31, NActE2, MPlet2, nHole12, nEle32
  character(len=*), intent(in) :: WfTp1, WfTp2

  Pair = (NActE1 == NActE2) .and. (abs(MPlet1-MPlet2) == 2) .and. (nHole11 == nHole12) .and. (nEle31 == nEle32) .and. &
         (WfTp1 == 'GENERAL') .and. (WfTp2 == 'GENERAL')

end function RASSI_CI_Spin_Pair

!> The determinant space of the CI state iState at M_S = MSProj/2 (Faroald,
!> CI_Lib_Det_Init): its CI space is described from the RAS input first. The
!> states of the second JobIph are expanded after a second call for its own
!> state; both share the determinant space.
subroutine RASSI_CI_Det_Setup(iState,nSym,nActE,MPlet,MSProj,nRs1,nRs2,nRs3,nHole1,nEle3)

  use CI_Lib, only: CI_Lib_Det_Init, CI_Lib_Faroald
  use CI_Lib_States, only: CI_Space_From_RAS

  integer(kind=iwp), intent(in) :: iState, nSym, nActE, MPlet, MSProj, nRs1(nSym), nRs2(nSym), nRs3(nSym), nHole1, nEle3

  call RASSI_CI_Lib_Init()
  call CI_Space_From_RAS(iState,nSym,nActE,MPlet,nRs1,nRs2,nRs3,nHole1,nEle3)
  call CI_Lib_Det_Init(iState,MSProj,CI_Lib_Faroald)

end subroutine RASSI_CI_Det_Setup

!> The library setup for the pairs of one CI graph of the CI state iState
!> (multiplicity MPlet; the split graph is set up by RASSI itself): SGUGA
!> needs nothing more, Faroald its determinant space at M_S = S. Freed by
!> RASSI_CI_Pair_Close.
subroutine RASSI_CI_Pair_Setup(iState,nSym,nActE,MPlet,nRs1,nRs2,nRs3,nHole1,nEle3)

  use CI_Lib_Defs, only: CI_Lib_Faroald, CI_Lib_Is

  integer(kind=iwp), intent(in) :: iState, nSym, nActE, MPlet, nRs1(nSym), nRs2(nSym), nRs3(nSym), nHole1, nEle3

  call RASSI_CI_Lib_Init()
  if (CI_Lib_Is(CI_Lib_Faroald)) call RASSI_CI_Det_Setup(iState,nSym,nActE,MPlet,MPlet-1,nRs1,nRs2,nRs3,nHole1,nEle3)

end subroutine RASSI_CI_Pair_Setup

!> Free the setup of RASSI_CI_Pair_Setup
subroutine RASSI_CI_Pair_Close(iState)

  use CI_Lib, only: CI_Lib_Det_Close
  use CI_Lib_Defs, only: CI_Lib_Faroald, CI_Lib_Is
  use CI_Lib_Info, only: CI_Lib_Space
  use CI_Lib_States, only: CI_Space_Free

  integer(kind=iwp), intent(in) :: iState

  if (.not. CI_Lib_Is(CI_Lib_Faroald)) return
  call CI_Lib_Det_Close()
  call CI_Space_Free(CI_Lib_Space(iState)%Space)

end subroutine RASSI_CI_Pair_Close

!> A CSF vector CI (symmetry LSym, in the order of the files) of the CI state
!> iState into the basis of the CI library (a signed permutation for
!> Faroald, none for SGUGA; overlaps are unchanged)
subroutine RASSI_CI_To_Basis(iState,LSym,nConf,CI)

  use CI_Lib, only: CI_Lib_File_To_Basis
  use CI_Lib_Defs, only: CI_Lib_Faroald, CI_Lib_Is

  integer(kind=iwp), intent(in) :: iState, LSym, nConf
  real(kind=wp), intent(inout) :: CI(nConf)

  call RASSI_CI_Lib_Init()
  if (CI_Lib_Is(CI_Lib_Faroald)) nFaro_Vec = nFaro_Vec+1
  call CI_Lib_File_To_Basis(iState,LSym,nConf,CI)

end subroutine RASSI_CI_To_Basis

!> Spin-free, spin and Wigner-Eckart reduced 1-TDM of the determinant
!> vectors Det1 (symmetry LSym1, multiplicity MPlet1) and Det2 (LSym2,
!> MPlet2) of RASSI_CI_Det_Setup, both at M_S = MSProj/2, square over the
!> active orbitals in symmetry order
subroutine RASSI_CI_Det_TDM1(LSym1,MPlet1,MPlet2,MSProj,nDet1,Det1,LSym2,nDet2,Det2,nAsh,TDM1,TSDM1,WTDM1)

  use CI_Lib, only: CI_Lib_Det_Dens

  integer(kind=iwp), intent(in) :: LSym1, MPlet1, MPlet2, MSProj, nDet1, LSym2, nDet2, nAsh
  real(kind=wp), intent(in) :: Det1(nDet1), Det2(nDet2)
  real(kind=wp), intent(out) :: TDM1(nAsh,nAsh), TSDM1(nAsh,nAsh), WTDM1(nAsh,nAsh)

  call CI_Lib_Det_Dens(LSym1,nDet1,Det1,LSym2,nDet2,Det2,nAsh,TDM1,TSDM1)
  call RASSI_CI_WE(MPlet1,MPlet2,MSProj,nAsh,TSDM1,WTDM1)

end subroutine RASSI_CI_Det_TDM1

!> MOLCAS_CI_VERIFY=SIGMA: the 1-TDMs of a spin pair from the determinant
!> space of the CI library against RASSI's determinant code
subroutine RASSI_CI_Check_Det_TDM1(LSym1,MPlet1,MPlet2,MSProj,nDet1,Det1,LSym2,nDet2,Det2,nAsh,TRAD,TRASD,WERD)

  use CI_Lib_Core, only: CI_Chk_Report_Dev
  use stdalloc, only: mma_allocate, mma_deallocate

  integer(kind=iwp), intent(in) :: LSym1, MPlet1, MPlet2, MSProj, nDet1, LSym2, nDet2, nAsh
  real(kind=wp), intent(in) :: Det1(nDet1), Det2(nDet2), TRAD(nAsh,nAsh), TRASD(nAsh,nAsh), WERD(nAsh,nAsh)
  ! each check is reported once per run (CI_Chk_Report_Dev)
  logical(kind=iwp), save :: Done(3) = .false.
  real(kind=wp), allocatable :: D(:,:), SD(:,:), WD(:,:)
  real(kind=wp), parameter :: Thr = 1.0e-10_wp

  call mma_allocate(D,nAsh,nAsh,Label='D')
  call mma_allocate(SD,nAsh,nAsh,Label='SD')
  call mma_allocate(WD,nAsh,nAsh,Label='WD')
  call RASSI_CI_Det_TDM1(LSym1,MPlet1,MPlet2,MSProj,nDet1,Det1,LSym2,nDet2,Det2,nAsh,D,SD,WD)
  call CI_Chk_Report_Dev('RASSI: 1-TDM (S /= S''), CI library vs determinants',maxval(abs(D-TRAD)),Thr,Done(1))
  call CI_Chk_Report_Dev('RASSI: spin 1-TDM (S /= S''), CI library vs determinants',maxval(abs(SD-TRASD)),Thr,Done(2))
  call CI_Chk_Report_Dev('RASSI: reduced spin 1-TDM (S /= S''), CI library vs determinants',maxval(abs(WD-WERD)),Thr,Done(3))
  call mma_deallocate(WD)
  call mma_deallocate(SD)
  call mma_deallocate(D)

end subroutine RASSI_CI_Check_Det_TDM1

!> The Wigner-Eckart reduced element WTDM1 of the triplet operator between
!> the multiplicities MPlet1 (bra) and MPlet2 (ket) from the spin 1-TDM
!> TSDM1 = <a+_ta a_ua - a+_tb a_ub> of the components M_S = MSProj/2 of
!> both (as MKTDM1: the M = 0 component of the operator is -TSDM1/2)
subroutine RASSI_CI_WE(MPlet1,MPlet2,MSProj,nAsh,TSDM1,WTDM1)

  use wigner_util, only: dclebs
  use Constants, only: Zero, One, Half

  integer(kind=iwp), intent(in) :: MPlet1, MPlet2, MSProj, nAsh
  real(kind=wp), intent(in) :: TSDM1(nAsh,nAsh)
  real(kind=wp), intent(out) :: WTDM1(nAsh,nAsh)
  real(kind=wp) :: CGCoef, Fact, S1, S2, SM

  S1 = Half*real(MPlet1-1,kind=wp)
  S2 = Half*real(MPlet2-1,kind=wp)
  SM = Half*real(MSProj,kind=wp)
  Fact = One/sqrt(real(MPlet1,kind=wp))
  if (MPlet1 == MPlet2-2) Fact = -Fact
  CGCoef = Fact*DCLEBS(S2,One,S1,SM,Zero,SM)
  if (CGCoef /= Zero) then
    WTDM1(:,:) = -Half*TSDM1(:,:)/CGCoef
  else
    WTDM1(:,:) = Zero
  end if

end subroutine RASSI_CI_WE

!> Overlap <1|2> of the CSF vectors CI1 (symmetry LSym1) and CI2 (LSym2) of
!> one CI graph (zero between different symmetries)
function RASSI_CI_Overlap(LSym1,nConf1,CI1,LSym2,nConf2,CI2) result(SIJ)

  use Constants, only: Zero

  real(kind=wp) :: SIJ
  integer(kind=iwp), intent(in) :: LSym1, nConf1, LSym2, nConf2
  real(kind=wp), intent(in) :: CI1(nConf1), CI2(nConf2)

  SIJ = Zero
  if (LSym1 /= LSym2) return
  if (nConf1 /= nConf2) call SysAbendMsg('RASSI_CI_Overlap','two vectors of one symmetry and graph differ in length','')
  SIJ = dot_product(CI1,CI2)

end function RASSI_CI_Overlap

!> One more state pair done by the CI library
subroutine RASSI_CI_Count_Pair()

  nLib_Pairs = nLib_Pairs+1

end subroutine RASSI_CI_Count_Pair

!> The number of state pairs done by the CI library, for the verification
!> (written only if there are any, so a run on the determinant path alone
!> fails the check); with the keyword CILIbrary = FAROALD also the number of
!> CI vectors of pairs of one CI graph that went to Faroald (so an ignored
!> selection fails; not with RASSI_CILIB, which runs the existing tests)
subroutine RASSI_CI_Report()

  use Cntrl, only: CILib_Kw

  if (nLib_Pairs > 0) call Add_Info('RASSI_CILIB_PAIRS',[real(nLib_Pairs,kind=wp)],1,1)
  if (CILib_Kw .and. (nFaro_Vec > 0)) call Add_Info('RASSI_CILIB_FAROALD',[real(nFaro_Vec,kind=wp)],1,1)

end subroutine RASSI_CI_Report

!> Overlap, spin-free, spin and Wigner-Eckart reduced 1-TDM of the CSF
!> vectors CI1 (symmetry LSym1) and CI2 (LSym2, both in the basis of the
!> library, RASSI_CI_To_Basis) of the CI state iState
!> (multiplicity MPlet, the components M_S = S, MSProj = 2 M_S):
!>   TDM1(t,u) = <1|E_tu|2>, TSDM1(t,u) = <1|a+_ta a_ua - a+_tb a_ub|2>,
!>   WTDM1 = the reduced element of the triplet operator (as in MKTDM1),
!> all square over the active orbitals in symmetry order
subroutine RASSI_CI_TDM1(iState,LSym1,MPlet,MSProj,nConf1,CI1,LSym2,nConf2,CI2,nAsh,SIJ,TDM1,TSDM1,WTDM1)

  use CI_Lib, only: CI_Lib_Dens

  integer(kind=iwp), intent(in) :: iState, LSym1, MPlet, MSProj, nConf1, LSym2, nConf2, nAsh
  real(kind=wp), intent(in) :: CI1(nConf1), CI2(nConf2)
  real(kind=wp), intent(out) :: SIJ, TDM1(nAsh,nAsh), TSDM1(nAsh,nAsh), WTDM1(nAsh,nAsh)
  real(kind=wp) :: Dum(1)

  call RASSI_CI_Lib_Init()
  SIJ = RASSI_CI_Overlap(LSym1,nConf1,CI1,LSym2,nConf2,CI2)
  call CI_Lib_Dens(iState,1,0,LSym1,LSym2,nConf1,CI1,nConf2,CI2,nAsh**2,TDM1,1,Dum)
  call CI_Lib_Dens(iState,1,1,LSym1,LSym2,nConf1,CI1,nConf2,CI2,nAsh**2,TSDM1,1,Dum)
  call RASSI_CI_WE(MPlet,MPlet,MSProj,nAsh,TSDM1,WTDM1)

end subroutine RASSI_CI_TDM1

!> MOLCAS_CI_VERIFY=SIGMA: compare the overlap and 1-TDMs of RASSI's
!> determinant code (SIJ, TRAD, TRASD, WERD) with those of the CI library
subroutine RASSI_CI_Check_TDM1(iState,LSym1,MPlet,MSProj,nConf1,CI1,LSym2,nConf2,CI2,nAsh,SIJ,TRAD,TRASD,WERD)

  use CI_Lib_Core, only: CI_Chk_Report_Dev
  use stdalloc, only: mma_allocate, mma_deallocate

  integer(kind=iwp), intent(in) :: iState, LSym1, MPlet, MSProj, nConf1, LSym2, nConf2, nAsh
  real(kind=wp), intent(in) :: CI1(nConf1), CI2(nConf2), SIJ, TRAD(nAsh,nAsh), TRASD(nAsh,nAsh), WERD(nAsh,nAsh)
  real(kind=wp) :: S
  ! each check is reported once per run (CI_Chk_Report_Dev)
  logical(kind=iwp), save :: Done(4) = .false.
  real(kind=wp), allocatable :: D(:,:), SD(:,:), WD(:,:)
  real(kind=wp), parameter :: Thr = 1.0e-10_wp

  call mma_allocate(D,nAsh,nAsh,Label='D')
  call mma_allocate(SD,nAsh,nAsh,Label='SD')
  call mma_allocate(WD,nAsh,nAsh,Label='WD')
  call RASSI_CI_TDM1(iState,LSym1,MPlet,MSProj,nConf1,CI1,LSym2,nConf2,CI2,nAsh,S,D,SD,WD)
  call CI_Chk_Report_Dev('RASSI: overlap, CI library vs determinants',abs(S-SIJ),Thr,Done(1))
  call CI_Chk_Report_Dev('RASSI: 1-TDM, CI library vs determinants',maxval(abs(D-TRAD)),Thr,Done(2))
  call CI_Chk_Report_Dev('RASSI: spin 1-TDM, CI library vs determinants',maxval(abs(SD-TRASD)),Thr,Done(3))
  call CI_Chk_Report_Dev('RASSI: reduced spin 1-TDM, CI library vs determinants',maxval(abs(WD-WERD)),Thr,Done(4))
  call mma_deallocate(WD)
  call mma_deallocate(SD)
  call mma_deallocate(D)

end subroutine RASSI_CI_Check_TDM1

!> Spin-free 2-TDM of the CSF vectors CI1 (symmetry LSym1) and CI2 (LSym2,
!> in the basis of the library) of the CI state iState in RASSI's layout:
!>   TDM2(iTri(tu,vx)) = <1|E_tu E_vx - delta_uv E_tx|2>, tu = t+nAsh*(u-1),
!> the diagonal elements tu = vx halved (for the contraction with TUVX)
subroutine RASSI_CI_TDM2(iState,LSym1,nConf1,CI1,LSym2,nConf2,CI2,nAsh,nTDM2,TDM2)

  use CI_Lib, only: CI_Lib_Dens
  use Index_Functions, only: nTri_Elem
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: Half

  integer(kind=iwp), intent(in) :: iState, LSym1, nConf1, LSym2, nConf2, nAsh, nTDM2
  real(kind=wp), intent(in) :: CI1(nConf1), CI2(nConf2)
  real(kind=wp), intent(out) :: TDM2(nTDM2)
  integer(kind=iwp) :: ij
  real(kind=wp), allocatable :: D1(:)

  if (nTDM2 /= nTri_Elem(nAsh**2)) call SysAbendMsg('RASSI_CI_TDM2','nTDM2 is not the triangle of nAsh**2 pairs','')
  call RASSI_CI_Lib_Init()
  call mma_allocate(D1,nAsh**2,Label='D1')
  call CI_Lib_Dens(iState,2,0,LSym1,LSym2,nConf1,CI1,nConf2,CI2,nAsh**2,D1,nTDM2,TDM2)
  call mma_deallocate(D1)
  do ij=1,nAsh**2
    TDM2(nTri_Elem(ij)) = Half*TDM2(nTri_Elem(ij))
  end do

end subroutine RASSI_CI_TDM2

!> MOLCAS_CI_VERIFY=SIGMA: compare the 2-TDM of RASSI's determinant code
!> with that of the CI library
subroutine RASSI_CI_Check_TDM2(iState,LSym1,nConf1,CI1,LSym2,nConf2,CI2,nAsh,nTDM2,TDM2)

  use CI_Lib_Core, only: CI_Chk_Report_Dev
  use stdalloc, only: mma_allocate, mma_deallocate

  integer(kind=iwp), intent(in) :: iState, LSym1, nConf1, LSym2, nConf2, nAsh, nTDM2
  real(kind=wp), intent(in) :: CI1(nConf1), CI2(nConf2), TDM2(nTDM2)
  ! the check is reported once per run (CI_Chk_Report_Dev)
  logical(kind=iwp), save :: Done = .false.
  real(kind=wp), allocatable :: T2(:)
  real(kind=wp), parameter :: Thr = 1.0e-10_wp

  call mma_allocate(T2,nTDM2,Label='T2')
  call RASSI_CI_TDM2(iState,LSym1,nConf1,CI1,LSym2,nConf2,CI2,nAsh,nTDM2,T2)
  call CI_Chk_Report_Dev('RASSI: 2-TDM, CI library vs determinants',maxval(abs(T2-TDM2)),Thr,Done)
  call mma_deallocate(T2)

end subroutine RASSI_CI_Check_TDM2

end module RASSI_CI_Lib
