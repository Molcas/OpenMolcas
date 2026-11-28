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
!> densities of two CI states from CI_Lib_Dens. Step 1: the states of one
!> CI graph (same number of active electrons, spin and RAS restrictions,
!> any symmetries); under MOLCAS_CI_VERIFY=SIGMA they are compared with the
!> densities of RASSI's determinant code (rassi_sd_util).
module RASSI_CI_Lib

use Definitions, only: wp, iwp

implicit none
private

! Lib_Ready: the CI library is selected and has the orbital spaces;
! nLib_Pairs: the state pairs whose densities came from the library
logical(kind=iwp) :: Lib_Ready = .false.
integer(kind=iwp) :: nLib_Pairs = 0

public :: RASSI_CI_Check_TDM1, RASSI_CI_Check_TDM2, RASSI_CI_Count_Pair, RASSI_CI_Overlap, RASSI_CI_Report, RASSI_CI_Same_Graph, &
          RASSI_CI_TDM1, RASSI_CI_TDM2

contains

!> Select the CI library of RASSI (SGUGA: the CI vectors on the files are
!> in its split-graph basis) and hand it the active orbital spaces
subroutine RASSI_CI_Lib_Init()

  use CI_Lib_Defs, only: CI_Lib_Select, CI_Lib_SGUGA
  use Orbital_Spaces, only: OS_nAsh => NASH, OS_nSym => NSYM
  use rassi_data, only: NASH
  use Symmetry_Info, only: nIrrep

  if (Lib_Ready) return
  call CI_Lib_Select(CI_Lib_SGUGA)
  OS_nSym = nIrrep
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
!> fails the check)
subroutine RASSI_CI_Report()

  if (nLib_Pairs > 0) call Add_Info('RASSI_CILIB_PAIRS',[real(nLib_Pairs,kind=wp)],1,1)

end subroutine RASSI_CI_Report

!> Overlap, spin-free, spin and Wigner-Eckart reduced 1-TDM of the CSF
!> vectors CI1 (symmetry LSym1) and CI2 (LSym2) of the CI state iState
!> (multiplicity MPlet, the components M_S = S, MSProj = 2 M_S):
!>   TDM1(t,u) = <1|E_tu|2>, TSDM1(t,u) = <1|a+_ta a_ua - a+_tb a_ub|2>,
!>   WTDM1 = the reduced element of the triplet operator (as in MKTDM1),
!> all square over the active orbitals in symmetry order
subroutine RASSI_CI_TDM1(iState,LSym1,MPlet,MSProj,nConf1,CI1,LSym2,nConf2,CI2,nAsh,SIJ,TDM1,TSDM1,WTDM1)

  use CI_Lib, only: CI_Lib_Dens
  use wigner_util, only: dclebs
  use Constants, only: Zero, One, Half

  integer(kind=iwp), intent(in) :: iState, LSym1, MPlet, MSProj, nConf1, LSym2, nConf2, nAsh
  real(kind=wp), intent(in) :: CI1(nConf1), CI2(nConf2)
  real(kind=wp), intent(out) :: SIJ, TDM1(nAsh,nAsh), TSDM1(nAsh,nAsh), WTDM1(nAsh,nAsh)
  real(kind=wp) :: CGCoef, Dum(1), S, SM

  call RASSI_CI_Lib_Init()
  SIJ = RASSI_CI_Overlap(LSym1,nConf1,CI1,LSym2,nConf2,CI2)
  call CI_Lib_Dens(iState,1,0,LSym1,LSym2,nConf1,CI1,nConf2,CI2,nAsh**2,TDM1,1,Dum)
  call CI_Lib_Dens(iState,1,1,LSym1,LSym2,nConf1,CI1,nConf2,CI2,nAsh**2,TSDM1,1,Dum)
  ! Wigner-Eckart: the M = 0 component of the triplet operator is
  ! -1/2 (a+_ta a_ua - a+_tb a_ub); the Clebsch-Gordan factor as in MKTDM1
  S = Half*real(MPlet-1,kind=wp)
  SM = Half*real(MSProj,kind=wp)
  CGCoef = DCLEBS(S,One,S,SM,Zero,SM)/sqrt(real(MPlet,kind=wp))
  if (CGCoef /= Zero) then
    WTDM1(:,:) = -Half*TSDM1(:,:)/CGCoef
  else
    WTDM1(:,:) = Zero
  end if

end subroutine RASSI_CI_TDM1

!> MOLCAS_CI_VERIFY=SIGMA: compare the overlap and 1-TDMs of RASSI's
!> determinant code (SIJ, TRAD, TRASD, WERD) with those of the CI library
subroutine RASSI_CI_Check_TDM1(iState,LSym1,MPlet,MSProj,nConf1,CI1,LSym2,nConf2,CI2,nAsh,SIJ,TRAD,TRASD,WERD)

  use CI_Lib_Core, only: CI_Chk_Report_Dev
  use stdalloc, only: mma_allocate, mma_deallocate

  integer(kind=iwp), intent(in) :: iState, LSym1, MPlet, MSProj, nConf1, LSym2, nConf2, nAsh
  real(kind=wp), intent(in) :: CI1(nConf1), CI2(nConf2), SIJ, TRAD(nAsh,nAsh), TRASD(nAsh,nAsh), WERD(nAsh,nAsh)
  real(kind=wp) :: S
  real(kind=wp), allocatable :: D(:,:), SD(:,:), WD(:,:)
  ! each check is reported once per run (CI_Chk_Report_Dev)
  logical(kind=iwp), save :: Done(4) = .false.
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

!> Spin-free 2-TDM of the CSF vectors CI1 (symmetry LSym1) and CI2 (LSym2)
!> of the CI state iState in RASSI's layout:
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
  real(kind=wp), allocatable :: T2(:)
  ! the check is reported once per run (CI_Chk_Report_Dev)
  logical(kind=iwp), save :: Done = .false.
  real(kind=wp), parameter :: Thr = 1.0e-10_wp

  call mma_allocate(T2,nTDM2,Label='T2')
  call RASSI_CI_TDM2(iState,LSym1,nConf1,CI1,LSym2,nConf2,CI2,nAsh,nTDM2,T2)
  call CI_Chk_Report_Dev('RASSI: 2-TDM, CI library vs determinants',maxval(abs(T2-TDM2)),Thr,Done)
  call mma_deallocate(T2)

end subroutine RASSI_CI_Check_TDM2

end module RASSI_CI_Lib
