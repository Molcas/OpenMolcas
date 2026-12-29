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
!> Faroald); the spin pairs (S, S+-1) with SGUGA through a graph with the
!> two spins as heads (CI_Lib_Spin_TDens), with Faroald from a common
!> determinant space. Under MOLCAS_CI_VERIFY=SIGMA they are compared with the
!> densities of RASSI's determinant code (rassi_sd_util).
module RASSI_CI_Lib

use CI_Lib, only: CI_Lib_Dens, CI_Lib_Transform
use CI_Lib_Core, only: CI_Chk_Report_Dev, CI_Chk_Tra_Thr, CI_Lib_Basis_To_File, CI_Lib_Close, CI_Lib_DCHS, CI_Lib_Det_Dens, &
                       CI_Lib_Det_Find, CI_Lib_Det_Init, CI_Lib_Det_List, CI_Lib_Det_Phase, CI_Lib_Dyson, CI_Lib_Dyson_Add, &
                       CI_Lib_Dyson_Close, CI_Lib_Dyson_R2, CI_Lib_Dyson_Side, CI_Lib_File_To_Basis, CI_Lib_Spin_Batched, &
                       CI_Lib_Spin_Close, CI_Lib_Spin_TDens, CI_Lib_Spin_TDens_Ref
use CI_Lib_Defs, only: CI_Lib_Faroald, CI_Lib_Is, CI_Lib_Select, CI_Lib_SGUGA
use CI_Lib_Info, only: CI_Lib_Space
use CI_Lib_States, only: CI_Space_Free, CI_Space_From_RAS
use CI_Verify_Options, only: CI_Verify
use Cntrl, only: CILib, CILib_Kw, JBNAME, NoGuard
use Index_Functions, only: nTri_Elem
use Molcas, only: MxSym
use Orbital_Spaces, only: NSYM, OS_nAsh => NASH
use rassi_data, only: NISH, NOSH, RS_nAsh => NASH
use SD_Rows, only: SD_Det_Occ, SD_Occ_Text, SD_Orb_Sym, SD_Row_Dims
use Symmetry_Info, only: Mul, nIrrep
use wigner_util, only: dclebs
use RASSI_Guard, only: AllLost, H_Scale, RASSI_Guard_Level, RASSI_Loss_T
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Half
use Definitions, only: wp, iwp, u6

implicit none
private

! Lib_Ready: the CI library is selected and has the orbital spaces;
! nLib_Pairs: the state pairs whose densities came from the library;
! nFaro_Vec: the CI vectors of pairs of one CI graph given to Faroald;
! nFaro_Tra: the CI transformations to the biorthonormal orbitals done by
! Faroald; nLib_Dyson: the Dyson orbitals of pairs with N and N-1 electrons
! from the CI library (RASSI_CI_Dys_*); nLib_R2: their 2h1p amplitudes from
! the CI library (RASSI_CI_RT2M), Sum_R2 the checksum of those; nLib_Spin:
! the spin pairs (S, S+-1) through the CSF vectors (RASSI_CI_Spin_TDM1),
! nLib_Spin_Pair those of them whose intermediates were made per pair (for
! lack of memory)
integer(kind=iwp) :: nFaro_Tra = 0, nFaro_Vec = 0, nLib_Dyson = 0, nLib_Pairs = 0, nLib_R2 = 0, nLib_Spin = 0, nLib_Spin_Pair = 0
real(kind=wp) :: Sum_R2 = Zero
logical(kind=iwp) :: Lib_Ready = .false.

public :: RASSI_CI_Check_Amp, RASSI_CI_Check_Spin_TDM1, RASSI_CI_Check_TDM1, RASSI_CI_Check_TDM2, RASSI_CI_Count_Pair, &
          RASSI_CI_DCHS, RASSI_CI_Det_Check, RASSI_CI_Det_Label, RASSI_CI_Det_Out, RASSI_CI_Det_Setup, RASSI_CI_Det_TDM1, &
          RASSI_CI_Dys_Add, RASSI_CI_Dys_Close, RASSI_CI_Dys_Init, RASSI_CI_Dyson, RASSI_CI_Guard, RASSI_CI_nDet_RAS, &
          RASSI_CI_Out_Setup, RASSI_CI_Overlap, RASSI_CI_Pair_Close, RASSI_CI_Pair_Setup, RASSI_CI_Report, RASSI_CI_RT2M, &
          RASSI_CI_Same_Graph, RASSI_CI_Spin_Close, RASSI_CI_Spin_Lib, RASSI_CI_Spin_Pair, RASSI_CI_Spin_TDM1, RASSI_CI_TDM1, &
          RASSI_CI_TDM2, RASSI_CI_To_Basis, RASSI_CI_Tra_Lib, RASSI_CI_Transform

contains

!> Select the CI library of RASSI (keyword CILIbrary: SGUGA, whose
!> split-graph basis is that of the CI vectors on the files, or Faroald)
!> and hand it the active orbital spaces
subroutine RASSI_CI_Lib_Init()

  if (Lib_Ready) return
  if (CILib == 'FAROALD') then
    call CI_Lib_Select(CI_Lib_Faroald)
  else
    call CI_Lib_Select(CI_Lib_SGUGA)
  end if
  NSYM = nIrrep
  OS_nAsh(1:nIrrep) = RS_nAsh(1:nIrrep)
  Lib_Ready = .true.

end subroutine RASSI_CI_Lib_Init

!> Do the wave functions of the two JobIphs live in one CI graph (the
!> graph of the bra serves the ket too)?
function RASSI_CI_Same_Graph(NActE1,MPlet1,nHole11,nEle31,NActE2,MPlet2,nHole12,nEle32) result(Same)

  logical(kind=iwp) :: Same
  integer(kind=iwp), intent(in) :: NActE1, MPlet1, nHole11, nEle31, NActE2, MPlet2, nHole12, nEle32

  Same = (NActE1 == NActE2) .and. (MPlet1 == MPlet2) .and. (nHole11 == nHole12) .and. (nEle31 == nEle32)

end function RASSI_CI_Same_Graph

!> Are the wave functions of the two JobIphs a pair of spins S and S+-1 with
!> the same electrons and RAS restrictions (the spin-orbit pairs, whose
!> 1-TDMs come from a common determinant space, RASSI_CI_Det_Setup)?
function RASSI_CI_Spin_Pair(NActE1,MPlet1,nHole11,nEle31,NActE2,MPlet2,nHole12,nEle32) result(Pair)

  logical(kind=iwp) :: Pair
  integer(kind=iwp), intent(in) :: NActE1, MPlet1, nHole11, nEle31, NActE2, MPlet2, nHole12, nEle32

  Pair = (NActE1 == NActE2) .and. (abs(MPlet1-MPlet2) == 2) .and. (nHole11 == nHole12) .and. (nEle31 == nEle32)

end function RASSI_CI_Spin_Pair

!> The determinant space of the CI state iState at M_S = MSProj/2 (Faroald,
!> CI_Lib_Det_Init): its CI space is described from the RAS input first. The
!> states of the second JobIph are expanded after a second call for its own
!> state; both share the determinant space.
subroutine RASSI_CI_Det_Setup(iState,nIrr,nActE,MPlet,MSProj,nRs1,nRs2,nRs3,nHole1,nEle3)

  integer(kind=iwp), intent(in) :: iState, nIrr, nActE, MPlet, MSProj, nRs1(nIrr), nRs2(nIrr), nRs3(nIrr), nHole1, nEle3

  call RASSI_CI_Lib_Init()
  call CI_Space_From_RAS(iState,nIrr,nActE,MPlet,nRs1,nRs2,nRs3,nHole1,nEle3)
  call CI_Lib_Det_Init(iState,MSProj,CI_Lib_Faroald)

end subroutine RASSI_CI_Det_Setup

!> The library setup for the pairs of one CI graph of the CI state iState
!> (multiplicity MPlet; the split graph is set up by RASSI itself): SGUGA
!> needs nothing more, Faroald its determinant space at M_S = S. Freed by
!> RASSI_CI_Pair_Close.
subroutine RASSI_CI_Pair_Setup(iState,nIrr,nActE,MPlet,nRs1,nRs2,nRs3,nHole1,nEle3)

  integer(kind=iwp), intent(in) :: iState, nIrr, nActE, MPlet, nRs1(nIrr), nRs2(nIrr), nRs3(nIrr), nHole1, nEle3

  call RASSI_CI_Lib_Init()
  if (CI_Lib_Is(CI_Lib_Faroald)) call RASSI_CI_Det_Setup(iState,nIrr,nActE,MPlet,MPlet-1,nRs1,nRs2,nRs3,nHole1,nEle3)

end subroutine RASSI_CI_Pair_Setup

!> Free the setup of RASSI_CI_Pair_Setup
subroutine RASSI_CI_Pair_Close(iState)

  integer(kind=iwp), intent(in) :: iState

  ! Faroald: its determinant space; SGUGA: the work arrays its density
  ! routines keep between calls
  call CI_Lib_Close(iState)
  if (CI_Lib_Is(CI_Lib_Faroald)) call CI_Space_Free(CI_Lib_Space(iState)%Space)

end subroutine RASSI_CI_Pair_Close

!> A CSF vector CI (symmetry LSym, in the order of the files) of the CI state
!> iState into the basis of the CI library (a signed permutation for
!> Faroald, none for SGUGA; overlaps are unchanged)
subroutine RASSI_CI_To_Basis(iState,LSym,nConf,CI)

  integer(kind=iwp), intent(in) :: iState, LSym, nConf
  real(kind=wp), intent(inout) :: CI(nConf)

  call RASSI_CI_Lib_Init()
  if (CI_Lib_Is(CI_Lib_Faroald)) nFaro_Vec = nFaro_Vec+1
  call CI_Lib_File_To_Basis(iState,LSym,nConf,CI)

end subroutine RASSI_CI_To_Basis

!> The library of the CI transformation to the biorthonormal orbitals
!> (RASSI_CI_Transform) for the states of a pair: Faroald if it is selected
!> and the pair has a Faroald setup (Use_Lib: RASSI_CI_Pair_Setup or
!> RASSI_CI_Det_Setup), SGUGA otherwise (its split graph is set up for every
!> state)
function RASSI_CI_Tra_Lib(Use_Lib) result(Lib)

  integer(kind=iwp) :: Lib
  logical(kind=iwp), intent(in) :: Use_Lib

  ! (the selection is made by the setups of Use_Lib, RASSI_CI_Lib_Init)
  Lib = CI_Lib_SGUGA
  if (Use_Lib) then
    if (CI_Lib_Is(CI_Lib_Faroald)) Lib = CI_Lib_Faroald
  end if

end function RASSI_CI_Tra_Lib

!> The CSF vector CI (symmetry LSym, in the order of the files) of the CI
!> state iState for the orbitals of the single-orbital transformation Tra
!> (FINDT: per symmetry a square nOsh x nOsh block, inactive then active;
!> Malmqvist, IJQC 30, 479 (1986)), in place. The inactive orbitals give
!> the factor (prod_i Tra_ii)**2. Of the active orbitals only the
!> active-active block is used: the inactive-active elements of Tra (PART's
!> block upper triangle) multiply E_pk with p doubly occupied, which gives
!> zero. The active part is the CI transformation of the library Lib
!> (RASSI_CI_Tra_Lib): SGUGA in the order of the files, Faroald in its
!> basis (converted there and back); under MOLCAS_CI_VERIFY=SIGMA the
!> Faroald result is compared with SGUGA's, element by element (threshold
!> CI_Chk_Tra_Thr: it grows with the cancellation in the steps, Cancel of
!> CI_Lib_Transform), and the cancellation to within one order of magnitude
!> (each printed once per run). The Faroald setup is the one active for the state: for a
!> pair of one CI graph that of the first state (RASSI_CI_Pair_Setup), which
!> serves both; for a spin pair (S, S+-1) first that of the first state and
!> then that of the second (RASSI_CI_Det_Setup), each at its own S and the
!> common M_S. The conversion CSF -> determinants -> CSF around the
!> transformation is exact there because the orbital transformation
!> conserves S. For RASSI_CI_Guard, updated with the values of this vector:
!> Cancel, the largest cancellation in a single-orbital step
!> (CI_Lib_Transform; -1: not measured); LossT, the largest loss from a small
!> diagonal element of Tra (RASSI_Loss_T); tMin, the smallest active one.
subroutine RASSI_CI_Transform(iState,LSym,nTra,Tra,nConf,CI,Lib,Cancel,LossT,tMin)

  integer(kind=iwp), intent(in) :: iState, LSym, nTra, nConf, Lib
  real(kind=wp), intent(in) :: Tra(nTra)
  real(kind=wp), intent(inout) :: CI(nConf), Cancel, LossT, tMin
  integer(kind=iwp) :: i, iSta, iSym, iTU, k, nA, nI, nO, nTU
  real(kind=wp) :: Cancel_SG, Cancel_V, Fac, tV
  ! the check is reported once per run (CI_Chk_Report_Dev)
  logical(kind=iwp), save :: Done = .false., Done_Cancel = .false.
  real(kind=wp), allocatable :: CI_Ref(:), TU(:)

  ! the inactive orbitals
  Fac = One
  iSta = 1
  do iSym=1,nIrrep
    nO = NOSH(iSym)
    do i=1,NISH(iSym)
      Fac = Fac*Tra(iSta+(nO+1)*(i-1))
    end do
    iSta = iSta+nO**2
  end do
  Fac = Fac**2
  CI(:) = Fac*CI(:)

  ! the active-active blocks, nAsh x nAsh per symmetry
  nTU = sum(RS_nAsh(1:nIrrep)**2)
  call mma_allocate(TU,max(1,nTU),Label='TU')
  iSta = 0
  iTU = 0
  tV = One
  do iSym=1,nIrrep
    nI = NISH(iSym)
    nA = RS_nAsh(iSym)
    nO = NOSH(iSym)
    do k=1,nA
      TU(iTU+1:iTU+nA) = Tra(iSta+(nI+k-1)*nO+nI+1:iSta+(nI+k-1)*nO+nI+nA)
      tV = min(tV,abs(TU(iTU+k)))
      iTU = iTU+nA
    end do
    iSta = iSta+nO**2
  end do
  if (Lib == CI_Lib_Faroald) then
    if (.not. CI_Lib_Is(CI_Lib_Faroald)) call SysAbendMsg('RASSI_CI_Transform','Faroald is not the selected CI library','')
    if (CI_Verify('SIGMA')) then
      call mma_allocate(CI_Ref,nConf,Label='CI_Ref')
      CI_Ref(:) = CI(:)
      call CI_Lib_Transform(iState,LSym,nTU,TU,nConf,CI_Ref,CI_Lib_SGUGA,Cancel_SG)
    end if
    call CI_Lib_File_To_Basis(iState,LSym,nConf,CI)
    call CI_Lib_Transform(iState,LSym,nTU,TU,nConf,CI,CI_Lib_Faroald,Cancel_V)
    call CI_Lib_Basis_To_File(iState,LSym,nConf,CI)
    nFaro_Tra = nFaro_Tra+1
    if (CI_Verify('SIGMA')) then
      call CI_Chk_Report_Dev('RASSI: CI transformation, Faroald vs SGUGA',maxval(abs(CI(:)-CI_Ref(:))), &
                             CI_Chk_Tra_Thr(Cancel_SG,maxval(abs(CI_Ref(:)))),Done)
      ! in digits (the libraries may interleave the steps of different
      ! symmetries differently: other intermediate vectors, the same result)
      call CI_Chk_Report_Dev('RASSI: log10 of the cancellation in the CI transformation, Faroald vs SGUGA', &
                             abs(log10(Cancel_V/Cancel_SG)),One,Done_Cancel)
      call mma_deallocate(CI_Ref)
    end if
  else
    call CI_Lib_Transform(iState,LSym,nTU,TU,nConf,CI,CI_Lib_SGUGA,Cancel_V)
  end if
  call mma_deallocate(TU)

  Cancel = max(Cancel,Cancel_V)
  if (nConf > 0) LossT = max(LossT,RASSI_Loss_T(maxval(abs(CI(:))),tV))
  tMin = min(tMin,tV)

end subroutine RASSI_CI_Transform

!> Guard against the loss of digits in the CI transformation to the
!> biorthonormal orbitals (RASSI_CI_Transform) of the JobIph pair Job1,
!> Job2. Over the states of both JobIphs: Cancel, the largest cancellation in
!> a single-orbital step (-1: not measured); LossT, the largest loss from a
!> small diagonal element of the orbital transformation (RASSI_Loss_T), and
!> tMin, the smallest such element. RASSI_Guard_Level decides between no
!> message, a warning and a stop (a warning with the keyword NOGUard). The
!> maximum over the processes makes the decision the same on all of them.
!> Cancel not measured: one line per run, LossT is still checked.
subroutine RASSI_CI_Guard(Job1,Job2,Cancel,LossT,tMin)

  integer(kind=iwp), intent(in) :: Job1, Job2
  real(kind=wp), intent(in) :: Cancel, LossT, tMin
  integer(kind=iwp) :: Level
  real(kind=wp) :: C, L, t
  character(len=160) :: Line
  logical(kind=iwp), save :: Told = .false.

  C = Cancel
  L = LossT
  t = tMin
  call GAdGOP_Scal(C,'max')
  call GAdGOP_Scal(L,'max')
  call GAdGOP_Scal(t,'min')
  if ((C < Zero) .and. (.not. Told)) then
    write(u6,'(/,6X,A)') 'RASSI: the cancellation in the CI transformation to biorthonormal orbitals is not measured.'
    Told = .true.
  end if
  Level = RASSI_Guard_Level(C,L,NoGuard)
  if (Level == 0) return

  call WarningMessage(1,'RASSI: digits lost in the CI transformation to biorthonormal orbitals')
  write(u6,'(6X,A)') 'JobIph files: '//trim(JBNAME(Job1))//' and '//trim(JBNAME(Job2))
  if (C >= L) then
    if (C < AllLost) then
      write(Line,'(A,ES9.2,A,ES9.2,A)') 'Cancellation in the transformation:',C,', relative error of the CI vectors about', &
                                        epsilon(One)*C,'.'
    else
      Line = 'All digits of a CI vector are lost.'
    end if
    write(u6,'(6X,A)') trim(Line)
  else
    write(Line,'(A,ES9.2,A)') 'Smallest diagonal element of the orbital transformation:',t,'.'
    write(u6,'(6X,A)') trim(Line)
    if (L < AllLost) then
      write(Line,'(A,ES9.2,A)') 'Estimated error of the Hamiltonian matrix elements:',epsilon(One)*H_Scale*L,' au.'
    else
      Line = 'The Hamiltonian matrix elements have no correct digits.'
    end if
    write(u6,'(6X,A)') trim(Line)
    write(u6,'(6X,A)') 'The estimate can be too high for weakly occupied orbitals.'
  end if
  write(u6,'(6X,A)') 'Small matrix elements and transition moments between the two files are affected most.'
  write(u6,'(6X,A)') 'The orbitals of the two JobIph files differ too much for the biorthonormal transformation.'
  write(u6,'(6X,A)') 'Remedy: common orbitals, e.g. one state-averaged RASSCF over the states, or the second job'
  write(u6,'(6X,A)') 'from the orbitals of the first one with CIONLY. The opposite order of the two files may also help.'
  if (Level == 2) then
    write(u6,'(6X,A)') 'RASSI stops. The keyword NOGUard turns this stop into a warning.'
    call Quit_OnUserError()
  end if
  write(u6,*)
  ! the digits lost, checked to 0.01 digit (times 10 with MOLCAS_THR = 1)
  call Add_Info('RASSI_GUARD',[log10(min(max(C,L),AllLost))],1,2)

end subroutine RASSI_CI_Guard

!> Spin-free, spin and Wigner-Eckart reduced 1-TDM of the determinant
!> vectors Det1 (symmetry LSym1, multiplicity MPlet1) and Det2 (LSym2,
!> MPlet2) of RASSI_CI_Det_Setup, both at M_S = MSProj/2, square over the
!> active orbitals in symmetry order
subroutine RASSI_CI_Det_TDM1(LSym1,MPlet1,MPlet2,MSProj,nDet1,Det1,LSym2,nDet2,Det2,nAsh,TDM1,TSDM1,WTDM1)

  integer(kind=iwp), intent(in) :: LSym1, MPlet1, MPlet2, MSProj, nDet1, LSym2, nDet2, nAsh
  real(kind=wp), intent(in) :: Det1(nDet1), Det2(nDet2)
  real(kind=wp), intent(out) :: TDM1(nAsh,nAsh), TSDM1(nAsh,nAsh), WTDM1(nAsh,nAsh)

  call CI_Lib_Det_Dens(LSym1,nDet1,Det1,LSym2,nDet2,Det2,nAsh,TDM1,TSDM1)
  call RASSI_CI_WE(MPlet1,MPlet2,MSProj,nAsh,TSDM1,WTDM1)

end subroutine RASSI_CI_Det_TDM1

!> The spin pairs go to the CI library through the CSF vectors (SGUGA:
!> RASSI_CI_Spin_TDM1), not through Faroald's determinant space
!> (RASSI_CI_Det_Setup, RASSI_CI_Det_TDM1)
function RASSI_CI_Spin_Lib() result(CSF)

  logical(kind=iwp) :: CSF

  call RASSI_CI_Lib_Init()
  CSF = CI_Lib_Is(CI_Lib_SGUGA)

end function RASSI_CI_Spin_Lib

!> Spin-free, spin and Wigner-Eckart reduced 1-TDM of the CSF vectors
!> CI1(:,IST) (CI state iState1, symmetry LSym1, multiplicity MPlet1; all
!> nSt1 states of JobIph 1) and CI2(:,JST) (iState2, LSym2, MPlet2 =
!> MPlet1+-2; nSt2), in the basis of the library, at M_S = MSProj/2 =
!> min(S1,S2) (RASSI_CI_Spin_Lib), square over the active orbitals in
!> symmetry order; the spin-free 1-TDM is zero. CI1 and CI2 must not change
!> until RASSI_CI_Spin_Close (CI_Lib_Spin_TDens keeps intermediates of all
!> states). Under MOLCAS_CI_VERIFY=SIGMA the spin 1-TDM is compared with the
!> reference CI_Lib_Spin_TDens_Ref once per run for S2 = S1+1 and S1-1.
subroutine RASSI_CI_Spin_TDM1(iState1,LSym1,MPlet1,MPlet2,MSProj,nConf1,nSt1,CI1,IST,iState2,LSym2,nConf2,nSt2,CI2,JST,nAsh, &
                              TDM1,TSDM1,WTDM1)

  integer(kind=iwp), intent(in) :: iState1, LSym1, MPlet1, MPlet2, MSProj, nConf1, nSt1, IST, iState2, LSym2, nConf2, nSt2, JST, &
                                   nAsh
  real(kind=wp), intent(in) :: CI1(nConf1,nSt1), CI2(nConf2,nSt2)
  real(kind=wp), intent(out) :: TDM1(nAsh,nAsh), TSDM1(nAsh,nAsh), WTDM1(nAsh,nAsh)
  integer(kind=iwp) :: iDir
  ! each check is reported once per run (CI_Chk_Report_Dev)
  logical(kind=iwp), save :: Done(2) = .false.
  real(kind=wp), allocatable :: Ref(:,:)
  real(kind=wp), parameter :: Thr = 1.0e-10_wp

  if (MSProj /= min(MPlet1,MPlet2)-1) call SysAbendMsg('RASSI_CI_Spin_TDM1','the spin pairs are done at M_S = min(S1,S2)','')
  nLib_Spin = nLib_Spin+1
  TDM1(:,:) = Zero
  call CI_Lib_Spin_TDens(iState1,iState2,LSym1,nConf1,nSt1,CI1,IST,LSym2,nConf2,nSt2,CI2,JST,nAsh,TSDM1)
  if (.not. CI_Lib_Spin_Batched()) nLib_Spin_Pair = nLib_Spin_Pair+1
  iDir = 1
  if (MPlet2 < MPlet1) iDir = 2
  if (CI_Verify('SIGMA') .and. (.not. Done(iDir))) then
    call mma_allocate(Ref,nAsh,nAsh,Label='Spin_Ref')
    call CI_Lib_Spin_TDens_Ref(iState1,iState2,LSym1,nConf1,CI1(:,IST),LSym2,nConf2,CI2(:,JST),nAsh,Ref)
    if (iDir == 1) then
      call CI_Chk_Report_Dev('RASSI: spin 1-TDM (S2 = S1+1), CI library vs T_pq walk generation',maxval(abs(TSDM1-Ref)),Thr, &
                             Done(iDir))
    else
      call CI_Chk_Report_Dev('RASSI: spin 1-TDM (S2 = S1-1), CI library vs T_pq walk generation',maxval(abs(TSDM1-Ref)),Thr, &
                             Done(iDir))
    end if
    call mma_deallocate(Ref)
  end if
  call RASSI_CI_WE(MPlet1,MPlet2,MSProj,nAsh,TSDM1,WTDM1)

end subroutine RASSI_CI_Spin_TDM1

!> Free the graph of the spin pairs of RASSI_CI_Spin_TDM1
subroutine RASSI_CI_Spin_Close()

  call CI_Lib_Spin_Close()

end subroutine RASSI_CI_Spin_Close

!> MOLCAS_CI_VERIFY=SIGMA: the 1-TDMs of a spin pair from the CI library
!> (D, SD, WD: RASSI_CI_Spin_TDM1 or RASSI_CI_Det_TDM1) against RASSI's
!> determinant code (TRAD, TRASD, WERD)
subroutine RASSI_CI_Check_Spin_TDM1(nAsh,D,SD,WD,TRAD,TRASD,WERD)

  integer(kind=iwp), intent(in) :: nAsh
  real(kind=wp), intent(in) :: D(nAsh,nAsh), SD(nAsh,nAsh), WD(nAsh,nAsh), TRAD(nAsh,nAsh), TRASD(nAsh,nAsh), WERD(nAsh,nAsh)
  ! each check is reported once per run (CI_Chk_Report_Dev)
  logical(kind=iwp), save :: Done(3) = .false.
  real(kind=wp), parameter :: Thr = 1.0e-10_wp

  call CI_Chk_Report_Dev('RASSI: 1-TDM (S /= S''), CI library vs determinants',maxval(abs(D-TRAD)),Thr,Done(1))
  call CI_Chk_Report_Dev('RASSI: spin 1-TDM (S /= S''), CI library vs determinants',maxval(abs(SD-TRASD)),Thr,Done(2))
  call CI_Chk_Report_Dev('RASSI: reduced spin 1-TDM (S /= S''), CI library vs determinants',maxval(abs(WD-WERD)),Thr,Done(3))

end subroutine RASSI_CI_Check_Spin_TDM1

!> The Wigner-Eckart reduced element WTDM1 of the triplet operator between
!> the multiplicities MPlet1 (bra) and MPlet2 (ket) from the spin 1-TDM
!> TSDM1 = <a+_ta a_ua - a+_tb a_ub> of the components M_S = MSProj/2 of
!> both (as MKTDM1: the M = 0 component of the operator is -TSDM1/2)
subroutine RASSI_CI_WE(MPlet1,MPlet2,MSProj,nAsh,TSDM1,WTDM1)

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
!> fails the check); with the keyword CILIbrary also the number of Dyson
!> orbitals from the CI library, and with CILIbrary = FAROALD the number of
!> CI vectors of pairs of one CI graph that went to Faroald and the number of
!> CI transformations done by Faroald (so an ignored selection fails; not
!> with MOLCAS_RASSI_CILIB, which runs the existing tests); with the keyword also
!> the number of 2h1p amplitude sets from the CI library and their checksum
!> (RASSI_CI_RT2M) and the number of spin pairs through the CSF vectors
!> (RASSI_CI_Spin_TDM1) with the number of those made per pair
subroutine RASSI_CI_Report()

  if (nLib_Pairs > 0) call Add_Info('RASSI_CILIB_PAIRS',[real(nLib_Pairs,kind=wp)],1,1)
  if (CILib_Kw .and. (nLib_Dyson > 0)) call Add_Info('RASSI_CILIB_DYSON',[real(nLib_Dyson,kind=wp)],1,1)
  if (CILib_Kw .and. (nFaro_Vec > 0)) call Add_Info('RASSI_CILIB_FAROALD',[real(nFaro_Vec,kind=wp)],1,1)
  if (CILib_Kw .and. (nFaro_Tra > 0)) call Add_Info('RASSI_CILIB_FARO_TRA',[real(nFaro_Tra,kind=wp)],1,1)
  if (CILib_Kw .and. (nLib_R2 > 0)) call Add_Info('RASSI_CILIB_R2',[real(nLib_R2,kind=wp),Sum_R2],2,8)
  if (CILib_Kw .and. (nLib_Spin > 0)) &
    call Add_Info('RASSI_CILIB_SPIN',[real(nLib_Spin,kind=wp),real(nLib_Spin_Pair,kind=wp)],2,1)

end subroutine RASSI_CI_Report

!> Overlap, spin-free, spin and Wigner-Eckart reduced 1-TDM of the CSF
!> vectors CI1 (symmetry LSym1) and CI2 (LSym2, both in the basis of the
!> library, RASSI_CI_To_Basis) of the CI state iState
!> (multiplicity MPlet, the components M_S = S, MSProj = 2 M_S):
!>   TDM1(t,u) = <1|E_tu|2>, TSDM1(t,u) = <1|a+_ta a_ua - a+_tb a_ub|2>,
!>   WTDM1 = the reduced element of the triplet operator (as in MKTDM1),
!> all square over the active orbitals in symmetry order
subroutine RASSI_CI_TDM1(iState,LSym1,MPlet,MSProj,nConf1,CI1,LSym2,nConf2,CI2,nAsh,SIJ,TDM1,TSDM1,WTDM1)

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

!> The states for the Dyson orbitals of the JobIph k (1, 2) of a pair with N
!> and N-1 electrons: nSt states of the CI state iState (electrons nActE,
!> multiplicity MPlet, RAS input) at M_S = MSProj/2 (= S, as gtdmctl
!> chooses for these pairs), handed to the CI library (CI_Lib_Dyson_Side;
!> keyword CILIbrary). Filled by RASSI_CI_Dys_Add, freed by
!> RASSI_CI_Dys_Close.
subroutine RASSI_CI_Dys_Init(k,nSt,iState,nIrr,nActE,MPlet,MSProj,nRs1,nRs2,nRs3,nHole1,nEle3)

  integer(kind=iwp), intent(in) :: k, nSt, iState, nIrr, nActE, MPlet, MSProj, nRs1(nIrr), nRs2(nIrr), nRs3(nIrr), nHole1, nEle3

  call RASSI_CI_Lib_Init()
  call CI_Lib_Dyson_Side(k,iState,nSt,nIrr,nActE,MPlet,MSProj,nRs1,nRs2,nRs3,nHole1,nEle3)

end subroutine RASSI_CI_Dys_Init

!> The state iSt (CSF vector CI of symmetry LSym, nConf CSFs, in the order
!> of the files, after the CI transformation) of the JobIph k of
!> RASSI_CI_Dys_Init, handed to the CI library
subroutine RASSI_CI_Dys_Add(k,iSt,LSym,nConf,CI)

  integer(kind=iwp), intent(in) :: k, iSt, LSym, nConf
  real(kind=wp), intent(in) :: CI(nConf)

  call CI_Lib_Dyson_Add(k,iSt,LSym,nConf,CI)

end subroutine RASSI_CI_Dys_Add

!> The Dyson orbital of the states IST (JobIph 1) and JST (JobIph 2) in
!> RASSI's spin-orbital layout (as MKDYSORB): DysCof(i) = <N-1|a_i|N> for
!> the active spin orbital i (nASOrb of them; level LevOf(i) of the split
!> graph, spin Spn(i) = 1 alpha, -1 beta), and DysAmp = |DysCof|. The
!> amplitudes over the levels come from the CI library (CI_Lib_Dyson).
subroutine RASSI_CI_Dyson(IST,JST,nASOrb,LevOf,Spn,DysAmp,DysCof)

  integer(kind=iwp), intent(in) :: IST, JST, nASOrb, LevOf(nASOrb), Spn(nASOrb)
  real(kind=wp), intent(out) :: DysAmp, DysCof(nASOrb)
  integer(kind=iwp) :: i, nLev
  real(kind=wp), allocatable :: AmpA(:), AmpB(:)

  nLev = maxval(LevOf(:))
  call mma_allocate(AmpA,nLev,Label='AmpA')
  call mma_allocate(AmpB,nLev,Label='AmpB')
  call CI_Lib_Dyson(IST,JST,nLev,AmpA,AmpB)
  do i=1,nASOrb
    if (Spn(i) == 1) then
      DysCof(i) = AmpA(LevOf(i))
    else
      DysCof(i) = AmpB(LevOf(i))
    end if
  end do
  DysAmp = sqrt(sum(DysCof(:)**2))
  call mma_deallocate(AmpB)
  call mma_deallocate(AmpA)
  nLib_Dyson = nLib_Dyson+1

end subroutine RASSI_CI_Dyson

!> MOLCAS_CI_VERIFY=SIGMA: compare n amplitudes V of the CI library with those
!> of RASSI's determinant code (Ref), signed, element by element: What = 1
!> the Dyson orbital (MKDYSORB), 2 the 2h1p amplitudes (MKRTDM2), 3 the DCHS
!> pair amplitudes (MKDCHS; absolute threshold, also for the zeros of pairs
!> of different spins)
subroutine RASSI_CI_Check_Amp(What,n,V,Ref)

  integer(kind=iwp), intent(in) :: What, n
  real(kind=wp), intent(in) :: V(n), Ref(n)
  ! each check is reported once per run (CI_Chk_Report_Dev)
  logical(kind=iwp), save :: Done(3) = .false.
  real(kind=wp), parameter :: Thr = 1.0e-10_wp
  character(len=*), parameter :: Text(3) = ['RASSI: Dyson orbital, CI library vs determinants  ', &
                                            'RASSI: 2h1p amplitudes, CI library vs determinants', &
                                            'RASSI: DCHS amplitudes, CI library vs determinants']

  call CI_Chk_Report_Dev(trim(Text(What)),maxval(abs(V(:)-Ref(:))),Thr,Done(What))

end subroutine RASSI_CI_Check_Amp

!> The 2h1p amplitudes of the states IST (JobIph 1) and JST (JobIph 2), one
!> with N-1 electrons and one with N (either order; the CI library finds
!> the side with N-1), in RASSI's layout (as MKRTDM2): with the spin of i
!> and j summed, for AugSpin = 1 (K-2V)
!>   RT2M(i+nAsh*(l-1)+nAsh**2*(j-1)) = Sum_s <N-1|a+_(i,s) a_(l,beta) a_(j,s)|N>,
!> for AugSpin = -1 (SDA) the same with a_(l,alpha), over the active
!> orbitals in symmetry order (level Lev(i) of orbital i). From the CI
!> library (CI_Lib_Dyson_R2). The checksum of the verification, Sum_R2,
!> weighs each element by its position, i + 3l + 7j over the levels, so that
!> a permuted index map changes it.
subroutine RASSI_CI_RT2M(IST,JST,AugSpin,nAsh,Lev,RT2M)

  integer(kind=iwp), intent(in) :: IST, JST, AugSpin, nAsh, Lev(nAsh)
  real(kind=wp), intent(out) :: RT2M(nAsh**3)
  integer(kind=iwp) :: nLev
  real(kind=wp), allocatable :: R2A(:,:,:), R2B(:,:,:)

  nLev = maxval(Lev(:))
  call mma_allocate(R2A,nLev,nLev,nLev,Label='R2A')
  call mma_allocate(R2B,nLev,nLev,nLev,Label='R2B')
  call CI_Lib_Dyson_R2(IST,JST,nLev,R2A,R2B)
  ! AugSpin = -1 (SDA): l alpha, otherwise (K-2V) l beta
  if (AugSpin == -1) then
    call RT2M_Fill(nAsh,Lev,nLev,R2A,RT2M)
  else
    call RT2M_Fill(nAsh,Lev,nLev,R2B,RT2M)
  end if
  call mma_deallocate(R2B)
  call mma_deallocate(R2A)
  nLib_R2 = nLib_R2+1

end subroutine RASSI_CI_RT2M

!> RT2M of RASSI_CI_RT2M (i fastest, then l, then j, over the active
!> orbitals) from R2(i,j,l) over the levels Lev of the orbitals; adds to the
!> checksum Sum_R2
subroutine RT2M_Fill(nAsh,Lev,nLev,R2,RT2M)

  integer(kind=iwp), intent(in) :: nAsh, Lev(nAsh), nLev
  real(kind=wp), intent(in) :: R2(nLev,nLev,nLev)
  real(kind=wp), intent(out) :: RT2M(nAsh**3)
  integer(kind=iwp) :: i, ilj, j, l

  do j=1,nAsh
    do l=1,nAsh
      do i=1,nAsh
        ilj = i+nAsh*(l-1)+nAsh**2*(j-1)
        RT2M(ilj) = R2(Lev(i),Lev(j),Lev(l))
        Sum_R2 = Sum_R2+real(Lev(i)+3*Lev(l)+7*Lev(j),kind=wp)*RT2M(ilj)**2
      end do
    end do
  end do

end subroutine RT2M_Fill

!> The double-core-hole intensities of the states IST (JobIph 1) and JST
!> (JobIph 2), one with N-2 electrons and one with N (either order; the CI
!> library finds the side with N-2), in RASSI's layout (as MKDCHS): the
!> signed pair amplitudes DCHSA(i) = <N-2|a_(i,alpha) a_(i,beta)|N> and
!> DCHSM(i+nAsh*(i-1)) = DCHSA(i)**2 (zero off the diagonal), over the
!> active orbitals in symmetry order (level Lev(i) of orbital i), from the
!> CI library (CI_Lib_DCHS); zero without a call for states of different
!> spins (Same false: a_(i,alpha) a_(i,beta) is a singlet pair operator, and
!> RASSI expands such pairs at one M_S, which the library sides do not take).
!> With the keyword CILIbrary the intensity of
!> the orbital iDCH (keyword DCHS) is recorded, one entry per pair
!> (RASSI_CILIB_DCHS).
subroutine RASSI_CI_DCHS(IST,JST,Same,nAsh,Lev,iDCH,DCHSA,DCHSM)

  integer(kind=iwp), intent(in) :: IST, JST, nAsh, Lev(nAsh), iDCH
  logical(kind=iwp), intent(in) :: Same
  real(kind=wp), intent(out) :: DCHSA(nAsh), DCHSM(nAsh**2)
  integer(kind=iwp) :: i, nLev
  real(kind=wp), allocatable :: P(:)

  nLev = maxval(Lev(:))
  call mma_allocate(P,nLev,Label='P')
  P(:) = Zero
  if (Same) call CI_Lib_DCHS(IST,JST,nLev,P)
  DCHSM(:) = Zero
  do i=1,nAsh
    DCHSA(i) = P(Lev(i))
    DCHSM(i+nAsh*(i-1)) = DCHSA(i)**2
  end do
  call mma_deallocate(P)
  if (CILib_Kw) call Add_Info('RASSI_CILIB_DCHS',[DCHSM(iDCH+nAsh*(iDCH-1))],1,8)

end subroutine RASSI_CI_DCHS

!> Free the states of RASSI_CI_Dys_Init (in the CI library)
subroutine RASSI_CI_Dys_Close()

  call CI_Lib_Dyson_Close()

end subroutine RASSI_CI_Dys_Close

!> The number of Slater determinants of the RAS space (nRs1, nRs2, nRs3
!> orbitals per symmetry; at least 2*Sum(nRs1)-nHole1 electrons in RAS1, at
!> most nEle3 in RAS3) with nActE electrons, M_S = MS2/2 and symmetry LSym:
!> the count of the pairs of alpha and beta strings (RASSI's determinant
!> space, also when its tables are not built).
function RASSI_CI_nDet_RAS(nIrr,nRs1,nRs2,nRs3,nActE,nHole1,nEle3,MS2,LSym) result(nDet)
  integer(kind=iwp) :: nDet
  integer(kind=iwp), intent(in) :: nIrr, nRs1(nIrr), nRs2(nIrr), nRs3(nIrr), nActE, nHole1, nEle3, MS2, LSym
  integer(kind=iwp) :: iSa, iSb, k1a, k1b, k3a, k3b, nA, nB, nO1, nO3
  integer(kind=iwp), allocatable :: CA(:,:,:), CB(:,:,:)

  nDet = 0
  if ((mod(nActE+MS2,2) /= 0) .or. (abs(MS2) > nActE)) return
  nA = (nActE+MS2)/2
  nB = (nActE-MS2)/2
  nO1 = sum(nRs1(:))
  nO3 = sum(nRs3(:))
  call mma_allocate(CA,[0,nO1],[0,nO3],[1,nIrr],Label='CA')
  call mma_allocate(CB,[0,nO1],[0,nO3],[1,nIrr],Label='CB')
  call RAS_Strings(nIrr,nRs1,nRs2,nRs3,nA,nO1,nO3,CA)
  call RAS_Strings(nIrr,nRs1,nRs2,nRs3,nB,nO1,nO3,CB)
  do iSa=1,nIrr
    iSb = Mul(iSa,LSym)
    do k1a=0,nO1
      do k3a=0,nO3
        if (CA(k1a,k3a,iSa) == 0) cycle
        do k1b=max(0,2*nO1-nHole1-k1a),nO1
          do k3b=0,min(nO3,nEle3-k3a)
            nDet = nDet+CA(k1a,k3a,iSa)*CB(k1b,k3b,iSb)
          end do
        end do
      end do
    end do
  end do
  call mma_deallocate(CA)
  call mma_deallocate(CB)

end function RASSI_CI_nDet_RAS

!> The numbers C(k1,k3,iSym) of strings of n electrons (one spin) in the RAS
!> orbitals with k1 electrons in RAS1, k3 in RAS3 and symmetry iSym
!> (RASSI_CI_nDet_RAS).
subroutine RAS_Strings(nIrr,nRs1,nRs2,nRs3,n,nO1,nO3,C)
  integer(kind=iwp), intent(in) :: nIrr, nRs1(nIrr), nRs2(nIrr), nRs3(nIrr), n, nO1, nO3
  integer(kind=iwp), intent(out) :: C(0:nO1,0:nO3,nIrr)
  integer(kind=iwp) :: iS1, iS2, iS3, k1, k2, k3, nO2
  integer(kind=iwp), allocatable :: G1(:,:), G2(:,:), G3(:,:)

  nO2 = sum(nRs2(:))
  call mma_allocate(G1,[0,nO1],[1,nIrr],Label='G1')
  call mma_allocate(G2,[0,nO2],[1,nIrr],Label='G2')
  call mma_allocate(G3,[0,nO3],[1,nIrr],Label='G3')
  call Sym_Subsets(nIrr,nRs1,nO1,G1)
  call Sym_Subsets(nIrr,nRs2,nO2,G2)
  call Sym_Subsets(nIrr,nRs3,nO3,G3)
  C(:,:,:) = 0
  do k1=0,nO1
    do k3=0,nO3
      k2 = n-k1-k3
      if ((k2 < 0) .or. (k2 > nO2)) cycle
      do iS1=1,nIrr
        do iS2=1,nIrr
          do iS3=1,nIrr
            C(k1,k3,Mul(Mul(iS1,iS2),iS3)) = C(k1,k3,Mul(Mul(iS1,iS2),iS3))+G1(k1,iS1)*G2(k2,iS2)*G3(k3,iS3)
          end do
        end do
      end do
    end do
  end do
  call mma_deallocate(G1)
  call mma_deallocate(G2)
  call mma_deallocate(G3)

end subroutine RAS_Strings

!> G(k,iSym): the number of k-element subsets of the nO orbitals (nOrb(iS)
!> of symmetry iS) whose symmetry product is iSym (RAS_Strings).
subroutine Sym_Subsets(nIrr,nOrb,nO,G)
  integer(kind=iwp), intent(in) :: nIrr, nOrb(nIrr), nO
  integer(kind=iwp), intent(out) :: G(0:nO,nIrr)
  integer(kind=iwp) :: i, iS, jS, k, m
  integer(kind=iwp), allocatable :: T(:,:)

  call mma_allocate(T,[0,nO],[1,nIrr],Label='T')
  G(:,:) = 0
  G(0,1) = 1
  m = 0
  do iS=1,nIrr
    do i=1,nOrb(iS)
      m = m+1
      T(:,:) = G(:,:)
      do k=1,m
        do jS=1,nIrr
          G(k,Mul(jS,iS)) = G(k,Mul(jS,iS))+T(k-1,jS)
        end do
      end do
    end do
  end do
  call mma_deallocate(T)

end subroutine Sym_Subsets

!> Records the determinant expansion of one state as written to HDF5 (CIH5;
!> occupation strings Occ: 0, u, d, 2 per active orbital; coefficients C):
!> Sum c^2, Sum k*c_k (the order) and Sum w(Occ_k)*c_k with w = Sum_j
!> code(j)*j^2 (code 0, 1, 2, 3 for 0, u, d, 2), the last two times the sign
!> of the largest |c| (ties within 1e-12 by the smallest occupation string),
!> so that the label does not depend on the sign of the state (RASSI_DETOUT).
subroutine RASSI_CI_Det_Label(nDet,Occ,C)
  integer(kind=iwp), intent(in) :: nDet
  character(len=*), intent(in) :: Occ(nDet)
  real(kind=wp), intent(in) :: C(nDet)
  integer(kind=iwp) :: j, k, kMax
  real(kind=wp) :: Sgn, Val(3), W
  character(len=len(Occ)) :: Str
  real(kind=wp), parameter :: Thr = 1.0e-12_wp

  kMax = 0
  do k=1,nDet
    if (kMax == 0) then
      kMax = k
    else if (abs(C(k)) > abs(C(kMax))+Thr) then
      kMax = k
    else if ((abs(C(k)) > abs(C(kMax))-Thr) .and. (adjustl(Occ(k)) < adjustl(Occ(kMax)))) then
      kMax = k
    end if
  end do
  Sgn = One
  if (kMax > 0) Sgn = sign(One,C(kMax))
  Val(:) = Zero
  do k=1,nDet
    Str = adjustl(Occ(k))
    W = Zero
    do j=1,len_trim(Str,kind=iwp)
      select case (Str(j:j))
        case ('u')
          W = W+real(j**2,kind=wp)
        case ('d')
          W = W+real(2*j**2,kind=wp)
        case ('2')
          W = W+real(3*j**2,kind=wp)
      end select
    end do
    Val(1) = Val(1)+C(k)**2
    Val(2) = Val(2)+real(k,kind=wp)*C(k)
    Val(3) = Val(3)+W*C(k)
  end do
  Val(2:3) = Sgn*Val(2:3)
  call Add_Info('RASSI_DETOUT',Val,3,8)

end subroutine RASSI_CI_Det_Label

!> Does the determinant output of the states of a JobIph need a Faroald
!> setup of its own: the library is Faroald and the pair has none
!> (Has_Setup: the pair set up Faroald for this JobIph, same graph, spin
!> pair, Dyson or DCHS sides)
function RASSI_CI_Out_Setup(Has_Setup) result(Own)

  logical(kind=iwp) :: Own
  logical(kind=iwp), intent(in) :: Has_Setup

  call RASSI_CI_Lib_Init()
  Own = CI_Lib_Is(CI_Lib_Faroald) .and. (.not. Has_Setup)

end function RASSI_CI_Out_Setup

!> The determinant expansion of the CSF vector CI (symmetry LSym, nConf
!> CSFs, in the order of the files) of a state of the CI graph of iGraph at
!> M_S = ms2/2, from the CI library, in the rows of RASSI's determinant
!> output (PRCI, CIH5): the determinants of the configuration table ICnfTab
!> (MKCONF) and the spin table ISpnTab (PROTOSD) in the order of SD_Rows;
!> Occ(k) their 0/u/d/2 strings (with the leading blank of a list-directed
!> write), C(k) their coefficients. The orbitals of the table are ordered
!> by RAS partition, then symmetry; a row is the product of the creation
!> operators of its orbitals from the last one down, the beta before the
!> alpha one of an orbital (RASSI's SD phase), the library's list is in
!> the canonical phase over the levels of iGraph: the sign between them is
!> CI_Lib_Det_Phase. Rows past those with CSFs (configurations without
!> CSFs at this spin) keep the values of the caller. Every determinant of
!> the library's list with a coefficient must be a row.
subroutine RASSI_CI_Det_Out(iGraph,LSym,ms2,nConf,CI,nCnfTab,ICnfTab,nSpnTab,ISpnTab,nDet,Occ,C)

  integer(kind=iwp), intent(in) :: iGraph, LSym, ms2, nConf, nCnfTab, ICnfTab(nCnfTab), nSpnTab, ISpnTab(nSpnTab), nDet
  real(kind=wp), intent(in) :: CI(nConf)
  character(len=*), intent(inout) :: Occ(nDet)
  real(kind=wp), intent(inout) :: C(nDet)
  integer(kind=iwp) :: a, b, i, iCnf, iDet, iOpen, iSpd, k, nCnf, nCpl, nD, nOff(MxSym), nOrb, nSpd
  character(len=48) :: Txt
  integer(kind=iwp), allocatable :: DA(:), DB(:), Lev(:), OccArr(:), OrbPos(:), OrbSym(:)
  real(kind=wp), allocatable :: DC(:)
  logical(kind=iwp), allocatable :: Used(:)
  character, allocatable :: Str(:)
  real(kind=wp), parameter :: Thr = 1.0e-12_wp

  call RASSI_CI_Lib_Init()
  nOrb = ICnfTab(4)
  ! the level of every orbital of the table
  call mma_allocate(OrbSym,max(1,nOrb),Label='OrbSym')
  call mma_allocate(OrbPos,max(1,nOrb),Label='OrbPos')
  call mma_allocate(Lev,max(1,nOrb),Label='Lev')
  call SD_Orb_Sym(nCnfTab,ICnfTab,nOrb,OrbSym,OrbPos)
  nOff(1) = 0
  do i=2,MxSym
    nOff(i) = nOff(i-1)+count(OrbSym(1:nOrb) == i-1,kind=iwp)
  end do
  do i=1,nOrb
    Lev(i) = CI_Lib_Space(iGraph)%Level(nOff(OrbSym(i))+OrbPos(i))
  end do
  call mma_deallocate(OrbSym)
  call mma_deallocate(OrbPos)

  call CI_Lib_Det_List(iGraph,LSym,ms2,nConf,CI,nD,DA,DB,DC)
  call mma_allocate(Used,max(1,nD),Label='Used')
  Used(:) = .false.
  call mma_allocate(OccArr,2*max(1,nOrb),Label='OccArr')
  call mma_allocate(Str,max(1,nOrb),Label='Str')
  iDet = 0
  do iOpen=ICnfTab(5),ICnfTab(6)
    call SD_Row_Dims(nCnfTab,ICnfTab,nSpnTab,ISpnTab,iOpen,nCnf,nCpl,nSpd)
    do iCnf=1,nCnf
      do iSpd=1,nSpd
        iDet = iDet+1
        if (iDet > nDet) then
          write(Txt,'(A,I0)') 'rows ',nDet
          call SysAbendMsg('RASSI_CI_Det_Out','more determinants than rows:',' '//trim(Txt))
        end if
        call SD_Det_Occ(nCnfTab,ICnfTab,nSpnTab,ISpnTab,iOpen,iCnf,iSpd,nOrb,OccArr)
        a = 0
        b = 0
        do i=1,nOrb
          if (OccArr(2*i-1) == 1) a = ibset(a,Lev(i)-1)
          if (OccArr(2*i) == 1) b = ibset(b,Lev(i)-1)
        end do
        k = CI_Lib_Det_Find(nD,DA,DB,a,b)
        if (k > 0) then
          C(iDet) = real(CI_Lib_Det_Phase(nOrb,Lev,a,b),kind=wp)*DC(k)
          Used(k) = .true.
        else
          C(iDet) = Zero
        end if
        call SD_Occ_Text(nOrb,OccArr,Str)
        write(Occ(iDet),*) Str
      end do
    end do
  end do
  if (nD > 0) then
    if (any((.not. Used(1:nD)) .and. (abs(DC(1:nD)) > Thr))) then
      write(Txt,'(A,I0)') 'missing determinants: ',count((.not. Used(1:nD)) .and. (abs(DC(1:nD)) > Thr),kind=iwp)
      call SysAbendMsg('RASSI_CI_Det_Out','a determinant of the CI library is not a row of the output:',' '//trim(Txt))
    end if
  end if
  call mma_deallocate(Lev)
  call mma_deallocate(OccArr)
  call mma_deallocate(Str)
  call mma_deallocate(Used)
  call mma_deallocate(DA)
  call mma_deallocate(DB)
  call mma_deallocate(DC)

end subroutine RASSI_CI_Det_Out

!> MOLCAS_CI_VERIFY=SIGMA: the determinant output of RASSI_CI_Det_Out (Occ,
!> C) compared row by row with that of PREPSD (OccRef, CRef): equal strings,
!> coefficients within 1e-10
subroutine RASSI_CI_Det_Check(nDet,OccRef,CRef,Occ,C)

  integer(kind=iwp), intent(in) :: nDet
  character(len=*), intent(in) :: OccRef(nDet), Occ(nDet)
  real(kind=wp), intent(in) :: CRef(nDet), C(nDet)
  integer(kind=iwp) :: k
  real(kind=wp) :: Dev
  character(len=48) :: Txt
  ! reported once per run (CI_Chk_Report_Dev)
  logical(kind=iwp), save :: Done = .false.

  do k=1,nDet
    if (Occ(k) /= OccRef(k)) then
      write(Txt,'(A,I0)') 'first different row ',k
      call SysAbendMsg('RASSI_CI_Det_Check','the determinant strings differ from those of PREPSD:',' '//trim(Txt))
    end if
  end do
  Dev = Zero
  if (nDet > 0) Dev = maxval(abs(C(:)-CRef(:)))
  call CI_Chk_Report_Dev('RASSI determinant output: CI library vs PREPSD',Dev,1.0e-10_wp,Done)

end subroutine RASSI_CI_Det_Check

end module RASSI_CI_Lib
