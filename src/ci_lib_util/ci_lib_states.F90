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

!> The gateway between the calling programs and the CI environments for the
!> CI states (split-graph walks, SGUGA): setup with explicit arguments,
!> operations by state index. The programs use only this module and CI_Lib_Info
!> (the copy of the state information); they never use the environments.
#include "macros.fh"

module CI_Lib_States

use sguga, only: CIS, EXS, SG_Checks, SG_Epq_Psi, SG_Free, SG_Free_Group, SG_In_Group, SG_Init, SG_Init_Group, SG_Init_Light, &
                 SG_New_Tag, SG_No_Reuse, SG_Occ_Diag, SGS, StepVec
use CI_SG_Lucia_Bridge, only: CI_SG_ReOrd, CI_SG_ReOrd_Orig
use SGUGA_Print, only: SG_Print, SG_PRWF
use SGUGA_Transform, only: SYG2SGU
use CI_Lib_Info, only: CI_Lib_Space
use CI_Space_Def, only: CI_Space, Space_Free, Space_From_GAS, Space_Pack, Space_Rec_Len, Space_Unpack
use CI_Verify_Options, only: CI_Verify
use CSF_Graph, only: CSFG_Walk_Next
use Molcas, only: MxLev, MxSym
use Definitions, only: wp, iwp, u6

implicit none
private

public :: CI_Epq_Psi, CI_Free_State, CI_Occ_Diag, CI_Print_Graph, CI_PrWF, CI_ReOrd, CI_ReOrd_Orig, CI_Setup_Group, CI_Setup_RAS, &
          CI_Setup_SG, CI_Space_From_RAS, CI_StepVec, CI_SYG2SGU, CI_Walk_Next, RAS_Bounds, RAS_Partitions
public :: CI_New_Tag, CI_No_GAS, CI_No_Removals, CI_No_Reuse, CI_Space, CI_Space_Free, CI_Space_Rd_H5, CI_Space_Rd_JobIph, &
          CI_Space_Rec_Len, CI_Space_To_Rec

! length of the CI-space record of JobIph (IADR15(19)) and HDF5 (CI_SPACE)
integer(kind=iwp), parameter :: CI_Space_Rec_Len = Space_Rec_Len
!> Tag of a CI vector for CI_Epq_Psi: a caller that applies several E_pq to
!> the same vector passes the same tag (a new one, from CI_New_Tag, whenever
!> the vector changes), so that intermediates can be reused without a pass
!> over the vector. CI_No_Reuse: the vector is used only once.
integer(kind=iwp), parameter :: CI_No_Reuse = SG_No_Reuse

contains

!> The partitions of a RAS space (RAS1, RAS2, RAS3 with nRs1, nRs2, nRs3
!> orbitals per symmetry, at most nHole1 holes in RAS1 and nElec3 electrons
!> in RAS3) in the form of CI_Setup_SG: nPrt partitions with nRas(iSym,k)
!> orbitals and at least nRasEl(k) electrons in the partitions 1..k. With
!> RAS1 or RAS3 orbitals, holes or electrons restricted, or All_Parts, the
!> three partitions; otherwise (CAS: RAS2 is the whole active space) RAS2 as
!> the only partition. RAS1 and RAS3 orbitals are kept even with no holes in
!> RAS1 or no electrons in RAS3: they are active orbitals of the program.
subroutine RAS_Partitions(nSym,nActEl,nRs1,nRs2,nRs3,nHole1,nElec3,All_Parts,nPrt,nRas,nRasEl)
  integer(kind=iwp), intent(in) :: nSym, nActEl, nRs1(nSym), nRs2(nSym), nRs3(nSym), nHole1, nElec3
  logical(kind=iwp), intent(in) :: All_Parts
  integer(kind=iwp), intent(out) :: nPrt, nRas(MxSym,3), nRasEl(3)
  nRas(:,:) = 0
  nRasEl(:) = 0
  if (All_Parts .or. (nHole1+nElec3 /= 0) .or. any(nRs1(1:nSym) /= 0) .or. any(nRs3(1:nSym) /= 0)) then
    nPrt = 3
    nRas(1:nSym,1) = nRs1(1:nSym)
    nRas(1:nSym,2) = nRs2(1:nSym)
    nRas(1:nSym,3) = nRs3(1:nSym)
    nRasEl(1) = 2*sum(nRs1(1:nSym))-nHole1
    nRasEl(2) = nActEl-nElec3
    nRasEl(3) = nActEl
  else
    nPrt = 1
    nRas(1:nSym,1) = nRs2(1:nSym)
    nRasEl(1) = nActEl
  end if
end subroutine RAS_Partitions

!> The cumulative bounds of the RAS partitions of RAS_Partitions (nPrt
!> partitions with nRas(iSym,k) orbitals, at least nRasEl(k) electrons in
!> the partitions 1..k): MinEl(k) <= electrons in 1..k <= MaxEl(k), also
!> limited by the orbitals below and above; the last bound is nActEl.
subroutine RAS_Bounds(nSym,nActEl,nPrt,nRas,nRasEl,MinEl,MaxEl)
  integer(kind=iwp), intent(in) :: nSym, nActEl, nPrt, nRas(MxSym,nPrt), nRasEl(nPrt)
  integer(kind=iwp), intent(out) :: MinEl(nPrt), MaxEl(nPrt)
  integer(kind=iwp) :: k, nAbove, nAct, nBelow
  nAct = sum(nRas(1:nSym,1:nPrt))
  nBelow = 0
  do k=1,nPrt
    nBelow = nBelow+sum(nRas(1:nSym,k))
    nAbove = nAct-nBelow
    MinEl(k) = max(nRasEl(k),0,nActEl-2*nAbove)
    MaxEl(k) = min(nActEl,2*nBelow)
  end do
  MinEl(nPrt) = nActEl
  MaxEl(nPrt) = nActEl
end subroutine RAS_Bounds

!> The CI space of the state iState (CI_Lib_Space(iState)%Space, the common
!> description of the CI libraries) from a RAS description (see
!> RAS_Partitions), for a program that sets up its states itself and needs
!> a library that works from that description (RASSI's determinant spaces).
!> Freed with CI_Space_Free(CI_Lib_Space(iState)%Space).
subroutine CI_Space_From_RAS(iState,nSym,nActEl,iSpin,nRs1,nRs2,nRs3,nHole1,nElec3)
  use stdalloc, only: mma_allocate, mma_deallocate
  integer(kind=iwp), intent(in) :: iState, nSym, nActEl, iSpin, nRs1(nSym), nRs2(nSym), nRs3(nSym), nHole1, nElec3
  integer(kind=iwp) :: k, nPrt, nRas(MxSym,3), nRasEl(3)
  integer(kind=iwp), allocatable :: IGSOcc(:,:), MaxEl(:), MinEl(:), NGSSH(:,:)
  call RAS_Partitions(nSym,nActEl,nRs1,nRs2,nRs3,nHole1,nElec3,.false.,nPrt,nRas,nRasEl)
  call mma_allocate(MinEl,nPrt,Label='MinEl')
  call mma_allocate(MaxEl,nPrt,Label='MaxEl')
  call RAS_Bounds(nSym,nActEl,nPrt,nRas(:,1:nPrt),nRasEl(1:nPrt),MinEl,MaxEl)
  call mma_allocate(NGSSH,nPrt,nSym,Label='NGSSH')
  call mma_allocate(IGSOcc,nPrt,2,Label='IGSOcc')
  do k=1,nPrt
    NGSSH(k,1:nSym) = nRas(1:nSym,k)
  end do
  IGSOcc(:,1) = MinEl(:)
  IGSOcc(:,2) = MaxEl(:)
  call Space_From_GAS(CI_Lib_Space(iState)%Space,nSym,nActEl,iSpin,nPrt,NGSSH,IGSOcc)
  call mma_deallocate(IGSOcc)
  call mma_deallocate(NGSSH)
  call mma_deallocate(MaxEl)
  call mma_deallocate(MinEl)
end subroutine CI_Space_From_RAS

!> CI_Setup_SG for a RAS space (see RAS_Partitions): Level(1:nLev) and
!> L2Act(1:nLev) the orbital <-> level maps, NSM(1:nLev) the symmetries of
!> the levels; Mode and LSM_Single as in CI_Setup_SG.
subroutine CI_Setup_RAS(iState,nSym,nActEl,iSpin,LSym,nRs1,nRs2,nRs3,nHole1,nElec3,All_Parts,nLev,Level,L2Act,NSM,Mode,LSM_Single)
  integer(kind=iwp), intent(in) :: iState, nSym, nActEl, iSpin, LSym, nRs1(nSym), nRs2(nSym), nRs3(nSym), nHole1, nElec3, nLev, &
                                   Level(nLev), L2Act(nLev), NSM(nLev)
  logical(kind=iwp), intent(in) :: All_Parts
  character(len=*), intent(in) :: Mode
  integer(kind=iwp), intent(in), optional :: LSM_Single
  integer(kind=iwp) :: iq, L2ActX(MxLev), LevelX(MxLev), nPrt, nRas(MxSym,3), nRasEl(3), NSMX(MxLev)
  call RAS_Partitions(nSym,nActEl,nRs1,nRs2,nRs3,nHole1,nElec3,All_Parts,nPrt,nRas,nRasEl)
  LevelX(:) = [(iq,iq=1,MxLev)]
  L2ActX(:) = [(iq,iq=1,MxLev)]
  NSMX(:) = 0
  LevelX(1:nLev) = Level(1:nLev)
  L2ActX(1:nLev) = L2Act(1:nLev)
  NSMX(1:nLev) = NSM(1:nLev)
  if (present(LSM_Single)) then
    call CI_Setup_SG(iState,nSym,nActEl,iSpin,LSym,nRas(:,1:nPrt),nRasEl(1:nPrt),nPrt,LevelX,L2ActX,nLev,NSMX,Mode, &
                     LSM_Single=LSM_Single)
  else
    call CI_Setup_SG(iState,nSym,nActEl,iSpin,LSym,nRas(:,1:nPrt),nRasEl(1:nPrt),nPrt,LevelX,L2ActX,nLev,NSMX,Mode)
  end if
end subroutine CI_Setup_RAS

!> Set up the split-graph CI space of state iState (SGUGA): nSym, nActEl,
!> iSpin, LSym the symmetry of the CI state; the RAS partitions nRas(iSym,iPrt) with the electron limits
!> nRasEl(iPrt); Level/L2Act (orbital <-> level), nLev levels with
!> symmetries NSM. Mode 'FULL' (graph, walks and coupling tables), 'GRAPH'
!> (graph and walks), 'NONE' (no graph; with LSM_Single the CI space is
!> the single function of symmetry LSM_Single). Fills CI_Lib_Space(iState).
subroutine CI_Setup_SG(iState,nSym,nActEl,iSpin,LSym,nRas,nRasEl,nRsPrt,Level,L2Act,nLev,NSM,Mode,LSM_Single,nRasMx)
  integer(kind=iwp), intent(in) :: iState, nSym, nActEl, iSpin, LSym, nRsPrt, nRas(MxSym,nRsPrt), nRasEl(nRsPrt), Level(MxLev), &
                                   L2Act(MxLev), nLev, NSM(MxLev)
  character(len=*), intent(in) :: Mode
  ! LSM_Single: see above; nRasMx: GAS, upper bounds on the electrons in the
  ! partitions 1..k (nRasEl the lower ones)
  integer(kind=iwp), intent(in), optional :: LSM_Single, nRasMx(nRsPrt)

  SG_Checks = CI_Verify('ANY')
  select case (Mode)
    case ('FULL')
      call SG_Init(iState,nSym,nActEl,iSpin,nRas,nRasEl,nRsPrt,xLevel=Level,xL2Act=L2Act,xnLev=nLev,xNSM=NSM,xnRasMx=nRasMx)
    case ('GRAPH')
      call SG_Init_Light(iState,nSym,nActEl,iSpin,nRas,nRasEl,nRsPrt,xLevel=Level,xL2Act=L2Act,xnLev=nLev,xNSM=NSM, &
                         xnRasMx=nRasMx)
    case ('NONE')
      call SG_Init_Light(iState,nSym,nActEl,iSpin,nRas,nRasEl,nRsPrt,xLevel=Level,xL2Act=L2Act,xnLev=nLev,xNSM=NSM, &
                         Do_MkSGUGA=.false.,xnRasMx=nRasMx)
      if (present(LSM_Single)) CIS(iState)%NCSF(LSM_Single) = 1
    case default
      call Abend()
  end select
  call Fill_Info(iState)
  ! the CI state itself, also without a graph (Mode 'NONE' marks the graph
  ! with SGS%nActEl = SGS%iSpin = 0)
  CI_Lib_Space(iState)%nActEl = nActEl
  CI_Lib_Space(iState)%iSpin = iSpin
  CI_Lib_Space(iState)%STSym = LSym
end subroutine CI_Setup_SG

!> Set up the CI state iState as a member of the group iGroup (SG_Init_Group:
!> the states of a group are walks of one graph with one head per (nActEl,
!> iSpin), e.g. states with N and N-1 electrons for the Dyson amplitudes);
!> the arguments as for CI_Setup_SG with Mode 'GRAPH' (graph and walks;
!> with Full = .true. also the tables of the E_pq operators, CI_Epq_Psi).
!> All states of a group have the same partitions and bounds; the top
!> bound nRasEl(nRsPrt) is that of the head with the fewest electrons. The
!> other states of the group keep their CSF order. MidLev: the midlevel of
!> the group, used by its first state (0: its own). Freed by CI_Free_State.
subroutine CI_Setup_Group(iState,iGroup,nSym,nActEl,iSpin,LSym,nRas,nRasEl,nRsPrt,Level,L2Act,nLev,NSM,nRasMx,MidLev,Full)
  integer(kind=iwp), intent(in) :: iState, iGroup, nSym, nActEl, iSpin, LSym, nRsPrt, nRas(MxSym,nRsPrt), nRasEl(nRsPrt), &
                                   Level(MxLev), L2Act(MxLev), nLev, NSM(MxLev), nRasMx(nRsPrt), MidLev
  logical(kind=iwp), intent(in), optional :: Full
  integer(kind=iwp) :: jState
  logical(kind=iwp) :: Tables

  SG_Checks = CI_Verify('ANY')
  Tables = .false.
  if (present(Full)) Tables = Full
  call SG_Init_Group(iState,iGroup,Tables,nSym,nActEl,iSpin,nRas,nRasEl,nRsPrt,nLev,NSM,xLevel=Level,xL2Act=L2Act, &
                     xnRasMx=nRasMx,xMidLev=MidLev)
  ! the graphs of the other states of the group were rebuilt
  do jState=1,size(CI_Lib_Space,kind=iwp)
    if (SG_In_Group(jState)) call Fill_Info(jState)
  end do
  CI_Lib_Space(iState)%STSym = LSym
end subroutine CI_Setup_Group

!> The copy of the state information for the programs.
subroutine Fill_Info(iState)
  integer(kind=iwp), intent(in) :: iState
  integer(kind=iwp) :: n
  CI_Lib_Space(iState)%Active = .true.
  CI_Lib_Space(iState)%nSym = SGS(iState)%nSym
  CI_Lib_Space(iState)%nActEl = SGS(iState)%nActEl
  CI_Lib_Space(iState)%iSpin = SGS(iState)%iSpin
  CI_Lib_Space(iState)%nLev = SGS(iState)%nLev
  CI_Lib_Space(iState)%MidLev = SGS(iState)%MidLev
  CI_Lib_Space(iState)%IFRAS = SGS(iState)%IFRAS
  CI_Lib_Space(iState)%nRsPrt = SGS(iState)%nRsPrt
  CI_Lib_Space(iState)%nCSF(:) = 0
  if (allocated(CIS(iState)%NCSF)) then
    n = min(size(CIS(iState)%NCSF,kind=iwp),MxSym)
    CI_Lib_Space(iState)%nCSF(1:n) = CIS(iState)%NCSF(1:n)
  end if
  CI_Lib_Space(iState)%Level(:) = SGS(iState)%Level(:)
  CI_Lib_Space(iState)%L2Act(:) = SGS(iState)%L2Act(:)
  CI_Lib_Space(iState)%ISm(:) = 0
  if (allocated(SGS(iState)%ISm)) CI_Lib_Space(iState)%ISm(1:SGS(iState)%nLev) = SGS(iState)%ISm(1:SGS(iState)%nLev)
end subroutine Fill_Info

!> Free the CI environment of state iState and its information.
subroutine CI_Free_State(iState)
  integer(kind=iwp), intent(in) :: iState
  integer(kind=iwp) :: jState
  if (SG_In_Group(iState)) then
    ! the other states of its group are rebuilt
    call SG_Free_Group(iState)
    do jState=1,size(CI_Lib_Space,kind=iwp)
      if (SG_In_Group(jState)) call Fill_Info(jState)
    end do
  else
    call SG_Free(iState)
  end if
  CI_Lib_Space(iState)%Active = .false.
  CI_Lib_Space(iState)%nCSF(:) = 0
  CI_Lib_Space(iState)%STSym = 0
end subroutine CI_Free_State

!> SGM = SGM + CPQ E_pq CI for state iState (CI of symmetry ISYCI); CI_Tag:
!> see CI_New_Tag (without it the vector is recognized by its contents).
subroutine CI_Epq_Psi(iState,IP,IQ,CPQ,ISYCI,CI,SGM,CI_Tag)
  integer(kind=iwp), intent(in) :: iState, IP, IQ, ISYCI
  real(kind=wp), intent(in) :: CPQ, CI(*)
  real(kind=wp), intent(inout) :: SGM(*)
  integer(kind=iwp), intent(in), optional :: CI_Tag
  call SG_Epq_Psi(SGS(iState),CIS(iState),EXS(iState),IP,IQ,CPQ,ISYCI,CI,SGM,CI_Tag)
end subroutine CI_Epq_Psi

!> A new tag for a CI vector (see CI_Epq_Psi).
function CI_New_Tag() result(iTag)
  integer(kind=iwp) :: iTag
  iTag = SG_New_Tag()
end function CI_New_Tag

!> The CSFs of symmetry LSM of state iState one by one in the order of the
!> CI vectors: it(1:4) = (MV, ISYUP, IDWN, IUP) of the next CSF (start with
!> it = 1; it(1) = 0 after the last one); ICS(1:nLev) its step vector
!> (0 empty, 1 up, 2 down, 3 doubly occupied). Before the call, it(:) is
!> the split-graph position (midvertex, upper symmetry, lower and upper
!> walk) of the CSF returned.
subroutine CI_Walk_Next(iState,LSM,it,ICS)
  integer(kind=iwp), intent(in) :: iState, LSM
  integer(kind=iwp), intent(inout) :: it(4)
  integer(kind=iwp), intent(out) :: ICS(*)
  call CSFG_Walk_Next(SGS(iState),CIS(iState),LSM,it(1),it(2),it(3),it(4),ICS)
end subroutine CI_Walk_Next

!> DIAG(I) = sum_lev n_lev(I) ETA(lev) for the CSFs I of symmetry ISYCI
!> (occupation numbers n of the levels).
subroutine CI_Occ_Diag(iState,ISYCI,ETA,DIAG,nDiag)
  integer(kind=iwp), intent(in) :: iState, ISYCI, nDiag
  real(kind=wp), intent(in) :: ETA(*)
  real(kind=wp), intent(out) :: DIAG(nDiag)
  call SG_Occ_Diag(iState,ISYCI,ETA,DIAG,nDiag)
end subroutine CI_Occ_Diag

!> Print the CI vector CI of symmetry ISYCI of state iState (SG_PRWF).
subroutine CI_PrWF(iState,ISYCI,CITHR,iSpin,CI,lCI,KeyPRSD,LuVecDet)
  integer(kind=iwp), intent(in) :: iState, ISYCI, iSpin, lCI, LuVecDet
  real(kind=wp), intent(in) :: CITHR, CI(lCI)
  logical(kind=iwp), intent(in) :: KeyPRSD
  call SG_PRWF(iState,ISYCI,CITHR,iSpin,CI,lCI,KeyPRSD,LuVecDet)
end subroutine CI_PrWF

!> Print the split graph of state iState.
subroutine CI_Print_Graph(iState)
  integer(kind=iwp), intent(in) :: iState
  call SG_Print(iState)
end subroutine CI_Print_Graph

!> Reorder a CI vector between the Lucia and the split-graph order.
subroutine CI_ReOrd(iState,IREFSM,IMODE,nConf,CIOLD,CINEW)
  integer(kind=iwp), intent(in) :: iState, IREFSM, IMODE, nConf
  real(kind=wp), intent(in) :: CIOLD(nConf)
  real(kind=wp), intent(out) :: CINEW(nConf)
  call CI_SG_ReOrd(iState,IREFSM,IMODE,nConf,CIOLD,CINEW)
end subroutine CI_ReOrd

!> As CI_ReOrd, from Lucia's configuration tables (MCLR).
subroutine CI_ReOrd_Orig(iState,IREFSM,IMODE,nConf,CIOLD,CINEW)
  integer(kind=iwp), intent(in) :: iState, IREFSM, IMODE, nConf
  real(kind=wp), intent(in) :: CIOLD(nConf)
  real(kind=wp), intent(out) :: CINEW(nConf)
  call CI_SG_ReOrd_Orig(iState,IREFSM,IMODE,nConf,CIOLD,CINEW)
end subroutine CI_ReOrd_Orig

!> The walk (step vector) of a configuration with the closed shells ICL,
!> open shells IOP and their spin coupling ISPIN (STEPVEC).
subroutine CI_StepVec(ICL,IOP,NCL,NOP,ISPIN,NORB,IWALK)
  integer(kind=iwp), intent(in) :: NCL, ICL(NCL), NOP, IOP(NOP), ISPIN(NOP), NORB
  integer(kind=iwp), intent(out) :: IWALK(NORB)
  call STEPVEC(ICL,IOP,NCL,NOP,ISPIN,NORB,IWALK)
end subroutine CI_StepVec

!> Transform a CI vector between the symmetric-group (RASSI) and the
!> split-graph basis of state iState (SYG2SGU).
subroutine CI_SYG2SGU(IMODE,iState,LSYM,ICNFTAB,ISPNTAB,CIOLD,CINEW,iPrint)
  integer(kind=iwp), intent(in) :: IMODE, iState, LSYM, ICNFTAB(*), ISPNTAB(*), iPrint
  real(kind=wp), intent(in) :: CIOLD(*)
  real(kind=wp), intent(out) :: CINEW(*)
  call SYG2SGU(IMODE,iState,LSYM,ICNFTAB,ISPNTAB,CIOLD,CINEW,iPrint)
end subroutine CI_SYG2SGU

!> The CI space of the CI state iState (CI_Lib_Space(iState)%Space) as the
!> record of JobIph/HDF5; GAS tells whether it came from a GAS input. Have is
!> false if there is no space (e.g. DMRG, NECI: no CI of the CI interface).
subroutine CI_Space_To_Rec(iState,GAS,n,Rec,Have)
  integer(kind=iwp), intent(in) :: iState, n
  logical(kind=iwp), intent(in) :: GAS
  integer(kind=iwp), intent(out) :: Rec(n)
  logical(kind=iwp), intent(out) :: Have
  Have = (CI_Lib_Space(iState)%Space%nPart > 0)
  Rec(:) = 0
  if (Have) call Space_Pack(CI_Lib_Space(iState)%Space,GAS,n,Rec)
end subroutine CI_Space_To_Rec

!> The CI-space record of a JobIph at the disk address iAdr (IADR15(19));
!> iAdr <= 0 (files without the record): Found = .false., the reader keeps
!> the RAS description of the header. GAS tells whether the wave function
!> came from a GAS input. The space itself is returned in Space if present
!> (free it with CI_Space_Free), otherwise it is only read for the flags.
subroutine CI_Space_Rd_JobIph(Lu,iAdr,Found,GAS,Space)
  integer(kind=iwp), intent(in) :: Lu, iAdr
  logical(kind=iwp), intent(out) :: Found, GAS
  type(CI_Space), intent(inout), optional :: Space
  integer(kind=iwp) :: iDisk, Rec(CI_Space_Rec_Len)
  GAS = .false.
  Found = (iAdr > 0)
  if (present(Space)) call Space_Free(Space)
  if (.not. Found) return
  iDisk = iAdr
  call iDaFile(Lu,2,Rec,CI_Space_Rec_Len,iDisk)
  call Space_From_Rec(Rec,GAS,Space)
end subroutine CI_Space_Rd_JobIph

!> The CI-space record of an HDF5 wave-function file (attribute CI_SPACE);
!> files without it (older files, DMRG, NECI) give Found = .false.; their
!> GAS flag is then taken from CI_TYPE. Space as for CI_Space_Rd_JobIph.
subroutine CI_Space_Rd_H5(id,Found,GAS,Space)
# ifdef _HDF5_
  use mh5, only: mh5_exists_attr, mh5_fetch_attr
# endif
  integer(kind=iwp), intent(in) :: id
  logical(kind=iwp), intent(out) :: Found, GAS
  type(CI_Space), intent(inout), optional :: Space
# ifdef _HDF5_
  integer(kind=iwp) :: Rec(CI_Space_Rec_Len)
  character(len=3) :: CIType
# endif
  Found = .false.
  GAS = .false.
  if (present(Space)) call Space_Free(Space)
# ifdef _HDF5_
  if (mh5_exists_attr(id,'CI_SPACE')) then
    call mh5_fetch_attr(id,'CI_SPACE',Rec)
    call Space_From_Rec(Rec,GAS,Space)
    Found = .true.
  else if (mh5_exists_attr(id,'CI_TYPE')) then
    call mh5_fetch_attr(id,'CI_TYPE',CIType)
    GAS = (CIType == 'GAS')
  end if
# else
  unused_var(id)
# endif
end subroutine CI_Space_Rd_H5

!> The CI space from its record into Space if present; otherwise only the
!> GAS flag (the space is unpacked into a temporary and freed).
subroutine Space_From_Rec(Rec,GAS,Space)
  integer(kind=iwp), intent(in) :: Rec(CI_Space_Rec_Len)
  logical(kind=iwp), intent(out) :: GAS
  type(CI_Space), intent(inout), optional :: Space
  type(CI_Space) :: Tmp
  if (present(Space)) then
    call Space_Unpack(CI_Space_Rec_Len,Rec,Space,GAS)
  else
    call Space_Unpack(CI_Space_Rec_Len,Rec,Tmp,GAS)
    call Space_Free(Tmp)
  end if
end subroutine Space_From_Rec

!> Free a CI space read by CI_Space_Rd_*.
subroutine CI_Space_Free(Space)
  type(CI_Space), intent(inout) :: Space
  call Space_Free(Space)
end subroutine CI_Space_Free

!> Stop a program that cannot yet treat a GAS reference wave function; What:
!> the calculations it cannot do ('with ...', 'other than ...'), if not all.
subroutine CI_No_GAS(ProgName,What)
  character(len=*), intent(in) :: ProgName
  character(len=*), intent(in), optional :: What
  character(len=len(ProgName)) :: Name
  Name = ProgName
  call UpCase(Name)
  call WarningMessage(2,trim(Name)//': GAS reference wave functions are not supported yet.')
  write(u6,'(1X,A)') 'The reference wave function was optimized with GASSCF (CI space with general'
  write(u6,'(1X,A)') 'active-space partitions), which '//trim(Name)//' cannot yet use.'
  if (present(What)) write(u6,'(1X,A)') 'This holds for calculations '//What//'.'
  call Quit_OnUserError()
end subroutine CI_No_GAS

!> Stop a program that cannot treat a CI space with removed configurations
!> (HEXS, DEXS of RASSCF) in the calculations What ('with ...', 'other than
!> ...').
subroutine CI_No_Removals(ProgName,What)
  character(len=*), intent(in) :: ProgName, What
  call WarningMessage(2,ProgName//': wave functions with HEXS or DEXS are not supported here.')
  write(u6,'(1X,A)') 'RASSCF removed configurations from the CI space (keyword HEXS or DEXS), which '//ProgName
  write(u6,'(1X,A)') 'cannot use in calculations '//What//'.'
  call Quit_OnUserError()
end subroutine CI_No_Removals

end module CI_Lib_States
