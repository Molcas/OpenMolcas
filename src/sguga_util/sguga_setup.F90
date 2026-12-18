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
! Copyright (C) 1994, Per Ake Malmqvist                                *
!               2026, Roland Lindh                                     *
!***********************************************************************

!#define _DEBUGPRINT_
! Initialization of a SGUGA state (SG_Init, SG_Mk_SDREO), and of states
! that share one graph (SG_Init_Group, SG_Free_Group).
! (The interface is the module SGUGA.)
module SGUGA_Setup

use Molcas, only: MxLev, MxSym
use SGUGA_Core, only: CIS, EXS, MK_FLAT_Epq, SG_Free, SG_Free_CDC, SG_Grp, SG_Grp_Busy, SG_Grp_El, SG_Grp_Full, SG_Grp_Spin, &
                      SG_Init_Light, SG_MxState, SGG, SGS, State_is_used, TRStruct
use SGUGA_Tables, only: MKCOUP, MKMAW, MkNRCOUP, MKSEG, MKTRANS, TRANS_Free
use SGUGA_Dets, only: Mk_CDC, Mk_SDREO_SGUGA
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: iwp, u6

#include "intent.fh"

implicit none
private

public :: SG_Free_Group, SG_In_Group, SG_Init, SG_Init_Group, SG_Mk_SDREO

contains

subroutine SG_Init(iState,nSym,nActEl,iSpin,nRas,nRasEl,nRsPrt,xLevel,xL2Act,xNLEV,xNSM,xnRasMx)

  integer(kind=iwp), intent(in) :: iState, nSym, nActEl, iSpin, nRsPrt, nRas(MxSym,nRsPrt), nRasEl(nRsPrt)
  integer(kind=iwp), optional, intent(in) :: xLevel(MxLev), xL2Act(MxLev), xnLev, xNSM(MxLev), xnRasMx(nRsPrt)
  call SG_Init_Light(iState,nSym,nActEl,iSpin,nRas,nRasEl,nRsPrt,xLevel,xL2Act,xnLev,xNSM,xnRasMx=xnRasMx)

  call SG_Make_Tables(iState)

end subroutine SG_Init

!> The tables of state iState beyond its graph and walks (SG_Init_Light):
!> arc weights, segment and coupling tables, the configuration-determinant
!> coefficients.
subroutine SG_Make_Tables(iState)

  integer(kind=iwp), intent(in) :: iState
  type(TRStruct) :: TRS

  ! DECIDE MIDLEV AND CALCULATE MODIFIED ARC WEIGHT TABLE.

  call MKMAW(SGS(iState))

  ! THE DAW, UP AND RAW TABLES WILL NOT BE NEEDED ANY MORE:

  ! CALCULATE SEGMENT VALUES. ALSO, MVL AND MVR TABLES.

  call MKSEG(SGS(iState),CIS(iState),EXS(iState))

  !Create the transition infrastructure.
  call MkTrans(SGS(iState),CIS(iState),TRS)

  ! Count coupling coefficients in compressed blocks indexed by excitation/operator type, symmetry and midvertex.
  call MkNRCOUP(SGS(iState),CIS(iState),EXS(iState),TRS)

  ! Explicitly generates the compressed coupling tuples '(left walk, right walk, value index)' and compacts repeated
  ! numerical values into 'VTab'.
  call MKCOUP(SGS(iState),CIS(iState),EXS(iState),TRS)

  call Trans_Free(TRS)

  ! Generate flat tables for sg_Epq_Psi_flat

  call MK_FLAT_Epq(SGS(iState))

  ! Generate the Configuration-to-Determinant Coefficients
  ! Generate Occupation Configurations a la Lucia.
  ! Temporarily just enabled for CAS
  ! (CDCInfo is needed by SG_ReOrd. The determinant reordering SDREO is
  ! only needed by the SD/CSF codec and is built on first use by
  ! SG_Mk_SDREO: building it here made e.g. a CAS(12,12) RASSCF about 75%
  ! slower.)

  if (SGS(iState)%nRsPrt == 1) call Mk_CDC(SGS(iState))

end subroutine SG_Make_Tables

!> Set up state iState as a member of the group iGroup: all states of a
!> group are walks of one graph, with one head per (nActEl, iSpin) in use
!> (states with the same N and S share a head). The first state defines the
!> orbital space of the group (the arguments as for SG_Init); a state with a
!> new head extends the graph, and the graphs of all states of the group are
!> rebuilt with their persistent vertex order and midlevel, so the CSF order
!> of a state does not change while it exists (the first state of a group
!> has the order of its graph alone). Full: also the tables of SG_Init.
!> xMidLev > 0: the midlevel of the group, set by its first state (e.g. that
!> of a graph of one head, so that their CSFs map by half walks).
subroutine SG_Init_Group(iState,iGroup,Full,nSym,nActEl,iSpin,nRas,nRasEl,nRsPrt,xNLEV,xNSM,xLevel,xL2Act,xnRasMx,xMidLev)

  integer(kind=iwp), intent(in) :: iState, iGroup, nSym, nActEl, iSpin, nRsPrt, nRas(MxSym,nRsPrt), nRasEl(nRsPrt), xNLEV, &
                                   xNSM(MxLev)
  logical(kind=iwp), intent(in) :: Full
  integer(kind=iwp), optional, intent(in) :: xLevel(MxLev), xL2Act(MxLev), xnRasMx(nRsPrt), xMidLev
  integer(kind=iwp) :: i, L2Act(MxLev), Level(MxLev), nRasMx(nRsPrt)
  logical(kind=iwp) :: Same

  if ((iGroup < 1) .or. (iGroup > SG_MxState) .or. (iState < 1) .or. (iState > SG_MxState)) then
    write(u6,*) 'SG_Init_Group: illegal state or group',iState,iGroup
    call Abend()
  end if
  if (State_is_used(iState)) then
    write(u6,*) 'SG_Init_Group: State is already initiated',iState
    call Abend()
  end if
  Level(:) = [(i,i=1,MxLev)]
  L2Act(:) = [(i,i=1,MxLev)]
  if (present(xLevel)) Level(:) = xLevel(:)
  if (present(xL2Act)) L2Act(:) = xL2Act(:)
  nRasMx(:) = -1
  if (present(xnRasMx)) nRasMx(:) = xnRasMx(:)

  if (SGG(iGroup)%nHead == 0) then
    ! the first state: the orbital space of the group
    SGG(iGroup)%nSym = nSym
    SGG(iGroup)%nLev = xNLEV
    SGG(iGroup)%nRsPrt = nRsPrt
    SGG(iGroup)%nRas(:,:) = 0
    SGG(iGroup)%nRas(:,1:nRsPrt) = nRas(:,:)
    SGG(iGroup)%nRasEl(:) = 0
    SGG(iGroup)%nRasEl(1:nRsPrt) = nRasEl(:)
    SGG(iGroup)%nRasMx(:) = -1
    SGG(iGroup)%nRasMx(1:nRsPrt) = nRasMx(:)
    SGG(iGroup)%Level(:) = Level(:)
    SGG(iGroup)%L2Act(:) = L2Act(:)
    SGG(iGroup)%NSM(:) = 0
    SGG(iGroup)%NSM(1:xNLEV) = xNSM(1:xNLEV)
    SGG(iGroup)%MidLev = 0
    if (present(xMidLev)) SGG(iGroup)%MidLev = xMidLev
  else
    Same = (SGG(iGroup)%nSym == nSym) .and. (SGG(iGroup)%nLev == xNLEV) .and. (SGG(iGroup)%nRsPrt == nRsPrt)
    if (Same) Same = all(SGG(iGroup)%nRas(:,1:nRsPrt) == nRas(:,:)) .and. all(SGG(iGroup)%nRasEl(1:nRsPrt) == nRasEl(:)) .and. &
                     all(SGG(iGroup)%nRasMx(1:nRsPrt) == nRasMx(:)) .and. all(SGG(iGroup)%NSM(1:xNLEV) == xNSM(1:xNLEV)) .and. &
                     all(SGG(iGroup)%Level(1:xNLEV) == Level(1:xNLEV)) .and. all(SGG(iGroup)%L2Act(1:xNLEV) == L2Act(1:xNLEV))
    if (.not. Same) then
      write(u6,*) 'SG_Init_Group: state',iState,' does not have the orbital space of group',iGroup
      call Abend()
    end if
  end if
  ! the head of the state (a new one at the end)
  if (Group_Head(iGroup,nActEl,iSpin) == 0) then
    SGG(iGroup)%nHead = SGG(iGroup)%nHead+1
    SGG(iGroup)%HeadEl(SGG(iGroup)%nHead) = nActEl
    SGG(iGroup)%HeadSpin(SGG(iGroup)%nHead) = iSpin
  end if

  SG_Grp(iState) = iGroup
  SG_Grp_Full(iState) = Full
  SG_Grp_El(iState) = nActEl
  SG_Grp_Spin(iState) = iSpin
  call Group_Rebuild(iGroup)

end subroutine SG_Init_Group

!> Free state iState of a group. A head that no other state of the group
!> uses is removed and the graphs of the other states are rebuilt (their
!> CSF order does not change); the last state frees the group.
subroutine SG_Free_Group(iState)

  integer(kind=iwp), intent(in) :: iState
  integer(kind=iwp) :: iGroup, iH, jS
  logical(kind=iwp) :: Used

  iGroup = SG_Grp(iState)
  if (iGroup == 0) then
    write(u6,*) 'SG_Free_Group: state',iState,' is not in a group'
    call Abend()
  end if
  SG_Grp_Busy = .true.
  call SG_Free(iState)
  SG_Grp_Busy = .false.
  SG_Grp(iState) = 0
  SG_Grp_Full(iState) = .false.

  ! remove the head if no other state of the group uses it
  iH = Group_Head(iGroup,SG_Grp_El(iState),SG_Grp_Spin(iState))
  Used = .false.
  do jS=1,SG_MxState
    if (SG_Grp(jS) /= iGroup) cycle
    if ((SG_Grp_El(jS) == SG_Grp_El(iState)) .and. (SG_Grp_Spin(jS) == SG_Grp_Spin(iState))) Used = .true.
  end do
  if ((iH > 0) .and. (.not. Used)) then
    SGG(iGroup)%HeadEl(iH:SGG(iGroup)%nHead-1) = SGG(iGroup)%HeadEl(iH+1:SGG(iGroup)%nHead)
    SGG(iGroup)%HeadSpin(iH:SGG(iGroup)%nHead-1) = SGG(iGroup)%HeadSpin(iH+1:SGG(iGroup)%nHead)
    SGG(iGroup)%nHead = SGG(iGroup)%nHead-1
  end if
  SG_Grp_El(iState) = 0
  SG_Grp_Spin(iState) = 0
  if (.not. any(SG_Grp(:) == iGroup)) then
    ! the last state: free the group
    SGG(iGroup)%nHead = 0
    SGG(iGroup)%MidLev = 0
    call mma_deallocate(SGG(iGroup)%VOrd,safe='*')
    return
  end if

  call Group_Rebuild(iGroup)

end subroutine SG_Free_Group

!> The state iState is a member of a group (SG_Init_Group; it is freed by
!> SG_Free_Group, not by SG_Free).
function SG_In_Group(iState) result(InGroup)
  integer(kind=iwp), intent(in) :: iState
  logical(kind=iwp) :: InGroup
  InGroup = SG_Grp(iState) /= 0
end function SG_In_Group

!> The index of the head (nEl, iSpin) of group iGroup (0: none).
function Group_Head(iGroup,nEl,iSpin) result(iH)
  integer(kind=iwp), intent(in) :: iGroup, nEl, iSpin
  integer(kind=iwp) :: iH
  integer(kind=iwp) :: jH
  iH = 0
  do jH=1,SGG(iGroup)%nHead
    if ((SGG(iGroup)%HeadEl(jH) == nEl) .and. (SGG(iGroup)%HeadSpin(jH) == iSpin)) iH = jH
  end do
end function Group_Head

!> Rebuild the graphs and walks (and the tables, for Full states) of all
!> states of group iGroup with its present heads, keeping its midlevel and
!> vertex order (the first build of a group sets both).
subroutine Group_Rebuild(iGroup)
  integer(kind=iwp), intent(in) :: iGroup
  integer(kind=iwp) :: iH, jS

  SG_Grp_Busy = .true.
  do jS=1,SG_MxState
    if (SG_Grp(jS) == iGroup) call SG_Free(jS)
  end do
  SG_Grp_Busy = .false.
  do jS=1,SG_MxState
    if (SG_Grp(jS) /= iGroup) cycle
    iH = Group_Head(iGroup,SG_Grp_El(jS),SG_Grp_Spin(jS))
    if (allocated(SGG(iGroup)%VOrd)) then
      call SG_Init_Light(jS,SGG(iGroup)%nSym,SGG(iGroup)%HeadEl(iH),SGG(iGroup)%HeadSpin(iH), &
                         SGG(iGroup)%nRas(:,1:SGG(iGroup)%nRsPrt),SGG(iGroup)%nRasEl(1:SGG(iGroup)%nRsPrt),SGG(iGroup)%nRsPrt, &
                         xLevel=SGG(iGroup)%Level, &
                         xL2Act=SGG(iGroup)%L2Act, &
                         xNLEV=SGG(iGroup)%nLev, &
                         xNSM=SGG(iGroup)%NSM, &
                         xnRasMx=SGG(iGroup)%nRasMx(1:SGG(iGroup)%nRsPrt), &
                         xHeadEl=SGG(iGroup)%HeadEl(1:SGG(iGroup)%nHead), &
                         xHeadSpin=SGG(iGroup)%HeadSpin(1:SGG(iGroup)%nHead), &
                         xIHead=iH, &
                         xMidLev=SGG(iGroup)%MidLev, &
                         xVOrd=SGG(iGroup)%VOrd)
    else
      ! the first build of the group: its own order, and its own midlevel
      ! unless the first state set one (SGG(iGroup)%MidLev > 0)
      call SG_Init_Light(jS,SGG(iGroup)%nSym,SGG(iGroup)%HeadEl(iH),SGG(iGroup)%HeadSpin(iH), &
                         SGG(iGroup)%nRas(:,1:SGG(iGroup)%nRsPrt),SGG(iGroup)%nRasEl(1:SGG(iGroup)%nRsPrt),SGG(iGroup)%nRsPrt, &
                         xLevel=SGG(iGroup)%Level, &
                         xL2Act=SGG(iGroup)%L2Act, &
                         xNLEV=SGG(iGroup)%nLev, &
                         xNSM=SGG(iGroup)%NSM, &
                         xnRasMx=SGG(iGroup)%nRasMx(1:SGG(iGroup)%nRsPrt), &
                         xHeadEl=SGG(iGroup)%HeadEl(1:SGG(iGroup)%nHead), &
                         xHeadSpin=SGG(iGroup)%HeadSpin(1:SGG(iGroup)%nHead), &
                         xIHead=iH, &
                         xMidLev=SGG(iGroup)%MidLev)
      SGG(iGroup)%MidLev = SGS(jS)%MidLev
    end if
    ! the order of this build is the persistent order of the group
    call mma_deallocate(SGG(iGroup)%VOrd,safe='*')
    call mma_allocate(SGG(iGroup)%VOrd,size(SGS(jS)%VKey,kind=iwp),Label='SGG%VOrd')
    SGG(iGroup)%VOrd(:) = SGS(jS)%VKey(:)
    if (SG_Grp_Full(jS)) call SG_Make_Tables(jS)
  end do

end subroutine Group_Rebuild

!> Build the determinant reordering (SDREO) for state iState, if not yet
!> done. It is needed only by the SD/CSF codec (CASVB with Faroald, and the
!> MOLCAS_CI_VERIFY=SIGMA checks). Only available for CAS, where SG_Init has
!> already built the CDCInfo tables it relies on. With ms2 present, the
!> tables are those of the determinants of 2M_S = ms2 (rebuilt if they were
!> made for another M_S); without it, those that exist (by default M_S = S).
subroutine SG_Mk_SDREO(iState,ms2)
  integer(kind=iwp), intent(in) :: iState
  integer(kind=iwp), intent(in), optional :: ms2
  if (present(ms2)) then
    if (allocated(SGS(iState)%CDCInfo) .and. (SGS(iState)%Det_MS2 /= ms2)) call SG_Free_CDC(SGS(iState))
  end if
  if (allocated(SGS(iState)%SDREO)) return
  if (SGS(iState)%nRsPrt /= 1) then
    write(u6,*) 'SG_Mk_SDREO: the SD/CSF codec is only available for CASSCF'
    call Abend()
  end if
  if (.not. allocated(SGS(iState)%CDCInfo)) call Mk_CDC(SGS(iState),ms2)
  call Mk_SDREO_SGUGA(SGS(iState))
end subroutine SG_Mk_SDREO

end module SGUGA_Setup
