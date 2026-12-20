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

!> The determinant format of CASVB in the CI interface, for every CI
!> library and without Lucia: the expansion of CSF vectors in it and back
!> (CI_Lib_CSF_To_Dets, CI_Lib_Dets_To_CSF), and the sigma vector in it
!> (CI_Lib_Sigma_Det). The format is that of Lucia's determinants (their
!> ordering and phase); the expansion is SGUGA's own (SD_CSF_Codec on the
!> tables of Mk_CDC and Mk_SDREO_SGUGA, and CI_SG_ReOrd). CAS only.
module CI_Lib_Dets

use CI_Lib_Checks, only: CI_SG_HPsi, CI_Tim_HPsi, CI_Tim_Off, CI_Tim_On
use CI_Lib_Core, only: CI_Chk_Report_Dev, CI_Lib_Basis_To_File, CI_Lib_File_To_Basis, CI_Lib_Input_State, CI_Lib_Sigma, &
                       CI_Lucia_Active
use CI_Lib_Defs, only: CI_Lib_Lucia, CI_Lib_Selected
use CI_Lib_Info, only: CI_Lib_Space, CI_SG_VB_Space
use CI_Lib_States, only: CI_Free_State, CI_Setup_SG
use CI_SD_CSF_Codec, only: CSF_to_SD, SD_CSF_Codec, SD_to_CSF
use CI_SG_Lucia_Bridge, only: CI_SG_ReOrd
use CI_Verify_Options, only: CI_Verify
use sguga, only: SG_Mk_SDREO, SGS
use Lucia_Interface, only: Lucia_Util
use lucia_data, only: IREFSM, Sigma_on_disk
use cands, only: ICSM, ISSM
use Molcas, only: MxSym
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
private

! the multiplicity of the wave function of CASVB (CI_Lib_Dets_VB_Spin)
integer(kind=iwp) :: VB_iSpin = 0

public :: CI_Lib_CSF_To_Dets, CI_Lib_Dets_To_CSF, CI_Lib_Dets_VB_Spin, CI_Lib_Sigma_Det

contains

!> The sigma vector S = H C in the determinant format of CASVB, symmetry
!> iSym, nDet determinants; TU/TUVX as for CI_Lib_Sigma. With Lucia
!> selected, Lucia's own determinant sigma (Lucia_Sigma_Det); with any
!> other library through the CSF bases of the spins in C (Sigma_Det_CSF:
!> the spin of the CI space in the library, higher ones in SGUGA). Under
!> MOLCAS_CI_VERIFY=SIGMA, when Lucia is active, Lucia's determinant sigma
!> and the CSF route are compared: with Lucia selected, the CSF route of
!> SGUGA (any symmetry; Lucia's own CSF sigma serves only the symmetry of
!> the state), otherwise Lucia as the reference. The result of the
!> selected library is kept.
subroutine CI_Lib_Sigma_Det(iState,iSym,nTU,TU,nTUVX,TUVX,nDet,C,S)
  integer(kind=iwp), intent(in) :: iState, iSym, nTU, nTUVX, nDet
  real(kind=wp), intent(in) :: TU(nTU), TUVX(nTUVX)
  real(kind=wp), intent(inout) :: C(nDet)
  real(kind=wp), intent(out) :: S(nDet)
  real(kind=wp) :: TimT(2)
  ! the check is reported once per run (CI_Chk_Report_Dev)
  logical(kind=iwp), save :: Done = .false.
  real(kind=wp), allocatable :: CR(:), SR(:)
  real(kind=wp), parameter :: Thr = 1.0e-10_wp
  call CI_Tim_On(TimT)
  if (CI_Verify('SIGMA') .and. CI_Lib_Input_State(iState) .and. CI_Lucia_Active()) then
    call mma_allocate(CR,nDet,Label='CI_SDet_CR')
    call mma_allocate(SR,nDet,Label='CI_SDet_SR')
    CR(:) = C(:)
    if (CI_Lib_Selected == CI_Lib_Lucia) then
      ! the CSF route, all spin blocks with SGUGA
      call Sigma_Det_CSF(iState,iSym,nTU,TU,nTUVX,TUVX,nDet,CR,SR,.true.)
    else
      call Lucia_Sigma_Det(iSym,nTU,TU,nTUVX,TUVX,nDet,CR,SR,.false.)
    end if
    call Sigma_Det_Run(iState,iSym,nTU,TU,nTUVX,TUVX,nDet,C,S)
    call CI_Chk_Report_Dev('CI_Lib_Sigma_Det: Lucia determinant sigma vs the CSF route',maxval(abs(S(:)-SR(:))),Thr,Done)
    call mma_deallocate(SR)
    call mma_deallocate(CR)
  else
    call Sigma_Det_Run(iState,iSym,nTU,TU,nTUVX,TUVX,nDet,C,S)
  end if
  call CI_Tim_Off(CI_Tim_HPsi,TimT)
end subroutine CI_Lib_Sigma_Det

!> CI_Lib_Sigma_Det of the selected library, without checks
subroutine Sigma_Det_Run(iState,iSym,nTU,TU,nTUVX,TUVX,nDet,C,S)
  integer(kind=iwp), intent(in) :: iState, iSym, nTU, nTUVX, nDet
  real(kind=wp), intent(in) :: TU(nTU), TUVX(nTUVX)
  real(kind=wp), intent(inout) :: C(nDet)
  real(kind=wp), intent(out) :: S(nDet)
  if (CI_Lib_Selected == CI_Lib_Lucia) then
    call Lucia_Sigma_Det(iSym,nTU,TU,nTUVX,TUVX,nDet,C,S,.true.)
  else
    call Sigma_Det_CSF(iState,iSym,nTU,TU,nTUVX,TUVX,nDet,C,S,.false.)
  end if
end subroutine Sigma_Det_Run

!> Lucia's sigma vector in its determinant basis (= the determinant format
!> of CASVB), symmetry iSym; Lucia must be active (selected, or as the
!> reference under MOLCAS_CI_VERIFY). Lucia's determinant sigma is not
!> spin-projected. Mark_Disk: Lucia's sigma is left on disk for its
!> densities (Sigma_on_disk); .false. for a reference evaluation, which
!> leaves the flag as it was.
subroutine Lucia_Sigma_Det(iSym,nTU,TU,nTUVX,TUVX,nDet,C,S,Mark_Disk)
  integer(kind=iwp), intent(in) :: iSym, nTU, nTUVX, nDet
  real(kind=wp), intent(in) :: TU(nTU), TUVX(nTUVX)
  real(kind=wp), intent(inout) :: C(nDet)
  real(kind=wp), intent(out) :: S(nDet)
  logical(kind=iwp), intent(in) :: Mark_Disk
  integer(kind=iwp) :: IREFSM_Save
  logical(kind=iwp) :: On_Disk_Save
  if (.not. CI_Lucia_Active()) call SysAbendMsg('CI_Lib_Sigma_Det','the determinant sigma of Lucia without an active Lucia','')
  On_Disk_Save = Sigma_on_disk
  IREFSM_Save = IREFSM
  IREFSM = iSym
  ICSM = iSym
  ISSM = iSym
  call Lucia_Util('Sigma',CI_Vector=C(:),Sigma_Vector=S(:),nTU=nTU,TU=TU,nTUVX=nTUVX,TUVX=TUVX)
  ! the sigma vector exists on disk (densi_master)
  Sigma_on_disk = .true.
  if (.not. Mark_Disk) Sigma_on_disk = On_Disk_Save
  IREFSM = IREFSM_Save
  ICSM = IREFSM
  ISSM = IREFSM
end subroutine Lucia_Sigma_Det

!> The sigma vector in the determinant format of CASVB through CSF bases,
!> spin block by spin block. H commutes with S^2, so with U_S' the
!> determinant expansion (at M_S = S) of the CSFs of spin S',
!>   H C = Sum_{S' >= S} U_S' H_S' U_S'^T C.
!> The block S' = S is that of the CI space in the selected library; a
!> block S' > S (WAVE of CASVB with a spin above that of the CI space, or
!> vectors in a determinant spin basis) goes through SGUGA in the state
!> CI_SG_VB_Space. The spin given by CASVB (CI_Lib_Dets_VB_Spin) is tried
!> first, the other spins only while a part of the norm of C is left. A
!> block whose part of the norm is below Thr_Skip (amplitude 1e-12,
!> relative) is not applied. Whatever is left after all spins (only a
!> fault of the tables) stops the run. SG_Ref: the block S' = S with SGUGA
!> too (the reference of MOLCAS_CI_VERIFY=SIGMA with Lucia selected).
subroutine Sigma_Det_CSF(iState,iSym,nTU,TU,nTUVX,TUVX,nDet,C,S,SG_Ref)
  integer(kind=iwp), intent(in) :: iState, iSym, nTU, nTUVX, nDet
  real(kind=wp), intent(in) :: TU(nTU), TUVX(nTUVX), C(nDet)
  real(kind=wp), intent(out) :: S(nDet)
  logical(kind=iwp), intent(in) :: SG_Ref
  integer(kind=iwp) :: iSpin_S, Mult, Mult_Max, nCSF
  real(kind=wp) :: Norm_B, Norm_C, Norm_Left
  character(len=80) :: Txt
  real(kind=wp), allocatable :: CC(:), SC(:), T(:)
  real(kind=wp), parameter :: Thr_Pure = 1.0e-10_wp, Thr_Skip = 1.0e-24_wp
  S(:) = Zero
  Norm_C = sum(C(:)**2)
  if (Norm_C == Zero) return
  call mma_allocate(T,nDet,Label='CI_SDet_T')
  ! the spin of the CI space, in the selected library
  nCSF = CI_Lib_Space(iState)%nCSF(iSym)
  call mma_allocate(CC,nCSF,Label='CI_SDet_C')
  call mma_allocate(SC,nCSF,Label='CI_SDet_S')
  ! (SGUGA: the order of the files = its basis)
  call CI_Lib_Dets_To_CSF(iState,iSym,SG_Ref,nDet,C,nCSF,CC)
  Norm_B = sum(CC(:)**2)
  Norm_Left = Norm_C-Norm_B
  if (Norm_B > Thr_Skip*Norm_C) then
    if (SG_Ref) then
      call CI_SG_HPsi(iState,CC,nCSF,iSym,SC,TUVX,nTUVX,TU,nTU,.false.)
    else
      call CI_Lib_Sigma(iState,0,iSym,iSym,.false.,.true.,nTU,TU,nTUVX,TUVX,nCSF,CC,nCSF,SC)
    end if
    call CI_Lib_CSF_To_Dets(iState,iSym,SG_Ref,nCSF,SC,nDet,S)
  end if
  call mma_deallocate(SC)
  call mma_deallocate(CC)
  ! the higher spins: first that of CASVB, then the others
  iSpin_S = CI_Lib_Space(iState)%iSpin
  Mult_Max = min(CI_Lib_Space(iState)%nActEl,2*CI_Lib_Space(iState)%nLev-CI_Lib_Space(iState)%nActEl)+1
  if ((VB_iSpin > iSpin_S) .and. (Norm_Left > Thr_Pure*Norm_C)) then
    call Spin_Block(iState,iSym,VB_iSpin,nTU,TU,nTUVX,TUVX,nDet,C,T,Norm_B,Thr_Skip*Norm_C)
    S(:) = S(:)+T(:)
    Norm_Left = Norm_Left-Norm_B
  end if
  do Mult=iSpin_S+2,Mult_Max,2
    if (Norm_Left <= Thr_Pure*Norm_C) exit
    if (Mult == VB_iSpin) cycle
    call Spin_Block(iState,iSym,Mult,nTU,TU,nTUVX,TUVX,nDet,C,T,Norm_B,Thr_Skip*Norm_C)
    S(:) = S(:)+T(:)
    Norm_Left = Norm_Left-Norm_B
  end do
  call mma_deallocate(T)
  if (Norm_Left > Thr_Pure*Norm_C) then
    write(Txt,'(A,ES10.3,A,I0)') 'fraction of the norm in no spin block ',Norm_Left/Norm_C,', 2S+1 = ',iSpin_S
    call SysAbendMsg('CI_Lib_Sigma_Det','the spin blocks of the CASVB vector do not add up to it:',' '//trim(Txt))
  end if
end subroutine Sigma_Det_CSF

!> One spin block S' > S (multiplicity Mult) of Sigma_Det_CSF: T = U_S'
!> H_S' U_S'^T C with SGUGA in the state CI_SG_VB_Space; Norm_B = |U_S'^T
!> C|^2. The block is not applied (T = 0) if Norm_B <= Thr_Abs. Under
!> MOLCAS_CI_VERIFY=SIGMA (once per run): U_S^T U_S' U_S'^T C = 0, the
!> determinant tables of the two spins agree.
subroutine Spin_Block(iState,iSym,Mult,nTU,TU,nTUVX,TUVX,nDet,C,T,Norm_B,Thr_Abs)
  integer(kind=iwp), intent(in) :: iState, iSym, Mult, nTU, nTUVX, nDet
  real(kind=wp), intent(in) :: TU(nTU), TUVX(nTUVX), C(nDet), Thr_Abs
  real(kind=wp), intent(out) :: T(nDet), Norm_B
  integer(kind=iwp) :: nCSF, nV
  logical(kind=iwp), save :: Done = .false.
  real(kind=wp), allocatable :: CC(:), D(:), V1(:), V2(:)
  integer(kind=iwp), parameter :: iVB = CI_SG_VB_Space
  real(kind=wp), parameter :: Thr = 1.0e-10_wp
  T(:) = Zero
  Norm_B = Zero
  call VB_Setup(iState,Mult)
  nV = CI_Lib_Space(iVB)%nCSF(iSym)
  if (nV == 0) return
  call mma_allocate(D,nDet,Label='CI_SDet_D')
  call mma_allocate(V1,nV,Label='CI_SDet_V1')
  call mma_allocate(V2,nV,Label='CI_SDet_V2')
  ! U_S'^T C: determinants -> CSFs (configuration order) -> split graph
  D(:) = C(:)
  V1(:) = Zero
  call SD_CSF_Codec(D,V1,SD_to_CSF,iSym,iVB)
  call CI_SG_ReOrd(iVB,iSym,0,nV,V1,V2)
  Norm_B = sum(V2(:)**2)
  if (CI_Verify('SIGMA') .and. (.not. Done) .and. (Norm_B > Thr_Abs)) then
    ! the projection U_S'^T C back to the determinants has no part of spin S
    call CI_SG_ReOrd(iVB,iSym,1,nV,V2,V1)
    call SD_CSF_Codec(D,V1,CSF_to_SD,iSym,iVB)
    nCSF = CI_Lib_Space(iState)%nCSF(iSym)
    call mma_allocate(CC,nCSF,Label='CI_SDet_CC')
    call CI_Lib_Dets_To_CSF(iState,iSym,.false.,nDet,D,nCSF,CC)
    call CI_Chk_Report_Dev('CI_Lib_Sigma_Det: overlap of the spin blocks S and S''',maxval(abs(CC(:)))/sqrt(Norm_B),Thr, &
                           Done)
    call mma_deallocate(CC)
  end if
  if (Norm_B > Thr_Abs) then
    ! H_S' in the split graph of the state, and back to the determinants
    call CI_SG_HPsi(iVB,V2,nV,iSym,V1,TUVX,nTUVX,TU,nTU,.false.)
    call CI_SG_ReOrd(iVB,iSym,1,nV,V1,V2)
    call SD_CSF_Codec(T,V2,CSF_to_SD,iSym,iVB)
  end if
  call mma_deallocate(V2)
  call mma_deallocate(V1)
  call mma_deallocate(D)
end subroutine Spin_Block

!> The state CI_SG_VB_Space: the CAS graph of the CI state iState with the
!> multiplicity Mult (> that of iState), its determinant tables at the M_S
!> of iState (the determinant format of CASVB). Rebuilt only for a new
!> Mult; freed by CI_Lib_Close.
subroutine VB_Setup(iState,Mult)
  integer(kind=iwp), intent(in) :: iState, Mult
  integer(kind=iwp) :: i, iSym, ms2, nLev, nRas(MxSym,1), nRasEl(1)
  character(len=80) :: Txt
  integer(kind=iwp), parameter :: iVB = CI_SG_VB_Space
  ms2 = CI_Lib_Space(iState)%iSpin-1
  if (CI_Lib_Space(iVB)%Active) then
    ! the slot must hold a spin block of this CI space (slot 2 is used by
    ! no other part of a program that runs CASVB; RASSI uses it for its
    ! second wave function)
    if ((CI_Lib_Space(iVB)%nActEl /= CI_Lib_Space(iState)%nActEl) .or. (CI_Lib_Space(iVB)%nLev /= CI_Lib_Space(iState)%nLev) &
        .or. (CI_Lib_Space(iVB)%iSpin <= CI_Lib_Space(iState)%iSpin)) &
      call SysAbendMsg('CI_Lib_Sigma_Det','the CI state CI_SG_VB_Space is in use by another part of the program',' ')
    if (CI_Lib_Space(iVB)%iSpin == Mult) return
    call CI_Free_State(iVB)
  end if
  nLev = CI_Lib_Space(iState)%nLev
  nRas(:,:) = 0
  do i=1,nLev
    nRas(CI_Lib_Space(iState)%ISm(i),1) = nRas(CI_Lib_Space(iState)%ISm(i),1)+1
  end do
  nRasEl(1) = CI_Lib_Space(iState)%nActEl
  call CI_Setup_SG(iVB,CI_Lib_Space(iState)%nSym,nRasEl(1),Mult,CI_Lib_Space(iState)%STSym,nRas,nRasEl,1, &
                   CI_Lib_Space(iState)%Level,CI_Lib_Space(iState)%L2Act,nLev,CI_Lib_Space(iState)%ISm,'FULL')
  call SG_Mk_SDREO(iState)
  call SG_Mk_SDREO(iVB,ms2)
  ! both spins in the same determinant vector
  do iSym=1,CI_Lib_Space(iState)%nSym
    if (SGS(iVB)%Det_nDet(iSym) /= SGS(iState)%Det_nDet(iSym)) then
      write(Txt,'(3(A,I0))') 'symmetry ',iSym,': ',SGS(iVB)%Det_nDet(iSym),' and ',SGS(iState)%Det_nDet(iSym)
      call SysAbendMsg('CI_Lib_Sigma_Det','different determinant spaces of the spin blocks:',' '//trim(Txt))
    end if
  end do
end subroutine VB_Setup

!> CASVB: the multiplicity 2S'+1 of its wave function (WAVE; 0 or that of
!> the CI space: none other), the first spin block tried by
!> CI_Lib_Sigma_Det above that of the CI space
subroutine CI_Lib_Dets_VB_Spin(iSpin_VB)
  integer(kind=iwp), intent(in) :: iSpin_VB
  VB_iSpin = iSpin_VB
end subroutine CI_Lib_Dets_VB_Spin

!> A CSF vector CSF (symmetry iSym, nCSF CSFs; in the order of the files
!> for In_File, else in the basis of the selected library) expanded in the
!> determinant format of CASVB, Det (nDet determinants at M_S = S)
subroutine CI_Lib_CSF_To_Dets(iState,iSym,In_File,nCSF,CSF,nDet,Det)
  integer(kind=iwp), intent(in) :: iState, iSym, nCSF, nDet
  logical(kind=iwp), intent(in) :: In_File
  real(kind=wp), intent(in) :: CSF(nCSF)
  real(kind=wp), intent(out) :: Det(nDet)
  real(kind=wp), allocatable :: T1(:), T2(:)
  call Det_Format_Check('CI_Lib_CSF_To_Dets',iState,iSym,nCSF,nDet)
  call mma_allocate(T1,nCSF,Label='CI_C2D_T1')
  call mma_allocate(T2,nCSF,Label='CI_C2D_T2')
  T1(:) = CSF(:)
  if (.not. In_File) call CI_Lib_Basis_To_File(iState,iSym,nCSF,T1)
  ! split-graph order -> the configuration order of the codec
  call CI_SG_ReOrd(iState,iSym,1,nCSF,T1,T2)
  Det(:) = Zero
  call SD_CSF_Codec(Det,T2,CSF_to_SD,iSym)
  call mma_deallocate(T2)
  call mma_deallocate(T1)
end subroutine CI_Lib_CSF_To_Dets

!> The inverse of CI_Lib_CSF_To_Dets: the determinant vector Det of CASVB's
!> format projected on the CSFs (exact for a pure spin state), in the order
!> of the files for To_File, else in the basis of the selected library
subroutine CI_Lib_Dets_To_CSF(iState,iSym,To_File,nDet,Det,nCSF,CSF)
  integer(kind=iwp), intent(in) :: iState, iSym, nDet, nCSF
  logical(kind=iwp), intent(in) :: To_File
  real(kind=wp), intent(in) :: Det(nDet)
  real(kind=wp), intent(out) :: CSF(nCSF)
  real(kind=wp), allocatable :: D(:), T(:)
  call Det_Format_Check('CI_Lib_Dets_To_CSF',iState,iSym,nCSF,nDet)
  call mma_allocate(D,nDet,Label='CI_D2C_D')
  call mma_allocate(T,nCSF,Label='CI_D2C_T')
  D(:) = Det(:)
  T(:) = Zero
  call SD_CSF_Codec(D,T,SD_to_CSF,iSym)
  ! the configuration order of the codec -> split-graph order
  call CI_SG_ReOrd(iState,iSym,0,nCSF,T,CSF)
  if (.not. To_File) call CI_Lib_File_To_Basis(iState,iSym,nCSF,CSF)
  call mma_deallocate(T)
  call mma_deallocate(D)
end subroutine CI_Lib_Dets_To_CSF

!> The conditions of the determinant format of CASVB: the codec works on the
!> split graph of state 1 of a CAS space, and the dimensions must be those
!> of its tables
subroutine Det_Format_Check(Caller,iState,iSym,nCSF,nDet)
  character(len=*), intent(in) :: Caller
  integer(kind=iwp), intent(in) :: iState, iSym, nCSF, nDet
  character(len=80) :: Txt
  if ((iState /= 1) .or. (CI_Lib_Space(iState)%nRsPrt /= 1)) then
    write(Txt,'(A,I0,A,I0)') 'CI state ',iState,', RAS partitions ',CI_Lib_Space(iState)%nRsPrt
    call SysAbendMsg(Caller,'the determinant format of CASVB exists only for CAS spaces of CI state 1:',' '//trim(Txt))
  end if
  call SG_Mk_SDREO(iState)
  if ((nCSF /= CI_Lib_Space(iState)%nCSF(iSym)) .or. (nDet /= size(SGS(iState)%SDREO(iSym)%A,kind=iwp))) then
    write(Txt,'(4(A,I0))') 'CSFs ',nCSF,' (space ',CI_Lib_Space(iState)%nCSF(iSym),'), determinants ',nDet,' (format ', &
                           size(SGS(iState)%SDREO(iSym)%A,kind=iwp)
    call SysAbendMsg(Caller,'the dimensions differ from those of the CI space:',' '//trim(Txt)//')')
  end if
end subroutine Det_Format_Check

end module CI_Lib_Dets
