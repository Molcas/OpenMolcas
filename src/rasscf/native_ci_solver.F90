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
! Copyright (C) Bjorn O. Roos                                          *
!               Per Ake Malmqvist                                      *
!               1991, Jeppe Olsen                                      *
!               1991,1996, Markus P. Fuelscher                         *
!               2026, Roland Lindh                                     *
!***********************************************************************
!  Native_CI_Solver
!
!> @brief
!>   The CI solver of OpenMolcas itself (Davidson through the CI library,
!>   SGUGA/Lucia/GAS) as an RDM_CI_solver_t.
!>
!> @details
!> The CI vectors live on JOBIPH. At the final iteration (IFINAL = 2) the
!> states may be rotated (XMS, CMS, ROST) before the densities are taken,
!> and the CI vectors are reordered to split-graph order and printed.
!***********************************************************************

#include "macros.fh"

module Native_CI_Solver

use RDM_CI_Solver, only: RDM_CI_solver_t
use Definitions, only: wp, iwp

implicit none
private

type, extends(RDM_CI_solver_t) :: Native_CI_solver_t
contains
  procedure :: solve => Native_Solve
  procedure :: state_rdms => Native_State_RDMs
  procedure :: rf_state_rdms => Native_RF_State_RDMs
  procedure :: before_rdms => Native_Before_RDMs
  procedure :: after_rdms => Native_After_RDMs
  procedure :: rf_reference => Native_RF_Reference
  procedure :: rf_overlap => Native_RF_Overlap
  procedure :: rf_store => Native_RF_Store
end type Native_CI_solver_t

! Disk address of the next CI vector to read from JOBIPH
integer(kind=iwp) :: iDisk_Next = 0

integer(kind=iwp), parameter :: istate = 1

public :: Native_CI_solver_t

contains

subroutine Native_Solve(this,IFINAL,TUVX,Skipped)
  use wadr, only: FMO
  use rasscf_global, only: NACPR2
  class(Native_CI_solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: IFINAL
  real(kind=wp), intent(inout) :: TUVX(*)
  logical(kind=iwp), intent(out) :: Skipped
  ! Davidson diagonalization
  call DavCtl(size(FMO),FMO,NACPR2,TUVX,IFINAL)
  Skipped = .false.
  unused_var(this)
end subroutine Native_Solve

!> Densities of root jRoot from the CI vector following the previous one
!> on JOBIPH (Native_Before_RDMs positions at the first one).
subroutine Native_State_RDMs(this,jRoot,D,DS,P,PA)
  use RAS_CI_Dens, only: RAS_PDMs
  use sxci, only: IDXSX
  use CI_Input, only: iDoGAS
  use CI_Lib_Info, only: CI_Lib_Space
  use rasscf_global, only: NAC, NACPR2, NCONF
  use rasscf_files, only: JOBIPH
  use PrintLevel, only: DEBUG
  use output_ras, only: IPRLOC
  use stdalloc, only: mma_allocate, mma_deallocate
  class(Native_CI_solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: jRoot
  real(kind=wp), intent(inout) :: D(*), DS(*), P(*), PA(*)
  real(kind=wp), allocatable :: CIVec(:)

  call mma_allocate(CIVEC,NCONF,Label='CIVEC')
  call DDafile(JOBIPH,2,CIVEC,nConf,iDisk_Next)
  if (IPRLOC(3) >= DEBUG) call DVcPrt('CI-Vec in CI step',' ',CIVEC,nConf)
  if (NAC >= 1) call RAS_PDMs(CIVEC,size(CIVEC),D=D(1:NAC**2),SD=DS(1:NAC**2),P=P(1:NACPR2),PA=PA(1:NACPR2),nD=NAC**2,nP=NACPR2)
  if ((CI_Lib_Space(istate)%IFRAS > 2) .or. iDoGAS) call CISX(IDXSX,D,DS,P,PA)
  call mma_deallocate(CIVEC)
  unused_var(this)
  unused_var(jRoot)
end subroutine Native_State_RDMs

!> Densities of the reaction-field root iRoot from its CI vector on JOBIPH
subroutine Native_RF_State_RDMs(this,jRoot,D,DS,P,PA)
  use RAS_CI_Dens, only: RAS_PDMs
  use sxci, only: IDXSX
  use CI_Input, only: iDoGAS, NACTEL
  use CI_Lib_Info, only: CI_Lib_Space
  use rasscf_global, only: IADR15, NAC, NACPR2, NCONF
  use rasscf_files, only: JOBIPH
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: One
  class(Native_CI_solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: jRoot
  real(kind=wp), intent(inout) :: D(*), DS(*), P(*), PA(*)
  integer(kind=iwp) :: iDisk, iOpt, kRoot
  real(kind=wp), allocatable :: CIVec(:)

  call mma_allocate(CIVEC,NCONF,Label='CIVEC')
  if (NACTEL == 0) then
    CIVEC(1) = One
  else
    iDisk = IADR15(4)
    do kRoot=1,jRoot
      iOpt = 0
      if (kRoot == jRoot) iOpt = 2
      call DDafile(JOBIPH,iOpt,CIVEC,nConf,iDisk)
    end do
  end if
  call RAS_PDMs(CIVEC,size(CIVEC),D=D(1:NAC**2),SD=DS(1:NAC**2),P=P(1:NACPR2),PA=PA(1:NACPR2),nD=NAC**2,nP=NACPR2)
  call mma_deallocate(CIVEC)
  if ((CI_Lib_Space(istate)%IFRAS > 2) .or. iDoGAS) call CISX(IDXSX,D,DS,P,PA)
  unused_var(this)
end subroutine Native_RF_State_RDMs

!> At the final iteration, rotate the states (XMS, CMS, ROST) if requested;
!> then position at the first CI vector on JOBIPH.
subroutine Native_Before_RDMs(this,IFINAL,CMO,FI,TUVX)
  use CMS, only: CMSGiveOpt, iCMSOpt
  use wadr, only: FA
  use rasscf_global, only: CMSStartMat, IADR15, ICMSP, iRotPsi, IXMSP, lRoots
  use Definitions, only: u6
  class(Native_CI_solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: IFINAL
  real(kind=wp), intent(in) :: CMO(*)
  real(kind=wp), intent(inout) :: FI(*), TUVX(*)
  logical(kind=iwp) :: Do_Rotate

  if (IFINAL == 2) then
    if (IXMSP == 1) call XMSRot(CMO,FI,FA)
    if (ICMSP == 1) then
      if (trim(CMSStartMat) == 'XMS') call XMSRot(CMO,FI,FA)
      if (.not. CMSGiveOpt) then
        if (lRoots == 2) iCMSOpt = 2
        if (lRoots >= 3) iCMSOpt = 1
      end if
      if (iCMSOpt == 1) then
        call CMSOpt(TUVX)
      else if (iCMSOpt == 2) then
        call CMSRot(TUVX)
      end if
    end if
    Do_Rotate = .false.
    if (IRotPsi == 1) call f_inquire('ROT_VEC',Do_Rotate)
    if (Do_Rotate) then
      call RotState()
    else
      if (IRotPsi == 1) write(u6,'(6X,A)') 'Do_Rotate.txt is not found. MCSCF states will not be rotated'
    end if
  end if
  iDisk_Next = IADR15(4)
  unused_var(this)
end subroutine Native_Before_RDMs

!> At the final iteration reorder the CI vectors to the split-graph GUGA
!> conventions, save and print them.
subroutine Native_After_RDMs(this,IFINAL)
  use input_ras, only: Key
  use rasscf_global, only: ENER, IADR15, ITER, lRoots, NAC, NCONF, PrwThr
  use Orbital_Spaces, only: NISH
  use CI_Input, only: ISPIN, STSYM
  use CI_Lib_States, only: CI_PrWF
  use CI_Lib_Core, only: CI_Lib_Basis_To_File
  use rasscf_files, only: JOBIPH
  use PrintLevel, only: DEBUG, USUAL
  use output_ras, only: IPRLOC
#ifdef _HDF5_
  use mh5, only: mh5_put_dset
  use RASWfn, only: wfn_cicoef
#endif
  use stdalloc, only: mma_allocate, mma_deallocate
  use Definitions, only: u6
  class(Native_CI_solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: IFINAL
  integer(kind=iwp) :: i, iDisk, iPrLev, jDisk, LuVecDet
  character(len=128) :: filename
  real(kind=wp), allocatable :: CIV(:)
  integer(kind=iwp), external :: IsFreeUnit

  if ((IFINAL /= 2) .or. (NAC <= 0)) return
  IPRLEV = IPRLOC(3)
  if (IPRLEV >= USUAL) then
    write(u6,*)
    write(u6,'(6X,A)') repeat('*',120)
    write(u6,'(54X,A)') 'Wave function printout:'
    write(u6,'(23X,A)') 'occupation of active orbitals, and spin coupling of open shells (u,d: Spin up or down)'
    write(u6,'(6X,A)') repeat('*',120)
    write(u6,*)
    write(u6,'(6x,A)') 'Note: transformation to natural orbitals'
    write(u6,'(6x,A)') 'has been made, which may change the order of the CSFs.'
  end if
  call mma_allocate(CIV,nConf,Label='CIV')
  iDisk = IADR15(4)
  LuVecDet = 0
  do i=1,lRoots
    jDisk = iDisk
    ! load back one CI vector at the time
    call DDafile(JOBIPH,2,CIV,nConf,iDisk)
    if (IPRLEV >= DEBUG) call DVcPrt('CI-Vec in CI step, last cycle',' ',CIV,nConf)
    ! to the split-graph order of the files
    call CI_Lib_Basis_To_File(istate,STSYM,nConf,CIV)
    ! the phase in this common order, the same for all CI back ends
    call VecPhase(CIV,nConf)

    ! save reordered CI vector on disk (also for GAS: the split-graph order
    ! of the GAS graph)
    call DDafile(JOBIPH,1,CIV,nConf,jDisk)
#   ifdef _HDF5_
    call mh5_put_dset(wfn_cicoef,CIV(1:nConf),[nconf,1],[0,i-1])
#   endif
    ! printout of the wave function
    if (IPRLEV >= USUAL) then
      write(u6,*)
      write(u6,'(6X,A,F6.2,A,I3)') 'printout of CI-coefficients larger than',PRWTHR,' for root',i
      write(u6,'(6X,A,F15.6)') 'energy=',ENER(I,ITER)
      if (Key('PRSD')) then
        ! Define filename to write GronOR vecdet files (tps/cdg 20210430)
        write(filename,'(a7,i0)') 'VECDET.',i
        LuVecDet = IsFreeUnit(39)
        call Molcas_open(LuVecDet,filename)
        write(LuVecDet,'(8i4)') nish
      end if
      call CI_PrWF(iState,STSYM,PRWTHR,iSpin,CIV,nConf,Key('PRSD'),LUVECDET)
      ! Close GronOR vecdet file (tps/cdg 20210430)
      if (Key('PRSD')) close(LuVecDet)
    end if
  end do
  call mma_deallocate(CIV)
  unused_var(this)
end subroutine Native_After_RDMs

subroutine Native_RF_Reference(this,Compare,RF,rNorm)
  use rasscf_global, only: NCONF, IADR15
  class(Native_CI_solver_t), intent(in) :: this
  logical(kind=iwp), intent(in) :: Compare
  real(kind=wp), intent(inout) :: RF(*)
  real(kind=wp), intent(out) :: rNorm
  real(kind=wp), external :: DDot_
  rNorm = 0.0_wp
  if (Compare) then
    call Get_dArray('RF CASSCF Vector',RF,nConf)
    rNorm = sqrt(DDot_(nConf,RF,1,RF,1))
    iDisk_Next = IADR15(4)
  end if
  unused_var(this)
end subroutine Native_RF_Reference

function Native_RF_Overlap(this,i,RF) result(q)
  use rasscf_global, only: NCONF
  use rasscf_files, only: JOBIPH
  use stdalloc, only: mma_allocate, mma_deallocate
  class(Native_CI_solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: i
  real(kind=wp), intent(in) :: RF(*)
  real(kind=wp) :: q
  real(kind=wp), allocatable :: Temp(:)
  real(kind=wp), external :: DDot_
  call mma_allocate(Temp,nConf,Label='Temp')
  call DDafile(JOBIPH,2,Temp,nConf,iDisk_Next)
  q = abs(DDot_(nConf,Temp,1,RF,1))
  call mma_deallocate(Temp)
  unused_var(this)
  unused_var(i)
end function Native_RF_Overlap

!> The CI vector of the RF root becomes the reference
subroutine Native_RF_Store(this,RF)
  use rasscf_global, only: IADR15, iPCMRoot, NCONF
  use rasscf_files, only: JOBIPH
  class(Native_CI_solver_t), intent(in) :: this
  real(kind=wp), intent(inout) :: RF(*)
  integer(kind=iwp) :: i, jDisk
  real(kind=wp) :: rdum(1)
  jDisk = IADR15(4)
  do i=1,IPCMROOT-1
    call DDafile(JOBIPH,0,rdum,nConf,jDisk)
  end do
  call DDafile(JOBIPH,2,RF,nConf,jDisk)
  unused_var(this)
end subroutine Native_RF_Store

end module Native_CI_Solver
