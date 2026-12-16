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
! Copyright (C) 2026, Okan Koeksal                                     *
!***********************************************************************

module UMP2_Global

use Para_Info, only: Is_Real_Par, MyRank, nProcs
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
private

! ---------------------------------------------------------------------
! Shared state for the open-shell MP2 energy implementations.
!
! The C1 UMP2 driver supports conventional stored AO integrals and
! Cholesky vectors in serial and MPI calculations.  Non-C1 references
! are handled by the symmetry-blocked open-shell MP2 driver.
!
! Para_Info remains the source of MPI rank information.  The C1
! Cholesky driver assembles complete replicated transformed vectors
! before the occupied-pair contractions are distributed across ranks.
! ---------------------------------------------------------------------

! Dimensions of the reference.
!
! nBas: number of AO basis functions.
! nOrb: number of retained MOs per spin, excluding basis directions
!       removed during SCF.
!
! These are scalars for the C1 drivers.  The symmetry-blocked path
! maintains its irrep-resolved dimensions separately.
!
! Total occupied-orbital counts, including frozen core.
! nOccA, nOccB
!
! Number of occupied orbitals frozen in each spin space.
!
! Required:
!   0 <= nFro <= min(nOccA,nOccB)
!
! ExplicitFrozen distinguishes an explicit "Frozen = 0" request
! from an input in which no frozen-core choice was supplied.
!
! Correlated occupied and virtual dimensions.
!
! nOA = nOccA - nFro
! nOB = nOccB - nFro
! nVA = nOrb  - nOccA
! nVB = nOrb  - nOccB
!
! Input/reference information.
!
! These flags must be populated and checked by the driver.
! Their default values do not certify a valid calculation.
! iPL, ReferenceMethod, DoCholesky
!
! Minimum allowed absolute orbital-energy denominator, in hartree.
!
! This is an error-detection threshold, not a denominator shift.
! The driver may pass it directly to UMP2_Energy.
! DenTol
!
! Full canonical MO coefficients.
!
! Allocate:
!   CAlpha(nBas,nOrb)
!   CBeta (nBas,nOrb)
!
! First index: AO basis function.
! Second index: canonical MO.
!
! Occupied orbitals precede virtual orbitals in each spin set.
! The reference reader must preserve the correspondence between
! coefficient columns and orbital energies.
!
! Full canonical orbital energies, including frozen occupied orbitals.
!
! Allocate:
!   EOrbA(nOrb)
!   EOrbB(nOrb)
!
! Correlated occupied and virtual orbital energies.
!
! Allocate:
!   EOccA(nOA), EVirA(nVA)
!   EOccB(nOB), EVirB(nVB)
!
! Space construction:
!   EOccA = EOrbA(nFro+1:nOccA)
!   EOccB = EOrbB(nFro+1:nOccB)
!   EVirA = EOrbA(nOccA+1:nOrb)
!   EVirB = EOrbB(nOccB+1:nOrb)
!
! Zero-sized occupied or virtual spaces are permitted.
!
! Energies in hartree.
!
! EAA, EBB, EAB are signed correlation contributions:
!   ECorr = EAA + EBB + EAB
!   ETotal = ESCF + ECorr
!
! EnergyReady must remain false unless evaluation succeeds.
! Zero-initialized energies must not be treated as valid results.

integer(kind=iwp) :: iPL = 0, nBas = 0, nFro = 0, nOA = 0, nOB = 0, nOccA = 0, nOccB = 0, nOrb = 0, nSym = 0, nVA = 0, nVB = 0, &
                     SymFrozen(8) = 0, SymOcc(8,2) = 0
real(kind=wp) :: DenTol = 1.0e-12_wp, EAA = Zero, EAB = Zero, EBB = Zero, ECorr = Zero, ESCF = Zero, ETotal = Zero
logical(kind=iwp) :: DoCholesky = .false., EnergyReady = .false., ExplicitFrozen = .false.
character(len=8) :: ReferenceMethod = ''
real(kind=wp), allocatable :: CAlpha(:,:), CBeta(:,:), EOccA(:), EOccB(:), EOrbA(:), EOrbB(:), EVirA(:), EVirB(:)

public :: CAlpha, CBeta, DenTol, DoCholesky, EAA, EAB, EBB, ECorr, EnergyReady, EOccA, EOccB, EOrbA, EOrbB, ESCF, ETotal, EVirA, &
          EVirB, ExplicitFrozen, iPL, nBas, nFro, nOA, nOB, nOccA, nOccB, nOrb, nSym, nVA, nVB, OpenShell_Print_Banner, &
          OpenShell_Publish_Energy, OpenShell_Read_OneHam, OpenShell_SyncError, ReferenceMethod, SymFrozen, SymOcc, UMP2_Clean

contains

subroutine OpenShell_SyncError(ierr,Message,Tag,Reported)

  integer(kind=iwp), intent(inout) :: ierr
  character(len=*), intent(inout) :: Message
  character(len=*), intent(in), optional :: Tag
  logical(kind=iwp), intent(inout), optional :: Reported
  integer(kind=iwp) :: MPIFlag
  logical(kind=iwp) :: AlreadyReported

  AlreadyReported = .false.
  if (present(Reported)) AlreadyReported = Reported
  MPIFlag = 0
  if (ierr /= 0) MPIFlag = 1
  if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
  if (MPIFlag /= 0) then
    if ((ierr /= 0) .and. (.not. AlreadyReported)) then
      if (present(Tag)) then
        write(u6,'(A,I6,2A)') ' '//trim(Tag)//' error on rank ',MyRank,': ',trim(Message)
      else
        write(u6,'(A,I6,2A)') ' MBPT2 rank ',MyRank,': ',trim(Message)
      end if
    end if
    if (ierr == 0) then
      ierr = 1
      if (present(Tag)) then
        Message = trim(Tag)//' failed on another MPI rank: inspect rank diagnostics.'
      else
        Message = 'MBPT2 failed on at least one rank: see preceding diagnostics.'
      end if
    end if
    if (present(Reported)) Reported = .true.
  end if

end subroutine OpenShell_SyncError

subroutine OpenShell_Read_OneHam(nSym_,nBas_,H,ierr,Message)

  use Index_Functions, only: nTri_Elem
  use OneDat, only: AuxOne, sNoNuc, sNoOri

  integer(kind=iwp), intent(in) :: nSym_, nBas_(nSym_)
  real(kind=wp), intent(out) :: H(:,:)
  integer(kind=iwp), intent(out) :: ierr
  character(len=*), intent(inout) :: Message
  integer(kind=iwp) :: comp, i, iOff, j, k, n, np, opt, rc, rc2, s, sy
  logical(kind=iwp) :: opnd
  character(len=8) :: label
  real(kind=wp), allocatable :: buffer(:)

  np = sum(nTri_Elem(nBas_(1:nSym_)))
  call mma_allocate(buffer,np+4,Label='OpenShell ONEINT buffer')
  H(:,:) = Zero
  rc = 0
  opnd = .false.
  if ((nProcs <= 1) .or. (.not. Is_Real_Par()) .or. (MyRank == 0)) then
    if (.not. AuxOne%Opn) then
      call OpnOne(rc,0,'ONEINT',41)
      opnd = (rc == 0)
    end if
    if (rc == 0) then
      opt = ibset(ibset(0,sNoOri),sNoNuc)
      comp = 1
      sy = 1
      label = 'OneHam'
      call RdOne(rc,opt,label,comp,buffer,sy)
      if (rc == 0) then
        iOff = 0
        k = 0
        do s=1,nSym_
          n = nBas_(s)
          do i=1,n
            do j=1,i
              k = k+1
              H(iOff+i,iOff+j) = buffer(k)
              H(iOff+j,iOff+i) = buffer(k)
            end do
          end do
          iOff = iOff+n
        end do
      end if
    end if
    if (opnd) then
      call ClsOne(rc2,0)
      if ((rc == 0) .and. (rc2 /= 0)) rc = rc2
    end if
  end if
  call mma_deallocate(buffer)
  ierr = rc
  if (ierr /= 0) Message = 'ONEINT read failed.'
  call OpenShell_SyncError(ierr,Message)
  if (ierr /= 0) return
  if ((nProcs > 1) .and. Is_Real_Par()) call GADGOp(H,size(H,kind=iwp),'+')

end subroutine OpenShell_Read_OneHam

subroutine OpenShell_Print_Banner(Restricted,IntegralTreatment)

  logical(kind=iwp), intent(in) :: Restricted
  character(len=*), intent(in) :: IntegralTreatment

  write(u6,'(/,6X,A)') repeat('*',104)
  write(u6,'(6X,A)') '*                                               Results                                                *'
  write(u6,'(6X,A/)') repeat('*',104)
  if (Restricted) then
    write(u6,'(6X,A,T48,A)') 'Method','= Semicanonical ROHF-MBPT(2)'
  else
    write(u6,'(6X,A,T48,A)') 'Method','= Canonical UMP2'
  end if
  write(u6,'(6X,A,T48,A)') 'Integral treatment','= '//trim(IntegralTreatment)

end subroutine OpenShell_Print_Banner

subroutine OpenShell_Publish_Energy(Restricted,PrintSummary,ERef_,ECorr_,ETotal_)

  logical(kind=iwp), intent(in) :: Restricted, PrintSummary
  real(kind=wp), intent(in) :: ERef_, ECorr_, ETotal_

  if (PrintSummary) then
    if (Restricted) then
      write(u6,'(//6X,A,T48,A,F20.10,A)') 'ROHF reference energy','=',ERef_,' a.u.'
      write(u6,'(6X,A,T48,A,F20.10,A)') 'Second-order correlation energy','=',ECorr_,' a.u.'
      write(u6,'(6X,A,T48,A,F20.10,A)') 'Total ROMP2 energy','=',ETotal_,' a.u.'
    else
      write(u6,'(//6X,A,T48,A,F20.10,A)') 'UHF reference energy','=',ERef_,' a.u.'
      write(u6,'(6X,A,T48,A,F20.10,A)') 'Second-order correlation energy','=',ECorr_,' a.u.'
      write(u6,'(6X,A,T48,A,F20.10,A)') 'Total UMP2 energy','=',ETotal_,' a.u.'
    end if
    write(u6,*)
    call PrintResult(u6,'(6X,A,T50,F19.10)','Total MBPT2 energy',0,'',[ETotal_],1)
    write(u6,*)
  end if
  call Store_Energies(1,[ETotal_],1)
  call Put_iScalar('mp2prpt',0)
  if (Restricted) then
    call Put_cArray('Relax Method','ROMP2   ',8)
  else
    call Put_cArray('Relax Method','UMP2    ',8)
  end if

end subroutine OpenShell_Publish_Energy

subroutine UMP2_Clean()

  ! All module arrays must be allocated through mma_allocate.
  ! The safe option permits cleanup before all arrays exist.

  call mma_deallocate(CAlpha,safe='*')
  call mma_deallocate(CBeta,safe='*')

  call mma_deallocate(EOrbA,safe='*')
  call mma_deallocate(EOrbB,safe='*')

  call mma_deallocate(EOccA,safe='*')
  call mma_deallocate(EOccB,safe='*')
  call mma_deallocate(EVirA,safe='*')
  call mma_deallocate(EVirB,safe='*')

  ! Reset state so a subsequent invocation cannot reuse old values.

  nSym = 0
  nBas = 0
  nOrb = 0

  nOccA = 0
  nOccB = 0
  nFro = 0
  SymFrozen(:) = 0
  SymOcc(:,:) = 0

  nOA = 0
  nOB = 0
  nVA = 0
  nVB = 0

  iPL = 0
  ReferenceMethod = ''
  DoCholesky = .false.
  ExplicitFrozen = .false.

  DenTol = 1.0e-12_wp

  ESCF = Zero
  EAA = Zero
  EBB = Zero
  EAB = Zero
  ECorr = Zero
  ETotal = Zero

  EnergyReady = .false.

end subroutine UMP2_Clean

end module UMP2_Global
