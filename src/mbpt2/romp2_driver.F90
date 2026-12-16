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

subroutine ROMP2_Driver(ireturn)

use UMP2_Global, only: CAlpha, CBeta, DoCholesky, EAA, EAB, EBB, ECorr, EnergyReady, EOrbA, EOrbB, ESCF, ETotal, iPL, nBas, nFro, &
                       nOA, nOB, nOccA, nOccB, nVA, nVB, OpenShell_Print_Banner, OpenShell_Publish_Energy, OpenShell_SyncError, &
                       SymOcc, UMP2_Clean
use Para_Info, only: Is_Real_Par, MyRank, nProcs
use ROMP2_Cholesky, only: ROMP2_Cho_Close, ROMP2_Cho_Energy, ROMP2_Cho_Open
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(out) :: ireturn
integer(kind=iwp) :: cleanupRC, ierr
real(kind=wp) :: E1A, E1B, Singles(2)
character(len=256) :: Message
real(kind=wp), allocatable :: FA(:,:), FB(:,:)
#include "warnings.h"

ireturn = _RC_INPUT_ERROR_
call UMP2_Clean()
call RunCalculation()
call ROMP2_Cho_Close(cleanupRC)
if ((cleanupRC /= 0) .and. ((nProcs <= 1) .or. (.not. Is_Real_Par()) .or. (MyRank == 0))) &
  write(u6,'(A,I8)') ' ROMP2 Cholesky cleanup return code: ',cleanupRC
if ((ireturn /= _RC_ALL_IS_WELL_) .and. ((nProcs <= 1) .or. (.not. Is_Real_Par()) .or. (MyRank == 0))) write(u6,'(A)') &
  ' ROMP2 error: '//trim(Message)
call mma_deallocate(FA,safe='*')
call mma_deallocate(FB,safe='*')
call UMP2_Clean()

contains

subroutine RunCalculation()
  integer(kind=iwp) :: i
  logical(kind=iwp) :: PrintSummary
  call ROMP2_Read(ierr,Message)
  call OpenShell_SyncError(ierr,Message)
  if (ierr /= 0) return
  SymOcc(1,:) = [nOccA,nOccB]
  call RdInp(.true.,ierr,Message)
  call OpenShell_SyncError(ierr,Message)
  if (ierr /= 0) return
  if (DoCholesky) then
    call ROMP2_Cho_Open(ierr,Message)
    call OpenShell_SyncError(ierr,Message)
    if (ierr /= 0) return
  end if
  call mma_allocate(FA,nBas,nBas,Label='ROMP2 Fock alpha')
  call mma_allocate(FB,nBas,nBas,Label='ROMP2 Fock beta')
  call ROMP2_Fock(FA,FB,ierr,Message)
  call OpenShell_SyncError(ierr,Message)
  if (ierr /= 0) return
  ! Root diagonalizes once: every rank must use the same orbital gauge.
  ierr = 0
  E1A = Zero
  E1B = Zero
  if ((nProcs <= 1) .or. (.not. Is_Real_Par()) .or. (MyRank == 0)) then
    call ROMP2_Semicanonical(CAlpha,FA,nBas,nOccA,nFro,EOrbA,E1A,ierr)
    if (ierr /= 0) then
      Message = 'ROMP2 alpha semicanonicalization or singles evaluation failed.'
    else
      call ROMP2_Semicanonical(CBeta,FB,nBas,nOccB,nFro,EOrbB,E1B,ierr)
      if (ierr /= 0) Message = 'ROMP2 beta semicanonicalization or singles evaluation failed.'
    end if
  end if
  call OpenShell_SyncError(ierr,Message)
  if (ierr /= 0) return
  if ((nProcs > 1) .and. Is_Real_Par()) then
    if (MyRank /= 0) then
      CAlpha(:,:) = Zero
      CBeta(:,:) = Zero
      EOrbA(:) = Zero
      EOrbB(:) = Zero
    end if
    call GADGOp(CAlpha(1,1),size(CAlpha,kind=iwp),'+')
    call GADGOp(CBeta(1,1),size(CBeta,kind=iwp),'+')
    call GADGOp(EOrbA(1),size(EOrbA,kind=iwp),'+')
    call GADGOp(EOrbB(1),size(EOrbB,kind=iwp),'+')
    Singles(:) = [E1A,E1B]
    call GADGOp(Singles(1),2,'+')
    E1A = Singles(1)
    E1B = Singles(2)
  end if
  call mma_deallocate(FA)
  call mma_deallocate(FB)
  call UMP2_Setup_Spaces(ierr,Message)
  call OpenShell_SyncError(ierr,Message)
  if (ierr /= 0) return
  if (DoCholesky) then
    call ROMP2_Cho_Energy(ierr,Message)
  else
    call UMP2_Conventional_Energy('ROMP2',ierr,Message)
  end if
  call OpenShell_SyncError(ierr,Message)
  if (ierr /= 0) return
  ECorr = E1A+E1B+EAA+EBB+EAB
  ETotal = ESCF+ECorr
  call Chk4NAN(5,[ETotal,E1A+E1B,EAA,EBB,EAB],ierr)
  if (ierr /= 0) Message = 'NaN encountered in ROMP2 energy.'
  call OpenShell_SyncError(ierr,Message)
  if (ierr /= 0) return
  ! Finalize before publishing any energy as successful.
  call ROMP2_Cho_Close(ierr)
  if (ierr /= 0) Message = 'ROMP2 Cholesky finalization failed.'
  call OpenShell_SyncError(ierr,Message)
  if (ierr /= 0) return
  PrintSummary = ((nProcs <= 1) .or. (.not. Is_Real_Par()) .or. (MyRank == 0)) .and. (iPL >= 2)
  if (PrintSummary) then
    if (DoCholesky) then
      call OpenShell_Print_Banner(.true.,'Cholesky')
    else
      call OpenShell_Print_Banner(.true.,'Conventional stored AO integrals')
    end if
    write(u6,'(6X,A,T48,A,I8)') 'Frozen occupied orbitals per spin','=',nFro
    if (iPL >= 3) then
      write(u6,'(6X,A,T48,A,2I8)') 'Occupied orbitals (alpha,beta)','=',nOccA,nOccB
      write(u6,'(6X,A,T48,A,2I8)') 'Correlated occupied orbitals (alpha,beta)','=',nOA,nOB
      write(u6,'(6X,A,T48,A,2I8)') 'Virtual orbitals (alpha,beta)','=',nVA,nVB
      if (nFro > 0) then
        write(u6,*)
        write(u6,'(6X,A)') 'Frozen-core convention: lowest occupied orbitals after spin semicanonicalization'
        write(u6,'(6X,A)') 'Index          alpha orbital energy / a.u.      beta orbital energy / a.u.'
        do i=1,nFro
          write(u6,'(6X,I5,2F31.12)') i,EOrbA(i),EOrbB(i)
        end do
      end if
    end if
  end if
  EnergyReady = .true.
  call OpenShell_Publish_Energy(.true.,PrintSummary,ESCF,ECorr,ETotal)
  call Add_Info('E_ROMP2',[ETotal],1,8)
  call Add_Info('E_ROMP2_SINGLES',[E1A+E1B],1,8)
  call Add_Info('E_ROMP2_AA',[EAA],1,8)
  call Add_Info('E_ROMP2_BB',[EBB],1,8)
  call Add_Info('E_ROMP2_AB',[EAB],1,8)
  ireturn = _RC_ALL_IS_WELL_
end subroutine RunCalculation

end subroutine ROMP2_Driver
