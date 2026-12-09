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

subroutine UMP2_Driver(ireturn)

use Para_Info, only: MyRank
use UMP2_Global, only: DoCholesky, EAA, EAB, EBB, ECorr, EnergyReady, ESCF, ETotal, iPL, nFro, nOA, nOB, nOccA, nOccB, nVA, nVB, &
                       OpenShell_Print_Banner, OpenShell_Publish_Energy, SymOcc, UMP2_Clean
use ROMP2_Cholesky, only: ROMP2_Cho_Close, ROMP2_Cho_Energy, ROMP2_Cho_Open
use Definitions, only: iwp, u6

implicit none
integer(kind=iwp), intent(out) :: ireturn
integer(kind=iwp) :: FinalRC, ierr, iTol
logical(kind=iwp) :: IsDF, PrintSummary
character(len=256) :: Message
integer(kind=iwp), external :: Cho_X_GetTol
#include "warnings.h"

ireturn = _RC_GENERAL_ERROR_
Message = ''

call UMP2_Clean()

! Energy evaluations are also allowed at displaced geometries.
! NUMERICAL_GRADIENT disables real parallelism inside each displacement;
! the existing Is_Real_Par guards select the local serial energy path.
! Analytic UMP2 densities and gradients are not computed here.

call UMP2_Read_Reference(ierr,Message)
if (ierr /= 0) then
  call Fail(_RC_INPUT_ERROR_,Message)
  return
end if

SymOcc(1,:) = [nOccA,nOccB]
call RdInp(.true.,ierr,Message)
if (ierr /= 0) then
  call Fail(_RC_INPUT_ERROR_,Message)
  return
end if

call UMP2_Setup_Spaces(ierr,Message)
if (ierr /= 0) then
  call Fail(_RC_INPUT_ERROR_,Message)
  return
end if

call DecideOnCholesky(DoCholesky)
call DecideOnDF(IsDF)
if (IsDF) then
  call Fail(_RC_NOT_AVAILABLE_,'UMP2 RI integrals are unsupported; use Cholesky or conventional stored AO integrals.')
  return
end if

if (.not. DoCholesky) then
  call UMP2_Conventional_Energy('UMP2',ierr,Message)
  if (ierr /= 0) then
    call Fail(ierr,Message)
    return
  end if
else
  call ROMP2_Cho_Open(ierr,Message)
  if (ierr /= 0) then
    call Fail(_RC_CHO_INI_,Message)
    return
  end if
  call ROMP2_Cho_Energy(ierr,Message)
  if (ierr /= 0) then
    call Fail(_RC_GENERAL_ERROR_,Message)
    return
  end if
end if

ECorr = EAA+EBB+EAB
ETotal = ESCF+ECorr

call Chk4NAN(4,[ETotal,EAA,EBB,EAB],ierr)
if (ierr /= 0) then
  call Fail(_RC_GENERAL_ERROR_,'NaN encountered in UMP2 energy.')
  return
end if

! Close files and release vector storage before publishing a result.
call ROMP2_Cho_Close(FinalRC)
if (FinalRC /= 0) then
  call Fail(_RC_CHO_RUN_,'Cholesky finalization failed.')
  return
end if

EnergyReady = .true.
PrintSummary = (MyRank == 0) .and. (iPL >= 2)
if (PrintSummary) then
  if (DoCholesky) then
    call OpenShell_Print_Banner(.false.,'Cholesky')
  else
    call OpenShell_Print_Banner(.false.,'Conventional stored AO integrals')
  end if
  write(u6,'(6X,A,T48,A,I8)') 'Frozen occupied orbitals per spin','=',nFro
  if (iPL >= 3) then
    write(u6,'(6X,A,T48,A,2I8)') 'Occupied orbitals (alpha,beta)','=',nOccA,nOccB
    write(u6,'(6X,A,T48,A,2I8)') 'Correlated occupied orbitals (alpha,beta)','=',nOA,nOB
    write(u6,'(6X,A,T48,A,2I8)') 'Virtual orbitals (alpha,beta)','=',nVA,nVB
  end if
end if

call OpenShell_Publish_Energy(.false.,PrintSummary,ESCF,ECorr,ETotal)

iTol = 8
if (DoCholesky) iTol = Cho_X_GetTol(8)

call Add_Info('E_MP2',[ETotal],1,iTol)
call Add_Info('E_UMP2_AA',[EAA],1,iTol)
call Add_Info('E_UMP2_BB',[EBB],1,iTol)
call Add_Info('E_UMP2_AB',[EAB],1,iTol)

if (MyRank == 0) call xFlush(u6)

call UMP2_Clean()
ireturn = _RC_ALL_IS_WELL_

contains

subroutine Fail(Code,Text)

  integer(kind=iwp), intent(in) :: Code
  character(len=*), intent(in) :: Text
  integer(kind=iwp) :: CleanupRC

  if (MyRank == 0) write(u6,'(/,A)') ' UMP2 error: '//trim(Text)

  call ROMP2_Cho_Close(CleanupRC)

  if ((CleanupRC /= 0) .and. (MyRank == 0)) write(u6,'(A,I8)') ' Cholesky cleanup return code: ',CleanupRC

  call UMP2_Clean()
  ireturn = Code

end subroutine Fail

end subroutine UMP2_Driver
