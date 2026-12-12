!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!***********************************************************************

subroutine PREPSD(WFTP,iState,LSYM,ICNFTAB,ISPNTAB,ISSTAB,IFSBTAB,NCONF,CI,NDET,DET,detocc,detcoeff,SPTRA)
! Purpose: Given a RASSCF wave function in Split-GUGA format
! and an orbital transformation matrix for the purpose of
! getting biorthonormal orbitals, prepare a wave function
! in the general SD format, using transformed orbitals.
! DET, detocc, detcoeff: NDET determinants; detocc and detcoeff are set
! only for the determinants of configurations with CSFs (SYGTOSD), the
! others keep the values of the caller.

use CI_Lib_States, only: CI_SYG2SGU
use RASSI_SD_Data, only: SD_Print
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp

implicit none
character(len=8), intent(in) :: WFTP
integer(kind=iwp), intent(in) :: iState, LSYM, ICNFTAB(*), ISPNTAB(*), ISSTAB(*), IFSBTAB(*), NCONF, NDET
real(kind=wp), intent(in) :: CI(NCONF), SPTRA(*)
real(kind=wp), intent(inout) :: DET(NDET)
character(len=*), intent(inout) :: detocc(NDET)
real(kind=wp), intent(inout) :: detcoeff(NDET)
integer(kind=iwp) :: IMODE
real(kind=wp), allocatable :: CTMP(:)

if (WFTP == 'GENERAL') then
  ! Transform SGUGA to SymmG:
  call mma_allocate(CTMP,NCONF,Label='CTMP')
  IMODE = 1
  call CI_SYG2SGU(IMODE,istate,LSYM,ICNFTAB,ISPNTAB,CI,CTMP,SD_Print)
  ! Transform SymmG to Slater Dets:
  call SYGTOSD(ICNFTAB,ISPNTAB,ISSTAB,IFSBTAB,CTMP,NDET,DET,detocc,detcoeff,SPTRA)
  call mma_deallocate(CTMP)
else
  DET(1) = CI(1)
end if

end subroutine PREPSD
