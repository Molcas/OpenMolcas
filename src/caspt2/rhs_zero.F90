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
! Copyright (C) 2011, Steven Vancoillie                                *
!***********************************************************************
!***********************************************************************
! Written by Steven Vancoillie, May 2011
! A set of subroutines that can handle RHS arrays in either a serial or
! parallel environment, depending on the situation.
!***********************************************************************
! --> when running serially, the RHS arrays are stored on LUSOLV and are
! loaded into the WORK array when needed.
! --> when running in parallel, the RHS arrays are stored on disk as
! disk resident arrays (DRAs) with filename RHS_XX_XX_XX, where XX is a
! number referring to the case, symmetry, and RHS vector respectively,
! and are loaded onto a global array when needed.
!***********************************************************************

subroutine RHS_ZERO(IVEC)
! Set vector IVEC to zero, cases iVecCaseLo..iVecCaseHi (EQSOLV) only.

use EQSOLV, only: iVecCaseHi, iVecCaseLo
use caspt2_module, only: NASUP, NISUP, NSYM
use Constants, only: Zero
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: IVEC
integer(kind=iwp) :: ICASE, ISYM, lg_W, NAS, NIS, NW

!-SVC: zero out the entire RHS vector on IVEC
do ICASE=iVecCaseLo,min(13,iVecCaseHi)
  do ISYM=1,NSYM

    NAS = NASUP(ISYM,ICASE)
    NIS = NISUP(ISYM,ICASE)
    NW = NAS*NIS

    if (NW /= 0) then
      call RHS_ALLO(NAS,NIS,lg_W)
      call RHS_SCAL(NAS,NIS,lg_W,Zero)
      call RHS_SAVE(NAS,NIS,lg_W,iCASE,iSYM,iVEC)
      call RHS_FREE(lg_W)
    end if
  end do
end do

end subroutine RHS_ZERO
