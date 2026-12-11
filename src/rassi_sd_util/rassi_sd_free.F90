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
subroutine RASSI_SD_Free()
! Free the determinant structures of the two RASSI wave functions
! (made by RASSI_SD_Tables).

use RASSI_SD_Data, only: CNFTAB1, CNFTAB2, FSBTAB1, FSBTAB2, REST1, REST2, SPNTAB1, SPNTAB2, TRANS1, TRANS2
use stdalloc, only: mma_deallocate

implicit none

call mma_deallocate(TRANS2)
call mma_deallocate(TRANS1)
call mma_deallocate(SPNTAB1)
call mma_deallocate(SPNTAB2)
call mma_deallocate(REST2)
call mma_deallocate(REST1)
call mma_deallocate(CNFTAB2)
call mma_deallocate(CNFTAB1)
call mma_deallocate(FSBTAB2)
call mma_deallocate(FSBTAB1)

end subroutine RASSI_SD_Free
