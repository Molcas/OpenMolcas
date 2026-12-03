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
! Copyright (C) 1994,1999, Per Ake Malmqvist                           *
!***********************************************************************
!--------------------------------------------*
! 1994  PER-AAKE MALMQUIST                   *
! DEPARTMENT OF THEORETICAL CHEMISTRY        *
! UNIVERSITY OF LUND                         *
! SWEDEN                                     *
! 1999: GEMINAL R12 ENABLED                  *
!--------------------------------------------*

subroutine SIGMA_CASPT2(ALPHA,BETA,IVEC,JVEC)
! Compute |JVEC> := BETA* |JVEC> + ALPHA* (H0-E0)* |IVEC>
! where the vectors are represented in transformed basis and
! are  stored at positions IVEC and JVEC on the LUSOLV unit.
! The sigma operation is Sgm_Sigma in module Sigma_Passes.

use Sigma_Passes, only: Sgm_Sigma
use Definitions, only: wp, iwp
#ifdef _DEBUGPRINT_
use Sigma_data, only: NFDXP, NFMV, NFR1, NFSCA
use Definitions, only: u6
#endif

implicit none
real(kind=wp), intent(in) :: ALPHA, BETA
integer(kind=iwp), intent(in) :: IVEC, JVEC

#ifdef _DEBUGPRINT_
write(u6,*) ' Entering SIGMA.'
write(u6,*) ' Compute |JVEC> := Beta*|JVEC> + Alpha*(H0-E0)|IVEC>'
write(u6,'(1x,a,2f15.6)') 'Alpha,Beta:',Alpha,Beta
write(u6,'(1x,a,2i5)') 'IVEC,JVEC:',IVEC,JVEC
#endif

call Sgm_Sigma(ALPHA,BETA,IVEC,JVEC)

#ifdef _DEBUGPRINT_
write(u6,*) ' End of SIGMA. Flop counts:'
write(u6,'(a,i12)') ' In MLTSCA:',NFSCA
write(u6,'(a,i12)') ' In MLTDXP:',NFDXP
write(u6,'(a,i12)') ' In MLTMV :',NFMV
write(u6,'(a,i12)') ' In MLTR1 :',NFR1
write(u6,*)
#endif

end subroutine SIGMA_CASPT2
