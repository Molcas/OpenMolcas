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
! The coupling passes are in module Sigma_Passes.

use Sigma_Passes, only: Sgm_Fock_Free, Sgm_Fock_Setup, Sgm_Init, Sgm_Lower, Sgm_Upper
use caspt2_module, only: CPUSGM, MaxIt, nCases, TIOSGM
use Vec_Backup, only: BackupVecs
use Constants, only: Zero
use Definitions, only: wp, iwp
#ifdef _DEBUGPRINT_
use Sigma_data, only: NFDXP, NFMV, NFR1, NFSCA
use Definitions, only: u6
#endif

implicit none
real(kind=wp), intent(in) :: ALPHA, BETA
integer(kind=iwp), intent(in) :: IVEC, JVEC
real(kind=wp) :: CPU, CPU0, CPU1, TIO, TIO0, TIO1
real(kind=wp), allocatable :: VecKeep(:)

#ifdef _DEBUGPRINT_
write(u6,*) ' Entering SIGMA.'
write(u6,*) ' Compute |JVEC> := Beta*|JVEC> + Alpha*(H0-E0)|IVEC>'
write(u6,'(1x,a,2f15.6)') 'Alpha,Beta:',Alpha,Beta
write(u6,'(1x,a,2i5)') 'IVEC,JVEC:',IVEC,JVEC
#endif

! Flop counters
call Sgm_Init()
! First compute diagonal block contributions:
call PSGMDIA(ALPHA,BETA,IVEC,JVEC)
if (ALPHA == Zero) return
if (MAXIT == 0) return
! From now on, scaling with BETA is already done.

! Keep the rows of the vector that the transformation below does not recover (see BackupVecs)
call BackupVecs(1,IVEC,VecKeep)

! Transform to standard representation:
call PTRTOC(0,IVEC,IVEC)
call PTRTOC(1,JVEC,JVEC)

! Set up non-diagonal blocks of Fock matrix:
call Sgm_Fock_Setup()

call TIMING(CPU0,CPU,TIO0,TIO)
! Pass 1 (IMLTOP=0): lower case index gets contributions from higher cases.
call Sgm_Lower(ALPHA,IVEC,JVEC,1,NCASES)
! Pass 2 (IMLTOP=1): higher case index gets contributions from lower cases.
call Sgm_Upper(ALPHA,IVEC,JVEC,1,NCASES,JVEC)
call TIMING(CPU1,CPU,TIO1,TIO)
CPUSGM = CPUSGM+(CPU1-CPU0)
TIOSGM = TIOSGM+(TIO1-TIO0)

#ifdef _DEBUGPRINT_
write(u6,*) ' End of SIGMA. Flop counts:'
write(u6,'(a,i12)') ' In MLTSCA:',NFSCA
write(u6,'(a,i12)') ' In MLTDXP:',NFDXP
write(u6,'(a,i12)') ' In MLTMV :',NFMV
write(u6,'(a,i12)') ' In MLTR1 :',NFR1
write(u6,*)
#endif

call Sgm_Fock_Free()

! Transform contrav C  to eigenbasis of H0(diag):
call PTRTOSR(1,IVEC,IVEC)
call BackupVecs(2,IVEC,VecKeep)
! Transform covar. sigma to eigenbasis of H0(diag):
call PTRTOSR(0,JVEC,JVEC)

end subroutine SIGMA_CASPT2
