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

subroutine SIGMADET_CVB(C,HC,IREFSM_CASVB,NCI)
! Sigma vector HC = H C in the determinant basis for CASVB, with RASSCF's
! active integrals (FMO, TUVX) and the CI library of state 1.
!
! C(NCI)       in:  CI vector in determinants, symmetry IREFSM_CASVB
! HC(NCI)      out: H C
! IREFSM_CASVB in:  symmetry of C and HC
! NCI          in:  number of determinants
!
! The sigma is computed by every process on its own, without work
! sharing. CASVB is replicated code: each process runs its own
! optimisation on its own vectors. The library's sigma is work-shared
! (each process adds a part, then the parts are summed), so it would sum
! parts computed from different vectors once the processes differ in the
! last bits (rank-local rounding: MKL without CNR, threaded BLAS). CASVB
! amplifies that difference until its Davidson solver fails (additional
! test 200 on 2 processes without MKL_CBWR). The results CASVB hands back
! to RASSCF are made identical in putci_cvb and setretvals_cvb.

use CI_Lib, only: CI_Lib_Sigma_Det
use wadr, only: FMO, TUVX
use Para_Info, only: Is_Real_Par, Set_Do_Parallel
use Definitions, only: wp, iwp

#include "intent.fh"

implicit none
integer(kind=iwp), intent(in) :: IREFSM_CASVB, NCI
real(kind=wp), intent(_IN_) :: C(NCI)
real(kind=wp), intent(out) :: HC(NCI)
logical(kind=iwp) :: Par
integer(kind=iwp), parameter :: iState = 1

Par = Is_Real_Par()
if (Par) call Set_Do_Parallel(.false.)
call CI_Lib_Sigma_Det(iState,IREFSM_CASVB,size(FMO,kind=iwp),FMO,size(TUVX,kind=iwp),TUVX,nCI,C,HC)
if (Par) call Set_Do_Parallel(.true.)

end subroutine SIGMADET_CVB
