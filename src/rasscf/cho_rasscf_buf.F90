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
! Copyright (C) 2026, Roland Lindh                                     *
!***********************************************************************
!  Cho_RASSCF_Buf
!
!> @brief
!>   Set up the Cholesky/RI vector buffer of RASSCF after the CI memory check.
!>
!> @details
!> The Cholesky information is initialized in proc_inp without a buffer.
!> This routine, called after InpPri (whose CI memory check sees the full
!> free memory), keeps the memory the CI step needs and gives the buffer
!> MEMFraction (ChFracMem) of the rest:
!>
!> Frac = ChFracMem x (free - R - F)/free,
!>
!> with free the largest allocatable block, R the CI vectors of the solver
!> (nine vectors of the CI library basis, as InpPri's check; Faroald also
!> its four determinant vectors) and F the fixed RASSCF arrays allocated
!> after InpPri. The buffer is zero if free <= R + F. A line is printed
!> when the CI reserve reduced the buffer (default print level), else at
!> the verbose level. With MEMFraction given in the input, the check
!> label CHOBUF holds [partial, reduced] (0/1 each): the buffer holds
!> some but not all vectors; the reserve R + F made it smaller.
!***********************************************************************

subroutine Cho_RASSCF_Buf()

use Cholesky, only: ChFracMem, l_ChVBuf_Sym, nnBstR, nSym, NumChT, nVec_in_Buf
use CI_Lib_Info, only: CI_Lib_Space
use CI_Lib_Defs, only: CI_Lib_Faroald, CI_Lib_Is
use Faroald, only: Faro_RAS_ndet
use RAS_Solver, only: Solver_Has_CI_Vectors
use fcidump, only: DumpOnly
use CI_Input, only: STSYM
use Orbital_Spaces, only: NTOT2
use output_ras, only: IPRLOC
use rasscf_global, only: MemF_Input
use PrintLevel, only: USUAL, VERBOSE
use stdalloc, only: mma_maxDBLE
use Constants, only: Zero
use Definitions, only: wp, iwp, u6, RtoB

implicit none
integer(kind=iwp) :: iChk(2), lBuf, lFix, lFree, lRes, nBuf, nVec
real(kind=wp) :: BufMB, FracEff
logical(kind=iwp) :: Reduced
! nCIVec: CI vectors kept by the CI step, 1.5 x 6 vectors of the CI
!   library basis (the estimate of InpPri's memory check)
! nFaroDet: Faroald's determinant vectors of a sigma vector, VR, WR
!   (CI_Faro_Sigma_Act) and vT, sT (Faro_RAS_sigma), on top of the CSF
!   vectors
! nFixAO: fixed RASSCF arrays allocated after InpPri, in units of NTOT2:
!   CMO, FI, FA, D1I, D1A, OCCN, DIAF, the super-CI arrays and the scratch
!   of the integral transformation (TraCtl); the active-space arrays
!   (DMAT, DSPN, PMAT, PA, TUVX) and ExplH (NSEL**2) are small next to
!   these
integer(kind=iwp), parameter :: nCIVec = 9, nFaroDet = 4, nFixAO = 20
real(kind=wp), parameter :: ToMB = real(RtoB,kind=wp)/1024.0_wp**2

if (ChFracMem <= Zero) return

lRes = 0
if (Solver_Has_CI_Vectors() .and. (.not. DumpOnly)) then
  lRes = nCIVec*CI_Lib_Space(1)%nDet(STSYM)
  if (CI_Lib_Is(CI_Lib_Faroald)) lRes = lRes+nFaroDet*Faro_RAS_ndet(STSYM)
end if
lFix = nFixAO*NTOT2

call mma_maxDBLE(lFree)
FracEff = Zero
if (lFree > lRes+lFix) FracEff = ChFracMem*real(lFree-lRes-lFix,kind=wp)/real(lFree,kind=wp)
call Cho_VecBuf_Init(FracEff,nnBstR(1,1))
call Cho_VecBuf_Ini2()

! vectors in the buffer and in total, summed over the processes (each
! buffers its own share of the vectors)
lBuf = sum(l_ChVBuf_Sym(1:nSym))
nBuf = 0
if (lBuf > 0) nBuf = sum(nVec_in_Buf(1:nSym))
nVec = NumChT
call GAIGOP_SCAL(nBuf,'+')
call GAIGOP_SCAL(nVec,'+')
! (R + F > 0, so FracEff < ChFracMem on all processes: Reduced is the
! same everywhere)
Reduced = (FracEff < ChFracMem) .and. (nBuf < nVec)

if ((Reduced .and. (IPRLOC(1) >= USUAL)) .or. (IPRLOC(1) >= VERBOSE)) then
  write(u6,*)
  BufMB = real(lBuf,kind=wp)*ToMB
  write(u6,'(6X,A,F10.1,A,I0,A,I0,A)') 'Cholesky vector buffer: ',BufMB,' MB per process (',nBuf,' of ',nVec,' vectors)'
  if (Reduced) then
    write(u6,'(6X,A,F10.1,A)') 'reduced to keep memory for the CI: free ',real(lFree,kind=wp)*ToMB,' MB,'
    write(u6,'(6X,A,F10.1,A,F10.1,A)') 'CI vectors ',real(lRes,kind=wp)*ToMB,' MB, fixed arrays ',real(lFix,kind=wp)*ToMB,' MB'
  end if
end if

if (MemF_Input) then
  iChk(1) = merge(1,0,(nBuf > 0) .and. (nBuf < nVec))
  iChk(2) = merge(1,0,Reduced)
  call Add_Info('CHOBUF',real(iChk,kind=wp),2,1)
end if

end subroutine Cho_RASSCF_Buf
