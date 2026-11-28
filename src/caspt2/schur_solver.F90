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

module Schur_Solver
! Exact elimination of the BJAI excitations (case H = cases 12,13) from the CASPT2 equations by a Schur
! complement (UDL partitioning, P.-A. Malmqvist), keyword SCHUr. Used for the amplitude equation (PCG) and for
! the lambda equation of the analytic gradients (PCG_RES); the PCG iterations are in CASPT2_PCG.
!
! With R = cases 1-11, H = cases 12,13 and B = -RHS: in the SR basis the HH block of (H0-E0) is diagonal,
! D_H (orbital-energy denominators, including real, imaginary and sigma-p shifts), and
!
!   S X_R = B_R - H_RH D_H^-1 B_H,     S = H_RR - H_RH D_H^-1 H_HR
!   X_H   = D_H^-1 (B_H - H_HR X_R)
!
! S is symmetric positive definite if H0-E0 is, so the reduced system is solved by the same PCG with the
! preconditioner D_R^-1. After the back substitution the H part of the residual vanishes, so the residual norm
! of the reduced system is that of the full system and the convergence threshold keeps its meaning.
! S is never formed: S*p costs one sigma operation (Schur_Sigma).
!
! Vectors (EQSOLV names; no vectors beyond those of the standard PCG):
!   iVecX   solution; R part from the iterations, H part from the back substitution
!   iVecR   residual; its H part holds Y_H = D_H^-1 B_H during the iterations and is zero at the end
!   iVecC   search direction (R part only)
!   iVecC2  S*p and preconditioned residual (R part); its H part is the scratch for H_HR*p when the in-core
!           scratch (Sigma_Passes, Sgm_HCore_*) does not fit in memory
! Between Schur_Setup and Schur_Finish the vector utilities PSCAVEC, PLCVEC, POVLVEC, PRESDIA and PSGMDIA
! are restricted to cases 1-11 (EQSOLV iVecCaseLo, iVecCaseHi), so the iterations never touch case H.

use EQSOLV, only: iCaseH1, iCaseH2, iCaseRL, iRHS, iVecCaseHi, iVecCaseLo, iVecR, iVecX
use INPUTDATA, only: Input
use caspt2_global, only: iPrGlb
use caspt2_module, only: CPUSGM, MxCase, nCases, nInDep, nISup, nSym, TIOSGM
use Sigma_Passes, only: HInCore, iVecHCore, Sgm_Fock_Free, Sgm_Fock_Setup, Sgm_HCore_Alloc, Sgm_HCore_Free, Sgm_HCore_Resdia, &
                        Sgm_HCore_Zero, Sgm_Init, Sgm_Lower, Sgm_Upper
use Vec_Backup, only: BackupVecs
use IO_Stamp_Mod, only: IO_Stamp
use PrintLevel, only: DEBUG, USUAL
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
private

! Size of one real number in GB, and the factor for a percentage
real(kind=wp), parameter :: GB_per_Real = 8.0e-9_wp, Percent = 100.0_wp

public :: Schur_Finish, Schur_Setup, Schur_Sigma

contains

subroutine Schur_Setup(IVECT)
  ! Set up the reduced system: iVecR := B in all cases, then Y_H = D_H^-1 B_H in its H part and the reduced
  ! right-hand side B'_R = B_R - H_RH Y_H in its R part; start vector iVecX_R := D_R^-1 B'_R. Allocates the
  ! in-core H scratch if it fits, and leaves the vector utilities restricted to cases 1-11.
  ! IVECT  in  scratch vector of the solver (its H part is the H_HR*p scratch if that is not in core)

  integer(kind=iwp), intent(in) :: IVECT
  real(kind=wp) :: OVLAPS(0:8,0:MxCase)

  call Schur_Print_Sizes()
  call SetRange(1,MxCase)
  call PLCVEC(-One,Zero,iRHS,iVecR)
  call SetRange(iCaseH1,iCaseH2)
  call PRESDIA(iVecR,iVecR,OVLAPS)
  call Schur_RHS(iVecR)
  call IO_Stamp('Schur setup')

  call Sgm_HCore_Alloc(Input%SchurDisk)
  if (iPrGlb >= USUAL) then
    if (HInCore) then
      write(u6,'(1x,a,f10.3,a)') '  Scratch for H_HR*p kept in memory:     ', &
        real(Case_Size(iCaseH1,iCaseH2),kind=wp)*GB_per_Real,' GB'
    else
      write(u6,'(1x,a,i0,a)') '  Scratch for H_HR*p in the H part of vector ',IVECT,' (on disk)'
    end if
  end if

  call SetRange(1,iCaseRL)
  call PRESDIA(iVecR,iVecX,OVLAPS)

end subroutine Schur_Setup

subroutine Schur_Finish(IVECT)
  ! End of the Schur solver: free the in-core scratch; back substitution X_H = Y_H - D_H^-1 H_HR X_R; set the
  ! H part of the residual to its exact value, zero; restore the vector utilities to all cases. At print
  ! level DEBUG, also compute the residual norm of the full, unreduced system as a check.
  ! IVECT  in  scratch vector of the solver

  integer(kind=iwp), intent(in) :: IVECT
  real(kind=wp) :: OVLAPS(0:8,0:MxCase)

  call Sgm_HCore_Free()
  call IO_Stamp('Schur iterations')

  call Schur_BackSub(iVecX,IVECT)
  call SetRange(iCaseH1,iCaseH2)
  call PLCVEC(One,Zero,iVecR,iVecX)
  call PLCVEC(-One,One,IVECT,iVecX)
  call PLCVEC(Zero,Zero,iVecR,iVecR)
  call SetRange(1,MxCase)
  call IO_Stamp('Schur back substitution')

  if (iPrGlb >= DEBUG) then
    call PLCVEC(-One,Zero,iRHS,iVecR)
    call SIGMA_CASPT2(-One,One,iVecX,iVecR)
    call POVLVEC(iVecR,iVecR,OVLAPS)
    write(u6,'(1x,a,es12.4)') 'Schur solver: residual norm of the full system',sqrt(OVLAPS(0,0))
  end if

end subroutine Schur_Finish

subroutine Schur_Sigma(IVEC,JVEC)
  ! JVEC_R := S IVEC_R, S = H_RR - H_RH D_H^-1 H_HR, in one sweep over the couplings, i.e. at the cost of one
  ! SIGMA_CASPT2: the diagonal; the upper pass (R -> R into JVEC, R -> H into the H scratch, whose old content
  ! is not read); one lower pass with the R sources from IVEC and the H sources from the scratch, multiplied
  ! in memory by -D_H^-1. The scratch is in core if allocated, else the H part of JVEC: case H is then
  ! written once and read once. The H parts of IVEC and JVEC are otherwise not referenced.
  ! IVEC  in  vector p (SR basis)
  ! JVEC  in  vector receiving S*p (SR basis); IVEC and JVEC must differ

  integer(kind=iwp), intent(in) :: IVEC, JVEC
  real(kind=wp) :: CPU, CPU0, CPU1, TIO, TIO0, TIO1
  real(kind=wp), allocatable :: VecKeep(:)

  call Sgm_Init()
  call SetRange(1,iCaseRL)
  call PSGMDIA(One,Zero,IVEC,JVEC)
  call BackupVecs(1,IVEC,VecKeep)
  call PTRTOC(0,IVEC,IVEC)
  call PTRTOC(1,JVEC,JVEC)
  call Sgm_Fock_Setup()
  call TIMING(CPU0,CPU,TIO0,TIO)
  if (HInCore) then
    call Sgm_HCore_Zero()
    call Sgm_Upper(One,IVEC,JVEC,1,MxCase,iVecHCore)
    call Sgm_HCore_Resdia(-One)
    call Sgm_Lower(One,IVEC,JVEC,1,MxCase,iVecHCore)
  else
    ! Upper pass: R -> R into JVEC, and JVEC_H := H_HR IVEC_R
    call Sgm_Upper(One,IVEC,JVEC,1,MxCase,JVEC,ZEROH=.true.)
    ! Lower pass: JVEC_R += H_RR IVEC_R - H_RH D_H^-1 JVEC_H (case H is identical in all representations)
    call Sgm_Lower(One,IVEC,JVEC,1,MxCase,JVEC,-One,RESH=.true.)
  end if
  call TIMING(CPU1,CPU,TIO1,TIO)
  call Sgm_Fock_Free()
  call PTRTOSR(1,IVEC,IVEC)
  call BackupVecs(2,IVEC,VecKeep)
  call PTRTOSR(0,JVEC,JVEC)
  CPUSGM = CPUSGM+(CPU1-CPU0)
  TIOSGM = TIOSGM+(TIO1-TIO0)

end subroutine Schur_Sigma

subroutine Schur_BackSub(IVEC,JVEC)
  ! JVEC_H := D_H^-1 H_HR IVEC_R (first part of the back substitution). The R part of JVEC is not referenced.
  ! IVEC  in  vector X_R (SR basis)
  ! JVEC  in  vector receiving the result in its H part

  integer(kind=iwp), intent(in) :: IVEC, JVEC
  real(kind=wp) :: CPU, CPU0, CPU1, OVLAPS(0:8,0:MxCase), TIO, TIO0, TIO1
  real(kind=wp), allocatable :: VecKeep(:)

  call Sgm_Init()
  call SetRange(1,iCaseRL)
  call BackupVecs(1,IVEC,VecKeep)
  call PTRTOC(0,IVEC,IVEC)
  call SetRange(iCaseH1,iCaseH2)
  call PLCVEC(Zero,Zero,JVEC,JVEC)
  call Sgm_Fock_Setup()
  call TIMING(CPU0,CPU,TIO0,TIO)
  call Sgm_Upper(One,IVEC,JVEC,iCaseH1,iCaseH2,JVEC)
  call PRESDIA(JVEC,JVEC,OVLAPS)
  call TIMING(CPU1,CPU,TIO1,TIO)
  call Sgm_Fock_Free()
  call SetRange(1,iCaseRL)
  call PTRTOSR(1,IVEC,IVEC)
  call BackupVecs(2,IVEC,VecKeep)
  CPUSGM = CPUSGM+(CPU1-CPU0)
  TIOSGM = TIOSGM+(TIO1-TIO0)

end subroutine Schur_BackSub

subroutine Schur_RHS(IVEC)
  ! IVEC_R := IVEC_R - H_RH IVEC_H (reduced right-hand side). The H part of IVEC is not changed.
  ! IVEC  in  vector (SR basis)

  integer(kind=iwp), intent(in) :: IVEC
  real(kind=wp) :: CPU, CPU0, CPU1, TIO, TIO0, TIO1

  call Sgm_Init()
  call SetRange(1,iCaseRL)
  call PTRTOC(1,IVEC,IVEC)
  call Sgm_Fock_Setup()
  call TIMING(CPU0,CPU,TIO0,TIO)
  call Sgm_Lower(-One,IVEC,IVEC,iCaseH1,iCaseH2)
  call TIMING(CPU1,CPU,TIO1,TIO)
  call Sgm_Fock_Free()
  call PTRTOSR(0,IVEC,IVEC)
  CPUSGM = CPUSGM+(CPU1-CPU0)
  TIOSGM = TIOSGM+(TIO1-TIO0)

end subroutine Schur_RHS

subroutine Schur_Print_Sizes()
  ! Print the number of amplitudes, the size of case H and the largest remaining case.

  integer(kind=iwp) :: iCase, iCaseBig, nBig

  if (iPrGlb < USUAL) return
  nBig = 0
  iCaseBig = 1
  do iCase=1,iCaseRL
    if (Case_Size(iCase,iCase) > nBig) then
      nBig = Case_Size(iCase,iCase)
      iCaseBig = iCase
    end if
  end do
  write(u6,*)
  write(u6,'(1x,a)') 'Schur-complement solver: case H (BJAI) eliminated exactly, PCG on cases 1-11'
  write(u6,'(1x,a,i14)') '  Total number of amplitudes (SR basis):  ',Case_Size(1,nCases)
  write(u6,'(1x,a,i14,a,f6.2,a)') '  Case H (12,13), never iterated:         ',Case_Size(iCaseH1,iCaseH2),'  (', &
    Percent*real(Case_Size(iCaseH1,iCaseH2),kind=wp)/real(max(1,Case_Size(1,nCases)),kind=wp), &
    ' %)'
  write(u6,'(1x,a,i14,a,i3,a)') '  Largest remaining case:                 ',nBig,'  (case',iCaseBig,')'

end subroutine Schur_Print_Sizes

function Case_Size(iCaseLo,iCaseHi)
  ! Number of amplitudes (SR basis, all symmetries) in cases iCaseLo..iCaseHi.

  integer(kind=iwp) :: Case_Size
  integer(kind=iwp), intent(in) :: iCaseLo, iCaseHi
  integer(kind=iwp) :: iCase

  Case_Size = 0
  do iCase=iCaseLo,iCaseHi
    Case_Size = Case_Size+sum(nInDep(1:nSym,iCase)*nISup(1:nSym,iCase))
  end do

end function Case_Size

subroutine SetRange(iLo,iHi)
  ! Restrict the vector utilities to cases iLo..iHi.

  integer(kind=iwp), intent(in) :: iLo, iHi

  iVecCaseLo = iLo
  iVecCaseHi = iHi

end subroutine SetRange

end module Schur_Solver
