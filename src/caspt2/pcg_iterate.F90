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
! Copyright (C) 1996,1999, Per Ake Malmqvist                           *
!               2026, Roland Lindh                                     *
!***********************************************************************

subroutine PCG_Iterate(UseSchur,Lambda,ICONV)
! Preconditioned conjugate gradient solver for the CASPT2 equations (H0-E0) X = -RHS in the SR basis, with the
! diagonal preconditioner D^-1 (K. Andersson, P.-A. Malmqvist, B. O. Roos, J. Chem. Phys. 96 (1992) 1218;
! M. R. Hestenes, E. Stiefel, J. Res. Natl. Bur. Stand. 49 (1952) 409). One solver for the amplitude
! equation (PCG) and for the lambda equation of the analytic gradients (PCG_RES). With UseSchur, case H is
! eliminated exactly by a Schur complement (module Schur_Solver) and the iterations run over cases 1-11 only;
! otherwise the full system is iterated, as before. With the Schur solver and the keyword SGSPrec the same iterations run
! on the reduced system preconditioned by symmetric Gauss-Seidel in case order (module Schur_Solver, Schur_SGS_*): the
! operator S is replaced by A' = M_L^-1 S M_U^-1 and the preconditioner D^-1 by D (Eisenstat's trick), and the iterations
! stop only when the true residual is below ThrConv; the SGS preconditioner is not used if the diagonal is not positive.
!
! Solve (H0-E0) X = -RHS. On entry iRHS holds RHS (SR basis); on exit iVecX holds X, iVecR the residual and
! rNorm (caspt2_module) its norm. iVecC and iVecC2 are used as scratch (search direction p, (H0-E0)*p).
! With MaxIt = 0 only the diagonal approximation X = D^-1 (-RHS) is formed.
! UseSchur  in   eliminate case H by the Schur complement (only used with MaxIt > 0)
! Lambda    in   the lambda equation is solved (the printed title; with direct case H, where lambda_H is kept)
! ICONV     out  0 if converged (or MaxIt = 0), 16 if not converged in MaxIt iterations

use EQSOLV, only: iRHS, iVecC, iVecC2, iVecR, iVecX
use caspt2_global, only: iPrGlb
use caspt2_module, only: HZERO, MaxIt, MxCase, rNorm, ThrConv
use INPUTDATA, only: Input
use Schur_Solver, only: Schur_Diag, Schur_Finish, Schur_Setup, Schur_SGS_Apply, Schur_SGS_Begin, Schur_SGS_End, Schur_SGS_True, &
                        Schur_Sigma
use PrintLevel, only: TERSE, USUAL
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
logical(kind=iwp), intent(in) :: UseSchur, Lambda
integer(kind=iwp), intent(out) :: ICONV
integer(kind=iwp) :: ITER, IVECP, IVECT, IVECU
real(kind=wp) :: ALPHA, BETA, CPU, CPU0, CPU1, DSCALE, ECORR(0:8,0:MxCase), OVLAPS(0:8,0:MxCase), PR, PT, TIO, TIO0, TIO1, UR
logical(kind=iwp) :: Schur, SGS

ICONV = 0
ITER = 0
Schur = UseSchur .and. (MaxIt > 0)
! Local names for the vectors used as scratch (see EQCTL)
IVECP = iVecC
IVECT = iVecC2
IVECU = iVecC2

! Start: X = D^-1 R with R = -RHS (reduced system with Schur)
if (Schur) then
  call TIMING(CPU0,CPU,TIO0,TIO)
  call Schur_Setup(IVECT,Lambda)
else
  call PSCAVEC(-One,iRHS,iVecR)
  call PRESDIA(iVecR,iVecX,OVLAPS)
end if

if (MaxIt == 0) then
  ! Direct case H: its part of the diagonal approximation in memory
  call Schur_Diag(Lambda)
  if ((iPrGlb >= TERSE) .and. (HZERO /= 'DYALL')) then
    write(u6,*)
    write(u6,'(A)') repeat('-',115)
    write(u6,*) ' DIAGONAL CASPT2 APPROXIMATION:'
  end if
  return
end if

! SGS: R := b' = M_L^-1 R, X := D b' (Schur_SGS_Begin), then the same iterations with A' (Schur_SGS_Apply)
SGS = .false.
if (Schur .and. Input%SchurSGS) call Schur_SGS_Begin(SGS)

! R <- R - (H0-E0)*X
rNorm = Zero
if (SGS) then
  call Schur_SGS_Apply(iVecX,IVECT)
  call PLCVEC(-One,One,IVECT,iVecR)
else if (Schur) then
  call Schur_Sigma(iVecX,IVECT)
  call PLCVEC(-One,One,IVECT,iVecR)
else
  call SIGMA_CASPT2(-One,One,iVecX,iVecR)
end if
call POVLVEC(iVecR,iVecR,OVLAPS)
rNorm = sqrt(OVLAPS(0,0))
if (Schur .and. (iPrGlb >= USUAL)) then
  write(u6,*)
  if (SGS) then
    write(u6,'(2X,A)') 'IT.    RNORM (SGS-preconditioned system; the true residual when checked)'
  else
    write(u6,'(2X,A)') 'IT.    RNORM (reduced = full system)'
  end if
  write(u6,'(1X,I3,ES14.4)') 0,rNorm
end if

if (.not. Converged()) then
  if ((.not. Schur) .and. (iPrGlb >= USUAL)) call Print_Header()
  call Precond(IVECP)
  do
    call POVLVEC(IVECP,IVECP,OVLAPS)
    DSCALE = One/sqrt(OVLAPS(0,0))
    call PSCAVEC(DSCALE,IVECP,IVECP)
    call POVLVEC(IVECP,iVecR,OVLAPS)
    PR = OVLAPS(0,0)
    if (SGS) then
      call Schur_SGS_Apply(IVECP,IVECT)
    else if (Schur) then
      call Schur_Sigma(IVECP,IVECT)
    else
      call SIGMA_CASPT2(One,Zero,IVECP,IVECT)
    end if
    call POVLVEC(IVECP,IVECT,OVLAPS)
    PT = OVLAPS(0,0)
    ALPHA = PR/PT
    call PLCVEC(ALPHA,One,IVECP,iVecX)
    call PLCVEC(-ALPHA,One,IVECT,iVecR)
    call POVLVEC(iVecR,iVecR,OVLAPS)
    rNorm = sqrt(OVLAPS(0,0))
    if (Converged()) exit

    ITER = ITER+1
    if (iPrGlb >= USUAL) then
      if (Schur) then
        ! The energy contributions need X_H, which is only formed at the end
        write(u6,'(1X,I3,ES14.4)') ITER,rNorm
      else
        call POVLVEC(iRHS,iVecX,ECORR)
        write(u6,'(1X,I3,1X,10F12.6)') ITER,ECORR(0,1),ECORR(0,2)+ECORR(0,3),ECORR(0,4),ECORR(0,5),ECORR(0,6)+ECORR(0,7), &
                                       ECORR(0,8)+ECORR(0,9),ECORR(0,10)+ECORR(0,11),ECORR(0,12)+ECORR(0,13),ECORR(0,0),rNorm
      end if
      call XFLUSH(u6)
    end if

    if (ITER >= MaxIt) then
      if (iPrGlb >= TERSE) then
        write(u6,*)
        write(u6,*) ' NOT CONVERGED AFTER MAX ITERATIONS.'
      end if
      ICONV = 16
      exit
    end if

    call Precond(IVECU)
    UR = OVLAPS(0,0)
    BETA = PR/UR
    call PLCVEC(BETA,One,IVECU,IVECP)
  end do
end if

! SGS: x = M_U^-1 x^, R := the true residual
if (SGS) call Schur_SGS_End(IVECP,IVECT,ICONV == 0)
if (Schur) then
  call Schur_Finish(IVECT,Lambda)
  call TIMING(CPU1,CPU,TIO1,TIO)
  if (iPrGlb >= USUAL) write(u6,'(1x,a,i4,a,f12.2,a)') 'Schur solver: ',ITER,' iterations, ',CPU1-CPU0,' s CPU'
end if

contains

function Converged()
  ! rNorm below ThrConv; with SGS rNorm is that of the preconditioned system, and the true residual b - S x must be
  ! below ThrConv too (Schur_SGS_True forms it in IVECT, from where Schur_SGS_End takes it if the iterations stop)

  logical(kind=iwp) :: Converged

  Converged = (rNorm < ThrConv)
  if (Converged .and. SGS) Converged = Schur_SGS_True(IVECT)

end function Converged

subroutine Precond(IVEC)
  ! IVEC := the preconditioned residual, D^-1 R (with SGS: D R, see Schur_SGS_Begin); OVLAPS(0,0) = R.IVEC

  integer(kind=iwp), intent(in) :: IVEC

  if (SGS) then
    call PSGMDIA(One,Zero,iVecR,IVEC)
    call POVLVEC(IVEC,iVecR,OVLAPS)
  else
    call PRESDIA(iVecR,IVEC,OVLAPS)
  end if

end subroutine Precond

subroutine Print_Header()
  ! Header of the iteration table of the full system (title from Lambda of the host).

  write(u6,*)
  if (Lambda) then
    write(u6,*) 'Solving the Lambda equation for analytic gradients'
  else
    write(u6,*) 'The contributions to the second order correlation energy in atomic units.'
  end if
  write(u6,'(A)') repeat('-',125)
  write(u6,'(2X,A)') 'IT.      VJTU        VJTI        ATVX        AIVX        VJAI        BVAT        BJAT        BJAI'// &
                     '        TOTAL       RNORM'
  write(u6,'(A)') repeat('-',125)

end subroutine Print_Header

end subroutine PCG_Iterate
