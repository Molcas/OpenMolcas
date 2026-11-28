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
!***********************************************************************
!--------------------------------------------*
! 1996  PER-AAKE MALMQUIST                   *
! DEPARTMENT OF THEORETICAL CHEMISTRY        *
! UNIVERSITY OF LUND                         *
! SWEDEN                                     *
! 1999: GEMINAL-R12 ENABLED                  *
!--------------------------------------------*

subroutine PCG(ICONV)

use INPUTDATA, only: INPUT
use caspt2_global, only: do_grad, EMP2, imag_shift, iPrGlb, LISTS, nStpGrd, real_shift, sigma_p_epsilon
use PrintLevel, only: TERSE, USUAL
use EQSOLV, only: iRHS, iVecc2, iVecX, NLSTOT
use CASPT2_PCG, only: PCG_Iterate
use IO_Stamp_Mod, only: IO_Stamp
use caspt2_module, only: Cases, DeNorm, E2Corr, E2Tot, ERef, HZERO, IfChol, MxCase, nSym, rNorm
use SC_NEVPT2, only: Do_SC, ECORR_SC, OVLAPS_SC
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(out) :: ICONV
integer(kind=iwp) :: IC, IS, IVECT, LAXITY
real(kind=wp) :: E2NONV, EAIVX, EATVX, EBJAI, EBJAT, EBVAT, ECORR(0:8,0:MXCASE), ESHIFT, EVJAI, EVJTI, EVJTU, &
                 OVLAPS(0:8,0:MXCASE), REFWGT, SAV, SAVI, savreg
integer(kind=iwp), external :: Cho_X_GetTol

! Flag to tell whether convergence was obtained
ICONV = 0

! Lists of coupling coefficients, used for sigma vector
! generation from non-diagonal blocks of H0.
call mma_allocate(LISTS,NLSTOT,LABEL='LISTS')
call MKLIST(LISTS,NLSTOT)

! Solve the equations; iVecC2 is used as scratch by the solver and below.
IVECT = IVECC2
call IO_Stamp('PCG start')
call PCG_Iterate(Input%Schur,.false.,ICONV)

call IO_Stamp('PCG solution')
call POVLVEC(IRHS,IVECX,ECORR)
EVJTU = ECORR(0,1)
EVJTI = ECORR(0,2)+ECORR(0,3)
EATVX = ECORR(0,4)
EAIVX = ECORR(0,5)
EVJAI = ECORR(0,6)+ECORR(0,7)
EBVAT = ECORR(0,8)+ECORR(0,9)
EBJAT = ECORR(0,10)+ECORR(0,11)
EBJAI = ECORR(0,12)+ECORR(0,13)
E2NONV = ECORR(0,0)
call POVLVEC(IVECX,IVECX,OVLAPS)
if ((HZERO == 'DYALL') .and. Do_SC) OVLAPS_SC(1:8,12:13) = OVLAPS(1:8,12:13)
DENORM = One+OVLAPS(0,0)
REFWGT = One/DENORM
!PAM Insert: Compute the variational second-order energy.
!PAM Use unshifted H0. Save any shifts, then restore them.
SAV = real_shift
SAVI = imag_shift
savreg = sigma_p_epsilon
real_shift = Zero
imag_shift = Zero
sigma_p_epsilon = Zero
call SIGMA_CASPT2(One,Zero,IVECX,IVECT)
real_shift = SAV
imag_shift = SAVI
sigma_p_epsilon = savreg
call POVLVEC(IVECX,IVECT,OVLAPS)
E2CORR = Two*E2NONV+OVLAPS(0,0)
call IO_Stamp('E2 and variational E2')
!PAM End of insert.
ESHIFT = E2CORR-E2NONV
E2TOT = EREF+E2CORR

if (IPRGLB > USUAL) then
  write(u6,*)
  write(u6,*) ' Correlation energy /Case, /Symm, and sums:'
  do IC=1,13
    write(u6,'(1X,A8,9F12.8)') CASES(IC),(ECORR(IS,IC),IS=1,NSYM),ECORR(0,IC)
  end do
  write(u6,'(1X,A8,9F12.8)') 'Summed: ',(ECORR(IS,0),IS=1,NSYM),ECORR(0,0)
end if

if ((nStpGrd == 1) .or. ((nStpGrd == 2) .and. (.not. do_grad))) then
  if (IPRGLB >= TERSE) then
    write(u6,'(A)') repeat('-',125)
    write(u6,*)
    if (HZERO /= 'DYALL') then
      write(u6,*) ' FINAL CASPT2 RESULT:'
    else
      write(u6,*) ' FINAL PC-NEVPT2 RESULT:'
    end if
    write(u6,*)

    if (.not. Input%LovCASPT2) then
      write(u6,'(6x,a,f18.10)') 'Reference energy:     ',EREF
      write(u6,'(6x,a,f18.10)') 'E2 (Non-variational): ',E2NONV
      if ((real_shift /= Zero) .or. (imag_shift /= Zero) .or. (sigma_p_epsilon /= Zero)) &
        write(u6,'(6x,a,f18.10)') 'Shift correction:     ',ESHIFT
      write(u6,'(6x,a,f18.10)') 'E2 (Variational):     ',E2CORR
      if (.not. Input%FnoCASPT2) then
        write(u6,'(6x,a,f18.10)') 'Total energy:         ',E2TOT
      else
        write(u6,'(6x,a,f18.10,a)') 'FNO correction:       ',EMP2,'   (estimate)   '
        write(u6,'(6x,a,f13.5)')
        E2TOT = E2TOT+EMP2
        write(u6,'(6x,a,f18.10,a)') 'Total energy:         ',E2TOT,'   (FNO-CASPT2) '
      end if
      write(u6,'(6x,a,f18.10)') 'Residual norm:        ',RNORM
      write(u6,'(6x,a,f13.5)') 'Reference weight:     ',REFWGT
    else
      write(u6,'(6x,a,f18.10)') 'Reference energy:                 ',EREF
      write(u6,'(6x,a,f18.10)') 'Active-Site E2 (Non-variational): ',E2NONV
      if ((real_shift /= Zero) .or. (imag_shift /= Zero)) write(u6,'(6x,a,f18.10)') 'Shift correction:                 ',ESHIFT
      write(u6,'(6x,a,f18.10)') 'Active-Site E2 (Variational):     ',E2CORR
      write(u6,'(6x,a,f18.10)') 'Frozen region E2 :                ',EMP2
      write(u6,'(6x,a,f18.10)') 'Residual norm:                    ',RNORM
      write(u6,'(6x,a,f13.5)') 'Reference weight:                 ',REFWGT
      write(u6,'(6x,a,f13.5)')
      E2TOT = E2TOT+EMP2
      write(u6,'(6x,a,f18.10)') 'Total energy (LovCASPT2):         ',E2TOT
    end if
  end if
end if

! In automatic verification calculations, the precision is lower
! in case of Cholesky calculation.
LAXITY = 8
if (IfChol) LAXITY = Cho_X_GetTol(LAXITY)
call Add_Info('E_CASPT2',[E2TOT],1,LAXITY)

if ((nStpGrd == 1) .or. ((nStpGrd == 2) .and. (.not. do_grad))) then
  if (IPRGLB >= USUAL) then
    write(u6,*)
    if (HZERO /= 'DYALL') then
      write(u6,'(6x,a)') 'Contributions to the CASPT2 correlation energy'
    else
      write(u6,'(6x,a)') 'Contributions to the PC-NEVPT2 correlation energy'
    end if
    write(u6,'(6x,a,F18.10)') 'Active & Virtual Only:    ',EATVX+EBVAT
    write(u6,'(6x,a,F18.10)') 'One Inactive Excited:     ',EVJTU+EAIVX+EBJAT
    write(u6,'(6x,a,F18.10)') 'Two Inactive Excited:     ',EVJTI+EVJAI+EBJAI
    write(u6,*)
  end if
end if
!! we use the same energy for the H subspace
if ((HZERO == 'DYALL') .and. Do_SC) ECORR_SC(1:8,12:13) = ECORR(1:8,12:13)
call mma_deallocate(LISTS)

end subroutine PCG
