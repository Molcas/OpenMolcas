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
! Copyright (C) 2021, Yoshio Nishimoto                                 *
!***********************************************************************

subroutine CASPT2_Res(VECROT,nVECROT)

use caspt2_global, only: do_lindep, imag_shift, iVecG, iVecL, jStLag, real_shift, sigma_p_epsilon
use caspt2_module, only: HZERO, IFMSCOUP, MAXIT, MXCASE, NASUP, NINDEP, NISUP, NSTATE, NSYM
use EQSOLV, only: iCaseH1, IRHS, IVECC, IVECC2, IVECR, IVECW, IVECX
use SC_NEVPT2, only: SC_NEVPT2_res, SC_prop
use Schur_Solver, only: DirectH_Grad, HSrc_X, HSrc_Zero, Schur_H_Scale, Schur_H_Src, Schur_Lambda_RHS
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two, Half
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: nVECROT
real(kind=wp), intent(in) :: VECROT(nVECROT)
integer(kind=iwp) :: iCase, ICONV, iRHSbk, iSym, iVecRbk, iVecXbk, lg_V1, NAS, NIS
real(kind=wp) :: SAV, SAVI, savreg
real(kind=wp), allocatable :: coeff(:)

!! Some subroutines (e.g., PSCAVEC) use NINDEP, so they cannot be
!! directly used for SC-NEVPT2. It should be easier to write from scratch
if (SC_prop) then
  call SC_NEVPT2_res(VECROT)
  return
end if

if ((HZERO == 'DYALL') .and. (real_shift == Zero) .and. (imag_shift == Zero) .and. (sigma_p_epsilon == Zero)) then
  !! The correlation energy of the target state for the plane NEVPT2 is stationary
  !! Note that IVECL for SC-NEVPT2 is in an MO (contravariant) basis
  call RHS_ZERO(iVecL)
else if (DirectH_Grad) then
  ! Direct case H (Schur_Solver): the same right-hand side as below, its case-H part in memory
  call Schur_Lambda_RHS(IVECX,IRHS,iVecL)
else
  !! 1) Calculate the derivative of the CASPT2 energy with respect
  !!    to the amplitude.
  !! 2) In the standard CASPT2, solve the CASPT2 equation. In the
  !!    diagonal CASPT2, compute the lambda directly.
  !!
  !! L_S = U_{TS}*H_{TU}*U_{US}
  !!     + U_{SS}*(H_{SS} + <\Psi_S|H0-E0|\Psi_S>)*U_{SS}
  !!     + <lambda|H|\Psi0> + <lambda|H0-E0+Eshift|\Psi_S>

  !write(u6,*) 'in CASPT2_res'
  call PSCAVEC(One,IRHS,iVecL)

  !! Construct the partial derivative of the target state
  !! The derivative is constructed in iVecL
  !! The shift parameters are set to zero, because the actual energy
  !! is computed without them. The reference state has to be
  !! multiplied by two, from the above equation for L_S.
  !! For MS-CASPT2, the rotation is mutiplied later.
  SAV = real_shift
  SAVI = imag_shift
  savreg = sigma_p_epsilon
  real_shift = Zero
  imag_shift = Zero
  sigma_p_epsilon = Zero
  call SIGMA_CASPT2(Two,Two,IVECX,iVecL)
  real_shift = SAV
  imag_shift = SAVI
  sigma_p_epsilon = savreg
end if

!! Add the partial derivative contribution for MS-CASPT2
!! (off-diagonal elements). The derivative is taken with IVECW
!! and put in IVECC.
!write(u6,*) 'Ifmscoup = ',ifmscoup,nstate
if (IFMSCOUP) then
  call RHS_ZERO(IVECC)
  call PSCAVEC(VECROT(jStLag),iVecL,iVecL)
  ! Direct case H: the same for case H, in memory (MS_Res adds nothing to case H of IVECC)
  if (DirectH_Grad) then
    call Schur_H_Src(IVECC,HSrc_Zero)
    call Schur_H_Scale(VECROT(jStLag))
  end if
  call mma_allocate(coeff,nState,Label='coeff')
  coeff(:) = VECROT(1:nState)
  coeff(jStLag) = Zero
  where (abs(VECROT(1:nState)) <= 1.0e-12_wp) coeff = Zero
  call MS_Res(IVECW,IVECC,jStLag,coeff,.true.,'N')
  !! Transform to SR representatin (IRHS).
  call PTRTOSR(0,IVECC,IRHS)
  !! Add to iVecL
  call PLCVEC(One,One,IRHS,iVecL)
end if

!! Finally, solve the lambda equation.
!! The following is just a copy-and-paste of eqctl2 and pcg,
!! but some unnecessary lines (comuptation of energy etc.) are
!! omitted.
!! The lambda equation is solved with the shift parameters,
!! as is the case for the T-amplitude.

iVecXbk = iVecX
iVecRbk = iVecR
iRHSbk = iRHS
iVecX = iVecR
iRHS = iVecL !! = 7
iVecR = iVecG !! = 8

call PCG_RES(ICONV)
if (ICONV /= 0) then
  write(u6,*) 'Lambda equation did not converge...'
  write(u6,*) 'Continue anyway?'
end if

iVecX = iVecXbk
iVecR = iVecRbk
iRHS = iRHSbk

! For implicit derivative of S
! The contribution of the other states is kept in the MO basis on iVecG.
if (IFMSCOUP) then
  ! LinDepLag needs it for the derivative of the removal of linearly dependent functions.
  if (do_lindep .and. any(NASUP(1:nSym,1:11) /= NINDEP(1:nSym,1:11))) then
    if (MAXIT == 0) then
      ! IVECC still has the contributions of the other states with twice the coefficients (none in case H,
      ! which is zero there; with direct case H it stays in memory, registered as zero)
      if (DirectH_Grad) call Schur_H_Src(iVecG,HSrc_Zero)
      do iSym=1,nSym
        do iCase=1,MXCASE
          NAS = NASUP(iSym,iCase)
          NIS = NISUP(iSym,iCase)
          if (NAS*NIS == 0) cycle
          if (DirectH_Grad .and. (iCase >= iCaseH1)) cycle
          call RHS_ALLO(NAS,NIS,lg_V1)
          call RHS_READ(NAS,NIS,lg_V1,iCase,iSym,IVECC)
          call RHS_SCAL(NAS,NIS,lg_V1,Half)
          call RHS_SAVE(NAS,NIS,lg_V1,iCase,iSym,iVecG)
          call RHS_FREE(lg_V1)
        end do
      end do
    else
      call RHS_ZERO(iVecG)
      coeff(:) = Half*VECROT(1:nState)
      coeff(jStLag) = Zero
      where (abs(VECROT(1:nState)) <= 1.0e-12_wp) coeff = Zero
      call MS_Res(IVECW,iVecG,jStLag,coeff,.true.,'N')
    end if
  end if
  call mma_deallocate(coeff)
  ! The jStLag contribution is just half of S*W,
  ! whereas the contributions from the other states can be computed with the IRHS constructed above
  call PSCAVEC(Half,IRHS,iVecL)
  call PTRTOSR(1,IVECW,IRHS)
  call PLCVEC(VECROT(jStLag),One,IRHS,iVecL)
end if

!! Restore contravariant and covariant representations of the
!! non-variational T-amplitude
! With case H in chunks (single-state gradients) the gradient code forms x_H of each batch again from IVECC
! (Schur_H_Get): IVECC must hold T in the contravariant representation until the last OLagNS_RI call of DENS (DENS
! changes it only for multi-state couplings, which do not use chunks)
call PTRTOC(0,IVECX,IVECC)
call PTRTOC(1,IVECX,IVECC2)
if (DirectH_Grad) call Schur_H_Src(IVECC,HSrc_X)

end subroutine CASPT2_Res
