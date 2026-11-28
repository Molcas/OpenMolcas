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

subroutine MS_Res(IVEC,JVEC,stKet,coeff,RightKet,CNT)
! Compute the derivative of E^PT2 with respect to the T amplitude
! The transition density is taken between the state stKet and sum_I coeff(I)*CI_I.
! The state stKet is the ket of MKTG3 if RightKet, otherwise the bra.

use CI_Lib_Info, only: CI_Lib_Space
use Index_Functions, only: nTri3_Elem
use caspt2_global, only: IDTCEX, LUCIEX
use caspt2_module, only: ISCF, MXCI, NASHT, NCONF, NSTATE
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), parameter :: iState = 1
integer(kind=iwp), intent(in) :: IVEC, JVEC, stKet
real(kind=wp), intent(in) :: coeff(NSTATE)
logical(kind=iwp), intent(in) :: RightKet
character(len=1), intent(in) :: CNT
integer(kind=iwp) :: I, IDCI, NTG1, NTG2, NTG3
real(kind=wp) :: DVALUE, OVL, Scal
real(kind=wp), allocatable :: CIBra(:), CIKet(:), TG1(:), TG2(:), TG3(:)

if (all(coeff == Zero)) return

NTG1 = NASHT**2
NTG2 = NASHT**4
NTG3 = nTri3_Elem(NTG1)
! Note: Need proper allocation even if unused, sinced allocated
! arrays are in subroutine parameter lists of MKTG3, HCOUP.
NTG1 = max(1,NTG1)
NTG2 = max(1,NTG2)
NTG3 = max(1,NTG3)
call mma_allocate(TG1,NTG1,Label='TG1')
call mma_allocate(TG2,NTG2,Label='TG2')
call mma_allocate(TG3,NTG3,Label='TG3')
TG1(:) = Zero
TG2(:) = Zero
TG3(:) = Zero

call mma_allocate(CIBra,MXCI,Label='CIBra')
call mma_allocate(CIKet,MXCI,Label='CIKet')
if (ISCF == 0) then
  ! Sum the other states into CIBra with CIKet as the buffer
  Scal = One
  CIBra(1:NCONF) = Zero
  do I=1,NSTATE
    if ((I == stKet) .or. (coeff(I) == Zero)) cycle
    IDCI = IDTCEX(I)
    call DDAFILE(LUCIEX,2,CIKet,NCONF,IDCI)
    CIBra(1:NCONF) = CIBra(1:NCONF)+coeff(I)*CIKet(1:NCONF)
  end do
  ! Read the ket state
  IDCI = IDTCEX(stKet)
  call DDAFILE(LUCIEX,2,CIKet,NCONF,IDCI)
  CIBra(1:NCONF) = CIBra(1:NCONF)+coeff(stKet)*CIKet(1:NCONF)
else
  ! MKTG3 ignores the CI vectors, so the coefficients are applied by MS_STRANS.
  Scal = sum(coeff)
end if

if (RightKet) then
  call MKTG3(CI_Lib_Space(iState)%STSym,CI_Lib_Space(iState)%STSym,CIBra,CIKet,OVL,TG1,TG2,NTG3,TG3)
else
  call MKTG3(CI_Lib_Space(iState)%STSym,CI_Lib_Space(iState)%STSym,CIKet,CIBra,OVL,TG1,TG2,NTG3,TG3)
end if
call mma_deallocate(CIBra)
call mma_deallocate(CIKet)

! Do similar to RHS_STRANS. Multiply the solution vector (T) with
! the overlap-like term constructed with transition density matrices.
! The vector on IVEC is multiplied, and the result is added to JVEC.
! With CNT = 'T', the transpose is additionally computed.
call MS_STRANS(IVEC,JVEC,NASHT,NTG3,OVL,TG1,TG2,TG3,DVALUE,Scal,CNT)

call mma_deallocate(TG1)
call mma_deallocate(TG2)
call mma_deallocate(TG3)

end subroutine MS_Res
