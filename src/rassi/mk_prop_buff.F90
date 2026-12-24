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
! Copyright (C) 2015, Roland Lindh                                     *
!***********************************************************************

subroutine MK_PROP_Buff(PROP,IPROP,ISTATE_,JSTATE_,LABEL,ITYPE,BUFF,NBUFF,NSIZ,ISCHK,DENS,NDENS,ISY12,IOFF)
!***********************************************************************
!     Objective: to compute the transition property between state      *
!                ISTATE and JSTATE of property IPROP from integrals    *
!                in memory, in the ONEINT layout: the NSIZ elements of *
!                the symmetry blocks in ISCHK, then the origin (3) and *
!                the nuclear contribution (1).                         *
!***********************************************************************

use Cntrl, only: IPUSED, NPROP, NSTATE, PNAME, PNUC, PORIG
use Symmetry_Info, only: MUL, nIrrep
use rassi_data, only: NBASF
use BLAS_wrappers, only: ddot_
use Constants, only: Zero, Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: IPROP, ISTATE_, JSTATE_, ITYPE, NBUFF, NSIZ, ISCHK, NDENS, ISY12, IOFF(8)
real(kind=wp), intent(inout) :: PROP(NSTATE,NSTATE,NPROP)
character(len=8), intent(in) :: LABEL
real(kind=wp), intent(in) :: BUFF(NBUFF), DENS(NDENS,4)
integer(kind=iwp) :: I12, IINT, IPOS, ISTATE, ISY1, ISY2, JSTATE, NB1, NB12, NB2
real(kind=wp) :: PSUM

ISTATE = max(ISTATE_,JSTATE_)
JSTATE = min(ISTATE_,JSTATE_)

IPUSED(IPROP) = 1
! IF THIS IS THE FIRST CALL TO THE SUBROUTINE, PICK UP SOME DATA:
!if (ICALL == 0) then
!-SVC: for safety reasons, always pick up the data, since it is not
!      necessarily done on the first call!
! PICK UP THE ORIGIN COORDINATES:
PORIG(1,IPROP) = BUFF(NSIZ+1)
PORIG(2,IPROP) = BUFF(NSIZ+2)
PORIG(3,IPROP) = BUFF(NSIZ+3)
! PICK UP THE NUCLEAR CONTRIBUTION FROM INTEGRAL BUFFER
if ((PNAME(IPROP)(1:5) == 'MAGXP') .or. (PNAME(IPROP)(1:3) == 'PSO')) then
  PNUC(IPROP) = Zero
else if ((ITYPE == 2) .or. (ITYPE == 4)) then
  PNUC(IPROP) = Zero
else
  PNUC(IPROP) = BUFF(NSIZ+4)
end if
IINT = 1
PSUM = Zero
do ISY1=1,nIrrep
  NB1 = NBASF(ISY1)
  if (NB1 == 0) cycle
  do ISY2=1,ISY1
    I12 = MUL(ISY1,ISY2)
    if (.not. btest(ISCHK,I12-1)) cycle
    NB2 = NBASF(ISY2)
    if (NB2 == 0) cycle
    NB12 = NB1*NB2
    if (ISY1 == ISY2) NB12 = (NB12+NB1)/2
    if (I12 == ISY12) then
      IPOS = IOFF(ISY1)+1
      PSUM = PSUM+DDOT_(NB12,BUFF(IINT),1,DENS(IPOS,ITYPE),1)
    end if
    IINT = IINT+NB12
  end do
end do
!write(u6,*) 'PSUM=',PSUM,LABEL,IC
! IN THE CASE OF MULTIPOLES, CHANGE SIGN TO ACCOUNT FOR THE NEGATIVE
! ELECTRONIC CHARGE AS COMPARED TO THE NUCLEAR CONTRIBUTION.
if (LABEL(1:5) == 'MLTPL') PSUM = -PSUM
! In the case of AMFI integrals, they should be multiplied by 2.
! The reason for the factor of two is that this program uses spin
! (uses Clebsch-Gordan coefficients to define Wigner-Eckart
!  reduced matrix elements of spin-tensor properties)
! while the AMFI authors used Pauli matrices.
if (LABEL(1:4) == 'AMFI') PSUM = Two*PSUM
PROP(ISTATE,JSTATE,IPROP) = PSUM
if ((ITYPE == 1) .or. (ITYPE == 3)) then
  PROP(JSTATE,ISTATE,IPROP) = PSUM
else
  PROP(JSTATE,ISTATE,IPROP) = -PSUM
end if

end subroutine MK_PROP_Buff
