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

subroutine CLagX_TrfCI(NCONF,CI)

use CI_Lib_Info, only: CI_Lib_Space
use caspt2_global, only: TAT, TORB
use caspt2_module, only: nAPart, nAPOrb, NISH, NSSH, NSYM
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: NCONF
real(kind=wp), intent(inout) :: CI(NCONF)
integer(kind=iwp) :: I, IOFF1, IOFF2, ISYM, K, NI, NISH_SAVE(8), NP, NS
integer(kind=iwp), parameter :: iState = 1

TAT(:) = Zero

IOFF1 = 0
IOFF2 = 0
do ISYM=1,NSYM
  NI = NISH(ISYM)
  NS = NSSH(ISYM)
  ! Skip inactive transformation matrix:
  IOFF1 = IOFF1+NI**2
  ! Copy the transformation matrix of each active partition (RAS1, RAS2,
  ! RAS3 or the GAS spaces) transposed to TAT:
  do K=1,NAPART
    NP = NAPORB(K,ISYM)
    do I=1,NP
      TAT(IOFF2+NP*(I-1)+1:IOFF2+NP*I) = TORB(IOFF1+I:IOFF1+I+NP*(NP-1):NP)
    end do
    IOFF1 = IOFF1+NP**2
    IOFF2 = IOFF2+NP**2
  end do
  ! Skip virtual transformation matrix:
  IOFF1 = IOFF1+NS**2
end do
! Transform SGM to use original MO:

! In difference to TORB TAT only includes the active orbitals. We trick
! MkTraCI to work with this by temporarily setting the number of inactive
! orbitals to zero.
NISH_SAVE(:) = NISH(:)
NISH(:) = 0
call mkTraCI(size(TAT,kind=iwp),TAT,CI_Lib_Space(iState)%STSym,nConf,CI)
NISH(:) = NISH_SAVE(:)

end subroutine CLagX_TrfCI
