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

subroutine CHO_eval_waxy(irc,Scr,ChoV1,ChoV2,W_PWXY,nAorb,JSYM,NUMV,DoTraInt,CMO)
! (wa|xy) accumulation for one batch of vectors and, with DoTraInt, the transformation to the
! (pw|xy) integrals in W_PWXY (layout and method: module Cho_PWXY), for the RASSCF orbital
! spaces (p over the nOrb orbitals after the nFro frozen ones). Also sets wadr%nPWXY.
! Kept for CHO_FMCSCF (full Cholesky); the LK path computes the same through Fock_Build.

use Cho_PWXY, only: PWXY_Acc, PWXY_Size, PWXY_Tra
use Data_structures, only: DSBA_Type, SBA_Type, twxy_Type
use wadr, only: nPWXY
use Orbital_Spaces, only: NBAS, NFRO, NORB, NSYM
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(inout) :: irc
type(twxy_type), intent(inout) :: Scr
type(SBA_Type), intent(in) :: ChoV1, ChoV2
real(kind=wp), intent(inout) :: W_PWXY(*)
integer(kind=iwp), intent(in) :: nAorb(8), JSYM, NUMV
logical(kind=iwp), intent(in) :: DoTraInt
type(DSBA_Type), intent(in) :: CMO

if (NumV < 1) return

call PWXY_Acc(Scr,ChoV1,ChoV2,JSYM,nSym,NumV)

if (DoTraInt) then
  nPWXY = PWXY_Size(nSym,nOrb,nAorb)
  call PWXY_Tra(Scr,W_PWXY(1:nPWXY),CMO,nFro,nOrb,nAorb,nBas,nSym,JSYM)
end if

irc = 0

end subroutine CHO_eval_waxy
