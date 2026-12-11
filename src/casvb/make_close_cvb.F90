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
! Copyright (C) 1996-2006, Thorstein Thorsteinsson                     *
!               1996-2006, David L. Cooper                             *
!***********************************************************************

subroutine make_close_cvb(it)

use casvb_global, only: is_set, variat
use Fock_util_global, only: DoCholesky
use wadr, only: CMO, D1A, D1I, DIAF, DMAT, DSPN, FA, FI, FMO, FockOcc, OccN, PA, PMAT, TUVX
use CI_Lib_States, only: CI_Free_State
use stdalloc, only: mma_deallocate
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: it
integer(kind=iwp) :: i, il, irc, n
character(len=8) :: vec(11)
integer(kind=iwp), parameter :: istate = 1
integer(kind=iwp), external :: find_lu

vec(1) = 'TMP01'
vec(2) = 'TMP02'
vec(3) = 'TMP03'
vec(4) = 'TMP04'
vec(5) = 'TMP05'
vec(6) = 'TMP06'
vec(7) = 'TMP07'
vec(8) = 'TMP08'
vec(9) = 'TMP09'
vec(10) = 'VBWFN'
vec(11) = 'JOBIPH'
il = 10
if (it == 0) il = 10
if (it == 1) il = 11
! Preassign some file names to identifiers :
do i=1,il
  n = find_lu(vec(i))
  if (n > 0) call daclos(n)
end do
! The files are closed: a later CASVB start in this process must set up its file bookkeeping again
is_set = 0
if (.not. variat) then
  call CI_Free_State(iState)
  call mma_deallocate(FMO)
  call mma_deallocate(TUVX)
  call mma_deallocate(DMAT)
  call mma_deallocate(DSPN)
  call mma_deallocate(PMAT)
  call mma_deallocate(PA)
  call mma_deallocate(DIAF)
  call mma_deallocate(FockOcc)
  call mma_deallocate(FI)
  call mma_deallocate(FA)
  call mma_deallocate(D1I)
  call mma_deallocate(D1A)
  call mma_deallocate(OccN)
  call mma_deallocate(CMO)
  ! Cholesky information initialized by the RASSCF start of CASVB
  if (DoCholesky) then
    call Cho_X_Final(irc)
    if (irc /= 0) call WarningMessage(1,'CASVB: Cho_X_Final failed.')
  end if
end if

end subroutine make_close_cvb
