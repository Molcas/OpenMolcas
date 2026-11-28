!************************************************************************
!* This file is part of OpenMolcas.                                     *
!*                                                                      *
!* OpenMolcas is free software; you can redistribute it and/or modify   *
!* it under the terms of the GNU Lesser General Public License, v. 2.1. *
!* OpenMolcas is distributed in the hope that it will be useful, but it *
!* is provided "as is" and without any express or implied warranties.   *
!* For more details see the full text of the license in the file        *
!* LICENSE or in <http://www.gnu.org/licenses/>.                        *
!************************************************************************

!----------------------------------------------------------------------!
!           HIGH LEVEL READING SUBROUTINE
!----------------------------------------------------------------------!

subroutine read_esfs(DATA_FILE,n,array,dbg)

use Constants, only: Zero, Ten
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: DATA_FILE, n
real(kind=wp), intent(out) :: array(n)
logical(kind=iwp), intent(in) :: dbg
real(kind=wp), parameter :: MINIMAL_REAL = tiny(MINIMAL_REAL)*Ten
real(kind=wp), external :: dnrm2_
logical(kind=iwp), external :: inquire_key_presence

array(:) = Zero
if (inquire_key_presence(DATA_FILE,'$esfs')) call read_1d_real_array(DATA_FILE,'$esfs',n,array,dbg)
if (dbg) write(u6,*) 'read_esfs::  norm of esfs=',dnrm2_(n,array,1)
if (dnrm2_(n,array,1) <= MINIMAL_REAL) then
  call WarningMessage(1,'read_esfs:: it seems that the norm of ESFS in DATA_FILE is 0. Is it really the case?')
  write(u6,*) 'read_esfs:: dnrm2_(esfs) = ',dnrm2_(n,array,1)
end if

end subroutine read_esfs
