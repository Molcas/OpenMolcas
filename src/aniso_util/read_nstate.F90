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

subroutine read_nstate(DATA_FILE,n,dbg)

use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: DATA_FILE
integer(kind=iwp), intent(out) :: n
logical(kind=iwp), intent(in) :: dbg
logical(kind=iwp), external :: inquire_key_presence

n = 0
if (inquire_key_presence(DATA_FILE,'$nstate')) call read_INTEGER_scalar(DATA_FILE,'$nstate',n,dbg)
if (n <= 0) call WarningMessage(1,'read_nstate:: nstate value in DATA_FILE = 0. Is it really the case?')

end subroutine read_nstate
