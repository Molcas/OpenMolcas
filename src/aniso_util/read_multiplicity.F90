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

subroutine read_multiplicity(DATA_FILE,n,array,dbg)

use Definitions, only: iwp, u6

implicit none
integer(kind=iwp), intent(in) :: DATA_FILE, n
integer(kind=iwp), intent(out) :: array(n)
logical(kind=iwp), intent(in) :: dbg
logical(kind=iwp), external :: inquire_key_presence

array(:) = 0
if (inquire_key_presence(DATA_FILE,'$multiplicity')) call read_1d_INTEGER_array(DATA_FILE,'$multiplicity',n,array,dbg)
if (sum(abs(array)) == 0) then
  call WarningMessage(1,'read_multiplicity:: it seems that all the multiplicities in DATA_FILE are 0. Is it really the case?')
  write(u6,*) 'read_multiplicity:: SUM(Sz) = ',sum(abs(array))
end if
if (sum(array) == 0) then
  call WarningMessage(1,'read_multiplicity:: it seems that all the multiplicities in DATA_FILE are 0. Is it really the case?')
  write(u6,*) 'read_szproj:: SUM(Sz) = ',sum(array)
end if

end subroutine read_multiplicity
