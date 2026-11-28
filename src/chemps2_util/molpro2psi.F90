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
! Copyright (C) 2016, Sebastian Wouters                                *
!***********************************************************************

subroutine molpro2psi(groupname,conversion)

use Definitions, only: iwp

implicit none
character(len=3), intent(in) :: groupname
integer(kind=iwp), intent(out) :: conversion(8)
integer(kind=iwp), parameter :: X = -1

select case (groupname)
  case ('c1')
    conversion(1:8) = [1,X,X,X,X,X,X,X]
  case ('ci')
    conversion(1:8) = [1,2,X,X,X,X,X,X]
  case ('c2')
    conversion(1:8) = [1,2,X,X,X,X,X,X]
  case ('cs')
    conversion(1:8) = [1,2,X,X,X,X,X,X]
  case ('d2')
    conversion(1:8) = [1,4,3,2,X,X,X,X]
  case ('c2v')
    conversion(1:8) = [1,3,4,2,X,X,X,X]
  case ('c2h')
    conversion(1:8) = [1,3,4,2,X,X,X,X]
  case ('d2h')
    conversion(1:8) = [1,8,7,2,6,3,4,5]
  case default
    conversion(1:8) = [X,X,X,X,X,X,X,X] ! Error output
end select

end subroutine molpro2psi
