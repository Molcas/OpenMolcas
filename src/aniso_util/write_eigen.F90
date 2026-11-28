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
!           HIGH LEVEL WRITING SUBROUTINE
!----------------------------------------------------------------------!

subroutine write_eigen(ANISO_FILE,n,array,dbg)

use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: ANISO_FILE, n
complex(kind=wp), intent(in) :: array(n)
logical(kind=iwp), intent(in) :: dbg

call write_complex_matrix(ANISO_FILE,'$eigen',n,array,dbg)

end subroutine write_eigen
