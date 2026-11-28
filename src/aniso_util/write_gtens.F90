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

subroutine write_gtens(ANISO_FILE,nmult,gtens,axes,dbg)

use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: ANISO_FILE, nmult
real(kind=wp), intent(in) :: gtens(nmult,3), axes(nmult,3,3)
logical(kind=iwp), intent(in) :: dbg

call write_2d_real_array(ANISO_FILE,'$gtens_main',nmult,3,gtens,dbg)
call write_3d_real_array(ANISO_FILE,'$gtens_axes',nmult,3,3,axes,dbg)

end subroutine write_gtens
