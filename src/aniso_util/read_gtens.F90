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

subroutine read_gtens(DATA_FILE,nmult,gtens,axes,dbg)

use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: DATA_FILE, nmult
real(kind=wp), intent(out) :: gtens(nmult,3), axes(nmult,3,3)
logical(kind=iwp), intent(in) :: dbg

call read_2d_real_array(DATA_FILE,'$gtens_main',nmult,3,gtens,dbg)
call read_3d_real_array(DATA_FILE,'$gtens_axes',nmult,3,3,axes,dbg)

end subroutine read_gtens
