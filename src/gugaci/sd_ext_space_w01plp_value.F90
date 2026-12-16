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

subroutine sd_ext_space_w01plp_value()

use gugaci_global, only: w0_sdplp, w0g25a, w0g26a, w0g27, w0g28a, w0g29, w0g30, w0g31, w0g32, w0plp25, w0plp26, w0plp27, w0plp28, &
                         w0plp29, w0plp30, w0plp31, w0plp32, w1g27, w1g31, w1g32, w1plp27, w1plp31, w1plp32

implicit none

w0plp25 = w0_sdplp*w0g25a
w0plp26 = w0_sdplp*w0g26a
w0plp27 = w0_sdplp*w0g27
w1plp27 = w0_sdplp*w1g27
w0plp28 = w0_sdplp*w0g28a
w0plp29 = w0_sdplp*w0g29
w0plp30 = w0_sdplp*w0g30
w0plp31 = w0_sdplp*w0g31
w1plp31 = w0_sdplp*w1g31
w0plp32 = w0_sdplp*w0g32
w1plp32 = w0_sdplp*w1g32

end subroutine sd_ext_space_w01plp_value
