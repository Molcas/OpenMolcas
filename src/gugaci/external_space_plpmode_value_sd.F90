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
! Copyright (C) 2009, Bingbing Suo                                     *
!***********************************************************************

subroutine external_space_plpmode_value_sd()

use gugaci_global, only: v_sqtwo, w0g25, w0g25a, w0g26a, w0g27, w0g28a, w0g29, w0g30, w0g31, w0g32, w0plp25, w0plp26, w0plp27, &
                         w0plp28, w0plp29, w0plp30, w0plp31, w0plp32, w1g25a, w1g26a, w1g27, w1g28a, w1g31, w1g32, w1plp27, &
                         w1plp31, w1plp32
use Constants, only: One

implicit none

! sd   lpmode_value
w0g29 = v_sqtwo
w0g30 = v_sqtwo
w0g26a = v_sqtwo
w1g26a = v_sqtwo
w0g25 = One
w0g25a = One
w1g25a = One
w0g27 = One
w1g27 = -One
w0g28a = One
w1g28a = One
w0g31 = One
w1g31 = One
w0g32 = One
w1g32 = -One

w0plp25 = w0g25a
w0plp26 = w0g26a
w0plp27 = w0g27
w1plp27 = w1g27
w0plp28 = w0g28a
w0plp29 = w0g29
w0plp30 = w0g30
w0plp31 = w0g31
w1plp31 = w1g31
w0plp32 = w0g32
w1plp32 = w1g32

end subroutine external_space_plpmode_value_sd
