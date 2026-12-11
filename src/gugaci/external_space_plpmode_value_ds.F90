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

subroutine external_space_plpmode_value_ds()

use gugaci_global, only: v_onevsqtwo, w0g25, w0g25b, w0g26b, w0g28b, w0plp25, w0plp26, w0plp28, w1g25b, w1g26b, w1g28b
use Constants, only: One

implicit none

! ds   lpmode_value
w0g25 = -v_onevsqtwo
w0g25b = -v_onevsqtwo
w1g25b = -v_onevsqtwo
w0g28b = -v_onevsqtwo
w1g28b = -v_onevsqtwo
w0g26b = -One
w1g26b = -One

w0plp25 = w0g25
w0plp28 = w0g28b
w0plp26 = w0g26b

end subroutine external_space_plpmode_value_ds
