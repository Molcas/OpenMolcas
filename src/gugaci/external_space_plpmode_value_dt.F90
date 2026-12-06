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

subroutine external_space_plpmode_value_dt()

use gugaci_global, only: v_sqthreevsqtwo, w0g25, w0g25b, w0g26b, w0g28b, w1g25b, w1g26b, w1g28b
use Constants, only: Zero

implicit none

! dt   lpmode_value
w0g25 = v_sqthreevsqtwo   !v_onevsqtwo      !severe_new_error
w0g25b = v_sqthreevsqtwo
w1g25b = v_sqthreevsqtwo
w0g28b = -v_sqthreevsqtwo
w1g28b = -v_sqthreevsqtwo
w0g26b = Zero
w1g26b = Zero

end subroutine external_space_plpmode_value_dt
