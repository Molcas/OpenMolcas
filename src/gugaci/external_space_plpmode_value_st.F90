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

subroutine external_space_plpmode_value_st()   !tt

use gugaci_global, only: v_sqthree, v_sqthreevsqtwo, w0g14a, w0g15a, w0g2a, w0g2b, w0g34a, w0g34b, w0g35a, w0g35b, w0g36a, w0g36b, &
                         w0g4a, w0g4b, w1g14a, w1g15a, w1g2a, w1g2b, w1g34a, w1g34b, w1g35a, w1g35b, w1g36a, w1g36b, w1g4a, w1g4b
use Constants, only: Zero

implicit none

w0g36a = Zero
w0g36b = Zero
w0g34a = Zero
w0g34b = Zero
w0g35a = Zero
w0g35b = Zero
w0g2a = Zero
w0g2b = Zero
w0g4a = Zero
w0g4b = Zero
w0g14a = Zero
w0g15a = Zero
!w0g13a = Zero

! st
w1g36a = v_sqthreevsqtwo
w1g36b = v_sqthreevsqtwo
w1g34a = -w1g36a
w1g34b = -w1g36a
w1g35a = w1g36a
w1g35b = -w1g36a
w1g2a = Zero      !g2a   ab_d
w1g2b = -v_sqthree   !severe_error
w1g4a = Zero
w1g4b = v_sqthree
w1g14a = w1g36a
w1g15a = -w1g36a

end subroutine external_space_plpmode_value_st
