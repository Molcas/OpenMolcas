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

subroutine external_space_plpmode_value_ss()   !ss

use gugaci_global, only: v_onevsqtwo, v_sqtwo, w0g13a, w0g14a, w0g15a, w0g2a, w0g2b, w0g34a, w0g34b, w0g35a, w0g35b, w0g36a, &
                         w0g36b, w0g4a, w0g4b, w1g14a, w1g15a, w1g2a, w1g2b, w1g34a, w1g34b, w1g35a, w1g35b, w1g36a, w1g36b, &
                         w1g4a, w1g4b
use Constants, only: Zero, One

implicit none

w0g36a = -v_onevsqtwo
w0g36b = -v_onevsqtwo
w0g34a = w0g36a
w0g34b = w0g36a
w0g35a = w0g36a
w0g35b = w0g36a
w0g2a = -One
w0g2b = -One
w0g4a = -One
w0g4b = -One
w0g14a = w0g36a
w0g15a = w0g36a
w0g13a = -v_sqtwo
w1g36a = Zero
w1g36b = Zero
w1g34a = Zero
w1g34b = Zero
w1g35a = Zero
w1g35b = Zero
w1g2a = Zero
w1g2b = Zero
w1g4a = Zero
w1g4b = Zero
w1g14a = Zero
w1g15a = Zero

end subroutine external_space_plpmode_value_ss
