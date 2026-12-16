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

! Jul. 3, 2009 -BSUO- External space loops

subroutine external_space_plpmode_value_dv()

use gugaci_global, only: w0g25, w0g25a, w1g25a

use Constants, only: One

implicit none

! sd   lpmode_value
w0g25 = -One
w0g25a = -One
w1g25a = -One

end subroutine external_space_plpmode_value_dv
