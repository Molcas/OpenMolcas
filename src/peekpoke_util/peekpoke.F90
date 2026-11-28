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
!***********************************************************************
!                                                                      *
! Module file for the peek/poke utilities.                             *
!                                                                      *
!***********************************************************************

module peekpoke

use Definitions, only: wp, iwp

implicit none
private

integer(kind=iwp), parameter :: nTabDS = 32, nTabIS = 32
integer(kind=iwp) :: ds_no, is_no, is_value(nTabDS)
real(kind=wp) :: ds_value(nTabIS)
character(len=24) :: ds_label(nTabDS), is_label(nTabIS)

public :: ds_label, ds_no, ds_value, is_label, is_no, is_value

end module peekpoke
