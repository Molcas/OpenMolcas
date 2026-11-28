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

subroutine logicg_dd(ilnodesm,irnodesm)

use gugaci_global, only: logic_g49a, logic_g49b, logic_g50
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: ilnodesm, irnodesm

logic_g50 = .false.
logic_g49a = .false.
logic_g49b = .false.
if (ilnodesm < irnodesm) then
  logic_g49a = .true.
else if (ilnodesm == irnodesm) then
  logic_g49a = .true.
  logic_g49b = .true.
  logic_g50 = .true.
else
  logic_g49b = .true.
end if

end subroutine logicg_dd
