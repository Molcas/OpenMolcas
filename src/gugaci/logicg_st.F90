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

subroutine logicg_st(ilnodesm,irnodesm,iltype,irtype)

use gugaci_global, only: ism_g1415, ism_g2g4, logic_g13, logic_g1415, logic_g2g4a, logic_g2g4b, logic_g34a, logic_g34b, &
                         logic_g35a, logic_g35b, logic_g36a, logic_g36b, lpend34a, lpend34b, lpend35a, lpend35b, lpend36a, &
                         lpend36b, lpsta34a, lpsta34b, lpsta35a, lpsta35b, lpsta36a, lpsta36b
use Symmetry_Info, only: Mul
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: ilnodesm, irnodesm, iltype, irtype
integer(kind=iwp) :: iii, ilrsm

ilrsm = Mul(ilnodesm,irnodesm)
iii = 1      !index to determine lwei rwei iposint and nlinkorb
! G2G4a G2G4b G1415 G13
logic_g36a = .false.
logic_g36b = .false.
logic_g35a = .false.
logic_g35b = .false.
logic_g34a = .false.
logic_g34b = .false.

lpsta36a = iii
call do_g36mode(ilrsm,ilnodesm,iii)
lpend36a = iii-4
if (lpend36a >= lpsta36a) logic_g36a = .true.
lpsta35a = iii
call do_g35mode(ilrsm,ilnodesm,iii)
lpend35a = iii-4
if (lpend35a >= lpsta35a) logic_g35a = .true.
lpsta34a = iii
call do_g34mode(ilrsm,ilnodesm,iii)
lpend34a = iii-4
if (lpend34a >= lpsta34a) logic_g34a = .true.
if (ilrsm /= 1) then
  lpsta36b = iii
  call do_g36mode(ilrsm,irnodesm,iii)
  lpend36b = iii-4
  if (lpend36b >= lpsta36b) logic_g36b = .true.
  lpsta35b = iii
  call do_g35mode(ilrsm,irnodesm,iii)
  lpend35b = iii-4
  if (lpend35b >= lpsta35b) logic_g35b = .true.
  lpsta34b = iii
  call do_g34mode(ilrsm,irnodesm,iii)
  lpend34b = iii-4
  if (lpend34b >= lpsta34b) logic_g34b = .true.
else
  logic_g36b = logic_g36a
  lpsta36b = lpsta36a
  lpend36b = lpend36a
  logic_g35b = logic_g35a
  lpsta35b = lpsta35a
  lpend35b = lpend35a
  logic_g34b = logic_g34a
  lpsta34b = lpsta34a
  lpend34b = lpend34a
end if
logic_g2g4a = .false.
logic_g2g4b = .false.
logic_g1415 = .false.
logic_g13 = .false.

if ((irnodesm == 1) .and. (irtype == 4)) then        ! ir:S_1
  logic_g2g4a = .true.
  ism_g2g4 = ilnodesm
end if
if ((ilnodesm == 1) .and. (iltype == 4)) then        ! il:S_1
  logic_g2g4b = .true.
  ism_g2g4 = irnodesm
end if
if (ilnodesm == irnodesm) then                       ! ir:S_1
  logic_g1415 = .true.
  ism_g1415 = ilnodesm
end if

end subroutine logicg_st
