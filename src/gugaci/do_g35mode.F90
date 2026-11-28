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

subroutine do_g35mode(ilrsm,ilnodesm,iii)

use gugaci_global, only: ng_sm
use Symmetry_Info, only: Mul
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: ilrsm, ilnodesm
integer(kind=iwp), intent(inout) :: iii
integer(kind=iwp) :: isma, ismb, ismlink

do ismb=1,ng_sm
  isma = Mul(ismb,ilrsm)
  if (isma > ismb) cycle
  ismlink = Mul(isma,ilnodesm)
  if ((ismlink > ismb) .or. (ismlink < isma)) cycle
  call g35_form(isma,ismb,ismlink,iii)
end do

end subroutine do_g35mode
