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
! Copyright (C) 2026, Khaled Abdulhaq                                  *
!               2026, Giovanni Li Manni                                *
!***********************************************************************
module CC_CI_data
  use Definitions, only: iwp
  implicit none
  private

  public :: Do_CC_CI
  logical(kind=iwp) :: Do_CC_CI = .false.

end module CC_CI_data
