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
! Copyright (C) 2026, Roland Lindh                                     *
!***********************************************************************
! Stand-in for Chemps2Ctl of the CheMPS2-DMRG interface, compiled when OpenMolcas is
! configured without CHEMPS2. Same argument list as the real routine; it
! stops with a message if it is ever called.

#include "macros.fh"

subroutine Chemps2Ctl(W1,TUVX,IFINAL,IRST)
use DMRG_Backends, only: Backend_Not_Available
use Definitions, only: wp, iwp
implicit none
real(kind=wp), intent(in) :: W1(*), TUVX(*)
integer(kind=iwp), intent(in) :: IFINAL, IRST
call Backend_Not_Available('CheMPS2','Chemps2Ctl')
unused_var(W1(1))
unused_var(TUVX(1))
unused_var(IFINAL)
unused_var(IRST)
end subroutine Chemps2Ctl
