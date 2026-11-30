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
! Stand-in for block_tran2pdm of the Block-DMRG interface, compiled when OpenMolcas is
! configured without BLOCK. Same argument list as the real routine; it
! stops with a message if it is ever called.

#include "macros.fh"

subroutine block_tran2pdm(N,X,iRoot,jRoot)
use DMRG_Backends, only: Backend_Not_Available
use Definitions, only: wp, iwp
implicit none
integer(kind=iwp), intent(in) :: N, iRoot, jRoot
real(kind=wp), intent(in) :: X(*)
call Backend_Not_Available('Block','block_tran2pdm')
unused_var(N)
unused_var(X(1))
unused_var(iRoot)
unused_var(jRoot)
end subroutine block_tran2pdm
