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

#include "macros.fh"

!> Block-DMRG interface without Block (BLOCK=OFF): stand-ins that stop with a message
module Block_Interface

implicit none
private

public :: BLOCK_DENSI_RASSCF, block_load1pdm, block_load2pdm, block_load3pdm2f, block_tran2pdm, block_tran3pdm, BlockCtl

contains

! Stand-in for BlockCtl of the Block-DMRG interface, compiled when OpenMolcas is
! configured without BLOCK. Same argument list as the real routine; it
! stops with a message if it is ever called.

subroutine BlockCtl(LW1,TUVX,IFINAL,IRST)
  use DMRG_Backends, only: Backend_Not_Available
  use Definitions, only: wp, iwp
  real(kind=wp), intent(inout) :: LW1(*), TUVX(*)
  integer(kind=iwp), intent(in) :: IFINAL, IRST
  call Backend_Not_Available('Block','BlockCtl')
  unused_var(LW1(1))
  unused_var(TUVX(1))
  unused_var(IFINAL)
  unused_var(IRST)
end subroutine BlockCtl

! Stand-in for BLOCK_DENSI_RASSCF of the Block-DMRG interface, compiled when OpenMolcas is
! configured without BLOCK. Same argument list as the real routine; it
! stops with a message if it is ever called.

subroutine BLOCK_DENSI_RASSCF(jRoot,D,DS,PS,PA,PT)
  use DMRG_Backends, only: Backend_Not_Available
  use Constants, only: Zero
  use Definitions, only: wp, iwp
  integer(kind=iwp), intent(inout) :: jRoot
  real(kind=wp), intent(out) :: D(*), DS(*), PS(*), PA(*)
  real(kind=wp), intent(inout) :: PT(*)
  call Backend_Not_Available('Block','BLOCK_DENSI_RASSCF')
  D(1) = Zero
  DS(1) = Zero
  PS(1) = Zero
  PA(1) = Zero
  unused_var(jRoot)
  unused_var(PT(1))
end subroutine BLOCK_DENSI_RASSCF

! Stand-in for block_load1pdm of the Block-DMRG interface, compiled when OpenMolcas is
! configured without BLOCK. Same argument list as the real routine; it
! stops with a message if it is ever called.

subroutine block_load1pdm(N,P,iRoot,jRoot)
  use DMRG_Backends, only: Backend_Not_Available
  use Constants, only: Zero
  use Definitions, only: wp, iwp
  integer(kind=iwp), intent(in) :: N, iRoot, jRoot
  real(kind=wp), intent(out) :: P(*)
  call Backend_Not_Available('Block','block_load1pdm')
  P(1) = Zero
  unused_var(N)
  unused_var(iRoot)
  unused_var(jRoot)
end subroutine block_load1pdm

! Stand-in for block_load2pdm of the Block-DMRG interface, compiled when OpenMolcas is
! configured without BLOCK. Same argument list as the real routine; it
! stops with a message if it is ever called.

subroutine block_load2pdm(N,P,iRoot,jRoot)
  use DMRG_Backends, only: Backend_Not_Available
  use Constants, only: Zero
  use Definitions, only: wp, iwp
  integer(kind=iwp), intent(in) :: N, iRoot, jRoot
  real(kind=wp), intent(out) :: P(*)
  call Backend_Not_Available('Block','block_load2pdm')
  P(1) = Zero
  unused_var(N)
  unused_var(iRoot)
  unused_var(jRoot)
end subroutine block_load2pdm

! Stand-in for block_load3pdm2f of the Block-DMRG interface, compiled when OpenMolcas is
! configured without BLOCK. Same argument list as the real routine; it
! stops with a message if it is ever called.

subroutine block_load3pdm2f(N,P,iRoot,jRoot,iY,iZ)
  use DMRG_Backends, only: Backend_Not_Available
  use Constants, only: Zero
  use Definitions, only: wp, iwp
  integer(kind=iwp), intent(in) :: N, iRoot, jRoot, iY, iZ
  real(kind=wp), intent(out) :: P(*)
  call Backend_Not_Available('Block','block_load3pdm2f')
  P(1) = Zero
  unused_var(N)
  unused_var(iRoot)
  unused_var(jRoot)
  unused_var(iY)
  unused_var(iZ)
end subroutine block_load3pdm2f

! Stand-in for block_tran2pdm of the Block-DMRG interface, compiled when OpenMolcas is
! configured without BLOCK. Same argument list as the real routine; it
! stops with a message if it is ever called.

subroutine block_tran2pdm(N,X,iRoot,jRoot)
  use DMRG_Backends, only: Backend_Not_Available
  use Definitions, only: wp, iwp
  integer(kind=iwp), intent(in) :: N, iRoot, jRoot
  real(kind=wp), intent(in) :: X(*)
  call Backend_Not_Available('Block','block_tran2pdm')
  unused_var(N)
  unused_var(X(1))
  unused_var(iRoot)
  unused_var(jRoot)
end subroutine block_tran2pdm

! Stand-in for block_tran3pdm of the Block-DMRG interface, compiled when OpenMolcas is
! configured without BLOCK. Same argument list as the real routine; it
! stops with a message if it is ever called.

subroutine block_tran3pdm(N,X,iRoot,jRoot)
  use DMRG_Backends, only: Backend_Not_Available
  use Definitions, only: wp, iwp
  integer(kind=iwp), intent(in) :: N, iRoot, jRoot
  real(kind=wp), intent(in) :: X(*)
  call Backend_Not_Available('Block','block_tran3pdm')
  unused_var(N)
  unused_var(X(1))
  unused_var(iRoot)
  unused_var(jRoot)
end subroutine block_tran3pdm

end module Block_Interface
