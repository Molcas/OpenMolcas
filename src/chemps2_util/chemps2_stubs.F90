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

!> CheMPS2 interface without CheMPS2 (CHEMPS2=OFF): stand-ins that stop with a message
module CheMPS2_Interface

implicit none
private

public :: CHEMPS2_DENSI_RASSCF, chemps2_load2pdm, chemps2_load3pdm, chemps2_load3pdm_all, chemps2_tran2pdm, chemps2_tran3pdm, &
          Chemps2Ctl

contains

! Stand-in for Chemps2Ctl of the CheMPS2-DMRG interface, compiled when OpenMolcas is
! configured without CHEMPS2. Same argument list as the real routine; it
! stops with a message if it is ever called.

subroutine Chemps2Ctl(W1,TUVX,IFINAL,IRST)
  use DMRG_Backends, only: Backend_Not_Available
  use Definitions, only: wp, iwp
  real(kind=wp), intent(in) :: W1(*), TUVX(*)
  integer(kind=iwp), intent(in) :: IFINAL, IRST
  call Backend_Not_Available('CheMPS2','Chemps2Ctl')
  unused_var(W1(1))
  unused_var(TUVX(1))
  unused_var(IFINAL)
  unused_var(IRST)
end subroutine Chemps2Ctl

! Stand-in for CHEMPS2_DENSI_RASSCF of the CheMPS2-DMRG interface, compiled when OpenMolcas is
! configured without CHEMPS2. Same argument list as the real routine; it
! stops with a message if it is ever called.

subroutine CHEMPS2_DENSI_RASSCF(jRoot,D,DS,PS,PA,PT)
  use DMRG_Backends, only: Backend_Not_Available
  use Constants, only: Zero
  use Definitions, only: wp, iwp
  integer(kind=iwp), intent(in) :: jRoot
  real(kind=wp), intent(out) :: D(*), DS(*), PS(*), PA(*), PT(*)
  call Backend_Not_Available('CheMPS2','CHEMPS2_DENSI_RASSCF')
  D(1) = Zero
  DS(1) = Zero
  PS(1) = Zero
  PA(1) = Zero
  PT(1) = Zero
  unused_var(jRoot)
end subroutine CHEMPS2_DENSI_RASSCF

! Stand-in for chemps2_load2pdm of the CheMPS2-DMRG interface, compiled when OpenMolcas is
! configured without CHEMPS2. Same argument list as the real routine; it
! stops with a message if it is ever called.

subroutine chemps2_load2pdm(NAC,PT,CHEMROOT,TRANS)
  use DMRG_Backends, only: Backend_Not_Available
  use Constants, only: Zero
  use Definitions, only: wp, iwp
  integer(kind=iwp), intent(in) :: NAC, CHEMROOT
  real(kind=wp), intent(out) :: PT(*)
  logical(kind=iwp), intent(in) :: TRANS
  call Backend_Not_Available('CheMPS2','chemps2_load2pdm')
  PT(1) = Zero
  unused_var(NAC)
  unused_var(CHEMROOT)
  unused_var(TRANS)
end subroutine chemps2_load2pdm

! Stand-in for chemps2_load3pdm of the CheMPS2-DMRG interface, compiled when OpenMolcas is
! configured without CHEMPS2. Same argument list as the real routine; it
! stops with a message if it is ever called.

subroutine chemps2_load3pdm(NAC,idxG3,NG3,storage,doG3,EPSA,F2,chemroot,TRANS)
  use DMRG_Backends, only: Backend_Not_Available
  use Constants, only: Zero
  use Definitions, only: wp, iwp, byte
  integer(kind=iwp), intent(in) :: NAC, NG3, chemroot
  integer(kind=byte), intent(in) :: idxG3(6,*)
  real(kind=wp), intent(inout) :: storage(*)
  logical(kind=iwp), intent(in) :: doG3, TRANS
  real(kind=wp), intent(in) :: EPSA(*)
  real(kind=wp), intent(out) :: F2(*)
  call Backend_Not_Available('CheMPS2','chemps2_load3pdm')
  F2(1) = Zero
  unused_var(NAC)
  unused_var(idxG3(1,1))
  unused_var(NG3)
  unused_var(storage(1))
  unused_var(doG3)
  unused_var(EPSA(1))
  unused_var(chemroot)
  unused_var(TRANS)
end subroutine chemps2_load3pdm

! Stand-in for chemps2_load3pdm_all of the CheMPS2-DMRG interface, compiled when OpenMolcas is
! configured without CHEMPS2. Same argument list as the real routine; it
! stops with a message if it is ever called.

subroutine chemps2_load3pdm_all(NAC,storage,chemroot,TRANS)
  use DMRG_Backends, only: Backend_Not_Available
  use Constants, only: Zero
  use Definitions, only: wp, iwp
  integer(kind=iwp), intent(in) :: NAC, chemroot
  real(kind=wp), intent(out) :: storage(*)
  logical(kind=iwp), intent(in) :: TRANS
  call Backend_Not_Available('CheMPS2','chemps2_load3pdm_all')
  storage(1) = Zero
  unused_var(NAC)
  unused_var(chemroot)
  unused_var(TRANS)
end subroutine chemps2_load3pdm_all

! Stand-in for chemps2_tran2pdm of the CheMPS2-DMRG interface, compiled when OpenMolcas is
! configured without CHEMPS2. Same argument list as the real routine; it
! stops with a message if it is ever called.

subroutine chemps2_tran2pdm(nact,xmat,chemroot)
  use DMRG_Backends, only: Backend_Not_Available
  use Definitions, only: wp, iwp
  integer(kind=iwp), intent(in) :: nact, chemroot
  real(kind=wp), intent(in) :: xmat(*)
  call Backend_Not_Available('CheMPS2','chemps2_tran2pdm')
  unused_var(nact)
  unused_var(xmat(1))
  unused_var(chemroot)
end subroutine chemps2_tran2pdm

! Stand-in for chemps2_tran3pdm of the CheMPS2-DMRG interface, compiled when OpenMolcas is
! configured without CHEMPS2. Same argument list as the real routine; it
! stops with a message if it is ever called.

subroutine chemps2_tran3pdm(nact,xmat,chemroot,tran3rdm)
  use DMRG_Backends, only: Backend_Not_Available
  use Definitions, only: wp, iwp
  integer(kind=iwp), intent(in) :: nact, chemroot
  real(kind=wp), intent(in) :: xmat(*)
  logical(kind=iwp), intent(in) :: tran3rdm
  call Backend_Not_Available('CheMPS2','chemps2_tran3pdm')
  unused_var(nact)
  unused_var(xmat(1))
  unused_var(chemroot)
  unused_var(tran3rdm)
end subroutine chemps2_tran3pdm

end module CheMPS2_Interface
