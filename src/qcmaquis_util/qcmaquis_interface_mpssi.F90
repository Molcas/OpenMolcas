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
! Stand-in for the QCMaquis module qcmaquis_interface_mpssi, compiled when
! OpenMolcas is configured without DMRG (QCMaquis).

#include "compiler_features.h"
#ifndef _DMRG_

#include "macros.fh"

module qcmaquis_interface_mpssi

use iso_c_binding, only: c_double
use DMRG_Backends, only: Backend_Not_Available
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
private

public :: qcmaquis_mpssi_get_onetdm_spin, qcmaquis_mpssi_init, qcmaquis_mpssi_overlap, qcmaquis_mpssi_rotate, &
          qcmaquis_mpssi_transform

contains

subroutine qcmaquis_mpssi_get_onetdm_spin(bra_name,bra_state,ket_name,ket_state,tdmaa,tdmbb,size_)
  character(len=*), intent(in) :: bra_name, ket_name
  integer(kind=iwp), intent(in) :: bra_state, ket_state, size_
  real(kind=wp), intent(out) :: tdmaa(*), tdmbb(*)
  call Backend_Not_Available('QCMaquis','qcmaquis_mpssi_get_onetdm_spin')
  tdmaa(1) = Zero
  tdmbb(1) = Zero
  unused_var(_str(bra_name))
  unused_var(_str(ket_name))
  unused_var(bra_state)
  unused_var(ket_state)
  unused_var(size_)
end subroutine qcmaquis_mpssi_get_onetdm_spin

subroutine qcmaquis_mpssi_init(project_names,states,nstates,n_projects)
  character(len=*), intent(in) :: project_names(*)
  integer(kind=iwp), intent(in) :: n_projects, states(*), nstates(n_projects)
  call Backend_Not_Available('QCMaquis','qcmaquis_mpssi_init')
  unused_var(_str(project_names(1)))
  unused_var(states(1))
  unused_var(nstates)
end subroutine qcmaquis_mpssi_init

function qcmaquis_mpssi_overlap(bra_name,bra_state,ket_name,ket_state,su2u1) result(res)
  character(len=*), intent(in) :: bra_name, ket_name
  integer(kind=iwp), intent(in) :: bra_state, ket_state
  logical(kind=iwp), intent(in) :: su2u1
  real(kind=c_double) :: res
  call Backend_Not_Available('QCMaquis','qcmaquis_mpssi_overlap')
  res = Zero
  unused_var(_str(bra_name))
  unused_var(_str(ket_name))
  unused_var(bra_state)
  unused_var(ket_state)
  unused_var(su2u1)
end function qcmaquis_mpssi_overlap

subroutine qcmaquis_mpssi_rotate(pname,state,t,t_size,scale_inactive,Ms)
  character(len=*), intent(in) :: pname
  integer(kind=iwp), intent(in) :: state, t_size, Ms
  real(kind=wp), intent(in) :: t(*), scale_inactive
  call Backend_Not_Available('QCMaquis','qcmaquis_mpssi_rotate')
  unused_var(_str(pname))
  unused_var(state)
  unused_var(t(1))
  unused_var(t_size)
  unused_var(scale_inactive)
  unused_var(Ms)
end subroutine qcmaquis_mpssi_rotate

subroutine qcmaquis_mpssi_transform(pname,state,Ms)
  character(len=*), intent(in) :: pname
  integer(kind=iwp), intent(in) :: state
  integer(kind=iwp), intent(in), optional :: Ms
  call Backend_Not_Available('QCMaquis','qcmaquis_mpssi_transform')
  unused_var(_str(pname))
  unused_var(state)
  if (present(Ms)) return
end subroutine qcmaquis_mpssi_transform

end module qcmaquis_interface_mpssi

#elif ! defined (EMPTY_FILES)

! Some compilers do not like empty files
#include "macros.fh"
dummy_empty_procedure(qcmaquis_interface_mpssi)

#endif
