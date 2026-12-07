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
! Stand-in for the QCMaquis module qcmaquis_interface_utility_routines,
! compiled when OpenMolcas is configured without DMRG (QCMaquis).

#include "compiler_features.h"
#ifndef _DMRG_

#include "macros.fh"

module qcmaquis_interface_utility_routines

use DMRG_Backends, only: Backend_Not_Available
use Definitions, only: wp, iwp

implicit none
private

public :: fiedlerorder_length, file_name_generator, find_qcmaquis_keyword, lower_to_upper, pretty_print_util, print_dmrg_info, &
          qcmaquis_interface_fcidump, str

contains

function fiedlerorder_length(L) result(res)
  integer(kind=iwp), intent(in) :: L
  integer(kind=iwp) :: res
  call Backend_Not_Available('QCMaquis','fiedlerorder_length')
  res = 0
  unused_var(L)
end function fiedlerorder_length

subroutine file_name_generator(iroot,prototype_name,suffix,generated_name)
  integer(kind=iwp), intent(in) :: iroot
  character(len=*), intent(in) :: prototype_name, suffix
  character(len=2300), intent(inout) :: generated_name
  call Backend_Not_Available('QCMaquis','file_name_generator')
  unused_var(iroot)
  unused_var(_str(prototype_name))
  unused_var(_str(suffix))
  unused_var(generated_name)
end subroutine file_name_generator

subroutine find_qcmaquis_keyword(input_string,strdim,keyword,location)
  character(len=500), intent(in) :: input_string(*), keyword
  integer(kind=iwp), intent(in) :: strdim
  integer(kind=iwp), intent(inout) :: location
  call Backend_Not_Available('QCMaquis','find_qcmaquis_keyword')
  unused_var(input_string(1))
  unused_var(strdim)
  unused_var(keyword)
  unused_var(location)
end subroutine find_qcmaquis_keyword

subroutine lower_to_upper(str)
  character(len=*), intent(inout) :: str
  call Backend_Not_Available('QCMaquis','lower_to_upper')
  unused_var(_str(str))
end subroutine lower_to_upper

subroutine pretty_print_util(AMATRX,ROWLOW,ROWHI,COLLOW,COLHI,ROWDIM,COLDIM,NCTL,LUPRI)
  integer(kind=iwp), intent(in) :: ROWLOW, ROWHI, COLLOW, COLHI, ROWDIM, COLDIM, NCTL, LUPRI
  real(kind=wp), intent(in) :: AMATRX(ROWDIM,COLDIM)
  call Backend_Not_Available('QCMaquis','pretty_print_util')
  unused_var(AMATRX)
  unused_var(ROWLOW)
  unused_var(ROWHI)
  unused_var(COLLOW)
  unused_var(COLHI)
  unused_var(NCTL)
  unused_var(LUPRI)
end subroutine pretty_print_util

subroutine print_dmrg_info(lupri,fmt2,switch,start_guess,nroots,thre)
  integer(kind=iwp), intent(in) :: lupri, switch, nroots
  character(len=8), intent(in) :: fmt2
  character(len=100), intent(inout) :: start_guess
  real(kind=wp), intent(in) :: thre
  call Backend_Not_Available('QCMaquis','print_dmrg_info')
  unused_var(lupri)
  unused_var(fmt2)
  unused_var(switch)
  unused_var(start_guess)
  unused_var(nroots)
  unused_var(thre)
end subroutine print_dmrg_info

subroutine qcmaquis_interface_fcidump(oneint,twoint,corenergy)
  real(kind=wp), intent(in) :: oneint(*), twoint(*), corenergy
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_fcidump')
  unused_var(oneint(1))
  unused_var(twoint(1))
  unused_var(corenergy)
end subroutine qcmaquis_interface_fcidump

function str(k)
  integer(kind=iwp), intent(in) :: k
  character(len=30) :: str
  write(str,'(I0)') k
end function str

end module qcmaquis_interface_utility_routines

#elif ! defined (EMPTY_FILES)

! Some compilers do not like empty files
#include "macros.fh"
dummy_empty_procedure(qcmaquis_interface_utility_routines)

#endif
