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
! Copyright (C) 2015, Marcus Johansson                                 *
!***********************************************************************

subroutine fmsym_create_context(ctx)

use, intrinsic :: iso_c_binding, only: c_ptr
use Definitions, only: iwp

implicit none
type(c_ptr), intent(out) :: ctx
integer(kind=iwp) :: ret
interface
  subroutine cmsym_create_context(pctx,err) bind(C,name='cmsym_create_context_')
    use, intrinsic :: iso_c_binding, only: c_ptr
    use Definitions, only: MOLCAS_C_INT
    type(c_ptr), value :: pctx
    integer(kind=MOLCAS_C_INT) :: err
  end subroutine cmsym_create_context
end interface

! INT cmsym_create_context(msym_context *pctx, int *err)
call cmsym_create_context(ctx,ret)
if (ret /= 0) then
  call WarningMessage(2,'Failed to create symmetry context')
  call Abend()
end if

end subroutine fmsym_create_context
