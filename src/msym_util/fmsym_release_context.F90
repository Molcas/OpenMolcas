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

subroutine fmsym_release_context(ctx)

use, intrinsic :: iso_c_binding, only: c_ptr
use Definitions, only: iwp

implicit none
type(c_ptr), intent(inout) :: ctx
integer(kind=iwp) :: ret
interface
  function cmsym_release_context(pctx,err) bind(C,name='cmsym_release_context_')
    use, intrinsic :: iso_c_binding, only: c_ptr
    use Definitions, only: MOLCAS_C_INT
    integer(kind=MOLCAS_C_INT) :: cmsym_release_context
    type(c_ptr), value :: pctx
    integer(kind=MOLCAS_C_INT) :: err
  end function cmsym_release_context
end interface

! INT cmsym_release_context(msym_context *pctx, int*err)
ret = cmsym_release_context(ctx,ret)

end subroutine fmsym_release_context
