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

subroutine fmsym_find_symmetry(ctx)

use, intrinsic :: iso_c_binding, only: c_ptr
use Definitions, only: iwp, u6

implicit none
type(c_ptr), intent(inout) :: ctx
integer(kind=iwp) :: ret
character(len=6) :: PGName

interface
  subroutine cmsym_find_symmetry(pctx,pgname,err) bind(C,name='cmsym_find_symmetry_')
    use, intrinsic :: iso_c_binding, only: c_char, c_ptr
    use Definitions, only: MOLCAS_C_INT
    type(c_ptr), value :: pctx
    character(kind=c_char) :: pgname(6)
    integer(kind=MOLCAS_C_INT) :: err
  end subroutine cmsym_find_symmetry
end interface

! INT cmsym_find_symmetry(msym_context *pctx, char pgname[6], int *err)
call cmsym_find_symmetry(ctx,PGName,ret)
if (ret /= 0) then
  call WarningMessage(2,'Failed to find symmetry')
  call fmsym_release_context(ctx)
  call Abend()
end if
write(u6,*) 'Found Point Group:'
write(u6,*) PGName

end subroutine fmsym_find_symmetry
