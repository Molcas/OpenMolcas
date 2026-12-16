!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!***********************************************************************

subroutine readdrt(ludrt)

use gugaci_global, only: ja, jb, jd, jj, jm, js, jt, jv, kk, no, norb_inn
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: ludrt
integer(kind=iwp) :: id, idisk, idx(2)

idisk = 0
! number of nodes
call idafile(ludrt,2,idx,2,idisk)
idisk = idx(2)
call idafile(ludrt,2,idx,1,idisk)
id = idx(1)
call idafile(ludrt,2,ja,id,idisk)
call idafile(ludrt,2,jb,id,idisk)
call idafile(ludrt,2,jm,id,idisk)
call idafile(ludrt,2,jj,4*(id+1),idisk)
call idafile(ludrt,2,kk,1+id,idisk)
no(:) = 0
call idafile(ludrt,2,no,norb_inn+2,idisk)
call idafile(ludrt,2,idx,1,idisk)
jv = idx(1)
call idafile(ludrt,2,jd,8,idisk)
call idafile(ludrt,2,jt,8,idisk)
call idafile(ludrt,2,js,8,idisk)

end subroutine readdrt
