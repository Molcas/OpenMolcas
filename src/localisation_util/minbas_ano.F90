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
! Copyright (C) 2026, Arta Safari                                      *
!***********************************************************************

subroutine MinBas_ANO(iZ,nMB)
! Number of s, p, d, f contracted functions in the ANO-RCC-MB minimal
! basis for nuclear charge iZ (from basis_library/basis.tbl).

use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: iZ
integer(kind=iwp), intent(out) :: nMB(0:3)
character(len=12) :: Txt

nMB(:) = 0
select case (iZ)
  case (:0)
    ! ghost atom / no nucleus: no reference functions
  case (1:2)
    nMB(:) = [1,0,0,0]
  case (3:10)
    nMB(:) = [2,1,0,0]
  case (11:18)
    nMB(:) = [3,2,0,0]
  case (19:20)
    nMB(:) = [4,3,0,0]
  case (21:36)
    nMB(:) = [4,3,1,0]
  case (37:38)
    nMB(:) = [5,4,1,0]
  case (39:54)
    nMB(:) = [5,4,2,0]
  case (55:56)
    nMB(:) = [6,5,2,0]
  case (57:86)
    nMB(:) = [6,5,3,1]
  case (87:88)
    nMB(:) = [7,6,3,1]
  case (89:96)
    nMB(:) = [7,6,4,2]
  case default
    write(Txt,'(A,I4)') 'Z =',iZ
    call SysAbendMsg('MinBas_ANO','No ANO-RCC-MB definition for element',Txt)
end select

end subroutine MinBas_ANO
