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

function K_COE(JBL,JBR,IDDL,IDDR)

use Definitions, only: iwp

implicit none
integer(kind=iwp) :: k_coe
integer(kind=iwp), intent(in) :: jbl, jbr, iddl, iddr
integer(kind=iwp) :: idl, idr

K_COE = 0
IDL = IDDL-1
IDR = IDDR-1
if ((IDL == 3) .and. (IDR == 3)) K_COE = 200
if ((IDL == 1) .and. (IDR == 1) .and. (JBR-JBL == -1)) K_COE = -1
if ((IDL == 1) .and. (IDR == 1) .and. (JBR-JBL == 1)) K_COE = 100
if ((IDL == 2) .and. (IDR == 2) .and. (JBR-JBL == 1)) K_COE = -1
if ((IDL == 2) .and. (IDR == 2) .and. (JBR-JBL == -1)) K_COE = 100
if ((IDL == 2) .and. (IDR == 1)) K_COE = JBR
if ((IDL == 1) .and. (IDR == 2)) K_COE = -JBR-2

end function K_COE
