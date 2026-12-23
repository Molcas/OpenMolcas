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
! Copyright (C) 1996, Anders Bernhardsson                              *
!***********************************************************************

subroutine Precaaa_Pre(ActInt)
! ActInt(a,b,c,d) = (ab|cd) for all active orbitals a, b, c, d, with the
! active orbitals in symmetry order (index nA(iSym)+iAsh). Used by Precaaa.

use Index_Functions, only: iTri
use MCLR_Data, only: Int2
use input_mclr, only: ntAsh
use Definitions, only: wp, iwp

implicit none
real(kind=wp), intent(out) :: ActInt(ntAsh,ntAsh,ntAsh,ntAsh)
integer(kind=iwp) :: iA, iB, iC, iD

do iD=1,ntAsh
  do iC=1,ntAsh
    do iB=1,ntAsh
      do iA=1,ntAsh
        ActInt(iA,iB,iC,iD) = Int2(iTri(iTri(iA,iB),iTri(iC,iD)))
      end do
    end do
  end do
end do

end subroutine Precaaa_Pre
