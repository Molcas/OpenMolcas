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

subroutine dmrg_dim_change_mclr(orbspc,ndim,iflag)
! Dimension of an array over the active orbitals, for the DMRG
! interface of MCLR. Only the first symmetry is used for iflag > 0.
!
! orbspc(8) in:  number of orbitals per symmetry
! ndim      out: iflag 0: sum(orbspc); 1: n**2; 2: n**4; 3: n(n+1)/2;
!                4: n**2(n**2+1)/2, with n = orbspc(1)
! iflag     in:  which dimension (0..4); any other value is a user error

use Index_Functions, only: nTri_Elem
use Definitions, only: iwp, u6

implicit none
integer(kind=iwp), intent(in) :: orbspc(8), iflag
integer(kind=iwp), intent(out) :: ndim

select case (iflag)
  case (0)
    ndim = sum(orbspc(:))
  case (1)
    ndim = orbspc(1)**2
  case (2)
    ndim = orbspc(1)**4
  case (3)
    ndim = nTri_Elem(orbspc(1))
  case (4)
    ndim = nTri_Elem(orbspc(1)**2)
  case default
    ndim = 0
    write(u6,*) 'dmrg_dim_change_mclr: unknown iflag ',iflag
    call Quit_OnUserError()
end select

end subroutine dmrg_dim_change_mclr
