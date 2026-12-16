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

subroutine unpackk_ic_3(i,vint,ndimvi,Vic)
! this routine vint(j,k,l) = <i,j|k,l>
! for given i from incore (reduced) expanded block Vic
! ie. symp=symq=symr=syms
!
! i      - value of pivot index (I)
! vint   - array of integrals (O)
! ndimvi - (norb(symi)) (I)
! Vic    - incore expanded block of integrals (I)

use Index_Functions, only: iTri, nTri_Elem
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: i, ndimvi
real(kind=wp), intent(out) :: vint(ndimvi,ndimvi,ndimvi)
real(kind=wp), intent(in) :: Vic(nTri_Elem(nTri_Elem(ndimvi)))
integer(kind=iwp) :: ik, ikjl, j, jl, k, l

do k=1,ndimvi

  ! def ik
  ik = iTri(i,k)

  jl = 0
  do j=1,ndimvi
    do l=1,j

      ! def jl
      jl = jl+1

      ! def ikjl
      ikjl = iTri(ik,jl)

      vint(j,k,l) = Vic(ikjl)
      vint(l,k,j) = Vic(ikjl)

    end do
  end do
end do

end subroutine unpackk_ic_3
