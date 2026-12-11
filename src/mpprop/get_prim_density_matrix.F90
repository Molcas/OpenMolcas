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

subroutine Get_Prim_Density_Matrix(D,nBas,D_p,nPrim,TM)

use Index_Functions, only: iTri, nTri_Elem
use Constants, only: Zero, Half
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nBas, nPrim
real(kind=wp), intent(inout) :: D(nTri_Elem(nBas))
real(kind=wp), intent(out) :: D_p(nTri_Elem(nPrim))
real(kind=wp), intent(in) :: TM(nPrim,nBas)
integer(kind=iwp) :: i, ik, j, k, l
real(kind=wp) :: Djl, TMij, TMkl, TmpDensity

D(:) = Half*D(:)
ik = 0
do i=1,nPrim
  do k=1,i
    TmpDensity = Zero
    do j=1,nBas
      do l=1,nBas
        TMij = TM(i,j)
        TMkl = TM(k,l)
        Djl = D(iTri(j,l))
        TmpDensity = TmpDensity+TMij*TMkl*Djl
      end do
    end do
    ik = ik+1
    D_p(ik) = TmpDensity
  end do
end do

end subroutine Get_Prim_Density_Matrix
