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

subroutine transden(ngsm,nsbas,denao,cno,lmo,occ,loc)
! calculate density matrix in ao basis

use BLAS_wrappers, only: dger_
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: ngsm, nsbas(ngsm), lmo, loc
real(kind=wp), intent(out) :: denao(lmo)
real(kind=wp), intent(in) :: cno(lmo), occ(loc)
integer(kind=iwp) :: i, im, nc, nc0, nc1, ni
real(kind=wp) :: val

denao(:) = Zero
!write(u6,*) 'occ',nsbas(1:ngsm)
!write(u6,'(10(1x,f8.5))') occ
nc = 1
nc0 = 0
nc1 = 1
do im=1,ngsm
  ni = nsbas(im)
  if (ni == 0) cycle
  !write(u6,*) nc,ni
  do i=1,ni
    val = occ(i+nc0)
    call dger_(ni,ni,val,cno(nc1),1,cno(nc1),1,denao(nc),ni)
    nc1 = nc1+ni
  end do
  nc0 = nc0+ni
  nc = nc+ni**2
end do

end subroutine transden
