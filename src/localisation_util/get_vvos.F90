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

subroutine Get_VVOs(CMOVir,nBas,nVir,nOcc,nVVO)
! Purpose: rotate the virtual orbitals into valence virtual orbitals
!          (VVOs) followed by the remaining ("hard") virtual orbitals,
!          W.D. Derricotte, F.A. Evangelista, JCTC 13, 5984 (2017):
!
!             S(a,rho) = <phi_a|IAO_rho>  = (IAO_Proj*CMOVir)^T
!             S = U sigma V^T
!             CMOVir <- CMOVir*U
!
!          The first nVVO = nIAO-nOcc columns of U span the part of the
!          IAO space outside the occupied space (singular values 1), the
!          remaining columns span the part of the virtual space that has
!          no overlap with the IAOs (singular values 0).
!          IAO_Setup must have been called with the nOcc occupied orbitals.

use Localisation_globals, only: IAO_Proj
use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: nBas, nVir, nOcc
real(kind=wp), intent(inout) :: CMOVir(nBas,nVir)
integer(kind=iwp), intent(out) :: nVVO
integer(kind=iwp) :: nIAO
real(kind=wp) :: DevMax, SNext
real(kind=wp), allocatable :: SVal(:), SVir(:,:), U(:,:), VT(:,:), X(:,:)
real(kind=wp), parameter :: Tol = 1.0e-6_wp
character(len=*), parameter :: SecNam = 'Get_VVOs'

nIAO = size(IAO_Proj,1,kind=iwp)
nVVO = nIAO-nOcc
if (nVVO > nVir) call SysAbendMsg(SecNam,'Fewer virtual orbitals than valence virtual orbitals',' ')
if (nVVO < 1) then
  write(u6,'(/,1X,A)') 'No valence virtual orbitals: nothing to localise.'
  return
end if

! Overlap of the virtual orbitals with the orthonormal IAOs.
call mma_allocate(X,nIAO,nVir,label='IAOxCVir')
call DGEMM_('N','N',nIAO,nVir,nBas,One,IAO_Proj,nIAO,CMOVir,nBas,Zero,X,nIAO)
call mma_allocate(SVir,nVir,nIAO,label='SVir')
SVir(:,:) = transpose(X)
call mma_deallocate(X)

! SVD (singular values in descending order).
call mma_allocate(U,nVir,nVir,label='U')
call mma_allocate(VT,nIAO,nIAO,label='VT')
call mma_allocate(SVal,min(nVir,nIAO),label='SVal')
call Full_SVD(nVir,nIAO,SVir,U,VT,SVal)
call mma_deallocate(SVir)
call mma_deallocate(VT)

write(u6,'(/,1X,A)') 'Valence virtual orbitals (VVOs), ref. W.D. Derricotte, F.A. Evangelista, JCTC 13, 5984 (2017)'
write(u6,'(1X,A,I6)') 'Number of IAOs                 :',nIAO
write(u6,'(1X,A,I6)') 'Number of virtual orbitals     :',nVir
write(u6,'(1X,A,I6)') 'Number of VVOs                 :',nVVO
SNext = Zero
if (nVVO < size(SVal,kind=iwp)) SNext = SVal(nVVO+1)
write(u6,'(1X,A,2ES12.4)') 'Smallest VVO / largest non-VVO singular value:',SVal(nVVO),SNext
DevMax = max(One-SVal(nVVO),SNext)
if (DevMax > Tol) write(u6,'(1X,A)') 'WARNING: the valence virtual space is not cleanly separated from the remaining virtuals.'
call mma_deallocate(SVal)

! Rotate the virtual orbitals: CMOVir <- CMOVir*U.
call mma_allocate(X,nBas,nVir,label='CMOVir')
call DGEMM_('N','N',nBas,nVir,nVir,One,CMOVir,nBas,U,nVir,Zero,X,nBas)
CMOVir(:,:) = X(:,:)
call mma_deallocate(X)
call mma_deallocate(U)

end subroutine Get_VVOs
