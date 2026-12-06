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
!
! This Subroutine reads in the coordinates to keep in from the file 'in.00N.xyz'

subroutine DxRdIn(pcoo,PIN,natom)

use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: PIN, natom
real(kind=wp), intent(out) :: pcoo(PIN,natom*3)
integer(kind=iwp) :: filenum, i, j, mn, p
character(len=180) :: InLine
character(len=80) :: filename
real(kind=wp), allocatable :: S(:), SqrtM(:), UMat(:,:), VMat(:,:)
integer(kind=iwp), external :: IsFreeUnit
character(len=180), external :: Get_Ln

filenum = 81
do p=1,PIN
  pcoo(p,:) = Zero
  write(filename,'(A,I3.3,A)') 'in.',p,'.xyz'
  filenum = IsFreeUnit(filenum)
  call Molcas_Open(filenum,filename)
  do i=1,natom
    InLine = Get_Ln(filenum)
    call UpCase(InLine)
    do j=1,3
      call Get_F(j,pcoo(p,3*(i-1)+j),1)
    end do
  end do
  close(filenum)
end do

! Orthonormalize the vectors in mass-weighted coordinates

call mma_Allocate(SqrtM,natom)
call GetMassDx(SqrtM,natom)
do i=1,natom
  SqrtM(i) = sqrt(SqrtM(i))
  j = 3*(i-1)+1
  pcoo(:,j:j+2) = pcoo(:,j:j+2)*SqrtM(i)
end do
mn = min(PIN,3*natom)
call mma_Allocate(UMat,PIN,mn)
call mma_Allocate(VMat,mn,3*natom)
call mma_Allocate(S,mn)
call large_svd(PIN,3*natom,pcoo,UMat,VMat,S)
call dgemm_('N','N',PIN,3*natom,mn,One,UMat,PIN,VMat,mn,Zero,pcoo,PIN)
do i=1,natom
  j = 3*(i-1)+1
  pcoo(:,j:j+2) = pcoo(:,j:j+2)/SqrtM(i)
end do
call mma_deAllocate(UMat)
call mma_deAllocate(VMat)
call mma_deAllocate(S)
call mma_deAllocate(SqrtM)

end subroutine DxRdIn
