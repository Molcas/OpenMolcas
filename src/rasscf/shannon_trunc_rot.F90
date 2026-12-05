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
! Copyright (C) 2026, Roland Lindh                                     *
!***********************************************************************

!> CITRuncation in the Shannon orbitals: the active integrals TU (packed
!> triangle) and TUVX (packed triangle of packed pairs) are transformed with
!> U (C_new(:,j) = sum_i U(i,j) C(:,i), C1 only) and the test is repeated for
!> the rotated vector CIF (file order).

subroutine Shannon_Trunc_Rot(iState,STSYM,nConf,CIF,nAc,U,nTU,TU,nTUVX,TUVX)

use Index_Functions, only: iTri, nTri_Elem
use CI_Lib_Checks, only: CI_File_To_Basis
use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: iState, STSYM, nConf, nAc, nTU, nTUVX
real(kind=wp), intent(in) :: CIF(nConf), U(nAc,nAc), TU(nTU), TUVX(nTUVX)
integer(kind=iwp) :: p, q, r, s
real(kind=wp), allocatable :: CIB(:), F(:,:), G(:,:,:,:), G2(:,:,:,:), TUn(:), TUVXn(:)

if (nTU /= nTri_Elem(nAc)) return
call mma_allocate(F,nAc,nAc,Label='TrF')
call mma_allocate(G,nAc,nAc,nAc,nAc,Label='TrG')
call mma_allocate(G2,nAc,nAc,nAc,nAc,Label='TrG2')
do p=1,nAc
  do q=1,p
    F(p,q) = TU(iTri(p,q))
    F(q,p) = F(p,q)
  end do
end do
call DGEMM_('N','N',nAc,nAc,nAc,One,F,nAc,U,nAc,Zero,G2,nAc)
call DGEMM_('T','N',nAc,nAc,nAc,One,U,nAc,G2,nAc,Zero,F,nAc)
do p=1,nAc
  do q=1,nAc
    do r=1,nAc
      do s=1,nAc
        G(p,q,r,s) = TUVX(iTri(iTri(p,q),iTri(r,s)))
      end do
    end do
  end do
end do
! four quarter transformations
call Quarter(G,G2)
call Quarter(G2,G)
call Quarter(G,G2)
call Quarter(G2,G)
call mma_allocate(TUn,nTU,Label='TrTUn')
call mma_allocate(TUVXn,nTUVX,Label='TrTUVXn')
TUVXn(:) = Zero
do p=1,nAc
  do q=1,p
    TUn(iTri(p,q)) = F(p,q)
    do r=1,nAc
      do s=1,r
        if (iTri(p,q) >= iTri(r,s)) TUVXn(iTri(iTri(p,q),iTri(r,s))) = G(p,q,r,s)
      end do
    end do
  end do
end do
call mma_allocate(CIB,nConf,Label='TrCIB')
call CI_File_To_Basis(iState,STSYM,nConf,CIF,CIB)
call Shannon_Trunc(iState,STSYM,nConf,CIB,nTU,TUn,nTUVX,TUVXn,'Shannon orbitals ($Project.ShaOrb)')
call mma_deallocate(CIB)
call mma_deallocate(TUVXn)
call mma_deallocate(TUn)
call mma_deallocate(G2)
call mma_deallocate(G)
call mma_deallocate(F)

contains

!> B(q,r,s,p') = sum_p A(p,q,r,s) U(p,p'): transform the first index and
!> move it to the end (four calls transform all indices).
subroutine Quarter(A,B)
  real(kind=wp), intent(in) :: A(nAc,nAc**3)
  real(kind=wp), intent(out) :: B(nAc**3,nAc)
  call DGEMM_('T','N',nAc**3,nAc,nAc,One,A,nAc,U,nAc,Zero,B,nAc**3)
end subroutine Quarter

end subroutine Shannon_Trunc_Rot
