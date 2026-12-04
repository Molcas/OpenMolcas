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

subroutine IAO_Setup(CMO,nBas,nOcc,nAtoms,nBas_per_Atom,nBas_Start,BName)
! Purpose: construct the intrinsic atomic orbitals (IAOs) of
!          G. Knizia, J. Chem. Theory Comput. 9, 4834 (2013)
!          and store the projection matrix
!             IAO_Proj = A^T S   (nIAO x nBas),
!          where A holds the symmetrically orthonormalised IAOs in the AO
!          basis, such that IAO_Proj*C gives the expansion coefficients
!          of the orbitals C in the orthonormal IAO basis.
!
!          The reference minimal basis is ANO-RCC-MB. It is not computed
!          separately: for ANO-type basis sets the minimal basis consists
!          of the leading contracted functions of each shell of the main
!          basis, i.e. the minimal basis is a subset of the main basis
!          (B2 is a subset of B1 in the notation of Knizia). Then
!          S12 = S(:,min), S2 = S(min,min), and P12 = S^-1 S12 is
!          simply the embedding of the minimal functions into the main basis.
!
!          The occupied reference space is spanned by the first nOcc
!          columns of CMO (frozen + orbitals to localise for IBOs, only the
!          frozen orbitals for LIVVOs).
!
! Note:    symmetry is not supported (nSym = 1 assumed by the caller).

use Localisation_globals, only: IAO_Proj, nIAO_per_Atom, nIAO_Start, Occ, Ovlp
use Molcas, only: LenIn
use BLAS_wrappers, only: dgemm_
use LAPACK_wrappers, only: dposv_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two, Half
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: nBas, nOcc, nAtoms, nBas_per_Atom(nAtoms), nBas_Start(nAtoms)
real(kind=wp), intent(in) :: CMO(nBas,nOcc)
character(len=LenIn+8), intent(in) :: BName(nBas)
integer(kind=iwp) :: i, iAt, info, j, nMin
real(kind=wp) :: Dev, DevMax, Pop, Q
integer(kind=iwp), allocatable :: iMin(:)
real(kind=wp), allocatable :: A(:,:), Ct(:,:), Mat(:,:), Occ_Pop(:), SC(:,:), SMin(:,:), Tmp(:,:), Y1(:,:), Y2(:,:)
integer(kind=iwp), parameter :: nPass = 2 ! orthonormalisation passes (as for PAOs)
character(len=*), parameter :: SecNam = 'IAO_Setup'

! Select the minimal-basis functions (ANO-RCC-MB) from the main basis.
! --------------------------------------------------------------------

call mma_allocate(iMin,nBas,label='iMin')
call mma_allocate(nIAO_per_Atom,nAtoms,label='nIAO_per_Atom')
call mma_allocate(nIAO_Start,nAtoms,label='nIAO_Start')
call Get_MinBas(nBas,nAtoms,nBas_per_Atom,nBas_Start,BName,iMin,nMin,nIAO_per_Atom)
nIAO_Start(1) = 1
do iAt=2,nAtoms
  nIAO_Start(iAt) = nIAO_Start(iAt-1)+nIAO_per_Atom(iAt-1)
end do

write(u6,'(/,1X,A)') 'Intrinsic atomic orbitals (IAOs), ref. G. Knizia, JCTC 9, 4834 (2013)'
write(u6,'(1X,A)') 'Reference minimal basis: ANO-RCC-MB (leading contractions of the ANO basis)'
write(u6,'(1X,A,I6)') 'Number of IAOs                 :',nMin
write(u6,'(1X,A,I6)') 'Occupied reference orbitals    :',nOcc
if (nOcc > nMin) call SysAbendMsg(SecNam,'More occupied reference orbitals than IAOs',' ')

! Overlap blocks: SMin = S(:,min), S2 = S(min,min).
! -------------------------------------------------

call mma_allocate(SMin,nBas,nMin,label='SMin')
do j=1,nMin
  SMin(:,j) = Ovlp(:,iMin(j))
end do

! Ct_min = S2^-1 S21 C   (nMin x nOcc), by Cholesky solve
call mma_allocate(Mat,nMin,nMin,label='S2')
do j=1,nMin
  Mat(:,j) = SMin(iMin(1:nMin),j)
end do
call mma_allocate(Y1,nMin,nOcc,label='CtMin')
call DGEMM_('T','N',nMin,nOcc,nBas,One,SMin,nBas,CMO,nBas,Zero,Y1,nMin)
call dposv_('U',nMin,nOcc,Mat,nMin,Y1,nMin,info)
if (info /= 0) call SysAbendMsg(SecNam,'Minimal-basis overlap matrix is not positive definite',' ')
call mma_deallocate(Mat)

! Ct = P12 Ct_min (embedding into the main basis), then Lowdin
! orthonormalise: Ct <- Ct (Ct^T S Ct)^-1/2.
call mma_allocate(Ct,nBas,nOcc,label='Ct')
Ct(:,:) = Zero
do j=1,nMin
  Ct(iMin(j),:) = Y1(j,:)
end do
call mma_deallocate(Y1)
call Ortho_Orb(Ct,Ovlp,nBas,nOcc,nPass,.false.)

! A = P12 + 2 C C^T S Ct Ct^T S P12 - C C^T S P12 - Ct Ct^T S P12
!   = P12 + C (2 (C^T S Ct) Y2 - Y1) - Ct Y2,
! with Y1 = C^T S P12 = C^T SMin and Y2 = Ct^T SMin.
call mma_allocate(Y1,nOcc,nMin,label='Y1')
call mma_allocate(Y2,nOcc,nMin,label='Y2')
call DGEMM_('T','N',nOcc,nMin,nBas,One,CMO,nBas,SMin,nBas,Zero,Y1,nOcc)
call DGEMM_('T','N',nOcc,nMin,nBas,One,Ct,nBas,SMin,nBas,Zero,Y2,nOcc)
call mma_allocate(SC,nBas,nOcc,label='SC')
call DGEMM_('N','N',nBas,nOcc,nBas,One,Ovlp,nBas,Ct,nBas,Zero,SC,nBas)
call mma_allocate(Mat,nOcc,nOcc,label='CSCt')
call DGEMM_('T','N',nOcc,nOcc,nBas,One,CMO,nBas,SC,nBas,Zero,Mat,nOcc)
call mma_deallocate(SC)
call DGEMM_('N','N',nOcc,nMin,nOcc,Two,Mat,nOcc,Y2,nOcc,-One,Y1,nOcc)
call mma_deallocate(Mat)
call mma_allocate(A,nBas,nMin,label='IAO')
A(:,:) = Zero
do j=1,nMin
  A(iMin(j),j) = One
end do
call DGEMM_('N','N',nBas,nMin,nOcc,One,CMO,nBas,Y1,nOcc,One,A,nBas)
call DGEMM_('N','N',nBas,nMin,nOcc,-One,Ct,nBas,Y2,nOcc,One,A,nBas)
call mma_deallocate(Y1)
call mma_deallocate(Y2)
call mma_deallocate(Ct)
call mma_deallocate(SMin)

! Symmetric orthonormalisation of the IAOs.
call Ortho_Orb(A,Ovlp,nBas,nMin,nPass,.false.)

! Projector onto orthonormal IAOs: IAO_Proj = A^T S.
call mma_allocate(IAO_Proj,nMin,nBas,label='IAO_Proj')
call DGEMM_('T','N',nMin,nBas,nBas,One,A,nBas,Ovlp,nBas,Zero,IAO_Proj,nMin)
call mma_deallocate(A)

! Check that the occupied reference orbitals are spanned by the IAOs and
! compute IAO partial charges from the occupied reference orbitals.
! ----------------------------------------------------------------------

call mma_allocate(Tmp,nMin,nOcc,label='IAOxC')
call DGEMM_('N','N',nMin,nOcc,nBas,One,IAO_Proj,nMin,CMO,nBas,Zero,Tmp,nMin)
DevMax = Zero
do i=1,nOcc
  Dev = abs(One-dot_product(Tmp(:,i),Tmp(:,i)))
  DevMax = max(DevMax,Dev)
end do
write(u6,'(1X,A,ES12.4)') 'Max. deviation of |P_IAO C|^2 from 1 (occupied reference orbitals):',DevMax
if (DevMax > 1.0e-6_wp) write(u6,'(1X,A)') 'WARNING: the occupied reference orbitals are not fully spanned by the IAOs.'

call mma_allocate(Occ_Pop,nOcc,label='Occ_Pop')
Occ_Pop(:) = Occ(1:nOcc)
if (sum(Occ_Pop) > Half) then
  write(u6,'(/,1X,A)') 'IAO populations of the occupied reference orbitals (weighted with occupation numbers)'
  write(u6,'(1X,A)') '  Atom        nIAO      Population'
  Q = Zero
  do iAt=1,nAtoms
    Pop = Zero
    do i=1,nOcc
      do j=nIAO_Start(iAt),nIAO_Start(iAt)+nIAO_per_Atom(iAt)-1
        Pop = Pop+Occ_Pop(i)*Tmp(j,i)**2
      end do
    end do
    Q = Q+Pop
    if (nBas_per_Atom(iAt) > 0) write(u6,'(3X,A,1X,I6,F16.6)') BName(nBas_Start(iAt))(1:LenIn),nIAO_per_Atom(iAt),Pop
  end do
  write(u6,'(3X,A,7X,F16.6,/)') 'Total ',Q
end if
call mma_deallocate(Occ_Pop)
call mma_deallocate(Tmp)
call mma_deallocate(iMin)

end subroutine IAO_Setup
