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
! Copyright (C) 2021, Yoshio Nishimoto                                 *
!***********************************************************************

subroutine LinDepLag(BDer,SDer,SDerRHS,SCDer,nAS,nIN,iSym,iCase)
! Compute contributions that arise from the non-invariance effect
! in non-orthogonal -> orthogonal ICB rotations
! See J. Chem. Phys. 2023, 158, 174112. for details, in particular,
! Section II C 3 "Non-invariance with respect to orthogonal..."
! Both the canonical and the scaled orthonormalization are now supported, as in SBDIAG.

use Index_Functions, only: nTri_Elem
use EQSOLV, only: idSMAT
use caspt2_global, only: idBoriMat, LUSBT, LUSTD
use caspt2_module, only: HZERO, IFDORTHO, IFMSCOUP, MAXIT, THRSHN
use SC_NEVPT2, only: IDBMAT_NEVPT2
use BLAS_wrappers, only: dgemm_
use LAPACK_wrappers, only: dsyev_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nAS, nIN, iSym, iCase
real(kind=wp), intent(inout) :: BDer(nAS,nAS), SDer(nAS,nAS), SDerRHS(nAS,nAS), SCDer(nAS,nAS)
integer(kind=iwp) :: I, IDB, idS, IJ, INFO, J, NS, NSCRATCH
real(kind=wp) :: WGRONK(2)
real(kind=wp), allocatable :: B(:), EIG(:), LAG(:,:), S(:), SCA(:), SCRATCH(:), VEC(:,:), WRK(:,:)

! Diagonalize S scaled in the same way as in SBDIAG
NS = nTri_Elem(NAS)
call mma_allocate(S,NS,Label='S')
idS = idSMAT(iSym,iCase)
call DDAFILE(LUSBT,2,S,NS,idS)

call mma_allocate(VEC,NAS,NAS,Label='VEC')
call mma_allocate(EIG,NAS,Label='EIG')
call mma_allocate(SCA,NAS,Label='SCA')
do I=1,NAS
  if (IFDORTHO) then
    SCA(I) = One
  else if (S(nTri_Elem(I)) > THRSHN) then
    SCA(I) = (One+real(I,kind=wp)*3.0e-6_wp)/sqrt(S(nTri_Elem(I)))
  else
    SCA(I) = Zero
  end if
end do
IJ = 0
do J=1,NAS
  VEC(1:J,J) = S(IJ+1:IJ+J)*SCA(1:J)*SCA(J)
  IJ = IJ+J
end do
call mma_deallocate(S)
INFO = 0
call dsyev_('V','L',NAS,VEC,NAS,EIG,WGRONK,-1,INFO)
NSCRATCH = int(WGRONK(1),kind=iwp)
call mma_allocate(SCRATCH,NSCRATCH,Label='SCRATCH')
call dsyev_('V','U',NAS,VEC,NAS,EIG,SCRATCH,NSCRATCH,INFO)
call mma_deallocate(SCRATCH)

! The first nAS-nIN eigenvectors are the removed (dependent) ones.
! VEC = SCA^{-1} * U couples with the densities.
do I=1,NAS
  if (SCA(I) /= Zero) VEC(I,:) = VEC(I,:)/SCA(I)
end do

! SDerRHS and SCDer are not needed after they are used here. SS is stored in SDerRHS, and SCDer is reused for B and the rotations.
call mma_allocate(LAG,NAS,NAS,Label='LAG')
call mma_allocate(WRK,NAS,NAS,Label='WRK')
! SS = VEC^T * SDerRHS^T * VEC. Its dep-indep block times the dep eigenvalue is the RHS part of the residual.
call DGEMM_('T','N',NAS,NAS,NAS,One,SDerRHS,NAS,VEC,NAS,Zero,WRK,NAS)
call DGEMM_('T','N',NAS,NAS,NAS,One,VEC,NAS,WRK,NAS,Zero,SDerRHS,NAS)
! SCDer has the RHS of the other states (MS coupling) and the coupling of H0 with the lower cases (MAXIT /= 0).
! We need SC = VEC^T * SCDer^T * VEC. SCDer^T * VEC is computed here in WRK.
if (IFMSCOUP .or. (MAXIT /= 0)) then
  call DGEMM_('T','N',NAS,NAS,NAS,One,SCDer,NAS,VEC,NAS,Zero,WRK,NAS)
else
  WRK(:,:) = Zero
end if

call mma_allocate(B,NS,Label='B')
if ((HZERO == 'DYALL') .and. ((iCase == 1) .or. (iCase == 4))) then
  IDB = IDBMAT_NEVPT2(ISYM,ICASE,1)
  call DDAFILE(LUSBT,2,B,NS,IDB)
else
  IDB = IDBoriMat(ISYM,ICASE)
  call DDAFILE(LUSTD,2,B,NS,IDB)
end if
call SQUARE(B,SCDer,1,NAS,NAS)
call mma_deallocate(B)

! WRK = WRK + 2 * B * D * (SCA^{-1}*U), the B part of the residual. D * (SCA^{-1}*U) is computed in LAG.
call DGEMM_('T','N',NAS,NAS,NAS,One,BDER,NAS,VEC,NAS,Zero,LAG,NAS)
call DGEMM_('N','N',NAS,NAS,NAS,Two,SCDer,NAS,LAG,NAS,One,WRK,NAS)
! VEC = SCA * U couples with the residual and the derivative of S
do I=1,NAS
  VEC(I,:) = VEC(I,:)*SCA(I)**2
end do
call DGEMM_('T','N',NAS,NAS,NAS,One,VEC,NAS,WRK,NAS,Zero,LAG,NAS)

! Rotations between the dependent (I) and independent (J) vectors
SCDer(:,:) = Zero
do J=nAS-nIN+1,nAS
  do I=1,nAS-nIN
    SCDer(I,J) = (LAG(I,J)+EIG(I)*SDerRHS(I,J))/(EIG(J)-EIG(I))
  end do
end do

!! orthogonal -> non-orthogonal
!! Finalize Eq. (62)
call DGEMM_('N','N',NAS,NAS,NAS,One,VEC,NAS,SCDer,NAS,Zero,WRK,NAS)
call DGEMM_('N','T',NAS,NAS,NAS,One,WRK,NAS,VEC,NAS,One,SDER,NAS)

! Derivative of the scale factors, which depend on the diagonal elements of S
if (.not. IFDORTHO) then
  do J=nAS-nIN+1,nAS
    SCDer(1:nAS-nIN,J) = SCDer(1:nAS-nIN,J)*EIG(J)
  end do
  call DGEMM_('N','T',NAS,NAS,NAS,One,SCDer,NAS,VEC,NAS,Zero,WRK,NAS)
  do I=1,NAS
    if (SCA(I) /= Zero) SDER(I,I) = SDER(I,I)-sum(VEC(I,1:nAS-nIN)*WRK(1:nAS-nIN,I))/(One+real(I,kind=wp)*3.0e-6_wp)**2
  end do
end if

call mma_deallocate(SCA)
call mma_deallocate(LAG)
call mma_deallocate(WRK)
call mma_deallocate(EIG)
call mma_deallocate(VEC)

end subroutine LinDepLag
