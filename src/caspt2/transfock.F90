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

subroutine TRANSFOCK(TORB,NTORB,F,NF,IDIR)
! Purpose: given an orbital transformation array and some
! one-electron matrix in storage format as e.g. FIFA and FIMO
! transform the matrix to use the new orbital basis.

use Molcas, only: MxGAS
use Index_Functions, only: nTri_Elem
use caspt2_module, only: nAPart, nAPOrb, nIsh, nOMx, nSsh, nSym
use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: NTORB, NF, IDIR
real(kind=wp), intent(in) :: TORB(NTORB)
real(kind=wp), intent(inout) :: F(NF)
integer(kind=iwp) :: I, IJ, IJOFF, IOFF, ISYM, ITOFF, J, JJ, K, N, NB(MxGAS+2), NBLK, NO
real(kind=wp), allocatable :: FSQ(:), TMP(:), TSQ(:)

NOMX = maxval(NISH(1:NSYM)+sum(NAPORB(1:NAPART,1:NSYM),dim=1)+NSSH(1:NSYM))

call mma_allocate(FSQ,NOMX**2,LABEL='FSQ')
call mma_allocate(TSQ,NOMX**2,LABEL='TSQ')
call mma_allocate(TMP,NOMX**2,LABEL='TMP')

IJOFF = 0
ITOFF = 0
do ISYM=1,NSYM
  ! the diagonal blocks of TORB: inactive, the active partitions (RAS1,
  ! RAS2, RAS3 or the GAS spaces), secondary
  NBLK = NAPART+2
  NB(1) = NISH(ISYM)
  NB(2:NAPART+1) = NAPORB(1:NAPART,ISYM)
  NB(NBLK) = NSSH(ISYM)
  NO = sum(NB(1:NBLK))
  if (NO == 0) cycle

  ! Copy the matrices to square storage: first fill with zeroes.
  TSQ(1:NO**2) = Zero
  ! Copy each TORB block to TSQ
  IOFF = 0
  do K=1,NBLK
    N = NB(K)
    do J=1,N
      JJ = IOFF+J
      TSQ(IOFF+NO*(JJ-1)+1:IOFF+NO*(JJ-1)+N) = TORB(ITOFF+N*(J-1)+1:ITOFF+N*J)
    end do
    ITOFF = ITOFF+N**2
    IOFF = IOFF+N
  end do
  ! Now transfer the Fock matrix block to square storage:
  IJ = 0
  do I=1,NO
    do J=1,I
      IJ = IJ+1
      FSQ(J+NO*(I-1)) = F(IJOFF+IJ)
      FSQ(I+NO*(J-1)) = F(IJOFF+IJ)
    end do
  end do
  if (IDIR >= 0) then
    ! T^T F T
    ! Transform, first do FSQ*TSQ -> TMP...
    call DGEMM_('N','N',NO,NO,NO,One,FSQ,NO,TSQ,NO,Zero,TMP,NO)
    ! ... and then do TSQ(transpose)*TMP -> FSQ.
    call DGEMM_('T','N',NO,NO,NO,One,TSQ,NO,TMP,NO,Zero,FSQ,NO)
  else
    ! T F T^T
    ! Or inverse transformation
    call DGEMM_('N','T',NO,NO,NO,One,FSQ,NO,TSQ,NO,Zero,TMP,NO)
    call DGEMM_('N','N',NO,NO,NO,One,TSQ,NO,TMP,NO,Zero,FSQ,NO)
  end if
  ! Transfer FSQ values back to F, in triangular storage.
  IJ = IJOFF
  do I=1,NO
    F(IJ+1:IJ+I) = FSQ(I:I+NO*(I-1):NO)
    IJ = IJ+I
  end do
  IJOFF = IJOFF+nTri_Elem(NO)
  ! and repeat, using next symmetry block.
end do
call mma_deallocate(FSQ)
call mma_deallocate(TSQ)
call mma_deallocate(TMP)

end subroutine TRANSFOCK
