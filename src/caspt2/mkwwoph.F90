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

subroutine MKWWOPH(IVEC,JVEC,OP0)
! Given the coefficients for two excitation operators, available in
! vectors numbered IVEC and JVEC on file, use the blocks for
! excitation case BJAI, i.e. cases 12 and 13, to express the
! product (Op in IVEC conjugated)(Op in JVEC) as a zero-body
! operator, i.e. a scalar factor, in the CASSCF space.
! Formula used:
!  (W1(ij,ab) conj)*(W2(kl,cd)) = dik*djl*dac*dbd
! the same for both cases 10 and 11.

use EQSOLV, only: HOnDisk, MODVEC
use caspt2_module, only: NASUP, NINDEP, NISUP, NSYM
use Schur_Solver, only: Schur_H_Handle, Schur_H_WW_Dot
#ifdef _MOLCAS_MPP_
use Para_Info, only: Is_Real_Par
#endif
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: IVEC, JVEC
real(kind=wp), intent(inout) :: OP0
integer(kind=iwp) :: ICASE, IIEND, IISTA, ISCT, ISYM, lg_V1, lg_V2, MDVEC, NAS, NCOL, NIS, NOFF, NSCT
logical(kind=iwp) :: Par
real(kind=wp), allocatable :: W1(:), W2(:)
real(kind=wp), external :: DDot_

Par = .false.
#ifdef _MOLCAS_MPP_
Par = Is_Real_Par()
#endif
! Loop over cases
do ICASE=12,13
  ! Loop over symmetry ISYM
  do ISYM=1,NSYM
    NAS = NASUP(ISYM,ICASE)
    NIS = NISUP(ISYM,ICASE)
    if (NINDEP(ISYM,ICASE) == 0) cycle
    if ((.not. HOnDisk) .and. Par) then
      ! Case H kept in memory only (HDIRect), parallel run: this runs on the master process only (TRDTMP), so the
      ! term was formed beforehand by all processes (Schur_H_WW_Prepare)
      OP0 = OP0+Schur_H_WW_Dot(ISYM,ICASE)
      cycle
    else if (.not. HOnDisk) then
      ! Case H kept in memory only (HDIRect): the same sections of the blocks in memory (PCOLLVEC did not copy them
      ! to LUSOLV)
      MDVEC = MODVEC(ISYM,ICASE)
      call mma_allocate(W1,NAS*NIS,Label='W1')
      call mma_allocate(W2,NAS*NIS,Label='W2')
      lg_V1 = Schur_H_Handle(ISYM,ICASE,IVEC)
      lg_V2 = Schur_H_Handle(ISYM,ICASE,JVEC)
      W1(:) = Zero
      W2(:) = Zero
      if (lg_V1 /= 0) call RHS_GET(NAS,NIS,lg_V1,W1)
      if (lg_V2 /= 0) call RHS_GET(NAS,NIS,lg_V2,W2)
      do IISTA=1,NIS,MDVEC
        IIEND = min(IISTA-1+MDVEC,NIS)
        NSCT = NAS*(1+IIEND-IISTA)
        NOFF = NAS*(IISTA-1)
        OP0 = OP0+DDOT_(NSCT,W1(NOFF+1:),1,W2(NOFF+1:),1)
      end do
      call mma_deallocate(W1)
      call mma_deallocate(W2)
      cycle
    end if
    ! Allocate space for one section of excitation amplitudes:
    MDVEC = MODVEC(ISYM,ICASE)
    call mma_allocate(W1,NAS*MDVEC,Label='W1')
    call mma_allocate(W2,NAS*MDVEC,Label='W2')
    ! Sectioning loop added:
    ISCT = 0
    do IISTA=1,NIS,MDVEC
      ISCT = ISCT+1
      IIEND = min(IISTA-1+MDVEC,NIS)
      NCOL = 1+IIEND-IISTA
      NSCT = NAS*NCOL
      call RDSCTC(ISCT,ISYM,ICASE,IVEC,W1,NAS*MDVEC)
      call RDSCTC(ISCT,ISYM,ICASE,JVEC,W2,NAS*MDVEC)
      ! Pick up a symmetry block of W1 and W2
      OP0 = OP0+DDOT_(NSCT,W1,1,W2,1)
    end do
    call mma_deallocate(W1)
    call mma_deallocate(W2)
  end do
  ! End of loop over cases.
end do

end subroutine MKWWOPH
