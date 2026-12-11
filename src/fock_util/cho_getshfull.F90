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
! Copyright (C) Francesco Aquilante                                    *
!               2021, Roland Lindh                                     *
!***********************************************************************

subroutine CHO_GetShFull(LabJ,lLabJ,JNUM,JSYM,IREDC,ChoV,SvShp,mmShl,iShp_rs,mmShl_tot)

use Symmetry_Info, only: Mul
use Cholesky, only: iBasSh, iiBstR, IndRed, IndRSh, iRS2F, iShlSO, iSOShl, nDimRS, nnBstR
use Cholesky_Structures, only: L_Full_Type
#ifdef _OPENMP
use omp_lib, only: omp_get_max_threads, omp_get_thread_num
#endif
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp

#include "intent.fh"

implicit none
integer(kind=iwp), intent(in) :: lLabJ, JNUM, JSYM, IREDC, mmShl, mmShl_tot, iShp_rs(mmShl_tot)
real(kind=wp), intent(in) :: LabJ(lLabJ)
type(L_Full_Type), intent(_OUT_) :: ChoV
real(kind=wp), intent(out) :: SvShp(mmShl,2)
integer(kind=iwp) :: i1, iag, ias, iaSg, iaSh, ibg, ibs, ibSg, ibSh, iLoc, iRab, iShp, iSyma, iSymb, iThr, jRab, JVEC, kLabJ, &
                     kRab, nThr
real(kind=wp), allocatable :: SvM(:,:), SvT(:,:)
integer(kind=iwp), external :: cho_isao

!*********************************************************
!
! From Reduced sets to full storage
! ---------------------------------
!
!  L{a,b,J} ---> L(a,J,b)
!
!*********************************************************

iLoc = 3 ! use scratch location in reduced index arrays

! ChoV%A0 is not zeroed here: Allocate_DT(L_Full) zeroes it, and for a given reduced set
! (and JNUM) every call writes the same elements, so the rest stays zero when ChoV is reused.
SvShp(:,:) = Zero

! Vectors are independent (each writes its own A3(:,JVEC,:) elements); SvShp(:,1) is the
! max over vectors of the per-vector shell-pair norms, accumulated per thread in SvM. SvT and SvM
! are per-thread scratch (column iThr), allocated before the parallel region (mma_allocate is not
! thread safe).
nThr = 1
#ifdef _OPENMP
nThr = omp_get_max_threads()
#endif
call mma_allocate(SvT,[1,mmShl],[0,nThr-1],Label='SvT')
call mma_allocate(SvM,[1,mmShl],[0,nThr-1],Label='SvM')
!$omp parallel default(shared) private(JVEC,jRab,kLabJ,kRab,iRab,iShp,iag,ibg,iaSh,ibSh,iaSg,ibSg,iSyma,iSymb,i1,ias,ibs,iThr)
iThr = 0
#ifdef _OPENMP
iThr = omp_get_thread_num()
#endif
SvM(:,iThr) = Zero
!$omp do schedule(static)
do JVEC=1,JNUM

  kLabJ = (JVEC-1)*nDimRS(jSym,IREDC)
  SvT(:,iThr) = Zero

  do jRab=1,nnBstR(jSym,iLoc)

    kRab = iiBstr(jSym,iLoc)+jRab
    iRab = IndRed(kRab,iLoc) ! addr in 1st red set
    iShp = IndRSh(iRab) ! shell pair to which it belongs
    iag = iRS2F(1,iRab) ! global address
    ibg = iRS2F(2,iRab)
    iaSh = iSOShl(iag) ! shell to which it belongs
    ibSh = iSOShl(ibg)
    iaSg = iShlSO(iag) ! index of SO within its shell
    ibSg = iShlSO(ibg)
    iSyma = cho_isao(iag) ! symmetry block
    iSymb = Mul(jSym,iSyma) ! iSyma >= iSymb
    ias = iaSg-iBasSh(iSyma,iaSh) ! addr within its shell
    ibs = ibSg-iBasSh(iSymb,ibSh)
    kLabJ = kLabJ+1

    if (JSYM == 1) then
      ! iaSh >= ibSh, sym(a) = sym(b): store both L(a,J,b) and L(b,J,a)
      ChoV%SPB(iSyma,iShp_rs(iShp),1)%A3(ias,JVEC,ibs) = LabJ(kLabJ)
      i1 = 1
      if (ibSh /= iaSh) i1 = 2
      ChoV%SPB(iSyma,iShp_rs(iShp),i1)%A3(ibs,JVEC,ias) = LabJ(kLabJ)
    else
      i1 = 1
      if (iaSh < ibSh) i1 = 2
      ChoV%SPB(iSyma,iShp_rs(iShp),i1)%A3(ias,JVEC,ibs) = LabJ(kLabJ)
    end if

    SvT(iShp_rs(iShp),iThr) = SvT(iShp_rs(iShp),iThr)+LabJ(kLabJ)**2

  end do

  SvM(:,iThr) = max(SvM(:,iThr),SvT(:,iThr)) ! Maximize over vectors

end do
!$omp end do
!$omp critical (GetShFull_SvShp)
SvShp(:,1) = max(SvShp(:,1),SvM(:,iThr))
!$omp end critical (GetShFull_SvShp)
!$omp end parallel
call mma_deallocate(SvT)
call mma_deallocate(SvM)

end subroutine CHO_GetShFull
