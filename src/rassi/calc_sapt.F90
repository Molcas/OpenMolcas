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
! Copyright (C) 2024-2026, Andy Kaiser                                 *
!***********************************************************************

subroutine CALC_SAPT(in,jn,kn,ln,eeCoupl,eAnucB,eBnucA,AB_nuc,VNN_AB,sapt_tot,siteovlp,exCoupl,Kexch,swapAn,swapBn)
! SAPT/exchange couplings without symmetry: reads the dimensions of A and B
! (item ExcShell of the monomer files), sets the identity index maps and calls
! the common core.

use Exc_IO, only: Exc_GetR, ExcShell
use RASSI_aux, only: IPGLOB
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: in, jn, kn, ln, swapAn, swapBn
real(kind=wp), intent(in) :: eeCoupl, eAnucB, eBnucA, AB_nuc, VNN_AB
real(kind=wp), intent(out) :: sapt_tot, siteovlp, Kexch
real(kind=wp), intent(inout) :: exCoupl
integer(kind=iwp) :: dima, dimb, i, iType, jType, nAshA, nAshB, nIshA, nIshB
character(len=48) :: STLNE1, STLNE2
integer(kind=iwp), allocatable :: mapA(:), mapB(:), srtAcA(:), srtAcB(:), srtInA(:), srtInB(:)
real(kind=wp), allocatable :: shellA(:), shellB(:)

write(STLNE1,'(A6)') 'RASSI:'
write(STLNE2,'(A33,I5,A5,I5)') 'Calculating SAPT for states ',jn,' and ',in
call StatusLine(STLNE1,STLNE2)

! A is always monomer file 1, B always 2
iType = 1
jType = 2

! number of inactive and active orbitals of A and B
call mma_allocate(shellA,2)
call Exc_GetR(iType,ExcShell,0,0,shellA,2)
call mma_allocate(shellB,2)
call Exc_GetR(jType,ExcShell,0,0,shellB,2)
nIshA = int(shellA(1),kind=iwp)
nAshA = int(shellA(2),kind=iwp)
nIshB = int(shellB(1),kind=iwp)
nAshB = int(shellB(2),kind=iwp)

dima = nIshA+nAshA
dimb = nIshB+nAshB
if (IPGLOB >= 3) then
  write(u6,*) 'dimA',dima
  write(u6,*) 'dimB',dimb
end if

! identity maps: occupied orbital p of A (B) is MO p, inactive first, then active
call mma_allocate(mapA,dima,Label='mapA')
call mma_allocate(mapB,dimb,Label='mapB')
call mma_allocate(srtInA,nIshA,Label='srtInA')
call mma_allocate(srtAcA,nAshA,Label='srtAcA')
call mma_allocate(srtInB,nIshB,Label='srtInB')
call mma_allocate(srtAcB,nAshB,Label='srtAcB')
do i=1,dima
  mapA(i) = i
end do
do i=1,dimb
  mapB(i) = i
end do
do i=1,nIshA
  srtInA(i) = i
end do
do i=1,nAshA
  srtAcA(i) = nIshA+i
end do
do i=1,nIshB
  srtInB(i) = i
end do
do i=1,nAshB
  srtAcB(i) = nIshB+i
end do

call calc_sapt_core(in,jn,kn,ln,eeCoupl,eAnucB,eBnucA,AB_nuc,VNN_AB,sapt_tot,siteovlp,exCoupl,Kexch,swapAn,swapBn,iType,jType, &
                    nIshA,nAshA,nIshB,nAshB,dima,dimb,mapA,mapB,srtInA,srtAcA,srtInB,srtAcB,'C1')

call mma_deallocate(mapA)
call mma_deallocate(mapB)
call mma_deallocate(srtInA)
call mma_deallocate(srtAcA)
call mma_deallocate(srtInB)
call mma_deallocate(srtAcB)
call mma_deallocate(shellA)
call mma_deallocate(shellB)

end subroutine CALC_SAPT
