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

subroutine PREP_SAPT()

use Index_Functions, only: nTri_Elem
use Exc_IO, only: Exc_GetR, Exc_Len, ExcCMO
use frenkel_global_vars, only: CHOAA, CHOAB, CHOBA, CHOBB, E1_AB, E2_BA, Epot1_MO, Epot2_MO, nbas_totA, nbas_totAB, nbas_totB, &
                               nvec, SMO
use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp) :: dimx, i, iAddr, iAux, iBsseAux(2), iFile, j, k, LuCho, nb, nb2, nData
real(kind=wp) :: rdimx(1)
logical(kind=iwp) :: Found
character(len=8) :: AuxName
real(kind=wp), allocatable :: cho_array(:), CMOa(:,:), CMOa_full(:,:), CMOaT(:,:), CMOb(:,:), CMOb_full(:,:), CMObT(:,:), E1(:,:), &
                              E2(:,:), Epot1(:), Epot1_mtx(:,:), Epot2(:), Epot2_mtx(:,:), intermAA(:,:), intermAB(:,:), &
                              intermBA(:,:), intermBB(:,:), SAO(:), SAO_BA_mtx(:,:), SAO_mtx(:,:)
#ifdef _DEBUGPRINT_
logical(kind=iwp), parameter :: debug_rassi_code = .true.
#else
logical(kind=iwp), parameter :: debug_rassi_code = .false.
#endif
integer(kind=iwp), external :: isFreeUnit

! check that everything needed for P1EX/KCOUL is there
! Exciton SAO  : AUXRFIL1, SEWARD of the first dimer run (keyword EXOE)
! Nuc Potential: AUXRFIL1 and AUXRFIL2 (dimer runs with bsse=1 and bsse=2)
! CMOs         : monomer files EXCMON1/2, RASSI of the monomers with P1EX or KCOUL
call NameRun('AUXRFIL1')
call Qpg_dArray('Exciton SAO',Found,nData)
call NameRun('#Pop')
if (.not. Found) then
  write(u6,*) ' prep_sapt: Exciton SAO not found on AUXRFIL1.'
  write(u6,*) ' Add the keyword EXOE to SEWARD of both dimer runs (bsse=1 and bsse=2).'
  call Abend()
end if
do iFile=1,2
  if (Exc_Len(iFile,ExcCMO,0,0) /= nbas_totAB(1)**2) then
    write(u6,*) ' prep_sapt: the CMOs of monomer',iFile,' are missing.'
    write(u6,*) ' They are written by RASSI of the monomers with the keyword P1EX or KCOUL.'
    call Abend()
  end if
end do

! Cholesky vectors in the MO bases of the monomers, global arrays CHOAA, CHOBB,
! CHOBA, CHOAB (nBas,nBas,nVec). Word-addressable file EXCCHO, written by
! Exc_Cho_TrDens earlier in this RASSI run: word 1 dimX = nBas^2*nVec (as real),
! then the blocks AA, BB, BA, AB of length dimX each (vector by vector)
LuCho = isFreeUnit(10)
call DaName_WA(LuCho,'EXCCHO')
iAddr = 0
call dDaFile(LuCho,2,rdimx,1,iAddr)
dimx = int(rdimx(1),kind=iwp)
nvec = dimx/(nbas_totAB(1)*nbas_totAB(1))
if ((nvec < 1) .or. (nvec*nbas_totAB(1)**2 /= dimx)) then
  write(u6,*) ' prep_sapt: wrong length of the MO Cholesky vectors in EXCCHO:',dimx,nbas_totAB(1)
  call Abend()
end if
nb2 = nbas_totAB(1)**2
call mma_allocate(cho_array,dimx,Label='cho_array')
call mma_allocate(CHOAA,nbas_totAB(1),nbas_totAB(1),nvec,Label='CHOAA')
call mma_allocate(CHOBB,nbas_totAB(1),nbas_totAB(1),nvec,Label='CHOBB')
call mma_allocate(CHOBA,nbas_totAB(1),nbas_totAB(1),nvec,Label='CHOBA')
call mma_allocate(CHOAB,nbas_totAB(1),nbas_totAB(1),nvec,Label='CHOAB')
call dDaFile(LuCho,2,cho_array,dimx,iAddr)
do k=1,nvec
  CHOAA(:,:,k) = reshape(cho_array((k-1)*nb2+1:k*nb2),[nbas_totAB(1),nbas_totAB(1)])
end do
call dDaFile(LuCho,2,cho_array,dimx,iAddr)
do k=1,nvec
  CHOBB(:,:,k) = reshape(cho_array((k-1)*nb2+1:k*nb2),[nbas_totAB(1),nbas_totAB(1)])
end do
call dDaFile(LuCho,2,cho_array,dimx,iAddr)
do k=1,nvec
  CHOBA(:,:,k) = reshape(cho_array((k-1)*nb2+1:k*nb2),[nbas_totAB(1),nbas_totAB(1)])
end do
call dDaFile(LuCho,2,cho_array,dimx,iAddr)
do k=1,nvec
  CHOAB(:,:,k) = reshape(cho_array((k-1)*nb2+1:k*nb2),[nbas_totAB(1),nbas_totAB(1)])
end do
call DaClos(LuCho)
call mma_deallocate(cho_array)

! get CMOs for trafos A
call mma_allocate(CMOa_full,nbas_totAB(1),nbas_totAB(1))
call mma_allocate(CMOa,nbas_totA(1),nbas_totA(1))
call mma_allocate(CMOaT,nbas_totA(1),nbas_totA(1))
! stored row by row (CMOa_full(i,:) for i = 1, 2, ...)
call Exc_GetR(1,ExcCMO,0,0,CMOa_full,nbas_totAB(1)**2)
CMOa_full(:,:) = transpose(CMOa_full)
! fill CMO in monomer basis
do i=1,nbas_totA(1)
  do j=1,nbas_totA(1)
    CMOa(i,j) = CMOa_full(i,j)
  end do
end do
! transpose it
do i=1,nbas_totA(1)
  do j=1,nbas_totA(1)
    CMOaT(j,i) = CMOa(i,j)
  end do
end do

! get CMOs for trafos B
call mma_allocate(CMOb_full,nbas_totAB(1),nbas_totAB(1))
call mma_allocate(CMOb,nbas_totB(1),nbas_totB(1))
call mma_allocate(CMObT,nbas_totB(1),nbas_totB(1))
call Exc_GetR(2,ExcCMO,0,0,CMOb_full,nbas_totAB(1)**2)
CMOb_full(:,:) = transpose(CMOb_full)
! fill CMO in monomer basis
do i=1,nbas_totB(1)
  do j=1,nbas_totB(1)
    CMOb(i,j) = CMOb_full(i+nbas_totA(1),j+nbas_totA(1))
  end do
end do
! transpose it
do i=1,nbas_totB(1)
  do j=1,nbas_totB(1)
    CMObT(j,i) = CMOb(i,j)
  end do
end do

! SAO
nb = nTri_Elem(nbas_totAB(1))
call mma_allocate(SAO,nb)
call mma_allocate(SAO_mtx,nbas_totAB(1),nbas_totAB(1))
call NameRun('AUXRFIL1')
call Get_dArray('Exciton SAO',SAO,nb)
call NameRun('#Pop')
call square(SAO,SAO_mtx,1,nbas_totAB(1),nbas_totAB(1))
call mma_deallocate(SAO)

! trafo to obtain SMO
call mma_allocate(SMO,nbas_totB(1),nbas_totA(1))
call mma_allocate(SAO_BA_mtx,nbas_totB(1),nbas_totA(1))
call mma_allocate(intermBA,nbas_totB(1),nbas_totA(1))
call mma_allocate(intermAB,nbas_totA(1),nbas_totB(1))

do i=1,nbas_totB(1)
  do j=1,nbas_totA(1)
    SAO_BA_mtx(i,j) = SAO_mtx(i+nbas_totA(1),j)
  end do
end do

! trafo
intermBA(:,:) = Zero
if (debug_rassi_code) write(u6,*) 'nbas_totB(1)',nbas_totB(1)
if (debug_rassi_code) write(u6,*) 'nbas_totA(1)',nbas_totA(1)
! CMO_T(B)*<B|SAO|A>
call dgemm_('N','N',nbas_totB(1),nbas_totA(1),nbas_totB(1),One,CMObT,nbas_totB(1),SAO_BA_mtx,nbas_totB(1),Zero,intermBA, &
            nbas_totB(1))

! (CMO_T(B)*<B|SAO|A>)*CMO(A)
call dgemm_('N','N',nbas_totB(1),nbas_totA(1),nbas_totA(1),One,intermBA,nbas_totB(1),CMOa,nbas_totA(1),Zero,SMO,nbas_totB(1))

! potential terms
! Epot1 = <|V_B|> from the dimer run with bsse=1 (A ghost),
! Epot2 = <|V_A|> from the dimer run with bsse=2 (B ghost);
! the two dimer runs (AUXRFIL1, AUXRFIL2) may come in either order
call mma_allocate(Epot1,nb)
call mma_allocate(Epot2,nb)
call mma_allocate(Epot1_mtx,nbas_totAB(1),nbas_totAB(1))
call mma_allocate(Epot2_mtx,nbas_totAB(1),nbas_totAB(1))
iBsseAux(:) = 0
do iAux=1,2
  write(AuxName,'(A,I1)') 'AUXRFIL',iAux
  call NameRun(AuxName)
  call Qpg_iScalar('nBsse',Found)
  if (Found) call Get_iScalar('nBsse',iBsseAux(iAux))
  if (iBsseAux(iAux) == 1) then
    call Get_dArray('Nuc Potential',Epot1,nb)
  else if (iBsseAux(iAux) == 2) then
    call Get_dArray('Nuc Potential',Epot2,nb)
  end if
  call NameRun('#Pop')
end do
if ((minval(iBsseAux) < 1) .or. (maxval(iBsseAux) > 2) .or. (iBsseAux(1) == iBsseAux(2))) then
  write(u6,*) ' prep_sapt: AUXRFIL1 and AUXRFIL2 must come from the dimer runs'
  write(u6,*) ' with bsse=1 and bsse=2 (in either order); found bsse =',iBsseAux(:)
  call Abend()
end if
call square(Epot1,Epot1_mtx,1,nbas_totAB(1),nbas_totAB(1))
call square(Epot2,Epot2_mtx,1,nbas_totAB(1),nbas_totAB(1))
call mma_deallocate(Epot1)
call mma_deallocate(Epot2)

! E1_AB, E2_BA
call mma_allocate(E1,nbas_totA(1),nbas_totB(1))
call mma_allocate(E2,nbas_totB(1),nbas_totA(1))
! create mixed basis Epots and transform them
E1(:,:) = Zero
! fill <A|VB|B>
do i=1,nbas_totA(1)
  do j=1,nbas_totB(1)
    E1(i,j) = Epot1_mtx(i,j+nbas_totA(1))
  end do
end do
E2(:,:) = Zero
! fill <B|VA|A>
do i=1,nbas_totB(1)
  do j=1,nbas_totA(1)
    E2(i,j) = Epot2_mtx(i+nbas_totA(1),j)
  end do
end do

call mma_allocate(E1_AB,nbas_totA(1),nbas_totB(1))
call mma_allocate(E2_BA,nbas_totB(1),nbas_totA(1))

! transform these terms into the MO basis
intermAB(:,:) = Zero
! transform Epot1 with CMOA
! CMO_T*Epot1 = (CMOa_T*<A|VB|B>)
call dgemm_('N','N',nbas_totA(1),nbas_totB(1),nbas_totA(1),One,CMOaT,nbas_totA(1),E1,nbas_totA(1),Zero,intermAB,nbas_totA(1))

! (CMO_T*Epot1)*CMO_ = (CMOa_T*<A|VB|B>)*CMOb
call dgemm_('N','N',nbas_totA(1),nbas_totB(1),nbas_totB(1),One,intermAB,nbas_totA(1),CMOb,nbas_totB(1),Zero,E1_AB,nbas_totA(1))

intermBA(:,:) = Zero
! transform Epot2 with CMOB
! CMO_T*Epot1 = (CMOb_T*<B|VA|A>)
call dgemm_('N','N',nbas_totB(1),nbas_totA(1),nbas_totB(1),One,CMObT,nbas_totB(1),E2,nbas_totB(1),Zero,intermBA,nbas_totB(1))

! (CMO_T*Epot1)*CMO_ = (CMOb_T*<B|VA|A>)*CMOa
call dgemm_('N','N',nbas_totB(1),nbas_totA(1),nbas_totA(1),One,intermBA,nbas_totB(1),CMOa,nbas_totA(1),Zero,E2_BA,nbas_totB(1))

call mma_deallocate(E1)
call mma_deallocate(E2)

! now the <A||A> and  <B||B> terms
! E1_AA and E2_BB
call mma_allocate(E1,nbas_totA(1),nbas_totA(1))
call mma_allocate(E2,nbas_totB(1),nbas_totB(1))
! epot2 = <B|Va|B> -> shift, epot1 = <A|Vb|A> -> no shift
do i=1,nbas_totA(1)
  do j=1,nbas_totA(1)
    E1(i,j) = Epot1_mtx(i,j)
  end do
end do

do i=1,nbas_totB(1)
  do j=1,nbas_totB(1)
    E2(i,j) = Epot2_mtx(i+nbas_totA(1),j+nbas_totA(1))
  end do
end do

call mma_allocate(Epot1_MO,nbas_totA(1),nbas_totA(1))
call mma_allocate(Epot2_MO,nbas_totB(1),nbas_totB(1))
call mma_allocate(intermAA,nbas_totA(1),nbas_totA(1))

Epot1_MO(:,:) = Zero
Epot2_MO(:,:) = Zero
! transform Epot1 with CMOA
! CMO_T*Epot1
call dgemm_('N','N',nbas_totA(1),nbas_totA(1),nbas_totA(1),One,CMOaT,nbas_totA(1),E1,nbas_totA(1),Zero,intermAA,nbas_totA(1))

! (CMO_T*Epot1)*CMO_
call dgemm_('N','N',nbas_totA(1),nbas_totA(1),nbas_totA(1),One,intermAA,nbas_totA(1),CMOa,nbas_totA(1),Zero,Epot1_MO,nbas_totA(1))

call mma_allocate(intermBB,nbas_totB(1),nbas_totB(1))
intermBB(:,:) = Zero
! transform Epot2 with CMOB
! CMO_T*Epot1
call dgemm_('N','N',nbas_totB(1),nbas_totB(1),nbas_totB(1),One,CMObT,nbas_totB(1),E2,nbas_totB(1),Zero,intermBB,nbas_totB(1))

! (CMO_T*Epot1)*CMO_
call dgemm_('N','N',nbas_totB(1),nbas_totB(1),nbas_totB(1),One,intermBB,nbas_totB(1),CMOb,nbas_totB(1),Zero,Epot2_MO,nbas_totB(1))
call mma_deallocate(intermAA)
call mma_deallocate(intermBB)
call mma_deallocate(E1)
call mma_deallocate(E2)
call mma_deallocate(intermBA)
call mma_deallocate(intermAB)
call mma_deallocate(SAO_mtx)
call mma_deallocate(SAO_BA_mtx)
call mma_deallocate(CMOa_full)
call mma_deallocate(CMOa)
call mma_deallocate(CMOaT)
call mma_deallocate(CMOb_full)
call mma_deallocate(CMOb)
call mma_deallocate(CMObT)
call mma_deallocate(Epot1_mtx)
call mma_deallocate(Epot2_mtx)

end subroutine PREP_SAPT
