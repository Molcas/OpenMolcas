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

subroutine CALC_SAPT_SYMM(in,jn,kn,ln,eeCoupl,eAnucB,eBnucA,AB_nuc,VNN_AB,sapt_tot,siteovlp,exCoupl,Kexch,swapAn,swapBn)
! SAPT/exchange couplings for monomers calculated with symmetry: reads the
! number of irreps, basis functions, inactive and active orbitals per irrep
! (item ExcSymm of the monomer files, written by prepsym), builds the maps from the occupied
! orbitals to the desymmetrised MO basis and calls the common core
! calc_sapt_core (in calc_sapt.F90), which computes all HP and PH terms.

use Exc_IO, only: Exc_GetI, Exc_Len, ExcSymm
use frenkel_global_vars, only: nbas_totA, nbas_totB
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: in, jn, kn, ln, swapAn, swapBn
real(kind=wp), intent(in) :: eeCoupl, eAnucB, eBnucA, AB_nuc, VNN_AB
real(kind=wp), intent(out) :: sapt_tot, siteovlp, Kexch
real(kind=wp), intent(inout) :: exCoupl
integer(kind=iwp) :: i, iac, icount, inac, iType, j, jType, k, nashta, nashtb, nishta, nishtb, nsyma, nsymb, shift
character(len=48) :: STLNE1, STLNE2
integer(kind=iwp), allocatable :: aA(:), aB(:), ASA(:), ASB(:), iA(:), iB(:), NASHa(:), NASHb(:), NBASFa(:), NBASFb(:), NISHa(:), &
                                  NISHb(:), srt_acA(:), srt_acB(:), srt_inA(:), srt_inB(:), SymInfo(:)
#ifdef _DEBUGPRINT_
logical(kind=iwp), parameter :: debug_rassi_code = .true.
#else
logical(kind=iwp), parameter :: debug_rassi_code = .false.
#endif

write(STLNE1,'(A6)') 'RASSI:'
write(STLNE2,'(A33,I5,A5,I5)') 'Calculating SAPT for states ',jn,' and ',in
call StatusLine(STLNE1,STLNE2)

! monomer files: A is always 1, B always 2 (exccoupl passes the states of A
! as in, jn and those of B as kn, ln, independent of the current monomer)
iType = 1 !A
jType = 2 !B

!=======================================================================
! number of irreps, basis functions, inactive and active orbitals
!=======================================================================
! item ExcSymm: nsym, then nbas, nish, nash for each irrep
call mma_allocate(SymInfo,Exc_Len(iType,ExcSymm,0,0),Label='SymInfo')
call Exc_GetI(iType,ExcSymm,0,0,SymInfo,size(SymInfo,kind=iwp))
nsyma = SymInfo(1)
call mma_allocate(NBASFa,nsyma)
call mma_allocate(NISHa,nsyma)
call mma_allocate(NASHa,nsyma)
do i=1,nsyma
  NBASFa(i) = SymInfo(3*i-1)
  NISHa(i) = SymInfo(3*i)
  NASHa(i) = SymInfo(3*i+1)
end do
call mma_deallocate(SymInfo)

call mma_allocate(SymInfo,Exc_Len(jType,ExcSymm,0,0),Label='SymInfo')
call Exc_GetI(jType,ExcSymm,0,0,SymInfo,size(SymInfo,kind=iwp))
nsymb = SymInfo(1)
call mma_allocate(NBASFb,nsymb)
call mma_allocate(NISHb,nsymb)
call mma_allocate(NASHb,nsymb)
do i=1,nsymb
  NBASFb(i) = SymInfo(3*i-1)
  NISHb(i) = SymInfo(3*i)
  NASHb(i) = SymInfo(3*i+1)
end do
call mma_deallocate(SymInfo)

nishta = 0
nashta = 0
nbas_totA(1) = 0
do i=1,nsyma
  nishta = nishta+nisha(i)
  nashta = nashta+nasha(i)
  nbas_totA(1) = nbas_totA(1)+NBASFa(i)
end do
if (debug_rassi_code) write(u6,'(6X,A,I2)') 'Nr of irreps A:',NSYMa
if (debug_rassi_code) write(u6,'(6X,A,I4,4X,8I4)') 'INACTIVE    ',NISHTa,(NISHa(I),I=1,NSYMa)
if (debug_rassi_code) write(u6,'(6X,A,I4,4X,8I4)') 'ACTIVE      ',NASHTa,(NASHa(I),I=1,NSYMa)
if (debug_rassi_code) write(u6,'(6X,A,I4,4X,8I4)') 'BASIS       ',nbas_totA,(NBASFa(I),I=1,NSYMa)

nishtb = 0
nashtb = 0
nbas_totB(1) = 0
do i=1,nsymb
  nishtb = nishtb+nishb(i)
  nashtb = nashtb+nashb(i)
  nbas_totB(1) = nbas_totB(1)+NBASFb(i)
end do
if (debug_rassi_code) write(u6,'(6X,A,I2)') 'Nr of irreps B:',NSYMb
if (debug_rassi_code) write(u6,'(6X,A,I4,4X,8I4)') 'INACTIVE    ',NISHTb,(NISHb(I),I=1,NSYMb)
if (debug_rassi_code) write(u6,'(6X,A,I4,4X,8I4)') 'ACTIVE      ',NASHTb,(NASHb(I),I=1,NSYMb)
if (debug_rassi_code) write(u6,'(6X,A,I4,4X,8I4)') 'BASIS       ',nbas_totB,(NBASFb(I),I=1,NSYMb)

!=======================================================================
! maps of the occupied orbitals (inactive and active per irrep)
! to the desymmetrised MO basis (ASA/ASB), and the positions of the
! inactive (srt_in) and active (srt_ac) orbitals in the occupied space
!=======================================================================
call mma_allocate(ASA,nishta+nashta)
call mma_allocate(iA,nishta)
call mma_allocate(aA,nashta)
call mma_allocate(srt_inA,nishta)
call mma_allocate(srt_acA,nashta)
icount = 1
inac = 1
iac = 1
do k=1,nsyma
  shift = 0
  do j=1,k-1
    shift = shift+NBASFa(j)
  end do
  do i=1,nisha(k)+nasha(k)
    ASA(icount) = i+shift
    if (i <= nisha(k)) then
      iA(inac) = i+shift
      inac = inac+1
    else
      aA(iac) = i+shift
      iac = iac+1
    end if
    icount = icount+1
  end do
end do
if (debug_rassi_code) write(u6,'(A,2x,100I4)') 'ASA short',ASA(:)
if (debug_rassi_code) write(u6,'(A,2x,100I4)') 'A inact',iA(:)
if (debug_rassi_code) write(u6,'(A,2x,100I4)') 'A act',aA(:)

call mma_allocate(ASB,nishtb+nashtb)
call mma_allocate(iB,nishtb)
call mma_allocate(aB,nashtb)
call mma_allocate(srt_inB,nishtb)
call mma_allocate(srt_acB,nashtb)
icount = 1
inac = 1
iac = 1
do k=1,nsymb
  shift = 0
  do j=1,k-1
    shift = shift+NBASFb(j)
  end do
  do i=1,nishb(k)+nashb(k)
    ASB(icount) = i+shift
    if (i <= nishb(k)) then
      iB(inac) = i+shift
      inac = inac+1
    else
      aB(iac) = i+shift
      iac = iac+1
    end if
    icount = icount+1
  end do
end do
if (debug_rassi_code) write(u6,'(A,2x,100I4)') 'ASB short',ASB(:)
if (debug_rassi_code) write(u6,'(A,2x,100I4)') 'B inact',iB(:)
if (debug_rassi_code) write(u6,'(A,2x,100I4)') 'B act',aB(:)

icount = 1
shift = 0
do k=1,nsymA
  if (k /= 1) shift = shift+nashA(k-1)+nishA(k-1)
  do i=1,nishA(k)
    srt_inA(icount) = i+shift
    icount = icount+1
  end do
end do
icount = 1
shift = 0
do k=1,nsymA
  if (k == 1) then
    shift = nishA(1)
  else
    shift = shift+nashA(k-1)+nishA(k)
  end if
  do i=1,nashA(k)
    srt_acA(icount) = i+shift
    icount = icount+1
  end do
end do
if (debug_rassi_code) write(u6,'(A,2x,100I4)') 'A index inact',srt_inA(:)
if (debug_rassi_code) write(u6,'(A,2x,100I4)') 'A index act',srt_acA(:)

icount = 1
shift = 0
do k=1,nsymB
  if (k /= 1) shift = shift+nashB(k-1)+NISHb(k-1)
  do i=1,nishB(k)
    srt_inB(icount) = i+shift
    icount = icount+1
  end do
end do
icount = 1
shift = 0
do k=1,nsymB
  if (k == 1) then
    shift = nishB(k)
  else
    shift = shift+nashB(k-1)+nishB(k)
  end if
  do i=1,nashB(k)
    srt_acB(icount) = i+shift
    icount = icount+1
  end do
end do
if (debug_rassi_code) write(u6,'(A,2x,100I4)') 'B index inact',srt_inB(:)
if (debug_rassi_code) write(u6,'(A,2x,100I4)') 'B index act',srt_acB(:)

!=======================================================================
! common core: the TDMs M and G of A and B are in the monomer files
! iType = 1 and jType = 2, in the full (desymmetrised) MO basis
!=======================================================================
call calc_sapt_core(in,jn,kn,ln,eeCoupl,eAnucB,eBnucA,AB_nuc,VNN_AB,sapt_tot,siteovlp,exCoupl,Kexch,swapAn,swapBn,iType,jType, &
                    nishta,nashta,nishtb,nashtb,nbas_totA(1),nbas_totB(1),ASA,ASB,srt_inA,srt_acA,srt_inB,srt_acB,'symm')

call mma_deallocate(NBASFa)
call mma_deallocate(NISHa)
call mma_deallocate(NASHa)
call mma_deallocate(NBASFb)
call mma_deallocate(NISHb)
call mma_deallocate(NASHb)
call mma_deallocate(ASA)
call mma_deallocate(ASB)
call mma_deallocate(iA)
call mma_deallocate(iB)
call mma_deallocate(aA)
call mma_deallocate(aB)
call mma_deallocate(srt_inA)
call mma_deallocate(srt_acA)
call mma_deallocate(srt_inB)
call mma_deallocate(srt_acB)

end subroutine calc_sapt_symm
