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

subroutine int_sort()

use Index_Functions, only: nTri_Elem
use gugaci_global, only: intind_abkk, intind_iaqq, intspace_abkk, LuCiInt, maxintseg, norb_dz, norb_ext, norb_frz, norb_inn, &
                         viasum_0, viasum_1, vijkk_0sum, vijkk_1sum, vint_ci
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp) :: ia, ia0, idisk, idorbint, idum(1), idx(4), intpos, intposbase, intspace, ivalue, lra, lri, lrk, numb
real(kind=wp) :: etime, stime, time
real(kind=wp), external :: c_time

idx(:) = 0
stime = c_time()

! estimate the largest block of integrals, notice we do not use symmetry here
if (norb_ext > norb_inn) then
  ! (ab|cd)
  numb = nTri_Elem(norb_ext)
  numb = nTri_Elem(numb)+norb_ext*numb
else
  ! (ii|ab)
  numb = nTri_Elem(norb_inn)
  numb = numb*nTri_Elem(norb_ext)
end if
! (ia|bc)+(ij|ka)
lra = norb_inn*nTri_Elem(norb_ext)*norb_ext+nTri_Elem(norb_inn)*norb_inn*norb_ext
if (lra > numb) numb = lra

! IFG: I believe this is more accurate
! For int_sort_ext:
numb = 0
lra = (norb_ext+1)*norb_ext*(norb_ext-1)+norb_ext*(norb_ext-1)*(norb_ext-2)*(norb_ext-3)/8
numb = max(numb,lra)
! For int_sort_inn:
lra = norb_inn*norb_inn*(norb_inn-1)+norb_inn*(norb_inn-1)*(norb_inn-2)*(norb_inn-3)/8
numb = max(numb,lra)
! For int_sort_inn_2:
lra = nTri_Elem(norb_inn-1)*(2*norb_ext+3*nTri_Elem(norb_ext-1))+norb_inn*norb_ext*(norb_ext-1)
numb = max(numb,lra)
! For int_sort_inn_1 and int_sort_3:
lra = norb_inn*norb_ext*(nTri_Elem(norb_ext-2)+2*(norb_inn+norb_ext)+nTri_Elem(norb_inn-2))
numb = max(numb,lra)

call mma_allocate(vint_ci,numb,label='vint_ci')
vint_ci(:) = Zero
numb = 0
write(u6,900)
call int_index(numb)
#ifdef MOLPRO
call intrd()
#else
call intrd_molcas()
#endif
! --------     vtint(*)-->vint_ci(*)    ------------
numb = 1
call int_sort_inn(numb)         !_ext_0  (ijkl,ijkk,iijj)
idisk = 0
call idafile(luciint,1,idx,4,idisk)
idx(1) = idisk
numb = numb-1
idum(1) = numb
call idafile(luciint,1,idum,1,idisk)
call ddafile(luciint,1,vint_ci,numb,idisk)
write(u6,902) numb
maxintseg = numb

vint_ci(:) = Zero
numb = 1
call int_sort_inn_1(numb)       !_ext_3_1  (iabc and iaqq)
call int_sort_inn_3(numb)       !_ext_1    (ijka)
idx(2) = idisk
numb = numb-1
idum(1) = numb
call idafile(luciint,1,idum,1,idisk)
call ddafile(luciint,1,vint_ci,numb,idisk)
write(u6,903) numb
if (numb > maxintseg) maxintseg = numb

! sum over iaqq
viasum_0(1:norb_inn,1:norb_ext) = Zero
viasum_1(1:norb_inn,1:norb_ext) = Zero
do lri=norb_frz+1,norb_inn
  ia0 = (lri-1)*norb_ext
  do lra=1,norb_ext
    ia = ia0+lra
    intposbase = intind_iaqq(ia)
    if (intposbase == 0) cycle
    do lrk=1,norb_dz
      idorbint = lrk*2-2
      intpos = intposbase+idorbint
      viasum_0(lri,lra) = viasum_0(lri,lra)+vint_ci(intpos)
      viasum_1(lri,lra) = viasum_1(lri,lra)+vint_ci(intpos+1)
    end do
  end do
end do

vint_ci(:) = Zero
numb = 1
call int_sort_inn_2(numb)   !_ext_2_1  (ijcc, ijab, abkk)
idx(3) = idisk
numb = numb-1
idum(1) = numb
call idafile(luciint,1,idum,1,idisk)
call ddafile(luciint,1,vint_ci,numb,idisk)
write(u6,904) numb
if (numb > maxintseg) maxintseg = numb

! sum over (abkk)
intspace = intspace_abkk(1)
intpos = intind_abkk(1)
vijkk_0sum(1:intspace) = Zero
vijkk_1sum(1:intspace) = Zero
do lrk=1,norb_dz
  do ivalue=1,intspace
    vijkk_0sum(ivalue) = vijkk_0sum(ivalue)+vint_ci(intpos)
    vijkk_1sum(ivalue) = vijkk_1sum(ivalue)+vint_ci(intpos+1)
    intpos = intpos+2
  end do
end do

vint_ci(:) = Zero
numb = 1
call int_sort_ext(numb)         !_ext_4_3_2  (abcd,abcc,aabb)
idx(4) = idisk
numb = numb-1
idum(1) = numb
call idafile(luciint,1,idum,1,idisk)
call ddafile(luciint,1,vint_ci,numb,idisk)
write(u6,905) numb
if (numb > maxintseg) maxintseg = numb

idisk = 0
call idafile(luciint,1,idx,4,idisk)

write(u6,910)
call mma_deallocate(vint_ci)

etime = c_time()
time = etime-stime
write(u6,912) time

900 format(1x,'start integral sorting',/,1x,'start reading integral file',/)
!901 format(1x,'end reading integral file',/)
902 format(1x,'number of integrals in internal space is ',i8)
903 format(1x,'number of integrals which have one or three indices in external space is ',i8)
904 format(1x,'number of integrals which have two indices in external space is ',i8)
905 format(1x,'number of integrals in external space is ',i8)
910 format(1x,/,1x,'end of integral sorting')
912 format(1x,'total wall clock time for integral sorting=',f8.2,' s',/)

end subroutine int_sort
