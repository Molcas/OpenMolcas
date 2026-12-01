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
! Copyright (C) 2026, Yoshio Nishimoto                                 *
!***********************************************************************

subroutine MKBNEVAC_E4(nAshT,NLEV,Gact)

use Index_Functions, only: nTri_Elem
use caspt2_global, only: LUSBT
use caspt2_module, only: NINDEP, NSYM, NTUV
use fake_GA, only: Allocate_GA_Array, Deallocate_GA_Array, GA_Arrays
use NEVPT2_E4, only: NEVPT2_E4_Ydelta_Free
use SC_NEVPT2, only: IDBMAT_NEVPT2
#ifdef _MOLCAS_MPP_
use Index_Functions, only: iTri
use Para_Info, only: Is_Real_Par
use GA_Wrapper, only: DBL_MB, GA_NodeId
use Definitions, only: u6
#endif
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nAshT, NLEV
real(kind=wp), intent(in) :: Gact(nAshT,nAshT,nAshT,nAshT)
integer(kind=iwp) :: ICASE1, ICASE4, idisk, iOffA(8), iOffC(8), ISYM, lg_BA, lg_BC, NASA, NASC, NBA, NBAT, NBC, NBCT
#ifdef _MOLCAS_MPP_
integer(kind=iwp) :: IHIA, IHIC, ii, ILOA, ILOC, JHIA, JHIC, jj, JLOA, JLOC, LDA, LDC, lg_BASQ, lg_BCSQ, MA, MC, MYRANK
#endif
logical(kind=iwp) :: DoSym(8)
real(kind=wp), allocatable :: BA(:), BC(:)

ICASE1 = 1
ICASE4 = 4

NBAT = 0
NBCT = 0
do ISYM=1,NSYM
  iOffA(ISYM) = NBAT
  iOffC(ISYM) = NBCT
  NBAT = NBAT+nTri_Elem(NTUV(ISYM))
  NBCT = NBCT+nTri_Elem(NTUV(ISYM))
  ! blocks with independent functions and a nonzero size
  DoSym(ISYM) = ((NINDEP(ISYM,ICASE1) /= 0) .or. (NINDEP(ISYM,ICASE4) /= 0)) .and. (NTUV(ISYM) > 0)
end do
! Nothing to build without such a block.
if (.not. any(DoSym(1:NSYM))) then
  call NEVPT2_E4_Ydelta_Free()
  return
end if

call mma_allocate(BA,max(1,NBAT),Label='BA')
call mma_allocate(BC,max(1,NBCT),Label='BC')
BA(:) = Zero
BC(:) = Zero

! Read the computed E3 contributions
do ISYM=1,NSYM
  if (.not. DoSym(ISYM)) cycle
  NBA = nTri_Elem(NTUV(ISYM))
  idisk = IDBMAT_NEVPT2(iSym,iCase1,1)
  call DDAFILE(LUSBT,2,BA(iOffA(ISYM)+1),NBA,IDISK)
  idisk = IDBMAT_NEVPT2(iSym,iCase4,1)
  call DDAFILE(LUSBT,2,BC(iOffC(ISYM)+1),NBA,IDISK)
end do

! Now, compute the E4 contributions (to be precise, the terms that contain the X-vector)
call MKNEVE4(NLEV,NBAT,NBCT,Gact,BA,BC,iOffA,iOffC)
! The Delta tensors are not needed beyond MKNEVE4, so they are freed before the write-back copies.
call NEVPT2_E4_Ydelta_Free()

# ifdef _MOLCAS_MPP_
if (is_real_par()) then
  call GADGOP(BA,NBAT,'+')
  call GADGOP(BC,NBCT,'+')
end if
# endif

! write on the disk by symmetry
do ISYM=1,NSYM
  if (.not. DoSym(ISYM)) cycle
  NASA = NTUV(ISYM)
  NASC = NTUV(ISYM)
  NBA = nTri_Elem(NASA)
  NBC = nTri_Elem(NASC)

  idisk = IDBMAT_NEVPT2(iSym,iCase1,1)
  call DDAFILE(LUSBT,1,BA(iOffA(ISYM)+1),NBA,IDISK)
  idisk = IDBMAT_NEVPT2(iSym,iCase4,1)
  call DDAFILE(LUSBT,1,BC(iOffC(ISYM)+1),NBC,IDISK)

  lg_BA = Allocate_GA_Array(NBA,'BA')
  lg_BC = Allocate_GA_Array(NBC,'BC')
  GA_Arrays(lg_BA)%A(1:NBA) = BA(iOffA(ISYM)+1:iOffA(ISYM)+NBA)
  GA_Arrays(lg_BC)%A(1:NBC) = BC(iOffC(ISYM)+1:iOffC(ISYM)+NBC)

# ifdef _MOLCAS_MPP_
  if (IS_REAL_PAR()) then
    MYRANK = GA_NODEID()
    ! Put the partial contribution to the squared matrix
    call PSBMAT_GETMEM('BA',lg_BASQ,NASA)
    call GA_DISTRIBUTION(LG_BASQ,MYRANK,ILOA,IHIA,JLOA,JHIA)
    if ((JLOA /= 0) .and. (JHIA-JLOA+1 /= NASA)) then
      write(u6,*) 'MKBA: MISMATCH IN RANGE OF THE SUPERINDICES'
      call ABEND()
    end if
    if ((ILOA > 0) .and. (JLOA > 0)) then
      call GA_ACCESS(LG_BASQ,ILOA,IHIA,JLOA,JHIA,MA,LDA)
      do ii=iloa,ihia
        do jj=jloa,jhia
          DBL_MB(MA+ii-iloa+LDA*(jj-jloa)) = DBL_MB(MA+ii-iloa+LDA*(jj-jloa))+GA_Arrays(lg_BA)%A(iTri(ii,jj))
        end do
      end do
      call GA_RELEASE_UPDATE(LG_BASQ,ILOA,IHIA,JLOA,JHIA)
    end if
    call PSBMAT_WRITE('B',iCase1,iSYM,lg_BASQ,NASA)
    call PSBMAT_FREEMEM(lg_BASQ)

    call PSBMAT_GETMEM('BC',lg_BCSQ,NASC)
    call GA_DISTRIBUTION(LG_BCSQ,MYRANK,ILOC,IHIC,JLOC,JHIC)
    if ((JLOC /= 0) .and. (JHIC-JLOC+1 /= NASC)) then
      write(u6,*) 'MKBC: MISMATCH IN RANGE OF THE SUPERINDICES'
      call ABEND()
    end if
    if ((ILOC > 0) .and. (JLOC > 0)) then
      call GA_ACCESS(LG_BCSQ,ILOC,IHIC,JLOC,JHIC,MC,LDC)
      do ii=iloc,ihic
        do jj=jloc,jhic
          DBL_MB(MC+ii-iloc+LDC*(jj-jloc)) = DBL_MB(MC+ii-iloc+LDC*(jj-jloc))+GA_Arrays(lg_BC)%A(iTri(ii,jj))
        end do
      end do
      call GA_RELEASE_UPDATE(LG_BCSQ,ILOC,IHIC,JLOC,JHIC)
    end if
    call PSBMAT_WRITE('B',iCase4,iSYM,lg_BCSQ,NASC)
    call PSBMAT_FREEMEM(lg_BCSQ)
  else
# endif
    call PSBMAT_WRITE('B',iCase1,iSYM,lg_BA,NASA)
    call PSBMAT_WRITE('B',iCase4,iSYM,lg_BC,NASC)
# ifdef _MOLCAS_MPP_
  end if
# endif
  call Deallocate_GA_Array(lg_BA)
  call Deallocate_GA_Array(lg_BC)
end do

call mma_deallocate(BA)
call mma_deallocate(BC)

end subroutine MKBNEVAC_E4
