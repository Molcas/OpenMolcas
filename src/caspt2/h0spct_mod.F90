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

module H0Spct_Mod
! Report on small energy denominators, large coefficients and large energy contributions (H0SPCT), and the scan of
! the elements of a block that selects its entries (Scan_Block).
! With direct case H (keyword HDIRect, Schur_Solver) case H is never on disk. Its entries are then scanned at the
! end of the amplitude equation, while b_H and x_H are in memory (whole blocks, or chunk by chunk), kept here
! (H0Spct_Keep_Begin, H0Spct_Keep_Block), and printed by H0SPCT in the place of the case-H blocks, after cases 1-11
! in case and symmetry order. Within a block the entries are in column-major order, as in the scan of a whole
! block: in parallel runs each process owns a contiguous column range of a block or chunk, and the entries are
! gathered chunk by chunk. Each process keeps at most MaxBuf entries per block; when a process reaches that cap,
! which entries are kept depends on the distribution of the columns over the processes.

use EQSOLV, only: iCaseH1, iCaseH2, IDBMAT, IRHS, IVECX
use caspt2_global, only: cmpThr, cntThr, dnmThr, iPrGlb, LUSBT
use caspt2_module, only: CASES, NASUP, NINDEP, NISUP, NSYM, ORBNAM
use PrintLevel, only: USUAL, VERBOSE
#ifdef _MOLCAS_MPP_
use Para_Info, only: Is_Real_Par, nProcs
#endif
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp, u6

implicit none
private

! Maximum number of entries per block and process
integer(kind=iwp), parameter :: MaxBuf = 1024
! Kept case-H entries (HDIRect): KeepIdx(1:2,i,iSym,k) the indices IAS, IIS and KeepVal(1:4,i,iSym,k) the
! denominator, RHS value, coefficient and contribution of entry i of block (iSym,iCase), k = iCase-iCaseH1+1;
! nKeep: the number of entries of a block, nKeepOwn: the number scanned by this process (for the cap)
integer(kind=iwp), allocatable :: KeepIdx(:,:,:,:)
real(kind=wp), allocatable :: KeepVal(:,:,:,:)
integer(kind=iwp) :: nKeep(8,iCaseH1:iCaseH2) = 0, nKeepOwn(8,iCaseH1:iCaseH2) = 0
! The case-H entries are kept (between H0Spct_Keep_Begin and H0Spct_Keep_Free)
logical(kind=iwp) :: KeptH = .false.

public :: H0SPCT, H0Spct_Keep_Begin, H0Spct_Keep_Block, H0Spct_Keep_Free

contains

subroutine H0SPCT()
  ! Write pertinent warnings and statistics for the energy
  ! denominators, i.e. the spectrum of (H0(diag)-E0).

  use SC_NEVPT2, only: SC_prop

  integer(kind=iwp) :: ICASE, ISYM, lg_RHS, lg_VEC, NBUF, NIN, NIS, NOWN
  character(len=80) :: LINE
  integer(kind=iwp), allocatable :: IDXBUF(:,:)
  real(kind=wp), allocatable :: VALBUF(:,:)

  ! While it is possible to do a similar wf inspection,
  ! the denominators etc. are very differently formulated for SC-NEVPT2, so we just skip here.
  if (SC_prop) then
    write(u6,*) '  (Skip denominator check etc. with SC-NEVPT2 wavefunction)'
    call H0Spct_Keep_Free()
    return
  end if

  write(u6,*)
  call CollapseOutput(1,'Denominators, etc.')
  write(u6,'(A)') repeat('-',110)
  write(u6,'(A)') ' Report on small energy denominators, large coefficients, and large energy contributions.'

  if (IPRGLB >= VERBOSE) then
    write(u6,'(A)') '  The ACTIVE-MIX index denotes linear combinations which gives ON expansion functions'
    write(u6,'(A)') '  and makes H0 diagonal within type.'
    write(u6,'(A)') '  DENOMINATOR: The (H0_ii - E0) value from the above-mentioned diagonal approximation.'
    write(u6,'(A)') '  RHS VALUE  : Right-Hand Side of CASPT2 Eqs.'
    write(u6,'(A)') '  COEFFICIENT: Multiplies each of the above ON terms in the first-order wave function.'
    write(u6,'(A)') ' Thresholds used:'
    write(u6,'(a,f7.4)') '         Denominators:',DNMTHR
    write(u6,'(a,f7.4)') '         Coefficients:',CMPTHR
    write(u6,'(a,f7.4)') ' Energy contributions:',CNTTHR
    write(u6,*)
  end if

  write(u6,'(A)') 'CASE  SYMM ACTIVE-MIX  NON-ACTIVE INDICES          DENOMINATOR     RHS VALUE       COEFFICIENT     CONTRIBUTION'

  call mma_allocate(IDXBUF,2,Buf_Size(),LABEL='IDXBUF')
  call mma_allocate(VALBUF,4,Buf_Size(),LABEL='VALBUF')

  ! Very long loop over symmetry and case:
  do ICASE=1,13
    do ISYM=1,NSYM
      NIS = NISUP(ISYM,ICASE)
      if (NIS == 0) cycle
      NIN = NINDEP(ISYM,ICASE)
      if (NIN == 0) cycle
      LINE(1:12) = CASES(ICASE)
      write(LINE(10:10),'(i1)') ISYM

      if (KeptH .and. (ICASE >= iCaseH1)) then
        ! Direct case H (keyword HDIRect): the entries were kept at the end of the amplitude equation
        call Print_Entries(ISYM,ICASE,LINE,nKeep(ISYM,ICASE),KeepIdx(:,:,ISYM,ICASE-iCaseH1+1),KeepVal(:,:,ISYM,ICASE-iCaseH1+1))
      else
        call RHS_ALLO(NIN,NIS,lg_RHS)
        call RHS_ALLO(NIN,NIS,lg_VEC)
        call RHS_READ_SR(lg_RHS,ICASE,ISYM,IRHS)
        call RHS_READ_SR(lg_VEC,ICASE,ISYM,IVECX)
        NBUF = 0
        NOWN = 0
        call Scan_Block(ISYM,ICASE,NIN,lg_RHS,lg_VEC,1,NIS,NOWN,IDXBUF,VALBUF,NBUF)
        call Print_Entries(ISYM,ICASE,LINE,NBUF,IDXBUF,VALBUF)
        call RHS_FREE(lg_RHS)
        call RHS_FREE(lg_VEC)
      end if

      ! End of very long loop over symmetry and case:
    end do
  end do

  call mma_deallocate(IDXBUF)
  call mma_deallocate(VALBUF)
  call H0Spct_Keep_Free()

  call CollapseOutput(0,'Denominators, etc.')

end subroutine H0SPCT

subroutine H0Spct_Keep_Begin()
  ! With direct case H (HDIRect), at the end of the amplitude equation: start keeping the case-H entries of the report
  ! (H0Spct_Keep_Block); a previous set (of an earlier state) is dropped. Only at print level USUAL or higher, where
  ! H0SPCT runs; otherwise nothing is kept.

  call H0Spct_Keep_Free()
  if (iPrGlb < USUAL) return
  call mma_allocate(KeepIdx,2,Buf_Size(),NSYM,iCaseH2-iCaseH1+1,Label='KeepIdx')
  call mma_allocate(KeepVal,4,Buf_Size(),NSYM,iCaseH2-iCaseH1+1,Label='KeepVal')
  nKeep(:,:) = 0
  nKeepOwn(:,:) = 0
  KeptH = .true.

end subroutine H0Spct_Keep_Begin

subroutine H0Spct_Keep_Block(iSym,iCase,lg_RHS,lg_VEC,jLo,jHi)
  ! With direct case H (HDIRect), after H0Spct_Keep_Begin: scan the columns jLo..jHi of the case-H block (iSym,iCase),
  ! held in memory, and append the selected entries to those kept for the block. The chunks of a block must come in
  ! increasing column order. Collective in parallel runs. Does nothing unless H0Spct_Keep_Begin started keeping.
  ! iSym, iCase     in  block (iCase = iCaseH1 or iCaseH2)
  ! lg_RHS, lg_VEC  in  handles (RHS_ALLO; global arrays in parallel runs) of the arrays with the RHS (b_H) and the
  !                     solution (x_H), NASUP rows and the columns jLo..jHi of the block
  ! jLo, jHi        in  first and last column

  integer(kind=iwp), intent(in) :: iSym, iCase, lg_RHS, lg_VEC, jLo, jHi
  integer(kind=iwp) :: n, nOwn

  if (.not. KeptH) return
  n = nKeep(iSym,iCase)
  nOwn = nKeepOwn(iSym,iCase)
  call Scan_Block(iSym,iCase,NASUP(iSym,iCase),lg_RHS,lg_VEC,jLo,jHi,nOwn,KeepIdx(:,:,iSym,iCase-iCaseH1+1), &
                  KeepVal(:,:,iSym,iCase-iCaseH1+1),n)
  nKeep(iSym,iCase) = n
  nKeepOwn(iSym,iCase) = nOwn

end subroutine H0Spct_Keep_Block

subroutine H0Spct_Keep_Free()
  ! Drop the kept case-H entries (after H0SPCT has printed them, or at the end of direct case H for a state).

  if (allocated(KeepIdx)) call mma_deallocate(KeepIdx)
  if (allocated(KeepVal)) call mma_deallocate(KeepVal)
  nKeep(:,:) = 0
  nKeepOwn(:,:) = 0
  KeptH = .false.

end subroutine H0Spct_Keep_Free

function Buf_Size()
  ! Room for the entries of one block: MaxBuf per process.

  integer(kind=iwp) :: Buf_Size

  Buf_Size = MaxBuf
# ifdef _MOLCAS_MPP_
  Buf_Size = MaxBuf*nProcs
# endif

end function Buf_Size

subroutine Scan_Block(ISYM,ICASE,NIN,lg_RHS,lg_VEC,jLo,jHi,NOWN,IDX,VAL,NBUF)
  ! Select the entries of the columns jLo..jHi of block (ISYM,ICASE) (SR basis) with a small denominator, a large
  ! coefficient or a large energy contribution, and append them to IDX, VAL after entry NBUF, in column-major order.
  ! Each process adds at most MaxBuf-NOWN entries; in parallel runs the entries of the processes are gathered (in the
  ! order of the processes, which own contiguous column ranges). Collective in parallel runs.
  ! ISYM, ICASE     in     block
  ! NIN             in     number of rows (independent functions)
  ! lg_RHS, lg_VEC  in     handles of the RHS and the solution, NIN rows and the columns jLo..jHi
  ! jLo, jHi        in     first and last column of the block held by the arrays
  ! NOWN            inout  entries of this block added by this process so far
  ! IDX, VAL        inout  indices (IAS, IIS) and values (denominator, RHS, coefficient, contribution) of the entries
  ! NBUF            inout  number of entries in IDX, VAL

# ifdef _MOLCAS_MPP_
  use allgather_wrapper, only: allgather
  use GA_Wrapper, only: DBL_MB, GA_NodeId
# endif
  use fake_GA, only: GA_Arrays

  integer(kind=iwp), intent(in) :: ISYM, ICASE, NIN, lg_RHS, lg_VEC, jLo, jHi
  integer(kind=iwp), intent(inout) :: NOWN, IDX(2,*), NBUF
  real(kind=wp), intent(inout) :: VAL(4,*)
  integer(kind=iwp) :: IAEND, IAS, IASTA, IBUF, IIEND, IIS, IISTA, JD, NAS, NIS
  real(kind=wp) :: COEF, DNOM, ECNT, RHS
  integer(kind=iwp), allocatable :: IDXBUF(:,:)
  real(kind=wp), allocatable :: BD(:), ID(:), VALBUF(:,:)
# ifdef _MOLCAS_MPP_
  integer(kind=iwp) :: LD, mRHS, mVEC, myRank, NGOT
# endif

  NAS = NASUP(ISYM,ICASE)
  NIS = NISUP(ISYM,ICASE)
  ! Remember: NIN values in BDIAG, but must read NAS for correct
  ! positioning.
  call mma_allocate(BD,NAS,LABEL='BD')
  call mma_allocate(ID,NIS,LABEL='ID')
  JD = IDBMAT(ISYM,ICASE)
  call DDAFILE(LUSBT,2,BD,NAS,JD)
  call DDAFILE(LUSBT,2,ID,NIS,JD)
  call mma_allocate(IDXBUF,2,MaxBuf,LABEL='IDXBUF')
  call mma_allocate(VALBUF,4,MaxBuf,LABEL='VALBUF')

  IBUF = 0
# ifdef _MOLCAS_MPP_
  if (Is_Real_Par()) then
    ! Get the superindex ranges of this process's block. If no elements are
    ! owned by a process, then ilo=0 and ihi=-1 such that the loop further
    ! down will just be skipped.
    call GA_Sync()
    myRank = GA_NodeID()
    call GA_Distribution(lg_RHS,myRank,IASTA,IAEND,IISTA,IIEND)
    if ((IASTA /= 0) .and. (IAEND-IASTA+1 /= NIN)) then
      write(u6,*) 'RHSOD: mismatch in range of the superindices'
      call AbEnd()
    end if
    ! if the block is non-empty, loop over its elements
    if ((IASTA > 0) .and. (IISTA > 0)) then
      call GA_Access(lg_RHS,IASTA,IAEND,IISTA,IIEND,mRHS,LD)
      call GA_Access(lg_VEC,IASTA,IAEND,IISTA,IIEND,mVEC,LD)
      if (LD /= NIN) then
        write(u6,*) 'RHSOD: assumption NAS=LDW wrong, abort'
        call AbEnd()
      end if
    end if
  else
# endif
    IASTA = 1
    IAEND = NIN
    IISTA = 1
    IIEND = jHi-jLo+1
# ifdef _MOLCAS_MPP_
  end if
# endif

  !*******************************************************************
  ! inner loop over RHS elements in symmetry ISYM (IIS: column of the array, IIS+jLo-1 of the block)
  !*******************************************************************
  do IIS=IISTA,IIEND
    do IAS=IASTA,IAEND
      DNOM = BD(IAS)+ID(IIS+jLo-1)
#     ifdef _MOLCAS_MPP_
      if (Is_Real_Par()) then
        RHS = DBL_MB(mRHS+IAS-1+NIN*(IIS-IISTA))
        COEF = DBL_MB(mVEC+IAS-1+NIN*(IIS-IISTA))
      else
#     endif
        RHS = GA_Arrays(lg_RHS)%A(IAS+NIN*(IIS-IISTA))
        COEF = GA_Arrays(lg_VEC)%A(IAS+NIN*(IIS-IISTA))
#     ifdef _MOLCAS_MPP_
      end if
#     endif
      ECNT = COEF*RHS
      if ((abs(DNOM) < DNMTHR) .or. (abs(COEF) > CMPTHR) .or. (abs(ECNT) > CNTTHR)) then
        if (NOWN+IBUF < MAXBUF) then
          IBUF = IBUF+1
          IDXBUF(1,IBUF) = IAS
          IDXBUF(2,IBUF) = IIS+jLo-1
          VALBUF(1,IBUF) = DNOM
          VALBUF(2,IBUF) = RHS
          VALBUF(3,IBUF) = COEF
          VALBUF(4,IBUF) = ECNT
        end if
      end if
    end do
  end do
  NOWN = NOWN+IBUF

# ifdef _MOLCAS_MPP_
  if (Is_Real_Par()) then
    if ((IASTA > 0) .and. (IISTA > 0)) then
      call GA_Release(lg_RHS,IASTA,IAEND,IISTA,IIEND)
      call GA_Release(lg_VEC,IASTA,IAEND,IISTA,IIEND)
    end if
    NGOT = IBUF
    call GAIGOP_SCAL(NGOT,'+')
    call allgather(IDXBUF,2*IBUF,IDX(:,NBUF+1:NBUF+NGOT),2*NGOT)
    call allgather(VALBUF,4*IBUF,VAL(:,NBUF+1:NBUF+NGOT),4*NGOT)
    NBUF = NBUF+NGOT
  else
# endif
    IDX(:,NBUF+1:NBUF+IBUF) = IDXBUF(:,1:IBUF)
    VAL(:,NBUF+1:NBUF+IBUF) = VALBUF(:,1:IBUF)
    NBUF = NBUF+IBUF
# ifdef _MOLCAS_MPP_
  end if
# endif

  call mma_deallocate(IDXBUF)
  call mma_deallocate(VALBUF)
  call mma_deallocate(BD)
  call mma_deallocate(ID)

end subroutine Scan_Block

subroutine Print_Entries(ISYM,ICASE,LINE,NBUF,IDX,VAL)
  ! Print the selected entries of block (ISYM,ICASE).
  ! ISYM, ICASE  in     block
  ! LINE         inout  line buffer, with the case and symmetry labels in LINE(1:12)
  ! NBUF         in     number of entries
  ! IDX, VAL     in     indices and values of the entries (see Scan_Block)

  integer(kind=iwp), intent(in) :: ISYM, ICASE, NBUF, IDX(2,*)
  character(len=80), intent(inout) :: LINE
  real(kind=wp), intent(in) :: VAL(4,*)
  integer(kind=iwp) :: IAS, IBUF, IIS, IP, IQ, IR, IS

  do IBUF=1,NBUF
    IAS = IDX(1,IBUF)
    IIS = IDX(2,IBUF)
    if ((ICASE == 12) .or. (ICASE == 13)) then
      call EXCIND(IAS,IIS,ISYM,ICASE,IP,IQ,IR,IS)
      LINE(13:20) = ORBNAM(IP)
      LINE(21:28) = ORBNAM(IQ)
      LINE(29:36) = ORBNAM(IR)
      LINE(37:44) = ORBNAM(IS)
      LINE(45:46) = ''
    else
      write(LINE(13:22),'(A2,I1,A1,I4.4)') 'Mu',ISYM,'.',IAS
      call NSIND(IIS,ISYM,ICASE,IP,IQ,IR)
      LINE(23:30) = ORBNAM(IP)
      LINE(31:46) = ''
      if (IQ > 0) LINE(31:38) = ORBNAM(IQ)
      if (IR > 0) LINE(39:46) = ORBNAM(IR)
    end if
    write(u6,'(A,4F16.8)') LINE(1:46),VAL(1,IBUF),VAL(2,IBUF),VAL(3,IBUF),VAL(4,IBUF)
  end do

end subroutine Print_Entries

end module H0Spct_Mod
