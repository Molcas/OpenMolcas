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
! Copyright (C) 2026, Roland Lindh                                     *
!***********************************************************************

!> The CI derivatives of G3/F3 (DERFG3) for one symmetry block of Sgm1 on
!> the GPU (E_pq products and products on the work matrix of the CI library,
!> CI_Lib_Work_*): the tasks, the G3 order and nbuf1 of the CPU path in
!> DERFG3, which calls this after it has set up the tasks of the block
!> (TaskList, nTasks, nSubTasks) and BUFD. Only without symmetry (analytic
!> gradients, PROCINP_CASPT2) and with one process. OK: the block is done, its
!> contributions are added to CLAG and DEPSA and iG3OFF is advanced; otherwise
!> nothing is changed and the caller does the block on the CPU.
!> Columns of the work matrix: CI, BUFD, BUF2, DYZ, the contributions to
!> CLAG, a scratch column, then BUF1 and DTU (nbmx columns each: the
!> largest buffer of the tasks), DAB (nbmx columns, IFF = 1) and BUFX (nbufx columns).
!> Operator lists (all of one symmetry): 3, E_ut of the pair ip = (t,u)
!> (BUF1); 4, E_tu of ip (CLAG from DTU); 5, E_vx at (x-1)*nlev+v; 6, E_xv
!> at (x-1)*nlev+v.
subroutine DERFG3_GPU(IFF,NLEV,NG3,NCONF,CI,BUFD,DG1,DG2,DG3,DF1,DF2,DF3,IDX2IJ,ICNJ,MXTASK,TASKLIST,NTASKS,NSUBTASKS,NBUF1, &
                      NBUFX,IG3OFF,CLAG,DEPSA,OK)

use CI_Lib_Core, only: CI_Lib_Work_Begin, CI_Lib_Work_DMul, CI_Lib_Work_Dot, CI_Lib_Work_End, CI_Lib_Work_Epq, &
                       CI_Lib_Work_Epq_Acc, CI_Lib_Work_Gemm, CI_Lib_Work_Get, CI_Lib_Work_Put
use CI_Lib_Info, only: CI_Lib_Space
use caspt2_module, only: MxCI, nSym
#ifdef _MOLCAS_MPP_
use Para_Info, only: Is_Real_Par
#endif
use BLAS_wrappers, only: dgemm_cpu_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: IFF, NLEV, NG3, NCONF, IDX2IJ(2,NLEV**2), ICNJ(NLEV**2), MXTASK, TASKLIST(MXTASK,4), NTASKS, &
                                 NSUBTASKS, NBUF1, NBUFX
real(kind=wp), intent(in) :: CI(NCONF), BUFD(NCONF), DG1(NLEV,NLEV), DG2(NLEV,NLEV,NLEV,NLEV), DG3(NG3), DF1(NLEV,NLEV), &
                             DF2(NLEV,NLEV,NLEV,NLEV), DF3(NG3)
integer(kind=iwp), intent(inout) :: IG3OFF
real(kind=wp), intent(inout) :: CLAG(NCONF), DEPSA(NLEV,NLEV)
logical(kind=iwp), intent(out) :: OK
integer(kind=iwp) :: CB1, CDAB, CDTU, CX, I, IB, IBMN, IBMX, IBUF1, IDX, IG3BK, IG3LOC, IP1, IP1END, IP1STA, IP3, IQ1, IT, ITASK, &
                     IU, IVEC, IVLEV, IXLEV, IXLEV0, IY, IYLEV, IZ, IZLEV, NB, NBMX, NCOL, NDAB, NIP3, NLEV2, NSGM1, NTOT, NVEC
real(kind=wp) :: One1(1,1), Scal
integer(kind=iwp), allocatable :: IB_TMP(:,:), ICOL_TMP(:), IG3OFF_TMP(:), IP1_BUF(:), IVLEV_TMP(:), IXLEV_TMP(:), L3P(:), L3Q(:), &
                                  L5P(:), L5Q(:)
real(kind=wp), allocatable :: BUFF(:,:), CF(:,:), CG(:,:), DEPSA_G(:,:), FV(:), GV(:), R(:), SHIFT(:), TMP(:)
integer(kind=iwp), parameter :: CCI = 1, CD = 2, CB2 = 3, CDYZ = 4, CLG = 5, CT = 6, iState = 1

OK = .false.
if ((nSym /= 1) .or. (NTASKS < 1)) return
#ifdef _MOLCAS_MPP_
if (Is_Real_Par()) return
#endif
if (CI_Lib_Space(iState)%STSym /= 1) return
NSGM1 = CI_Lib_Space(iState)%nCSF(1)
if (NSGM1 /= NCONF) return

One1(1,1) = One
NLEV2 = NLEV**2
! the largest buffer of the tasks (NBUF1 or less)
NBMX = maxval(TASKLIST(1:NTASKS,3))
NDAB = 0
if (IFF == 1) NDAB = NBMX
CB1 = CT+1
CDTU = CB1+NBMX
CDAB = CDTU+NBMX
CX = CDAB+NDAB
NTOT = CX-1+NBUFX
call CI_Lib_Work_Begin(iState,MxCI,NTOT,OK)
if (OK) call CI_Lib_Work_Put(CCI,NSGM1,CI,OK)
if (OK .and. (IFF == 1)) call CI_Lib_Work_Put(CD,NSGM1,BUFD,OK)
! the contributions to CLAG of this block
if (OK) call CI_Lib_Work_Gemm(NSGM1,1,0,.true.,One1,1,1,Zero,CLG,OK)
if (.not. OK) then
  call CI_Lib_Work_End()
  return
end if

! the operator lists
call mma_allocate(L3P,NLEV2,Label='L3P')
call mma_allocate(L3Q,NLEV2,Label='L3Q')
call mma_allocate(L5P,NLEV2,Label='L5P')
call mma_allocate(L5Q,NLEV2,Label='L5Q')
do IDX=1,NLEV2
  L3P(IDX) = IDX2IJ(2,IDX)
  L3Q(IDX) = IDX2IJ(1,IDX)
end do
do IXLEV=1,NLEV
  do IVLEV=1,NLEV
    L5P((IXLEV-1)*NLEV+IVLEV) = IVLEV
    L5Q((IXLEV-1)*NLEV+IVLEV) = IXLEV
  end do
end do

call mma_allocate(IP1_BUF,NLEV2,Label='IP1_BUF')
call mma_allocate(IB_TMP,2,NBUFX,Label='IB_TMP')
call mma_allocate(IG3OFF_TMP,NBUFX,Label='IG3OFF_TMP')
call mma_allocate(IVLEV_TMP,NBUFX,Label='IVLEV_TMP')
call mma_allocate(IXLEV_TMP,NBUFX,Label='IXLEV_TMP')
call mma_allocate(ICOL_TMP,NBUFX,Label='ICOL_TMP')
call mma_allocate(BUFF,NLEV,NBUF1,Label='BUFF')
call mma_allocate(CF,NLEV,NBUF1,Label='CF')
call mma_allocate(CG,NBUFX,NBUF1,Label='CG')
call mma_allocate(DEPSA_G,NLEV,NLEV,Label='DEPSA_G')
call mma_allocate(GV,NBUF1,Label='GV')
call mma_allocate(FV,NBUF1,Label='FV')
call mma_allocate(R,NLEV,Label='R')
call mma_allocate(SHIFT,NLEV,Label='SHIFT')
DEPSA_G(:,:) = Zero
SHIFT(:) = Zero
IG3LOC = IG3OFF

do ITASK=1,NTASKS
  IP1STA = TASKLIST(ITASK,1)
  IP1END = TASKLIST(ITASK,2)
  ! the subtasks of the task: ip3 = 1..nip3
  NIP3 = NSUBTASKS-TASKLIST(ITASK,4)
  if (ITASK < NTASKS) NIP3 = TASKLIST(ITASK+1,4)-TASKLIST(ITASK,4)

  ! BUF1(:,ib) = E_ut|Psi0> for the pairs of the task (all of one symmetry: a range of list 3)
  IBUF1 = 0
  do IP1=IP1STA,IP1END
    IBUF1 = IBUF1+1
    IP1_BUF(IBUF1) = IP1
  end do
  call CI_Lib_Work_Epq(iState,3,1,1,NLEV2,L3P,L3Q,IP1STA,IP1END,CCI,CB1,OK)
  if (OK) call CI_Lib_Work_Gemm(NSGM1,1,0,.true.,One1,1,IBUF1,Zero,CDTU,OK)
  if (OK .and. (IFF == 1)) call CI_Lib_Work_Gemm(NSGM1,1,0,.true.,One1,1,IBUF1,Zero,CDAB,OK)
  if (.not. OK) exit

  do IP3=1,NIP3
    if (IP3 == 1) then
      ! DG1 contribution and both derivatives of DF1
      do IB=1,IBUF1
        IT = CI_Lib_Space(iState)%L2Act(IDX2IJ(1,IP1_BUF(IB)))
        IU = CI_Lib_Space(iState)%L2Act(IDX2IJ(2,IP1_BUF(IB)))
        GV(IB) = DG1(IT,IU)+DG1(IU,IT)
        FV(IB) = DF1(IT,IU)
      end do
      call CI_Lib_Work_Gemm(NSGM1,CB1,IBUF1,.false.,GV,IBUF1,1,One,CLG,OK)
      if (OK .and. (IFF == 1)) then
        ! DTU(:,ib) += DF1(t,u) BUFD*CI; CLAG += BUFD*(BUF1 DF1)
        call CI_Lib_Work_DMul(CD,NSGM1,1,CCI,CT,SHIFT,OK)
        if (OK) call CI_Lib_Work_Gemm(NSGM1,CT,1,.false.,FV,1,IBUF1,One,CDTU,OK)
        if (OK) call CI_Lib_Work_Gemm(NSGM1,CB1,IBUF1,.false.,FV,IBUF1,1,Zero,CT,OK)
        if (OK) call CI_Lib_Work_DMul(CD,NSGM1,1,CT,CT,SHIFT,OK)
        if (OK) call CI_Lib_Work_Gemm(NSGM1,CT,1,.false.,One1,1,1,One,CLG,OK)
      end if
      if (.not. OK) exit
    end if

    IQ1 = ICNJ(IP3)
    IYLEV = IDX2IJ(1,IP3)
    IZLEV = IDX2IJ(2,IP3)
    IY = CI_Lib_Space(iState)%L2Act(IYLEV)
    IZ = CI_Lib_Space(iState)%L2Act(IZLEV)
    ! BUF2 = E_yz|Psi0>
    call CI_Lib_Work_Epq(iState,5,1,1,NLEV2,L5P,L5Q,(IZLEV-1)*NLEV+IYLEV,(IZLEV-1)*NLEV+IYLEV,CCI,CB2,OK)
    if (.not. OK) exit
    do IB=1,IBUF1
      IT = CI_Lib_Space(iState)%L2Act(IDX2IJ(1,IP1_BUF(IB)))
      IU = CI_Lib_Space(iState)%L2Act(IDX2IJ(2,IP1_BUF(IB)))
      GV(IB) = DG2(IT,IU,IY,IZ)
      FV(IB) = DF2(IT,IU,IY,IZ)
    end do
    ! left derivative: DTU(:,ib) += DG2(tuyz) BUF2; right derivative in DYZ
    call CI_Lib_Work_Gemm(NSGM1,CB2,1,.false.,GV,1,IBUF1,One,CDTU,OK)
    if (OK) call CI_Lib_Work_Gemm(NSGM1,CB1,IBUF1,.false.,GV,IBUF1,1,Zero,CDYZ,OK)
    if (OK .and. (IFF == 1)) then
      ! DYZ += BUFD*(BUF1 DF2); DAB(:,ib) += DF2(tuyz) BUF2
      call CI_Lib_Work_Gemm(NSGM1,CB1,IBUF1,.false.,FV,IBUF1,1,Zero,CT,OK)
      if (OK) call CI_Lib_Work_DMul(CD,NSGM1,1,CT,CT,SHIFT,OK)
      if (OK) call CI_Lib_Work_Gemm(NSGM1,CT,1,.false.,One1,1,1,One,CDYZ,OK)
      if (OK) call CI_Lib_Work_Gemm(NSGM1,CB2,1,.false.,FV,1,IBUF1,One,CDAB,OK)
    end if
    if (.not. OK) exit

    ! the G3 elements of the subtask, by x (as in DERFG3)
    IG3BK = IG3LOC
    NVEC = 0
    do IXLEV0=1,NLEV
      IG3LOC = IG3BK
      call DERFG3_MEMBERS(IFF,IXLEV0,NLEV,IP3,IP1STA,IP1END,IQ1,1,IDX2IJ,IBUF1,IP1_BUF,NBUFX,NVEC,IVLEV_TMP,IXLEV_TMP,ICOL_TMP, &
                          IG3OFF_TMP,IB_TMP,IG3LOC)
      if ((IFF /= 1) .and. (IXLEV0 < NLEV)) then
        if (NVEC+IXLEV0+1 <= NBUFX) cycle
      end if
      if (NVEC == 0) cycle

      ! BUFX(:,a) = E_ax E_yz|Psi0>: IFF = 1, a = 1..nlev for x = ixlev0; IFF = 0, the members (v,x)
      NCOL = NLEV
      if (IFF /= 1) NCOL = NVEC
      if (IFF == 1) then
        call CI_Lib_Work_Epq(iState,5,1,1,NLEV2,L5P,L5Q,(IXLEV0-1)*NLEV+1,IXLEV0*NLEV,CB2,CX,OK)
      else
        do IVEC=1,NVEC
          I = (IXLEV_TMP(IVEC)-1)*NLEV+IVLEV_TMP(IVEC)
          call CI_Lib_Work_Epq(iState,5,1,1,NLEV2,L5P,L5Q,I,I,CB2,CX+IVEC-1,OK)
          if (.not. OK) exit
        end do
      end if
      if (.not. OK) exit

      ! CG(v,tu) = DG3(tuvxyz)-EPSA(v)*DF3(tuvxyz), CF(v,tu) = DF3(tuvxyz)
      call DERFG3_CGCF(IFF,NLEV,NG3,DG3,DF3,NBUFX,NVEC,IVLEV_TMP,ICOL_TMP,IG3OFF_TMP,IB_TMP,NCOL,NBUF1,CG,CF,IBMN,IBMX)
      NB = IBMX-IBMN+1

      ! left derivative: DTU += BUFX CG (and DAB += BUFX CF)
      call CI_Lib_Work_Gemm(NSGM1,CX,NCOL,.false.,CG(1,IBMN),NBUFX,NB,One,CDTU+IBMN-1,OK)
      if (OK .and. (IFF == 1)) then
        call CI_Lib_Work_Gemm(NSGM1,CX,NLEV,.false.,CF(1,IBMN),NLEV,NB,One,CDAB+IBMN-1,OK)
        ! DEPSA(ab) -= <0|EtuEaxEyz|0> DF3(tubxyz): BUFF(a,tu) = BUFX(:,a).BUF1(:,tu)
        if (OK) call CI_Lib_Work_Dot(NSGM1,CX,NLEV,CB1+IBMN-1,NB,BUFF,NLEV,OK)
        if (OK) call dgemm_cpu_('N','T',NLEV,NLEV,NB,-One,BUFF,NLEV,CF(1,IBMN),NLEV,One,DEPSA_G,NLEV)
      end if
      if (.not. OK) exit

      ! right derivative: BUFX(:,v) = BUF1 (DG3+(BUFD-EPSA(v))DF3) (the other columns zero)
      Scal = Zero
      if (IFF == 1) then
        call CI_Lib_Work_Gemm(NSGM1,CB1+IBMN-1,NB,.true.,CF(1,IBMN),NLEV,NLEV,Zero,CX,OK)
        if (OK) call CI_Lib_Work_DMul(CD,NSGM1,NLEV,CX,CX,SHIFT,OK)
        Scal = One
      end if
      if (OK) call CI_Lib_Work_Gemm(NSGM1,CB1+IBMN-1,NB,.true.,CG(1,IBMN),NBUFX,NCOL,Scal,CX,OK)
      ! DYZ += E_xv BUFX(:,v)
      if (OK) then
        if (IFF == 1) then
          call CI_Lib_Work_Epq_Acc(iState,6,1,1,NLEV2,L5Q,L5P,(IXLEV0-1)*NLEV+1,IXLEV0*NLEV,CX,CDYZ,OK)
        else
          do IVEC=1,NVEC
            I = (IXLEV_TMP(IVEC)-1)*NLEV+IVLEV_TMP(IVEC)
            call CI_Lib_Work_Epq_Acc(iState,6,1,1,NLEV2,L5Q,L5P,I,I,CX+ICOL_TMP(IVEC)-1,CDYZ,OK)
            if (.not. OK) exit
          end do
        end if
      end if
      if (.not. OK) exit
      NVEC = 0
    end do
    if (.not. OK) exit

    ! CLAG += E_zy DYZ
    I = (IZLEV-1)*NLEV+IYLEV
    call CI_Lib_Work_Epq_Acc(iState,6,1,1,NLEV2,L5Q,L5P,I,I,CDYZ,CLG,OK)
    if (.not. OK) exit
  end do
  if (OK) call LEFT_DEPSA_GPU()
  if (.not. OK) exit
end do

if (OK) then
  call mma_allocate(TMP,NSGM1,Label='TMP')
  call CI_Lib_Work_Get(CLG,NSGM1,TMP,OK)
  if (OK) then
    CLAG(:) = CLAG(:)+TMP(:)
    DEPSA(:,:) = DEPSA(:,:)+DEPSA_G(:,:)
    IG3OFF = IG3LOC
  end if
  call mma_deallocate(TMP)
end if
call CI_Lib_Work_End()

call mma_deallocate(L3P)
call mma_deallocate(L3Q)
call mma_deallocate(L5P)
call mma_deallocate(L5Q)
call mma_deallocate(IP1_BUF)
call mma_deallocate(IB_TMP)
call mma_deallocate(IG3OFF_TMP)
call mma_deallocate(IVLEV_TMP)
call mma_deallocate(IXLEV_TMP)
call mma_deallocate(ICOL_TMP)
call mma_deallocate(BUFF)
call mma_deallocate(CF)
call mma_deallocate(CG)
call mma_deallocate(DEPSA_G)
call mma_deallocate(GV)
call mma_deallocate(FV)
call mma_deallocate(R)
call mma_deallocate(SHIFT)

contains

!> The left derivative of the buffer (CLAG += E_tu DTU(:,tu), with DAB*BUFD
!> added to DTU for IFF = 1) and the DEPSA contribution of DAB:
!> DEPSA(a,b) += BUF1(:,tu).(E_ab DAB(:,tu)).
subroutine LEFT_DEPSA_GPU()

  integer(kind=iwp) :: IBLEV, IBLOC

  if (IFF == 1) then
    do IBLOC=1,IBUF1
      call CI_Lib_Work_DMul(CD,NSGM1,1,CDAB+IBLOC-1,CT,SHIFT,OK)
      if (OK) call CI_Lib_Work_Gemm(NSGM1,CT,1,.false.,One1,1,1,One,CDTU+IBLOC-1,OK)
      if (.not. OK) return
    end do
  end if
  call CI_Lib_Work_Epq_Acc(iState,4,1,1,NLEV2,L3Q,L3P,IP1_BUF(1),IP1_BUF(IBUF1),CDTU,CLG,OK)
  if ((.not. OK) .or. (IFF /= 1)) return
  do IBLOC=1,IBUF1
    do IBLEV=1,NLEV
      call CI_Lib_Work_Epq(iState,5,1,1,NLEV2,L5P,L5Q,(IBLEV-1)*NLEV+1,IBLEV*NLEV,CDAB+IBLOC-1,CX,OK)
      if (OK) call CI_Lib_Work_Dot(NSGM1,CX,NLEV,CB1+IBLOC-1,1,R,NLEV,OK)
      if (.not. OK) return
      DEPSA_G(:,IBLEV) = DEPSA_G(:,IBLEV)+R(:)
    end do
  end do

end subroutine LEFT_DEPSA_GPU

end subroutine DERFG3_GPU
