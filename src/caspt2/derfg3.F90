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
! Copyright (C) 2021, Yoshio Nishimoto                                 *
!***********************************************************************

subroutine DERFG3(IFF,NCONF,NLEV,NG3,CI,CLAG,DG1,DG2,DG3,DF1,DF2,DF3,DEPSA,G1,G2)

use Index_Functions, only: nTri_Elem
use PrintLevel, only: DEBUG, VERBOSE
use Symmetry_Info, only: Mul
use Task_Manager, only: Free_Tsk, Init_Tsk, Rsv_Tsk
use CI_Lib_Core, only: CI_Lib_Epq_Psi, CI_New_Tag, CI_No_Reuse
use CI_Lib_Info, only: CI_Lib_Space
use caspt2_global, only: iPrGlb, nbuf1_grad
use caspt2_module, only: EPSA, MxCI, nSym
#ifdef _MOLCAS_MPP_
use Para_Info, only: Is_Real_Par, King
use caspt2_global, only: iTasks_grad, nTasks_grad
use GA_Wrapper, only: GA_NNodes, GA_NodeId
#endif
use BLAS_wrappers, only: dgemm_ => dgemm_cpu_
use stdalloc, only: mma_allocate, mma_deallocate, mma_MaxDBLE
use Constants, only: Zero, One, Half
use Definitions, only: wp, iwp, u6, RtoB

implicit none
integer(kind=iwp), intent(in) :: IFF, nCONF, NLEV, NG3
real(kind=wp), intent(in) :: CI(nCONF), DG3(NG3), DF3(NG3), G1(NLEV,NLEV), G2(NLEV,NLEV,NLEV,NLEV)
real(kind=wp), intent(inout) :: CLAG(NCONF), DG1(NLEV,NLEV), DG2(NLEV,NLEV,NLEV,NLEV), DF1(NLEV,NLEV), DF2(NLEV,NLEV,NLEV,NLEV), &
                                DEPSA(NLEV,NLEV)
integer(kind=iwp) :: I, IB, IBMN, IBMX, IBUF, IBUF1, ID, IDX, IG3, IG3BK, IG3OFF, IOFFSET, IP1, IP1END, ip1loc, IP1MN, IP1MX, &
                     IP1STA, IP2, IP3, IP3MX, IQ1, ISP1, ISSG1, ISSG2, ISTU, ISUBTASK, ISVX, ISYZ, IT, ITASK, iTask_loc, ITLEV, &
                     IU, IULEV, IVEC, IVLEV, IXLEV, IXLEV0, IY, IYLEV, IZ, IZLEV, J, JDX, MEMMAX, MXTASK, MYBUFFER, MyRank, &
                     MYTASK, NB, NBTOT, NBUF1, NBUFX, NCOL, NDAB, NDTU, nFlushed, NLEV2, nProcs, NSGM1, NSGM2, NSUBTASKS, NTASKS, &
                     NTRI1, NTRI2, NVEC, TAG_BUF2, TAG_CI, TAG_DAB
real(kind=wp) :: SCAL, ScalF, ScalG
integer(kind=iwp), allocatable :: ib_tmp(:,:), ICNJ(:), ICOL_tmp(:), IDX2IJ(:,:), iG3Off_tmp(:), IJ2IDX(:,:), IP1_BUF(:), &
                                  IVLEV_tmp(:), IXLEV_tmp(:), TASKLIST(:,:)
real(kind=wp), allocatable :: BUF1(:,:), BUF2(:), BUFD(:), BUFF(:,:), BUFX(:,:), CF(:,:), CG(:,:), DAB(:,:), DTU(:,:), DYZ(:)
integer(kind=iwp), parameter :: iState = 1

! IJ2IDX, IDX2IJ: translation tables for levels i,j to and from pair indices idx

! Put in zeroes. Recognize special cases:
if (nlev == 0) return

! tags of the CI vectors for CI_Lib_Epq_Psi (CI is fixed, BUF2 changes per ip3)
TAG_CI = CI_New_Tag()
TAG_BUF2 = CI_No_Reuse
if (CI_Lib_Space(iState)%nActEl == 0) return

! This should not happen, but...
if (NCONF == 0) return

! Here, for regular CAS or RAS cases.

! Special pair index idx2ij allows true RAS cases to be handled:
nlev2 = nlev**2
ntri1 = nTri_Elem(nlev-1)
ntri2 = nTri_Elem(nlev)
call mma_allocate(idx2ij,2,nlev2,Label='idx2ij')
call mma_allocate(ij2idx,nlev,nlev,Label='ij2idx')
idx = 0
do i=1,nlev-1
  do j=i+1,nlev
    idx = idx+1
    ij2idx(i,j) = idx
    idx2ij(1,idx) = i
    idx2ij(2,idx) = j
    jdx = nlev2+1-idx
    ij2idx(j,i) = jdx
    idx2ij(1,jdx) = j
    idx2ij(2,jdx) = i
  end do
end do
do i=1,nlev
  idx = ntri1+i
  ij2idx(i,i) = idx
  idx2ij(1,idx) = i
  idx2ij(2,idx) = i
end do
call mma_allocate(icnj,nlev2,Label='icnj')
do idx=1,nlev2
  i = idx2ij(1,idx)
  j = idx2ij(2,idx)
  jdx = ij2idx(j,i)
  icnj(idx) = jdx
end do
call mma_deallocate(ij2idx)

! Correction to G3: It is now <0| E_tu E_vx E_yz |0>
! Similar for F3 values.
! These corrections are already done in CLagDXA_FG3 and CLagDXC_FG3

! Correction to F2: Some values not computed follow from symmetry
if (IFF == 1) then
  do ip1=1,nlev2-1
    itlev = idx2ij(1,ip1)
    iulev = idx2ij(2,ip1)
    it = CI_Lib_Space(istate)%L2Act(itlev)
    iu = CI_Lib_Space(istate)%L2Act(iulev)
    do ip3=ip1+1,nlev2
      iylev = idx2ij(1,ip3)
      izlev = idx2ij(2,ip3)
      iy = CI_Lib_Space(istate)%L2Act(iylev)
      iz = CI_Lib_Space(istate)%L2Act(izlev)
      SCAL = DF2(iy,iz,it,iu)+DF2(it,iu,iy,iz)
      DF2(it,iu,iy,iz) = Zero
      DF2(iy,iz,it,iu) = Scal
    end do
  end do
  !-SVC20100310: took some spurious mirroring of F2 values out
  !-of the loops and put them here, after the parallel section has
  !-finished, so that GAdGOP works correctly.
  do ip1=ntri2+1,nlev2
    itlev = idx2ij(1,ip1)
    iulev = idx2ij(2,ip1)
    it = CI_Lib_Space(istate)%L2Act(itlev)
    iu = CI_Lib_Space(istate)%L2Act(iulev)
    do ip3=ntri1+1,ip1
      iylev = idx2ij(1,ip3)
      izlev = idx2ij(2,ip3)
      iy = CI_Lib_Space(istate)%L2Act(iylev)
      iz = CI_Lib_Space(istate)%L2Act(izlev)
      Scal = DF2(iz,iy,iu,it)+DF2(it,iu,iy,iz)
      DF2(it,iu,iy,iz) = Zero
      DF2(iz,iy,iu,it) = Scal
    end do
  end do
  ! Correction to F2: It is now = <0| E_tu H0Diag E_yz |0>
  do iz=1,nlev
    do iy=1,nlev
      do iu=1,nlev
        do it=1,nlev
          DG2(it,iu,iy,iz) = DG2(it,iu,iy,iz)-DF2(it,iu,iy,iz)*(EPSA(iu)+EPSA(iy))
          !! DEPSA-related operations in the preparation step
          !! are done only on the master node
#         ifdef _MOLCAS_MPP_
          if (king()) then
#         endif
            DEPSA(iu,:) = DEPSA(iu,:)-DF2(it,iu,iy,iz)*G2(it,:,iy,iz)
            DEPSA(:,iy) = DEPSA(:,iy)-DF2(it,iu,iy,iz)*G2(it,iu,:,iz)
#         ifdef _MOLCAS_MPP_
          end if
#         endif
        end do
      end do
    end do
  end do
  do iz=1,nlev
    do iu=1,nlev
      do it=1,nlev
        DG1(it,iz) = DG1(it,iz)-EPSA(iu)*DF2(it,iu,iu,iz)
        DF1(it,iz) = DF1(it,iz)-DF2(it,iu,iu,iz)
#       ifdef _MOLCAS_MPP_
        if (king()) then
#       endif
          DEPSA(iu,:) = DEPSA(iu,:)-G1(it,iz)*DF2(it,iu,:,iz)
#       ifdef _MOLCAS_MPP_
        end if
#       endif
      end do
    end do
  end do
end if

! Correction to G2: Some values not computed follow from symmetry
do ip1=1,nlev2-1
  itlev = idx2ij(1,ip1)
  iulev = idx2ij(2,ip1)
  it = CI_Lib_Space(istate)%L2Act(itlev)
  iu = CI_Lib_Space(istate)%L2Act(iulev)
  do ip3=ip1+1,nlev2
    iylev = idx2ij(1,ip3)
    izlev = idx2ij(2,ip3)
    iy = CI_Lib_Space(istate)%L2Act(iylev)
    iz = CI_Lib_Space(istate)%L2Act(izlev)
    SCAL = DG2(iy,iz,it,iu)+DG2(it,iu,iy,iz)
    DG2(it,iu,iy,iz) = Zero
    DG2(iy,iz,it,iu) = Scal
  end do
end do
!-SVC20100310: took some spurious mirroring of G2 values out
!-of the loops and put them here, after the parallel section has
!-finished, so that GAdSUM works correctly.
do ip1=ntri2+1,nlev2
  itlev = idx2ij(1,ip1)
  iulev = idx2ij(2,ip1)
  it = CI_Lib_Space(istate)%L2Act(itlev)
  iu = CI_Lib_Space(istate)%L2Act(iulev)
  do ip3=ntri1+1,ip1
    iylev = idx2ij(1,ip3)
    izlev = idx2ij(2,ip3)
    iy = CI_Lib_Space(istate)%L2Act(iylev)
    iz = CI_Lib_Space(istate)%L2Act(izlev)
    Scal = DG2(iz,iy,iu,it)+DG2(it,iu,iy,iz)
    DG2(it,iu,iy,iz) = Zero
    DG2(iz,iy,iu,it) = Scal
  end do
end do
! Correction to G2: It is now = <0| E_tu E_yz |0>
do iu=1,nlev
  DG1(:,:) = DG1(:,:)-DG2(:,iu,iu,:)
end do
if (IFF == 1) then
  ! Additional correction terms for F1
  do iU=1,NLEV
    !! With the improved algorithm, symmetrizing the DF1
    !! contribution to DF1 here is somehow required
    DG1(:,iU) = DG1(:,iU)-(DF1(:,iU)+DF1(iU,:))*EPSA(iU)*Half
  end do
# ifdef _MOLCAS_MPP_
  if (king()) then
# endif
    do iT=1,NLEV
      do iU=1,NLEV
        DEPSA(:,:) = DEPSA(:,:)+G2(iT,iU,:,:)*DF1(iT,iU)
      end do
    end do
# ifdef _MOLCAS_MPP_
  end if
# endif
end if

DF1(:,:) = Half*(DF1(:,:)+transpose(DF1(:,:)))

call mma_MaxDBLE(memmax)

! Use *almost* all remaining memory:
!memmax_safe = int(real(memmax,kind=wp)*0.95_wp)

! Buffers to compute CI expansion vectors into:
! <Psi0|E_ip1 | E_ip2 E_ip3|Psi0>
! buf1: bra buffer with E_ip1 excitations of Psi0
!       holds multiple CI vectors (allowed by memory)
! buf2: ket buffer for an E_ip3 excitation of Psi0
! bufx: E_ax E_ip3|Psi0> for all a of one x (IFF=1), or for the members (a,x) of several x (IFF=0),
!       and then reused for the right derivative
! bufd: diagonal matrix elements to compute the F matrix
nbuf1 = nbuf1_grad
ndtu = nbuf1
ndab = nbuf1
nbufx = nlev
! DAB is not used for IFF=0, so its memory goes to BUFX
if (IFF /= 1) then
  ndab = 1
  nbufx = min(ntri2,nbuf1+nlev-1)
end if
call mma_allocate(BUF1,MXCI,NBUF1,Label='BUF1')
call mma_allocate(BUF2,MXCI,Label='BUF2')
call mma_allocate(BUFD,MXCI,Label='BUFD')

call mma_allocate(DTU,MXCI,NDTU,Label='DTU')
call mma_allocate(DYZ,MXCI,Label='DYZ')
call mma_allocate(DAB,MXCI,NDAB,Label='DAB')

call mma_allocate(BUFX,MXCI,NBUFX,Label='BUFX')

call mma_allocate(ib_tmp,2,NBUFX,Label='ib_tmp')
call mma_allocate(iG3Off_tmp,NBUFX,Label='iG3Off_tmp')
call mma_allocate(IVLEV_tmp,NBUFX,Label='IVLEV_tmp')
call mma_allocate(IXLEV_tmp,NBUFX,Label='IXLEV_tmp')
call mma_allocate(ICOL_tmp,NBUFX,Label='ICOL_tmp')
call mma_allocate(BUFF,NLEV,NBUF1,Label='BUFF')
call mma_allocate(CF,NLEV,NBUF1,Label='CF')
call mma_allocate(CG,NBUFX,NBUF1,Label='CG')

!-SVC20100301: calculate maximum number of tasks possible
MXTASK = (NTRI2-1)/NBUF1+1+(NTRI1-1)/NBUF1+1
call mma_allocate(TaskList,mxTask,4,LABEL='TaskList')

if (iPrGlb >= VERBOSE) then
  write(u6,*)
  write(u6,'(2X,A)') 'Constructing CI derivatives of G3/F3'
  write(u6,'(2X,A,F16.9,A)') ' memory avail: ',real(memmax*RtoB,kind=wp)*1.0e-9_wp,' GB'
  write(u6,'(2X,A,F16.9,A)') ' memory used:  ',real(((2*nbuf1+ndab+3+nbufx)*MXCI)*RtoB,kind=wp)*1.0e-9_wp,' GB'
  call xFlush(u6)
end if
!call TIMING(CPTF10,CPE,TIOTF10,TIOE)
!CPUT = CPTF10-CPTF0
!WALLT = TIOTF10-TIOTF0
!write(u6,*) 'PREP    : CPU/WALL TIME=',cput,wallt

call mma_allocate(ip1_buf,nlev2,Label='ip1_buf')

iG3OFF = 0
iTask_loc = 1
MyRank = 0
nProcs = 1
#ifdef _MOLCAS_MPP_
if (Is_Real_Par()) then
  MyRank = GA_NodeId()
  nProcs = GA_NNodes()
end if
#endif
! A *very* long loop over the symmetry of Sgm1 = E_ut Psi as segmentation.
! This also allows precomputing the Hamiltonian (H0) diagonal elements.
do issg1=1,nsym
  isp1 = Mul(issg1,CI_Lib_Space(iState)%STSym)
  nsgm1 = CI_Lib_Space(istate)%nCSF(issg1)
  !!BufD_I = \sum_t <I|E_{tt}|I>*f_{tt}
  if (IFF == 1) call H0DIAG_CASPT2(istate,ISSG1,BUFD,nsgm1)

  !-SVC20100301: calculate number of larger tasks for this symmetry, this
  !-is basically the number of buffers we fill with SG_Epq_Psi vectors.
  iTask = 1
  ibuf1 = 0
  do ip1=1,nlev2
    itlev = idx2ij(1,ip1)
    iulev = idx2ij(2,ip1)
    istu = Mul(CI_Lib_Space(istate)%ISm(itlev),CI_Lib_Space(istate)%ISm(iulev))
    if (istu == isp1) then
      ibuf1 = ibuf1+1
      ip1_buf(ibuf1) = ip1
      if (ibuf1 == 1) TaskList(iTask,1) = ip1
    end if
    if ((ibuf1 == nbuf1) .or. ((ibuf1 > 0) .and. ((ip1 == ntri2) .or. (ip1 == nlev2)))) then
      TaskList(iTask,2) = ip1_buf(ibuf1)
      TaskList(iTask,3) = ibuf1
      iTask = iTask+1
      ibuf1 = 0
    end if
  end do
  nTasks = iTask
  !write(u6,*) 'nTasks = ',nTasks
  if (ibuf1 == 0) nTasks = nTasks-1
  !-SVC20100309: calculate number of inner loop iteration tasks.
  iOffSet = 0
  do iTask=1,nTasks
    TaskList(iTask,4) = iOffSet
    ip1sta = TaskList(iTask,1)
    ip1end = TaskList(iTask,2)
    ip3mx = ntri2
    if (ip1end <= ntri2) ip3mx = ip1end
    if (ip1sta > ntri2) ip3mx = ntri1
    !write(u6,*) 'iTask = ',iTask
    !write(u6,*) 'start,end=',ip1sta,ip1end
    !write(u6,*) 'ip3mx = ',ip3mx
    !-SVC20100309: Currently -we are going to limit this to the ip3-loop and
    !-leave the ip2-loop intact.  This was based on the large overhead which
    !-was observed for a very large number of small tasks.
    !iOffSet = iOffSet+ip3mx*ntri2-nTri_Elem(ip3mx-1)
    iOffSet = iOffSet+ip3mx
  end do
  nSubTasks = iOffSet
  !write(u6,*) 'nSubTasks = ',nSubTasks

  if (iPrGlb >= VERBOSE) then
    write(u6,'(2X,A,I3,A,I6)') 'Sym: ',issg1,', #Tasks: ',nSubTasks
    call xFlush(u6)
  end if

  if (iPrGlb >= DEBUG) then
    if (nSubTasks > 0) then
      write(u6,'("DEBUG> ",A8,1X,A12,1X,A4,1X,A9)') '--------','------------','----','---------'
      write(u6,'("DEBUG> ",A8,1X,A12,1X,A4,1X,A9)') 'task ID ',' ip1 range  ','ip3 ','#elements'
      write(u6,'("DEBUG> ",A8,1X,A12,1X,A4,1X,A9)') '--------','------------','----','---------'
      call xFlush(u6)
    end if
  end if

  !-SVC20100301: initialize the series of subtasks
  call Init_Tsk(ID,nSubTasks)

  myBuffer = 0
  nFlushed = 0

  !! loop start
  do
    !-SVC20100908: first check: can I actually do any task?
    !if (NG3-iG3OFF < nbuf1*ntri2) goto 501
    !-SVC20100831: initialize counter for offset into G3
    !-SVC20100302: BEGIN SEPARATE TASK EXECUTION
    !write(u6,*) rsv_tsk(id,isubtask)
#   ifdef _MOLCAS_MPP_
    if (is_real_par()) then
      !! do the same tasks here and in mkfg3
      iSubTask = iTasks_grad(iTask_loc)
      if (iSubTask == 0) exit
    else
#   endif
      if (.not. Rsv_Tsk(ID,iSubTask)) exit
#   ifdef _MOLCAS_MPP_
    end if
#   endif

    myTask = nTasks
    do iTask=1,nTasks
      iBuf = iSubTask-TaskList(iTask,4)
      if (iBuf <= 0) then
        myTask = iTask-1
        exit
      end if
    end do
    iTask = myTask

    iOffSet = TaskList(iTask,4)

    !-SVC20100310: one task handles a range of ip1 values
    !-that are in the buffer and one ip3 value, for which
    !-a loop over ip2 values is then executed.
    ip1sta = TaskList(iTask,1)
    ip1end = TaskList(iTask,2)
    ip3 = iSubTask-iOffSet

    !-SVC20100301: fill the buffer with sigma vectors if they
    !-have not been computed yet, else just get the number of
    !-sigma vectors in the buffer.
    !write(u6,*) 'myBuffer,iTask = ',myBuffer,iTask
    if (myBuffer /= iTask) then
      !! Compute left derivative and DEPSA contributions of the buffers before this one
      call Flush_Buffers(iTask-1)
      nFlushed = max(nFlushed,iTask-1)
      ibuf1 = 0
      do ip1loc=TaskList(iTask,1),TaskList(iTask,2)
        itlev = idx2ij(1,ip1loc)
        iulev = idx2ij(2,ip1loc)
        if (Mul(CI_Lib_Space(istate)%ISm(itlev),CI_Lib_Space(istate)%ISm(iulev)) /= isp1) cycle
        ibuf1 = ibuf1+1
        ip1_buf(ibuf1) = ip1loc
        BUF1(1:nsgm1,ibuf1) = Zero
        call CI_Lib_Epq_Psi(istate,IULEV,ITLEV,One,CI_Lib_Space(iState)%STSym,CI,BUF1(:,ibuf1),TAG_CI)
      end do
      myBuffer = iTask
      DTU(1:MXCI,1:ibuf1) = Zero
      if (IFF == 1) DAB(1:MXCI,1:ibuf1) = Zero
    else
      ibuf1 = TaskList(iTask,3)
    end if
    !-SVC20100301: necessary batch of sigma vectors is now in the buffer

    ! The ip1 buffer could be the same on different processes
    ! so only compute the G1 contribution when ip3 is 1, as
    ! this will only be one task per buffer.
    if ((issg1 == CI_Lib_Space(iState)%STSym) .and. (ip3 == 1)) then
      !! buf1 = <Psi0|E_ip1|I>
      !! <0|E_{tu}I> = <I|E_{ut}|0>
      !write(u6,*) 'ib loop'
      do ib=1,ibuf1
        idx = ip1_buf(ib)
        itlev = idx2ij(1,idx)
        iulev = idx2ij(2,idx)
        it = CI_Lib_Space(istate)%L2Act(itlev)
        iu = CI_Lib_Space(istate)%L2Act(iulev)
        !write(u6,'('itlev,iulev,it,iu = ',4i3)') itlev,iulev,it,iu
        !! DG1 contribution
        SCAL = DG1(iT,iU)+DG1(iU,iT)
        CLag(1:nsgm1) = CLag(1:nsgm1)+SCAL*BUF1(1:nsgm1,ib)

        if (IFF == 1) then
          !! left derivative of DF1
          DTU(1:nsgm1,ib) = DTU(1:nsgm1,ib)+DF1(it,iu)*BUFD(1:nsgm1)*CI(1:nsgm1)
          !! right derivative of DF1
          CLag(1:nsgm1) = CLag(1:nsgm1)+DF1(it,iu)*BUF1(1:nsgm1,ib)*BUFD(1:nsgm1)
        end if
        !G1(it,iu) = DDOT_(nsgm1,ci,1,work(lto),1)
        !if (IFF /= 0) then
        !  F1sum = sum(CI(1:nsgm1)*work(lto:lto+nsgm1-1)*bufd(1:nsgm1))
        !  F1(it,iu) = F1sum-EPSA(iu)*G1(it,iu)
        !end if
      end do
    end if

    !ip3mx = ntri2
    !if (ip1end <= ntri2) ip3mx = ip1end
    !if (ip1sta > ntri2) ip3mx = ntri1
    !-SVC20100309: loop over ip3, ip2
    !do ip3=1,ip3mx

    !-SVC20100309: PAM's magic formula
    !iCnt = iSubTask-iOffSet
    !ip3 = int(real(ntri2,kind=wp)+OneHalf-sqrt((real(ntri2,kind=wp)+Half)**2-2*iCnt+1.0e-6_wp))
    !ip2 = iCnt-((ip3-1)*ntri2-nTri_Elem(ip3-2)+ip3-1

    !-SVC20100309: use simpler procedure by keeping inner ip2-loop intact

    !write(u6,*) 'ip3 = ',ip3
    !CALL TIMING(CPTF0,CPE,TIOTF0,TIOE)
    iq1 = icnj(ip3)
    ! The indices corresponding to pair index p3:
    iylev = idx2ij(1,ip3)
    izlev = idx2ij(2,ip3)
    isyz = Mul(CI_Lib_Space(istate)%ISm(iylev),CI_Lib_Space(istate)%ISm(izlev))
    issg2 = Mul(isyz,CI_Lib_Space(iState)%STSym)
    nsgm2 = CI_Lib_Space(istate)%nCSF(issg2)
    iy = CI_Lib_Space(istate)%L2Act(iylev)
    iz = CI_Lib_Space(istate)%L2Act(izlev)
    buf2(1:nsgm2) = Zero
    call CI_Lib_Epq_Psi(istate,IYLEV,IZLEV,One,CI_Lib_Space(iState)%STSym,CI,BUF2,TAG_CI)
    TAG_BUF2 = CI_New_Tag()
    DYZ(1:nsgm1) = Zero
    if (issg2 == issg1) then
      do ib=1,ibuf1
        idx = ip1_buf(ib)
        itlev = idx2ij(1,idx)
        iulev = idx2ij(2,idx)
        it = CI_Lib_Space(istate)%L2Act(itlev)
        iu = CI_Lib_Space(istate)%L2Act(iulev)

        ScalG = DG2(iT,iU,iY,iZ)
        ScalF = DF2(iT,iU,iY,iZ)
        if ((ScalG == Zero) .and. (ScalF == Zero)) cycle

        !! left derivative
        !! Note that DTU = (ScalG+ScalF*BUFD)*BUF2 = ScalG*BUF2 + DAB*BUFD
        DTU(1:nsgm1,ib) = DTU(1:nsgm1,ib)+ScalG*BUF2(1:nsgm1)

        !! right derivative, saved in DYZ for Eyz
        if (IFF == 1) then
          DYZ(1:nsgm1) = DYZ(1:nsgm1)+(ScalG+ScalF*BUFD(1:nsgm1))*BUF1(1:nsgm1,ib)
        else
          DYZ(1:nsgm1) = DYZ(1:nsgm1)+ScalG*BUF1(1:nsgm1,ib)
        end if

        !! For DEPSA
        if (IFF == 1) DAB(1:nsgm1,ib) = DAB(1:nsgm1,ib)+ScalF*BUF2(1:nsgm1)
      end do
    end if
    nbtot = 0

    !! Prepare for DEPSA for the -epsa(iv) term with square
    iG3bk = iG3OFF
    NVEC = 0
    do ixlev0=1,nlev
      iG3OFF = iG3bk
      do ip2=ip3,ntri2
        ivlev = idx2ij(1,ip2)
        ixlev = idx2ij(2,ip2)
        isvx = Mul(CI_Lib_Space(istate)%ISm(ivlev),CI_Lib_Space(istate)%ISm(ixlev))
        if (isvx /= Mul(issg1,issg2)) cycle
        !-----------
        ! Max and min values of index p1:
        ip1mx = ntri2
        if (ip3 <= ntri1) then
          ip1mx = nlev2
          if (ip2 > ntri1) ip1mx = iq1
        end if
        ip1mn = max(ip2,ip1sta)
        ip1mx = min(ip1mx,ip1end)
        ! The corresponding locations in the Sgm1 buffer:
        ibmn = 999999
        ibmx = -999999
        do ib=ibuf1,1,-1
          ip1 = ip1_buf(ib)
          if (ip1 >= ip1mn) ibmn = ib
        end do
        do ib=1,ibuf1
          ip1 = ip1_buf(ib)
          if (ip1 <= ip1mx) ibmx = ib
        end do
        nb = ibmx-ibmn+1
        if (nb <= 0) cycle
        if (ixlev == ixlev0) then
          NVEC = NVEC+1
          IVLEV_tmp(NVEC) = ivlev
          IXLEV_tmp(NVEC) = ixlev
          ICOL_tmp(NVEC) = ivlev
          if (IFF /= 1) ICOL_tmp(NVEC) = NVEC
          iG3Off_tmp(NVEC) = iG3OFF
          ib_tmp(1,NVEC) = ibmn
          ib_tmp(2,NVEC) = ibmx
          nbtot = nbtot+nb
        end if
        iG3OFF = iG3OFF+nb
      end do
      ! For IFF=0, the members of the next x (at most ixlev0+1) are added to BUFX if they fit
      if ((IFF /= 1) .and. (ixlev0 < nlev)) then
        if (NVEC+ixlev0+1 <= nbufx) cycle
      end if
      if (NVEC == 0) cycle

      ! BUFX(I,a) = <I|EaxEyz|0>
      ! IFF = 1: a = 1..nlev for x = ixlev0
      ! IFF = 0: a = column for each member (v,x)
      NCOL = nlev
      if (IFF /= 1) NCOL = NVEC
      BUFX(1:nsgm1,1:NCOL) = Zero
      if (IFF == 1) then
        do ivlev=1,nlev
          call CI_Lib_Epq_Psi(istate,IVLEV,IXLEV0,One,CI_Lib_Space(iState)%STSym,BUF2,BUFX(:,ivlev),TAG_BUF2)
        end do
      else
        do IVEC=1,NVEC
          call CI_Lib_Epq_Psi(istate,IVLEV_tmp(IVEC),IXLEV_tmp(IVEC),One,CI_Lib_Space(iState)%STSym,BUF2,BUFX(:,IVEC),TAG_BUF2)
        end do
      end if

      ! Construct DG3 and DF3 matrices that are convenient for DGEMM
      ! CG(v,tu) = DG3(tuvxyz)-EPSA(v)*DF3(tuvxyz) (v is the column of BUFX)
      ! CF(v,tu) = DF3(tuvxyz)
      ibmn = minval(ib_tmp(1,1:NVEC))
      ibmx = maxval(ib_tmp(2,1:NVEC))
      CG(1:NCOL,ibmn:ibmx) = Zero
      if (IFF == 1) CF(1:nlev,ibmn:ibmx) = Zero
      do IVEC=1,NVEC
        ivlev = IVLEV_tmp(IVEC)
        iG3 = iG3Off_tmp(IVEC)
        nb = ib_tmp(2,IVEC)-ib_tmp(1,IVEC)+1
        CG(ICOL_tmp(IVEC),ib_tmp(1,IVEC):ib_tmp(2,IVEC)) = DG3(iG3+1:iG3+nb)
        if (IFF == 1) then
          CF(ivlev,ib_tmp(1,IVEC):ib_tmp(2,IVEC)) = DF3(iG3+1:iG3+nb)
          CG(ivlev,ib_tmp(1,IVEC):ib_tmp(2,IVEC)) = CG(ivlev,ib_tmp(1,IVEC):ib_tmp(2,IVEC)) &
                                                    -EPSA(CI_Lib_Space(istate)%L2Act(ivlev))*CF(ivlev,ib_tmp(1,IVEC):ib_tmp(2,IVEC))
        end if
      end do
      nb = ibmx-ibmn+1

      ! ----- left derivative

      ! <I|EvxEyz|0>*(Dtuvxyz-EPSA(v)*Ftuvxyz); the BUFD part is added from DAB in LEFT_DEPSA
      call DGEMM_('N','N',nsgm1,nb,NCOL,One,BUFX,MXCI,CG(1,ibmn),nbufx,One,DTU(1,ibmn),MXCI)
      if (IFF == 1) then
        ! DEPSA of the BUFD term
        call DGEMM_('N','N',nsgm1,nb,nlev,One,BUFX,MXCI,CF(1,ibmn),nlev,One,DAB(1,ibmn),MXCI)

        ! DEPSA of the -EPSA(v) term
        ! DEPSA(ab) = -<0|Etu|I><I|EaxEyz|0>*DF3_{tubxyz}
        ! 1. BUFF(a,tu) = BUFX(I,a)*BUF1(I,tu) = <0|Etu|I><I|EaxEyz|0>
        call DGEMM_('T','N',nlev,nb,nsgm1,One,BUFX,MXCI,BUF1(1,ibmn),MXCI,Zero,BUFF,nlev)
        ! 2. DEPSA(ab) = -BUFF(a,tu)*CF(b,tu) = -<0|EtuEaxEyz|0>*DF3(tubxyz)
        call DGEMM_('N','T',nlev,nlev,nb,-One,BUFF,nlev,CF(1,ibmn),nlev,One,DEPSA,nlev)
      end if

      ! ----- right derivative

      ! BUFX is overwritten with BUFX(I,v) = <I|Etu|0>*(Dtuvxyz+(BUFD(I)-EPSA(v))*Ftuvxyz)
      Scal = Zero
      if (IFF == 1) then
        call DGEMM_('N','T',nsgm1,nlev,nb,One,BUF1(1,ibmn),MXCI,CF(1,ibmn),nlev,Zero,BUFX,MXCI)
        do IVEC=1,NVEC
          BUFX(1:nsgm1,IVLEV_tmp(IVEC)) = BUFX(1:nsgm1,IVLEV_tmp(IVEC))*BUFD(1:nsgm1)
        end do
        Scal = One
      end if
      call DGEMM_('N','T',nsgm1,NCOL,nb,One,BUF1(1,ibmn),MXCI,CG(1,ibmn),nbufx,Scal,BUFX,MXCI)

      !! right derivative (2): <0|EtuEvx|I>*Dtuvxyz
      do IVEC=1,NVEC
        call CI_Lib_Epq_Psi(istate,IXLEV_tmp(IVEC),IVLEV_tmp(IVEC),One,CI_Lib_Space(iState)%STSym,BUFX(:,ICOL_tmp(IVEC)),DYZ, &
                            CI_No_Reuse)
      end do
      NVEC = 0
    end do !! end of ixlev0 loop

    !! Complete the right derivative contribution:
    !! <0|EtuEyz|I> and <0|EtuEvxEyz|I>
    call CI_Lib_Epq_Psi(istate,IZLEV,IYLEV,One,CI_Lib_Space(iState)%STSym,DYZ,CLAG,CI_No_Reuse)

    if (iPrGlb >= DEBUG) then
      write(u6,'("DEBUG> ",I8,1X,"[",I4,"..",I4,"]",1X,I4,1X,I9)') iSubTask,ip1sta,ip1end,ip3,nbtot
      call xFlush(u6)
    end if
    iTask_loc = iTask_loc+1

    !SVC: The master node now continues to only handle task scheduling,
    !     needed to achieve better load balancing. So it exits from the task
    !     list.  It has to do it here since each process gets at least one
    !     task.

  end do
  !-SVC20100301: end of the task

  !! Final (the last task) left derivative and DEPSA contributions
  call Flush_Buffers(nTasks)
  nFlushed = max(nFlushed,nTasks)

  !-SVC20100302: no more tasks, wait here for the others, then proceed
  ! with next symmetry
  call Free_Tsk(ID)

  if (iPrGlb >= DEBUG) then
    if (nSubTasks > 0) write(u6,'("DEBUG> ",A8,1X,A12,1X,A4,1X,A9)') '--------','------------','----','---------'
  end if

! End of sectioning loop over symmetry of Sgm1 wave functions.
end do

#ifdef _MOLCAS_MPP_
if (is_real_par() .and. (iTask_loc-1 /= nTasks_grad)) then
  write(u6,*)
  write(u6,*) 'Somehow, the number of tasks in mkfg3 and derfg3 is not consistent...'
  write(u6,*) 'probably, bug'
  write(u6,*) '# of tasks in  mkfg3 = ',nTasks_grad
  write(u6,*) '# of tasks in derfg3 = ',iTask_loc-1
  call abend()
end if
#endif

call mma_deallocate(idx2ij)
call mma_deallocate(icnj)
call mma_deallocate(ip1_buf)

call mma_deallocate(TASKLIST)
! free CI buffers
call mma_deallocate(BUF1)
call mma_deallocate(BUF2)
call mma_deallocate(BUFD)

call mma_deallocate(ib_tmp)
call mma_deallocate(iG3Off_tmp)
call mma_deallocate(IVLEV_tmp)
call mma_deallocate(IXLEV_tmp)
call mma_deallocate(ICOL_tmp)
call mma_deallocate(BUFF)
call mma_deallocate(CF)
call mma_deallocate(CG)

call mma_deallocate(DTU)
call mma_deallocate(DYZ)
call mma_deallocate(DAB)

call mma_deallocate(BUFX)

contains

subroutine Flush_Buffers(jLast)

  integer(kind=iwp), intent(in) :: jLast
  integer(kind=iwp) :: ip1loc, jTask

  do jTask=nFlushed+1,jLast
    if (jTask == myBuffer) then
      call LEFT_DEPSA(.true.)
    else if (IFF == 1) then
      ibuf1 = 0
      do ip1loc=TaskList(jTask,1),TaskList(jTask,2)
        itlev = idx2ij(1,ip1loc)
        iulev = idx2ij(2,ip1loc)
        if (Mul(CI_Lib_Space(istate)%ISm(itlev),CI_Lib_Space(istate)%ISm(iulev)) /= isp1) cycle
        ibuf1 = ibuf1+1
        ip1_buf(ibuf1) = ip1loc
      end do
      DAB(1:MXCI,1:ibuf1) = Zero
      call LEFT_DEPSA(.false.)
    end if
  end do

end subroutine Flush_Buffers

subroutine LEFT_DEPSA(have_task)

  logical(kind=iwp), intent(in) :: have_task ! this process has subtasks of the buffer (BUF1, DTU, and DAB)
  integer(kind=iwp) :: IALEVloc, IBLEVloc, ibloc

  if (have_task) then
    do ibloc=1,ibuf1
      idx = ip1_buf(ibloc)
      itlev = idx2ij(1,idx)
      iulev = idx2ij(2,idx)
      !! left derivative
      if (IFF == 1) DTU(1:nsgm1,ibloc) = DTU(1:nsgm1,ibloc)+DAB(1:nsgm1,ibloc)*BUFD(1:nsgm1)
      call CI_Lib_Epq_Psi(istate,ITLEV,IULEV,One,CI_Lib_Space(iState)%STSym,DTU(1,ibloc),CLAG,CI_No_Reuse)
    end do
  end if
  if (IFF /= 1) return

  !! DEPSA contribution: sum DAB over the processes, and then each process takes every nProcs-th column
# ifdef _MOLCAS_MPP_
  if (Is_Real_Par()) call GADGOP(DAB,MXCI*ibuf1,'+')
# endif

  do ibloc=MyRank+1,ibuf1,nProcs
    idx = ip1_buf(ibloc)
    itlev = idx2ij(1,idx)
    iulev = idx2ij(2,idx)
    if (.not. have_task) then
      BUF1(1:nsgm1,ibloc) = Zero
      call CI_Lib_Epq_Psi(istate,IULEV,ITLEV,One,CI_Lib_Space(iState)%STSym,CI,BUF1(:,ibloc),TAG_CI)
    end if
    TAG_DAB = CI_New_Tag()
    do IALEVloc=1,NLEV
      do IBLEVloc=1,NLEV
        BUF2(1:nsgm1) = Zero
        call CI_Lib_Epq_Psi(istate,IALEVloc,IBLEVloc,One,CI_Lib_Space(iState)%STSym,DAB(1,ibloc),BUF2,TAG_DAB)
        DEPSA(IALEVloc,IBLEVloc) = DEPSA(IALEVloc,IBLEVloc)+dot_product(BUF1(1:nsgm1,IBloc),BUF2(1:nsgm1))
      end do
    end do
  end do

end subroutine LEFT_DEPSA

end subroutine DERFG3
