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
! Copyright (C) Per Ake Malmqvist                                      *
!               Steven Vancoillie                                      *
!***********************************************************************

subroutine MKFG3_Core(Boxed,mkF,CI,nCI,G1,F1,G2,F2,G3,F3,idxG3,NLEV,nG1,nG2,nG3)
! MKFG3 for the vector CI of the product state iPrd = CI_Lib_Prod_State(1)
! (GAS: the reference embedded in its relaxed space; else the reference).
! Boxed (GAS only): the products only where they can be non-zero, and G3/F3
! only for the elements that can be non-zero (see IBOX below); else the
! products in the whole space and all elements.

use Index_Functions, only: nTri_Elem
use Symmetry_Info, only: Mul
use PrintLevel, only: DEBUG, USUAL, VERBOSE
use CI_Lib_Core, only: CI_Lib_Epq_Psi, CI_Lib_Prod_Allowed, CI_Lib_Prod_Boxes, CI_Lib_Prod_Boxes_Free, CI_Lib_Prod_Shifts, &
                       CI_Lib_Prod_State, CI_Lib_Work_Begin, CI_Lib_Work_DMul, CI_Lib_Work_Dot, CI_Lib_Work_End, CI_Lib_Work_Epq, &
                       CI_Lib_Work_Put, CI_New_Tag, SG_Box_Gather, SG_Box_Type
use CI_Lib_Info, only: CI_Lib_Space
use caspt2_global, only: do_grad, iPrGlb, iTasks_grad, nbuf1_grad, nStpGrd, nTasks_grad
use caspt2_module, only: EPSA, nAshT, nBasT, nSym
use Task_Manager, only: Free_Tsk, Init_Tsk, Rsv_Tsk
#ifdef _MOLCAS_MPP_
use Para_Info, only: Is_Real_Par
#endif
use BLAS_wrappers, only: ddot_, dgemm_, dnrm2_
use stdalloc, only: mma_allocate, mma_deallocate, mma_MaxDBLE
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6, byte, RtoB

implicit none
logical(kind=iwp), intent(in) :: Boxed, mkF
integer(kind=iwp), intent(in) :: nCI, NLEV, nG1, nG2
real(kind=wp), intent(in) :: CI(nCI)
integer(kind=iwp), intent(inout) :: nG3
real(kind=wp), intent(out) :: G1(NLEV,NLEV), F1(NLEV,NLEV), G2(NLEV,NLEV,NLEV,NLEV), F2(NLEV,NLEV,NLEV,NLEV), G3(nG3), F3(nG3)
integer(kind=byte), intent(out) :: idxG3(6,nG3)
integer(kind=iwp) :: CT, CTF, I, IB, IBMN, IBMX, IBUF, IBUF1, ID, IDX, IG3, IG3OFF, IG3STA, IL, IOFFSET, IP1, IP1END, IP1I, IP1MN, &
                     IP1MX, IP1STA, IP2, IP3, iPrd, IQ1, IS, ISP1, ISSG1, ISSG2, ISTU, ISUBTASK, iSum(2), ISVX, ISYZ, IT, ITASK, &
                     ITLEV, IU, IULEV, IV, IVLEV, IX, IXLEV, IY, IYLEV, IZ, IZLEV, J, JDX, LDB, MEMBAT, MEMMAX, MEMMAX_SAFE, MXCI, &
                     MXTASK, MYBUFFER, MYTASK, NB, NBAT, NBATMX, NBD, NBLIM, NBTOT, NBUF1, NCMP, NCOL, NLEV2, NSGM1, NSGM2, NSKIP, &
                     NSUBTASKS, NTASKS, NTRI1, NTRI2, TAG_BUF2, TAG_CI
real(kind=wp) :: DF1, DF2, DF3, DG1, DG2, DG3, Shift0(1)
logical(kind=iwp) :: GPU, GPU_OK, Redo
integer(kind=iwp), allocatable :: BAT_IDX(:,:), IBOX(:), ICNJ(:), ICOL(:), IDX2IJ(:,:), IJ2IDX(:,:), IP1_BUF(:), ISHF(:,:), &
                                  LPOS(:,:), LSTP(:,:,:), LSTQ(:,:,:), NBX1(:), NLST(:,:), SHF(:,:), TASKLIST(:,:)
real(kind=wp), allocatable :: BUF1(:,:), BUF2(:), BUFD(:), BUFDB(:,:), BUFK(:), BUFR(:,:), BUFT(:,:), BUFX(:), RG(:,:), SHIFT(:)
type(SG_Box_Type), allocatable :: BOX(:,:)
integer(kind=iwp), parameter :: istate = 1
! GPU (E_pq products on the device, CI_Lib_Work_*): the columns of the work
! matrix: CI, BufD*CI, BUF2, BufD*BUF2, BufD, then BUF1 (nbuf1 columns), the
! batch of ket vectors BUFT (NBD columns, CT on) and with mkF their products
! with H0-e_v (NBD columns, CTF on)
integer(kind=iwp), parameter :: CCI = 1, CDCI = 2, CB2 = 3, CDB2 = 4, CD = 5, CB1 = 6

! IJ2IDX, IDX2IJ, ICNJ, IP1_BUF: translation tables for levels i,j to and from pair indices idx
! BUFR: result buffer, maximum size is the largest possible ip1 range,
! which is set to nbuf1 later, i.e. a maximum of nlev2 <= mxlev**2,
! times the number of columns of BUFT
! BUFT: batch of NBATMX ket vectors E_ip2 E_ip3|Psi0> (and with mkF their
! products with H0-e_v, interleaved: column 2k-1 G, 2k F), contracted with
! BUF1 in one DGEMM; BAT_IDX(1:4,k) = ibmn, nb, iv, ix of the k-th one,
! BAT_IDX(5,k) its place in the operator list 2 (GPU)
! GPU: the operators of the buffers on the device, by pair symmetry s:
! list 1, E_ut of BUF1 (pair index ip1 = (t,u)); list 2, E_yz of BUF2 and E_vx
! of BUFT (ip = (y,z) resp. (v,x)); LSTP(k,s,l), LSTQ(k,s,l), k = 1..NLST(s,l),
! the levels of the operators in the order of the pair index, LPOS(ip,l) the
! place of the pair ip in its list. The G3 order, the tasks and nbuf1 are those
! of the CPU path; a task the GPU could not complete is done again on the CPU.

! Boxed: E_pq|Psi0> is zero outside the box P + s of the GAS space P, where
! s = SHF(:,ISHF(p,q)) is the change of the electron counts of the partitions
! (CI_Lib_Prod_Shifts). BOX(s,issg) lists the CSFs of the box, by symmetry
! (nCSF of them). BUF1 and BUFT hold only the components in the box
! of the bra E_ut|Psi0> (leading dimension LDB, the largest box). The columns
! of BUF1 are grouped by box: the ib-th operator E_ut of ip1_buf has the box
! IBOX(ib) and the column ICOL(ib); NBX1(s) columns have the box s. NCMP: the
! largest number of bra boxes that a ket vector E_vx E_yz|Psi0> can overlap
! (1 for a GAS with fixed numbers of electrons); BUFT has a batch for each.
! BUFDB: BUFD in each box; BUFK: E_vx E_yz|Psi0>; BUFX: a vector in a box.

! Put in zeroes. Recognize special cases:
if (nlev == 0) return

! the state of the products and its largest CI length
iPrd = CI_Lib_Prod_State(iState)
MXCI = maxval(CI_Lib_Space(iPrd)%nCSF(1:nSym))

! tags of the CI vectors for CI_Lib_Epq_Psi (CI is fixed, BUF2 changes per ip3)
TAG_CI = CI_New_Tag()

G1(:,:) = Zero
G2(:,:,:,:) = Zero
G3(:) = Zero
if (mkF) then
  F1(:,:) = Zero
  F2(:,:,:,:) = Zero
  F3(:) = Zero
end if

if (CI_Lib_Space(iState)%nActEl == 0) return

! This should not happen, but...
if (NCI == 0) return

! Here, for regular CAS or RAS cases.

call mma_allocate(IJ2IDX,nLev,nLev,Label='IJ2IDX')
call mma_allocate(IDX2IJ,2,nLev**2,Label='IDX2IJ')
call mma_allocate(ICNJ,nLev**2,Label='ICNJ')
IJ2IDX(:,:) = -1
IDX2IJ(:,:) = -1
ICNJ(:) = -1

! Special pair index idx2ij allows true RAS cases to be handled:
nlev2 = nlev**2
ntri1 = nTri_Elem(nlev-1)
ntri2 = nTri_Elem(nlev)
idx = 0
do i=1,nlev-1
  do j=i+1,nlev
    ! i<j
    idx = idx+1
    ij2idx(i,j) = idx
    idx2ij(1,idx) = i
    idx2ij(2,idx) = j
    ! i>j
    jdx = nlev2+1-idx ! note the reverse indexation, ...-idx!
    ij2idx(j,i) = jdx
    idx2ij(1,jdx) = j
    idx2ij(2,jdx) = i
  end do
end do
! i=j
do i=1,nlev
  idx = ntri1+i
  ij2idx(i,i) = idx
  idx2ij(1,idx) = i
  idx2ij(2,idx) = i
end do
! Loop over the compond index, idx, corresponding to (i,j) and
! tabulate in icnj(idx) the compound index jdx that corresponds
! to the pair (j,i)
do idx=1,nlev2
  i = idx2ij(1,idx)
  j = idx2ij(2,idx)
  icnj(idx) = ij2idx(j,i)
end do

call mma_deallocate(IJ2IDX)

LDB = MXCI
NCMP = 1
nSkip = 0
if (Boxed) then
  ! (not in Box_Init: with the tables allocated by a call in a contained
  ! procedure, nvfortran 26.3 used wrong bounds for sections such as SHF(:,i))
  call CI_Lib_Prod_Shifts(iState,ISHF,SHF,NCMP)
  call CI_Lib_Prod_Boxes(iState,SHF,BOX)
  call Box_Init()
end if

call mma_MaxDBLE(memmax)
#ifdef _MOLCAS_MPP_
if (Is_Real_Par()) call GAIGOP_SCAL(memmax,'min')
#endif

! Use *almost* all remaining memory:
memmax_safe = int(real(memmax,kind=wp)*0.95_wp,kind=iwp)

! Buffers to compute CI expansion vectors into:
! <Psi0|E_ip1 | E_ip2 E_ip3|Psi0>
! buf1: bra buffer with E_ip1 excitations of Psi0
!       holds multiple CI vectors (allowed by memory)
! buf2: ket buffer for an E_ip3 excitation of Psi0
! buft: ket buffer for an E_ip2 excitation of E_ip3|Psi0>
! bufd: diagonal matrix elements to compute the F matrix
nbuf1 = max(1,min(nlev2,(memmax_safe-3*mxci)/mxci))
! (Boxed: BUF2, BUFD and BUFK in the whole space, the rest in the boxes; at
! least one ket vector per batch and its product with H0)
if (Boxed) nbuf1 = max(1,min(nlev2,(memmax_safe-3*mxci-(size(BOX,1,kind=iwp)+2*NCMP+1)*LDB)/LDB))
!! if gradient, nbuf1 must be consistent here and in derfg3
if (do_grad .or. (nStpGrd == 2)) then
  !! Compute approximate available memory in derfg3
  !! allocated in DENS
  memmax_safe = memmax_safe-16*NBAST**2-3*NASHT**2
  !! allocated (additionally) in CLagX
  memmax_safe = memmax_safe-2*(NG1+NG2)-NG3
  nbuf1 = max(1,min(nlev2,(memmax_safe-(3+nlev)*mxci)/mxci/3))
  nbuf1_grad = nbuf1
end if
! the batch of ket vectors takes what is left (BUFT was counted in nbuf1)
NCOL = 1
if (mkF) NCOL = 2

! The E_pq products on the GPU (if the CI library may use it): one process,
! no gradient (the densities of gradient runs stay on the CPU, only their CI
! derivatives use the GPU, see DERFG3). BUF1 and
! BUFT are then not needed on the host (only if the GPU fails, GPU_Off)
GPU = .not. (do_grad .or. (nStpGrd == 2))
! (not for a GAS reference: the products in its relaxed space stay on the CPU)
GPU = GPU .and. (iPrd == iState)
#ifdef _MOLCAS_MPP_
if (Is_Real_Par()) GPU = .false.
#endif
NBD = 0
if (GPU) then
  NBD = min(64,ntri2)
  CT = CB1+nbuf1
  CTF = CT+NBD
  call CI_Lib_Work_Begin(iState,MXCI,CB1-1+nbuf1+NCOL*NBD,GPU)
  if (GPU) call CI_Lib_Work_Put(CCI,nCI,CI,GPU)
  if (.not. GPU) then
    call CI_Lib_Work_End()
    NBD = 0
  end if
end if

if (.not. GPU) call mma_allocate(BUF1,LDB,NBUF1,LABEL='BUF1')
call mma_allocate(BUF2,MXCI,LABEL='BUF2')
call mma_allocate(BUFD,MXCI,LABEL='BUFD')
if (Boxed) then
  call mma_allocate(BUFK,MXCI,Label='BUFK')
  call mma_allocate(BUFX,LDB,Label='BUFX')
  if (mkF) call mma_allocate(BUFDB,LDB,size(BOX,1,kind=iwp),Label='BUFDB')
  call mma_allocate(RG,nbuf1,NCOL,Label='RG')
end if
NBATMX = 0
if (.not. GPU) call Alloc_BUFT()
NBLIM = NBATMX
if (GPU) then
  NBLIM = NBD
  call mma_allocate(LSTP,nlev2,nSym,2,Label='LSTP')
  call mma_allocate(LSTQ,nlev2,nSym,2,Label='LSTQ')
  call mma_allocate(NLST,nSym,2,Label='NLST')
  call mma_allocate(LPOS,nlev2,2,Label='LPOS')
  call mma_allocate(RG,nbuf1,NCOL,Label='RG')
  call mma_allocate(SHIFT,NBD,Label='SHIFT')
  NLST(:,:) = 0
  do idx=1,nlev2
    i = idx2ij(1,idx)
    j = idx2ij(2,idx)
    is = Mul(CI_Lib_Space(istate)%ISm(i),CI_Lib_Space(istate)%ISm(j))
    do il=1,2
      NLST(is,il) = NLST(is,il)+1
      LPOS(idx,il) = NLST(is,il)
    end do
    ! list 1: E_ji (E_ut of ip1 = (t,u)); list 2: E_ij
    LSTP(NLST(is,1),is,1) = j
    LSTQ(NLST(is,1),is,1) = i
    LSTP(NLST(is,2),is,2) = i
    LSTQ(NLST(is,2),is,2) = j
  end do
end if
Shift0(1) = Zero
Redo = .false.
iG3Sta = 0
call mma_allocate(BAT_IDX,5,max(NBATMX,NBD),LABEL='BAT_IDX')

!-SVC20100301: calculate maximum number of tasks possible
MXTASK = (NTRI2-1)/NBUF1+1+(NTRI1-1)/NBUF1+1
call mma_allocate(TaskList,mxTask,4,LABEL='TaskList')

if (iPrGlb >= VERBOSE) then
  write(u6,*)
  write(u6,'(2X,A)') 'Constructing G3/F3'
  write(u6,'(2X,A,F16.9,A)') ' memory avail: ',real(memmax*RtoB,kind=wp)*1.0e-9_wp,' GB'
  write(u6,'(2X,A,F16.9,A)') ' memory used:  ',real((nbuf1*LDB+3*MXCI)*RtoB,kind=wp)*1.0e-9_wp,' GB'
end if

call mma_allocate(ip1_buf,nlev2,Label='ip1_buf')
call mma_allocate(bufr,nlev2,NCOL*max(NBATMX,NBD),Label='bufr')

!! For gradients, iTasks_grad has the sequence of subtasks executed below so that derfg3 processes exactly the same batching
if (do_grad .or. (nStpGrd == 2)) then
  nTasks_grad = 0
  !! This nTasks_grad is the largest number of tasks; the actual number is smaller if parallel
  do issg1=1,nsym
    call build_TaskList(issg1,nTasks,nSubTasks)
    nTasks_grad = nTasks_grad+nSubTasks
  end do
  call mma_deallocate(iTasks_grad,safe='*')
  !! (one more for the zero that ends the list, also if one process executes all of them)
  call mma_allocate(iTasks_grad,nTasks_grad+1,Label='Tasks_grad')
  iTasks_grad(:) = 0
  nTasks_grad = 0
end if

!***********************************************************************
!                                                                      *
! A *very* long loop over the symmetry of Sgm1 = E_ut Psi as segmentation.
! This also allows precomputing the Hamiltonian (H0) diagonal elements.

iG3OFF = 0
Symmetry_Loop: do issg1=1,nsym   ! Symmetry index of E_ut/0>

  isp1 = Mul(issg1,CI_Lib_Space(iState)%STSym)       ! Symmetry index of E_ut

  ! form: H0_I = \sum_t e_{t}  |I><I|E_{tt}|I><I|

  ! Note: this only works if the Fock matrix is presented in the
  ! block diagonal form. i.e. in the pseudo canonical basis.

  nsgm1 = CI_Lib_Space(iPrd)%nCSF(issg1)
  if (mkF) call H0DIAG_CASPT2(iPrd,ISSG1,BUFD,nsgm1)
  if (GPU .and. mkF) then
    ! BufD and BufD*CI on the device
    call CI_Lib_Work_Put(CD,nsgm1,BUFD,GPU_OK)
    if (GPU_OK .and. (issg1 == CI_Lib_Space(iState)%STSym)) call CI_Lib_Work_DMul(CD,nsgm1,1,CCI,CDCI,Shift0,GPU_OK)
    if (.not. GPU_OK) call GPU_Off()
  end if
  if (Boxed .and. mkF) then
    do i=1,size(BOX,1,kind=iwp)
      call SG_Box_Gather(BOX(i,issg1),BUFD,BUFDB(:,i))
    end do
  end if

  ! build the task list for this symmetry (TaskList and ip1_buf) and count the number of larger tasks/inner-loop subtasks.
  call build_TaskList(issg1,nTasks,nSubTasks)

  if (iPrGlb >= VERBOSE) write(u6,'(2X,A,I3,A,I6)') 'Sym: ',issg1,', #Tasks: ',nSubTasks

  if (iPrGlb >= DEBUG) then
    if (nSubTasks > 0) then
      write(u6,'("DEBUG> ",A8,1X,A12,1X,A4,1X,A9)') '--------','------------','----','---------'
      write(u6,'("DEBUG> ",A8,1X,A12,1X,A4,1X,A9)') 'task ID ',' ip1 range  ','ip3 ','#elements'
      write(u6,'("DEBUG> ",A8,1X,A12,1X,A4,1X,A9)') '--------','------------','----','---------'
    end if
  end if

  !-SVC20100301: initialize the series of subtasks
  call Init_Tsk(ID,nSubTasks)

  myBuffer = 0
  Redo = .false.
  do

    ! (Redo: the task again on the CPU, the GPU could not complete it)
    if (.not. Redo) then
      !-SVC20100908: first check: can I actually do any task?
      if ((NG3-iG3OFF) < nbuf1*ntri2) exit
      !-SVC20100831: initialize counter for offset into G3
      !-SVC20100302: BEGIN SEPARATE TASK EXECUTION
      if (.not. Rsv_Tsk(ID,iSubTask)) exit
    end if
    Redo = .false.
    GPU_OK = .true.
    iG3Sta = iG3OFF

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
    if (myBuffer /= iTask) then
      ibuf1 = 0

      do ip1i=ip1sta,ip1end
        itlev = idx2ij(1,ip1i)
        iulev = idx2ij(2,ip1i)

        istu = Mul(CI_Lib_Space(istate)%ISm(itlev),CI_Lib_Space(istate)%ISm(iulev))

        it = CI_Lib_Space(istate)%L2Act(itlev)
        iu = CI_Lib_Space(istate)%L2Act(iulev)

        if (istu == isp1) then
          ibuf1 = ibuf1+1
          ip1_buf(ibuf1) = ip1i
          if (.not. (GPU .or. Boxed)) then
            ! form E_ut |0>
            BUF1(1:nSgm1,iBuf1) = Zero
            call CI_Lib_Epq_Psi(iPrd,IULEV,ITLEV,One,CI_Lib_Space(iState)%STSym,CI,BUF1(:,ibuf1),TAG_CI)
          end if
        end if
      end do
      if (GPU .and. (ibuf1 > 0)) then
        ! E_ut |0> on the device: consecutive in list 1
        call CI_Lib_Work_Epq(istate,1,CI_Lib_Space(iState)%STSym,isp1,NLST(isp1,1),LSTP(1:NLST(isp1,1),isp1,1), &
                             LSTQ(1:NLST(isp1,1),isp1,1),LPOS(ip1_buf(1),1),LPOS(ip1_buf(ibuf1),1),CCI,CB1,GPU_OK)
        if (.not. GPU_OK) then
          call GPU_Redo()
          cycle
        end if
      end if

      if (Boxed) call Box_Fill()

      myBuffer = iTask
    else
      ibuf1 = TaskList(iTask,3)
    end if

    !-SVC20100301: necessary batch of sigma vectors is now in the buffer
    ! The ip1 buffer could be the same on different processes
    ! so only compute the G1 contribution when ip3 is 1, as
    ! this will only be one task per buffer.

    ! form <0| *  E_ut|0> = G_tu and
    !      <0| * H0 * E_ut|0> - e_t G_tu = F1_tu

    if ((issg1 == CI_Lib_Space(iState)%STSym) .and. (ip3 == 1) .and. (GPU .or. Boxed)) then
      if (Boxed) then
        call Box_Dot(1,CI)
      else
        ! the columns CI and BufD*CI, consecutive
        call CI_Lib_Work_Dot(nsgm1,CB1,ibuf1,CCI,NCOL,RG,nbuf1,GPU_OK)
      end if
      if (.not. GPU_OK) then
        call GPU_Redo()
        cycle
      end if
      do ib=1,ibuf1
        idx = ip1_buf(ib)
        it = CI_Lib_Space(istate)%L2Act(idx2ij(1,idx))
        iu = CI_Lib_Space(istate)%L2Act(idx2ij(2,idx))
        G1(it,iu) = RG(ib,1)
        if (mkF) F1(it,iu) = RG(ib,2)-EPSA(iu)*G1(it,iu)
      end do
    else if ((issg1 == CI_Lib_Space(iState)%STSym) .and. (ip3 == 1)) then
      if (mkF) then
        do ib=1,ibuf1
          idx = ip1_buf(ib)
          itlev = idx2ij(1,idx)
          iulev = idx2ij(2,idx)
          it = CI_Lib_Space(istate)%L2Act(itlev)
          iu = CI_Lib_Space(istate)%L2Act(iulev)
          G1(it,iu) = dot_product(CI(1:nsgm1),BUF1(1:nsgm1,ib))
          F1(it,iu) = sum(CI(1:nsgm1)*BUF1(1:nsgm1,ib)*bufd(1:nsgm1))-EPSA(iu)*G1(it,iu)
        end do
      else
        do ib=1,ibuf1
          idx = ip1_buf(ib)
          itlev = idx2ij(1,idx)
          iulev = idx2ij(2,idx)
          it = CI_Lib_Space(istate)%L2Act(itlev)
          iu = CI_Lib_Space(istate)%L2Act(iulev)
          G1(it,iu) = dot_product(CI(1:nsgm1),BUF1(1:nsgm1,ib))
        end do
      end if
    end if

    !ip3mx = ntri2
    !if (ip1end <= ntri2) ip3mx =ip1end
    !if (ip1sta > ntri2) ip3mx =ntri1
    !-SVC20100309: loop over ip3, ip2
    !do ip3=1,ip3mx

    !-SVC20100309: PAM's magic formula
    !iCnt = iSubTask-iOffSet
    !ip3 = int(real(ntri2,kind=wp)+OneHalf-sqrt((real(ntri2,kind=wp)+Half)**2-2*iCnt+1.0e-6_wp))
    !ip2 = iCnt-((ip3-1)*ntri2-nTri_Elem(ip3-2)+ip3-1

    !-SVC20100309: use simpler procedure by keeping inner ip2-loop intact

    iq1 = icnj(ip3)
    ! The indices corresponding to pair index p3:
    iylev = idx2ij(1,ip3)
    izlev = idx2ij(2,ip3)
    isyz = Mul(CI_Lib_Space(istate)%ISm(iylev),CI_Lib_Space(istate)%ISm(izlev))
    issg2 = Mul(isyz,CI_Lib_Space(iState)%STSym)
    iy = CI_Lib_Space(istate)%L2Act(iylev)
    iz = CI_Lib_Space(istate)%L2Act(izlev)
    nsgm2 = CI_Lib_Space(iPrd)%nCSF(issg2)
    if (GPU) then
      ! form <0| E_zy| on the device (list 2)
      call CI_Lib_Work_Epq(istate,2,CI_Lib_Space(iState)%STSym,isyz,NLST(isyz,2),LSTP(1:NLST(isyz,2),isyz,2), &
                           LSTQ(1:NLST(isyz,2),isyz,2),LPOS(ip3,2),LPOS(ip3,2),CCI,CB2,GPU_OK)
      if (GPU_OK .and. mkF .and. (issg2 == issg1)) call CI_Lib_Work_DMul(CD,nsgm1,1,CB2,CDB2,Shift0,GPU_OK)
      if (GPU_OK .and. (issg2 == issg1)) call CI_Lib_Work_Dot(nsgm1,CB1,ibuf1,CB2,NCOL,RG,nbuf1,GPU_OK)
      if (.not. GPU_OK) then
        call GPU_Redo()
        cycle
      end if
    else
      BUF2(1:nSgm2) = Zero
      ! form <0| E_zy|
      call CI_Lib_Epq_Psi(iPrd,IYLEV,IZLEV,One,CI_Lib_Space(iState)%STSym,CI,BUF2,TAG_CI)
    end if
    TAG_BUF2 = CI_New_Tag()

    if ((issg2 == issg1) .and. Boxed) call Box_Dot(ISHF(iylev,izlev),BUF2)

    if ((issg2 == issg1) .and. (GPU .or. Boxed)) then
      do ib=1,ibuf1
        idx = ip1_buf(ib)
        it = CI_Lib_Space(istate)%L2Act(idx2ij(1,idx))
        iu = CI_Lib_Space(istate)%L2Act(idx2ij(2,idx))
        G2(it,iu,iy,iz) = RG(ib,1)
        if (mkF) F2(it,iu,iy,iz) = RG(ib,2)
      end do
    else if (issg2 == issg1) then

      if (mkF) then
        do ib=1,ibuf1
          idx = ip1_buf(ib)
          itlev = idx2ij(1,idx)
          iulev = idx2ij(2,idx)
          it = CI_Lib_Space(istate)%L2Act(itlev)
          iu = CI_Lib_Space(istate)%L2Act(iulev)
          ! form <0| E_zy E_ut |0> = G_tu,yz
          !      <0| E_zy * H0 * E_ut |0> = F_tu,yz
          G2(it,iu,iy,iz) = dot_product(BUF2(1:nsgm1),BUF1(1:nsgm1,ib))
          F2(it,iu,iy,iz) = sum(BUF2(1:nsgm1)*bufd(1:nsgm1)*buf1(1:nsgm1,ib))
        end do
      else
        do ib=1,ibuf1
          idx = ip1_buf(ib)
          itlev = idx2ij(1,idx)
          iulev = idx2ij(2,idx)
          it = CI_Lib_Space(istate)%L2Act(itlev)
          iu = CI_Lib_Space(istate)%L2Act(iulev)
          G2(it,iu,iy,iz) = dot_product(BUF2(1:nsgm1),BUF1(1:nsgm1,ib))
        end do
      end if

    end if

    nbtot = 0
    nbat = 0
    if (Boxed) then
      call Box_Kets()
    else
      do ip2=ip3,ntri2
        ivlev = idx2ij(1,ip2)
        ixlev = idx2ij(2,ip2)
        isvx = Mul(CI_Lib_Space(istate)%ISm(ivlev),CI_Lib_Space(istate)%ISm(ixlev))
        if (isvx /= Mul(issg1,issg2)) cycle
        call ip1_Range(ip2,ip1mn,ip1mx)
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
        nbat = nbat+1
        bat_idx(1,nbat) = ibmn
        bat_idx(2,nbat) = nb
        bat_idx(3,nbat) = CI_Lib_Space(istate)%L2Act(ivlev)
        bat_idx(4,nbat) = CI_Lib_Space(istate)%L2Act(ixlev)
        if (GPU) then
          ! the products are formed on the device at the flush
          bat_idx(5,nbat) = LPOS(ip2,2)
        else
          j = NCOL*(nbat-1)+1
          BUFT(1:nSgm1,j) = Zero
          ! form <0| E_zy E_xv
          call CI_Lib_Epq_Psi(iPrd,IVLEV,IXLEV,One,ISSG2,BUF2,BUFT(:,j),TAG_BUF2)
          ! Elementwise multiplication of Tau with H0 diagonal - EPSA(IV):
          ! form <0| E_zy E_xv (H0 -e_v)
          if (mkF) BUFT(1:nSgm1,j+1) = (BufD(1:nSgm1)-EpsA(bat_idx(3,nbat)))*BufT(1:nSgm1,j)
        end if
        if (nbat == NBLIM) then
          call Flush_Batch()
          if (.not. GPU_OK) exit
        end if
      end do
      if (GPU_OK) call Flush_Batch()
    end if
    if (.not. GPU_OK) then
      call GPU_Redo()
      cycle
    end if

    if (iPrGlb >= DEBUG) write(u6,'("DEBUG> ",I8,1X,"[",I4,"..",I4,"]",1X,I4,1X,I9)') iSubTask,ip1sta,ip1end,ip3,nbtot
    !! consistent tasks must be executed here and in derfg3 for grad
    if (do_grad .or. (nStpGrd == 2)) then
      nTasks_grad = nTasks_grad+1
      iTasks_grad(nTasks_grad) = iSubTask
    end if

    !SVC: The master node now continues to only handle task scheduling,
    !     needed to achieve better load balancing. So it exits from the task
    !     list.  It has to do it here since each process gets at least one
    !     task.

    !-SVC20100301: end of the task
  end do

  !-SVC20100302: no more tasks, wait here for the others, then proceed
  ! with next symmetry
  call Free_Tsk(ID)

  if (iPrGlb >= DEBUG) then
    if (nSubTasks > 0) write(u6,'("DEBUG> ",A8,1X,A12,1X,A4,1X,A9)') '--------','------------','----','---------'
  end if

end do Symmetry_Loop
! End of sectioning loop over symmetry of Sgm1 wave functions.
!-SVC20100831: set correct number of elements in new G3
NG3 = iG3OFF
!                                                                      *
!***********************************************************************

if (GPU) call CI_Lib_Work_End()
call mma_deallocate(LSTP,safe='*')
call mma_deallocate(LSTQ,safe='*')
call mma_deallocate(NLST,safe='*')
call mma_deallocate(LPOS,safe='*')
call mma_deallocate(RG,safe='*')
call mma_deallocate(SHIFT,safe='*')
call mma_deallocate(ip1_buf)
call mma_deallocate(bufr)
call mma_deallocate(TASKLIST)
! free CI buffers
call mma_deallocate(BUF1,safe='*')
call mma_deallocate(BUF2)
call mma_deallocate(BUFT,safe='*')
call mma_deallocate(BAT_IDX)
call mma_deallocate(BUFD)
if (Boxed) then
  call CI_Lib_Prod_Boxes_Free(BOX)
  call mma_deallocate(ISHF)
  call mma_deallocate(SHF)
  call mma_deallocate(NBX1)
  call mma_deallocate(IBOX)
  call mma_deallocate(ICOL)
  call mma_deallocate(BUFK)
  call mma_deallocate(BUFX)
  call mma_deallocate(BUFDB,safe='*')
  iSum(:) = [NG3,nSkip]
  call GAIGOP(iSum,2,'+')
  if (iPrGlb >= USUAL) write(u6,'(6X,A,I0,A,I0,A)') 'GAS reference: ',iSum(1),' of ',sum(iSum), &
                                                    ' 3-body density elements can be non-zero'
  ! (the number left out: a test fails if the products are not blocked)
  call Add_Info('CASPT2_G3_ZERO',[real(iSum(2),kind=wp)],1,8)
end if

!-SVC20100302: Synchronized add into the densitry matrices
!  only for the G1 and G2 replicate arrays
call GADGOP(G1,NG1,'+')
call GADGOP(G2,NG2,'+')

if (mkF) then
  call GADGOP(F1,NG1,'+')
  call GADGOP(F2,NG2,'+')
end if

! Correction to G2: It is now = <0| E_tu E_yz |0>
do iu=1,nlev
  G2(:,iu,iu,:) = G2(:,iu,iu,:)-G1(:,:)
end do
! SVC20100310: took some spurious mirroring of G2 values out
! of the loops and put them here, after the parallel section has
! finished, so that GAdGOP works correctly.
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
    G2(it,iu,iy,iz) = G2(iz,iy,iu,it)
  end do
end do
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
    G2(it,iu,iy,iz) = G2(iy,iz,it,iu)
  end do
end do
if (mkF) then
  ! Correction to F2: It is now = <0| E_tu H0Diag E_yz |0>
  do iy=1,nlev
    do iu=1,nlev
      F2(:,iu,iy,:) = F2(:,iu,iy,:)-(EPSA(iu)+EPSA(iy))*G2(:,iu,iy,:)
    end do
  end do
  do iu=1,nlev
    F2(:,iu,iu,:) = F2(:,iu,iu,:)-(F1(:,:)+EPSA(iu)*G1(:,:))
  end do
  ! SVC20100310: took some spurious mirroring of F2 values out
  ! of the loops and put them here, after the parallel section has
  ! finished, so that GAdGOP works correctly.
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
      F2(it,iu,iy,iz) = F2(iz,iy,iu,it)
    end do
  end do
  ! Correction to F2: Some values not computed follow from symmetry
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
      F2(it,iu,iy,iz) = F2(iy,iz,it,iu)
    end do
  end do
end if

! Correction to G3: It is now <0| E_tu E_vx E_yz |0>
! Similar for F3 values.
if (mkF) then
  do iG3=1,NG3
    iT = idxG3(1,iG3)
    iU = idxG3(2,iG3)
    iV = idxG3(3,iG3)
    iX = idxG3(4,iG3)
    iY = idxG3(5,iG3)
    iZ = idxG3(6,iG3)
    ! Correction: From <0| E_tu E_vx E_yz |0>, form <0| E_tuvxyz |0>
    if (iY == iX) then
      G3(iG3) = G3(iG3)-G2(iT,iU,iV,iZ)
      F3(iG3) = F3(iG3)-(F2(iT,iU,iV,iZ)+EPSA(iu)*G2(iT,iU,iV,iZ))
      if (iv == iu) then
        G3(iG3) = G3(iG3)-G1(iT,iZ)
        F3(iG3) = F3(iG3)-F1(iT,iZ)
      end if
    end if
    if (iV == iU) then
      G3(iG3) = G3(iG3)-G2(iT,iX,iY,iZ)
      F3(iG3) = F3(iG3)-(F2(iT,iX,iY,iZ)+EPSA(iY)*G2(iT,iX,iY,iZ))
    end if
    if (iY == iU) then
      G3(iG3) = G3(iG3)-G2(iV,iX,iT,iZ)
      F3(iG3) = F3(iG3)-(F2(iV,iX,iT,iZ)+EPSA(iU)*G2(iV,iX,iT,iZ))
    end if
    F3(iG3) = F3(iG3)-(EPSA(iU)+EPSA(iY))*G3(iG3)
  end do
else
  do iG3=1,NG3
    iT = idxG3(1,iG3)
    iU = idxG3(2,iG3)
    iV = idxG3(3,iG3)
    iX = idxG3(4,iG3)
    iY = idxG3(5,iG3)
    iZ = idxG3(6,iG3)
    ! Correction: From <0| E_tu E_vx E_yz |0>, form <0| E_tuvxyz |0>
    if (iY == iX) then
      G3(iG3) = G3(iG3)-G2(iT,iU,iV,iZ)
      if (iv == iu) G3(iG3) = G3(iG3)-G1(iT,iZ)
    end if
    if (iV == iU) G3(iG3) = G3(iG3)-G2(iT,iX,iY,iZ)
    if (iY == iU) G3(iG3) = G3(iG3)-G2(iV,iX,iT,iZ)
  end do
end if

call mma_deallocate(idx2ij)
call mma_deallocate(icnj)

if (iPrGlb >= DEBUG) then
  !SVC: if running parallel, G3/F3 are spread over processes,
  !     so make sure that the _total_ fingerprint is computed
  dG1 = DNRM2_(NG1,G1,1)
  dG2 = DNRM2_(NG2,G2,1)
  dG3 = DDOT_(NG3,G3,1,G3,1)
  call GADGOP_SCAL(dG3,'+')
  dG3 = sqrt(dG3)
  dF1 = DNRM2_(NG1,F1,1)
  dF2 = DNRM2_(NG2,F2,1)
  dF3 = DDOT_(NG3,F3,1,F3,1)
  call GADGOP_SCAL(dF3,'+')
  dF3 = sqrt(dF3)

  write(u6,'("DEBUG> ",A)') 'MKFG3: norms of the density matrices:'
  write(u6,'("DEBUG> ",A,1X,ES21.14)') 'G1:',dG1
  write(u6,'("DEBUG> ",A,1X,ES21.14)') 'G2:',dG2
  write(u6,'("DEBUG> ",A,1X,ES21.14)') 'G3:',dG3
  write(u6,'("DEBUG> ",A,1X,ES21.14)') 'F1:',dF1
  write(u6,'("DEBUG> ",A,1X,ES21.14)') 'F2:',dF2
  write(u6,'("DEBUG> ",A,1X,ES21.14)') 'F3:',dF3
end if

contains

!> The range ip1mn_..ip1mx_ of the pair index ip1 of the G3 elements with the
!> pair indices ip2_ and ip3 that the present task computes.
subroutine ip1_Range(ip2_,ip1mn_,ip1mx_)

  integer(kind=iwp), intent(in) :: ip2_
  integer(kind=iwp), intent(out) :: ip1mn_, ip1mx_

  ip1mx_ = ntri2
  if (ip3 <= ntri1) then
    ip1mx_ = nlev2
    if (ip2_ > ntri1) ip1mx_ = iq1
  end if
  ip1mn_ = max(ip2_,ip1sta)
  ip1mx_ = min(ip1mx_,ip1end)

end subroutine ip1_Range

!> Boxed: the arrays for the columns of BUF1, and LDB from the sizes of the boxes.
subroutine Box_Init()

  integer(kind=iwp) :: iSym, nS

  nS = size(SHF,2,kind=iwp)
  call mma_allocate(NBX1,nS,Label='NBX1')
  call mma_allocate(IBOX,nlev2,Label='IBOX')
  call mma_allocate(ICOL,nlev2,Label='ICOL')
  LDB = 1
  do iSym=1,nSym
    LDB = max(LDB,maxval(BOX(:,iSym)%nCSF))
  end do

end subroutine Box_Init

!> Boxed: the vectors E_ut|Psi0> of the operators ip1_buf(1:ibuf1) in BUF1,
!> grouped by box (IBOX, ICOL, NBX1).
subroutine Box_Fill()

  integer(kind=iwp) :: ib_, iBra, n

  do ib_=1,ibuf1
    IBOX(ib_) = ISHF(idx2ij(2,ip1_buf(ib_)),idx2ij(1,ip1_buf(ib_)))
  end do
  n = 0
  do iBra=1,size(NBX1,kind=iwp)
    NBX1(iBra) = 0
    do ib_=1,ibuf1
      if (IBOX(ib_) /= iBra) cycle
      n = n+1
      ICOL(ib_) = n
      NBX1(iBra) = NBX1(iBra)+1
    end do
  end do
  do ib_=1,ibuf1
    if (BOX(IBOX(ib_),issg1)%nCSF == 0) cycle
    BUFK(1:nsgm1) = Zero
    call CI_Lib_Epq_Psi(iPrd,idx2ij(2,ip1_buf(ib_)),idx2ij(1,ip1_buf(ib_)),One,CI_Lib_Space(iState)%STSym,CI,BUFK,TAG_CI)
    call SG_Box_Gather(BOX(IBOX(ib_),issg1),BUFK,BUF1(:,ICOL(ib_)))
  end do

end subroutine Box_Fill

!> Boxed: RG(ib,1) = <X|E_ut|0> and with mkF RG(ib,2) = <X|H0 E_ut|0> for the
!> vectors in BUF1; X (symmetry issg1) lies in the box P + SHF(:,iX).
subroutine Box_Dot(iX,X)

  integer(kind=iwp), intent(in) :: iX
  real(kind=wp), intent(in) :: X(nsgm1)
  integer(kind=iwp) :: ib_, iBra, n

  RG(1:ibuf1,:) = Zero
  do iBra=1,size(NBX1,kind=iwp)
    n = BOX(iBra,issg1)%nCSF
    if ((NBX1(iBra) == 0) .or. (n == 0)) cycle
    if (.not. CI_Lib_Prod_Allowed(iState,SHF(:,iX)-SHF(:,iBra))) cycle
    call SG_Box_Gather(BOX(iBra,issg1),X,BUFX)
    do ib_=1,ibuf1
      if (IBOX(ib_) == iBra) RG(ib_,1) = DDOT_(n,BUFX,1,BUF1(:,ICOL(ib_)),1)
    end do
    if (.not. mkF) cycle
    BUFX(1:n) = BUFX(1:n)*BUFDB(1:n,iBra)
    do ib_=1,ibuf1
      if (IBOX(ib_) == iBra) RG(ib_,2) = DDOT_(n,BUFX,1,BUF1(:,ICOL(ib_)),1)
    end do
  end do

end subroutine Box_Dot

!> Boxed: the G3 (and F3) elements of the present task. Two separate tests:
!> - Is an element in the list? Only the change of the electron counts by its
!>   three operators decides (InList). If it cannot connect two states of the
!>   GAS space, the element and all the delta terms subtracted at the end are
!>   zero, because they have the same change in total.
!> - Is its product computed? Only if the box of E_ut|Psi0> has CSFs. If not
!>   (e.g. high spin, or a full partition) the product is zero, but the
!>   element stays in the list: its delta terms need not be zero.
subroutine Box_Kets()

  integer(kind=iwp) :: ib_, iBra, idx_, ip1mn_, ip1mx_, ip2_, iVX_, iYZ_, k, n, nBra, nKet, nS
  integer(kind=iwp), allocatable :: iBras(:), iKets(:), KOff(:)
  logical(kind=iwp), allocatable :: InList(:,:)

  nS = size(NBX1,kind=iwp)
  call mma_allocate(InList,nS,nS,Label='InList')
  call mma_allocate(iBras,nS,Label='iBras')
  call mma_allocate(iKets,NBATMX,Label='iKets')
  call mma_allocate(KOff,ntri2,Label='KOff')
  iYZ_ = ISHF(iylev,izlev)
  do iVX_=1,nS
    do iBra=1,nS
      InList(iBra,iVX_) = CI_Lib_Prod_Allowed(iState,SHF(:,iYZ_)+SHF(:,iVX_)-SHF(:,iBra))
    end do
  end do

  ! the list, in the order of the unboxed code: the elements of ip2_ follow
  ! KOff(ip2_) (-1: none)
  KOff(:) = -1
  do ip2_=ip3,ntri2
    if (Mul(CI_Lib_Space(istate)%ISm(idx2ij(1,ip2_)),CI_Lib_Space(istate)%ISm(idx2ij(2,ip2_))) /= Mul(issg1,issg2)) cycle
    iVX_ = ISHF(idx2ij(1,ip2_),idx2ij(2,ip2_))
    call ip1_Range(ip2_,ip1mn_,ip1mx_)
    do ib_=1,ibuf1
      idx_ = ip1_buf(ib_)
      if ((idx_ < ip1mn_) .or. (idx_ > ip1mx_)) cycle
      if (.not. InList(IBOX(ib_),iVX_)) then
        nSkip = nSkip+1
        cycle
      end if
      if (KOff(ip2_) < 0) KOff(ip2_) = iG3OFF
      iG3OFF = iG3OFF+1
      nbtot = nbtot+1
      idxG3(1,iG3OFF) = int(CI_Lib_Space(istate)%L2Act(idx2ij(1,idx_)),kind=byte)
      idxG3(2,iG3OFF) = int(CI_Lib_Space(istate)%L2Act(idx2ij(2,idx_)),kind=byte)
      idxG3(3,iG3OFF) = int(CI_Lib_Space(istate)%L2Act(idx2ij(1,ip2_)),kind=byte)
      idxG3(4,iG3OFF) = int(CI_Lib_Space(istate)%L2Act(idx2ij(2,ip2_)),kind=byte)
      idxG3(5,iG3OFF) = int(iy,kind=byte)
      idxG3(6,iG3OFF) = int(iz,kind=byte)
    end do
  end do

  ! the products (G3 and F3 are zero so far): the operators E_vx with the
  ! same shift need the same bra boxes. None if E_yz|Psi0> is zero.
  do iVX_=1,nS
    if (BOX(iYZ_,issg2)%nCSF == 0) exit
    nBra = 0
    do iBra=1,nS
      if ((.not. InList(iBra,iVX_)) .or. (NBX1(iBra) == 0) .or. (BOX(iBra,issg1)%nCSF == 0)) cycle
      nBra = nBra+1
      iBras(nBra) = iBra
    end do
    if (nBra == 0) cycle
    nKet = 0
    do ip2_=ip3,ntri2
      if (KOff(ip2_) < 0) cycle
      if (ISHF(idx2ij(1,ip2_),idx2ij(2,ip2_)) /= iVX_) cycle
      nKet = nKet+1
      iKets(nKet) = ip2_
      ! form <0| E_zy E_xv, and with mkF <0| E_zy E_xv (H0 -e_v)
      BUFK(1:nsgm1) = Zero
      call CI_Lib_Epq_Psi(iPrd,idx2ij(1,ip2_),idx2ij(2,ip2_),One,issg2,BUF2,BUFK,TAG_BUF2)
      do ib_=1,nBra
        iBra = iBras(ib_)
        n = BOX(iBra,issg1)%nCSF
        k = NCOL*((ib_-1)*NBATMX+nKet-1)+1
        call SG_Box_Gather(BOX(iBra,issg1),BUFK,BUFT(:,k))
        if (mkF) BUFT(1:n,k+1) = (BUFDB(1:n,iBra)-EPSA(CI_Lib_Space(istate)%L2Act(idx2ij(1,ip2_))))*BUFT(1:n,k)
      end do
      if (nKet == NBATMX) call Box_Flush(nBra,iBras,nKet,iKets,KOff,InList(:,iVX_))
    end do
    call Box_Flush(nBra,iBras,nKet,iKets,KOff,InList(:,iVX_))
  end do

  call mma_deallocate(InList)
  call mma_deallocate(iBras)
  call mma_deallocate(iKets)
  call mma_deallocate(KOff)

end subroutine Box_Kets

!> Boxed: contract the batch of ket vectors (pair indices iKets(1:nKet), the
!> elements after KOff) with the vectors in BUF1 of each of their bra boxes
!> iBras(1:nBra), and store G3 and F3. InList_(s): are the elements with a bra
!> in box s in the list? The batch is empty on return (nKet = 0).
subroutine Box_Flush(nBra,iBras,nKet,iKets,KOff,InList_)

  integer(kind=iwp), intent(in) :: nBra, iBras(nBra), iKets(NBATMX), KOff(ntri2)
  integer(kind=iwp), intent(inout) :: nKet
  logical(kind=iwp), intent(in) :: InList_(:)
  integer(kind=iwp) :: ib_, iBra, ip1mn_, ip1mx_, iPos, jBra, jcol, jmn, jmx, k

  if (nKet == 0) return
  do jBra=1,nBra
    iBra = iBras(jBra)
    ! the columns of BUF1 that the batch needs
    jmn = huge(jmn)
    jmx = 0
    do k=1,nKet
      call ip1_Range(iKets(k),ip1mn_,ip1mx_)
      do ib_=1,ibuf1
        if ((IBOX(ib_) /= iBra) .or. (ip1_buf(ib_) < ip1mn_) .or. (ip1_buf(ib_) > ip1mx_)) cycle
        jmn = min(jmn,ICOL(ib_))
        jmx = max(jmx,ICOL(ib_))
      end do
    end do
    if (jmx == 0) cycle
    ! (all columns that DGEMM reads: from a single one, ifort 13 may pass a copy)
    k = NCOL*(jBra-1)*NBATMX
    call DGEMM_('T','N',jmx-jmn+1,NCOL*nKet,BOX(iBra,issg1)%nCSF,One,BUF1(:,jmn:jmx),LDB,BUFT(:,k+1:k+NCOL*nKet),LDB,Zero,bufr, &
                nlev2)
    do k=1,nKet
      call ip1_Range(iKets(k),ip1mn_,ip1mx_)
      jcol = NCOL*(k-1)+1
      iPos = KOff(iKets(k))
      do ib_=1,ibuf1
        if ((ip1_buf(ib_) < ip1mn_) .or. (ip1_buf(ib_) > ip1mx_)) cycle
        if (.not. InList_(IBOX(ib_))) cycle
        iPos = iPos+1
        if (IBOX(ib_) /= iBra) cycle
        G3(iPos) = bufr(ICOL(ib_)-jmn+1,jcol)
        if (mkF) F3(iPos) = bufr(ICOL(ib_)-jmn+1,jcol+1)
      end do
    end do
  end do
  nKet = 0

end subroutine Box_Flush

!> Contract the batch of ket vectors in BUFT with the Sgm1 wave functions
!> in BUF1 (one DGEMM over the union of their ip1 ranges) and distribute
!> the results into G3 (and F3) in the order of the ip2 loop.
subroutine Flush_Batch()

  integer(kind=iwp) :: ib_, ibat, ibhi, iblo, idx_, iG3_, isvx_, jcol, jcolf, k_, m_, nb_, nrow

  GPU_OK = .true.
  if (nbat == 0) return
  iblo = huge(iblo)
  ibhi = -huge(ibhi)
  do ibat=1,nbat
    iblo = min(iblo,bat_idx(1,ibat))
    ibhi = max(ibhi,bat_idx(1,ibat)+bat_idx(2,ibat)-1)
  end do
  nrow = ibhi-iblo+1
  if (GPU) then
    ! form <0| E_zy E_xv on the device, by runs of consecutive operators of
    ! list 2 (a failure leaves G3 unchanged: the task is done again)
    isvx_ = Mul(issg1,issg2)
    k_ = 1
    do while (k_ <= nbat)
      m_ = k_
      do
        if (m_ == nbat) exit
        if (bat_idx(5,m_+1) /= bat_idx(5,m_)+1) exit
        m_ = m_+1
      end do
      call CI_Lib_Work_Epq(istate,2,issg2,isvx_,NLST(isvx_,2),LSTP(1:NLST(isvx_,2),isvx_,2),LSTQ(1:NLST(isvx_,2),isvx_,2), &
                           bat_idx(5,k_),bat_idx(5,m_),CB2,CT+k_-1,GPU_OK)
      if (.not. GPU_OK) return
      k_ = m_+1
    end do
    if (mkF) then
      ! form <0| E_zy E_xv (H0 -e_v)
      SHIFT(1:nbat) = EPSA(bat_idx(3,1:nbat))
      call CI_Lib_Work_DMul(CD,nsgm1,nbat,CT,CTF,SHIFT,GPU_OK)
      if (.not. GPU_OK) return
    end if
    ! G columns 1..nbat of bufr, F columns nbat+1..2 nbat
    call CI_Lib_Work_Dot(nsgm1,CB1+iblo-1,nrow,CT,nbat,bufr(:,1:nbat),nlev2,GPU_OK)
    if (GPU_OK .and. mkF) call CI_Lib_Work_Dot(nsgm1,CB1+iblo-1,nrow,CTF,nbat,bufr(:,nbat+1:2*nbat),nlev2,GPU_OK)
    if (.not. GPU_OK) return
  else
    ! form <0| E_zy E_xv * E_ut|0> (and <0| E_zy E_xv (H0 -e_v) E_ut|0>)
    call DGEMM_('T','N',nrow,NCOL*nbat,nsgm1,One,BUF1(:,iblo:ibhi),mxci,BUFT,mxci,Zero,bufr,nlev2)
  end if
  do ibat=1,nbat
    nb_ = bat_idx(2,ibat)
    ib_ = bat_idx(1,ibat)-iblo+1
    if (GPU) then
      jcol = ibat
      jcolf = nbat+ibat
    else
      jcol = NCOL*(ibat-1)+1
      jcolf = jcol+1
    end if
    G3(iG3OFF+1:iG3OFF+nb_) = bufr(ib_:ib_+nb_-1,jcol)
    if (mkF) F3(iG3OFF+1:iG3OFF+nb_) = bufr(ib_:ib_+nb_-1,jcolf)
    ! and copy the active indices into idxG3:
    do iG3_=iG3OFF+1,iG3OFF+nb_
      idx_ = ip1_buf(bat_idx(1,ibat)+iG3_-iG3OFF-1)
      idxG3(1,iG3_) = int(CI_Lib_Space(istate)%L2Act(idx2ij(1,idx_)),kind=byte)
      idxG3(2,iG3_) = int(CI_Lib_Space(istate)%L2Act(idx2ij(2,idx_)),kind=byte)
      idxG3(3,iG3_) = int(bat_idx(3,ibat),kind=byte)
      idxG3(4,iG3_) = int(bat_idx(4,ibat),kind=byte)
      idxG3(5,iG3_) = int(iY,kind=byte)
      idxG3(6,iG3_) = int(iZ,kind=byte)
    end do
    iG3OFF = iG3OFF+nb_
    nbtot = nbtot+nb_
  end do
  nbat = 0

end subroutine Flush_Batch

!> The batch of ket vectors BUFT on the host: NBATMX of them, as memory allows
!> (at most as many as BAT_IDX holds).
subroutine Alloc_BUFT()

  call mma_MaxDBLE(membat)
  NBATMX = max(1,min(16,ntri2,int(real(membat,kind=wp)*0.9_wp,kind=iwp)/(NCOL*(NCMP*LDB+nlev2))))
  if (allocated(BAT_IDX)) NBATMX = min(NBATMX,size(BAT_IDX,2,kind=iwp))
  call mma_allocate(BUFT,LDB,NCOL*NCMP*NBATMX,LABEL='BUFT')

end subroutine Alloc_BUFT

!> The GPU is no longer used: the rest on the CPU, with BUF1 and BUFT on the host.
subroutine GPU_Off()

  call CI_Lib_Work_End()
  GPU = .false.
  if (.not. allocated(BUF1)) call mma_allocate(BUF1,MXCI,NBUF1,LABEL='BUF1')
  if (.not. allocated(BUFT)) call Alloc_BUFT()
  NBLIM = NBATMX

end subroutine GPU_Off

!> The GPU could not complete the task: it is done again on the CPU (BUF1 refilled,
!> the G3 elements of the task written again).
subroutine GPU_Redo()

  call GPU_Off()
  myBuffer = 0
  iG3OFF = iG3Sta
  nbat = 0
  Redo = .true.

end subroutine GPU_Redo

! Build the task list for symmetry issg
subroutine build_TaskList(issg,nTasks_,nSubTasks_)

  integer(kind=iwp), intent(in) :: issg
  integer(kind=iwp), intent(out) :: nTasks_, nSubTasks_
  integer(kind=iwp) :: ibuf1, iOffSet, ip1, ip1end, ip1sta, ip3mx, isp1, istu, iTask, itlev, iulev
  integer(kind=iwp), parameter :: iState = 1

  isp1 = Mul(issg,CI_Lib_Space(iState)%STSym)  ! Symmetry index of E_ut

  !-SVC20100301: calculate number of larger tasks for this symmetry, this
  !-is basically the number of buffers we fill with SG_Epq_Psi vectors.

  iTask = 1
  ibuf1 = 0
  do ip1=1,nlev2
    itlev = idx2ij(1,ip1)
    iulev = idx2ij(2,ip1)
    istu = Mul(CI_Lib_Space(istate)%ISm(itlev),CI_Lib_Space(istate)%ISm(iulev)) ! Symmetry of E_tu

    if (istu == isp1) then
      ! Add pair index to ip1_buf
      ibuf1 = ibuf1+1
      ip1_buf(ibuf1) = ip1
      ! Add pair index to Tasklist(iTask,1) if it is the first entry in ip1_buf
      if (ibuf1 == 1) TaskList(iTask,1) = ip1  ! Start ip1 index
    end if

    ! Terminate if buffer is full, or, if
    if ((ibuf1 == nbuf1) .or. ((ibuf1 > 0) .and. ((ip1 == ntri2) .or. (ip1 == nlev2)))) then
      TaskList(iTask,2) = ip1_buf(ibuf1)  ! End ip1 index
      TaskList(iTask,3) = ibuf1           ! End ibuf value
      iTask = iTask+1
      ibuf1 = 0
    end if

  end do

  nTasks_ = iTask
  if (ibuf1 == 0) nTasks_ = nTasks_-1

  !-SVC20100309: calculate number of inner loop iteration tasks.
  iOffSet = 0
  do iTask=1,nTasks_
    TaskList(iTask,4) = iOffSet
    ip1sta = TaskList(iTask,1)
    ip1end = TaskList(iTask,2)
    ip3mx = ntri2
    if (ip1end <= ntri2) ip3mx = ip1end
    if (ip1sta > ntri2) ip3mx = ntri1
    !-SVC20100309: Currently -we are going to limit this to the ip3-loop and
    !-leave the ip2-loop intact.  This was based on the large overhead which
    !-was observed for a very large number of small tasks.
    !iOffSet = iOffSet+ip3mx*ntri2-nTri_Elem(ip3mx-1)
    iOffSet = iOffSet+ip3mx
  end do
  nSubTasks_ = iOffSet

end subroutine build_tasklist

end subroutine MKFG3_Core
