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

subroutine David5(nDet,mxItr,nItr,CI_Conv,ThrEne,iSel,ExplE,ExplV,nTU,TU,nTUVX,TUVX)
!***********************************************************************
! Davidson diagonalisation of the CI Hamiltonian for the lowest lRoots
! roots (E.R. Davidson, J. Comput. Phys. 17 (1975) 87), with the
! preconditioner built from the explicit Hamiltonian of the nSel
! selected configurations (ExplE, ExplV).
!
! Subspace: up to nkeep CI vectors and their sigma vectors in LuDavid
! (davctl_mod; core, disk or mixed, addressed by PageNo). Slots
! 1..lRoots hold the current best vectors, slots lRoots+1..nkeep a ring
! of correction vectors (istart = oldest).
!
! Subspace matrices Hsmall/Ssmall are updated incrementally: elements
! are kept per vector page (HP, SP) and only the rows of new vectors
! are computed from full-length vectors. The rows of the new best
! vectors follow from the small eigenvectors (H(R_m,k) = sum_j C(j,m)
! H(j,k)), so one iteration costs O(nvec) instead of O(nvec**2) dot
! products. Every 24 iterations (idelta = 0, fixed in the code as on
! master) the sigma vectors and all rows are recomputed, which also
! removes the drift of the transformed rows.
!
! When the ring is full the subspace is restarted (thick restart) with
! the new best vectors and the previous best vectors orthogonalised to
! them (GD+1: C.W. Murray, S.C. Racine, E.R. Davidson, J. Comput. Phys.
! 103 (1992) 382; A. Stathopoulos, Y. Saad, Electron. Trans. Numer.
! Anal. 7 (1998) 163). A sliding window that only overwrites the
! oldest correction can stall in a near-degeneracy; the restart keeps
! the full convergence rate also for small nkeep.
!
! nDet     in     number of determinants (not used here)
! mxItr    inout  max. number of iterations; increased (up to MxCIIt)
!                 if not converged
! nItr     out    number of iterations done
! CI_Conv  out    energy (1,:,:) and residual norm (2,:,:) per root
!                 and iteration (2,lRoots,MAXJT)
! ThrEne   in     energy threshold; residual threshold is
!                 max(2e-7,sqrt(ThrEne))
! iSel     in     configuration indices of the nSel selected CSFs
! ExplE    in     eigenvalues of H in the selected space (nSel)
! ExplV    in     eigenvectors of H in the selected space (nSel,nSel)
! TU       in     active one-electron (Fock) integrals (nTU)
! TUVX     in     active two-electron integrals (nTUVX)
!***********************************************************************

use timers, only: TimeDavid, TimeSigma
use rasscf_global, only: DE, hRoots, ICIRST, lRoots, MAXJT, n_keep, NCONF, NSEL
use CI_Lib, only: CI_Lib_Sigma
use rasscf_files, only: ITERFILE, LUDAVID
use CI_Lib_Info, only: CI_Lib_Space
use Index_Functions, only: nTri_Elem
use davctl_mod, only: istart, n_Roots, nkeep, nvec
use Rank0_Sync, only: Rank0_Bcast
use output_ras, only: IPRLOC, RC_CI
use PrintLevel, only: DEBUG, USUAL
use Molcas, only: MxRoot
use RASDim, only: MxCIIt
use BLAS_wrappers, only: ddot_, dgemm_, dnrm2_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Half
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: nDet, iSel(nSel), nTU, nTUVX
integer(kind=iwp), intent(inout) :: mxItr
integer(kind=iwp), intent(out) :: nItr
real(kind=wp), intent(out) :: CI_Conv(2,lRoots,MAXJT)
real(kind=wp), intent(in) :: ThrEne, ExplE(nSel), ExplV(nSel,nSel), TU(nTU), TUVX(nTUVX)
integer(kind=iwp) :: i, iConf, iConv, idelta, IPRLEV, iskipconv, it_ci, jEnd, jRoot, l1, l2, l3, lPrint, mRoot, nBasVec, &
                     nconverged, nleft, nnew, nP, nRestart, nRow, ntrial
real(kind=wp) :: Alpha(mxRoot), Beta(mxRoot), Cik, dum1, dum2, dum3, E0, E1, ovl, R, RR, scl, ThrRes, Time1(2), Time2(2), updsiz, Z
logical(kind=iwp) :: BigCs, Skip
! ThrCs: |Cs| <= 1 for an orthonormal basis; larger coefficients mean a nearly singular subspace. The sigma
! vectors of such best vectors carry rounding errors of order eps*|E|*max|Cs|, and their rows from
! Best_Vec_Rows of order eps*|E|*max|Cs|**2; 100 keeps the latter near 1e-10. Above it the iteration computes
! the sigma vectors of the best vectors, takes their rows from the stored vectors and ends with a thick restart.
real(kind=wp), parameter :: ThrCs = 100.0_wp
! Incremental subspace update (see header). HP, SP are indexed by the physical vector page, not by the
! subspace index, since the ring moves the vectors between subspace positions:
!   Pg(j)     page of subspace vector j (= PageNo(j)), j = 1..nvec
!   Fresh(p)  page p holds a new vector whose row has not been computed yet
!   HP(p,q)   <c_p|H|c_q> = sigma_p.c_q, SP(p,q) = c_p.c_q (nkeep,nkeep, symmetric)
!   RScl(m)   normalisation of the new best vector m
!   THs, TSs  rows of the new best vectors, (nvec,lRoots), before they are stored on pages 1..lRoots
! nRestart counts the thick restarts, nP the previous best vectors kept at a restart.
integer(kind=iwp), allocatable :: Pg(:)
real(kind=wp), allocatable :: Cs(:), Es(:), HP(:,:), Hs(:), RScl(:), Scr1(:,:), Scr2(:,:), Scr3(:,:), SP(:,:), Ss(:), THs(:,:), &
                              TSs(:,:), Vec1(:), Vec3(:)
real(kind=wp), allocatable, target :: Tmp(:)
real(kind=wp), pointer, contiguous :: Vec2(:)
logical(kind=iwp), allocatable :: Fresh(:)
integer(kind=iwp), parameter :: iState = 1
integer(kind=iwp), external :: PageNo

!-----------------------------------------------------------------------
! MGD dec 2017 : When optimizing many states, the lowest ones tend to
! converge much faster than the rest. Changed the code so that the converged states
! are not optimize further, saving potentially a lot of time.

call Timing(Time1(1),dum1,dum2,dum3)
Rc_CI = 0
IPRLEV = IPRLOC(3)

! allocate space for CI-vectors
l1 = nKeep
l2 = l1*l1
l3 = (l2+l1)/2
! Trying to avoid writing out of bounds in CSDTVC :::: JESPER :::: CHEAT
call mma_allocate(Vec1,nConf,label='Vector1')
call mma_allocate(Tmp,ndet,label='Vector2')
Vec2(1:nConf) => Tmp(1:nConf)
call mma_allocate(Vec3,nConf,label='Vector3')
call mma_allocate(Es,l1,label='Esmall')
call mma_allocate(Hs,l3,label='Hsmall')
call mma_allocate(Ss,l3,label='Ssmall')
call mma_allocate(Cs,l2,label='Csmall')
call mma_allocate(Scr1,nSel,lRoots,label='Scr1')
call mma_allocate(Scr2,nSel,lRoots,label='Scr2')
call mma_allocate(Scr3,nSel,lRoots,label='Scr3')
call mma_allocate(HP,nKeep,nKeep,label='HPage')
call mma_allocate(SP,nKeep,nKeep,label='SPage')
call mma_allocate(Pg,nKeep,label='PageOf')
call mma_allocate(Fresh,nKeep,label='Fresh')
call mma_allocate(RScl,lRoots,label='RScl')
call mma_allocate(THs,nKeep,lRoots,label='THs')
call mma_allocate(TSs,nKeep,lRoots,label='TSs')
HP(:,:) = Zero
SP(:,:) = Zero
Fresh(:) = .true.
!-----------------------------------------------------------------------
nRestart = 0

! Print convergence thresholds in ITERFILE
ThrRes = max(0.2e-6_wp,sqrt(ThrEne))
write(IterFile,'(19X,A,F18.10)') '- Threshold for energy   ...:',ThrEne
write(IterFile,'(19X,A,F18.10)') '- Threshold for Residual ...:',ThrRes
write(IterFile,'(A)') repeat('*',80)
write(IterFile,*)
write(IterFile,'(1X,A4,4X,A4,4X,A18,4X,A14,4X,A14)') 'Iter','Root','Energy','dE','Residual'
write(IterFile,'(A)') repeat('=',72)
call xFlush(IterFile)
!=======================================================================
! start long loop over iterations
Skip = .false.
nconverged = 0
iskipconv = 1
nnew = 0
nvec = lRoots
do it_ci=1,mxItr
  !---------------------------------------------------------------------
  ! MGD for stability purposes recompute sigma vec from time to time
  idelta = 1
  if ((mod(it_ci-1,24) == 0)) idelta = 0
  do mRoot=lRoots*idelta+1,lRoots+nnew
    ! New CI vectors (it_ci,mroot) are available.
    ! compute new sigma vectors
    call Load_CI_vec(mRoot,nConf,Vec1,LuDavid)
    if (iprlev >= DEBUG) then
      lPrint = min(nConf,200)
      write(u6,'(1X,A,I2,A,I2)') 'CI vector, iter =',it_ci,' mRoot =',mRoot
      write(u6,'(1X,A)') '(max. 200 elements)'
      write(u6,'(1X,A)') '-----------------------------'
      call dVcPrt(' ',' ',Vec1,lPrint)
    end if

    call Timing(Time2(1),dum1,dum2,dum3)

    ! H|Psi> of the CI library (H of the CI state, its symmetry)
    call CI_Lib_Sigma(iState,0,CI_Lib_Space(iState)%STSym,CI_Lib_Space(iState)%STSym,.false.,.true.,nTU,TU,nTUVX,TUVX,nConf,Vec1, &
                      nConf,Vec2)

    ! Timings on generation of the sigma vector
    call Timing(Time2(2),dum1,dum2,dum3)
    TimeSigma = TimeSigma+Time2(2)-Time2(1)

    if (iprlev >= DEBUG) then
      lPrint = min(nConf,200)
      write(u6,*)
      write(u6,'(1X,A,I2,A,I2)') 'sigma vector, iter =',it_ci,' mRoot =',mRoot
      write(u6,'(1X,A)') '(max. 200 elements)'
      write(u6,'(1X,A)') '--------------------------------'
      call dVcPrt(' ',' ',Vec2,lPrint)
    end if
    call Save_Sig_vec(mRoot,nConf,Vec2,LuDavid)
  end do
  ! Sigma vectors (it_ci,mroot) have been computed, for mroot=1..lroots
  !---------------------------------------------------------------------
  ! compute Hsmall and Ssmall
  ! These are Hsmall(jtrial,ktrial), where jtrial is (jter,jroot), and
  ! ktrial is (kter,kroot), and similar Ssmall.
  ! jtrial=1..mxKeep*lroots correspond to jter=it_ci-mxKeep+1..it_ci
  ! (Fewer, at the beginning)

  if (idelta == 0) Fresh(:) = .true.
  call Subspace_Rows(nvec,nKeep,nConf,LuDavid,Pg,Fresh,HP,SP,l3,Hs,Ss,Vec1,Vec2,Vec3,nRow)
  if (iprlev >= DEBUG) write(u6,'(1X,A,I5,A,I5,A,I5)') 'David5: iter',it_ci,' nvec',nvec,' rows computed',nRow
  ntrial = nvec
  if (iprlev >= DEBUG) then
    call TriPrt('Hsmall',' ',Hs,ntrial)
    call TriPrt('Ssmall',' ',Ss,ntrial)
  end if
  ! Hsmall and Ssmall have been computed (ntrial x ntrial, in triangular
  ! storage.)
  !---------------------------------------------------------------------

  ! solve secular equation HC=SCE.

  ! PAM2009 nBasVec on input = min(ntrial,nconf)
  ! nBasVec returned as nr of orthonormal solutions to HC=SCE
  nBasVec = nConf
  call HCSCE(ntrial,Hs,Ss,Cs,Es,nBasVec)
  ! all processes use rank 0's subspace solution (see Rank0_Sync)
  call Rank0_Bcast(nBasVec)
  call Rank0_Bcast(Es(1:ntrial))
  call Rank0_Bcast(Cs(1:ntrial*ntrial))
  BigCs = maxval(abs(Cs(1:ntrial*lRoots))) > ThrCs
  if (nBasVec < lRoots) then
    write(u6,*) 'David: nBasVec less than lRoots'
    write(u6,*) 'nBasvec, lRoots = ',nBasVec,lRoots
    if (ICIRST == 1) write(u6,*) 'CIREstart was used. Check the number of roots in the previous calculation'
    call Abend()
  end if
  if (iprlev >= DEBUG) then
    call dVcPrt('Eigenvalues of Hsmall',' ',Es,ntrial)
    call RecPrt('Eigenvectors of Hsmall',' ',Cs,ntrial,ntrial)
  end if
  !---------------------------------------------------------------------
  ! compute the current 'best' CI, sigma and residual vector

  ! CI vector is Vec1
  ! sigma vector is saved in Vec2
  ! residual vector is saved in Vec3
  do mRoot=1,lRoots
    ! initialize 'best' CI and sigma vector
    Vec1(:) = Zero
    Vec2(:) = Zero
    ! accumulate contributions
    do jRoot=1,nvec
      Cik = Cs(jRoot+(mRoot-1)*ntrial)
      call Load_CI_vec(jRoot,nConf,Vec3,LuDavid)
      Vec1(:) = Vec1(:)+Cik*Vec3(:)
      call Load_Sig_vec(jRoot,nConf,Vec3,LuDavid)
      Vec2(:) = Vec2(:)+Cik*Vec3(:)
    end do
    RR = dDot_(nConf,Vec1,1,Vec1,1)
    scl = One/sqrt(RR)
    RScl(mRoot) = scl
    Vec1(:) = scl*Vec1(:)
    Vec2(:) = scl*Vec2(:)
    if (BigCs) then
      ! the combined sigma vector carries an error of order eps*|E|*max|Cs| (see ThrCs): compute it instead
      call Timing(Time2(1),dum1,dum2,dum3)
      call CI_Lib_Sigma(iState,0,CI_Lib_Space(iState)%STSym,CI_Lib_Space(iState)%STSym,.false.,.true.,nTU,TU,nTUVX,TUVX,nConf, &
                        Vec1,nConf,Vec2)
      call Timing(Time2(2),dum1,dum2,dum3)
      TimeSigma = TimeSigma+Time2(2)-Time2(1)
    end if
    call Save_tmp_CI_vec(mRoot,nConf,Vec1,LuDavid)
    call Save_tmp_Sig_vec(mRoot,nConf,Vec2,LuDavid)
    ! compute residual vector
    E0 = Es(mRoot)
    Vec3(:) = Vec2(:)-E0*Vec1(:)
    ! save current best energy and residual
    RR = dDot_(nConf,Vec3,1,Vec3,1)
    CI_conv(1,mroot,it_ci) = E0
    CI_conv(2,mroot,it_ci) = sqrt(RR)
    ! print vectors
    if (iprlev >= DEBUG) then
      lPrint = min(nConf,200)
      write(u6,'(1X,A,I2,A,I2)') 'new best CI vector, iter =',it_ci,' mRoot =',mRoot
      write(u6,'(1X,A)') '(max. 200 elements)'
      write(u6,'(1X,A)') '--------------------------------------'
      call dVcPrt(' ',' ',Vec1,lPrint)
      write(u6,'(1X,A,I2,A,I2)') 'new best sigma vector, iter =',it_ci,' mRoot =',mRoot
      write(u6,'(1X,A)') '(max. 200 elements)'
      write(u6,'(1X,A)') '-----------------------------------------'
      call dVcPrt(' ',' ',Vec2,lPrint)
      write(u6,'(1X,A,I2,A,I2)') 'new residual vector, iter =',it_ci,' mRoot =',mRoot
      write(u6,'(1X,A)') '(max. 200 elements)'
      write(u6,'(1X,A)') '-----------------------------------------'
      call dVcPrt(' ',' ',Vec3,lPrint)
    end if
    ! to improve the preconditioner select all elements in the
    ! subspace of the explicit Hamiltonian
    if (nSel > 1) then
      do i=1,nSel
        iConf = iSel(i)
        Scr1(i,mRoot) = Vec3(iConf)
        Scr2(i,mRoot) = Vec1(iConf)
      end do
    end if
  end do
  call Best_Vec_Rows(nvec,ntrial,lRoots,nKeep,Cs,RScl,Pg,HP,SP,THs,TSs)
  ! Current best CI & Sigma vectors have been stored in a temporary place
  ! for mroot=1..lroots.
  ! Also, the selected elements of the CI and Sigma vectors have been
  ! saved at Scr1 (Sigma) and Scr2 (CI)
  !---------------------------------------------------------------------

  ! check for convergence
  nItr = it_ci
  if (it_ci > 1) then
    dE = CI_conv(1,1,it_ci-1)-CI_conv(1,1,it_ci)
  else
    dE = Zero
  end if
  write(IterFile,'(1X,I4,4X,I4,4X,F18.10,4X,F14.10,4X,F14.10)') it_ci,1,CI_conv(1,1,it_ci),dE,CI_conv(2,1,it_ci)
  do jRoot=2,lRoots
    if (it_ci > 1) dE = CI_conv(1,jroot,it_ci-1)-CI_conv(1,jroot,it_ci)
    write(IterFile,'(9X,I4,4X,F18.10,4X,F14.10,4X,F14.10)') jRoot,CI_conv(1,jroot,it_ci),dE,CI_conv(2,jroot,it_ci)
  end do
  if (lRoots > 1) write(IterFile,*)
  call xFlush(IterFile)
  if (iprlev > DEBUG) then
    write(u6,*)
    write(u6,'(1X,A)') repeat('*',120)
    write(u6,'(1X,A,I2)') 'CI iteration ',it_ci
    ThrRes = max(2.0e-7_wp,sqrt(ThrEne))
    write(u6,'(1X,A,2F18.10)') 'ThrEne,ThrRes=',ThrEne,ThrRes
    do jRoot=1,lRoots
      if (it_ci > 1) then
        dE = CI_conv(1,jroot,it_ci-1)-CI_conv(1,jroot,it_ci)
      else
        dE = Zero
      end if
      write(u6,'(1X,A,I2,A,F18.10,2(A,F14.10))') ' root ',jRoot,' energy =',CI_conv(1,jroot,it_ci),' dE =',dE,' residual =', &
                                                 CI_conv(2,jroot,it_ci)
    end do
    write(u6,'(1X,A)') repeat('*',120)
    write(u6,*)
  end if
  ThrRes = max(2.0e-7_wp,sqrt(ThrEne))
  iConv = 0
  nconverged = 0
  ! Do not check for convergence of hidden roots
  do jRoot=1,lRoots-hroots
    if (it_ci > 1) then
      dE = CI_conv(1,jroot,it_ci-1)-CI_conv(1,jroot,it_ci)
    else
      dE = Zero
    end if
    dE = abs(dE)
    R = CI_conv(2,jroot,it_ci)
    if ((dE < ThrEne) .and. (R < ThrRes)) then
      iConv = iConv+1
      if (jRoot == nconverged+1) nconverged = nconverged+1
    end if
  end do
  ! the same decision on all processes
  call Rank0_Bcast(iConv)
  call Rank0_Bcast(nconverged)
  if (iskipconv == 0) nconverged = 0
  if (iConv >= lRoots-hroots) then
    Skip = .true.
    exit
  end if
  !---------------------------------------------------------------------
  ! compute correction vectors q1 = r/(E0-H) and q2 = c/(E0-H)

  nleft = lRoots-nconverged
  if (nSel > 1) then
    call DGEMM_('T','N',nSel,nleft,nSel,One,ExplV,nSel,Scr1(:,nconverged+1),nSel,Zero,Scr3,nSel)
    do mRoot=nconverged+1,lRoots
      E0 = Es(mRoot)
      do i=1,nSel
        Z = E0-ExplE(i)
        if (abs(Z) < 0.001_wp) Z = 0.001_wp
        Scr3(i,mRoot-nconverged) = Scr3(i,mRoot-nconverged)/Z
      end do
    end do
    call DGEMM_('N','N',nSel,nleft,nSel,One,ExplV,nSel,Scr3,nSel,Zero,Scr1,nSel)
    call DGEMM_('T','N',nSel,nleft,nSel,One,ExplV,nSel,Scr2(:,nconverged+1),nSel,Zero,Scr3,nSel)
    do mRoot=nconverged+1,lRoots
      E0 = Es(mRoot)
      do i=1,nSel
        Z = E0-ExplE(i)
        if (abs(Z) < 0.001_wp) Z = 0.001_wp
        Scr3(i,mRoot-nconverged) = Scr3(i,mRoot-nconverged)/Z
      end do
    end do
    call DGEMM_('N','N',nSel,nleft,nSel,One,ExplV,nSel,Scr3,nSel,Zero,Scr2,nSel)
  end if
  !---------------------------------------------------------------------
  do mRoot=nconverged+1,lRoots
    E0 = -Es(mRoot)
    call Load_tmp_Sig_vec(mRoot,nConf,Vec1,LuDavid)
    call Load_tmp_CI_vec(mRoot,nConf,Vec2,LuDavid)
    Vec1(:) = Vec1(:)+E0*Vec2(:)
    call Load_H_diag(nConf,Vec3,LuDavid)
    E0 = Es(mRoot)
    do i=1,nConf
      Z = E0-Vec3(i)
      if (abs(Z) < 1.0e-4_wp) Z = 1.0e-4_wp
      Vec3(i) = Vec1(i)/Z
    end do
    if (nSel > 1) then
      do i=1,nSel
        iConf = iSel(i)
        Vec3(iConf) = Scr1(i,mRoot-nconverged)
      end do
    end if
    Alpha(mRoot) = dDot_(nConf,Vec3,1,Vec2,1)
    call Load_H_diag(nConf,Vec3,LuDavid)
    E0 = Es(mRoot)
    do i=1,nConf
      Z = E0-Vec3(i)
      if (abs(Z) < 1.0e-4_wp) Z = 1.0e-4_wp
      Vec3(i) = Vec2(i)/Z
    end do
    if (nSel > 1) then
      do i=1,nSel
        iConf = iSel(i)
        Vec3(iConf) = Scr2(i,mRoot-nconverged)
      end do
    end if
    Beta(mRoot) = dDot_(nConf,Vec3,1,Vec2,1)
  end do
  !---------------------------------------------------------------------

  ! compute correction vectors q3 = (r-E1*q2)/(E0-H)
  if (nSel > 1) then
    do mRoot=nconverged+1,lRoots
      call Load_tmp_Sig_vec(mRoot,nConf,Vec1,LuDavid)
      call Load_tmp_CI_vec(mRoot,nConf,Vec2,LuDavid)
      E0 = -Es(mRoot)
      E1 = -Alpha(mRoot)/Beta(mRoot)
      Vec1(:) = Vec1(:)+(E0+E1)*Vec2(:)
      do i=1,nSel
        iConf = iSel(i)
        Scr1(i,mRoot-nconverged) = Vec1(iConf)
      end do
    end do
    call DGEMM_('T','N',nSel,nleft,nSel,One,ExplV,nSel,Scr1,nSel,Zero,Scr3,nSel)
    do mRoot=nconverged+1,lRoots
      E0 = Es(mRoot)
      do i=1,nSel
        Z = E0-ExplE(i)
        if (abs(Z) < 0.001_wp) Z = 0.001_wp
        Scr3(i,mRoot-nconverged) = Scr3(i,mRoot-nconverged)/Z
      end do
    end do
    call DGEMM_('N','N',nSel,nleft,nSel,One,ExplV,nSel,Scr3,nSel,Zero,Scr1,nSel)
  end if
  ! move the index of CI_vec
  istart = istart+nnew
  istart = mod(istart,nkeep-n_Roots)
  ! Thick restart (GD+1) when the buffer is full or after large coefficients (ThrCs), see Thick_Restart
  if ((nvec >= nkeep) .or. BigCs) then
    call Thick_Restart(lRoots,nKeep,nConf,LuDavid,nvec,istart,Fresh,Vec1,Vec2,Vec3,nP)
    nRestart = nRestart+1
    if (iprlev >= DEBUG) write(u6,'(1X,A,I5,A,I4,A,I3)') 'David5: restart at iter',it_ci,' no.',nRestart,' kept previous',nP
    ! for tests that set NKEEp: one entry per restart
    if (n_keep > 0) call Add_Info('CI_KEPT_PREV',[real(nP,kind=wp)],1,8)
  end if

  nnew = 0
  do mRoot=nconverged+1,lRoots
    call Load_tmp_Sig_vec(mRoot,nConf,Vec1,LuDavid)
    call Load_tmp_CI_vec(mRoot,nConf,Vec2,LuDavid)
    E0 = -Es(mRoot)
    E1 = -Alpha(mRoot)/Beta(mRoot)
    Vec1(:) = Vec1(:)+(E0+E1)*Vec2(:)
    call Load_H_diag(nConf,Vec3,LuDavid)
    E0 = Es(mRoot)
    do i=1,nConf
      Z = E0-Vec3(i)
      if (abs(Z) < 1.0e-4_wp) Z = 1.0e-4_wp
      Vec3(i) = Vec1(i)/Z
    end do
    if (nSel > 1) then
      do i=1,nSel
        iConf = iSel(i)
        Vec3(iConf) = Scr1(i,mRoot-nconverged)
      end do
    end if
    ! Orthonormalize wrt previous vectors
    updsiz = dnrm2_(nconf,Vec3,1)
    Vec3(:) = Vec3(:)/updsiz
    jEnd = min(nvec,nkeep-nconverged)
    if (nRestart > 0) then
      ! after a restart also against the new best vectors (they replace slots 1..lRoots), so that the
      ! restarted subspace stays orthonormal
      do jRoot=1,lRoots
        call Load_tmp_CI_vec(jRoot,nConf,Vec2,LuDavid)
        ovl = dDot_(nConf,Vec3,1,Vec2,1)
        Vec3(:) = Vec3(:)-ovl*Vec2(:)
      end do
    end if
    do jRoot=lRoots+1,jEnd
      call Load_CI_vec(jRoot,nConf,Vec2,LuDavid)
      ovl = dDot_(nConf,Vec3,1,Vec2,1)
      Vec3(:) = Vec3(:)-ovl*Vec2(:)
    end do
    updsiz = dnrm2_(nconf,Vec3,1)
    ! the same decision on all processes (it sets the number of sigma
    ! vectors, and so of global sums, in the next iteration)
    call Rank0_Bcast(updsiz)
    if (updsiz > 1.0e-6_wp) then
      Vec3(:) = Vec3(:)/updsiz
      nnew = nnew+1
      nvec = nvec+1
      nvec = min(nvec,nkeep)
      call Save_CI_vec(lRoots+mRoot-nconverged,nConf,Vec3,LuDavid)
      Fresh(PageNo(lRoots+mRoot-nconverged)) = .true.
    end if
  end do
  !---------------------------------------------------------------------
  ! move the current best CI and sigma vectors to the first place
  ! in the list of retained CI vectors
  do mRoot=1,lRoots
    call Load_tmp_CI_vec(mRoot,nConf,Vec1,LuDavid)
    call Save_CI_vec(mRoot,nConf,Vec1,LuDavid)
    call Load_tmp_Sig_vec(mRoot,nConf,Vec1,LuDavid)
    call Save_Sig_vec(mRoot,nConf,Vec1,LuDavid)
    if (BigCs) Fresh(PageNo(mRoot)) = .true.
  end do

  ! end of the long loop over iterations
end do
!=======================================================================

if (.not. Skip) then
  mxItr = min(mxCiIt,mxItr+12)
  if (IPRLEV >= USUAL) write(u6,*) '       No convergence in the CI section: MAXJT will be increased to ',mxItr
  Rc_CI = 16
  nItr = nItr-1
end if

! deallocate local temporary vectors
call mma_deallocate(Vec1)
nullify(Vec2)
call mma_deallocate(Tmp)
call mma_deallocate(Vec3)
call mma_deallocate(Es)
call mma_deallocate(Hs)
call mma_deallocate(Ss)
call mma_deallocate(Cs)
call mma_deallocate(Scr1)
call mma_deallocate(Scr2)
call mma_deallocate(Scr3)
call mma_deallocate(HP)
call mma_deallocate(SP)
call mma_deallocate(Pg)
call mma_deallocate(Fresh)
call mma_deallocate(RScl)
call mma_deallocate(THs)
call mma_deallocate(TSs)

call Timing(Time1(2),dum1,dum2,dum3)
TimeDavid = TimeDavid+Time1(2)-Time1(1)

contains

subroutine Subspace_Rows(nV,nK,nCf,Lu,Pg,Fresh,HP,SP,nTri,Hs,Ss,V1,V2,V3,nRow)
  ! Computes the rows of HP, SP for the vectors on Fresh pages from the full-length CI and sigma vectors
  ! (the other elements are kept from earlier iterations) and copies the nV x nV subspace matrices into
  ! the packed lower triangles Hs, Ss in subspace order. For a pair of two fresh vectors the element is
  ! sigma(j).c(k) with k <= j, as in a full rebuild. On exit no page is Fresh.
  ! nV: subspace size, nK: max. subspace size (nkeep), nCf: CI length, Lu: LuDavid,
  ! Pg (out): page of each subspace vector, V1, V2, V3: work (nCf), nRow (out): number of rows computed.

  integer(kind=iwp), intent(in) :: nV, nK, nCf, Lu, nTri
  integer(kind=iwp), intent(out) :: Pg(nK), nRow
  logical(kind=iwp), intent(inout) :: Fresh(nK)
  real(kind=wp), intent(inout) :: HP(nK,nK), SP(nK,nK)
  real(kind=wp), intent(out) :: Hs(nTri), Ss(nTri), V1(nCf), V2(nCf), V3(nCf)
  integer(kind=iwp) :: ij, j, jP, k, kP
  real(kind=wp) :: Hjk, Sjk

  do j=1,nV
    Pg(j) = PageNo(j)
  end do
  nRow = 0
  do j=1,nV
    jP = Pg(j)
    if (.not. Fresh(jP)) cycle
    nRow = nRow+1
    call Load_CI_vec(j,nCf,V1,Lu)
    call Load_Sig_vec(j,nCf,V2,Lu)
    do k=1,nV
      kP = Pg(k)
      if ((k > j) .and. Fresh(kP)) cycle
      call Load_CI_vec(k,nCf,V3,Lu)
      Sjk = dDot_(nCf,V1,1,V3,1)
      Hjk = dDot_(nCf,V2,1,V3,1)
      SP(jP,kP) = Sjk
      SP(kP,jP) = Sjk
      HP(jP,kP) = Hjk
      HP(kP,jP) = Hjk
    end do
  end do
  Fresh(:) = .false.
  do j=1,nV
    do k=1,j
      ij = k+nTri_Elem(j-1)
      Ss(ij) = SP(Pg(j),Pg(k))
      Hs(ij) = HP(Pg(j),Pg(k))
    end do
  end do

end subroutine Subspace_Rows

subroutine Best_Vec_Rows(nV,nTr,nR,nK,Cs,RScl,Pg,HP,SP,THs,TSs)
  ! Rows of the new best vectors R_m = RScl(m) sum_j Cs(j,m) c_j in HP, SP, from the old elements:
  ! H(R_m,k) = RScl(m) sum_j Cs(j,m) H(j,k) for the retained vectors k > nR, and H(R_m,R_n) likewise.
  ! They are stored on pages 1..nR, where the best vectors are moved at the end of the iteration, so no
  ! full-length dot products are needed for them.
  ! nV: subspace size, nTr: leading dimension of Cs (= nV), nR: number of roots, nK: nkeep,
  ! Cs: small eigenvectors, THs, TSs: work for the transformed rows.

  integer(kind=iwp), intent(in) :: nV, nTr, nR, nK, Pg(nK)
  real(kind=wp), intent(in) :: Cs(nTr,nR), RScl(nR)
  real(kind=wp), intent(inout) :: HP(nK,nK), SP(nK,nK)
  real(kind=wp), intent(out) :: THs(nK,nR), TSs(nK,nR)
  integer(kind=iwp) :: j, k, m
  real(kind=wp) :: Hjk, Sjk

  do m=1,nR
    do k=1,nV
      Hjk = Zero
      Sjk = Zero
      do j=1,nV
        Hjk = Hjk+Cs(j,m)*HP(Pg(k),Pg(j))
        Sjk = Sjk+Cs(j,m)*SP(Pg(k),Pg(j))
      end do
      THs(k,m) = RScl(m)*Hjk
      TSs(k,m) = RScl(m)*Sjk
    end do
  end do
  do m=1,nR
    do k=nR+1,nV
      HP(m,Pg(k)) = THs(k,m)
      HP(Pg(k),m) = THs(k,m)
      SP(m,Pg(k)) = TSs(k,m)
      SP(Pg(k),m) = TSs(k,m)
    end do
  end do
  do m=1,nR
    do j=1,m
      Hjk = Zero
      Sjk = Zero
      do k=1,nV
        Hjk = Hjk+Cs(k,j)*THs(k,m)
        Sjk = Sjk+Cs(k,j)*TSs(k,m)
      end do
      HP(m,j) = RScl(j)*Hjk
      HP(j,m) = RScl(j)*Hjk
      SP(m,j) = RScl(j)*Sjk
      SP(j,m) = RScl(j)*Sjk
    end do
  end do

end subroutine Best_Vec_Rows

subroutine Thick_Restart(nR,nK,nCf,Lu,nV,iStrt,Fresh,V1,V2,V3,nP)
  ! Thick restart of a full subspace (GD+1, see the header of David5): the subspace collapses to the nR new
  ! best vectors (tmp records, moved to slots 1..nR afterwards) plus, if there is room, the previous best
  ! vectors (still in slots 1..nR), orthonormalised against the new best vectors and each other by
  ! classical Gram-Schmidt, repeated once if the norm drops below ThrReorth ("twice is enough"). Their
  ! sigma vectors follow from the same linear combination. Kept vectors are stored in slots nR+1..nR+nP
  ! and count as the oldest corrections of the new ring.
  ! nR: number of roots, nK: nkeep, nCf: CI length, Lu: LuDavid, nV, iStrt: subspace size and ring start
  ! (davctl_mod nvec, istart), Fresh: pages of the kept vectors are flagged, V1, V2, V3: work (nCf),
  ! nP (out): number of previous best vectors kept.

  integer(kind=iwp), intent(in) :: nR, nK, nCf, Lu
  integer(kind=iwp), intent(out) :: nV, iStrt, nP
  logical(kind=iwp), intent(inout) :: Fresh(nK)
  real(kind=wp), intent(out) :: V1(nCf), V2(nCf), V3(nCf)
  integer(kind=iwp) :: iPass, m, n
  real(kind=wp) :: Nrm, Nrm0, Ov
  ! ThrLinDep: a previous best vector with a smaller norm after projection is dropped. Its sigma vector is
  ! projected and rescaled by 1/Nrm like the CI vector, so its rounding error, of order eps*|E|, grows to
  ! eps*|E|/Nrm and sigma = H c no longer holds in the subspace; nothing checks this. 1e-4 bounds the error
  ! by eps*|E|*1e4, about 2e-10 for |E| ~ 100.
  ! ThrReorth: a second Gram-Schmidt pass if the projection removes more than this fraction of the norm
  real(kind=wp), parameter :: ThrLinDep = 1.0e-4_wp, ThrReorth = Half

  nV = nR
  iStrt = 0
  nP = 0
  ! GD+1 needs room for 2*nR vectors and at least one correction
  if (nK < 2*nR+1) return
  do m=1,nR
    call Load_CI_vec(m,nCf,V1,Lu)
    call Load_Sig_vec(m,nCf,V3,Lu)
    Nrm = dnrm2_(nCf,V1,1)
    call Rank0_Bcast(Nrm)
    do iPass=1,2
      Nrm0 = Nrm
      do n=1,nR
        call Load_tmp_CI_vec(n,nCf,V2,Lu)
        Ov = dDot_(nCf,V1,1,V2,1)
        V1(:) = V1(:)-Ov*V2(:)
        call Load_tmp_Sig_vec(n,nCf,V2,Lu)
        V3(:) = V3(:)-Ov*V2(:)
      end do
      do n=1,nP
        call Load_CI_vec(nR+n,nCf,V2,Lu)
        Ov = dDot_(nCf,V1,1,V2,1)
        V1(:) = V1(:)-Ov*V2(:)
        call Load_Sig_vec(nR+n,nCf,V2,Lu)
        V3(:) = V3(:)-Ov*V2(:)
      end do
      Nrm = dnrm2_(nCf,V1,1)
      ! the same decision on all processes
      call Rank0_Bcast(Nrm)
      if (Nrm >= ThrReorth*Nrm0) exit
    end do
    if (Nrm > ThrLinDep) then
      nP = nP+1
      nV = nR+nP
      V1(:) = V1(:)/Nrm
      V3(:) = V3(:)/Nrm
      call Save_CI_vec(nR+nP,nCf,V1,Lu)
      call Save_Sig_vec(nR+nP,nCf,V3,Lu)
      Fresh(PageNo(nR+nP)) = .true.
    end if
  end do
  iStrt = nP

end subroutine Thick_Restart

end subroutine David5
