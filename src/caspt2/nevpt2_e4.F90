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

module NEVPT2_E4

! Variables and subroutines relevant to the E*E*E*E contributions
! This is an extension of the Kollmar's decomposition technique (J. Chem. Phys. 2021, 155, 234104.).
! The difference is that Y_{v,t}^I = <Phi_I|E_{t,x}|Phi_J> Z_{v,x}^J is not constructed.
! For any operator string O, <Psi|O Y_yz> = <Psi|O^\dagger X_yz> + Delta(O;y,z),
! where Delta is made of G2 or G3 and the (tu|vx) integrals.
!
! 1. NEVPT2_E4_ZVEC: Construct ZVEC
!    Z_{t,u}^I = \sum_{v,x} (tu|vx) <Phi_I|E_{v,x}|Psi>
! 2. NEVPT2_E4_XVEC: Construct XVEC
!    X_{v,u}^I = <Phi_I|E_{x,u}|Phi_J> Z_{v,x}^J
! 3. NEVPT2_E4_contract1: <Psi|E_{tu}|I>*X_{y,z}^I, taken from XcontG3 (Gamma3, no CI work)
!    A_{t,u,y,z} = \sum_I <Psi|E_{tu}|I>*X_{y,z}^I
!    (used for some E*E*E contributions and \tilde{E} terms)
! 4. NEVPT2_E4_contract2: Contract XVEC with <I|E_{vx}E_{yz}|Psi>
!    C_{t,u,v,x,y,z} = \sum_I <I|E_{vx}E_{yz}|Psi>*X_{t,u}^I
!    (why bra state? I defined v,x,y,z of A in a different order?)
! 5. NEVPT2_E4_Ydelta: Delta terms that replace the Y vectors

! Part 1
! First, construct ZVEC (Z_{t,u}^I)
! - cost: nlev2*sigma1 + nlev2*nzvec*daxpy
! Next, construct XVEC
! - cost: nlev*(nlev-1)*sigma1 + nlev*(nlev-1)*nxvec*daxpy
!
! Part 2
! <Psi|E_{t,u}|I>*X_{v,x}^I
! - no CI work: XcontG3(v,x,t,u) = \sum_{wcd} (vw|cd) Gamma3(tu,wx,cd)
!
! Part 3
! <Psi|E_{t,u}E_{v,x}|I>*X_{y,z}^I
! - cost: nlev2*(nlev2-1)*sigma1 + nlev2*dgemv(nxvec,nlev2-1) /2

! Part 3 is clearly the most computationally expensive part, so increase NXVEC as much as possible.
! On the other hand, we cannot ignore the importance of ZVEC construction.
! NBZ*(nlev2*sigma1 + nlev2*nzvec*daxpy) + NBX*(nlev*(nlev-1)*sigma1 + nlev*(nlev-1)*nxvec*daxpy)
! \approx NBZ*nlev2*(sigma1 + nzvec*daxpy) NBX*nlev2*(sigma1 + nxvec*daxpy)
! So, sum of the Z and X batch should be minimized -> NBZ = NBX

! define two strategies depending on the available memory
! 1. > 2*nlev2*MXCI --> ZVEC -> XVEC -> E(*E) contraction
! 2. < 2*nlev2*MXCI --> batched 1

! Consider distributed memory strategy
! ... at the moment, no (let's use MPI3)

use Index_Functions, only: iTri, nTri_Elem
use caspt2_module, only: MXCI, NTUVES
use CI_Lib_Core, only: CI_Lib_Epq_Psi, CI_New_Tag
use CI_Lib_Info, only: CI_Lib_Space
use NEVPT2_mod, only: ex2, ex3
use SUPERINDEX, only: KTUV
use Symmetry_Info, only: Mul
use Task_Manager, only: Free_Tsk, Init_Tsk, Rsv_Tsk
#ifdef _MOLCAS_MPP_
use Para_Info, only: Is_Real_Par
#endif
use BLAS_wrappers, only: ddot_, dgemm_, dgemv_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two
use Definitions, only: wp, iwp, byte

implicit none
private

integer(kind=iwp) :: ixyzend = 0, ixyzsta = 0, NXVEC = 0, NXY_work = 0, nxyzdim = 0, NZVEC = 0
integer(kind=iwp), parameter :: istate = 1
logical(kind=iwp), parameter :: do_zder = .true.
! Delta terms that turn X contractions into Y contractions (NEVPT2_E4_Ydelta)
! YD2 :: YD2(y,z,t,u) = <Psi|E_tu Y_yz> - <Psi|E_ut X_yz>, Y pair (y,z), O = E_tu
! YD3 :: YD3(y,z,t,u,v,x) = <Psi|E_tu E_vx Y_yz> - <Psi|E_xv E_ut X_yz>, Y pair (y,z), O = E_tu E_vx
!        contract2 indexes YD3 by position with its own letters (it,iu,iv,ix,iy,iz) = (Y pair, O)
! XcontG3 :: XcontG3(y,z,t,u) = <Psi|E_tu X_yz> = sum_wcd (yw|cd) G3(tu,wz,cd)
real(kind=wp), allocatable :: XcontG3(:,:,:,:), YD2(:,:,:,:), YD3(:,:,:,:,:,:)

public :: ixyzend, ixyzsta, NEVPT2_E4_contract1, NEVPT2_E4_contract2, NEVPT2_E4_derivative1, NEVPT2_E4_derivative2, &
          NEVPT2_E4_derivative3, NEVPT2_E4_Xder1, NEVPT2_E4_Xder2, NEVPT2_E4_XVEC, NEVPT2_E4_Ydelta, NEVPT2_E4_Ydelta_Free, &
          NEVPT2_E4_ZVEC, NXVEC, NXY_work, nxyzdim, NZVEC

contains

!-----------------------------------------------------------------------

subroutine NEVPT2_E4_ZVEC(NLEV,idx2ij,Gact,CI,ZVEC,WRK)

  integer(kind=iwp), intent(in) :: NLEV, idx2ij(2,NLEV**2)
  real(kind=wp), intent(in) :: Gact(:,:,:,:), CI(:)
  real(kind=wp), intent(inout) :: ZVEC(MXCI,NZVEC)
  real(kind=wp), intent(out) :: WRK(MXCI,NZVEC) !! This is XVEC outside this subroutine
  integer(kind=iwp) :: ibuf, ID, ip1, ip2, it, itlev, iu, iulev, iv, ivlev, ix, ixlev, nlev2, nTask, nxy
  real(kind=wp) :: scal
  real(kind=wp), allocatable :: Gact_sort(:,:)

  ! Construct ZVEC
  ! Z_{t,u}^I = \sum_{v,x} (tu|vx) <Phi_I|E_{v,x}|Psi>

  if (NXY_work == NLEV) then
    nxy = NLEV*NLEV
  else
    nxy = NLEV*nxyzdim
  end if
  NLEV2 = NLEV**2
  call mma_allocate(Gact_sort,nxy,NZVEC,LABEL='Gact_sort')

  nTask = NLEV2
  call Init_Tsk(ID,nTask)

  ibuf = 0
  Scal = Zero
  do while (Rsv_Tsk(ID,ip2))
    ivlev = idx2ij(1,ip2)
    ixlev = idx2ij(2,ip2)
    !isvx = Mul(CI_Lib_Space(istate)%ISm(ivlev),CI_Lib_Space(istate)%ISm(ixlev))
    iv = CI_Lib_Space(istate)%L2Act(ivlev)
    ix = CI_Lib_Space(istate)%L2Act(ixlev)
    ibuf = ibuf+1
    if (NXY_work == NLEV) then
      do ip1=1,nlev2
        itlev = idx2ij(1,ip1)
        iulev = idx2ij(2,ip1)
        it = CI_Lib_Space(istate)%L2Act(itlev)
        iu = CI_Lib_Space(istate)%L2Act(iulev)
        Gact_sort(ip1,ibuf) = Gact(it,iu,iv,ix)
      end do
    else
      do itlev=ixyzsta,ixyzend
        do iulev=1,nlev
          !ip1 = ij2idx(ixy_local,iulev_local)
          !itlev = idx2ij(1,ip1)
          !iulev = idx2ij(2,ip1)
          !it = CI_Lib_Space(istate)%L2Act(itlev)
          !iu = CI_Lib_Space(istate)%L2Act(iulev)
          !Gact_sort(iulev_local) = Gact(it,iu,iv,ix)
          Gact_sort(itlev-ixyzsta+1+nxyzdim*(iulev-1),ibuf) = Gact(itlev,iulev,iv,ix)
        end do
      end do
    end if
    WRK(:,ibuf) = Zero
    call CI_Lib_Epq_Psi(istate,IVLEV,IXLEV,One,CI_Lib_Space(istate)%STSym,CI,WRK(:,ibuf))
    if (ibuf == NZVEC) then
      ! Finalize the contribution
      call dgemm_('N','T',MXCI,nxy,ibuf,One,WRK,MXCI,Gact_sort,nxy,Scal,ZVEC,MXCI)
      ibuf = 0
      Scal = One
    end if
  end do
  call Free_Tsk(ID)

  if (ibuf > 0) call dgemm_('N','T',MXCI,nxy,ibuf,One,WRK,MXCI,Gact_sort,nxy,Scal,ZVEC,MXCI)

# ifdef _MOLCAS_MPP_
  if (is_real_par()) then
    if ((ibuf == 0) .and. (Scal == Zero)) ZVEC(:,:) = Zero
    call GADGOP(ZVEC(:,:),MXCI*NZVEC,'+')
  end if
# endif

  call mma_deallocate(Gact_sort)

end subroutine NEVPT2_E4_ZVEC

!-----------------------------------------------------------------------

subroutine NEVPT2_E4_XVEC(iSym,NLEV,idx2ij,ij2idx,ipxysta,ipxyend,BUFT,ZVEC,XVEC)

  integer(kind=iwp), intent(in) :: iSym, NLEV, idx2ij(2,NLEV**2), ij2idx(NLEV,NLEV), ipxysta, ipxyend
  real(kind=wp), intent(inout) :: BUFT(:), ZVEC(MXCI,NZVEC), XVEC(MXCI,NXVEC)
  integer(kind=iwp) :: ID, ip1, ip2, ipxy, issg1, issg2, istu, isvx, it, itlev, iulev, ivlev, ix, ixlev, nlev2, nsgm1, nTask

  ! Construct XVEC
  ! X_{a,b}^I = \sum_{def} (ae|df) \sum_J <I|E_{eb}|J><J|E_{df}|Psi>
  !           = \sum_e \sum_J <I|E_{eb}|J>*(\sum_{df}(ae|df)<J|E_{df}|Psi>)
  !           = \sum_e \sum_J <I|E_{eb}|J>*Z_{ae}^J
  ! X_{v,u}^I = <Phi_I|E_{x,u}|Phi_J> Z_{v,x}^J

  Xvec(1:MXCI,1:NXVEC) = Zero

  NLEV2 = NLEV**2
  nTask = NLEV2
  call Init_Tsk(ID,nTask)
  do while (Rsv_Tsk(ID,ip2))
    ivlev = idx2ij(1,ip2)
    ixlev = idx2ij(2,ip2)
    isvx = Mul(CI_Lib_Space(istate)%ISm(ivlev),CI_Lib_Space(istate)%ISm(ixlev))
    issg2 = Mul(isvx,CI_Lib_Space(istate)%STSym)
    !iv = CI_Lib_Space(istate)%L2Act(ivlev)
    ix = CI_Lib_Space(istate)%L2Act(ixlev)
    if ((NXY_work /= NLEV) .and. ((ivlev < ixyzsta) .or. (ivlev > ixyzend))) cycle
    do ip1=1,nlev2
      itlev = idx2ij(1,ip1)
      iulev = idx2ij(2,ip1)
      istu = Mul(CI_Lib_Space(istate)%ISm(itlev),CI_Lib_Space(istate)%ISm(iulev))
      issg1 = Mul(istu,issg2)
      if (issg1 /= iSym) cycle
      nsgm1 = CI_Lib_Space(istate)%nCSF(issg1)
      it = CI_Lib_Space(istate)%L2Act(itlev)
      if (it /= ix) cycle
      BUFT(1:nsgm1) = Zero
      if (NXY_work == NLEV) then
        call CI_Lib_Epq_Psi(istate,ITLEV,IULEV,One,issg2,ZVEC(:,ip2),BUFT)
      else
        call CI_Lib_Epq_Psi(istate,ITLEV,IULEV,One,issg2,ZVEC(:,ivlev-ixyzsta+1+nxyzdim*(ixlev-1)),BUFT)
      end if
      ! Etu Evx * (at|vx) -> Xau
      if (NXY_work == NLEV) then
        ipxy = ij2idx(ivlev,iulev)
        if ((ipxy >= ipxysta) .and. (ipxy <= ipxyend)) &
          Xvec(1:nsgm1,ipxy-ipxysta+1) = Xvec(1:nsgm1,ipxy-ipxysta+1)+buft(1:nsgm1)
      else
        Xvec(1:nsgm1,ivlev-ixyzsta+1+nxyzdim*(iulev-1)) = Xvec(1:nsgm1,ivlev-ixyzsta+1+nxyzdim*(iulev-1))+buft(1:nsgm1)
      end if
    end do
  end do
  call Free_Tsk(ID)

# ifdef _MOLCAS_MPP_
  if (is_real_par()) call GADGOP(Xvec(:,:),MXCI*NXVEC,'+')
# endif

end subroutine NEVPT2_E4_XVEC

!-----------------------------------------------------------------------

subroutine NEVPT2_E4_contract1(iSym,NLEV,idx2ij,ipxysta,ipxyend,BA,BC,iOffA,iOffC,Xcont)

  integer(kind=iwp), intent(in) :: iSym, NLEV, idx2ij(2,NLEV**2), ipxysta, ipxyend, iOffA(8), iOffC(8)
  real(kind=wp), intent(inout) :: BA(:), BC(:)
  real(kind=wp), intent(out) :: Xcont(:,:)
  integer(kind=iwp) :: I, ID, ip1, ipxy, iS0, issg1, istu, ISUP, isvx, it, itlev, iu, iulev, iv, ivlev, ix, ixlev, iz, izlev, &
                       JSUP, nlev2, nTask, nxy
  real(kind=wp) :: tmp1, tmp2

  ! E*X and E*Y terms.
  ! <Psi|E_tu X_vx> = XcontG3(v,x,t,u) and <Psi|E_tu Y_vx> = XcontG3(v,x,u,t)+YD2(v,x,t,u).
  ! Both are complete on every rank, so that no CI vector and no reduction of Xcont is needed.

  if (NXY_work == NLEV) then
    nxy = ipxyend-ipxysta+1
  else
    nxy = NLEV*nxyzdim
  end if
  NLEV2 = NLEV**2
  Xcont(1:nxy,1:nlev2) = Zero
  do ip1=1,nlev2
    it = CI_Lib_Space(istate)%L2Act(idx2ij(1,ip1))
    iu = CI_Lib_Space(istate)%L2Act(idx2ij(2,ip1))
    if (NXY_work == NLEV) then
      do ipxy=ipxysta,ipxyend
        iv = CI_Lib_Space(istate)%L2Act(idx2ij(1,ipxy))
        ix = CI_Lib_Space(istate)%L2Act(idx2ij(2,ipxy))
        Xcont(ipxy-ipxysta+1,ip1) = XcontG3(iv,ix,it,iu)
      end do
    else
      do ivlev=ixyzsta,ixyzend
        iv = CI_Lib_Space(istate)%L2Act(ivlev)
        do ixlev=1,nlev
          ix = CI_Lib_Space(istate)%L2Act(ixlev)
          Xcont(ivlev-ixyzsta+1+nxyzdim*(ixlev-1),ip1) = XcontG3(iv,ix,it,iu)
        end do
      end do
    end if
  end do

  nTask = nlev2
  call Init_Tsk(ID,nTask)
  do while (Rsv_Tsk(ID,ip1))
    itlev = idx2ij(1,ip1)
    iulev = idx2ij(2,ip1)
    istu = Mul(CI_Lib_Space(istate)%ISm(itlev),CI_Lib_Space(istate)%ISm(iulev))
    issg1 = Mul(istu,CI_Lib_Space(istate)%STSym)
    if (issg1 /= iSym) cycle
    it = CI_Lib_Space(istate)%L2Act(itlev)
    iu = CI_Lib_Space(istate)%L2Act(iulev)
    do ipxy=ipxysta,ipxyend
      ivlev = idx2ij(1,ipxy)
      ixlev = idx2ij(2,ipxy)
      iv = CI_Lib_Space(istate)%L2Act(ivlev)
      ix = CI_Lib_Space(istate)%L2Act(ixlev)
      isvx = Mul(CI_Lib_Space(istate)%ISm(ivlev),CI_Lib_Space(istate)%ISm(ixlev))
      ! ----- E*X and E*Y terms
      ! Etu Xvx = Xvx Eut
      if (NXY_work == NLEV) then
        tmp1 = Xcont(ipxy-ipxysta+1,ip1)
        tmp2 = XcontG3(iv,ix,iu,it)+YD2(iv,ix,it,iu)
      else
        !if (ivlev == ixy_local) then
        if ((ivlev >= ixyzsta) .and. (ivlev <= ixyzend)) then
          tmp1 = Xcont(ivlev-ixyzsta+1+nxyzdim*(ixlev-1),ip1)
          tmp2 = XcontG3(iv,ix,iu,it)+YD2(iv,ix,it,iu)
        else
          tmp1 = Zero
          tmp2 = Zero
        end if
      end if
      if (abs(tmp1) >= 1.0e-12_wp) then
        do izlev=1,nlev
          iz = CI_Lib_Space(istate)%L2Act(izlev)
          iS0 = Mul(CI_Lib_Space(istate)%ISm(izlev),istu)
          if (Mul(CI_Lib_Space(istate)%ISm(izlev),isvx) == iS0) then
            ! A: A_{zut,vzx} <-- -del(zz) Etu Xvx = -Xvx Eut
            ISUP = KTUV(iZ,iU,iT)-nTUVES(iS0)
            JSUP = KTUV(iV,iZ,iX)-nTUVES(iS0)
            if (isup >= jsup) then
              I = iTri(ISUP,JSUP)
              BA(iOffA(iS0)+I) = BA(iOffA(iS0)+I)-tmp1
            end if
            ! A: A_{zut,zvx} <-- -del(zz) Etu Xvx (E*X from tilde{E})
            ISUP = KTUV(iZ,iU,iT)-nTUVES(iS0)
            JSUP = KTUV(iZ,iV,iX)-nTUVES(iS0)
            if (isup >= jsup) then
              I = iTri(ISUP,JSUP)
              BA(iOffA(iS0)+I) = BA(iOffA(iS0)+I)+Two*tmp1
            end if
          end if
        end do
      end if

      if (abs(tmp2) >= 1.0e-12_wp) then
        do izlev=1,nlev
          iz = CI_Lib_Space(istate)%L2Act(izlev)
          iS0 = Mul(CI_Lib_Space(istate)%ISm(izlev),istu)
          if (Mul(CI_Lib_Space(istate)%ISm(izlev),isvx) == iS0) then
            ! C: A_{zut,vxz} <-- del(zz) Etu Yvx = Yvx Eut
            ISUP = KTUV(iZ,iU,iT)-nTUVES(iS0)
            JSUP = KTUV(iV,iX,iZ)-nTUVES(iS0)
            if (isup >= jsup) then
              I = iTri(ISUP,JSUP)
              BC(iOffC(iS0)+I) = BC(iOffC(iS0)+I)+tmp2
            end if
            ! A: A_{zut,zxv} <-- -del(zz) Etu Xvx
            ISUP = KTUV(iZ,iU,iT)-nTUVES(iS0)
            JSUP = KTUV(iZ,iX,iV)-nTUVES(iS0)
            if (isup >= jsup) then
              I = iTri(ISUP,JSUP)
              BA(iOffA(iS0)+I) = BA(iOffA(iS0)+I)-Two*tmp2
            end if
          end if
        end do
      end if
    end do
  end do

  call Free_Tsk(ID)

end subroutine NEVPT2_E4_contract1

!-----------------------------------------------------------------------

subroutine NEVPT2_E4_contract2(iSym,NLEV,idx2ij,ij2idx,ipxysta,ipxyend,BUFT,CI,XVEC,BA,BC,iOffA,iOffC,Xcont,Xtmp,ZVEC)

  integer(kind=iwp), intent(in) :: iSym, NLEV, idx2ij(2,NLEV**2), ij2idx(NLEV,NLEV), ipxysta, ipxyend, iOffA(8), iOffC(8)
  real(kind=wp), intent(inout) :: BUFT(:), BA(:), BC(:)
  real(kind=wp), intent(in) :: CI(:), XVEC(MXCI,NXVEC), Xcont(:,:)
  real(kind=wp), intent(out) :: Xtmp(:,:), ZVEC(:,:)
  ! iTag_E4 : tag of the reused CI vector for CI_Lib_Epq_Psi
  integer(kind=iwp) :: I, ibufxy, ID, ip1, ip2, ipxy, iS0, issg1, issg2, istu, ISUP, isvx, isyz, it, iTag_E4, itlev, iu, iulev, &
                       iv, ivlev, ix, ixlev, iy, iylev, iz, izlev, JSUP, nbufxy, nlev2, nsgm1, nsgm2, nTask, nxy
  real(kind=wp) :: tmp1, tmp2
  logical(kind=iwp) :: do_dgemm

  if (NXY_work == NLEV) then
    nxy = ipxyend-ipxysta+1
  else
    !nxy = NLEV
    nxy = NLEV*nxyzdim
  end if
  NLEV2 = NLEV*NLEV
  nsgm2 = 0

  nTask = nlev2
  call Init_Tsk(ID,nTask)
  do while (Rsv_Tsk(ID,ip1))
    iylev = idx2ij(1,ip1)
    izlev = idx2ij(2,ip1)
    isyz = Mul(CI_Lib_Space(istate)%ISm(iylev),CI_Lib_Space(istate)%ISm(izlev))
    issg1 = Mul(isyz,CI_Lib_Space(istate)%STSym)
    nsgm1 = CI_Lib_Space(istate)%nCSF(issg1)
    iy = CI_Lib_Space(istate)%L2Act(iylev)
    iz = CI_Lib_Space(istate)%L2Act(izlev)
    BUFT(1:nsgm1) = Zero
    call CI_Lib_Epq_Psi(istate,IYLEV,IZLEV,One,CI_Lib_Space(istate)%STSym,CI,BUFT(:))
    iTag_E4 = CI_New_Tag()

    if (NXY_work == NLEV) then
      Zvec(1:MXCI,1:nlev2-ip1+1) = Zero
    else
      Zvec(1:MXCI,1:nxy) = Zero
    end if
    !Zvec(1:MXCI,1:nlev2-ip1+1) = Zero
    do_dgemm = .false.
    nbufxy = 0
    ibufxy = ip1
    do ip2=ip1,nlev2
      ivlev = idx2ij(1,ip2)
      ixlev = idx2ij(2,ip2)
      isvx = Mul(CI_Lib_Space(istate)%ISm(ivlev),CI_Lib_Space(istate)%ISm(ixlev))
      issg2 = Mul(isvx,issg1) ! symmetry of <I|EvxEyz|Psi>
      nbufxy = nbufxy+1
      if (issg2 /= iSym) then
        if ((NXY_work /= NLEV) .and. (nbufxy == nlev)) then
          nsgm2 = CI_Lib_Space(istate)%nCSF(iSym)
          call dgemm_('T','N',nxy,nbufxy,nsgm2,One,Xvec(:,:),mxci,ZVEC(:,:),mxci,Zero,Xtmp(:,ibufxy-ip1+1),NXVEC)
          nbufxy = 0
          ibufxy = ip2+1
          Zvec(1:MXCI,1:nxy) = Zero
        end if
        cycle
      end if
      nsgm2 = CI_Lib_Space(istate)%nCSF(issg2)
      iv = CI_Lib_Space(istate)%L2Act(ivlev)
      ix = CI_Lib_Space(istate)%L2Act(ixlev)
      if (NXY_work == NLEV) then
        call CI_Lib_Epq_Psi(istate,IVLEV,IXLEV,One,issg1,BUFT(:),ZVEC(1:nsgm2,ip2-ip1+1),iTag_E4)
      else
        call CI_Lib_Epq_Psi(istate,IVLEV,IXLEV,One,issg1,BUFT(:),ZVEC(1:nsgm2,nbufxy),iTag_E4)
        if (nbufxy == nlev) then
          call dgemm_('T','N',nxy,nbufxy,nsgm2,One,Xvec(:,:),mxci,ZVEC(:,:),mxci,Zero,Xtmp(:,ibufxy-ip1+1),NXVEC)
          nbufxy = 0
          ibufxy = ip2+1
          Zvec(1:MXCI,1:nxy) = Zero
        end if
      end if
      do_dgemm = .true.
    end do

    if (NXY_work == NLEV) then
      if ((nlev2-ip1+1 == 0) .or. (nsgm2 == 0) .or. (.not. do_dgemm)) then
        Xtmp(:,:) = Zero
      else
        call dgemm_('T','N',nxy,nlev2-ip1+1,nsgm2,One,Xvec(:,:),mxci,ZVEC(:,:),mxci,Zero,Xtmp(:,:),NXVEC)
      end if
    else if ((NXY_work /= NLEV) .and. (nbufxy > 0)) then
      call dgemm_('T','N',nxy,nbufxy,nsgm2,One,Xvec(:,:),mxci,ZVEC(:,:),mxci,Zero,Xtmp(:,ibufxy-ip1+1),NXVEC)
    end if
    do ip2=ip1,nlev2
      ivlev = idx2ij(1,ip2)
      ixlev = idx2ij(2,ip2)
      isvx = Mul(CI_Lib_Space(istate)%ISm(ivlev),CI_Lib_Space(istate)%ISm(ixlev))
      issg2 = Mul(isvx,issg1) ! symmetry of <I|EvxEyz|Psi>
      if (issg2 /= iSym) cycle
      nsgm2 = CI_Lib_Space(istate)%nCSF(issg2)
      iv = CI_Lib_Space(istate)%L2Act(ivlev)
      ix = CI_Lib_Space(istate)%L2Act(ixlev)
      do ipxy=ipxysta,ipxyend
        itlev = idx2ij(1,ipxy)
        iulev = idx2ij(2,ipxy)
        istu = Mul(CI_Lib_Space(istate)%ISm(itlev),CI_Lib_Space(istate)%ISm(iulev))
        it = CI_Lib_Space(istate)%L2Act(itlev)
        iu = CI_Lib_Space(istate)%L2Act(iulev)
        ! ----- E*E*X terms
        if (NXY_work == NLEV) then
          tmp1 = Xtmp(ipxy-ipxysta+1,ip2-ip1+1)
        else
          !if (itlev == ixy_local) then
          if ((itlev >= ixyzsta) .and. (itlev <= ixyzend)) then
            !tmp1 = Xtmp(iulev,ip2-ip1+1)
            tmp1 = Xtmp(itlev-ixyzsta+1+nxyzdim*(iulev-1),ip2-ip1+1)
          else
            tmp1 = Zero
          end if
        end if
        if (abs(tmp1) >= 1.0e-12_wp) call Add_MKBNEVAC_Xvec(iv,ix,iy,iz,ivlev,ixlev,isvx,isyz)
        ! ----- E*E*Y terms
        ! <Psi|E_vx E_yz Y_tu> = <Psi|E_zy E_xv X_tu> + YD3(t,u,v,x,y,z)
        ! (batched: only the batch that owns t adds the correction)
        if ((NXY_work == NLEV) .or. ((itlev >= ixyzsta) .and. (itlev <= ixyzend))) then
          tmp2 = tmp1+YD3(it,iu,iv,ix,iy,iz)
          if (abs(tmp2) >= 1.0e-12_wp) call Add_MKBNEVAC_Yvec(iz,iy,ix,iv,izlev,iylev,isyz,isvx)
        end if
      end do

      if (ip2 /= ip1) then
        ! EyzEvx = EvxEyz + Eyx del(vz) - Evz del(yx)
        ! Note that the index of ipxy for Xcont is reversed
        if ((iv == iz) .and. &
            (iSym == Mul(Mul(CI_Lib_Space(istate)%ISm(iylev),CI_Lib_Space(istate)%ISm(ixlev)),CI_Lib_Space(istate)%STSym))) then
          ipxy = ij2idx(ixlev,iylev)
          Xtmp(1:nxy,ip2-ip1+1) = Xtmp(1:nxy,ip2-ip1+1)+Xcont(1:nxy,ipxy)
        end if
        if ((iy == ix) .and. &
            (iSym == Mul(Mul(CI_Lib_Space(istate)%ISm(ivlev),CI_Lib_Space(istate)%ISm(izlev)),CI_Lib_Space(istate)%STSym))) then
          ipxy = ij2idx(izlev,ivlev)
          Xtmp(1:nxy,ip2-ip1+1) = Xtmp(1:nxy,ip2-ip1+1)-Xcont(1:nxy,ipxy)
        end if

        do ipxy=ipxysta,ipxyend
          itlev = idx2ij(1,ipxy)
          iulev = idx2ij(2,ipxy)
          istu = Mul(CI_Lib_Space(istate)%ISm(itlev),CI_Lib_Space(istate)%ISm(iulev))
          it = CI_Lib_Space(istate)%L2Act(itlev)
          iu = CI_Lib_Space(istate)%L2Act(iulev)
          ! ----- E*E*X terms
          if (NXY_work == NLEV) then
            tmp1 = Xtmp(ipxy-ipxysta+1,ip2-ip1+1)
          else! if (NXY_work == 1) then
            !if (itlev == ixy_local) then
            if ((itlev >= ixyzsta) .and. (itlev <= ixyzend)) then
              !tmp1 = Xtmp(iulev,ip2-ip1+1)
              tmp1 = Xtmp(itlev-ixyzsta+1+nxyzdim*(iulev-1),ip2-ip1+1)
            else
              tmp1 = Zero
            end if
          end if
          if (abs(tmp1) >= 1.0e-12_wp) call Add_MKBNEVAC_Xvec(iy,iz,iv,ix,iylev,izlev,isyz,isvx)
          ! ----- E*E*Y terms
          ! <Psi|E_yz E_vx Y_tu> = <Psi|E_xv E_zy X_tu> + YD3(t,u,y,z,v,x)
          if ((NXY_work == NLEV) .or. ((itlev >= ixyzsta) .and. (itlev <= ixyzend))) then
            tmp2 = tmp1+YD3(it,iu,iy,iz,iv,ix)
            if (abs(tmp2) >= 1.0e-12_wp) call Add_MKBNEVAC_Yvec(ix,iv,iz,iy,ixlev,ivlev,isvx,isyz)
          end if
        end do
      end if
    end do
  end do

  call Free_Tsk(ID)

  contains

  subroutine Add_MKBNEVAC_Xvec(iv_,ix_,iy_,iz_,ivlev_,ixlev_,isvx_,isyz_)

    integer(kind=iwp), intent(in) :: iv_, ix_, iy_, iz_, ivlev_, ixlev_, isvx_, isyz_

    iS0 = Mul(CI_Lib_Space(istate)%ISm(ixlev_),isyz_)
    if (Mul(CI_Lib_Space(istate)%ISm(ivlev_),istu) == iS0) then
      ! C: A_{xyz,vtu} <-- Xtu Evx Eyz
      ISUP = KTUV(iX_,iY_,iZ_)-nTUVES(iS0)
      JSUP = KTUV(iV_,iT,iU)-nTUVES(iS0)
      if (isup >= jsup) then
        I = iTri(ISUP,JSUP)
        BC(iOffC(iS0)+I) = BC(iOffC(iS0)+I)+tmp1
      end if
    end if
    iS0 = Mul(CI_Lib_Space(istate)%ISm(ivlev_),isyz_)
    if (Mul(CI_Lib_Space(istate)%ISm(ixlev_),istu) == iS0) then
      ! A: A_{vyz,xtu} <-- -Xtu Evx Eyz
      ISUP = KTUV(iV_,iY_,iZ_)-nTUVES(iS0)
      JSUP = KTUV(iX_,iT,iU)-nTUVES(iS0)
      if (isup >= jsup) then
        I = iTri(ISUP,JSUP)
        BA(iOffA(iS0)+I) = BA(iOffA(iS0)+I)-tmp1
      end if
    end if
    iS0 = Mul(CI_Lib_Space(istate)%ISm(iulev),isyz_)
    if (Mul(CI_Lib_Space(istate)%ISm(itlev),isvx_) == iS0) then
      ! A: A_{uyz,txv} <-- -Xtu Evx Eyz
      ISUP = KTUV(iU,iY_,iZ_)-nTUVES(iS0)
      JSUP = KTUV(iT,iX_,iV_)-nTUVES(iS0)
      if (isup >= jsup) then
        I = iTri(ISUP,JSUP)
        BA(iOffA(iS0)+I) = BA(iOffA(iS0)+I)-tmp1
      end if
    end if

  end subroutine Add_MKBNEVAC_Xvec

  subroutine Add_MKBNEVAC_Yvec(iv_,ix_,iy_,iz_,ivlev_,ixlev_,isvx_,isyz_)

    integer(kind=iwp), intent(in) :: iv_, ix_, iy_, iz_, ivlev_, ixlev_, isvx_, isyz_

    iS0 = Mul(CI_Lib_Space(istate)%ISm(ixlev_),isyz_)
    if (Mul(CI_Lib_Space(istate)%ISm(ivlev_),istu) == iS0) then
      ! C: A_{xyz,vut} <-- -Ytu Evx Eyz
      ISUP = KTUV(iX_,iY_,iZ_)-nTUVES(iS0)
      JSUP = KTUV(iV_,iU,iT)-nTUVES(iS0)
      if (isup >= jsup) then
        I = iTri(ISUP,JSUP)
        BC(iOffC(iS0)+I) = BC(iOffC(iS0)+I)-tmp2
      end if
    end if
    iS0 = Mul(CI_Lib_Space(istate)%ISm(iulev),isyz_)
    if (Mul(CI_Lib_Space(istate)%ISm(itlev),isvx_) == iS0) then
      ! C: A_{uyz,txv} <-- -Ytu Evx Eyz
      ISUP = KTUV(iU,iY_,iZ_)-nTUVES(iS0)
      JSUP = KTUV(iT,iX_,iV_)-nTUVES(iS0)
      if (isup >= jsup) then
        I = iTri(ISUP,JSUP)
        BC(iOffC(iS0)+I) = BC(iOffC(iS0)+I)-tmp2
      end if
    end if
    iS0 = Mul(CI_Lib_Space(istate)%ISm(ivlev_),isyz_)
    if (Mul(CI_Lib_Space(istate)%ISm(ixlev_),istu) == iS0) then
      ! A: A_{vyz,xut} <-- +Xtu Evx Eyz
      ISUP = KTUV(iV_,iY_,iZ_)-nTUVES(iS0)
      JSUP = KTUV(iX_,iU,iT)-nTUVES(iS0)
      if (isup >= jsup) then
        I = iTri(ISUP,JSUP)
        BA(iOffA(iS0)+I) = BA(iOffA(iS0)+I)+tmp2
      end if
    end if

  end subroutine Add_MKBNEVAC_Yvec

end subroutine NEVPT2_E4_contract2

!-----------------------------------------------------------------------

subroutine NEVPT2_E4_derivative1(iSym0,iSym,NLEV,idx2ij,ij2idx,ipxysta,ipxyend,BDERA,BDERC,Xcont)

  integer(kind=iwp), intent(in) :: iSym0, iSym, NLEV, idx2ij(2,NLEV**2), ij2idx(NLEV,NLEV), ipxysta, ipxyend
  real(kind=wp), intent(in) :: BDERA(:,:), BDERC(:,:)
  real(kind=wp), intent(out) :: Xcont(:,:)
  integer(kind=iwp) :: ID, ip1, iput, ipxy, issg1, istu, ISUP, isvx, it, itlev, iu, iulev, iv, ivlev, ix, ixlev, iz, izlev, JSUP, &
                       nlev2, nTask, nxy
  real(kind=wp) :: tmp1, tmp2

  ! Weights of the E*X and E*Y contractions of contract1.
  ! <Psi|E_tu Y_vx> = <Psi|E_ut X_vx> + YD2, so the Y weight goes to the X plane at the pair (u,t).
  ! The YD2 part is handled by BDN_YD.
  ! The array is accumulated (another task may own (u,t)) and reduced in derivative2.

  if (NXY_work == NLEV) then
    nxy = ipxyend-ipxysta+1
  else
    nxy = NLEV*nxyzdim
  end if
  NLEV2 = NLEV**2
  Xcont(1:nxy,1:nlev2) = Zero

  nTask = nlev2
  call Init_Tsk(ID,nTask)
  do while (Rsv_Tsk(ID,ip1))
    itlev = idx2ij(1,ip1)
    iulev = idx2ij(2,ip1)
    istu = Mul(CI_Lib_Space(istate)%ISm(itlev),CI_Lib_Space(istate)%ISm(iulev))
    issg1 = Mul(istu,CI_Lib_Space(istate)%STSym)
    if (issg1 /= iSym) cycle
    it = CI_Lib_Space(istate)%L2Act(itlev)
    iu = CI_Lib_Space(istate)%L2Act(iulev)
    iput = ij2idx(iulev,itlev)
    do ipxy=ipxysta,ipxyend
      ivlev = idx2ij(1,ipxy)
      ixlev = idx2ij(2,ipxy)
      iv = CI_Lib_Space(istate)%L2Act(ivlev)
      ix = CI_Lib_Space(istate)%L2Act(ixlev)
      isvx = Mul(CI_Lib_Space(istate)%ISm(ivlev),CI_Lib_Space(istate)%ISm(ixlev))
      if ((NXY_work /= NLEV) .and. ((ivlev < ixyzsta) .or. (ivlev > ixyzend))) cycle
      ! ----- E*X and E*Y terms
      tmp1 = Zero
      tmp2 = Zero
      do izlev=1,nlev
        iz = CI_Lib_Space(istate)%L2Act(izlev)
        if ((Mul(CI_Lib_Space(istate)%ISm(izlev),istu) == iSym0) .and. (Mul(CI_Lib_Space(istate)%ISm(izlev),isvx) == iSym0)) then
          ! A: A_{zut,vzx} <-- -del(zz) Etu Xvx = -Xvx Eut
          ISUP = KTUV(iZ,iU,iT)-nTUVES(iSYM0)
          JSUP = KTUV(iV,iZ,iX)-nTUVES(iSYM0)
          tmp1 = tmp1-BDERA(ISUP,JSUP)
          ! A: A_{zut,zvx} <-- -del(zz) Etu Xvx (E*X from tilde{E})
          ISUP = KTUV(iZ,iU,iT)-nTUVES(iSYM0)
          JSUP = KTUV(iZ,iV,iX)-nTUVES(iSYM0)
          tmp1 = tmp1+Two*BDERA(ISUP,JSUP)
          ! C: A_{zut,vxz} <-- del(zz) Etu Yvx = Yvx Eut
          ISUP = KTUV(iZ,iU,iT)-nTUVES(iSYM0)
          JSUP = KTUV(iV,iX,iZ)-nTUVES(iSYM0)
          tmp2 = tmp2+BDERC(ISUP,JSUP)
          ! A: A_{zut,zxv} <-- -del(zz) Etu Xvx
          ISUP = KTUV(iZ,iU,iT)-nTUVES(iSYM0)
          JSUP = KTUV(iZ,iX,iV)-nTUVES(iSYM0)
          tmp2 = tmp2-Two*BDERA(ISUP,JSUP)
        end if
      end do
      if (NXY_work == NLEV) then
        Xcont(ipxy-ipxysta+1,ip1) = Xcont(ipxy-ipxysta+1,ip1)+tmp1
        Xcont(ipxy-ipxysta+1,iput) = Xcont(ipxy-ipxysta+1,iput)+tmp2
      else
        Xcont(ivlev-ixyzsta+1+nxyzdim*(ixlev-1),ip1) = Xcont(ivlev-ixyzsta+1+nxyzdim*(ixlev-1),ip1)+tmp1
        Xcont(ivlev-ixyzsta+1+nxyzdim*(ixlev-1),iput) = Xcont(ivlev-ixyzsta+1+nxyzdim*(ixlev-1),iput)+tmp2
      end if
    end do
  end do

  call Free_Tsk(ID)

end subroutine NEVPT2_E4_derivative1

!-----------------------------------------------------------------------

subroutine NEVPT2_E4_derivative2(iSym0,iSym,NLEV,idx2ij,ij2idx,ipxysta,ipxyend,BUFT,CI,BDERA,BDERC,Xcont,Xcontder,Xder,ZVEC, &
                                 Xtmp)
  integer(kind=iwp), intent(in) :: iSym0, iSym, NLEV, idx2ij(2,NLEV**2), ij2idx(NLEV,NLEV), ipxysta, ipxyend
  real(kind=wp), intent(inout) :: BUFT(:), Xcont(:,:), Xcontder(:,:), Xder(:,:), ZVEC(:,:), Xtmp(:,:)
  real(kind=wp), intent(in) :: CI(:), BDERA(:,:), BDERC(:,:)
  ! iTag_E4 : tag of the reused CI vector for CI_Lib_Epq_Psi
  integer(kind=iwp) :: ibufxy, ID, ip1, ip2, ip23, ip3, ipxy, issg2, issg3, istu, ISUP, isvx, isyz, it, iTag_E4, itlev, iu, iulev, &
                       iv, ivlev, ix, ixlev, iy, iylev, iz, izlev, JSUP, nbufxy, nlev2, nsgm2, nsgm3, nTask, nxy
  real(kind=wp) :: tmp1, tmp2

  if (NXY_work == NLEV) then
    nxy = ipxyend-ipxysta+1
  else
    nxy = NLEV*nxyzdim
  end if
  NLEV2 = NLEV**2

  Xder(1:mxci,1:nxy) = Zero

  Xcontder(1:nxvec,1:nTri_Elem(nlev2)) = Zero
  nTask = nlev2
  call Init_Tsk(ID,nTask)
  do while (Rsv_Tsk(ID,ip3))
    iylev = idx2ij(1,ip3)
    izlev = idx2ij(2,ip3)
    isyz = Mul(CI_Lib_Space(istate)%ISm(iylev),CI_Lib_Space(istate)%ISm(izlev))
    issg3 = Mul(isyz,CI_Lib_Space(istate)%STSym)
    nsgm3 = CI_Lib_Space(istate)%nCSF(issg3)
    iy = CI_Lib_Space(istate)%L2Act(iylev)
    iz = CI_Lib_Space(istate)%L2Act(izlev)
    Xtmp(1:nxy,1:nlev2-ip3+1) = Zero
    do ip2=ip3,nlev2
      ivlev = idx2ij(1,ip2)
      ixlev = idx2ij(2,ip2)
      isvx = Mul(CI_Lib_Space(istate)%ISm(ivlev),CI_Lib_Space(istate)%ISm(ixlev))
      issg2 = Mul(isvx,issg3) ! symmetry of <I|EvxEyz|Psi>
      if (issg2 /= iSym) cycle
      nsgm2 = CI_Lib_Space(istate)%nCSF(issg2)
      iv = CI_Lib_Space(istate)%L2Act(ivlev)
      ix = CI_Lib_Space(istate)%L2Act(ixlev)

      do ipxy=ipxysta,ipxyend
        itlev = idx2ij(1,ipxy)
        iulev = idx2ij(2,ipxy)
        istu = Mul(CI_Lib_Space(istate)%ISm(itlev),CI_Lib_Space(istate)%ISm(iulev))
        it = CI_Lib_Space(istate)%L2Act(itlev)
        iu = CI_Lib_Space(istate)%L2Act(iulev)
        if ((NXY_work /= NLEV) .and. ((itlev < ixyzsta) .or. (itlev > ixyzend))) cycle
        ! ----- E*E*X terms
        ! The Y targets of (z,y,x,v) are fed by this X contraction (see contract2)
        call Add_MKBNEVAC_Xvec(iv,ix,iy,iz,ivlev,ixlev,isvx,isyz,tmp1)
        call Add_MKBNEVAC_Yvec(iz,iy,ix,iv,izlev,iylev,isyz,isvx,tmp2)
        tmp1 = tmp1+tmp2
        if (NXY_work == NLEV) then
          Xtmp(ipxy-ipxysta+1,ip2-ip3+1) = Xtmp(ipxy-ipxysta+1,ip2-ip3+1)+tmp1
        else
          Xtmp(itlev-ixyzsta+1+nxyzdim*(iulev-1),ip2-ip3+1) = Xtmp(itlev-ixyzsta+1+nxyzdim*(iulev-1),ip2-ip3+1)+tmp1
        end if
      end do
      if (ip2 /= ip3) then
        ! EyzEvx = EvxEyz + Eyx del(vz) - Evz del(yx)
        ! Note that the index of ipxy for Xcont is reversed
        do ipxy=ipxysta,ipxyend
          itlev = idx2ij(1,ipxy)
          iulev = idx2ij(2,ipxy)
          istu = Mul(CI_Lib_Space(istate)%ISm(itlev),CI_Lib_Space(istate)%ISm(iulev))
          it = CI_Lib_Space(istate)%L2Act(itlev)
          iu = CI_Lib_Space(istate)%L2Act(iulev)
          if ((NXY_work /= NLEV) .and. ((itlev < ixyzsta) .or. (itlev > ixyzend))) cycle
          ! ----- E*E*X terms
          ! The Y targets of (x,v,z,y) are fed by this X contraction (see contract2)
          call Add_MKBNEVAC_Xvec(iy,iz,iv,ix,iylev,izlev,isyz,isvx,tmp1)
          call Add_MKBNEVAC_Yvec(ix,iv,iz,iy,ixlev,ivlev,isvx,isyz,tmp2)
          tmp1 = tmp1+tmp2
          if (NXY_work == NLEV) then
            Xtmp(ipxy-ipxysta+1,ip2-ip3+1) = Xtmp(ipxy-ipxysta+1,ip2-ip3+1)+tmp1
          else
            Xtmp(itlev-ixyzsta+1+nxyzdim*(iulev-1),ip2-ip3+1) = Xtmp(itlev-ixyzsta+1+nxyzdim*(iulev-1),ip2-ip3+1)+tmp1
          end if
          if ((iv == iz) .and. &
              (iSym == Mul(Mul(CI_Lib_Space(istate)%ISm(iylev),CI_Lib_Space(istate)%ISm(ixlev)),CI_Lib_Space(istate)%STSym))) then
            ip1 = ij2idx(ixlev,iylev)
            if (NXY_work == NLEV) then
              Xcont(ipxy-ipxysta+1,ip1) = Xcont(ipxy-ipxysta+1,ip1)+tmp1
            else if ((itlev >= ixyzsta) .and. (itlev <= ixyzend)) then
              Xcont(itlev-ixyzsta+1+nxyzdim*(iulev-1),ip1) = Xcont(itlev-ixyzsta+1+nxyzdim*(iulev-1),ip1)+tmp1
            end if
          end if
          if ((iy == ix) .and. &
              (iSym == Mul(Mul(CI_Lib_Space(istate)%ISm(ivlev),CI_Lib_Space(istate)%ISm(izlev)),CI_Lib_Space(istate)%STSym))) then
            ip1 = ij2idx(izlev,ivlev)
            if (NXY_work == NLEV) then
              Xcont(ipxy-ipxysta+1,ip1) = Xcont(ipxy-ipxysta+1,ip1)-tmp1
            else if ((itlev >= ixyzsta) .and. (itlev <= ixyzend)) then
              Xcont(itlev-ixyzsta+1+nxyzdim*(iulev-1),ip1) = Xcont(itlev-ixyzsta+1+nxyzdim*(iulev-1),ip1)-tmp1
            end if
          end if
        end do
      end if
    end do

    BUFT(1:nsgm3) = Zero
    call CI_Lib_Epq_Psi(istate,IYLEV,IZLEV,One,CI_Lib_Space(istate)%STSym,CI,BUFT(:))
    iTag_E4 = CI_New_Tag()

    if (NXY_work == NLEV) then
      Zvec(1:MXCI,1:nlev2-ip3+1) = Zero
    else
      Zvec(1:MXCI,1:nxy) = Zero
    end if
    nbufxy = 0
    ibufxy = ip3
    do ip2=ip3,nlev2
      ivlev = idx2ij(1,ip2)
      ixlev = idx2ij(2,ip2)
      isvx = Mul(CI_Lib_Space(istate)%ISm(ivlev),CI_Lib_Space(istate)%ISm(ixlev))
      issg2 = Mul(isvx,issg3) ! symmetry of <I|EvxEyz|Psi>
      nsgm2 = CI_Lib_Space(istate)%nCSF(issg2)
      nbufxy = nbufxy+1
      ! see contract2, if symmetries are to be actived
      if (issg2 /= iSym) cycle
      iv = CI_Lib_Space(istate)%L2Act(ivlev)
      ix = CI_Lib_Space(istate)%L2Act(ixlev)
      if (NXY_work == NLEV) then
        call CI_Lib_Epq_Psi(istate,IVLEV,IXLEV,One,issg3,BUFT(:),ZVEC(1:nsgm2,ip2-ip3+1),iTag_E4)
      else
        call CI_Lib_Epq_Psi(istate,IVLEV,IXLEV,One,issg3,BUFT(:),ZVEC(1:nsgm2,nbufxy),iTag_E4)
        if (nbufxy == nlev) then
          call dgemm_('N','T',MXCI,nxy,nbufxy,One,ZVEC(:,:),MXCI,Xtmp(:,ibufxy-ip3+1),NXVEC,One,Xder(:,:),MXCI)
          nbufxy = 0
          ibufxy = ip2+1
          Zvec(1:MXCI,1:nxy) = Zero
        end if
      end if
      !! Compute Xder and left pre-derivative (something like <I|Evx|J>*Xyz^J)
      ip23 = iTri(ip2,ip3)
      Xcontder(1:nxy,ip23) = Xcontder(1:nxy,ip23)+Xtmp(1:nxy,ip2-ip3+1)
    end do

    if (nbufxy > 0) call dgemm_('N','T',MXCI,nxy,nbufxy,One,ZVEC(:,:),MXCI,Xtmp(:,ibufxy-ip3+1),NXVEC,One,Xder(:,:),MXCI)
  end do

  call Free_Tsk(ID)

# ifdef _MOLCAS_MPP_
  if (is_real_par()) then
    call GADGOP(Xcont,nxvec*nlev2,'+')
    call GADGOP(Xcontder,nxvec*nTri_Elem(nlev2),'+')
  end if
# endif

  contains

  subroutine Add_MKBNEVAC_Xvec(iv_,ix_,iy_,iz_,ivlev_,ixlev_,isvx_,isyz_,output)

    integer(kind=iwp), intent(in) :: iv_, ix_, iy_, iz_, ivlev_, ixlev_, isvx_, isyz_
    real(kind=wp), intent(out) :: output
    real(kind=wp) :: val

    val = Zero

    if ((Mul(CI_Lib_Space(istate)%ISm(ixlev_),isyz_) == iSym0) .and. (Mul(CI_Lib_Space(istate)%ISm(ivlev_),istu) == iSym0)) then
      ! C: A_{xyz,vtu} <-- Xtu Evx Eyz
      ISUP = KTUV(iX_,iY_,iZ_)-nTUVES(iSYM0)
      JSUP = KTUV(iV_,iT,iU)-nTUVES(iSYM0)
      val = val+BDERC(ISUP,JSUP)
    end if
    if ((Mul(CI_Lib_Space(istate)%ISm(ivlev_),isyz_) == iSym0) .and. (Mul(CI_Lib_Space(istate)%ISm(ixlev_),istu) == iSym0)) then
      ! A: A_{vyz,xtu} <-- -Xtu Evx Eyz
      ISUP = KTUV(iV_,iY_,iZ_)-nTUVES(iSYM0)
      JSUP = KTUV(iX_,iT,iU)-nTUVES(iSYM0)
      val = val-BDERA(ISUP,JSUP)
    end if
    if ((Mul(CI_Lib_Space(istate)%ISm(iulev),isyz_) == iSym0) .and. (Mul(CI_Lib_Space(istate)%ISm(itlev),isvx_) == iSym0)) then
      ! A: A_{uyz,txv} <-- -Xtu Evx Eyz
      ISUP = KTUV(iU,iY_,iZ_)-nTUVES(iSYM0)
      JSUP = KTUV(iT,iX_,iV_)-nTUVES(iSYM0)
      val = val-BDERA(ISUP,JSUP)
    end if

    output = val

  end subroutine Add_MKBNEVAC_Xvec

  subroutine Add_MKBNEVAC_Yvec(iv_,ix_,iy_,iz_,ivlev_,ixlev_,isvx_,isyz_,output)

    integer(kind=iwp), intent(in) :: iv_, ix_, iy_, iz_, ivlev_, ixlev_, isvx_, isyz_
    real(kind=wp), intent(out) :: output
    real(kind=wp) :: val

    val = Zero

    if ((Mul(CI_Lib_Space(istate)%ISm(ixlev_),isyz_) == iSym0) .and. (Mul(CI_Lib_Space(istate)%ISm(ivlev_),istu) == iSym0)) then
      ! C: A_{xyz,vut} <-- -Ytu Evx Eyz
      ISUP = KTUV(iX_,iY_,iZ_)-nTUVES(iSYM0)
      JSUP = KTUV(iV_,iU,iT)-nTUVES(iSYM0)
      val = val-BDERC(ISUP,JSUP)
    end if
    if ((Mul(CI_Lib_Space(istate)%ISm(iulev),isyz_) == iSym0) .and. (Mul(CI_Lib_Space(istate)%ISm(itlev),isvx_) == iSym0)) then
      ! C: A_{uyz,txv} <-- -Ytu Evx Eyz
      ISUP = KTUV(iU,iY_,iZ_)-nTUVES(iSYM0)
      JSUP = KTUV(iT,iX_,iV_)-nTUVES(iSYM0)
      val = val-BDERC(ISUP,JSUP)
    end if
    if ((Mul(CI_Lib_Space(istate)%ISm(ivlev_),isyz_) == iSym0) .and. (Mul(CI_Lib_Space(istate)%ISm(ixlev_),istu) == iSym0)) then
      ! A: A_{vyz,xut} <-- +Xtu Evx Eyz
      ISUP = KTUV(iV_,iY_,iZ_)-nTUVES(iSYM0)
      JSUP = KTUV(iX_,iU,iT)-nTUVES(iSYM0)
      val = val+BDERA(ISUP,JSUP)
    end if

    output = val

  end subroutine Add_MKBNEVAC_Yvec

end subroutine NEVPT2_E4_derivative2

!-----------------------------------------------------------------------

subroutine NEVPT2_E4_derivative3(iSym,NLEV,idx2ij,ipxysta,ipxyend,CI,Xcont,Xder,ZVEC,Xtmp)

  integer(kind=iwp), intent(in) :: iSym, NLEV, idx2ij(2,NLEV**2), ipxysta, ipxyend
  real(kind=wp), intent(in) :: CI(:)
  real(kind=wp), intent(inout) :: Xcont(:,:), Xder(:,:), ZVEC(:,:), Xtmp(:,:)
  integer(kind=iwp) :: ID, ip1, issg1, istu, itlev, iulev, nbufxy, nlev2, nsgm1, nTask, nxy

  if (NXY_work == NLEV) then
    nxy = ipxyend-ipxysta+1
  else
    nxy = NLEV*nxyzdim
  end if
  NLEV2 = NLEV**2

  nTask = nlev2
  call Init_Tsk(ID,nTask)
  nbufxy = 0
  do while (Rsv_Tsk(ID,ip1))
    itlev = idx2ij(1,ip1)
    iulev = idx2ij(2,ip1)
    istu = Mul(CI_Lib_Space(istate)%ISm(itlev),CI_Lib_Space(istate)%ISm(iulev))
    issg1 = Mul(istu,CI_Lib_Space(istate)%STSym)
    if (issg1 /= iSym) cycle
    nsgm1 = CI_Lib_Space(istate)%nCSF(issg1)
    !it = CI_Lib_Space(istate)%L2Act(itlev)
    !iu = CI_Lib_Space(istate)%L2Act(iulev)
    nbufxy = nbufxy+1
    ZVEC(1:nsgm1,nbufxy) = Zero
    call CI_Lib_Epq_Psi(istate,IULEV,ITLEV,One,CI_Lib_Space(istate)%STSym,CI,ZVEC(:,nbufxy))
    Xtmp(1:nxy,nbufxy) = Xcont(1:nxy,ip1)
    if (nbufxy == NZVEC) then
      ! ----- E*X terms (the E*Y terms are folded into Xcont by derivative1)
      call dgemm_('N','T',nsgm1,nxy,nbufxy,One,ZVEC(:,:),MXCI,Xtmp(:,:),NXVEC,One,Xder(:,:),MXCI)
      nbufxy = 0
    end if
  end do

  call Free_Tsk(ID)

  if (nbufxy > 0) call dgemm_('N','T',nsgm1,nxy,nbufxy,One,ZVEC(:,:),MXCI,Xtmp(:,:),NXVEC,One,Xder(:,:),MXCI)

# ifdef _MOLCAS_MPP_
  if (is_real_par()) call GADGOP(Xder(:,:),MXCI*NXVEC,'+')
# endif

end subroutine NEVPT2_E4_derivative3

!-----------------------------------------------------------------------

subroutine NEVPT2_E4_Xder1(iSym,NLEV,idx2ij,ij2idx,ipxysta,ipxyend,BUFT,CI,Xder,Gder,Zder)

  integer(kind=iwp), intent(in) :: iSym, NLEV, idx2ij(2,NLEV**2), ij2idx(NLEV,NLEV), ipxysta, ipxyend
  real(kind=wp), intent(inout) :: BUFT(:), Gder(:,:,:,:), Zder(:,:)
  real(kind=wp), intent(in) :: CI(:), Xder(:,:)
  ! iTag_E4 : tag of the reused CI vector for CI_Lib_Epq_Psi
  integer(kind=iwp) :: ID, ip1, ip2, ipxy, issg1, issg2, istu, isvx, it, iTag_E4, itlev, iu, iulev, iv, ivlev, ix, ixlev, iy, &
                       iylev, nlev2, nsgm1, nsgm2, nTask, nxy
  real(kind=wp), allocatable :: BUF1(:), BUF2(:)

  if (NXY_work == NLEV) then
    nxy = ipxyend-ipxysta+1
  else
    nxy = NLEV*nxyzdim
  end if
  NLEV2 = NLEV**2

  if (do_zder) then
    Zder(1:MXCI,1:nxy) = Zero
    nTask = NLEV2
    call Init_Tsk(ID,nTask)
    do while (Rsv_Tsk(ID,ip2))
      ivlev = idx2ij(1,ip2)
      ixlev = idx2ij(2,ip2)
      isvx = Mul(CI_Lib_Space(istate)%ISm(ivlev),CI_Lib_Space(istate)%ISm(ixlev))
      issg2 = Mul(isvx,CI_Lib_Space(istate)%STSym)
      nsgm2 = CI_Lib_Space(istate)%nCSF(issg2)
      iv = CI_Lib_Space(istate)%L2Act(ivlev)
      ix = CI_Lib_Space(istate)%L2Act(ixlev)
      if ((NXY_work /= NLEV) .and. ((ivlev < ixyzsta) .or. (ivlev > ixyzend))) cycle
      do ip1=1,nlev2
        itlev = idx2ij(1,ip1)
        iulev = idx2ij(2,ip1)
        istu = Mul(CI_Lib_Space(istate)%ISm(itlev),CI_Lib_Space(istate)%ISm(iulev))
        issg1 = Mul(istu,issg2)
        if (issg1 /= iSym) cycle
        nsgm1 = CI_Lib_Space(istate)%nCSF(issg1)
        it = CI_Lib_Space(istate)%L2Act(itlev)
        iu = CI_Lib_Space(istate)%L2Act(iulev)
        if (it /= ix) cycle
        BUFT(1:nsgm2) = Zero
        ! X_{v,u}^I = <Phi_I|E_{x,u}|Phi_J> Z_{v,x}^J
        if (NXY_work == NLEV) then
          ipxy = ij2idx(ivlev,iulev)
          if ((ipxy >= ipxysta) .and. (ipxy <= ipxyend)) BUFT(1:nsgm2) = BUFT(1:nsgm2)+Xder(1:nsgm2,ipxy-ipxysta+1)
        else
          if ((ivlev >= ixyzsta) .and. (ivlev <= ixyzend)) &
            BUFT(1:nsgm2) = BUFT(1:nsgm2)+Xder(1:nsgm2,ivlev-ixyzsta+1+nxyzdim*(iulev-1))
        end if
        if (NXY_work == NLEV) then
          call CI_Lib_Epq_Psi(istate,IULEV,ITLEV,One,issg2,BUFT(:),Zder(:,ip2))
        else
          call CI_Lib_Epq_Psi(istate,IULEV,ITLEV,One,issg2,BUFT(:), &
                              Zder(:,ivlev-ixyzsta+1+nxyzdim*(ixlev-1)))
        end if
      end do
    end do

  else

    call mma_allocate(BUF1,MXCI,Label='BUF1')
    call mma_allocate(BUF2,MXCI,Label='BUF2')

    !! derivatives of Xvec
    nTask = nlev2
    call Init_Tsk(ID,nTask)
    do while (Rsv_Tsk(ID,ip2))
      ivlev = idx2ij(1,ip2)
      ixlev = idx2ij(2,ip2)
      isvx = Mul(CI_Lib_Space(istate)%ISm(ivlev),CI_Lib_Space(istate)%ISm(ixlev))
      issg2 = Mul(isvx,CI_Lib_Space(istate)%STSym)
      nsgm2 = CI_Lib_Space(istate)%nCSF(issg2)
      iv = CI_Lib_Space(istate)%L2Act(ivlev)
      ix = CI_Lib_Space(istate)%L2Act(ixlev)
      buf1(1:nsgm2) = Zero
      call CI_Lib_Epq_Psi(istate,IVLEV,IXLEV,One,CI_Lib_Space(istate)%STSym,CI,buf1(:))
      iTag_E4 = CI_New_Tag()
      !! electron repulsion terms
      do ip1=ip2,nlev2
        itlev = idx2ij(1,ip1)
        iulev = idx2ij(2,ip1)
        istu = Mul(CI_Lib_Space(istate)%ISm(itlev),CI_Lib_Space(istate)%ISm(iulev))
        issg1 = Mul(istu,issg2)
        if (issg1 /= iSym) cycle
        nsgm1 = CI_Lib_Space(istate)%nCSF(issg1)
        it = CI_Lib_Space(istate)%L2Act(itlev)
        iu = CI_Lib_Space(istate)%L2Act(iulev)
        buf2(1:nsgm1) = Zero
        call CI_Lib_Epq_Psi(istate,ITLEV,IULEV,One,issg2,buf1(:),BUF2(:),iTag_E4)
        do iylev=1,nlev
          iy = CI_Lib_Space(istate)%L2Act(iylev)
          ! Etu Evx * (at|vx) -> Xau
          ipxy = ij2idx(iylev,iulev)
          if (NXY_work == NLEV) then
            Gder(iy,it,iv,ix) = Gder(iy,it,iv,ix)+ddot_(nsgm1,Xder(:,ipxy-ipxysta+1),1,buf2(1:nsgm1),1)
          else if ((iylev >= ixyzsta) .and. (iylev <= ixyzsta)) then
            Gder(iy,it,iv,ix) = Gder(iy,it,iv,ix)+ddot_(nsgm1,Xder(:,iylev-ixyzsta+1+nxyzdim*(iulev-1)),1,buf2(1:nsgm1),1)
          end if
        end do
        if (ip1 /= ip2) then
          ! EvxEtu = EtuEvx + Evu del(tx) - Etx del(vu)
          buft(1:nsgm1) = buf2(1:nsgm1)
          if ((itlev == ixlev) .and. &
              (iSym == Mul(Mul(CI_Lib_Space(istate)%ISm(iulev),CI_Lib_Space(istate)%ISm(ivlev)),CI_Lib_Space(istate)%STSym))) &
            call CI_Lib_Epq_Psi(istate,IVLEV,IULEV,+One,CI_Lib_Space(istate)%STSym,CI,BUFT(1:nsgm1))
          if ((iulev == ivlev) .and. &
              (iSym == Mul(Mul(CI_Lib_Space(istate)%ISm(itlev),CI_Lib_Space(istate)%ISm(ixlev)),CI_Lib_Space(istate)%STSym))) &
            call CI_Lib_Epq_Psi(istate,ITLEV,IXLEV,-One,CI_Lib_Space(istate)%STSym,CI,BUFT(1:nsgm1))
          do iylev=1,nlev
            iy = CI_Lib_Space(istate)%L2Act(iylev)
            ! Evx Etu * (av|tu) -> Xat
            ipxy = ij2idx(iylev,ixlev)
            if (NXY_work == NLEV) then
              Gder(iy,iv,it,iu) = Gder(iy,iv,it,iu)+ddot_(nsgm1,Xder(:,ipxy-ipxysta+1),1,buft(1:nsgm1),1)
            else if ((NXY_work /= NLEV) .and. ((iylev >= ixyzsta) .and. (iylev <= ixyzsta))) then
              Gder(iy,iv,it,iu) = Gder(iy,iv,it,iu)+ddot_(nsgm1,Xder(:,iylev-ixyzsta+1+nxyzdim*(ixlev-1)),1,buft(1:nsgm1),1)
            end if
          end do
        end if
      end do
    end do
    call mma_deallocate(BUF1)
    call mma_deallocate(BUF2)
  end if

  call Free_Tsk(ID)

# ifdef _MOLCAS_MPP_
  if (is_real_par() .and. do_zder) call GADGOP(Zder(:,:),MXCI*NXVEC,'+')
# endif

end subroutine NEVPT2_E4_Xder1

!-----------------------------------------------------------------------

subroutine NEVPT2_E4_Xder2(iSym,NLEV,idx2ij,ij2idx,ipxysta,ipxyend,BUFT,CI,Gact,Xvec,Xder,Xcont,Xcontder,ZVEC,Zder,CLag,Gder, &
                           Xtmp)

  integer(kind=iwp), intent(in) :: iSym, NLEV, idx2ij(2,NLEV**2), ij2idx(NLEV,NLEV), ipxysta, ipxyend
  real(kind=wp), intent(inout) :: BUFT(:), ZVEC(:,:), CLag(:), Gder(:,:,:,:), Xtmp(:,:)
  real(kind=wp), intent(in) :: CI(:), Gact(:,:,:,:), Xvec(:,:), Xder(:,:), Xcont(:,:), Xcontder(:,:), Zder(:,:)
  integer(kind=iwp) :: ID, ip1, ip1end, ip1sta, ip2, ip23, ip2_rev, ip3, ip3_rev, ipxy, issg1, issg2, istu, isvx, it, itlev, iu, &
                       iulev, iv, ivlev, ix, ixlev, izlev, nbufxy, nlev2, nsgm1, nsgm2, nTask, nxy
  real(kind=wp), allocatable :: Gact_sort(:), Gder_sort(:)

  if (NXY_work == NLEV) then
    nxy = ipxyend-ipxysta+1
  else
    nxy = NLEV*nxyzdim
  end if
  NLEV2 = NLEV**2
  call mma_allocate(Gact_sort,NLEV2,LABEL='Gact_sort')
  call mma_allocate(Gder_sort,NLEV2,LABEL='Gder_sort')

  !! complete the CI derivative
  issg2 = 1
  if (do_zder) then

    nTask = NLEV2
    call Init_Tsk(ID,nTask)

    !ibuf = 0
    !Scal = Zero
    ! Z_{t,u}^I = \sum_{v,x} (tu|vx) <Phi_I|E_{v,x}|Psi>
    do while (Rsv_Tsk(ID,ip2))
      ivlev = idx2ij(1,ip2)
      ixlev = idx2ij(2,ip2)
      isvx = Mul(CI_Lib_Space(istate)%ISm(ivlev),CI_Lib_Space(istate)%ISm(ixlev))
      issg2 = Mul(isvx,CI_Lib_Space(istate)%STSym)
      nsgm2 = CI_Lib_Space(istate)%nCSF(issg2)
      iv = CI_Lib_Space(istate)%L2Act(ivlev)
      ix = CI_Lib_Space(istate)%L2Act(ixlev)
      !ibuf = ibuf + 1
      BUFT(1:MXCI) = Zero
      call CI_Lib_Epq_Psi(istate,IVLEV,IXLEV,One,CI_Lib_Space(istate)%STSym,CI,BUFT(:))
      if (NXY_work == NLEV) then
        call dgemv_('T',nsgm2,nxy,One,Zder,MXCI,BUFT,1,Zero,Gder_sort,1)
        BUFT(1:nsgm2) = Zero
        do ip1=1,nlev2
          itlev = idx2ij(1,ip1)
          iulev = idx2ij(2,ip1)
          it = CI_Lib_Space(istate)%L2Act(itlev)
          iu = CI_Lib_Space(istate)%L2Act(iulev)
          !Gact_sort(ip1,ibuf) = Gact(it,iu,iv,ix)
          Gder(it,iu,iv,ix) = Gder(it,iu,iv,ix)+Gder_sort(ip1)
          !call CI_Lib_Epq_Psi(istate,IvLEV,IxLEV,Gact(itlev,iulev,ivlev,ixlev),STSYM,Zder(:,ip1),CLag(:))
          Gact_sort(ip1) = Gact(itlev,iulev,ivlev,ixlev)
          !BUFT(1:nsgm2) = BUFT(1:nsgm2)+Gact(itlev,iulev,ivlev,ixlev)*Zder(1:nsgm2,ip1)
        end do
        call dgemv_('N',nsgm2,nlev2,One,Zder(:,:),MXCI,Gact_sort(:),1,Zero,BUFT,1)
        !call CI_Lib_Epq_Psi(istate,IvLEV,IxLEV,One,STSYM,BUFT(:),CLag(:))
      else
        call dgemv_('T',nsgm2,nxy,One,Zder,MXCI,BUFT,1,Zero,Gder_sort,1)
        do itlev=ixyzsta,ixyzend
          do iulev=1,nlev
            !ip1 = ij2idx(ixy_local,iulev_local)
            !itlev = idx2ij(1,ip1)
            !iulev = idx2ij(2,ip1)
            it = CI_Lib_Space(istate)%L2Act(itlev)
            iu = CI_Lib_Space(istate)%L2Act(iulev)
            !Gact_sort(iulev_local) = Gact(it,iu,iv,ix)
            !Gact_sort(itlev-ixyzsta+1+nxyzdim*(iulev-1),ibuf) = Gact(itlev,iulev,iv,ix)
            Gder(it,iu,iv,ix) = Gder(it,iu,iv,ix)+Gder_sort(itlev-ixyzsta+1+nxyzdim*(iulev-1))
            Gact_sort(itlev-ixyzsta+1+nxyzdim*(iulev-1)) = Gact(itlev,iulev,ivlev,ixlev)
          end do
        end do
        BUFT(1:nsgm2) = Zero
        call dgemv_('N',nsgm2,nxy,One,Zder(:,:),MXCI,Gact_sort(:),1,Zero,BUFT,1)
      end if

      ip2_rev = ij2idx(ixlev,ivlev)
      Zbufloop: do ip1sta=ip2_rev,nlev2,nxy
        nbufxy = 0
        ip1end = min(nlev2,ip1sta-1+nxy)
        !! Xtmp = Xtmp2 outside: Xtmp2(NXVEC,NLEV2)
        if (NXY_work /= NLEV) Xtmp(:,:) = Zero
        do ip1=ip1sta,ip1end
          itlev = idx2ij(1,ip1)
          iulev = idx2ij(2,ip1)
          istu = Mul(CI_Lib_Space(istate)%ISm(itlev),CI_Lib_Space(istate)%ISm(iulev))
          issg1 = Mul(istu,issg2)
          if (issg1 /= iSym) cycle
          nsgm1 = CI_Lib_Space(istate)%nCSF(issg1)
          it = CI_Lib_Space(istate)%L2Act(itlev)
          iu = CI_Lib_Space(istate)%L2Act(iulev)
          !if (NXY_work == NLEV) then
          nbufxy = nbufxy+1
          ip23 = iTri(ip1,ip2_rev)
          Xtmp(1:nxy,nbufxy) = Xcontder(1:nxy,ip23)
          !end if
        end do

        ZVEC(1:nsgm1,1:nbufxy) = Zero
        call dgemm_('N','N',nsgm1,nbufxy,nxy,One,Xvec(:,:),MXCI,Xtmp(:,:),NXVEC,One,ZVEC(:,:),MXCI)

        nbufxy = 0
        do ip1=ip1sta,ip1end
          itlev = idx2ij(1,ip1)
          iulev = idx2ij(2,ip1)
          istu = Mul(CI_Lib_Space(istate)%ISm(itlev),CI_Lib_Space(istate)%ISm(iulev))
          issg1 = Mul(istu,issg2)
          if (issg1 /= iSym) cycle
          nsgm1 = CI_Lib_Space(istate)%nCSF(issg1)
          it = CI_Lib_Space(istate)%L2Act(itlev)
          iu = CI_Lib_Space(istate)%L2Act(iulev)
          !if (NXY_work == NLEV) then
          nbufxy = nbufxy+1
          call CI_Lib_Epq_Psi(istate,IULEV,ITLEV,One,issg1,ZVEC(:,nbufxy),BUFT(:))
          !else if ((itlev >= ixyzsta) .and. (iulev <= ixyzend)) then
          !  nbufxy = nbufxy+1
          !  !nbufxy = itlev-ixyzsta+1+nxyzdim*(iulev-1)
          !  call CI_Lib_Epq_Psi(istate,IULEV,ITLEV,One,issg1,ZVEC(:,nbufxy),BUFT(:))
          !end if
        end do
      end do Zbufloop

      call dgemv_('N',nsgm1,nxy,One,Xvec(:,:),mxci,Xcont(:,ip2),1,One,BUFT(:),1)

      call CI_Lib_Epq_Psi(istate,IVLEV,IXLEV,One,issg2,BUFT(:),CLag)
    end do

  else

    nTask = nlev2
    call Init_Tsk(ID,nTask)
    do while (Rsv_Tsk(ID,ip3))
      ivlev = idx2ij(1,ip3)
      ixlev = idx2ij(2,ip3)
      isvx = Mul(CI_Lib_Space(istate)%ISm(ivlev),CI_Lib_Space(istate)%ISm(ixlev))
      issg1 = Mul(isvx,issg2)
      if (issg1 /= iSym) cycle
      nsgm1 = CI_Lib_Space(istate)%nCSF(issg1)
      iv = CI_Lib_Space(istate)%L2Act(ivlev)
      ix = CI_Lib_Space(istate)%L2Act(ixlev)
      BUFT(1:mxci) = Zero
      do ip2=1,nlev2
        itlev = idx2ij(1,ip2)
        iulev = idx2ij(2,ip2)
        istu = Mul(CI_Lib_Space(istate)%ISm(itlev),CI_Lib_Space(istate)%ISm(iulev))
        issg1 = Mul(istu,issg2)
        if (issg1 /= iSym) cycle
        nsgm1 = CI_Lib_Space(istate)%nCSF(issg1)
        it = CI_Lib_Space(istate)%L2Act(itlev)
        iu = CI_Lib_Space(istate)%L2Act(iulev)
        do izlev=1,NLEV
          !! X(z,u) = (zt|vx)*<I|EtuEvx|Psi>
          ipxy = ij2idx(izlev,iulev)
          if ((ipxy >= ipxysta) .and. (ipxy <= ipxyend)) &
            call CI_Lib_Epq_Psi(istate,IULEV,ITLEV,Gact(izlev,itlev,ivlev,ixlev),issg2,Xder(:,ipxy-ipxysta+1),BUFT(:))
        end do
      end do

      ip3_rev = ij2idx(ixlev,ivlev)
      do ip2=ip3_rev,nlev2
        itlev = idx2ij(1,ip2)
        iulev = idx2ij(2,ip2)
        istu = Mul(CI_Lib_Space(istate)%ISm(itlev),CI_Lib_Space(istate)%ISm(iulev))
        issg1 = Mul(istu,issg2)
        if (issg1 /= iSym) cycle
        nsgm1 = CI_Lib_Space(istate)%nCSF(issg1)
        it = CI_Lib_Space(istate)%L2Act(itlev)
        iu = CI_Lib_Space(istate)%L2Act(iulev)
        ip23 = iTri(ip2,ip3_rev)
        do ipxy=1,nxy
          call CI_Lib_Epq_Psi(istate,IULEV,ITLEV,Xcontder(ipxy,ip23),issg1,Xvec(:,ipxy),BUFT(:))
        end do
      end do

      call dgemv_('N',nsgm1,nxy,One,Xvec(:,:),mxci,Xcont(:,ip3),1,One,BUFT(:),1)

      call CI_Lib_Epq_Psi(istate,IVLEV,IXLEV,One,issg2,BUFT(:),CLag)
    end do
  end if

  call Free_Tsk(ID)

  call mma_deallocate(Gact_sort)
  call mma_deallocate(Gder_sort)

end subroutine NEVPT2_E4_Xder2

!-----------------------------------------------------------------------

subroutine NEVPT2_E4_Ydelta(nAshT,NG3,G1,G2,G3,idxG3,Gact)

  integer(kind=iwp), intent(in) :: nAshT, NG3
  real(kind=wp), intent(in) :: G1(nAshT,nAshT), G2(nAshT,nAshT,nAshT,nAshT), G3(NG3), Gact(nAshT,nAshT,nAshT,nAshT)
  integer(kind=byte), intent(in) :: idxG3(6,NG3)
  integer(kind=iwp) :: ic, id, iG3, IT, ITU, iu, IV, IVX, iw, IX, IY, IYZ, IZ
  real(kind=wp) :: G3VAL, val
  real(kind=wp), allocatable :: E2(:,:,:,:)

  ! Delta terms of the identity that replaces the Y vectors:
  !   <Psi|O Y_yz> = <Psi|O^+ X_yz> + Delta(O;y,z)
  !   Delta = sum_wd (yw|wd) <Psi|O^+ E_dz|Psi> - sum_wc (yw|cz) <Psi|O^+ E_wc|Psi>
  !         + sum_wcd (yw|cd) <Psi|[E_dc E_wz, O^+]|Psi>
  ! YD2: O = E_tu, from Gamma2 (dense on every rank)
  ! YD3: O = E_tu E_vx, from Gamma3 (distributed, reduced at the end)
  ! XcontG3: the X contraction <Psi|E_tu X_yz> of contract1, from the same walk over Gamma3, so contract1 needs no CI work

  ! Note that this algorithm requires N^8 operations. It is more efficient than the original (Kollmar's) algorithm even for
  ! CAS(14e,14o), but we may need the original Y-based algorithm for RAS calculations.

  call mma_allocate(YD2,nAshT,nAshT,nAshT,nAshT,Label='YD2')
  call mma_allocate(YD3,nAshT,nAshT,nAshT,nAshT,nAshT,nAshT,Label='YD3')
  call mma_allocate(XcontG3,nAshT,nAshT,nAshT,nAshT,Label='XcontG3')
  YD3(:,:,:,:,:,:) = Zero
  XcontG3(:,:,:,:) = Zero

  !---- YD2(y,z,t,u), with E2(i,j,k,l) = <Psi|E_ij E_kl|Psi>
  call mma_allocate(E2,nAshT,nAshT,nAshT,nAshT,Label='E2')
  do ix=1,nAshT
    do iv=1,nAshT
      do iu=1,nAshT
        do it=1,nAshT
          E2(it,iu,iv,ix) = ex2(it,iu,iv,ix,G1,G2)
        end do
      end do
    end do
  end do
  do iu=1,nAshT
    do it=1,nAshT
      do iz=1,nAshT
        do iy=1,nAshT
          val = Zero
          ! Eq. (7): O^\dagger = Eut
          ! sum_wd (yw|wd) E2(u,t,d,z)
          do id=1,nAshT
            do iw=1,nAshT
              val = val+Gact(iy,iw,iw,id)*E2(iu,it,id,iz)
            end do
          end do
          do ic=1,nAshT
            do iw=1,nAshT
              val = val-Gact(iy,iw,ic,iz)*E2(iu,it,iw,ic)
            end do
          end do
          ! Eq. (10)
          ! [E_dc E_wz, E_ut] = d_uz E_dc E_wt - d_wt E_dc E_uz + d_uc E_dt E_wz - d_dt E_uc E_wz
          if (iz == iu) then
            do id=1,nAshT
              do ic=1,nAshT
                do iw=1,nAshT
                  val = val+Gact(iy,iw,ic,id)*E2(id,ic,iw,it)
                end do
              end do
            end do
          end if
          do id=1,nAshT
            do ic=1,nAshT
              val = val-Gact(iy,it,ic,id)*E2(id,ic,iu,iz)
            end do
          end do
          do id=1,nAshT
            do iw=1,nAshT
              val = val+Gact(iy,iw,iu,id)*E2(id,it,iw,iz)
            end do
          end do
          do ic=1,nAshT
            do iw=1,nAshT
              val = val-Gact(iy,iw,ic,it)*E2(iu,ic,iw,iz)
            end do
          end do
          YD2(iy,iz,it,iu) = val
        end do
      end do
    end do
  end do
  call mma_deallocate(E2)

  !---- YD3(y,z,t,u,v,x): walk the local Gamma3 the way MKBNEVAC_E3x does,
  !     so that every ordered (ij,kl,mn) is seen exactly once over all ranks
  do IG3=1,NG3
    iT = idxG3(1,iG3)
    iU = idxG3(2,iG3)
    iV = idxG3(3,iG3)
    iX = idxG3(4,iG3)
    iY = idxG3(5,iG3)
    iZ = idxG3(6,iG3)
    iTU = iT+nAshT*(iU-1)
    iVX = iV+nAshT*(iX-1)
    iYZ = iY+nAshT*(iZ-1)

    G3VAL = ex3(IT,IU,IV,IX,IY,IZ,G1,G2,G3(iG3))
    call Add_YD3(iT,iU,iV,iX,iY,iZ)

    if ((iTU /= iVX) .or. (iVX /= iYZ)) then
      if ((iTU /= iVX) .and. (iTU /= iYZ) .and. (iVX /= iYZ)) then
        G3VAL = ex3(IV,IX,IT,IU,IY,IZ,G1,G2,G3(iG3))
        call Add_YD3(iV,iX,iT,iU,iY,iZ)
        G3VAL = ex3(IY,IZ,IV,IX,IT,IU,G1,G2,G3(iG3))
        call Add_YD3(iY,iZ,iV,iX,iT,iU)
        G3VAL = ex3(IT,IU,IY,IZ,IV,IX,G1,G2,G3(iG3))
        call Add_YD3(iT,iU,iY,iZ,iV,iX)
      end if
      G3VAL = ex3(IY,IZ,IT,IU,IV,IX,G1,G2,G3(iG3))
      call Add_YD3(iY,iZ,iT,iU,iV,iX)
      G3VAL = ex3(IV,IX,IY,IZ,IT,IU,G1,G2,G3(iG3))
      call Add_YD3(iV,iX,iY,iZ,iT,iU)
    end if

    if ((iT == iU) .and. (iV == iX) .and. (iY == iZ)) cycle
    if ((iT == iU) .and. (iV == iZ) .and. (iX == iY)) cycle
    if ((iX == iV) .and. (iT == iZ) .and. (iU == iY)) cycle
    if ((iZ == iY) .and. (iV == iU) .and. (iX == iT)) cycle

    G3VAL = ex3(IU,IT,IX,IV,IZ,IY,G1,G2,G3(iG3))
    call Add_YD3(iU,iT,iX,iV,iZ,iY)

    if ((iTU == iVX) .and. (iVX == iYZ)) cycle
    if ((iTU /= iVX) .and. (iTU /= iYZ) .and. (iVX /= iYZ)) then
      G3VAL = ex3(IX,IV,IU,IT,IZ,IY,G1,G2,G3(iG3))
      call Add_YD3(iX,iV,iU,iT,iZ,iY)
      G3VAL = ex3(IZ,IY,IX,IV,IU,IT,G1,G2,G3(iG3))
      call Add_YD3(iZ,iY,iX,iV,iU,iT)
      G3VAL = ex3(IU,IT,IZ,IY,IX,IV,G1,G2,G3(iG3))
      call Add_YD3(iU,iT,iZ,iY,iX,iV)
    end if
    G3VAL = ex3(IZ,IY,IU,IT,IX,IV,G1,G2,G3(iG3))
    call Add_YD3(iZ,iY,iU,iT,iX,iV)
    G3VAL = ex3(IX,IV,IZ,IY,IU,IT,G1,G2,G3(iG3))
    call Add_YD3(iX,iV,iZ,iY,iU,iT)
  end do

# ifdef _MOLCAS_MPP_
  if (is_real_par()) then
    call GADGOP(YD3,nAshT**6,'+')
    call GADGOP(XcontG3,nAshT**4,'+')
  end if
# endif

  contains

  subroutine Add_YD3(it_,iu_,iv_,ix_,iy_,iz_)

    integer(kind=iwp), intent(in) :: it_, iu_, iv_, ix_, iy_, iz_
    integer(kind=iwp) :: ir, iw

    ! See Eqs. (7) and (12): YD3(y,z,t,u,v,x) with \hat{O} = E_tu E_vx is evaluated
    ! G3VAL = <Psi|E_tu E_vx E_yz|Psi>

    ! <Psi|E_tu X_yz> = sum_wcd (yw|cd) G(tu,wz,cd)
    XcontG3(:,ix_,it_,iu_) = XcontG3(:,ix_,it_,iu_)+Gact(:,iv_,iy_,iz_)*G3VAL

    ! Eq. (7): O^\dagger = Exv Eut
    ! sum_wd (yw|wd) G(xv,ut,dz)
    do iw=1,nAshT
      YD3(:,iz_,ix_,iv_,iu_,it_) = YD3(:,iz_,ix_,iv_,iu_,it_)+Gact(:,iw,iw,iy_)*G3VAL
    end do
    ! - sum_wc (yw|cz) G(xv,ut,wc)
    do ir=1,nAshT
      YD3(:,ir,ix_,iv_,iu_,it_) = YD3(:,ir,ix_,iv_,iu_,it_)-Gact(:,iy_,iz_,ir)*G3VAL
    end do

    ! Eq. (12)
    ! d_zx sum_wcd (yw|cd) G(dc,wv,ut)
    do ir=1,nAshT
      YD3(:,ir,iz_,iy_,ix_,ir) = YD3(:,ir,iz_,iy_,ix_,ir)+Gact(:,iv_,iu_,it_)*G3VAL
    end do
    ! - sum_cd (yv|cd) G(dc,xz,ut)
    do ir=1,nAshT
      YD3(:,ix_,iz_,iy_,ir,iv_) = YD3(:,ix_,iz_,iy_,ir,iv_)-Gact(:,ir,iu_,it_)*G3VAL
    end do
    ! d_zu sum_wcd (yw|cd) G(dc,xv,wt)
    do ir=1,nAshT
      YD3(:,ir,iz_,ir,ix_,iv_) = YD3(:,ir,iz_,ir,ix_,iv_)+Gact(:,iy_,iu_,it_)*G3VAL
    end do
    ! - sum_cd (yt|cd) G(dc,xv,uz)
    do ir=1,nAshT
      YD3(:,iz_,ir,iy_,ix_,iv_) = YD3(:,iz_,ir,iy_,ix_,iv_)-Gact(:,ir,iu_,it_)*G3VAL
    end do
    ! sum_wd (yw|xd) G(dv,ut,wz)
    do ir=1,nAshT
      YD3(:,iz_,ix_,iv_,iu_,ir) = YD3(:,iz_,ix_,iv_,iu_,ir)+Gact(:,iy_,ir,it_)*G3VAL
    end do
    ! - sum_wc (yw|cv) G(xc,ut,wz)
    do ir=1,nAshT
      YD3(:,iz_,ix_,iv_,ir,it_) = YD3(:,iz_,ix_,iv_,ir,it_)-Gact(:,iy_,iu_,ir)*G3VAL
    end do
    ! sum_wd (yw|ud) G(xv,dt,wz)
    do ir=1,nAshT
      YD3(:,iz_,ix_,ir,iu_,it_) = YD3(:,iz_,ix_,ir,iu_,it_)+Gact(:,iy_,ir,iv_)*G3VAL
    end do
    ! - sum_wc (yw|ct) G(xv,uc,wz)
    do ir=1,nAshT
      YD3(:,iz_,ir,iv_,iu_,it_) = YD3(:,iz_,ir,iv_,iu_,it_)-Gact(:,iy_,ix_,ir)*G3VAL
    end do

  end subroutine Add_YD3

end subroutine NEVPT2_E4_Ydelta

!-----------------------------------------------------------------------

subroutine NEVPT2_E4_Ydelta_Free()

  call mma_deallocate(XcontG3,safe='*')
  call mma_deallocate(YD2,safe='*')
  call mma_deallocate(YD3,safe='*')

end subroutine NEVPT2_E4_Ydelta_Free

end module NEVPT2_E4
