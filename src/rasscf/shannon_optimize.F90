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

module Shannon_Optimize_Mod

implicit none
private

public :: Shannon_Core, Shannon_Optimize

contains

!> Post-convergence rotation of the active orbitals to the most compact CSF
!> representation (keyword SHANnon): minimize I_tot(CSF) = sum_p s_CSF(p) by
!> Jacobi sweeps over the rotations that leave the energy invariant (same
!> symmetry, same RAS/GAS space), with the orbital order of the graph fixed.
!>
!> One pair: phi'_s = cos(t) phi_s + sin(t) phi_r, phi'_r = cos(t) phi_r -
!> sin(t) phi_s, i.e. phi' = phi exp(K), K(r,s) = -K(s,r) = t. The CI vector
!> in the rotated orbitals is Psi(t) = exp(-t A) Psi, A = E_rs - E_sr. The
!> spectrum of A is {0, +-i, +-2i}, so
!>   Psi(t) = sum_{k=0}^{4} c_k(t) A^k Psi,
!>   c0 = 1, c2 = (cos 2t - 16 cos t + 15)/12, c4 = cos t - 1 + c2,
!>   c3 = (sin(2t)/2 - sin t)/3, c1 = -sin t + c3,
!> exactly, for every t (t = pi/2 is the permutation of the two orbitals).
!> With sigma_k = A^k Psi (eight E_pq actions) and the 15 label-resolved
!> products M_kl(x,p) = sum_CSF P_x(p) sigma_k sigma_l, w_x(p)(t) and
!> I_tot(t) follow for every t at O(n) cost: exact line search over [0,pi).
!>
!> After the sweeps the accumulated rotation is applied to the original CI
!> vector with TRACI (TRACI_LT + CI_Lib_Transform, as in TRACI_MASTER); products
!> with small LU pivots (PAMTMT does not pivot) are split. The TRACI vector
!> is compared with the closed-form one, the wave function is analysed in the
!> new orbitals, and the orbitals are written to $Project.ShaOrb.
!>
!> Shannon_Core does the work; iMode = 0 (post convergence, Shannon_Optimize):
!> start from the given orbitals (or, after a tracked CASSCF, from the tracked
!> orbitals of the last macro-iteration), analyse and write ShaOrb; iMode = 2
!> (tracking step of a CASSCF macro-iteration): a single sweep, each pair
!> rotation restricted to |t| <= TCap (no swaps), quiet; iMode = 4: tracking
!> step near convergence, the full line search over [0,pi) (exchanges allowed)
!> and sweeps to convergence, quiet; iMode = 3: as 0,
!> but quiet and nothing written (to compare the starts); iMode = 1 (start
!> of the CASSCF, Shannon_Start): Pipek-Mezey localization of the active
!> orbitals within each energy-invariant block first (exact pair maximization
!> of sum_A Q_A^2, Mulliken charges on the symmetry-unique centres), then the
!> Shannon sweeps; nothing is written. Both return the rotated CI vector (file
!> order), the new CMO and the active rotation U (phi' = phi U).
subroutine Shannon_Optimize(iState,ISYCI,CI,nConf,CMO)

  use CI_Lib_Info, only: CI_Lib_Space
  use Shannon_Monitor, only: CISha, CMOTrk, HaveTrk, Shannon_Print, SpD, SpG, StepStat, TrackOnly, TrN, USha
  use Orbital_Spaces, only: NTOT2
  use stdalloc, only: mma_allocate, mma_deallocate
  use Definitions, only: wp, iwp, u6

  integer(kind=iwp), intent(in) :: iState, ISYCI, nConf
  real(kind=wp), intent(in) :: CI(nConf), CMO(NTOT2)
  real(kind=wp) :: INat, ITrk
  real(kind=wp), allocatable :: CINew(:), CMONew(:), UNew(:)

  call Shannon_Print()
  call mma_allocate(CINew,nConf,Label='CINew')
  call mma_allocate(CMONew,NTOT2,Label='CMONew')
  call mma_allocate(UNew,max(1,CI_Lib_Space(iState)%nLev**2),Label='UNew')
  ! after a tracked CASSCF: the optimization from the tracked orbitals and from
  ! the natural orbitals can end in different minima; keep the lower one
  if (HaveTrk .and. (.not. TrackOnly)) then
    call Shannon_Core(iState,ISYCI,CI,nConf,CMO,3,CINew,CMONew,UNew)
    ITrk = StepStat(2)
    HaveTrk = .false.
    call Shannon_Core(iState,ISYCI,CI,nConf,CMO,3,CINew,CMONew,UNew)
    INat = StepStat(2)
    HaveTrk = (ITrk <= INat)
    write(u6,*)
    write(u6,'(6X,A,F15.8,A,F15.8,A)') &
      'SHANnon: ShaOrb optimum from the tracked orbitals',ITrk,', from the natural orbitals',INat, &
                                       merge(' -> tracked',' -> natural',HaveTrk)
  end if
  call Shannon_Core(iState,ISYCI,CI,nConf,CMO,0,CINew,CMONew,UNew)
  if (allocated(CMOTrk)) call mma_deallocate(CMOTrk)
  call mma_deallocate(SpG,safe='*')
  call mma_deallocate(SpD,safe='*')
  ! CITRuncation: keep the optimum for the truncated CI test in the Shannon orbitals
  if (allocated(TrN)) then
    call mma_deallocate(CISha,safe='*')
    call mma_deallocate(USha,safe='*')
    call mma_allocate(CISha,nConf,Label='CISha')
    call mma_allocate(USha,size(UNew),Label='USha')
    CISha(:) = CINew(:)
    USha(:) = UNew(:)
  end if
  HaveTrk = .false.
  call mma_deallocate(UNew)
  call mma_deallocate(CMONew)
  call mma_deallocate(CINew)

end subroutine Shannon_Optimize

subroutine Shannon_Core(iState,ISYCI,CI,nConf,CMO,iMode,CINew,CMONew,UNew)

  use CI_Lib_Info, only: CI_Lib_Space
  use CI_Lib_States, only: CI_Epq_Psi, CI_Walk_Next
  use CI_Lib_Checks, only: CI_Basis_To_File, CI_File_To_Basis
  use CI_Lib, only: CI_Lib_Transform
  use Orbital_Spaces, only: NASH, NBAS, NDEL, NFRO, NISH, NSYM, NTOT, NTOT2
  use CI_Input, only: iDoGas, NGSSH, NRS1, NRS2, NRS3
  use write_orbital_files, only: get_typeidx
  use Orbital_Entropy_Mod, only: Orbital_Entropy
  use TRACI_LT_Mod, only: TRACI_LT
  use Shannon_Monitor, only: CMOTrk, HaveTrk, MaskThr, Shan_Pairs, Shan_xlnx, ShanMode, SpD, SpG, StepStat, TrackOnly
  use Index_Functions, only: iTri, nTri_Elem
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: Zero, One, Two, Three, Five, Eight, Twelve, Half, Quart, Pi, deg2rad
  use Definitions, only: wp, iwp, u6

  integer(kind=iwp), intent(in) :: iState, ISYCI, nConf, iMode
  real(kind=wp), intent(in) :: CI(nConf), CMO(NTOT2)
  ! UNew: the rotation of the active orbitals, nLev x nLev (at least one element)
  real(kind=wp), intent(out) :: CINew(nConf), CMONew(NTOT2), UNew(max(1,CI_Lib_Space(iState)%nLev**2))
  ! nMask, nVis: CSFs left out of the products (mask) and CSFs visited; jr, js, nAtU, AtOf, BOff, Ca, Qd, Qrs, SCa: Pipek-Mezey
  ! start (PM_Start, Charges, PairF)
  integer(kind=iwp) :: hi, i, iA, iC, iOffA, iOffC, iP, iSweep, iSym, it(4), iw, j, jA, jr, js, k, KK(15), kl, l, Lev, LL(15), lo, &
                       lr, ls, LuSha, nAtU, nCol0, nLev, nMask, nPair, nRot, nRotSw, nSwMx, nTouch, nTraci, nVis, nW, &
                       typeidx(7,8), xs
  real(kind=wp) :: a, c(0:4), Dev, f1, f2, FF(15), h, I0, IBest, Iprev, IStart(3), Ival(3), Ival0(3), p(15), SpPred, t, t1, t2, &
                   tBest, Tim(2,4), tMax, tMaxAll, Tq0(2), Tq1(2), v(0:4), x1, x2, xn, xo
  logical(kind=iwp) :: Local, Loud, SpRot, Tracked
  integer(kind=iwp), allocatable :: AtOf(:), BOff(:), ICS(:), OrbA(:), Part(:), PR(:), PS(:), RotR(:), RotS(:), Steps(:,:), SymA(:)
  real(kind=wp), allocatable :: Ca(:,:), CI0(:), CItr(:), CIw(:), CMOn(:), Dl(:,:), Ene(:), Gl(:,:,:,:), M(:,:,:), Occ(:), &
                                Qd(:,:), Qrs(:), RotT(:), SCa(:,:), Sg(:,:), Uact(:,:), Wcur(:,:), Wfin(:,:)
  integer(kind=iwp), parameter :: MxPM = 100, MxSweep = 50, nGold = 60, nGrid = 72, nGridT = 24, nPL = 31
  ! GoldR: golden-section ratio; Percent: for percentages; TCap: largest pair angle of a tracking step (grid of nGridT points
  ! on [-TCap,TCap]); ThrLoose: loose stop of the final optimization (TRACk); ThrTrc: largest difference of the TRACI vector
  ! from the closed-form one without a warning; ThrSpG, ThrPMG: smallest gain of a spatial-entropy and a Pipek-Mezey pair
  ! rotation; Sixteen, Fifteen: coefficients of the closed-form pair rotation (Coef)
  real(kind=wp), parameter :: Fifteen = 15.0_wp, GoldR = Half*(sqrt(Five)-One), Ln2 = log(Two), Percent = 100.0_wp, &
                              Sixteen = 16.0_wp, TCap = Pi/Twelve, Thr = 1.0e-14_wp, ThrConv = 1.0e-8_wp, ThrDec = 1.0e-10_wp, &
                              ThrLoose = 2.0e-3_wp, ThrPiv = Quart, ThrPMG = 1.0e-12_wp, ThrSpG = 1.0e-13_wp, ThrTrc = 1.0e-6_wp
  character(len=*), parameter :: Title = 'Orbitals minimizing the total quantum information of the CSF expansion (SHANnon)'
  integer(kind=iwp), external :: IsFreeUnit

  nLev = CI_Lib_Space(iState)%nLev
  ! defaults: nothing rotated
  CINew(:) = CI(:)
  CMONew(1:NTOT2) = CMO(1:NTOT2)
  UNew(1:max(1,nLev**2)) = Zero
  do iA=1,nLev
    UNew(iA+(iA-1)*nLev) = One
  end do
  StepStat(:) = Zero
  if ((nLev < 2) .or. (nConf < 1)) return
  Loud = (iMode == 0) .or. (iMode == 1)
  nSwMx = merge(1,MxSweep,iMode == 2)
  ! TRACk default: the final step is the rotation to the minimum of the spatial orbital entropy from the RDMs of the
  ! last macro-iteration (Spatial_Jacobi, from the tracked orbitals), one TRACI transformation, no CSF sweeps
  SpRot = (iMode == 0) .and. (ShanMode == 3) .and. HaveTrk .and. allocated(SpD)
  if (SpRot) then
    nSwMx = 0
    write(u6,'(6X,A)') 'SHANnon (TRACk): rotation to the minimum of the spatial entropy (RDMs), no CSF sweeps'
  end if
  ! local line search (|t| <= TCap, no exchanges): tracking step, and every search with TRACk
  Local = (iMode == 2) .or. TrackOnly
  Tracked = .false.
  nW = (nLev+nPL-1)/nPL

  !-----------------------------------------------------------------------
  ! Energy-invariant rotations: same symmetry and the same RAS/GAS space
  !-----------------------------------------------------------------------
  call mma_allocate(Part,nLev,Label='Part')
  call mma_allocate(SymA,nLev,Label='SymA')
  call mma_allocate(OrbA,nLev,Label='OrbA')
  call Shan_Pairs(iState,nLev,SymA,OrbA,Part,nPair)
  call mma_deallocate(OrbA)
  if (Loud) then
    write(u6,*)
    write(u6,'(6X,A)') repeat('=',100)
    if (iMode == 1) then
      write(u6,'(6X,A)') 'SHANnon: orbitals for the CASSCF (energy settled, |dE| < 1e-3): Pipek-Mezey localized active'
      write(u6,'(6X,A)') '         orbitals, then rotated to the most compact CSF expansion (minimum of I_tot(CSF))'
    else
      write(u6,'(6X,A)') 'SHANnon: rotation of the active orbitals to the most compact CSF expansion (minimum of I_tot(CSF))'
    end if
    write(u6,'(6X,A)') repeat('=',100)
  end if
  if (nPair == 0) then
    if (Loud) write(u6,'(6X,A)') 'No energy-invariant rotations of the active orbitals; nothing to optimize.'
    call mma_deallocate(SymA)
    call mma_deallocate(Part)
    return
  end if
  call mma_allocate(PR,nPair,Label='PR')
  call mma_allocate(PS,nPair,Label='PS')
  iP = 0
  do iA=2,nLev
    do jA=1,iA-1
      if ((SymA(iA) /= SymA(jA)) .or. (Part(iA) /= Part(jA))) cycle
      iP = iP+1
      PR(iP) = iA
      PS(iP) = jA
    end do
  end do

  ! products sigma_k sigma_l, k <= l
  kl = 0
  do k=0,4
    do l=k,4
      kl = kl+1
      KK(kl) = k
      LL(kl) = l
      FF(kl) = merge(One,Two,k == l)
    end do
  end do

  !-----------------------------------------------------------------------
  ! step vectors (packed, 2 bits per level) and the working vectors
  !-----------------------------------------------------------------------
  call mma_allocate(ICS,nLev,Label='ICS')
  call mma_allocate(Steps,nW,nConf,Label='Steps')
  Steps(:,:) = 0
  it(:) = 1
  do iC=1,nConf
    call CI_Walk_Next(iState,ISYCI,it,ICS)
    do Lev=1,nLev
      iw = (Lev-1)/nPL+1
      Steps(iw,iC) = ior(Steps(iw,iC),ishft(iand(ICS(Lev),3_iwp),2*mod(Lev-1,nPL)))
    end do
  end do
  call mma_allocate(CIw,nConf,Label='CIw')
  call mma_allocate(CI0,nConf,Label='CI0')
  call mma_allocate(Sg,nConf,4,Label='Sg')
  call mma_allocate(M,[1,15],[0,3],[1,nLev],Label='M')
  call mma_allocate(Wfin,[0,3],[1,nLev],Label='Wfin')
  call mma_allocate(Wcur,[0,3],[1,nLev],Label='Wcur')
  call mma_allocate(Uact,nLev,nLev,Label='Uact')
  call mma_allocate(RotR,(MxSweep+MxPM)*nPair,Label='RotR')
  call mma_allocate(RotS,(MxSweep+MxPM)*nPair,Label='RotS')
  call mma_allocate(RotT,(MxSweep+MxPM)*nPair,Label='RotT')
  CIw(:) = CI(:)/sqrt(sum(CI(:)**2))
  CI0(:) = CIw(:)
  Uact(:,:) = Zero
  do iA=1,nLev
    Uact(iA,iA) = One
  end do

  Tim(:,:) = Zero
  tMaxAll = Zero
  nRot = 0
  call Objectives(CIw,IStart)
  if (iMode == 1) call PM_Start()
  if (((iMode == 0) .or. (iMode == 3)) .and. HaveTrk) call Track_Start()
  call Objectives(CIw,Ival0)
  if (SpRot) call Spatial_Jacobi()
  Iprev = Ival0(1)
  if (Tracked .and. Loud) then
    write(u6,'(6X,A,F15.8)') 'I_tot(CSF) in the natural orbitals:                                   ',IStart(1)
    write(u6,'(6X,A,F15.8)') 'I_tot(CSF) in the tracked orbitals of the last macro-iteration (start):',Ival0(1)
  end if
  if (Loud .and. (nSwMx > 0)) then
    write(u6,'(6X,A,I0,A)') 'Jacobi sweeps over ',nPair,' rotations; exact line search over [0,pi) for each (orbital order fixed)'
    write(u6,*)
    write(u6,'(6X,A)') 'Sweep     I_tot(CSF)        change   rotations  max |angle|/deg   I_tot(det,Ms=0)  I_tot(spat)'
    write(u6,'(6X,I5,F15.8,14X,10X,17X,2F17.8)') 0,Ival0(1),Ival0(2),Ival0(3)
  end if
  nMask = 0
  nVis = 0
  nTouch = 0
  Ival(:) = Ival0(:)
  do iSweep=1,nSwMx
    nRotSw = 0
    ! label weights of the current vector (Objectives of the last call: CIw at the start of the sweep)
    Wcur(:,:) = Wfin(:,:)
    tMax = Zero
    do iP=1,nPair
      lr = CI_Lib_Space(iState)%Level(PR(iP))
      ls = CI_Lib_Space(iState)%Level(PS(iP))
      call CWTime(Tq0(1),Tq0(2))
      call Apply_A(CIw,Sg(:,1))
      do k=2,4
        call Apply_A(Sg(:,k-1),Sg(:,k))
      end do
      call CWTime(Tq1(1),Tq1(2))
      Tim(:,1) = Tim(:,1)+Tq1(:)-Tq0(:)
      ! E_rs changes the step vector only on the levels lo..hi: the weights of the other levels do not
      ! depend on the angle and are left out. A CSF not connected by A (A^k c = 0, k = 1..4) keeps its
      ! coefficient; its weight is in Wcur (the k = l = 0 products of all CSFs), so only the connected
      ! CSFs are visited for the other products.
      lo = min(lr,ls)
      hi = max(lr,ls)
      M(:,:,lo:hi) = Zero
      M(1,:,lo:hi) = Wcur(:,lo:hi)
      do iC=1,nConf
        nVis = nVis+1
        v(1:4) = Sg(iC,1:4)
        if (all(v(1:4) == Zero)) cycle
        nTouch = nTouch+1
        v(0) = CIw(iC)
        if (all(abs(v) <= MaskThr)) then
          nMask = nMask+1
          cycle
        end if
        p(2:15) = v(KK(2:15))*v(LL(2:15))
        do Lev=lo,hi
          xs = Step_Of(iC,Lev)
          M(2:15,xs,Lev) = M(2:15,xs,Lev)+p(2:15)
        end do
      end do
      call CWTime(Tq0(1),Tq0(2))
      Tim(:,2) = Tim(:,2)+Tq0(:)-Tq1(:)
      ! exact line search: grid over [0,pi) (tracking: over [-TCap,TCap]),
      ! then golden section
      I0 = ICurve(Zero)
      tBest = Zero
      IBest = I0
      if (Local) then
        h = TCap/real(nGridT,kind=wp)
        do j=-nGridT,nGridT
          t = real(j,kind=wp)*h
          a = ICurve(t)
          if (a < IBest) then
            IBest = a
            tBest = t
          end if
        end do
      else
        h = Pi/real(nGrid,kind=wp)
        do j=1,nGrid-1
          t = real(j,kind=wp)*h
          a = ICurve(t)
          if (a < IBest) then
            IBest = a
            tBest = t
          end if
        end do
      end if
      t1 = tBest-h
      t2 = tBest+h
      if (Local) then
        t1 = max(t1,-TCap)
        t2 = min(t2,TCap)
      end if
      x1 = t2-GoldR*(t2-t1)
      x2 = t1+GoldR*(t2-t1)
      f1 = ICurve(x1)
      f2 = ICurve(x2)
      do j=1,nGold
        if (f1 < f2) then
          t2 = x2
          x2 = x1
          f2 = f1
          x1 = t2-GoldR*(t2-t1)
          f1 = ICurve(x1)
        else
          t1 = x1
          x1 = x2
          f1 = f2
          x2 = t1+GoldR*(t2-t1)
          f2 = ICurve(x2)
        end if
      end do
      t = Half*(t1+t2)
      a = ICurve(t)
      if (a < IBest) then
        IBest = a
        tBest = t
      end if
      call CWTime(Tq1(1),Tq1(2))
      Tim(:,3) = Tim(:,3)+Tq1(:)-Tq0(:)
      if (I0-IBest <= ThrDec) cycle
      ! accept: the equivalent angle in (-pi/2,pi/2]
      if (tBest > Half*Pi) tBest = tBest-Pi
      call Coef(tBest,c)
      ! only the connected CSFs change; their weights in Wcur follow (levels lo..hi; the sums over the
      ! other levels are invariant). The norm is kept by the exact rotation; renormalized after the sweep.
      do iC=1,nConf
        if (all(Sg(iC,1:4) == Zero)) cycle
        xo = CIw(iC)
        xn = c(0)*xo+c(1)*Sg(iC,1)+c(2)*Sg(iC,2)+c(3)*Sg(iC,3)+c(4)*Sg(iC,4)
        CIw(iC) = xn
        do Lev=lo,hi
          xs = Step_Of(iC,Lev)
          Wcur(xs,Lev) = Wcur(xs,Lev)+xn**2-xo**2
        end do
      end do
      call Rotate_Columns(Uact,PR(iP),PS(iP),tBest)
      nRot = nRot+1
      RotR(nRot) = PR(iP)
      RotS(nRot) = PS(iP)
      RotT(nRot) = tBest
      nRotSw = nRotSw+1
      tMax = max(tMax,abs(tBest))
    end do
    tMaxAll = max(tMaxAll,tMax)
    CIw(:) = CIw(:)/sqrt(sum(CIw(:)**2))
    call Objectives(CIw,Ival)
    if (Loud) write(u6,'(6X,I5,F15.8,ES14.3,I10,F17.3,2F17.8)') iSweep,Ival(1),Ival(1)-Iprev,nRotSw,tMax/deg2rad,Ival(2), &
                                                                Ival(3)
    if ((Iprev-Ival(1) < ThrConv) .or. (nRotSw == 0)) exit
    ! TRACk (TRPOlish): the final optimization stops once a sweep lowers I_tot by less than
    ! ThrLoose relative (the compactness, N99, no longer changes visibly)
    if ((ShanMode /= 0) .and. (iMode == 0) .and. (Iprev-Ival(1) < ThrLoose*Ival(1))) then
      if (Loud) write(u6,'(6X,A,ES9.2,A)') 'loose stop: change below ',ThrLoose,' relative'
      exit
    end if
    Iprev = Ival(1)
  end do
  if (Loud .and. (.not. SpRot)) then
    write(u6,*)
    write(u6,'(6X,A,F15.8,A,F15.8,A,I0,A)') 'I_tot(CSF):',Ival0(1),'  ->',Ival(1),'   (',nRot,' rotations accepted)'
  end if
  StepStat(:) = [Ival0(1),Ival(1),real(nRot,kind=wp),tMaxAll/deg2rad]

  !-----------------------------------------------------------------------
  ! The accumulated rotation applied to the original CI vector with TRACI
  !-----------------------------------------------------------------------
  call mma_allocate(CItr,nConf,Label='CItr')
  CItr(:) = CI0(:)
  call CWTime(Tq0(1),Tq0(2))
  nTraci = 0
  ! TRACI as the independent check of the closed form, except where only small rotations are
  ! made (tracking): there the closed-form vector is used directly
  if ((nRot > 0) .and. ((.not. Local) .or. SpRot)) then
    call Apply_Rotations()
  else
    CItr(:) = CIw(:)
  end if
  call CWTime(Tq1(1),Tq1(2))
  Tim(:,4) = Tq1(:)-Tq0(:)
  CItr(:) = CItr(:)/sqrt(sum(CItr(:)**2))
  ! TRACk default: the spatial rotations were found on the RDMs; TRACI is the only transformation of the vector
  if (SpRot) CIw(:) = CItr(:)
  Dev = min(maxval(abs(CItr(:)-CIw(:))),maxval(abs(CItr(:)+CIw(:))))
  if (Loud) then
    write(u6,'(6X,A,ES10.2)') 'TRACI versus closed-form rotated CI vector, max |difference|:',Dev
    write(u6,'(6X,A)') 'Timings (CPU/wall, s):'
    write(u6,'(6X,A,2F10.2)') '  sigma vectors A^k Psi (E_pq)   ',Tim(:,1)
    write(u6,'(6X,A,2F10.2)') '  label-resolved products        ',Tim(:,2)
    write(u6,'(6X,A,2F10.2)') '  line searches                  ',Tim(:,3)
    write(u6,'(6X,A,F7.2,A)') '  CSFs connected by the pair rotations: ',Percent*real(nTouch,kind=wp)/real(max(nVis,1),kind=wp), &
                              ' % of the CSF visits'
    if (MaskThr > Zero) write(u6,'(6X,A,ES9.2,A,F7.2,A)') '  mask |c|,|A^k c| <=',MaskThr,': ', &
      Percent*real(nMask,kind=wp)/real(max(nVis,1),kind=wp),' % of the CSF visits skipped'
    write(u6,'(6X,A,2F10.2,A,I0,A)') '  TRACI                          ',Tim(:,4),'   (',nTraci,' calls)'
  end if
  if (Dev > ThrTrc) then
    write(u6,'(6X,A,ES10.2)') 'WARNING: SHANnon, TRACI and the closed form disagree; the closed-form vector is used. Dev =',Dev
    CItr(:) = CIw(:)
  end if

  if (SpRot) then
    call Objectives(CItr,Ival)
    write(u6,'(6X,A,I0,A,F8.3,A,F14.8,A,F14.8,A,F12.6,A,F9.2,A)') 'SHANnon spatial: ',nRot,' rotations, max ',tMaxAll/deg2rad, &
      ' deg; I_tot(spat) predicted',SpPred,', from the CI vector',Ival(3),'; I_tot(CSF)',Ival(1),'; TRACI',Tim(2,4),' s'
  end if

  !-----------------------------------------------------------------------
  ! Analysis in the new orbitals and the orbital file ShaOrb
  !-----------------------------------------------------------------------
  if (iMode == 0) then
    write(u6,*)
    write(u6,'(6X,A)') 'SHANnon: analysis of the wave function in the optimized orbitals ($Project.ShaOrb)'
    call Orbital_Entropy(iState,ISYCI,CItr,nConf,1)
  end if

  call Objectives(CItr,Ival)
  call mma_allocate(CMOn,NTOT2,Label='CMOn')
  call mma_allocate(Occ,NTOT,Label='Occ')
  call mma_allocate(Ene,NTOT,Label='Ene')
  CMOn(1:NTOT2) = CMO(1:NTOT2)
  Occ(:) = Zero
  Ene(:) = Zero
  iOffC = 0
  iOffA = 0
  k = 0
  do iSym=1,NSYM
    nCol0 = NFRO(iSym)+NISH(iSym)
    Occ(k+1:k+nCol0) = Two
    do j=1,NASH(iSym)
      jA = iOffA+j
      CMOn(iOffC+(nCol0+j-1)*NBAS(iSym)+1:iOffC+(nCol0+j)*NBAS(iSym)) = Zero
      do i=1,NASH(iSym)
        iA = iOffA+i
        CMOn(iOffC+(nCol0+j-1)*NBAS(iSym)+1:iOffC+(nCol0+j)*NBAS(iSym)) = &
          CMOn(iOffC+(nCol0+j-1)*NBAS(iSym)+1:iOffC+(nCol0+j)*NBAS(iSym))+ &
          Uact(iA,jA)*CMO(iOffC+(nCol0+i-1)*NBAS(iSym)+1:iOffC+(nCol0+i)*NBAS(iSym))
      end do
      Lev = CI_Lib_Space(iState)%Level(jA)
      Occ(k+nCol0+j) = Wfin(1,Lev)+Wfin(2,Lev)+Two*Wfin(3,Lev)
    end do
    iOffC = iOffC+NBAS(iSym)**2
    iOffA = iOffA+NASH(iSym)
    k = k+NBAS(iSym)
  end do
  if (iDoGas) then
    typeidx(:,:) = get_typeidx(NFRO,NISH,NGSSH,NBAS,NDEL)
  else
    typeidx(:,:) = get_typeidx(NFRO,NISH,NRS1,NRS2,NRS3,NBAS,NDEL)
  end if
  if (iMode == 0) then
    LuSha = IsFreeUnit(50)
    call WrVec('SHAORB',LuSha,'COIE',NSYM,NBAS,NBAS,CMOn,Occ,Ene,typeidx,Title)
    write(u6,'(6X,A)') 'Optimized orbitals written to $Project.ShaOrb (active occupations: diagonal of the density matrix).'
    write(u6,'(6X,A)') repeat('=',100)
    call Add_Info('SHANNON_OPT',[Ival(1),Ival(2),Ival(3)],3,5)
  else if (iMode == 1) then
    write(u6,*)
    write(u6,'(6X,A,F15.8,A)') 'The CASSCF continues in these orbitals; the CI vector (I_tot(CSF) =',Ival(1), &
                               ') is the start vector of the next CI.'
    write(u6,'(6X,A)') repeat('=',100)
    call Add_Info('SHANNON_START',[Ival(1),Ival(2),Ival(3)],3,5)
  end if
  CINew(:) = CItr(:)
  CMONew(1:NTOT2) = CMOn(1:NTOT2)
  UNew(1:nLev**2) = reshape(Uact,[nLev**2])

  call mma_deallocate(Ene)
  call mma_deallocate(Occ)
  call mma_deallocate(CMOn)
  call mma_deallocate(CItr)
  call mma_deallocate(RotT)
  call mma_deallocate(RotS)
  call mma_deallocate(RotR)
  call mma_deallocate(Uact)
  call mma_deallocate(Wfin)
  call mma_deallocate(Wcur)
  call mma_deallocate(M)
  call mma_deallocate(Sg)
  call mma_deallocate(CI0)
  call mma_deallocate(CIw)
  call mma_deallocate(Steps)
  call mma_deallocate(ICS)
  call mma_deallocate(PS)
  call mma_deallocate(PR)
  call mma_deallocate(SymA)
  call mma_deallocate(Part)

  contains

  pure function Step_Of(iCSF,L)
    integer(kind=iwp) :: Step_Of
    integer(kind=iwp), intent(in) :: iCSF, L
    Step_Of = iand(ishft(Steps((L-1)/nPL+1,iCSF),-2*mod(L-1,nPL)),3_iwp)
  end function Step_Of

  !> TRACk default (final step): Jacobi sweeps minimizing the spatial orbital entropy
  !> sum_p -sum_n w_n ln w_n (w2 = Gamma_pppp/2, w1 = D_pp - 2 w2, w0 = 1 - w1 - w2) on the 1- and 2-RDM SpD,
  !> SpG alone (no CI vector), |t| <= 45 deg (the spatial entropy is invariant to exchanges, the orbital
  !> order is kept); the rotations are recorded (RotR/RotS/RotT, Uact) for the TRACI transformation.
  subroutine Spatial_Jacobi()
    integer(kind=iwp) :: jj, jP, jSw, nAcc, r, s
    real(kind=wp) :: aa, bb, f0, fb, g1, g2, hh, S0, S1, tb, tc, tt, y1, y2
    integer(kind=iwp), parameter :: MxSw = 100, nG = 24, nGs = 40
    call mma_allocate(Dl,nLev,nLev,Label='Dl')
    call mma_allocate(Gl,nLev,nLev,nLev,nLev,Label='Gl')
    Dl(:,:) = SpD(:,:)
    Gl(:,:,:,:) = SpG(:,:,:,:)
    tc = Half*Half*Pi
    S0 = SpTot()
    write(u6,'(6X,A,F14.8,A,F14.8)') 'SHANnon spatial: I_tot(spat) before the rotation, from the RDMs',S0, &
                                     ', from the CI vector',Ival0(3)
    do jSw=1,MxSw
      nAcc = 0
      do jP=1,nPair
        r = PR(jP)
        s = PS(jP)
        f0 = PairS(r,s,Zero)
        fb = f0
        tb = Zero
        hh = tc/real(nG,kind=wp)
        do jj=-nG,nG
          tt = real(jj,kind=wp)*hh
          aa = PairS(r,s,tt)
          if (aa < fb) then
            fb = aa
            tb = tt
          end if
        end do
        aa = max(tb-hh,-tc)
        bb = min(tb+hh,tc)
        y1 = bb-GoldR*(bb-aa)
        y2 = aa+GoldR*(bb-aa)
        g1 = PairS(r,s,y1)
        g2 = PairS(r,s,y2)
        do jj=1,nGs
          if (g1 < g2) then
            bb = y2
            y2 = y1
            g2 = g1
            y1 = bb-GoldR*(bb-aa)
            g1 = PairS(r,s,y1)
          else
            aa = y1
            y1 = y2
            g1 = g2
            y2 = aa+GoldR*(bb-aa)
            g2 = PairS(r,s,y2)
          end if
        end do
        tt = Half*(aa+bb)
        if (PairS(r,s,tt) < fb) then
          fb = PairS(r,s,tt)
          tb = tt
        end if
        if (f0-fb <= ThrSpG) cycle
        call Rot_RDM(r,s,tb)
        call Rotate_Columns(Uact,r,s,tb)
        nRot = nRot+1
        RotR(nRot) = r
        RotS(nRot) = s
        RotT(nRot) = tb
        nAcc = nAcc+1
        tMaxAll = max(tMaxAll,abs(tb))
        if (nRot >= size(RotR)) exit
      end do
      S1 = SpTot()
      if ((S0-S1 < ThrDec) .or. (nAcc == 0) .or. (nRot >= size(RotR))) exit
      S0 = S1
    end do
    SpPred = SpTot()
    call mma_deallocate(Gl)
    call mma_deallocate(Dl)
  end subroutine Spatial_Jacobi

  function SpTot()
    real(kind=wp) :: SpTot
    integer(kind=iwp) :: q
    SpTot = Zero
    do q=1,nLev
      SpTot = SpTot+SpOrb(Dl(q,q),Gl(q,q,q,q))
    end do
  end function SpTot
  function SpOrb(dd,gg)
    real(kind=wp) :: SpOrb
    real(kind=wp), intent(in) :: dd, gg
    real(kind=wp) :: w0, w1, w2
    w2 = Half*gg
    w1 = dd-Two*w2
    w0 = One-w1-w2
    SpOrb = -(Shan_xlnx(w0)+Shan_xlnx(w1)+Shan_xlnx(w2))
  end function SpOrb
  !> spatial entropy of orbitals r, s after the rotation (r,s) by tt (convention of Rotate_Columns:
  !> phi'_s = c phi_s + s phi_r, phi'_r = c phi_r - s phi_s)
  function PairS(ir,is,tt)
    real(kind=wp) :: PairS
    integer(kind=iwp), intent(in) :: ir, is
    real(kind=wp), intent(in) :: tt
    integer(kind=iwp) :: a1, b1, c1, d1, ix(2), k1
    real(kind=wp) :: dd, gg, R2(2,2)
    ix(:) = [ir,is]
    R2(1,1) = cos(tt)
    R2(2,1) = -sin(tt)
    R2(1,2) = sin(tt)
    R2(2,2) = cos(tt)
    PairS = Zero
    do k1=1,2
      dd = Zero
      gg = Zero
      do a1=1,2
        do b1=1,2
          dd = dd+R2(a1,k1)*R2(b1,k1)*Dl(ix(a1),ix(b1))
          do c1=1,2
            do d1=1,2
              gg = gg+R2(a1,k1)*R2(b1,k1)*R2(c1,k1)*R2(d1,k1)*Gl(ix(a1),ix(b1),ix(c1),ix(d1))
            end do
          end do
        end do
      end do
      PairS = PairS+SpOrb(dd,gg)
    end do
  end function PairS
  !> Dl, Gl in the rotated orbitals (the same rotation as PairS, on each index)
  subroutine Rot_RDM(ir,is,tt)
    integer(kind=iwp), intent(in) :: ir, is
    real(kind=wp), intent(in) :: tt
    real(kind=wp) :: cs, sn, vr(nLev), vs(nLev)
    real(kind=wp), allocatable :: Tr(:,:,:), Ts(:,:,:)
    cs = cos(tt)
    sn = sin(tt)
    ! new r = c r - s s, new s = s r + c s (columns of R2)
    vr(:) = Dl(:,ir)
    vs(:) = Dl(:,is)
    Dl(:,ir) = cs*vr(:)-sn*vs(:)
    Dl(:,is) = sn*vr(:)+cs*vs(:)
    vr(:) = Dl(ir,:)
    vs(:) = Dl(is,:)
    Dl(ir,:) = cs*vr(:)-sn*vs(:)
    Dl(is,:) = sn*vr(:)+cs*vs(:)
    call mma_allocate(Tr,nLev,nLev,nLev,Label='Tr')
    call mma_allocate(Ts,nLev,nLev,nLev,Label='Ts')
    Tr(:,:,:) = Gl(ir,:,:,:)
    Ts(:,:,:) = Gl(is,:,:,:)
    Gl(ir,:,:,:) = cs*Tr(:,:,:)-sn*Ts(:,:,:)
    Gl(is,:,:,:) = sn*Tr(:,:,:)+cs*Ts(:,:,:)
    Tr(:,:,:) = Gl(:,ir,:,:)
    Ts(:,:,:) = Gl(:,is,:,:)
    Gl(:,ir,:,:) = cs*Tr(:,:,:)-sn*Ts(:,:,:)
    Gl(:,is,:,:) = sn*Tr(:,:,:)+cs*Ts(:,:,:)
    Tr(:,:,:) = Gl(:,:,ir,:)
    Ts(:,:,:) = Gl(:,:,is,:)
    Gl(:,:,ir,:) = cs*Tr(:,:,:)-sn*Ts(:,:,:)
    Gl(:,:,is,:) = sn*Tr(:,:,:)+cs*Ts(:,:,:)
    Tr(:,:,:) = Gl(:,:,:,ir)
    Ts(:,:,:) = Gl(:,:,:,is)
    Gl(:,:,:,ir) = cs*Tr(:,:,:)-sn*Ts(:,:,:)
    Gl(:,:,:,is) = sn*Tr(:,:,:)+cs*Ts(:,:,:)
    call mma_deallocate(Ts)
    call mma_deallocate(Tr)
  end subroutine Rot_RDM

  !> Y = (E_rs - E_sr) X for the current pair (levels lr, ls).
  subroutine Apply_A(X,Y)
    real(kind=wp), intent(in) :: X(nConf)
    real(kind=wp), intent(out) :: Y(nConf)
    Y(:) = Zero
    call CI_Epq_Psi(iState,lr,ls,One,ISYCI,X,Y)
    call CI_Epq_Psi(iState,ls,lr,-One,ISYCI,X,Y)
  end subroutine Apply_A

  !> exp(-t A) = sum_k c_k(t) A^k on the spectrum {0, +-i, +-2i} of A.
  subroutine Coef(tt,cc)
    real(kind=wp), intent(in) :: tt
    real(kind=wp), intent(out) :: cc(0:4)
    cc(0) = One
    cc(2) = (cos(Two*tt)-Sixteen*cos(tt)+Fifteen)/Twelve
    cc(4) = cos(tt)-One+cc(2)
    cc(3) = (Half*sin(Two*tt)-sin(tt))/Three
    cc(1) = -sin(tt)+cc(3)
  end subroutine Coef

  !> I_tot(CSF) of the current pair's rotated vector at angle tt.
  function ICurve(tt)
    real(kind=wp) :: ICurve
    real(kind=wp), intent(in) :: tt
    integer(kind=iwp) :: L, x
    real(kind=wp) :: cc(0:4), q(15), w
    call Coef(tt,cc)
    q(:) = FF(:)*cc(KK(:))*cc(LL(:))
    ICurve = Zero
    do L=lo,hi
      do x=0,3
        w = sum(q(:)*M(:,x,L))
        ICurve = ICurve-Shan_xlnx(w)
      end do
    end do
  end function ICurve

  !> Pipek-Mezey localization of the active orbitals within the energy-
  !> invariant blocks (the pairs PR/PS): maximize sum_p sum_A Q_A(p)^2 with
  !> Mulliken charges on the symmetry-unique centres. For one pair the
  !> functional is P(t) = p0 + p1 cos 4t + p2 sin 4t, fixed by t = 0, pi/8,
  !> pi/4 and maximized exactly. Each accepted rotation is recorded with the
  !> Shannon rotations and applied to CIw in closed form.
  subroutine PM_Start()
    use OneDat, only: sNoOri
    use Molcas, only: LenIn
    integer(kind=iwp) :: iA, iAt, iB, iComp, iOffA, iOffB, iOffC, iOffS, iOpt, iP, irc, iSwp, iSy, iSyLbl, jj, kB, mB, mm, nAcc, &
                         nBT, nCol0, nn
    real(kind=wp) :: cs, Func, gain, gainSw, P0, P4, P8, q0, q1, q2, sn, t, t4
    character(len=8) :: Label
    integer(kind=iwp), allocatable :: SOff(:)
    real(kind=wp), allocatable :: Sao(:), tmp(:)
    character(len=LenIn+8), allocatable :: BNam(:)
    character(len=LenIn), allocatable :: ALab(:)

    nBT = sum(NBAS(1:NSYM))
    mB = maxval(NBAS(1:NSYM))
    ! symmetry-unique centre of each basis function
    call mma_allocate(BNam,nBT,Label='BNam')
    call mma_allocate(ALab,nBT,Label='ALab')
    call mma_allocate(AtOf,nBT,Label='AtOf')
    call Get_cArray('Unique Basis Names',BNam,(LenIn+8)*nBT)
    nAtU = 0
    do iB=1,nBT
      AtOf(iB) = 0
      do iAt=1,nAtU
        if (BNam(iB)(1:LenIn) == ALab(iAt)) then
          AtOf(iB) = iAt
          exit
        end if
      end do
      if (AtOf(iB) == 0) then
        nAtU = nAtU+1
        ALab(nAtU) = BNam(iB)(1:LenIn)
        AtOf(iB) = nAtU
      end if
    end do
    ! AO (SO) overlap, triangular symmetry blocks
    call mma_allocate(BOff,NSYM,Label='BOff')
    call mma_allocate(SOff,NSYM,Label='SOff')
    iOffB = 0
    iOffS = 0
    do iSy=1,NSYM
      BOff(iSy) = iOffB
      SOff(iSy) = iOffS
      iOffB = iOffB+NBAS(iSy)
      iOffS = iOffS+nTri_Elem(NBAS(iSy))
    end do
    call mma_allocate(Sao,iOffS+4,Label='Sao')
    irc = -1
    iOpt = ibset(0,sNoOri)
    iComp = 1
    iSyLbl = 1
    Label = 'Mltpl  0'
    call RdOne(irc,iOpt,Label,iComp,Sao,iSyLbl)
    if (irc /= 0) then
      write(u6,'(6X,A)') 'SHANnon: overlap matrix not available; no Pipek-Mezey localization.'
      call mma_deallocate(Sao)
      call mma_deallocate(SOff)
      call mma_deallocate(BOff)
      call mma_deallocate(AtOf)
      call mma_deallocate(ALab)
      call mma_deallocate(BNam)
      return
    end if
    ! current active orbitals and S times them
    call mma_allocate(Ca,mB,nLev,Label='Ca')
    call mma_allocate(SCa,mB,nLev,Label='SCa')
    call mma_allocate(tmp,mB,Label='tmp')
    Ca(:,:) = Zero
    SCa(:,:) = Zero
    iOffC = 0
    iOffA = 0
    do iSy=1,NSYM
      nCol0 = NFRO(iSy)+NISH(iSy)
      do jj=1,NASH(iSy)
        iA = iOffA+jj
        Ca(1:NBAS(iSy),iA) = CMO(iOffC+(nCol0+jj-1)*NBAS(iSy)+1:iOffC+(nCol0+jj)*NBAS(iSy))
        do mm=1,NBAS(iSy)
          do nn=1,NBAS(iSy)
            kB = SOff(iSy)+iTri(mm,nn)
            SCa(mm,iA) = SCa(mm,iA)+Sao(kB)*Ca(nn,iA)
          end do
        end do
      end do
      iOffC = iOffC+NBAS(iSy)**2
      iOffA = iOffA+NASH(iSy)
    end do
    call mma_allocate(Qd,nAtU,nLev,Label='Qd')
    call mma_allocate(Qrs,nAtU,Label='Qrs')
    do iA=1,nLev
      call Charges(iA,iA,Qd(:,iA))
    end do
    Func = sum(Qd(:,:)**2)
    write(u6,'(6X,A,I0,A,F14.8)') 'Pipek-Mezey localization (',nAtU,' unique centres): start sum Q^2 =',Func
    nAcc = 0
    do iSwp=1,MxPM
      gainSw = Zero
      do iP=1,nPair
        jr = PR(iP)
        js = PS(iP)
        call Charges(jr,js,Qrs)
        P0 = PairF(Zero)
        P8 = PairF(Pi/Eight)
        P4 = PairF(Quart*Pi)
        q0 = Half*(P0+P4)
        q1 = Half*(P0-P4)
        q2 = P8-q0
        gain = sqrt(q1**2+q2**2)-q1
        if (gain <= ThrPMG) cycle
        t4 = atan2(q2,q1)
        t = Quart*t4
        ! rotate the AO columns, the charges and U
        cs = cos(t)
        sn = sin(t)
        tmp(:) = Ca(:,js)
        Ca(:,js) = cs*tmp(:)+sn*Ca(:,jr)
        Ca(:,jr) = cs*Ca(:,jr)-sn*tmp(:)
        tmp(:) = SCa(:,js)
        SCa(:,js) = cs*tmp(:)+sn*SCa(:,jr)
        SCa(:,jr) = cs*SCa(:,jr)-sn*tmp(:)
        call Charges(jr,jr,Qd(:,jr))
        call Charges(js,js,Qd(:,js))
        call Rotate_Pair_CI(jr,js,t)
        nAcc = nAcc+1
        gainSw = gainSw+gain
      end do
      if (gainSw < ThrDec) exit
    end do
    Func = sum(Qd(:,:)**2)
    write(u6,'(6X,A,F14.8,A,I0,A,I0,A)') 'Pipek-Mezey localization: final sum Q^2 =',Func,' (',nAcc,' rotations, ', &
                                         min(iSwp,MxPM),' sweeps)'
    call mma_deallocate(Qrs)
    call mma_deallocate(Qd)
    call mma_deallocate(tmp)
    call mma_deallocate(SCa)
    call mma_deallocate(Ca)
    call mma_deallocate(Sao)
    call mma_deallocate(SOff)
    call mma_deallocate(BOff)
    call mma_deallocate(AtOf)
    call mma_deallocate(ALab)
    call mma_deallocate(BNam)

  end subroutine PM_Start

  !> iMode 0 after a tracked CASSCF: start from the tracked orbitals of the
  !> last macro-iteration (CMOTrk) instead of the natural orbitals. With
  !> U0 = C^T S C_trk (active, symmetry blocks), U0^T is reduced to a diagonal
  !> by pair rotations within the energy-invariant blocks, U0^T Q_1...Q_m = D,
  !> so U0 = Q_1...Q_m D; the Q_k are applied to CIw in closed form and
  !> recorded with the Shannon rotations (a sign left in D is an orbital sign).
  subroutine Track_Start()
    use OneDat, only: sNoOri
    integer(kind=iwp) :: iComp, ii, iOfA, iOfC, iOfS, iOpt, irc, iSy, iSyLbl, jj, kB, mm, nC0, nn, q, r
    real(kind=wp) :: Dmin, tt
    character(len=8) :: Label
    real(kind=wp), allocatable :: Sao(:), SC(:), X(:,:)
    if (.not. allocated(CMOTrk)) return
    if (size(CMOTrk) < NTOT2) return
    call mma_allocate(Sao,sum(nTri_Elem(NBAS(1:NSYM)))+4,Label='Sao')
    irc = -1
    iOpt = ibset(0,sNoOri)
    iComp = 1
    iSyLbl = 1
    Label = 'Mltpl  0'
    call RdOne(irc,iOpt,Label,iComp,Sao,iSyLbl)
    if (irc /= 0) then
      call mma_deallocate(Sao)
      return
    end if
    call mma_allocate(X,nLev,nLev,Label='X')
    call mma_allocate(SC,maxval(NBAS(1:NSYM)),Label='SC')
    X(:,:) = Zero
    iOfS = 0
    iOfC = 0
    iOfA = 0
    do iSy=1,NSYM
      nC0 = NFRO(iSy)+NISH(iSy)
      do jj=1,NASH(iSy)
        SC(:) = Zero
        do mm=1,NBAS(iSy)
          do nn=1,NBAS(iSy)
            kB = iOfS+iTri(mm,nn)
            SC(mm) = SC(mm)+Sao(kB)*CMOTrk(iOfC+(nC0+jj-1)*NBAS(iSy)+nn)
          end do
        end do
        ! X = U0^T
        do ii=1,NASH(iSy)
          X(iOfA+jj,iOfA+ii) = sum(CMO(iOfC+(nC0+ii-1)*NBAS(iSy)+1:iOfC+(nC0+ii)*NBAS(iSy))*SC(1:NBAS(iSy)))
        end do
      end do
      iOfS = iOfS+nTri_Elem(NBAS(iSy))
      iOfC = iOfC+NBAS(iSy)**2
      iOfA = iOfA+NASH(iSy)
    end do
    do q=1,nLev
      do r=q+1,nLev
        if ((SymA(r) /= SymA(q)) .or. (Part(r) /= Part(q))) cycle
        if (abs(X(q,r)) < Thr) cycle
        ! new column r: c X_r - s X_q, zero in row q
        tt = atan2(X(q,r),X(q,q))
        call Rotate_Columns(X,r,q,tt)
        call Rotate_Pair_CI(r,q,tt)
      end do
    end do
    Dmin = huge(One)
    do q=1,nLev
      Dmin = min(Dmin,abs(X(q,q)))
    end do
    if (Loud) write(u6,'(6X,A,I0,A,F12.8)') 'Start from the tracked orbitals of the last macro-iteration: ',nRot, &
                                            ' pair rotations, min |diag| of the overlap factor',Dmin
    Tracked = .true.
    call mma_deallocate(SC)
    call mma_deallocate(X)
    call mma_deallocate(Sao)
  end subroutine Track_Start

  !> Q(A) = 1/2 sum_{mu in A} (C_mu,x (SC)_mu,y + C_mu,y (SC)_mu,x)
  subroutine Charges(ix,iy,Q)
    integer(kind=iwp), intent(in) :: ix, iy
    real(kind=wp), intent(out) :: Q(nAtU)
    integer(kind=iwp) :: jSy, mu
    jSy = SymA(ix)
    Q(:) = Zero
    do mu=1,NBAS(jSy)
      Q(AtOf(BOff(jSy)+mu)) = Q(AtOf(BOff(jSy)+mu))+Half*(Ca(mu,ix)*SCa(mu,iy)+Ca(mu,iy)*SCa(mu,ix))
    end do
  end subroutine Charges

  !> sum_A Q_A(phi'_r)^2 + Q_A(phi'_s)^2 for the pair (jr,js) at angle tt
  function PairF(tt)
    real(kind=wp) :: PairF
    real(kind=wp), intent(in) :: tt
    real(kind=wp) :: cc, ss
    cc = cos(tt)
    ss = sin(tt)
    PairF = sum((cc**2*Qd(:,js)+Two*cc*ss*Qrs(:)+ss**2*Qd(:,jr))**2+(cc**2*Qd(:,jr)-Two*cc*ss*Qrs(:)+ss**2*Qd(:,js))**2)
  end function PairF

  !> I_tot for CSFs, Ms = 0 determinants and spatial occupations; the
  !> weights are kept in Wfin.
  subroutine Objectives(X,Iv)
    real(kind=wp), intent(in) :: X(nConf)
    real(kind=wp), intent(out) :: Iv(3)
    integer(kind=iwp) :: jC, L
    real(kind=wp) :: w1
    Wfin(:,:) = Zero
    do jC=1,nConf
      do L=1,nLev
        Wfin(Step_Of(jC,L),L) = Wfin(Step_Of(jC,L),L)+X(jC)**2
      end do
    end do
    Iv(:) = Zero
    do L=1,nLev
      w1 = Wfin(1,L)+Wfin(2,L)
      Iv(1) = Iv(1)-(Shan_xlnx(Wfin(0,L))+Shan_xlnx(Wfin(1,L))+Shan_xlnx(Wfin(2,L))+Shan_xlnx(Wfin(3,L)))
      Iv(3) = Iv(3)-(Shan_xlnx(Wfin(0,L))+Shan_xlnx(w1)+Shan_xlnx(Wfin(3,L)))
      Iv(2) = Iv(2)-(Shan_xlnx(Wfin(0,L))+Shan_xlnx(w1)+Shan_xlnx(Wfin(3,L)))+w1*Ln2
    end do
  end subroutine Objectives

  !> U <- U R(t) for the pair (r,s): phi'_s = c phi_s + s phi_r, phi'_r = c phi_r - s phi_s.
  !> Rotation of the active orbitals ir, is by tt: Uact, the CI vector CIw in
  !> closed form (A^k CIw, k = 1..4), and the list of rotations (RotR/RotS/RotT).
  subroutine Rotate_Pair_CI(ir,is,tt)
    integer(kind=iwp), intent(in) :: ir, is
    real(kind=wp), intent(in) :: tt
    integer(kind=iwp) :: kk
    real(kind=wp) :: cc(0:4)
    call Rotate_Columns(Uact,ir,is,tt)
    lr = CI_Lib_Space(iState)%Level(ir)
    ls = CI_Lib_Space(iState)%Level(is)
    call Apply_A(CIw,Sg(:,1))
    do kk=2,4
      call Apply_A(Sg(:,kk-1),Sg(:,kk))
    end do
    call Coef(tt,cc)
    CIw(:) = cc(0)*CIw(:)+cc(1)*Sg(:,1)+cc(2)*Sg(:,2)+cc(3)*Sg(:,3)+cc(4)*Sg(:,4)
    CIw(:) = CIw(:)/sqrt(sum(CIw(:)**2))
    nRot = nRot+1
    RotR(nRot) = ir
    RotS(nRot) = is
    RotT(nRot) = tt
  end subroutine Rotate_Pair_CI

  subroutine Rotate_Columns(U,ir,is,tt)
    real(kind=wp), intent(inout) :: U(nLev,nLev)
    integer(kind=iwp), intent(in) :: ir, is
    real(kind=wp), intent(in) :: tt
    real(kind=wp) :: colr(nLev), cols(nLev), cs, sn
    cs = cos(tt)
    sn = sin(tt)
    cols(:) = U(:,is)
    colr(:) = U(:,ir)
    U(:,is) = cs*cols(:)+sn*colr(:)
    U(:,ir) = cs*colr(:)-sn*cols(:)
  end subroutine Rotate_Columns

  !> Apply the accepted rotations to CItr with TRACI, as few calls as
  !> possible: the product is extended greedily while the smallest pivot of
  !> its LU decomposition (no pivoting in PAMTMT) stays above ThrPiv; a
  !> rotation that cannot start a product by itself (near permutation) is
  !> split into two half-angle rotations.
  subroutine Apply_Rotations()
    integer(kind=iwp) :: m, nIn
    real(kind=wp), allocatable :: Us(:,:), Ut(:,:)
    call mma_allocate(Us,nLev,nLev,Label='Us')
    call mma_allocate(Ut,nLev,nLev,Label='Ut')
    call Unit_Matrix(Us)
    nIn = 0
    do m=1,nRot
      Ut(:,:) = Us(:,:)
      call Rotate_Columns(Ut,RotR(m),RotS(m),RotT(m))
      if (Min_Pivot(Ut) >= ThrPiv) then
        Us(:,:) = Ut(:,:)
        nIn = nIn+1
        cycle
      end if
      if (nIn > 0) then
        call Apply_TRACI(Us)
        call Unit_Matrix(Us)
        nIn = 0
      end if
      call Rotate_Columns(Us,RotR(m),RotS(m),RotT(m))
      if (Min_Pivot(Us) >= ThrPiv) then
        nIn = 1
      else
        call Unit_Matrix(Us)
        call Rotate_Columns(Us,RotR(m),RotS(m),Half*RotT(m))
        call Apply_TRACI(Us)
        nIn = 1
      end if
    end do
    if (nIn > 0) call Apply_TRACI(Us)
    call mma_deallocate(Ut)
    call mma_deallocate(Us)
  end subroutine Apply_Rotations

  subroutine Unit_Matrix(U)
    real(kind=wp), intent(out) :: U(nLev,nLev)
    integer(kind=iwp) :: m
    U(:,:) = Zero
    do m=1,nLev
      U(m,m) = One
    end do
  end subroutine Unit_Matrix

  !> Smallest |pivot| of the LU decomposition without pivoting of the
  !> symmetry blocks of U (as packed by TRACI_MASTER).
  function Min_Pivot(U)
    real(kind=wp) :: Min_Pivot
    real(kind=wp), intent(in) :: U(nLev,nLev)
    integer(kind=iwp) :: iS, n, n0, q, r, s
    real(kind=wp), allocatable :: X(:,:)
    Min_Pivot = huge(One)
    n0 = 0
    do iS=1,NSYM
      n = NASH(iS)
      if (n > 0) then
        call mma_allocate(X,n,n,Label='X')
        ! the matrix factorized by PAMTMT (see Apply_TRACI): the block of U
        X(:,:) = U(n0+1:n0+n,n0+1:n0+n)
        do q=1,n
          Min_Pivot = min(Min_Pivot,abs(X(q,q)))
          if (abs(X(q,q)) < Thr) exit
          do r=q+1,n
            X(r,q) = X(r,q)/X(q,q)
            do s=q+1,n
              X(r,s) = X(r,s)-X(r,q)*X(q,s)
            end do
          end do
        end do
        call mma_deallocate(X)
      end if
      n0 = n0+n
    end do
  end function Min_Pivot

  !> CItr <- CI vector in the orbitals phi U, with the TRACI machinery,
  !> packed and factorized exactly as in TRACI_MASTER. TRACI_MASTER takes
  !> TransMat(I,J) = SMAT(J,I), so SMAT = U^T gives TransMat = U, the matrix
  !> that PAMTMT factorizes (verified: TRACI reproduces the closed-form
  !> rotated vector to 1e-15).
  subroutine Apply_TRACI(U)
    real(kind=wp), intent(in) :: U(nLev,nLev)
    real(kind=wp), allocatable :: CIb(:), LT(:), SMAT(:)
    nTraci = nTraci+1
    call mma_allocate(SMAT,nLev**2,Label='SMAT')
    call mma_allocate(LT,nLev**2,Label='LT')
    SMAT(:) = reshape(transpose(U),[nLev**2])
    call TRACI_LT(SMAT,LT)
    ! CI_Lib_Transform works in the basis of the CI back end; CItr is in the
    ! split-graph order of the files
    call mma_allocate(CIb,nConf,Label='CIb')
    call CI_File_To_Basis(iState,ISYCI,nConf,CItr,CIb)
    call CI_Lib_Transform(iState,ISYCI,nLev**2,LT,nConf,CIb)
    call CI_Basis_To_File(iState,ISYCI,nConf,CIb,CItr)
    call mma_deallocate(CIb)
    call mma_deallocate(LT)
    call mma_deallocate(SMAT)
  end subroutine Apply_TRACI

end subroutine Shannon_Core

end module Shannon_Optimize_Mod
