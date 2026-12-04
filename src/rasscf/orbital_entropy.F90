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

module Orbital_Entropy_Mod

implicit none
private

public :: Orbital_Entropy

contains

!> Orbital entropies, total quantum information and the compactness of the
!> CI vector CI (nConf CSFs of symmetry ISYCI, split-graph order) of the CI
!> state iState, in the CSF and in the determinant representation (keyword
!> SHANnon).
!>
!> CSF representation. With n_p = E_pp, the occupation projectors
!>   P0 = (1-n_p)(2-n_p)/2,  P1 = n_p(2-n_p),  P2 = n_p(n_p-1)/2
!> and the projectors Pu, Pd (P1 = Pu+Pd) on the genealogical coupling of a
!> singly occupied orbital (step 1: S_p = S_(p-1)+1/2, step 2: S_p =
!> S_(p-1)-1/2) are diagonal in the CSFs: w_x(p) = sum_{CSF: x(p)} C^2.
!>
!> Determinant representation. Only CSFs of the same spatial configuration
!> mix; per configuration C_D = sum_CSF C_CSF <D|CSF>, with the coefficients
!> of Shavitt ("The Unitary Group", Lecture Notes in Chemistry 22, p. 55),
!> as in EXPCSF, for the projections Ms = S and the lowest Ms (0 or 1/2).
!> The projectors on |0>, |a>, |b>, |ab> of orbital p are diagonal in the
!> determinants; their expectation values are the eigenvalues of the
!> one-orbital reduced density matrix (Boguslawski et al., JPCL 3, 3129 (2012)).
!>
!> Printed: per orbital the weights and s(p) = -sum w ln w for CSFs, for
!> determinants and for the spatial occupations alone (w0, w1, w2: spin
!> free, Ms invariant); the totals I_tot = sum_p s(p); and for the whole
!> expansion H = -sum C^2 ln C^2, exp(H) and the number of functions needed
!> for 99% and 99.9% of the norm.
subroutine Orbital_Entropy(iState,ISYCI,CI,nConf,iRoot)

  use CI_Lib_Info, only: CI_Lib_Space
  use CI_Lib_States, only: CI_Walk_Next
  use Orbital_Spaces, only: NFRO, NISH
  use Shannon_Monitor, only: EntBrief, EntNO, F99, F999, Shan_Pairs, Shan_Sort_Desc, Shan_xln, Shan_xlnx
  use input_ras, only: InKey => Key
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: Zero, One, Two, Half
  use Definitions, only: wp, iwp, u6

  integer(kind=iwp), intent(in) :: iState, ISYCI, nConf, iRoot
  real(kind=wp), intent(in) :: CI(nConf)
  integer(kind=iwp) :: i, iAct, ib, iC, iCnt(2), iG, iMs, iSpin, iSym, it(4), iw, j, jC, k, kAct(8), Lev, N99(4), N999(4), nAlpha, &
                       nDet(2), nFun(4), nG, nLev, nMs, nSomo, nW, TwoMs(2)
  real(kind=wp) :: d, d2, ErrNorm, Hc, Hd(2), Hs, Occ, rNorm, s, sCSF, sDet(2), sSpat, TA(2), TB(2), TC(2), TD(2), TotCSF, &
                   TotDet(2), TotSpat, wg, wsum
  logical(kind=iwp) :: DoDet(2), IsAlpha, Last, Record
  character(len=28) :: RowLab
  character(len=12) :: MsLab(2)
  integer(kind=iwp), allocatable :: Comb(:), ICS(:), Key(:,:), Perm(:), StepG(:,:), Steps(:,:)
  real(kind=wp), allocatable :: cG(:), OmDet(:,:,:), Omega(:,:), WCSF(:), WDet1(:), WDet2(:), WSpat(:)
  ! nPL: levels per packed integer (2 bits per level); MxDet: the determinant analysis is skipped beyond this many determinants
  integer(kind=iwp), parameter :: MxDet = 50000000, nPL = 31
  ! ThrDeg: natural orbitals of the same symmetry and RAS/GAS space whose occupations differ by less are degenerate;
  ! ThrNorm: largest deviation of the norm of the determinant expansion from one without a warning
  real(kind=wp), parameter :: ThrDeg = 1.0e-5_wp, ThrNorm = 1.0e-10_wp

  nLev = CI_Lib_Space(iState)%nLev
  if ((nLev <= 0) .or. (nConf <= 0)) return
  iSpin = CI_Lib_Space(iState)%iSpin
  nW = (nLev+nPL-1)/nPL

  call mma_allocate(ICS,nLev,Label='ICS')
  call mma_allocate(Omega,[0,3],[1,nLev],Label='Omega')
  call mma_allocate(Steps,nW,nConf,Label='Steps')
  call mma_allocate(Key,nW,nConf,Label='Key')
  call mma_allocate(Perm,nConf,Label='Perm')
  call mma_allocate(WCSF,nConf,Label='WCSF')

  rNorm = sum(CI(:)**2)
  if (rNorm <= Zero) rNorm = One
  call CWTime(TA(1),TA(2))

  !-----------------------------------------------------------------------
  ! CSF representation: one pass over the CSFs; pack the step vectors and
  ! the spatial occupations (the configuration key) of each CSF.
  !-----------------------------------------------------------------------
  Omega(:,:) = Zero
  Steps(:,:) = 0
  Key(:,:) = 0
  Hc = Zero
  ICS(:) = 0
  N99(:) = 0
  N999(:) = 0
  it(:) = 1
  do iC=1,nConf
    call CI_Walk_Next(iState,ISYCI,it,ICS)
    WCSF(iC) = CI(iC)**2/rNorm
    Hc = Hc-Shan_xlnx(WCSF(iC))
    do Lev=1,nLev
      Omega(ICS(Lev),Lev) = Omega(ICS(Lev),Lev)+WCSF(iC)
      iw = (Lev-1)/nPL+1
      ib = 2*mod(Lev-1,nPL)
      Steps(iw,iC) = ior(Steps(iw,iC),ishft(iand(ICS(Lev),3_iwp),ib))
      Key(iw,iC) = ior(Key(iw,iC),ishft(iand((ICS(Lev)+1)/2,3_iwp),ib))
    end do
  end do

  !-----------------------------------------------------------------------
  ! Group the CSFs by spatial configuration.
  !-----------------------------------------------------------------------
  do iC=1,nConf
    Perm(iC) = iC
  end do
  call Sort_By_Key(nConf,nW,Key,Perm)

  ! the Ms values: S and the lowest one (in units of 1/2)
  TwoMs(1) = iSpin-1
  TwoMs(2) = mod(iSpin-1,2)
  nMs = 2
  if (TwoMs(2) == TwoMs(1)) nMs = 1
  do iMs=1,nMs
    if (mod(TwoMs(iMs),2) == 0) then
      write(MsLab(iMs),'(A,I0)') 'Ms = ',TwoMs(iMs)/2
    else
      write(MsLab(iMs),'(A,I0,A)') 'Ms = ',TwoMs(iMs),'/2'
    end if
  end do

  ! number of determinants of each projection
  nDet(:) = 0
  i = 1
  do while (i <= nConf)
    j = Group_End(i)
    nSomo = Count_Somo(Perm(i))
    do iMs=1,nMs
      nDet(iMs) = nDet(iMs)+Binom(nSomo,(nSomo+TwoMs(iMs))/2)
    end do
    i = j+1
  end do
  DoDet(:) = .false.
  do iMs=1,nMs
    ! the determinant analysis only on request (DETEntropy)
    DoDet(iMs) = (nDet(iMs) <= MxDet) .and. (.not. EntBrief) .and. InKey('DETE')
  end do
  call mma_allocate(WDet1,max(1,merge(nDet(1),1,DoDet(1))),Label='WDet1')
  call mma_allocate(WDet2,max(1,merge(nDet(2),1,DoDet(2) .and. (nMs == 2))),Label='WDet2')
  call mma_allocate(WSpat,nConf,Label='WSpat')
  call mma_allocate(OmDet,[0,3],[1,nLev],[1,2],Label='OmDet')
  call mma_allocate(Comb,nLev,Label='Comb')

  call CWTime(TB(1),TB(2))
  !-----------------------------------------------------------------------
  ! Determinant representation, configuration by configuration.
  !-----------------------------------------------------------------------
  OmDet(:,:,:) = Zero
  Hd(:) = Zero
  Hs = Zero
  iCnt(:) = 0
  k = 0
  ErrNorm = Zero
  i = 1
  do while (i <= nConf)
    j = Group_End(i)
    nG = j-i+1
    wg = sum(WCSF(Perm(i:j)))
    k = k+1
    WSpat(k) = wg
    Hs = Hs-Shan_xlnx(wg)
    nSomo = Count_Somo(Perm(i))
    call mma_allocate(StepG,nLev,nG,Label='StepG')
    call mma_allocate(cG,nG,Label='cG')
    do iG=1,nG
      jC = Perm(i+iG-1)
      cG(iG) = CI(jC)/sqrt(rNorm)
      do Lev=1,nLev
        StepG(Lev,iG) = Step_Of(jC,Lev)
      end do
    end do
    do iMs=1,nMs
      if (.not. DoDet(iMs)) cycle
      nAlpha = (nSomo+TwoMs(iMs))/2
      do iw=1,nAlpha
        Comb(iw) = iw
      end do
      wsum = Zero
      Last = .false.
      do while (.not. Last)
        d = Zero
        do iG=1,nG
          d = d+cG(iG)*Det_Coef(StepG(:,iG),nAlpha)
        end do
        d2 = d*d
        wsum = wsum+d2
        iCnt(iMs) = iCnt(iMs)+1
        if (iMs == 1) then
          WDet1(iCnt(iMs)) = d2
        else
          WDet2(iCnt(iMs)) = d2
        end if
        Hd(iMs) = Hd(iMs)-Shan_xlnx(d2)
        ! local states of the orbitals: 0 empty, 1 alpha, 2 beta, 3 doubly
        iw = 0
        ib = 1
        do Lev=1,nLev
          select case (StepG(Lev,1))
            case (0)
              OmDet(0,Lev,iMs) = OmDet(0,Lev,iMs)+d2
            case (3)
              OmDet(3,Lev,iMs) = OmDet(3,Lev,iMs)+d2
            case default
              iw = iw+1
              IsAlpha = .false.
              if (ib <= nAlpha) IsAlpha = Comb(ib) == iw
              if (IsAlpha) then
                ib = ib+1
                OmDet(1,Lev,iMs) = OmDet(1,Lev,iMs)+d2
              else
                OmDet(2,Lev,iMs) = OmDet(2,Lev,iMs)+d2
              end if
          end select
        end do
        call Next_Comb(nSomo,nAlpha,Comb,Last)
      end do
      ErrNorm = max(ErrNorm,abs(wsum-wg))
    end do
    call mma_deallocate(cG)
    call mma_deallocate(StepG)
    i = j+1
  end do

  call CWTime(TC(1),TC(2))
  !-----------------------------------------------------------------------
  ! Print-out
  !-----------------------------------------------------------------------
  write(u6,*)
  write(u6,'(6X,A,I3)') 'Orbital entropies and total quantum information (SHANnon), root',iRoot
  write(u6,'(6X,A)') repeat('-',100)
  write(u6,'(6X,A)') 's = -sum w ln w over the local states of an active orbital (natural logarithm)'
  write(u6,'(6X,A)') '  spatial:      w0, w1, w2 = <P_n>, n electrons in the orbital   (spin free, independent of Ms)'
  write(u6,'(6X,A)') '  CSFs:         0, u, d, 2 = GUGA step labels (u/d: coupled up/down; depends on the orbital order)'
  write(u6,'(6X,A)') '  determinants: 0, a, b, 2 = eigenvalues of the one-orbital reduced density matrix'
  write(u6,*)
  write(u6,'(6X,A)') '                           CSFs                         determinants, '//trim(MsLab(1))
  write(u6,'(6X,A)') 'Sym  Orb    Occ     w0      wu      wd      w2     s(CSF)    wa      wb     s(det)   s(spat)'
  kAct(:) = 0
  TotSpat = Zero
  TotCSF = Zero
  TotDet(:) = Zero
  do iAct=1,nLev
    Lev = CI_Lib_Space(iState)%Level(iAct)
    iSym = CI_Lib_Space(iState)%ISm(Lev)
    kAct(iSym) = kAct(iSym)+1
    Occ = Omega(1,Lev)+Omega(2,Lev)+Two*Omega(3,Lev)
    sSpat = -(Shan_xlnx(Omega(0,Lev))+Shan_xlnx(Omega(1,Lev)+Omega(2,Lev))+Shan_xlnx(Omega(3,Lev)))
    sCSF = -(Shan_xlnx(Omega(0,Lev))+Shan_xlnx(Omega(1,Lev))+Shan_xlnx(Omega(2,Lev))+Shan_xlnx(Omega(3,Lev)))
    do iMs=1,nMs
      sDet(iMs) = -(Shan_xlnx(OmDet(0,Lev,iMs))+Shan_xlnx(OmDet(1,Lev,iMs))+Shan_xlnx(OmDet(2,Lev,iMs))+Shan_xlnx(OmDet(3,Lev,iMs)))
      TotDet(iMs) = TotDet(iMs)+sDet(iMs)
    end do
    TotSpat = TotSpat+sSpat
    TotCSF = TotCSF+sCSF
    if (DoDet(1)) then
      write(u6,'(6X,I3,I5,F8.4,4F8.4,F9.5,1X,2F8.4,F9.5,1X,F9.5)') iSym,NFRO(iSym)+NISH(iSym)+kAct(iSym),Occ,Omega(0:3,Lev), &
                                                                   sCSF,OmDet(1:2,Lev,1),sDet(1),sSpat
    else
      write(u6,'(6X,I3,I5,F8.4,4F8.4,F9.5,1X,26X,F9.5)') iSym,NFRO(iSym)+NISH(iSym)+kAct(iSym),Occ,Omega(0:3,Lev),sCSF,sSpat
    end if
  end do
  if ((nMs == 2) .and. DoDet(2)) then
    write(u6,*)
    write(u6,'(6X,A)') 'determinants, '//trim(MsLab(2))//':'
    write(u6,'(6X,A)') 'Sym  Orb    wa      wb     s(det)'
    kAct(:) = 0
    do iAct=1,nLev
      Lev = CI_Lib_Space(iState)%Level(iAct)
      iSym = CI_Lib_Space(iState)%ISm(Lev)
      kAct(iSym) = kAct(iSym)+1
      s = -(Shan_xlnx(OmDet(0,Lev,2))+Shan_xlnx(OmDet(1,Lev,2))+Shan_xlnx(OmDet(2,Lev,2))+Shan_xlnx(OmDet(3,Lev,2)))
      write(u6,'(6X,I3,I5,2F8.4,F9.5)') iSym,NFRO(iSym)+NISH(iSym)+kAct(iSym),OmDet(1:2,Lev,2),s
    end do
  end if

  ! compactness of the expansions
  nFun(1) = nConf
  nFun(2) = nDet(1)
  nFun(3) = nDet(2)
  nFun(4) = k
  call Cover(nConf,WCSF,N99(1),N999(1))
  if (DoDet(1)) call Cover(nDet(1),WDet1,N99(2),N999(2))
  if ((nMs == 2) .and. DoDet(2)) call Cover(nDet(2),WDet2,N99(3),N999(3))
  call Cover(k,WSpat,N99(4),N999(4))

  write(u6,*)
  write(u6,'(6X,A)') 'Representation               functions   I_tot=sum_p s(p)   H=-sum C^2 ln C^2     exp(H)    N(99%)  N(99.9%)'
  RowLab = 'CSFs'
  write(u6,'(6X,A28,I12,F19.6,F20.6,F11.2,2I10)') RowLab,nFun(1),TotCSF,Hc,exp(Hc),N99(1),N999(1)
  do iMs=1,nMs
    RowLab = 'determinants, '//MsLab(iMs)
    if (DoDet(iMs)) then
      write(u6,'(6X,A28,I12,F19.6,F20.6,F11.2,2I10)') RowLab,nFun(iMs+1),TotDet(iMs),Hd(iMs),exp(Hd(iMs)),N99(iMs+1),N999(iMs+1)
    else
      if (EntBrief) then
        write(u6,'(6X,A28,I12,A)') RowLab,nFun(iMs+1),'   (skipped: brief analysis)'
      else if (.not. InKey('DETE')) then
        write(u6,'(6X,A28,I12,A)') RowLab,nFun(iMs+1),'   (not computed; keyword DETEntropy)'
      else
        write(u6,'(6X,A28,I12,A)') RowLab,nFun(iMs+1),'   (skipped: too many determinants)'
      end if
    end if
  end do
  RowLab = 'spatial configurations'
  write(u6,'(6X,A28,I12,F19.6,F20.6,F11.2,2I10)') RowLab,nFun(4),TotSpat,Hs,exp(Hs),N99(4),N999(4)
  if (ErrNorm > ThrNorm) write(u6,'(6X,A,ES10.2)') 'WARNING: norm of the determinant expansion deviates by',ErrNorm
  write(u6,'(6X,A)') repeat('-',100)

  ! In natural orbitals with degenerate occupations (e.g. dissociated N2) any mixing of the degenerate
  ! orbitals is an equally valid set: the values depend on it and are not recorded as check values.
  Record = .true.
  if (EntNO) Record = .not. Degenerate_NOs()
  if (Record) then
    call Add_Info('SHANNON_CSF',[TotCSF],1,4)
    if (DoDet(1)) call Add_Info('SHANNON_DET',[TotDet(1)],1,4)
    call Add_Info('SHANNON_SPAT',[TotSpat],1,4)
    call Add_Info('SHANNON_H',[Hc,Hs],2,2)
    if (DoDet(1)) call Add_Info('SHANNON_HDET',[Hd(1)],1,2)
  else
    write(u6,'(6X,A)') 'Degenerate natural orbitals: the values depend on their mixing (not recorded as check values).'
  end if

  if (.not. EntBrief) call Rotation_Gradient()
  call CWTime(TD(1),TD(2))
  write(u6,'(6X,A,3(2F9.2,3X))') 'Timings (CPU/wall, s): CSF pass + grouping, determinants, gradient:',TB(:)-TA(:),TC(:)-TB(:), &
                                 TD(:)-TC(:)

  call mma_deallocate(Comb)
  call mma_deallocate(OmDet)
  call mma_deallocate(WSpat)
  call mma_deallocate(WDet2)
  call mma_deallocate(WDet1)
  call mma_deallocate(WCSF)
  call mma_deallocate(Perm)
  call mma_deallocate(Key)
  call mma_deallocate(Steps)
  call mma_deallocate(Omega)
  call mma_deallocate(ICS)

  contains

  !> Gradient of I_tot with respect to the rotations of the active orbitals
  !> that leave the energy invariant (same symmetry and the same RAS/GAS
  !> space): phi' = phi exp(K), kappa_rs = K(r,s) = -K(s,r), r > s. The state
  !> is fixed and the projectors transform as P' = exp(K^) P exp(-K^), so for
  !> a projector diagonal in the CSFs
  !>   dw/dkappa_rs = <[E_rs-E_sr, P]> = -2 sum_CSF P(CSF) C sigma,
  !>   sigma = (E_rs-E_sr) Psi,
  !> and dI_tot/dkappa_rs = -sum_p sum_x ln w_x(p) dw_x(p)/dkappa_rs. For the
  !> spatial projectors this equals the RDM expression
  !>   ds_p/dK_rp = 2 D_rp ln(w0/w1) + 2 d_rppp ln(w1^2/(w0 w2)).
  subroutine Rotation_Gradient()
    use CI_Lib_States, only: CI_Epq_Psi
    integer(kind=iwp) :: iA, iC, iMax(3), iP, jA, k, Lev, lr, ls, nPair
    real(kind=wp) :: dw1, g(3), gMax(3), gNorm(3), v
    logical(kind=iwp) :: Det0
    integer(kind=iwp), allocatable :: OrbA(:), Part(:), SymA(:)
    real(kind=wp), allocatable :: CIn(:), Gx(:,:), Sgm(:)
    integer(kind=iwp), parameter :: MxPrint = 100

    ! symmetry, orbital number and RAS/GAS space of the active orbitals
    call mma_allocate(Part,nLev,Label='Part')
    call mma_allocate(SymA,nLev,Label='SymA')
    call mma_allocate(OrbA,nLev,Label='OrbA')
    call Shan_Pairs(iState,nLev,SymA,OrbA,Part,nPair)
    write(u6,*)
    write(u6,'(6X,A)') 'Gradient of I_tot with respect to the rotations kappa_rs (r > s) of the active orbitals'
    write(u6,'(6X,A)') 'that leave the energy invariant: phi'' = phi exp(K), K(r,s) = -K(s,r) = kappa_rs'
    if (nPair == 0) then
      write(u6,'(6X,A)') '(no such rotations)'
      call mma_deallocate(OrbA)
      call mma_deallocate(SymA)
      call mma_deallocate(Part)
      return
    end if
    Det0 = TwoMs(nMs) == 0
    call mma_allocate(CIn,nConf,Label='CIn')
    call mma_allocate(Sgm,nConf,Label='Sgm')
    call mma_allocate(Gx,[0,3],[1,nLev],Label='Gx')
    CIn(:) = CI(:)/sqrt(rNorm)
    if (nPair <= MxPrint) then
      if (Det0) then
        write(u6,'(6X,A)') 'Sym  Orb r  Orb s       dI(CSF)/dk    dI(det,Ms=0)/dk      dI(spat)/dk'
      else
        write(u6,'(6X,A)') 'Sym  Orb r  Orb s       dI(CSF)/dk      dI(spat)/dk'
      end if
    end if
    gNorm(:) = Zero
    gMax(:) = Zero
    iMax(:) = 0
    iP = 0
    do iA=2,nLev
      do jA=1,iA-1
        if ((SymA(iA) /= SymA(jA)) .or. (Part(iA) /= Part(jA))) cycle
        iP = iP+1
        lr = CI_Lib_Space(iState)%Level(iA)
        ls = CI_Lib_Space(iState)%Level(jA)
        Sgm(:) = Zero
        call CI_Epq_Psi(iState,lr,ls,One,ISYCI,CIn,Sgm)
        call CI_Epq_Psi(iState,ls,lr,-One,ISYCI,CIn,Sgm)
        Gx(:,:) = Zero
        do iC=1,nConf
          v = -Two*CIn(iC)*Sgm(iC)
          if (v == Zero) cycle
          do Lev=1,nLev
            Gx(Step_Of(iC,Lev),Lev) = Gx(Step_Of(iC,Lev),Lev)+v
          end do
        end do
        g(:) = Zero
        do Lev=1,nLev
          dw1 = Gx(1,Lev)+Gx(2,Lev)
          g(1) = g(1)-(Shan_xln(Omega(0,Lev))*Gx(0,Lev)+Shan_xln(Omega(1,Lev))*Gx(1,Lev)+Shan_xln(Omega(2,Lev))*Gx(2,Lev)+ &
                       Shan_xln(Omega(3,Lev))*Gx(3,Lev))
          g(3) = g(3)-(Shan_xln(Omega(0,Lev))*Gx(0,Lev)+Shan_xln(Omega(1,Lev)+Omega(2,Lev))*dw1+Shan_xln(Omega(3,Lev))*Gx(3,Lev))
          ! Ms = 0 determinants: w_a = w_b = w1/2
          g(2) = g(2)-(Shan_xln(Omega(0,Lev))*Gx(0,Lev)+Shan_xln(Half*(Omega(1,Lev)+Omega(2,Lev)))*dw1+ &
                       Shan_xln(Omega(3,Lev))*Gx(3,Lev))
        end do
        do k=1,3
          gNorm(k) = gNorm(k)+g(k)**2
          if (abs(g(k)) >= abs(gMax(k))) then
            gMax(k) = g(k)
            iMax(k) = iA*(nLev+1)+jA
          end if
        end do
        if (nPair <= MxPrint) then
          if (Det0) then
            write(u6,'(6X,I3,2I7,3F17.10)') SymA(iA),OrbA(iA),OrbA(jA),g(1),g(2),g(3)
          else
            write(u6,'(6X,I3,2I7,2F17.10)') SymA(iA),OrbA(iA),OrbA(jA),g(1),g(3)
          end if
        end if
      end do
    end do
    gNorm(:) = sqrt(gNorm(:))
    if (nPair > MxPrint) write(u6,'(6X,A,I0,A)') '(',nPair,' rotations; individual elements not printed)'
    write(u6,*)
    write(u6,'(6X,A,I0,A)') 'Gradient norm and largest element (',nPair,' rotations):'
    write(u6,'(6X,A,F17.10,A,F17.10,A,I3,2I7,A)') '  CSFs                ',gNorm(1),'   max',gMax(1), &
      '   (sym,r,s =',SymA(iMax(1)/(nLev+1)),OrbA(iMax(1)/(nLev+1)),OrbA(mod(iMax(1),nLev+1)),')'
    if (Det0) write(u6,'(6X,A,F17.10,A,F17.10,A,I3,2I7,A)') '  determinants, Ms = 0',gNorm(2),'   max',gMax(2), &
      '   (sym,r,s =',SymA(iMax(2)/(nLev+1)),OrbA(iMax(2)/(nLev+1)),OrbA(mod(iMax(2),nLev+1)),')'
    write(u6,'(6X,A,F17.10,A,F17.10,A,I3,2I7,A)') '  spatial             ',gNorm(3),'   max',gMax(3), &
      '   (sym,r,s =',SymA(iMax(3)/(nLev+1)),OrbA(iMax(3)/(nLev+1)),OrbA(mod(iMax(3),nLev+1)),')'
    ! check value only in the natural orbitals (EntNO): at the optimized orbitals
    ! the gradient norms are converged values of order 1e-4 (the CSF optimization
    ! stops at 0.2% of I_tot), ill-defined as check values (they vary from run to
    ! run in parallel); SHANNON_OPT and the entropies are recorded there
    if (Record .and. EntNO) call Add_Info('SHANNON_GRAD',[gNorm(1),gNorm(3)],2,4)

    call mma_deallocate(Gx)
    call mma_deallocate(Sgm)
    call mma_deallocate(CIn)
    call mma_deallocate(OrbA)
    call mma_deallocate(SymA)
    call mma_deallocate(Part)
  end subroutine Rotation_Gradient

  !> Two levels of the same symmetry and RAS/GAS space have occupations D_pp (the natural occupations in
  !> natural orbitals) that differ by less than ThrDeg. Reads the host variables Omega, nLev and iState (read only).
  function Degenerate_NOs()
    logical(kind=iwp) :: Degenerate_NOs
    integer(kind=iwp) :: iA, jA, nPair
    integer(kind=iwp), allocatable :: OrbA(:), Part(:), SymA(:)
    real(kind=wp), allocatable :: OccA(:)
    call mma_allocate(Part,nLev,Label='Part')
    call mma_allocate(SymA,nLev,Label='SymA')
    call mma_allocate(OrbA,nLev,Label='OrbA')
    call mma_allocate(OccA,nLev,Label='OccA')
    call Shan_Pairs(iState,nLev,SymA,OrbA,Part,nPair)
    OccA(:) = Omega(1,:)+Omega(2,:)+Two*Omega(3,:)
    Degenerate_NOs = .false.
    do iA=2,nLev
      do jA=1,iA-1
        if ((SymA(iA) == SymA(jA)) .and. (Part(iA) == Part(jA)) .and. (abs(OccA(iA)-OccA(jA)) < ThrDeg)) Degenerate_NOs = .true.
      end do
    end do
    call mma_deallocate(OccA)
    call mma_deallocate(OrbA)
    call mma_deallocate(SymA)
    call mma_deallocate(Part)
  end function Degenerate_NOs

  !> Step value of level Lev of CSF iCSF.
  pure function Step_Of(iCSF,Lev)
    integer(kind=iwp) :: Step_Of
    integer(kind=iwp), intent(in) :: iCSF, Lev
    Step_Of = iand(ishft(Steps((Lev-1)/nPL+1,iCSF),-2*mod(Lev-1,nPL)),3_iwp)
  end function Step_Of

  !> Number of singly occupied levels of CSF iCSF.
  function Count_Somo(iCSF)
    integer(kind=iwp) :: Count_Somo
    integer(kind=iwp), intent(in) :: iCSF
    integer(kind=iwp) :: L, st
    Count_Somo = 0
    do L=1,nLev
      st = Step_Of(iCSF,L)
      if ((st == 1) .or. (st == 2)) Count_Somo = Count_Somo+1
    end do
  end function Count_Somo

  !> Last position in Perm of the configuration starting at position iStart.
  function Group_End(iStart)
    integer(kind=iwp) :: Group_End
    integer(kind=iwp), intent(in) :: iStart
    Group_End = iStart
    do while (Group_End < nConf)
      if (any(Key(:,Perm(Group_End+1)) /= Key(:,Perm(iStart)))) exit
      Group_End = Group_End+1
    end do
  end function Group_End

  !> <D|CSF> for the step vector IST and the determinant whose alpha
  !> electrons sit in the singly occupied orbitals Comb(1:nA) (counted in
  !> level order); Shavitt's procedure, phase convention of EXPCSF.
  function Det_Coef(IST,nA)
    real(kind=wp) :: Det_Coef
    integer(kind=iwp), intent(in) :: IST(nLev), nA
    integer(kind=iwp) :: iA, iAl, iB, iBe, iLx, iSo, L, nDen, nNum
    real(kind=wp) :: r
    logical(kind=iwp) :: Alpha, Phase
    iA = 0
    iB = 0
    iAl = 0
    iBe = 0
    iSo = 0
    iLx = 1
    Phase = .true.
    r = One
    do L=1,nLev
      nNum = 1
      nDen = 1
      select case (IST(L))
        case (1)
          iB = iB+1
          iSo = iSo+1
          Alpha = .false.
          if (iLx <= nA) Alpha = iSo == Comb(iLx)
          if (Alpha) then
            iLx = iLx+1
            nNum = iA+iB-iBe
            iAl = iAl+1
          else
            nNum = iA+iB-iAl
            iBe = iBe+1
          end if
          nDen = iB
        case (2)
          iA = iA+1
          iB = iB-1
          iSo = iSo+1
          Alpha = .false.
          if (iLx <= nA) Alpha = iSo == Comb(iLx)
          if (Alpha) then
            iLx = iLx+1
            nNum = iBe-iA+1
            if (mod(iB,2) == 0) Phase = .not. Phase
            iAl = iAl+1
          else
            nNum = iAl-iA+1
            if (mod(iB,2) /= 0) Phase = .not. Phase
            iBe = iBe+1
          end if
          nDen = iB+2
        case (3)
          iA = iA+1
          iAl = iAl+1
          iBe = iBe+1
          if (mod(iB,2) /= 0) Phase = .not. Phase
      end select
      if (nNum == 0) then
        Det_Coef = Zero
        return
      end if
      r = r*real(nNum,kind=wp)/real(nDen,kind=wp)
    end do
    Det_Coef = sqrt(r)
    if (.not. Phase) Det_Coef = -Det_Coef
  end function Det_Coef

  !> Next combination of nK out of nN in lexical order.
  subroutine Next_Comb(nN,nK,C,Done)
    integer(kind=iwp), intent(in) :: nN, nK
    integer(kind=iwp), intent(inout) :: C(nK)
    logical(kind=iwp), intent(out) :: Done
    integer(kind=iwp) :: l, m
    Done = .true.
    do m=nK,1,-1
      if (C(m) < nN-nK+m) then
        C(m) = C(m)+1
        do l=m+1,nK
          C(l) = C(l-1)+1
        end do
        Done = .false.
        return
      end if
    end do
  end subroutine Next_Comb

  function Binom(nN,nK)
    integer(kind=iwp) :: Binom
    integer(kind=iwp), intent(in) :: nN, nK
    integer(kind=iwp) :: m
    Binom = 1
    do m=1,min(nK,nN-nK)
      Binom = (Binom*(nN-min(nK,nN-nK)+m))/m
    end do
  end function Binom

  !> Number of largest weights W(1:n) needed for 99% and 99.9% of the sum.
  subroutine Cover(n,W,n99,n999)
    integer(kind=iwp), intent(in) :: n
    real(kind=wp), intent(inout) :: W(n)
    integer(kind=iwp), intent(out) :: n99, n999
    integer(kind=iwp) :: m
    real(kind=wp) :: acc, tot
    call Shan_Sort_Desc(n,W)
    tot = sum(W)
    acc = Zero
    n99 = n
    n999 = n
    do m=1,n
      acc = acc+W(m)
      if ((acc >= F99*tot) .and. (n99 == n)) n99 = m
      if (acc >= F999*tot) then
        n999 = m
        exit
      end if
    end do
    if (n99 > n999) n99 = n999
  end subroutine Cover

end subroutine Orbital_Entropy

!> Sort the index array Perm(1:n) by the integer keys Key(1:nW,Perm(i))
!> (lexicographic; bottom-up merge sort, stable).
subroutine Sort_By_Key(n,nW,Key,Perm)

  use stdalloc, only: mma_allocate, mma_deallocate
  use Definitions, only: iwp

  integer(kind=iwp), intent(in) :: n, nW, Key(nW,n)
  integer(kind=iwp), intent(inout) :: Perm(n)
  integer(kind=iwp) :: i, iEndL, iEndR, iL, iR, k, nRun
  integer(kind=iwp), allocatable :: Tmp(:)

  call mma_allocate(Tmp,n,Label='Tmp')
  nRun = 1
  do while (nRun < n)
    i = 1
    do while (i <= n)
      iL = i
      iEndL = min(i+nRun-1,n)
      iR = iEndL+1
      iEndR = min(i+2*nRun-1,n)
      k = i
      do while ((iL <= iEndL) .and. (iR <= iEndR))
        if (Less_Eq(Perm(iL),Perm(iR))) then
          Tmp(k) = Perm(iL)
          iL = iL+1
        else
          Tmp(k) = Perm(iR)
          iR = iR+1
        end if
        k = k+1
      end do
      do while (iL <= iEndL)
        Tmp(k) = Perm(iL)
        iL = iL+1
        k = k+1
      end do
      do while (iR <= iEndR)
        Tmp(k) = Perm(iR)
        iR = iR+1
        k = k+1
      end do
      i = i+2*nRun
    end do
    Perm(:) = Tmp(:)
    nRun = 2*nRun
  end do
  call mma_deallocate(Tmp)

  contains

  function Less_Eq(a,b)
    logical(kind=iwp) :: Less_Eq
    integer(kind=iwp), intent(in) :: a, b
    integer(kind=iwp) :: w
    do w=1,nW
      if (Key(w,a) /= Key(w,b)) then
        Less_Eq = Key(w,a) < Key(w,b)
        return
      end if
    end do
    Less_Eq = .true.
  end function Less_Eq

end subroutine Sort_By_Key

end module Orbital_Entropy_Mod
