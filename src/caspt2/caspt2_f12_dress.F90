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

module CASPT2_F12_Dress

! CASPT2-F12 coupling (Shiozaki, Werner, Mol. Phys. 111, 607 (2013)): with
! fixed geminal amplitudes, E(CASPT2-F12) = E2 (Hylleraas functional with
! the RHS <V|H + F Omega|0>) + the geminal-only functional (SF-[2]_R12) +
! [2]_S. The coupling P_OBS F Omega|0> is the effective operator
!   V_eff = 1/2 sum W(r i|x j) E^{rx}_{ij} - sum s_ri E_ri,
!   W(r i|x j) = DressT(r,x,i,j) = sum_A [f_rA Fg^{ij}_{Ax} + Fg^{ij}_{rA} f_xA],
!   s_ri = DressS(r,i) (Q_S singles part of Omega),
! r, x any OBS orbital (created), i, j internal (annihilated). Its RHS is
! built by the standard MKRHSA-H with COUL/EXCH replaced by W and FIMO by
! the one-body part of V_eff (inactive core contracted): doubly external
! (cases F, G, H, f_ax terms) and semi-internal couplings (cases A-E, eq.
! 71: f_xk terms and the singles projector). In the integral blocks the
! created index of each pair is the one of higher orbital class (inactive
! < active < secondary); for two active indices it is the first of the
! pair in COUL, and the running (not the fixed) index in EXCH, as used by
! the MKRHS* routines.

use F12_SF2R12, only: F12_MS_Coupling, F12_MS_Data, F12_MS_RDMs, F12_Options, Rot_Index
use caspt2_module, only: MxCI, NASHT, NFRO, NISH, NORB, NSTATE, NSYM
use Orbital_Spaces, only: NASH
use Index_Functions, only: iTri, nTri3_Elem, nTri_Elem
use Constants, only: Zero, Two
use Definitions, only: wp, iwp, u6

implicit none
private

! F12 options (keywords F12Cumulant/F12NOThreshold from procinp_caspt2, run
! mode set by CASPT2_F12) and the data of the last state kept for the F12
! couplings between states; both are passed to the F12 routines explicitly
type(F12_Options) :: F12Opt
type(F12_MS_Data) :: F12MS
! iCaseSav: the undressed IVECW blocks of the cases iCaseSav..13 are kept on
! the RHS vector IVECSAV
integer(kind=iwp) :: iCaseSav = 14, nIDr = 0, nInac = 0, offA(8) = 0, offFI(8) = 0, offS(8) = 0
logical(kind=iwp) :: DressOn = .false.
real(kind=wp), allocatable :: DressS(:,:), DressT(:,:,:,:)
integer(kind=iwp), parameter :: IVECSAV = 7

public :: DressOn, DressS, DressT, F12_Coul_Dress, F12_Exch_Dress, F12_FIMO_Dress, F12_HOmega, F12MS, F12Opt, iCaseSav, IVECSAV, &
          nIDr, nInac, offA, offFI, offS

contains

! orbital class (0 inactive, 1 active, 2 secondary) and index in the F12
! OBS list (frozen+inactive, active, secondary) of orbital k of irrep isy
! in the CASPT2 numbering
function OCls(isy,k) result(c)
  integer(kind=iwp) :: c
  integer(kind=iwp), intent(in) :: isy, k
  if (k <= NISH(isy)) then
    c = 0
  else if (k <= NISH(isy)+NASH(isy)) then
    c = 1
  else
    c = 2
  end if
end function OCls

! position in the F12 OBS list of orbital k of irrep isy (CASPT2 numbering)
function PObs(isy,k) result(P)
  integer(kind=iwp) :: P
  integer(kind=iwp), intent(in) :: isy, k
  if (k <= NISH(isy)) then
    P = offFI(isy)+NFRO(isy)+k
  else if (k <= NISH(isy)+NASH(isy)) then
    P = nInac+offA(isy)+k-NISH(isy)
  else
    P = nIDr+offS(isy)+k-NISH(isy)-NASH(isy)
  end if
end function PObs

! W(c1 a1|c2 a2), c = created, a = annihilated (CASPT2 numbering)
function WVal(sc1,c1,sa1,a1,sc2,c2,sa2,a2) result(W)
  real(kind=wp) :: W
  integer(kind=iwp), intent(in) :: sc1, c1, sa1, a1, sc2, c2, sa2, a2
  W = Zero
  if ((OCls(sa1,a1) == 2) .or. (OCls(sa2,a2) == 2)) return
  W = DressT(PObs(sc1,c1),PObs(sc2,c2),PObs(sa1,a1),PObs(sa2,a2))
end function WVal

! EXCH replacement: ERI(p,q) = W(p i|q j) (index roles as described above)
subroutine F12_Exch_Dress(ISYP,ISYI,ISYQ,ISYJ,II,IJ,ERI,SCR)
  integer(kind=iwp), intent(in) :: ISYP, ISYI, ISYQ, ISYJ, II, IJ
  ! assumed size: must match EXCH (see Exch_Hook_Mod); ERI(NORB(ISYP),NORB(ISYQ))
  real(kind=wp), intent(inout) :: ERI(*), SCR(*)
  integer(kind=iwp) :: ip, iq, NO1, NO2
  NO1 = NORB(ISYP)
  NO2 = NORB(ISYQ)
  SCR(1) = Zero
  do iq=1,NO2
    do ip=1,NO1
      if (OCls(ISYP,ip) >= OCls(ISYI,II)) then
        if (OCls(ISYQ,iq) >= OCls(ISYJ,IJ)) then
          ERI(ip+NO1*(iq-1)) = WVal(ISYP,ip,ISYI,II,ISYQ,iq,ISYJ,IJ)
        else
          ERI(ip+NO1*(iq-1)) = WVal(ISYP,ip,ISYI,II,ISYJ,IJ,ISYQ,iq)
        end if
      else
        if (OCls(ISYQ,iq) >= OCls(ISYJ,IJ)) then
          ERI(ip+NO1*(iq-1)) = WVal(ISYI,II,ISYP,ip,ISYQ,iq,ISYJ,IJ)
        else
          ERI(ip+NO1*(iq-1)) = WVal(ISYI,II,ISYP,ip,ISYJ,IJ,ISYQ,iq)
        end if
      end if
    end do
  end do
end subroutine F12_Exch_Dress

! COUL replacement: ERI(p,q) = W(p q|i j) (index roles as described above)
subroutine F12_Coul_Dress(ISYP,ISYQ,ISYI,ISYJ,II,IJ,ERI,SCR)
  integer(kind=iwp), intent(in) :: ISYP, ISYQ, ISYI, ISYJ, II, IJ
  ! assumed size: must match COUL (see Exch_Hook_Mod); ERI(NORB(ISYP),NORB(ISYQ))
  real(kind=wp), intent(inout) :: ERI(*), SCR(*)
  integer(kind=iwp) :: ip, iq, NO1, NO2
  logical(kind=iwp) :: Fix
  NO1 = NORB(ISYP)
  NO2 = NORB(ISYQ)
  SCR(1) = Zero
  Fix = OCls(ISYI,II) >= OCls(ISYJ,IJ)
  do iq=1,NO2
    do ip=1,NO1
      if (OCls(ISYP,ip) >= OCls(ISYQ,iq)) then
        if (Fix) then
          ERI(ip+NO1*(iq-1)) = WVal(ISYP,ip,ISYQ,iq,ISYI,II,ISYJ,IJ)
        else
          ERI(ip+NO1*(iq-1)) = WVal(ISYP,ip,ISYQ,iq,ISYJ,IJ,ISYI,II)
        end if
      else
        if (Fix) then
          ERI(ip+NO1*(iq-1)) = WVal(ISYQ,iq,ISYP,ip,ISYI,II,ISYJ,IJ)
        else
          ERI(ip+NO1*(iq-1)) = WVal(ISYQ,iq,ISYP,ip,ISYJ,IJ,ISYI,II)
        end if
      end if
    end do
  end do
end subroutine F12_Coul_Dress

! one-body part of V_eff in the FIMO layout (triangular per irrep):
! F(c,a) = -s_ca + sum_j [2 W(c a|j j) - W(c j|j a)], j frozen+inactive,
! c the orbital of higher class (elements within one class are not used)
subroutine F12_FIMO_Dress(FD,NFD)
  integer(kind=iwp), intent(in) :: NFD
  real(kind=wp), intent(out) :: FD(NFD)
  integer(kind=iwp) :: ia, ic, iOf, isy, j, k, l, Pa, Pc
  FD(:) = Zero
  iOf = 0
  do isy=1,NSYM
    do k=1,NORB(isy)
      do l=1,k
        if (OCls(isy,k) == OCls(isy,l)) cycle
        if (OCls(isy,k) > OCls(isy,l)) then
          ic = k
          ia = l
        else
          ic = l
          ia = k
        end if
        Pc = PObs(isy,ic)
        Pa = PObs(isy,ia)
        FD(iOf+iTri(k,l)) = -DressS(Pc,Pa)
        do j=1,nInac
          FD(iOf+iTri(k,l)) = FD(iOf+iTri(k,l))+Two*DressT(Pc,j,Pa,j)-DressT(Pc,j,j,Pa)
        end do
      end do
    end do
    iOf = iOf+nTri_Elem(NORB(isy))
  end do
end subroutine F12_FIMO_Dress

! <I|H Omega_J|J>: Diag = .false.: all I /= J, added to HEFF(I,J);
! Diag = .true.: I = J only, EV = 2 <J|H Omega_J|J> (HEFF untouched);
! HEFF(I,J) += Fac <I|H Omega_J|J>
subroutine F12_HOmega(HEFF,JState,Diag,EV,Fac)

  use CASPT2_F12_ExB, only: F12_Read_CI_Pair, F12_Wick_RDM
  use CI_Lib_Info, only: CI_Lib_Space
  use stdalloc, only: mma_allocate, mma_deallocate

  real(kind=wp), intent(inout) :: HEFF(NSTATE,NSTATE)
  integer(kind=iwp), intent(in) :: JState
  logical(kind=iwp), intent(in) :: Diag
  real(kind=wp), intent(out) :: EV
  real(kind=wp), intent(in) :: Fac
  integer(kind=iwp) :: an(3), anL(3), cr(3), crL(3), i, IState, jp, jq, jw, LA(64), nA, nAct, nCore, nI, nL, nTG3, p, q, w, x, y, z
  real(kind=wp) :: c, M, OVL, Vh
  logical(kind=iwp) :: CoreOk
  real(kind=wp), allocatable :: CI1(:), CI2(:), G1(:,:), G2(:,:,:,:), GW(:,:,:,:), TG1(:,:), TG2(:,:,:,:), TG3(:)

  EV = Zero
  if (.not. F12MS%Keep) return
  nCore = sum(NFRO(1:nSym)+NISH(1:nSym))
  nI = nCore+NASHT
  nAct = NASHT
  if (nAct+3 > 64) then
    write(u6,*) 'F12_HOmega: too many active orbitals'
    call Abend()
  end if
  nTG3 = max(1,nTri3_Elem(NASHT**2))
  call mma_allocate(TG1,max(NASHT,1),max(NASHT,1),label='TG1')
  call mma_allocate(TG2,max(NASHT,1),max(NASHT,1),max(NASHT,1),max(NASHT,1),label='TG2')
  call mma_allocate(TG3,nTG3,label='TG3')
  call mma_allocate(G1,nI,nI,label='G1')
  call mma_allocate(G2,nI,nI,nI,nI,label='G2')
  nA = max(F12MS%nP-F12MS%nOrb,1)
  call mma_allocate(GW,nA,nI,nI,nI,label='GW')
  call mma_allocate(CI1,MxCI,label='CI1')
  call mma_allocate(CI2,MxCI,label='CI2')
  do IState=1,NSTATE
    if (Diag .neqv. (IState == JState)) cycle
    TG1(:,:) = Zero
    TG2(:,:,:,:) = Zero
    TG3(:) = Zero
    call F12_Read_CI_Pair(IState,JState,size(CI1,kind=iwp),CI1,CI2)
    call MKTG3(CI_Lib_Space(1)%STSym,CI_Lib_Space(1)%STSym,CI1,CI2,OVL,TG1,TG2,nTG3,TG3)
    ! internal transition RDMs
    do x=1,nI
      do y=1,nI
        cr(1) = y
        an(1) = x
        G1(y,x) = GamR(1,cr,an)
      end do
    end do
    do q=1,nI
      do p=1,nI
        do z=1,nI
          do y=1,nI
            cr(1) = y
            cr(2) = z
            an(1) = p
            an(2) = q
            G2(y,z,p,q) = GamR(2,cr,an)
          end do
        end do
      end do
    end do
    ! GW(A,x,p,q) = sum_{yzw} (yA|zw) <I|E^{yzx}_{pwq}|J>, with the 3-RDM
    ! elements generated on the fly. Core orbitals are doubly occupied in both
    ! states: an annihilation index is active or a core orbital among the
    ! creation indices (anything else vanishes), so for each creator triple
    ! only those candidates are visited (not all nI^3)
    GW(:,:,:,:) = Zero
    ! threads over x: each x writes its own GW(:,x,:,:)
!$omp parallel do private(x,z,y,nL,LA,i,crL,anL,jq,jw,jp,p,q,w,c,CoreOk) schedule(dynamic)
    do x=1,nI
      do z=1,nI
        do y=1,nI
          nL = 0
          do i=nCore+1,nI
            nL = nL+1
            LA(nL) = i
          end do
          crL(1) = y
          crL(2) = z
          crL(3) = x
          do i=1,3
            if (crL(i) > nCore) cycle
            if (any(LA(nAct+1:nL) == crL(i))) cycle
            nL = nL+1
            LA(nL) = crL(i)
          end do
          do jq=1,nL
            q = LA(jq)
            do jw=1,nL
              w = LA(jw)
              do jp=1,nL
                p = LA(jp)
                anL(1) = p
                anL(2) = w
                anL(3) = q
                ! a core creation index must occur among the annihilators
                CoreOk = .true.
                do i=1,3
                  if ((crL(i) <= nCore) .and. (.not. any(anL(1:3) == crL(i)))) CoreOk = .false.
                end do
                if (.not. CoreOk) cycle
                c = GamR(3,crL,anL)
                if (c == Zero) cycle
                if (F12MS%nP > F12MS%nOrb) GW(:,x,p,q) = GW(:,x,p,q)+c*F12MS%GW(y,:,z,w)
              end do
            end do
          end do
        end do
      end do
    end do
!$omp end parallel do
    if (allocated(F12MS%U)) then
      ! geminal space truncated in the natural orbitals of J (F12NOThreshold):
      ! transition RDMs and GW to those orbitals (F12MS%GW was in the CASPT2 ones)
      call Rot_Index(G1,1,nI,nI,nI,F12MS%U)
      call Rot_Index(G1,nI,nI,1,nI,F12MS%U)
      call Rot_Index(G2,1,nI,nI**3,nI,F12MS%U)
      call Rot_Index(G2,nI,nI,nI**2,nI,F12MS%U)
      call Rot_Index(G2,nI**2,nI,nI,nI,F12MS%U)
      call Rot_Index(G2,nI**3,nI,1,nI,F12MS%U)
      call Rot_Index(GW,nA,nI,nI**2,nI,F12MS%U)
      call Rot_Index(GW,nA*nI,nI,nI,nI,F12MS%U)
      call Rot_Index(GW,nA*nI**2,nI,1,nI,F12MS%U)
    end if
    call F12_MS_Coupling(F12MS,G1,G2,GW,M,Vh)
    if (IState == JState) then
      call RDM_Checks()
      write(u6,'(4x,a,2f18.12,es10.2)') 'F12: <J|H Omega_J|J>, V(cumulant)/2, diff :',M,Vh,M-Vh
      EV = Two*M
    else
      write(u6,'(4x,a,i0,a,i0,a,f18.12)') 'F12 MS coupling <',IState,'|H Omega_J|',JState,'> :',M
      HEFF(IState,JState) = HEFF(IState,JState)+Fac*M
    end if
  end do
  call mma_deallocate(CI1)
  call mma_deallocate(CI2)
  call mma_deallocate(TG1)
  call mma_deallocate(TG2)
  call mma_deallocate(TG3)
  call mma_deallocate(G1)
  call mma_deallocate(G2)
  call mma_deallocate(GW)

  contains

  ! I = J: G1, G2 vs the state RDMs used by the driver; partial traces
  ! sum_z G2(y,z,p,z) = (N-1) G1(y,p), sum_x G3(y,z,x,p,w,x) = (N-2) G2(y,z,p,w)
  subroutine RDM_Checks()
    integer(kind=iwp) :: aa, bb, cc, dd
    real(kind=wp) :: d1, d2, Ne, t2, t3
    real(kind=wp), allocatable :: D1J(:,:), D2J(:,:,:,:)
    call mma_allocate(D1J,nI,nI,label='D1J')
    call mma_allocate(D2J,nI,nI,nI,nI,label='D2J')
    call F12_MS_RDMs(F12MS,D1J,D2J)
    d1 = maxval(abs(G1-D1J))
    d2 = maxval(abs(G2-D2J))
    Ne = Zero
    do aa=1,nI
      Ne = Ne+G1(aa,aa)
    end do
    t2 = Zero
    t3 = Zero
    do aa=1,nI
      do bb=1,nI
        t2 = max(t2,abs(sum([(G2(aa,cc,bb,cc),cc=1,nI)])-(Ne-1)*G1(aa,bb)))
        do cc=1,nI
          do dd=1,nI
            t3 = max(t3,abs(Tr3(aa,cc,bb,dd)-(Ne-2)*G2(aa,cc,bb,dd)))
          end do
        end do
      end do
    end do
    write(u6,'(4x,a,f8.3,4es10.2)') 'F12 MS: N, |G1-D1|, |G2-D2|, trace checks G2, G3:',Ne,d1,d2,t2,t3
    call mma_deallocate(D1J)
    call mma_deallocate(D2J)
  end subroutine RDM_Checks

  ! partial trace sum_x <I|E^{i1 i2 x}_{j1 j2 x}|J> (RDM consistency check)
  function Tr3(i1,i2,j1,j2) result(t)
    real(kind=wp) :: t
    integer(kind=iwp), intent(in) :: i1, i2, j1, j2
    integer(kind=iwp) :: xx
    t = Zero
    do xx=1,nI
      cr(1) = i1
      cr(2) = i2
      cr(3) = xx
      an(1) = j1
      an(2) = j2
      an(3) = xx
      t = t+GamR(3,cr,an)
    end do
  end function Tr3

  ! <I|E^{c1..ck}_{a1..ak}|J> over the internal orbitals (see F12_Wick_RDM)
  function GamR(k,c,a) result(G)
    real(kind=wp) :: G
    integer(kind=iwp), intent(in) :: k, c(3), a(3)
    G = F12_Wick_RDM(k,c,a,nCore,NASHT,nTG3,OVL,TG1,TG2,TG3)
  end function GamR

end subroutine F12_HOmega

end module CASPT2_F12_Dress
