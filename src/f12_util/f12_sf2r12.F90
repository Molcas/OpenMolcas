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
!
! SF-[2]_R12 energy (Kong, Valeev, J. Chem. Phys. 135, 214105 (2011),
! eqs. 10-15) from the spin-free 1- and 2-RDM of the reference over the
! internal (frozen+inactive+active) orbitals, SP amplitudes
! t^{pq}_{rs} = 3/8 d^p_r d^q_s + 1/8 d^p_s d^q_r (correlated orbitals only),
!
!   E = V + B0 + X + Delta,
!
! with eq. 13 corrected: the internal-CABS pairs are removed in both
! electron orders (1/2 Gamma each); with this the energy equals the exact
! Hylleraas functional for single determinants (GBC), see
! supplement f12int/tests/sf2r12_bruteforce.py. The complete-basis term of B0 is
!   1/2 <|grad f12|^2> - 1/2 <f12[K2,f12]> + <f12^2> f   (symmetrized).
! For a closed-shell RHF reference this is MP2-F12/3B(FIX) with the full
! projector (Q F Q).
!
! Inputs (P space: 1:nI internal, nI+1:nOrb other OBS MOs, nOrb+1:nP CABS)
!   G1(x,y) = <a+_x a_y>,  G2(p,q,r,s) = <a+_p a+_q a_s a_r>
!   R(i,P,j,Q) = (iP|f12|jQ), G(i,P,j,Q) = (iP|1/r12|jQ)
!   Y(i,j,k,l) = (ij|f12/r12|kl), X2(i,j,k,P) = (ij|f12^2|kP),
!   Tau(i,j,k,l) = (ij| |grad_1 f12|^2 |kl)
!   F = h + J[D] - 1/2 K[D], K = K[D] over P;  lCorr(i): geminal orbital

module F12_SF2R12

use F12_CABS, only: CCABS, F12_CABS_Free, F12_DGEMM, F12_Syev, nCABST
use F12_DF, only: F12_DF_Free, F12_GSum, F12_Par, F12_Slice
use F12_RPack, only: RP_Col, RP_Copy, RP_Free, RP_Get_Blk, RP_Mask13, RP_Move, RP_RotNO, RPk_Type
use F12_Union, only: nUT
use F12_Transform, only: F12_Block, F12_Make_I2, F12_Transform_Free, F12_Use_DF
#ifdef _OPENMP
use omp_lib, only: omp_get_max_threads, omp_get_thread_num
#endif
use BLAS_wrappers, only: dgemm_
use LAPACK_wrappers, only: dgesv_
use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
use Constants, only: Zero, One, Two, Half, Quart
use Definitions, only: wp, iwp, u6

implicit none
private

real(kind=wp), parameter :: t1 = 0.375_wp, t2 = 0.125_wp

! cache of the geminal blocks (f12, f12/r12, f12^2, |grad f12|^2) between
! calls of F12_SF2R12_Driver with the same orbitals (e.g. the states of an
! XMS-CASPT2 group); only the Coulomb pass depends on the state (density)
! (CacheCABS: the CABS vectors the cached blocks were formed with; the
! CABS are recomputed for every state and may come out rotated, e.g. in a
! (near-)degenerate subspace, depending on the BLAS code path)
real(kind=wp), allocatable :: CacheCABS(:,:), CacheCI(:,:), CacheCS(:,:), CTau(:,:,:,:), CX2(:,:,:,:), CY(:,:,:,:)
type(RPk_Type) :: CR
real(kind=wp) :: CacheGamma = -One
logical(kind=iwp) :: CacheDF = .false.

! Options of the multireference F12 correction, set by the caller (CASPT2:
! keywords and run mode) and passed to F12_SF2R12_Driver
type F12_Options
  ! keyword F12Cumulant: V and B of SF-[2]_R12 with the cumulant-approximated
  ! 3-RDM as published (default: exact V = 2 <J|H Omega_J|J>, exact B)
  logical(kind=iwp) :: CumV = .false.
  ! keyword F12NOThreshold (Kong, Valeev 2011, sec. II.C): geminals generated
  ! only by the correlated internal natural orbitals with occupation > NOThr;
  ! the RDMs are kept complete (all contractions exact), only the geminal
  ! space is truncated. 0: all orbitals, no rotation
  real(kind=wp) :: NOThr = Zero
  ! more states follow with possibly the same orbitals: with NOThr > 0 the
  ! geminal blocks are then formed for all correlated orbitals and cached,
  ! and each state rotates them to its natural orbitals and drops the
  ! truncated generators; otherwise (single state) they are formed directly
  ! over the kept natural orbitals (cheaper, not cached)
  logical(kind=iwp) :: MultiState = .false.
  ! CASPT2 FOCKtype G1/G2/G3 (Andersson 1995, newfock.F90): the zeroth-order
  ! Fock operator gets the same exchange-type correction built from
  ! A = 1/2 K[D(2-D)] (active density D), with "external" = OBS secondary +
  ! CABS (1 - P_occ in the union space: invariant to OBS/CABS rotations);
  ! the last nActG internal orbitals are the active ones
  character(len=8) :: GFock = 'STANDARD'
  integer(kind=iwp) :: nActG = 0
end type F12_Options

! Data of one state kept by F12_SF2R12_Driver (Keep = .true. on input) for
! the F12 couplings between states (MS-CASPT2-F12: F12_MS_Coupling,
! CASPT2_F12_ExactB) and the exact V of the state; integrals over the
! internal orbitals of that state (J) and its RDMs
type F12_MS_Data
  ! the caller asks the driver to keep the data
  logical(kind=iwp) :: Keep = .false.
  ! dimensions: internal orbitals, OBS orbitals, OBS + CABS (index P)
  integer(kind=iwp) :: nI = 0, nOrb = 0, nP = 0
  ! V of SF-[2]_R12 of the state; complete-basis B0 term (contraction of T1)
  real(kind=wp) :: EV = Zero, EBT1 = Zero
  ! R(i,P,j,Q) = (iP|f12|jQ), pair-symmetric packed (F12_RPack)
  type(RPk_Type) :: R
  ! Goo(i,x,j,y) = (ix|jy) (x, y OBS), Gai(i,A,j,t) = (iA|jt) (A CABS,
  ! t internal): the slices of the Coulomb block used by the couplings
  real(kind=wp), allocatable :: Goo(:,:,:,:), Gai(:,:,:,:)
  ! Y(i,j,k,l) = (ij|f12/r12|kl); hA(i,A) = h_iA (internal x CABS),
  ! hI(i,j) = h_ij (internal)
  real(kind=wp), allocatable :: Y(:,:,:,:), hA(:,:), hI(:,:)
  ! RDMs of the state: D1(x,y), D2(p,q,r,s) (as G1, G2 above)
  real(kind=wp), allocatable :: D1(:,:), D2(:,:,:,:)
  ! Corr(i): orbital i generates geminals
  logical(kind=iwp), allocatable :: Corr(:)
  ! with NO truncation: U = internal NOs in the input orbitals (new
  ! a = sum_r old r U(r,a)); GW(y,A,z,w) = (yA|zw) in the input orbitals
  ! (for GW of the caller, which works in the CASPT2 orbitals)
  real(kind=wp), allocatable :: U(:,:), GW(:,:,:,:)
  ! exact <psi1|F-E0|psi1>: Fock matrix F(P,Q), complete-basis term Sc
  real(kind=wp), allocatable :: F(:,:), Sc(:,:,:,:)
  ! the complete-basis B0 pair tensor (pair-symmetrized) whose contraction
  ! with t t Gamma is EBT1: transition Gamma^{IJ} for the F12-F12
  ! couplings between states (CASPT2_F12_ExactB with I /= J)
  real(kind=wp), allocatable :: T1(:,:,:,:)
end type F12_MS_Data

public :: F12_ExactB_DD, F12_MS_Coupling, F12_MS_Data, F12_MS_Free, F12_MS_RDMs, F12_Options, F12_Sandw, F12_SF2R12_Cache_Free, &
          F12_SF2R12_Driver, F12_SF2R12_Energy, F12_Singles_MR, F12_TT, PInv_D1, Rot_Index

contains

! the four terms of the module header: EV (eq. 11), EB = B0 (eq. 12), EX
! (eq. 13, corrected), ED = Delta (eq. 14); inputs as in the header
subroutine F12_SF2R12_Energy(nI,nOrb,nP,lCorr,G1,G2,R,Goo,Gai,Y,X2,Tau,F,K,EV,EB,EX,ED,EBT1,Sc,TB1)

  integer(kind=iwp), intent(in) :: nI, nOrb, nP
  logical(kind=iwp), intent(in) :: lCorr(nI)
  real(kind=wp), intent(in) :: G1(nI,nI), G2(nI,nI,nI,nI), Goo(nI,nOrb,nI,nOrb), Gai(nI,max(nP-nOrb,1),nI,nI), Y(nI,nI,nI,nI), &
                               X2(nI,nI,nI,nP), Tau(nI,nI,nI,nI), F(nP,nP), K(nP,nP)
  ! Coulomb integrals: only the blocks used, Goo = (p x|q y) (x, y OBS) and
  ! Gai = (p A|q t) (A CABS, t internal); (CABS,CABS) and (OBS,CABS) are
  ! never needed (memory nI^2 (nOrb^2 + nA nI) instead of nI^2 nP^2)
  ! R: the f12 block (p P|f12|q Q), pair-symmetric packed (F12_RPack)
  type(RPk_Type), intent(in) :: R
  real(kind=wp), intent(out) :: EV, EB, EX, ED
  ! optional, for the exact <psi1|F-E0|psi1> (CASPT2_F12_ExactB): the
  ! complete-basis term of B0 contracted with t t Gamma, and the complete
  ! Sc(p',q',p,q) = sum t^{p'q'}_{r's'} t^{pq}_{rs} <r's'|f12^2|rs>
  ! optional: the pair tensor of EBT1 (EBT1 = F12_TT(nI,lCorr,TB1,G2))
  real(kind=wp), intent(out), optional :: EBT1, Sc(nI,nI,nI,nI), TB1(nI,nI,nI,nI)
  integer(kind=iwp) :: a, i, iT, kap, MaxMemD, nA, nO, nThr, nY, nYb, nYc, p, q, r_, s, t_, u, v, w, x, y0, y1, y_, yHi, yLo
  real(kind=wp) :: EDb, EDv(1), Sm, Xb(nI,nI)
  real(kind=wp), allocatable :: Am(:,:,:,:), Bm(:,:,:,:), Cs(:,:,:,:), Eye(:,:), GF2(:,:,:,:), M2(:,:), RF(:,:,:,:), T(:,:,:,:), &
                                Ta(:,:), Tb(:,:), Tc(:,:), W4(:,:,:,:)

  nO = nOrb
  nA = nP-nOrb
  call mma_allocate(Eye,nP,nP,label='Eye')
  Eye(:,:) = Zero
  do i=1,nP
    Eye(i,i) = One
  end do
  call mma_allocate(T,nI,nI,nI,nI,label='T')

  ! ---- V (eq. 11): T(x,y,r,s) = Vb
  do s=1,nI
    do r_=1,nI
      do y_=1,nI
        do x=1,nI
          T(x,y_,r_,s) = Y(x,r_,y_,s)
        end do
      end do
    end do
  end do
  call GenC(1,nO,1,nO,Eye,1,nO,1,nO,Eye,-One,T,size(Goo,kind=iwp)/max(nI,1),Goo,nOrb,0,0)
  ! - g^{a t}_{xy} Gamma^u_t r^{rs}_{a u}: electron 2 t -> u with Gamma(u,t)
  call mma_allocate(M2,nP,nP,label='M2')
  M2(:,:) = Zero
  M2(1:nI,1:nI) = transpose(G1)
  call GenC(nO+1,nP,nO+1,nP,Eye,1,nI,1,nI,M2,-One,T,size(Gai,kind=iwp)/max(nI,1),Gai,max(nA,1),nO,0)
  EV = Zero
  do s=1,nI
    do r_=1,nI
      if (.not. (lCorr(r_) .and. lCorr(s))) cycle
      do y_=1,nI
        do x=1,nI
          EV = EV+(t1*G2(x,y_,r_,s)+t2*G2(x,y_,s,r_))*T(x,y_,r_,s)
        end do
      end do
    end do
  end do

  ! ---- B0 (eq. 12): T(p,q,t,u)
  ! complete-basis term
  T(:,:,:,:) = Zero
  call Gen(1,nP,1,nP,Eye,1,nP,1,nP,K,-Half,T)
  do u=1,nI
    do t_=1,nI
      do q=1,nI
        do p=1,nI
          Sm = Half*Tau(p,t_,q,u)
          do kap=1,nP
            Sm = Sm+X2(p,t_,q,kap)*(Half*K(kap,u)+F(kap,u))
          end do
          T(p,q,t_,u) = T(p,q,t_,u)+Sm
        end do
      end do
    end do
  end do
  call Sym_Pairs(T)
  if (present(EBT1)) EBT1 = F12_TT(nI,lCorr,T,G2)
  if (present(TB1)) TB1(:,:,:,:) = T(:,:,:,:)
  ! OBS-pair projector, electron 2: - r^{zy}_{pq} f^x_y r^{tu}_{zx}
  call Gen(1,nO,1,nO,Eye,1,nO,1,nO,F,-One,T)
  ! - r^{yx}_{pq} f^{a}_x r^{ut}_{a y}   (= electron 2: x in OBS -> a in CABS)
  call Gen(1,nO,1,nO,Eye,1,nO,nO+1,nP,F,-One,T)
  ! - r^{a y}_{pq} f^x_{a} r^{tu}_{x y}  (electron 1: a in CABS -> x in OBS)
  call Gen(nO+1,nP,1,nO,F,1,nO,1,nO,Eye,-One,T)
  ! - 1/2 r^{b y}_{pq} Gamma^x_y f^{a}_{b} r^{tu}_{a x}
  call Gen(nO+1,nP,nO+1,nP,F,1,nI,1,nI,M2,-Half,T)
  ! - 1/2 r^{a y}_{pq} Gamma^x_y f^kap_x r^{tu}_{a kap}: electron 2 y -> kap with sum_x Gamma(x,y) F(x,kap)
  call mma_allocate(GF2,nP,nP,1,1,label='GF2')
  GF2(:,:,1,1) = Zero
  do kap=1,nP
    do y_=1,nI
      GF2(y_,kap,1,1) = sum(G1(1:nI,y_)*F(1:nI,kap))
    end do
  end do
  call Gen(nO+1,nP,nO+1,nP,Eye,1,nI,1,nP,GF2(:,:,1,1),-Half,T)
  call mma_deallocate(GF2)
  EB = F12_TT(nI,lCorr,T,G2)

  ! ---- X (eq. 13, both orders of the internal-CABS pairs)
  do u=1,nI
    do t_=1,nI
      do q=1,nI
        do p=1,nI
          T(p,q,t_,u) = X2(p,t_,q,u)
        end do
      end do
    end do
  end do
  if (present(Sc)) then
    Sc(:,:,:,:) = Zero
    do u=1,nI
      do t_=1,nI
        if (.not. (lCorr(t_) .and. lCorr(u))) cycle
        do q=1,nI
          do p=1,nI
            if (.not. (lCorr(p) .and. lCorr(q))) cycle
            Sc(p,q,t_,u) = t1*(t1*T(p,q,t_,u)+t2*T(p,q,u,t_))+t2*(t1*T(q,p,t_,u)+t2*T(q,p,u,t_))
          end do
        end do
      end do
    end do
  end if
  call Gen(1,nO,1,nO,Eye,1,nO,1,nO,Eye,-One,T)
  call Gen(1,nI,1,nI,M2,nO+1,nP,nO+1,nP,Eye,-Half,T)
  call Gen(nO+1,nP,nO+1,nP,Eye,1,nI,1,nI,M2,-Half,T)
  ! Gamma^{rs}_{vx} f^x_w
  call mma_allocate(W4,nI,nI,nI,nI,label='W4')
  do w=1,nI
    do v=1,nI
      do s=1,nI
        do r_=1,nI
          W4(r_,s,v,w) = sum(G2(r_,s,v,1:nI)*F(1:nI,w))
        end do
      end do
    end do
  end do
  ! the bracket is symmetric in (pq)<->(tu) here, so T(p,q,t,u) = Xb(t,u,p,q)
  EX = -F12_TT(nI,lCorr,T,W4)
  call mma_deallocate(W4)
  call mma_deallocate(M2)

  ! ---- Delta (eq. 14)
  call mma_allocate(RF,nI,nA,nI,nI,label='RF')       ! RF(t,a,u,x) = sum_kap R(t,a,u,kap) F(kap,x)
  ! RF(t,a,u,x) = sum_kap R(t,A,u,kap) F(kap,x) = sum_kap R(u,kap,t,A) F(kap,x):
  ! per CABS orbital A the column slab R(:,:,:,A) (u,kap,t) and one DGEMM per t
  nThr = 1
# ifdef _OPENMP
  nThr = omp_get_max_threads()
# endif
  if (nA > 0) then
    call mma_allocate(Cs,nI,nP,nI,nThr,label='Cs')
    call mma_allocate(Tb,nI,nI*nThr,label='Tb')
!$omp parallel do default(shared) private(a,i,iT) schedule(dynamic)
    do a=1,nA
      iT = 1
#     ifdef _OPENMP
      iT = omp_get_thread_num()+1
#     endif
      call RP_Col(R,nO+a,Cs(:,:,:,iT))
      do i=1,nI
        call dgemm_('N','N',nI,nI,nP,One,Cs(1,1,i,iT),nI,F,nP,Zero,Tb(1,1+nI*(iT-1)),nI)
        RF(i,a,:,:) = Tb(:,1+nI*(iT-1):nI*iT)
      end do
    end do
!$omp end parallel do
    call mma_deallocate(Tb)
    call mma_deallocate(Cs)
  end if
  call mma_allocate(Am,nI,nI,nA,nI,label='Am')
  call mma_allocate(Bm,nI,nI,nA,nI,label='Bm')
  Am(:,:,:,:) = Zero
  Bm(:,:,:,:) = Zero
!$omp parallel do collapse(2) default(shared) private(x,a,v,w,Xb) schedule(static)
  do x=1,nI
    do a=1,nA
      ! Xb(v,w) = R(v,A,w,x)
      call RP_Get_Blk(R,nO+a,x,Xb)
      do w=1,nI
        do v=1,nI
          if (.not. (lCorr(v) .and. lCorr(w))) cycle
          Am(v,w,a,x) = t1*RF(v,a,w,x)+t2*RF(w,a,v,x)
          Bm(v,w,a,x) = t1*Xb(v,w)+t2*Xb(w,v)
        end do
      end do
    end do
  end do
!$omp end parallel do
  call mma_deallocate(RF)
  ! AB(v,w,x,r,s,y) = sum_a Am(v,w,a,x) Bm(r,s,a,y); parallel: share of y,
  ! in batches of y (memory nI^5 per y), contracted directly from the DGEMM
  call F12_Slice(nI,yLo,yHi)
  nY = max(0,yHi-yLo+1)
  call mma_allocate(Ta,nI*nI*nI,nA,label='Amp')
  ! Ta((v,w,x),a) = Am(v,w,a,x), copied column by column (no temporaries)
  do a=1,nA
    do x=1,nI
      do w=1,nI
        Ta(nI*(w-1)+nI*nI*(x-1)+1:nI*w+nI*nI*(x-1),a) = Am(:,w,a,x)
      end do
    end do
  end do
  call mma_maxDBLE(MaxMemD)
  nYc = max(1,min(max(nY,1),(MaxMemD/2)/max(1,nI**5+nI*nI*nA)))
  ED = Zero
  do y0=yLo,yHi,nYc
    y1 = min(yHi,y0+nYc-1)
    nYb = y1-y0+1
    call mma_allocate(Tb,nI*nI*nYb,nA,label='Bmp')
    ! Tb((r,s,y),a) = Bm(r,s,a,y), y = y0..y1
    do a=1,nA
      do y_=y0,y1
        do s=1,nI
          Tb(nI*(s-1)+nI*nI*(y_-y0)+1:nI*s+nI*nI*(y_-y0),a) = Bm(:,s,a,y_)
        end do
      end do
    end do
    call mma_allocate(Tc,nI**3,nI*nI*nYb,label='Tc')
    call F12_DGEMM('N','T',Ta,Tb,Tc)
    call mma_deallocate(Tb)
    EDb = Zero
!$omp parallel do collapse(2) default(shared) private(y_,x,w,v,s,r_) reduction(+:EDb) schedule(static)
    do y_=y0,y1
      do x=1,nI
        do w=1,nI
          do v=1,nI
            do s=1,nI
              do r_=1,nI
                EDb = EDb-Tc(v+nI*(w-1+nI*(x-1)),r_+nI*(s-1+nI*(y_-y0)))*Mterm(r_,s,v,w,x,y_)
              end do
            end do
          end do
        end do
      end do
    end do
!$omp end parallel do
    ED = ED+EDb
    call mma_deallocate(Tc)
  end do
  call mma_deallocate(Ta)
  call mma_deallocate(Am)
  call mma_deallocate(Bm)
  if (F12_Par()) then
    EDv(1) = ED
    call F12_GSum(EDv,1)
    ED = EDv(1)
  end if

  call mma_deallocate(T)
  call mma_deallocate(Eye)

  contains

  ! RDM combination of eq. 14
  function Mterm(r,s,v,w,x,y) result(M)
    real(kind=wp) :: M
    integer(kind=iwp), intent(in) :: r, s, v, w, x, y
    M = G1(s,v)*(-Half*G2(x,r,w,y)+Half*G1(x,w)*G1(r,y)-Half*G1(r,w)*G1(x,y)) &
        +G1(s,w)*(-Half*G2(x,r,y,v)+G1(r,v)*G1(x,y)-Quart*G1(r,y)*G1(x,v)) &
        +G1(r,v)*(G2(x,s,w,y)-G1(s,y)*G1(x,w)) &
        +G1(r,w)*(-Half*G2(x,s,v,y)+Half*G1(s,y)*G1(x,v))
  end function Mterm

  ! B(p,q,t,u) <- (B(p,q,t,u)+B(t,u,p,q))/2
  subroutine Sym_Pairs(B)
    real(kind=wp), intent(inout) :: B(nI,nI,nI,nI)
    integer(kind=iwp) :: pp, qq, tt_, uu
    real(kind=wp) :: Sym
    do uu=1,nI
      do tt_=1,nI
        do qq=1,nI
          do pp=1,nI
            if ((tt_-1)*nI+uu < (pp-1)*nI+qq) cycle
            Sym = Half*(B(pp,qq,tt_,uu)+B(tt_,uu,pp,qq))
            B(pp,qq,tt_,uu) = Sym
            B(tt_,uu,pp,qq) = Sym
          end do
        end do
      end do
    end do
  end subroutine Sym_Pairs

  ! T(p,q,t,u) += Fac sum L(p,P,q,Q) M1(P,P') M2(Q,Q') R(t,P',u,Q') with L = R
  ! (both pair symmetric): if only M1 is a large non-unit transformation the
  ! electrons are swapped (T(p,q,t,u) = T'(q,p,u,t) with M1 <-> M2), so that
  ! the left operand is never needed in long column slabs
  subroutine Gen(a1,b1,c1,d1,M1,a2,b2,c2,d2,M2x,Fac,Tx)
    integer(kind=iwp), intent(in) :: a1, b1, c1, d1, a2, b2, c2, d2
    real(kind=wp), intent(in) :: M1(nP,nP), M2x(nP,nP), Fac
    real(kind=wp), intent(inout) :: Tx(nI,nI,nI,nI)
    integer(kind=iwp) :: pp, qq, tt_, uu
    ! NoLf: no full L block (L = R, packed)
    real(kind=wp) :: NoLf(nI,0)
    logical(kind=iwp) :: Sw
    real(kind=wp), allocatable :: Tw(:,:,:,:)
    Sw = (.not. IsEye(M1,a1,b1,c1,d1)) .and. (b1-a1+1 > nI) .and. (IsEye(M2x,a2,b2,c2,d2) .or. (b2-a2+1 <= nI))
    if (.not. Sw) then
      call GenC(a1,b1,c1,d1,M1,a2,b2,c2,d2,M2x,Fac,Tx,0,NoLf,0,0,0)
    else
      call mma_allocate(Tw,nI,nI,nI,nI,label='Tw')
      Tw(:,:,:,:) = Zero
      call GenC(a2,b2,c2,d2,M2x,a1,b1,c1,d1,M1,Fac,Tw,0,NoLf,0,0,0)
      do uu=1,nI
        do tt_=1,nI
          do qq=1,nI
            do pp=1,nI
              Tx(pp,qq,tt_,uu) = Tx(pp,qq,tt_,uu)+Tw(qq,pp,uu,tt_)
            end do
          end do
        end do
      end do
      call mma_deallocate(Tw)
    end if
  end subroutine Gen

  ! Tx(p,q,t,u) += Fac sum_{PQ,P'Q'} L(p,P,q,Q) M1(P,P') M2x(Q,Q') R(t,P',u,Q')
  ! (P = a1..b1 -> P' = c1..d1, Q = a2..b2 -> Q' = c2..d2); L = R (packed)
  ! (nLf = 0, Lf empty) or a full block Lf(nI,nL2,nI,n4) (nLf = nL2 nI n4
  ! columns) holding the orbitals o2+1..o2+nL2
  ! (index 2) and o4+1.. (index 4). The sum over P' runs in batches
  ! of kc (memory ~ 3 nI^2 nP kc); the operands are assembled from nI x nI
  ! blocks (threaded); M1 is applied to column slabs of L
  subroutine GenC(a1,b1,c1,d1,M1,a2,b2,c2,d2,M2x,Fac,Tx,nLf,Lf,nL2,o2,o4)
    integer(kind=iwp), intent(in) :: a1, b1, c1, d1, a2, b2, c2, d2, nLf, nL2, o2, o4
    real(kind=wp), intent(in) :: M1(nP,nP), M2x(nP,nP), Fac, Lf(nI,nLf)
    real(kind=wp), intent(inout) :: Tx(nI,nI,nI,nI)
    integer(kind=iwp) :: e1, hi, i2, ii, iq_, j, k0, k2, kc, l1, l2, lo, m1_, m2_, MaxMem, mL2, n1, n2, nk, nQu, oo2, oo4, qA, qB
    logical(kind=iwp) :: Eye1, Eye2, Full, Share, SymT
    real(kind=wp), allocatable :: H2(:,:), Hb(:,:), Lb(:,:), Ls(:,:,:), Pm(:,:), Rb(:,:), Rf(:,:,:), Tb(:,:)
    m1_ = b1-a1+1
    m2_ = b2-a2+1
    l1 = d1-c1+1
    l2 = d2-c2+1
    if ((m1_ <= 0) .or. (m2_ <= 0) .or. (l1 <= 0) .or. (l2 <= 0)) return
    Full = (nLf > 0)
    oo2 = 0
    oo4 = 0
    mL2 = nP
    if (Full) then
      oo2 = o2
      oo4 = o4
      mL2 = nL2
    end if
    ii = nI*nI
    Eye1 = IsEye(M1,a1,b1,c1,d1)
    Eye2 = IsEye(M2x,a2,b2,c2,d2)
    ! Share: L = R with M1 = 1 on the same P range: one assembled buffer
    ! Rf((t,u),P',Q) over the union of the Q ranges gives both operands
    ! (H2 = Rf(:,:,a2:b2), Rb = Rf(:,:,c2:d2)); SymT: the result is
    ! symmetric in (pq) <-> (tu) (L = R, equal ranges, symmetric M1, M2):
    ! only the upper tiles of Tb
    Share = (.not. Full) .and. Eye1 .and. (a1 == c1)
    SymT = (.not. Full) .and. (a1 == c1) .and. (b1 == d1) .and. (a2 == c2) .and. (b2 == d2)
    if (SymT) SymT = IsSym(M1,a1,b1) .and. IsSym(M2x,a2,b2)
    qA = min(a2,c2)
    qB = max(b2,d2)
    nQu = qB-qA+1
    call F12_Slice(l1,lo,hi)
    call mma_allocate(Tb,ii,ii,label='Tb')
    Tb(:,:) = Zero
    call mma_maxDBLE(MaxMem)
    if (Share) then
      ! per P': Rf (ii nQu) + Pm (ii l2)
      kc = max(1,min(hi-lo+1,(MaxMem/2)/max(1,ii*(nQu+l2))))
    else
      ! per P': Hb + H2 (2 ii m2), then Pm + Lb + Rb (3 ii l2)
      kc = max(1,min(hi-lo+1,(MaxMem/2)/max(1,ii*max(2*m2_,3*l2))))
    end if
    if ((.not. Full) .and. (.not. Eye1)) call mma_allocate(Ls,nI,m1_,nI,label='Ls')
    do k0=lo,hi,kc
      nk = min(kc,hi-k0+1)
      e1 = c1+k0-1   ! batch of P': e1..e1+nk-1
      if (Share) then
        ! Rf((t,u),P',Q) = R(t,P',u,Q), Q = qA..qB
        call mma_allocate(Rf,ii,nk,nQu,label='Rf')
!$omp parallel do collapse(2) private(iq_,i2) schedule(static)
        do iq_=1,nQu
          do i2=1,nk
            ! the nI x nI block straight into the (contiguous) column
            call RP_Get_Blk(R,e1+i2-1,qA+iq_-1,Rf(:,i2,iq_))
          end do
        end do
!$omp end parallel do
        if (Eye2) then
          ! Lb = Rf(:,:,a2:b2) as an ii x (nk m2) matrix (m2 = l2)
          call Tb_Add(Rf(1,1,a2-qA+1),Rf(1,1,c2-qA+1),nk*l2,ii,SymT,Tb)
        else
          ! Pm((t,u,P'),Q') = sum_Q Rf((t,u,P'),Q) M2x(Q,Q'), used as Lb
          call mma_allocate(Pm,ii*nk,l2,label='Pm')
          call dgemm_('N','N',ii*nk,l2,m2_,One,Rf(1,1,a2-qA+1),ii*nk,M2x(a2,c2),nP,Zero,Pm,ii*nk)
          call Tb_Add(Pm,Rf(1,1,c2-qA+1),nk*l2,ii,SymT,Tb)
          call mma_deallocate(Pm)
        end if
        call mma_deallocate(Rf)
        cycle
      end if
      ! Hb((p,q,Q),P') = sum_P L(p,P,q,Q) M1(P,P')
      call mma_allocate(Hb,ii*m2_,nk,label='Hb')
      if (Eye1 .and. Full) then
!$omp parallel do collapse(2) private(n1,n2,j) schedule(static)
        do n1=1,nk
          do n2=1,m2_
            do j=1,nI
              Hb((n2-1)*ii+(j-1)*nI+1:(n2-1)*ii+j*nI,n1) = Lf(:,a1-oo2+k0+n1-2+mL2*(j-1+nI*(a2-oo4+n2-2)))
            end do
          end do
        end do
!$omp end parallel do
      else if (Eye1) then
!$omp parallel do collapse(2) private(n1,n2) schedule(static)
        do n1=1,nk
          do n2=1,m2_
            call RP_Get_Blk(R,a1+k0+n1-2,a2+n2-1,Hb((n2-1)*ii+1:n2*ii,n1))
          end do
        end do
!$omp end parallel do
      else if (Full) then
        ! Lf(:,a1:b1,j,Q) is a contiguous nI x m1 matrix
!$omp parallel do collapse(2) private(n2,j) schedule(static)
        do n2=1,m2_
          do j=1,nI
            call dgemm_('N','N',nI,nk,m1_,One,Lf(1,a1-oo2+mL2*(j-1+nI*(a2-oo4+n2-2))),nI,M1(a1,e1),nP,Zero, &
                        Hb((n2-1)*ii+(j-1)*nI+1,1),ii*m2_)
          end do
        end do
!$omp end parallel do
      else
        ! column slab L(:,a1:b1,:,Q) of the packed block, per Q
        do n2=1,m2_
          call RP_Col(R,a2+n2-1,Ls,a1,b1)
!$omp parallel do private(j) schedule(static)
          do j=1,nI
            call dgemm_('N','N',nI,nk,m1_,One,Ls(1,1,j),nI,M1(a1,e1),nP,Zero,Hb((n2-1)*ii+(j-1)*nI+1,1),ii*m2_)
          end do
!$omp end parallel do
        end do
      end if
      ! H2((p,q,P'),Q) = Hb((p,q,Q),P')
      call mma_allocate(H2,ii*nk,m2_,label='H2')
!$omp parallel do collapse(2) private(n2,i2) schedule(static)
      do n2=1,m2_
        do i2=1,nk
          H2((i2-1)*ii+1:i2*ii,n2) = Hb((n2-1)*ii+1:n2*ii,i2)
        end do
      end do
!$omp end parallel do
      call mma_deallocate(Hb)
      ! Pm((p,q,P'),Q') = sum_Q H2((p,q,P'),Q) M2x(Q,Q') (no copy for M2x = 1)
      if (.not. Eye2) then
        call mma_allocate(Pm,ii*nk,l2,label='Pm')
        call dgemm_('N','N',ii*nk,l2,m2_,One,H2,ii*nk,M2x(a2,c2),nP,Zero,Pm,ii*nk)
        call mma_deallocate(H2)
      end if
      call mma_allocate(Lb,ii,nk*l2,label='Lb')
      call mma_allocate(Rb,ii,nk*l2,label='Rb')
!$omp parallel do collapse(2) private(k2,i2) schedule(static)
      do k2=1,l2
        do i2=1,nk
          if (Eye2) then
            Lb(:,(k2-1)*nk+i2) = H2((i2-1)*ii+1:i2*ii,k2)
          else
            Lb(:,(k2-1)*nk+i2) = Pm((i2-1)*ii+1:i2*ii,k2)
          end if
          ! Rb((t,u),(P',Q')) = R(t,P',u,Q')
          call RP_Get_Blk(R,e1+i2-1,c2+k2-1,Rb(:,(k2-1)*nk+i2))
        end do
      end do
!$omp end parallel do
      call mma_deallocate(Pm,safe='*')
      call mma_deallocate(H2,safe='*')
      call Tb_Add(Lb,Rb,nk*l2,ii,SymT,Tb)
      call mma_deallocate(Lb)
      call mma_deallocate(Rb)
    end do
    call mma_deallocate(Ls,safe='*')
    if (SymT) call Sym_Tiles(Tb,ii)
    if (F12_Par()) call F12_GSum(Tb,ii*ii)
    Tx(:,:,:,:) = Tx(:,:,:,:)+Fac*reshape(Tb,[nI,nI,nI,nI])
    call mma_deallocate(Tb)
  end subroutine GenC

  ! Tbx += Lx Rx^T (kk columns); Sy: the result is symmetric, upper tiles only
  subroutine Tb_Add(Lx,Rx,kk,ld,Sy,Tbx)
    integer(kind=iwp), intent(in) :: kk, ld
    real(kind=wp), intent(in) :: Lx(ld,kk), Rx(ld,kk)
    logical(kind=iwp), intent(in) :: Sy
    real(kind=wp), intent(inout) :: Tbx(ld,ld)
    integer(kind=iwp) :: i0, j0, mi_, mj_
    integer(kind=iwp), parameter :: nTl = 128
    if (.not. Sy) then
      call dgemm_('N','T',ld,ld,kk,One,Lx,ld,Rx,ld,One,Tbx,ld)
      return
    end if
    do j0=1,ld,nTl
      mj_ = min(nTl,ld-j0+1)
      do i0=1,j0,nTl
        mi_ = min(nTl,ld-i0+1)
        call dgemm_('N','T',mi_,mj_,kk,One,Lx(i0,1),ld,Rx(j0,1),ld,One,Tbx(i0,j0),ld)
      end do
    end do
  end subroutine Tb_Add

  ! lower tiles of a symmetric matrix from the upper ones (tiles of 128)
  subroutine Sym_Tiles(A,n)
    integer(kind=iwp), intent(in) :: n
    real(kind=wp), intent(inout) :: A(n,n)
    integer(kind=iwp) :: i_, j_
    do j_=1,n
      do i_=j_+1,n
        if ((i_-1)/128 == (j_-1)/128) cycle
        A(i_,j_) = A(j_,i_)
      end do
    end do
  end subroutine Sym_Tiles

  ! is M(a:b,a:b) symmetric?
  function IsSym(M,a,b) result(Yes)
    logical(kind=iwp) :: Yes
    real(kind=wp), intent(in) :: M(nP,nP)
    integer(kind=iwp), intent(in) :: a, b
    integer(kind=iwp) :: ii_, jj_
    Yes = .true.
    do jj_=a,b
      do ii_=jj_+1,b
        if (M(ii_,jj_) /= M(jj_,ii_)) then
          Yes = .false.
          return
        end if
      end do
    end do
  end function IsSym

  ! is M(a:b,c:d) the unit matrix?
  function IsEye(M,a,b,c,d) result(Yes)
    logical(kind=iwp) :: Yes
    real(kind=wp), intent(in) :: M(nP,nP)
    integer(kind=iwp), intent(in) :: a, b, c, d
    integer(kind=iwp) :: ii_, jj_
    Yes = (b-a == d-c)
    if (.not. Yes) return
    do jj_=0,d-c
      do ii_=0,b-a
        if (M(a+ii_,c+jj_) /= merge(One,Zero,ii_ == jj_)) then
          Yes = .false.
          return
        end if
      end do
    end do
  end function IsEye

end subroutine F12_SF2R12_Energy

! E = sum_rsvw D(r,s,v,w) sum_pq t^{pq}_{rs} sum_tu t^{vw}_{tu} B(p,q,t,u)
! with the SP amplitudes t^{pq}_{rs} = t1 delta_pr delta_qs + t2 delta_ps delta_qr
! (geminal pairs r, s and v, w with lCorr only): the contraction of a
! pair tensor B with t t D in SF-[2]_R12 (B, X terms) and the exact B
function F12_TT(nI,lCorr,B,D) result(E)
  real(kind=wp) :: E
  integer(kind=iwp), intent(in) :: nI
  logical(kind=iwp), intent(in) :: lCorr(nI)
  real(kind=wp), intent(in) :: B(nI,nI,nI,nI), D(nI,nI,nI,nI)
  integer(kind=iwp) :: rr, ss, vv, ww
  real(kind=wp) :: Z
  E = Zero
  do ww=1,nI
    do vv=1,nI
      if (.not. (lCorr(vv) .and. lCorr(ww))) cycle
      do ss=1,nI
        do rr=1,nI
          if (.not. (lCorr(rr) .and. lCorr(ss))) cycle
          Z = t1*(t1*B(rr,ss,vv,ww)+t2*B(ss,rr,vv,ww))+t2*(t1*B(rr,ss,ww,vv)+t2*B(ss,rr,ww,vv))
          E = E+D(rr,ss,vv,ww)*Z
        end do
      end do
    end do
  end do
end function F12_TT

! Complete SF-[2]_R12 correction for a reference given by its internal
! orbitals CI_ (union AO basis, F12_Union_Init(.true.) done by the caller),
! the other OBS orbitals CS_ and the RDMs D1, D2 over the internal orbitals.
! Computes the union one-electron integrals, the CABS, all integral blocks
! (exact or density fitted, F12_Use_DF) and the energy terms; Eel returns
! sum D h + 1/2 sum Gamma g (the electronic reference energy, a check).
subroutine F12_SF2R12_Driver(Opt,MS,nI,CIin,nS,CSin,lCorr,D1in,D2in,Gamma,EV,EB,EX,ED,Eel,nCABS_out,ES,Dress,DressS,DFockU,FObs)

  use F12_OneEl_Mod, only: F12_Union_OneEl_CABS

# include "f12_geminal_blocks_interface.fh"

  ! Opt: options (F12_Options); MS: on input MS%Keep, on output the data of
  ! this state if MS%Keep (F12_MS_Data, previous contents released)
  type(F12_Options), intent(in) :: Opt
  type(F12_MS_Data), intent(inout) :: MS
  integer(kind=iwp), intent(in) :: nI, nS
  real(kind=wp), intent(in) :: CIin(nUT,nI), CSin(nUT,nS), D1in(nI,nI), D2in(nI,nI,nI,nI), Gamma
  logical(kind=iwp), intent(in) :: lCorr(nI)
  real(kind=wp), intent(out) :: EV, EB, EX, ED, Eel, ES
  integer(kind=iwp), intent(out) :: nCABS_out
  ! optional: CASPT2-F12 coupling, P_OBS F Omega|0> as an effective operator
  !   1/2 sum Dress(r,x,i,j) E^{rx}_{ij} - sum DressS(r,i) E_ri,
  !   Dress(r,x,i,j) = sum_A [f_rA Fg^{ij}_{Ax} + Fg^{ij}_{rA} f_xA],
  !   Fg^{ij}_{mu nu} = 3/8 <mu nu|f12|ij> + 1/8 <mu nu|f12|ji>,
  !   DressS(r,i) = sum_A f_rA c_Ai, c_Ai = sum_{pqkj} Fg^{pq}_{Ak} (D1^-1)_ij D2(j,k,p,q)
  ! (Q_S singles part of Omega); r, x over all OBS orbitals (CIin, then
  ! CSin), i, j over CIin, A over the CABS
  ! FObs: the Fock matrix over the OBS orbitals (CIin, CSin), a check
  real(kind=wp), intent(out), optional :: Dress(nI+nS,nI+nS,nI,nI), DressS(nI+nS,nI), FObs(nI+nS,nI+nS)
  ! optional: one-particle density (union AO basis) of the zeroth-order
  ! Fock operator f = h + J[D] - 1/2 K[D] if it differs from the state
  ! density D1 (e.g. the state-averaged density of XMS-CASPT2); projected
  ! onto the internal orbitals
  real(kind=wp), intent(in), optional :: DFockU(nUT,nUT)
  integer(kind=iwp) :: i, j, k, l, nOrb, nP
  ! NoU(0,0): no NO rotation (F12_Keep_MS)
  real(kind=wp) :: EBT1L, LamMin, NoU(0,0), SigMax, SigMin, TCpuD, TimD(0:3)
  logical(kind=iwp) :: DoNO, FullNO, Hit, Store, UseCache
  character(len=8) :: EnvC
  type(RPk_Type) :: Rp
  real(kind=wp), allocatable :: CI_(:,:), CP(:,:), CPno(:,:), CS_(:,:), D1(:,:), D1F(:,:), D2(:,:,:,:), dFG(:,:), Eye(:,:), &
                                FJ(:,:), FK(:,:), FP(:,:), FU(:,:), Gai(:,:,:,:), Goo(:,:,:,:), GWin(:,:,:,:), hI(:,:), KP(:,:), &
                                ScL(:,:,:,:), SU(:,:), T1L(:,:,:,:), Tau(:,:,:,:), Tm(:,:), Tm2(:,:), TU(:,:), U(:,:), Uno(:,:), &
                                UnoT(:,:), Us(:,:), VU(:,:), X2(:,:,:,:), Y(:,:,:,:)
  logical(kind=iwp), allocatable :: lCorrT(:)

  ! wall times: TimD(1) CABS, integral passes, blocks; (2) SF-[2]_R12 energy; (3) dressing
  call CWTime(TCpuD,TimD(0))
  call F12_Union_OneEl_CABS(SU,TU,VU,SigMin,SigMax,LamMin)
  nCABS_out = nCABST
  nOrb = nI+nS
  nP = nOrb+nCABST

  ! orbitals and RDMs used below: the input ones, or - if the geminal
  ! blocks of a previous call are cached and the orbital spaces are the
  ! same up to rotations within the frozen, the correlated internal and
  ! the other OBS orbitals - the cached orbitals with the RDMs rotated to
  ! them (SF-[2]_R12 and [2]_S are invariant under these rotations)
  call mma_allocate(CI_,nUT,nI,label='CI_')
  call mma_allocate(CS_,nUT,max(nS,1),label='CS_')
  call mma_allocate(D1,nI,nI,label='D1')
  call mma_allocate(D2,nI,nI,nI,nI,label='D2')
  CI_(:,:) = CIin(:,:)
  CS_(:,:) = Zero
  if (nS > 0) CS_(:,1:nS) = CSin(:,:)
  D1(:,:) = D1in(:,:)
  D2(:,:,:,:) = D2in(:,:,:,:)
  call get_environment_variable('MOLCAS_F12_NOCACHE',EnvC)
  UseCache = EnvC(1:1) /= '1'
  ! NO truncation: full blocks (all correlated orbitals, cached) rotated to
  ! the NOs of this state and truncated if they are cached already or more
  ! states follow (FullNO); otherwise formed directly over the kept NOs of
  ! this state (cheaper, not stored)
  DoNO = Opt%NOThr > Zero
  Hit = .false.
  if (UseCache .and. allocated(CacheCI) .and. allocated(CR%Pk)) then
    Hit = (size(CacheCI,2,kind=iwp) == nI) .and. (size(CacheCS,2,kind=iwp) == max(nS,1)) .and. (CR%nP == nP) .and. &
          (Gamma == CacheGamma) .and. (CacheDF .eqv. F12_Use_DF) .and. (size(CacheCABS,2,kind=iwp) == max(nCABST,1))
    ! the dressing is needed in the input orbital basis: exact hits only
    if (Hit .and. present(Dress)) then
      Hit = all(CacheCI(:,:) == CIin(:,:))
      if (Hit .and. (nS > 0)) Hit = all(CacheCS(:,1:nS) == CSin(:,:))
    end if
    if (Hit) then
      call mma_allocate(U,nI,nI,label='U')
      call mma_allocate(Tm,nUT,nI,label='Tm')
      call F12_DGEMM('N','N',SU,CIin,Tm)
      call F12_DGEMM('T','N',CacheCI,Tm,U)
      call mma_deallocate(Tm)
      Hit = F12_Is_Orth(U,nI)
      do j=1,nI
        do i=1,nI
          if ((lCorr(i) .neqv. lCorr(j)) .and. (abs(U(i,j)) > 1.0e-8_wp)) Hit = .false.
        end do
      end do
      if (Hit .and. (nS > 0)) then
        call mma_allocate(Us,nS,nS,label='Us')
        call mma_allocate(Tm,nUT,nS,label='Tm')
        call F12_DGEMM('N','N',SU,CSin,Tm)
        call F12_DGEMM('T','N',CacheCS(:,1:nS),Tm,Us)
        call mma_deallocate(Tm)
        Hit = F12_Is_Orth(Us,nS)
        call mma_deallocate(Us)
      end if
      if (Hit) then
        CI_(:,:) = CacheCI(:,:)
        CS_(:,:) = CacheCS(:,:)
        ! the cached blocks are in the cached CABS basis
        if (nCABST > 0) CCABS(:,1:nCABST) = CacheCABS(:,1:nCABST)
        ! D_old = U D_new U^T (all four indices for D2)
        call mma_allocate(Tm,nI,nI,label='Tm')
        call F12_DGEMM('N','N',U,D1in,Tm)
        call F12_DGEMM('N','T',Tm,U,D1)
        call mma_deallocate(Tm)
        call F12_Rot4(nI,D2in,U,D2)
      end if
      call mma_deallocate(U)
    end if
  end if
  FullNO = DoNO .and. UseCache .and. (Hit .or. Opt%MultiState)
  ! store only if a later state can reuse the blocks (single state / last
  ! state: the cache would be freed unused, and with MS%Keep it doubled the
  ! R block: MS%R copy + cached R_PP)
  Store = UseCache .and. Opt%MultiState .and. ((.not. DoNO) .or. FullNO)
  call mma_allocate(CP,nUT,nP,label='CP')
  CP(:,1:nI) = CI_(:,:)
  if (nS > 0) CP(:,nI+1:nOrb) = CS_(:,1:nS)
  if (nCABST > 0) CP(:,nOrb+1:nP) = CCABS(:,1:nCABST)

  ! Coulomb pass: g blocks and the Fock operator f = h + J[D] - 1/2 K[D]
  call mma_allocate(FJ,nUT,nUT,label='FJ')
  call mma_allocate(FK,nUT,nUT,label='FK')
  call mma_allocate(D1F,nI,nI,label='D1F')
  if (present(DFockU)) then
    call mma_allocate(Tm,nUT,nI,label='Tm')
    call mma_allocate(Tm2,nUT,nUT,label='Tm2')
    call F12_DGEMM('N','N',DFockU,SU,Tm2)
    call F12_DGEMM('N','N',Tm2,CI_,Tm)
    call F12_DGEMM('N','N',SU,Tm,Tm2(:,1:nI))
    call F12_DGEMM('T','N',CI_,Tm2(:,1:nI),D1F)
    call mma_deallocate(Tm2)
    call mma_deallocate(Tm)
  else
    D1F(:,:) = D1(:,:)
  end if
  ! G1/G2/G3: A = K[D(2-D)] over P first (F12_Make_I2 below sets up the
  ! half-transformed integrals used by the blocks)
  call mma_allocate(dFG,nP,nP,label='dFG')
  dFG(:,:) = Zero
  if ((Opt%GFock /= 'STANDARD') .and. (Opt%nActG > 0)) call F12_G_Fock_Delta(Opt%GFock,Opt%nActG,nI,nP,lCorr,D1F,CI_,CP,dFG)
  call F12_Make_I2(.false.,CI_,nI,FJ,FK,D1F)
  call mma_deallocate(D1F)
  ! Coulomb blocks actually used: (p x|q y) over the OBS, (p A|q t) with A
  ! CABS, t internal (not the full nI^2 nP^2 block)
  call mma_allocate(Goo,nI,nOrb,nI,nOrb,label='MSGoo')
  call F12_Block(CP(:,1:nOrb),nOrb,CP(:,1:nOrb),nOrb,Goo)
  call mma_allocate(Gai,nI,max(nP-nOrb,1),nI,nI,label='MSGai')
  Gai(:,:,:,:) = Zero
  if (nP > nOrb) call F12_Block(CP(:,nOrb+1:nP),nP-nOrb,CP(:,1:nI),nI,Gai)
  call mma_allocate(FU,nUT,nUT,label='FU')
  FU(:,:) = TU(:,:)+VU(:,:)
  call mma_allocate(hI,nI,nI,label='hI')
  call F12_Sandw(FU,CI_,nI,hI)
  FU(:,:) = FU(:,:)+Two*FJ(:,:)-FK(:,:)
  call mma_allocate(FP,nP,nP,label='FP')
  call mma_allocate(KP,nP,nP,label='KP')
  call F12_Sandw(FU,CP,nP,FP)
  call F12_Sandw(FK,CP,nP,KP)
  KP(:,:) = Two*KP(:,:)
  ! the G correction is a non-local (exchange-like) operator: F' = F + dF,
  ! K' = K - 2 dF (code K = 2 K_true), so that F + K/2 = h + 2J is unchanged
  ! and the complete-basis B0 term treats dF by the RI like the exchange
  FP(:,:) = FP(:,:)+dFG(:,:)
  KP(:,:) = KP(:,:)-Two*dFG(:,:)
  call mma_deallocate(dFG)
  if (present(FObs)) FObs(:,:) = FP(1:nOrb,1:nOrb)
  ! reference energy from the RDMs (check of the RDM conventions)
  Eel = sum(D1*hI)
  do l=1,nI
    do k=1,nI
      do j=1,nI
        do i=1,nI
          Eel = Eel+Half*D2(i,j,k,l)*Goo(i,k,j,l)
        end do
      end do
    end do
  end do

  ! [2]_S CABS singles (Kong, Valeev 2010) with the Coulomb blocks
  call F12_Singles_MR(nI,nOrb,nP,D1,D2,hI,Goo,FP,lCorr,ES)

  ! geminal passes (or the cached blocks)
  if (Hit) then
    write(u6,'(4x,a)') 'F12: geminal integral blocks reused (orbitals of a previous state, RDMs rotated)'
    call RP_Move(CR,Rp)
    call move_alloc(CY,Y)
    call move_alloc(CX2,X2)
    call move_alloc(CTau,Tau)
  else
    call F12_SF2R12_Cache_Free()
  end if

  ! natural-orbital truncation of the geminal space (Opt%NOThr > 0): all
  ! quantities below in the correlated internal NOs of D1, the generating
  ! orbitals lCorrT; the outputs (Dress, MS data) are given back in / kept
  ! with the input orbitals
  call mma_allocate(lCorrT,nI,label='lCorrT')
  lCorrT(:) = lCorr(:)
  call mma_allocate(Uno,nI,nI,label='Uno')
  Uno(:,:) = Zero
  do i=1,nI
    Uno(i,i) = One
  end do
  if (DoNO) call F12_NO_Basis(Opt%NOThr,nI,lCorr,D1,Uno,lCorrT)

  if (.not. Hit) then
    ! geminal passes over the generating orbitals only (no frozen core, no
    ! truncated NOs), directly in the NO basis if truncating
    call mma_allocate(Y,nI,nI,nI,nI,label='Y')
    call mma_allocate(X2,nI,nI,nI,nP,label='X2')
    call mma_allocate(Tau,nI,nI,nI,nI,label='Tau')
    if (FullNO) then
      ! all correlated orbitals, input (cached) orbitals
      call mma_allocate(Eye,nI,nI,label='Eye')
      Eye(:,:) = Zero
      do i=1,nI
        Eye(i,i) = One
      end do
      call F12_Geminal_Blocks(Gamma,nI,CP(:,1:nI),lCorr,Eye,nP,CP,Y,X2,Tau,Rp=Rp)
      call mma_deallocate(Eye)
    else
      call mma_allocate(CPno,nUT,nP,label='CPno')
      CPno(:,:) = CP(:,:)
      if (DoNO) call F12_DGEMM('N','N',CI_,Uno,CPno(:,1:nI))
      call F12_Geminal_Blocks(Gamma,nI,CPno(:,1:nI),lCorrT,Uno,nP,CPno,Y,X2,Tau,Rp=Rp)
      call mma_deallocate(CPno)
    end if
  end if
  if (FullNO) then
    ! keep the full blocks for the next states; this state: rotated to its
    ! NOs, generators restricted to the kept NOs (a block is linear in its
    ! generator orbital: the same as forming it over the kept NOs)
    call RP_Move(Rp,CR)
    call move_alloc(Y,CY)
    call move_alloc(X2,CX2)
    call move_alloc(Tau,CTau)
    call RP_Copy(CR,Rp,'R_PP')
    call mma_allocate(Y,nI,nI,nI,nI,label='Y')
    call mma_allocate(X2,nI,nI,nI,nP,label='X2')
    call mma_allocate(Tau,nI,nI,nI,nI,label='Tau')
    Y(:,:,:,:) = CY(:,:,:,:)
    X2(:,:,:,:) = CX2(:,:,:,:)
    Tau(:,:,:,:) = CTau(:,:,:,:)
    call RP_RotNO(Rp,Uno)
    call Rot4D(Y,nI,nI,nI,nI,Uno)
    call Rot4D(X2,nI,nI,nI,nP,Uno)
    call Rot4D(Tau,nI,nI,nI,nI,Uno)
    call RP_Mask13(Rp,lCorrT)
    call Mask24(Y)
    call Mask13(X2,nI,nP)
    call Mask13(Tau,nI,nI)
  end if
  call F12_Transform_Free()
  call F12_DF_Free()
  call Tock(TimD,1)

  if (DoNO) then
    call mma_allocate(UnoT,nI,nI,label='UnoT')
    UnoT(:,:) = transpose(Uno)
    if (MS%Keep) then
      ! (yA|zw) in the input orbitals for the 3-RDM term of the MS couplings
      call mma_allocate(GWin,nI,max(nP-nOrb,1),nI,nI,label='MSGW')
      GWin(:,:,:,:) = Gai(:,:,:,:)
    end if
    call Rot_Index(D1,1,nI,nI,nI,Uno)
    call Rot_Index(D1,nI,nI,1,nI,Uno)
    call Rot4D(D2,nI,nI,nI,nI,Uno)
    call Rot4D(Goo,nI,nOrb,nI,nOrb,Uno)
    ! Gai(p,A,q,t): internal indices 1, 3, 4 (index 2 is CABS)
    call Rot_Index(Gai,1,nI,size(Gai,2,kind=iwp)*nI*nI,nI,Uno)
    call Rot_Index(Gai,nI*size(Gai,2,kind=iwp),nI,nI,nI,Uno)
    call Rot_Index(Gai,nI*size(Gai,2,kind=iwp)*nI,nI,1,nI,Uno)
    call Rot_Index(FP,1,nP,nP,nI,Uno)
    call Rot_Index(FP,nP,nP,1,nI,Uno)
    call Rot_Index(KP,1,nP,nP,nI,Uno)
    call Rot_Index(KP,nP,nP,1,nI,Uno)
  else if (MS%Keep) then
    call mma_allocate(GWin,nI,max(nP-nOrb,1),nI,nI,label='MSGW')
    GWin(:,:,:,:) = Gai(:,:,:,:)
  end if
  if (MS%Keep) then
    call mma_allocate(ScL,nI,nI,nI,nI,label='MSSc')
    call mma_allocate(T1L,nI,nI,nI,nI,label='MST1')
    call F12_SF2R12_Energy(nI,nOrb,nP,lCorrT,D1,D2,Rp,Goo,Gai,Y,X2,Tau,FP,KP,EV,EB,EX,ED,EBT1L,ScL,T1L)
    ! (Goo, Gai moved to MS%Goo, MS%Gai; the dressing uses R_PP only)
    if (DoNO) then
      call F12_Keep_MS(MS,nI,nOrb,nP,EV,EBT1L,lCorrT,D1,D2,Y,FP,TU,VU,CP,Uno,Goo,Gai,GWin,ScL,T1L)
    else
      call F12_Keep_MS(MS,nI,nOrb,nP,EV,EBT1L,lCorrT,D1,D2,Y,FP,TU,VU,CP,NoU,Goo,Gai,GWin,ScL,T1L)
    end if
  else
    call F12_SF2R12_Energy(nI,nOrb,nP,lCorrT,D1,D2,Rp,Goo,Gai,Y,X2,Tau,FP,KP,EV,EB,EX,ED)
  end if
  call Tock(TimD,2)
  if (present(Dress)) then
    call F12_Make_Dress(nI,nOrb,nP,Rp,FP,lCorrT,D1,D2,Dress,DressS)
    if (DoNO) then
      call Rot4D(Dress,nOrb,nOrb,nI,nI,UnoT)
      if (present(DressS)) then
        call Rot_Index(DressS,1,nOrb,nI,nI,UnoT)
        call Rot_Index(DressS,nOrb,nI,1,nI,UnoT)
      end if
    end if
  end if
  ! the R block for the MS couplings / exact B: moved, copied only if the
  ! block cache of the next state needs it as well
  if (MS%Keep) then
    if (Store .and. (.not. DoNO)) then
      call RP_Copy(Rp,MS%R,'MSR')
    else
      call RP_Move(Rp,MS%R)
    end if
  end if
  call Tock(TimD,3)
  write(u6,'(6x,a,3f9.2)') 'F12 SF-[2]R12 wall times (s): CABS+passes+blocks, energy, dressing:',TimD(1:3)
  call mma_deallocate(Uno)
  if (DoNO) call mma_deallocate(UnoT)
  call mma_deallocate(lCorrT)

  if (Store) then
    ! keep the geminal blocks for the next state with the same orbitals
    if (.not. Hit) then
      call mma_allocate(CacheCI,nUT,nI,label='CacheCI')
      call mma_allocate(CacheCS,nUT,max(nS,1),label='CacheCS')
      CacheCI(:,:) = CI_(:,:)
      CacheCS(:,:) = CS_(:,:)
      call mma_allocate(CacheCABS,nUT,max(nCABST,1),label='CacheCABS')
      CacheCABS(:,:) = CCABS(:,1:max(nCABST,1))
      CacheGamma = Gamma
      CacheDF = F12_Use_DF
    end if
  end if
  if (Store .and. (.not. DoNO)) then
    call RP_Move(Rp,CR)
    call move_alloc(Y,CY)
    call move_alloc(X2,CX2)
    call move_alloc(Tau,CTau)
  else
    call mma_deallocate(Tau)
    call mma_deallocate(X2)
    call mma_deallocate(Y)
    call RP_Free(Rp)
  end if
  call mma_deallocate(Goo,safe='*')
  call mma_deallocate(Gai,safe='*')
  call mma_deallocate(CI_)
  call mma_deallocate(CS_)
  call mma_deallocate(D1)
  call mma_deallocate(D2)
  call mma_deallocate(KP)
  call mma_deallocate(FP)
  call mma_deallocate(hI)
  call mma_deallocate(FU)
  call mma_deallocate(FK)
  call mma_deallocate(FJ)
  call mma_deallocate(CP)
  call mma_deallocate(VU)
  call mma_deallocate(TU)
  call mma_deallocate(SU)
  call F12_CABS_Free()

  contains

  ! wall time since the previous mark Tm(0) into Tm(k)
  subroutine Tock(Tm,k)
    real(kind=wp), intent(inout) :: Tm(0:3)
    integer(kind=iwp), intent(in) :: k
    real(kind=wp) :: TC, TW
    call CWTime(TC,TW)
    Tm(k) = TW-Tm(0)
    Tm(0) = TW
  end subroutine Tock

  ! zero the elements whose generator indices are not both kept (lCorrT):
  ! Mask13 for A(nI,d2,nI,d4) (generators 1 and 3: R, X2, Tau), Mask24 for
  ! Y(x,r,y,s) (generators r and s)
  subroutine Mask13(A,d2,d4)
    integer(kind=iwp), intent(in) :: d2, d4
    real(kind=wp), intent(inout) :: A(nI,d2,nI,d4)
    integer(kind=iwp) :: i1, i3
    do i3=1,nI
      do i1=1,nI
        if (.not. (lCorrT(i1) .and. lCorrT(i3))) A(i1,:,i3,:) = Zero
      end do
    end do
  end subroutine Mask13

  subroutine Mask24(A)
    real(kind=wp), intent(inout) :: A(nI,nI,nI,nI)
    integer(kind=iwp) :: i2, i4
    do i4=1,nI
      do i2=1,nI
        if (.not. (lCorrT(i2) .and. lCorrT(i4))) A(:,i2,:,i4) = Zero
      end do
    end do
  end subroutine Mask24

end subroutine F12_SF2R12_Driver

! keep the data of this state for the F12 couplings between states (see
! F12_MS_Data); Goo, Gai, GWin, ScL, T1L are moved into MS (deallocated
! on return), the rest is copied; hA = h(internal,CABS) from TU+VU over CP
subroutine F12_Keep_MS(MS,nI,nOrb,nP,EV,EBT1,lCorr,D1,D2,Y,FP,TU,VU,CP,Uno,Goo,Gai,GWin,ScL,T1L)
  ! MS: output data; Uno: NO rotation (size(Uno,1) = 0: none)
  type(F12_MS_Data), intent(inout) :: MS
  integer(kind=iwp), intent(in) :: nI, nOrb, nP
  real(kind=wp), intent(in) :: EV, EBT1, D1(nI,nI), D2(nI,nI,nI,nI), Y(nI,nI,nI,nI), FP(nP,nP), TU(nUT,nUT), VU(nUT,nUT), &
                               CP(nUT,nP), Uno(:,:)
  logical(kind=iwp), intent(in) :: lCorr(nI)
  real(kind=wp), allocatable, intent(inout) :: Goo(:,:,:,:), Gai(:,:,:,:), GWin(:,:,:,:), ScL(:,:,:,:), T1L(:,:,:,:)
  real(kind=wp), allocatable :: hP(:,:), hU(:,:)
  call F12_MS_Free(MS)
  MS%nI = nI
  MS%nOrb = nOrb
  MS%nP = nP
  MS%EV = EV
  call mma_allocate(MS%Y,nI,nI,nI,nI,label='MSY')
  call mma_allocate(MS%D1,nI,nI,label='MSD1')
  call mma_allocate(MS%D2,nI,nI,nI,nI,label='MSD2')
  call mma_allocate(MS%Corr,nI,label='MSCorr')
  call move_alloc(Goo,MS%Goo)
  call move_alloc(Gai,MS%Gai)
  MS%Y(:,:,:,:) = Y(:,:,:,:)
  MS%D1(:,:) = D1(:,:)
  MS%D2(:,:,:,:) = D2(:,:,:,:)
  MS%Corr(:) = lCorr(:)
  call move_alloc(GWin,MS%GW)
  call move_alloc(ScL,MS%Sc)
  call move_alloc(T1L,MS%T1)
  MS%EBT1 = EBT1
  call mma_allocate(MS%F,nP,nP,label='MSF')
  MS%F(:,:) = FP(:,:)
  if (size(Uno,1,kind=iwp) > 0) then
    call mma_allocate(MS%U,nI,nI,label='MSU')
    MS%U(:,:) = Uno(:,:)
  end if
  ! h(y,A), h(y,z): internal x CABS and internal one-electron integrals
  call mma_allocate(hU,nUT,nUT,label='hU')
  call mma_allocate(hP,nP,nP,label='hP')
  hU(:,:) = TU(:,:)+VU(:,:)
  call F12_Sandw(hU,CP,nP,hP)
  call mma_allocate(MS%hA,nI,max(nP-nOrb,1),label='MShA')
  MS%hA(:,:) = Zero
  if (nP > nOrb) MS%hA(:,1:nP-nOrb) = hP(1:nI,nOrb+1:nP)
  call mma_allocate(MS%hI,nI,nI,label='MShI')
  MS%hI(:,:) = hP(1:nI,1:nI)
  if (size(Uno,1,kind=iwp) > 0) call Rot_Index(MS%hA,1,nI,max(nP-nOrb,1),nI,Uno)
  call mma_deallocate(hU)
  call mma_deallocate(hP)
end subroutine F12_Keep_MS

! CASPT2-F12 coupling operator (see F12_SF2R12_Driver, arguments Dress and
! DressS) from the packed R block Rp and the Fock matrix FP over P
subroutine F12_Make_Dress(nI,nOrb,nP,Rp,FP,lCorrT,D1,D2,Dress,DressS)
  integer(kind=iwp), intent(in) :: nI, nOrb, nP
  type(RPk_Type), intent(in) :: Rp
  real(kind=wp), intent(in) :: FP(nP,nP), D1(nI,nI), D2(nI,nI,nI,nI)
  ! lCorrT(i): orbital i generates geminals
  logical(kind=iwp), intent(in) :: lCorrT(nI)
  real(kind=wp), intent(out) :: Dress(nOrb,nOrb,nI,nI)
  real(kind=wp), intent(out), optional :: DressS(nOrb,nI)
  ! Dress(:,:,i,j) = Fpx FgXO_ij + FgOX_ij Fpx^T with
  !   FgXO_ij(X,O) = t1 R(i,X,j,O) + t2 R(j,X,i,O)  (X CABS, O OBS),
  !   FgOX_ij = FgXO_ji^T (pair symmetry of R): Dress_ij = W_ij + W_ji^T,
  !   W_ij = Fpx FgXO_ij. Column O of FgXO for all pairs = CABS rows of
  !   panel O of the packed R: one column slab and one DGEMM per O
  integer(kind=iwp) :: ii, iT_, jj, kk, nT_, nX, O, pp, qq
  real(kind=wp) :: tw
  real(kind=wp), allocatable :: cA(:,:), Cs(:,:,:,:), Di(:,:), Ek(:,:,:,:), Fpx(:,:), Ws(:,:,:), Zs(:,:,:)
  Dress(:,:,:,:) = Zero
  if (present(DressS)) DressS(:,:) = Zero
  nX = nP-nOrb
  if (nX == 0) return
  nT_ = 1
# ifdef _OPENMP
  nT_ = omp_get_max_threads()
# endif
  call mma_allocate(Fpx,nOrb,nX,label='Fpx')
  Fpx(:,:) = FP(1:nOrb,nOrb+1:nP)
  call mma_allocate(Cs,nI,nX,nI,nT_,label='DrC')
  call mma_allocate(Zs,nX,nI*nI,nT_,label='DrZ')
  call mma_allocate(Ws,nOrb,nI*nI,nT_,label='DrW')
!$omp parallel do default(shared) private(O,iT_,ii,jj) schedule(dynamic)
  do O=1,nOrb
    iT_ = 1
#   ifdef _OPENMP
    iT_ = omp_get_thread_num()+1
#   endif
    call Make_Z(O,Cs(:,:,:,iT_),Zs(:,:,iT_))
    ! W(O',(i,j)) = sum_X Fpx(O',X) Z(X,(i,j)): column O of W_ij
    call dgemm_('N','N',nOrb,nI*nI,nX,One,Fpx,nOrb,Zs(1,1,iT_),nX,Zero,Ws(1,1,iT_),nOrb)
    do jj=1,nI
      do ii=1,nI
        Dress(:,O,ii,jj) = Ws(:,ii+nI*(jj-1),iT_)
      end do
    end do
  end do
!$omp end parallel do
  ! Dress_ij = W_ij + W_ji^T
  do jj=1,nI
    do ii=1,jj
      call Sym_Pair(Dress,ii,jj)
    end do
  end do
  if (present(DressS)) then
    ! c(A,i) = sum_{pq} sum_k Fg^{pq}_{Ak} Ek(k,i), Ek(k,i) = sum_j D2(j,k,p,q) (D1^-1)_ij
    call mma_allocate(Di,nI,nI,label='Di')
    call mma_allocate(Ek,nI,nI,nI,nI,label='Ek')
    call mma_allocate(cA,nX,nI,label='cA')
    call PInv_D1(D1,Di,nI)
    ! Ek(k,(p,q),i)
    Ek(:,:,:,:) = Zero
    do qq=1,nI
      do pp=1,nI
        if (.not. (lCorrT(pp) .and. lCorrT(qq))) cycle
        do ii=1,nI
          do kk=1,nI
            Ek(kk,pp,qq,ii) = sum(D2(:,kk,pp,qq)*Di(ii,:))
          end do
        end do
      end do
    end do
    cA(:,:) = Zero
    do kk=1,nI
      call Make_Z(kk,Cs(:,:,:,1),Zs(:,:,1))
      ! cA(X,i) += sum_{(p,q)} Z(X,(p,q)) Ek(k,(p,q),i)
      do ii=1,nI
        do qq=1,nI
          do pp=1,nI
            tw = Ek(kk,pp,qq,ii)
            if (tw /= Zero) cA(:,ii) = cA(:,ii)+tw*Zs(:,pp+nI*(qq-1),1)
          end do
        end do
      end do
    end do
    call F12_DGEMM('N','N',Fpx,cA,DressS)
    call mma_deallocate(Di)
    call mma_deallocate(Ek)
    call mma_deallocate(cA)
  end if
  call mma_deallocate(Fpx)
  call mma_deallocate(Cs)
  call mma_deallocate(Zs)
  call mma_deallocate(Ws)

  contains

  ! Z(X,(i,j)) = FgXO_ij(X,O) = t1 R(i,X,j,O) + t2 R(j,X,i,O), X CABS
  ! (C = the CABS rows of column O of R), zero for non-geminal pairs
  subroutine Make_Z(O,C,Z)
    integer(kind=iwp), intent(in) :: O
    real(kind=wp), intent(out) :: C(nI,nP-nOrb,nI), Z(nP-nOrb,nI,nI)
    integer(kind=iwp) :: i_, j_
    call RP_Col(Rp,O,C,nOrb+1,nP)
    do j_=1,nI
      do i_=1,nI
        if (lCorrT(i_) .and. lCorrT(j_)) then
          Z(:,i_,j_) = t1*C(i_,:,j_)+t2*C(j_,:,i_)
        else
          Z(:,i_,j_) = Zero
        end if
      end do
    end do
  end subroutine Make_Z

  ! Dress_ij, Dress_ji <- W_ij + W_ji^T, W_ji + W_ij^T
  subroutine Sym_Pair(D,i_,j_)
    real(kind=wp), intent(inout) :: D(nOrb,nOrb,nI,nI)
    integer(kind=iwp), intent(in) :: i_, j_
    real(kind=wp), allocatable :: A_(:,:)
    call mma_allocate(A_,nOrb,nOrb,label='DrS')
    A_(:,:) = D(:,:,i_,j_)+transpose(D(:,:,j_,i_))
    if (i_ /= j_) D(:,:,j_,i_) = transpose(A_)
    D(:,:,i_,j_) = A_(:,:)
    call mma_deallocate(A_)
  end subroutine Sym_Pair

end subroutine F12_Make_Dress

! correlated internal natural orbitals of D1 (descending occupations;
! frozen orbitals unchanged), generating orbitals: occupation > NOThr
subroutine F12_NO_Basis(NOThr,nI,lCorr,D1,Uno,lCorrT)
  ! NOThr: occupation threshold; lCorr: correlated orbitals; D1: 1-RDM;
  ! Uno(r,a): NO a in the input orbitals r; lCorrT: generating orbitals
  integer(kind=iwp), intent(in) :: nI
  real(kind=wp), intent(in) :: NOThr, D1(nI,nI)
  logical(kind=iwp), intent(in) :: lCorr(nI)
  real(kind=wp), intent(out) :: Uno(nI,nI)
  logical(kind=iwp), intent(inout) :: lCorrT(nI)
  integer(kind=iwp) :: ii, jj, nc, nDrop
  integer(kind=iwp), allocatable :: idx(:)
  real(kind=wp), allocatable :: oc(:), Vc(:,:)
  nc = count(lCorr,kind=iwp)
  call mma_allocate(idx,max(nc,1),label='idx')
  call mma_allocate(Vc,max(nc,1),max(nc,1),label='Vc')
  call mma_allocate(oc,max(nc,1),label='oc')
  jj = 0
  do ii=1,nI
    if (lCorr(ii)) then
      jj = jj+1
      idx(jj) = ii
    end if
  end do
  Uno(:,:) = Zero
  do ii=1,nI
    Uno(ii,ii) = One
  end do
  if (nc > 0) then
    Vc(:,:) = D1(idx(1:nc),idx(1:nc))
    call F12_Syev(Vc,oc)
    do jj=1,nc
      Uno(idx(1:nc),idx(jj)) = Vc(:,nc+1-jj)
      lCorrT(idx(jj)) = oc(nc+1-jj) > NOThr
    end do
  end if
  nDrop = count(lCorr .and. (.not. lCorrT),kind=iwp)
  write(u6,'(4x,a,es9.2,a,i0,a,i0)') 'F12: geminals from natural orbitals with occupation >',NOThr,': ', &
                                     nc-nDrop,' of ',nc
  if (nDrop > 0) write(u6,'(4x,a,(t35,6es12.4))') 'occupations of the dropped NOs  :',oc(nDrop:1:-1)
  call mma_deallocate(idx)
  call mma_deallocate(Vc)
  call mma_deallocate(oc)
end subroutine F12_NO_Basis

! A^T A = 1 (to 1e-8)?
function F12_Is_Orth(A,n) result(Yes)
  logical(kind=iwp) :: Yes
  integer(kind=iwp), intent(in) :: n
  real(kind=wp), intent(in) :: A(n,n)
  integer(kind=iwp) :: ii
  real(kind=wp), allocatable :: B(:,:)
  call mma_allocate(B,n,n,label='B')
  call F12_DGEMM('T','N',A,A,B)
  do ii=1,n
    B(ii,ii) = B(ii,ii)-One
  end do
  Yes = maxval(abs(B)) < 1.0e-8_wp
  call mma_deallocate(B)
end function F12_Is_Orth

! Dout(p,q,r,s) = sum U(p,a) U(q,b) U(r,c) U(s,d) Din(a,b,c,d)
subroutine F12_Rot4(nI,Din,Um,Dout)
  integer(kind=iwp), intent(in) :: nI
  real(kind=wp), intent(in) :: Din(nI,nI,nI,nI), Um(nI,nI)
  real(kind=wp), intent(out) :: Dout(nI,nI,nI,nI)
  integer(kind=iwp) :: m
  real(kind=wp), allocatable :: A(:,:), B(:,:)
  call mma_allocate(A,nI,nI**3,label='A')
  call mma_allocate(B,nI,nI**3,label='B')
  A(:,:) = reshape(Din,[nI,nI**3])
  do m=1,4
    ! transform the first index, then cycle the indices (a,b,c,d) -> (b,c,d,a)
    call F12_DGEMM('N','N',Um,A,B)
    A(:,:) = reshape(transpose(B),[nI,nI**3])
  end do
  Dout(:,:,:,:) = reshape(A,[nI,nI,nI,nI])
  call mma_deallocate(A)
  call mma_deallocate(B)
end subroutine F12_Rot4

! dFG over P (CP orbitals) for FOCKtype G1/G2/G3, same blocks and
! formulas as newfock.F90 with A(p,q) = 1/2 sum_rs (ps|rq) DD(rs), DD = D(2-D)
! over the active orbitals (D = active block of D1F, the H0 density);
! inactive = correlated non-active internal orbitals (frozen untouched, as
! in CASPT2), external = everything after the internal orbitals
subroutine F12_G_Fock_Delta(GFock,nActG,nI,nP,lCorr,D1F,CI,CP,dFG)
  ! GFock: 'G1', 'G2' or 'G3'; nActG: number of active orbitals (the last
  ! of the nI internal ones); D1F: H0 density over the internal orbitals;
  ! CI(nUT,nI), CP(nUT,nP): internal and all P orbitals; dFG(P,Q): output
  character(len=*), intent(in) :: GFock
  integer(kind=iwp), intent(in) :: nActG, nI, nP
  logical(kind=iwp), intent(in) :: lCorr(nI)
  real(kind=wp), intent(in) :: D1F(nI,nI), CI(nUT,nI), CP(nUT,nP)
  real(kind=wp), intent(inout) :: dFG(nP,nP)
  integer(kind=iwp) :: a0, m_, n_, nAc
  real(kind=wp), allocatable :: AP(:,:), AU(:,:), Da(:,:), DDf(:,:), Ev(:,:), JU(:,:), S1(:,:), S2(:,:), Sel(:,:), Tw(:,:), W(:)
  nAc = nActG
  a0 = nI-nAc
  call mma_allocate(Da,nAc,nAc,label='GDa')
  call mma_allocate(Tw,nAc,nAc,label='GTw')
  Da(:,:) = D1F(a0+1:nI,a0+1:nI)
  Tw(:,:) = -Da(:,:)
  do m_=1,nAc
    Tw(m_,m_) = Two+Tw(m_,m_)
  end do
  ! DD = D(2-D) (symmetrized against rounding), as a density over CI_
  call mma_allocate(S1,nAc,nAc,label='GS1')
  call mma_allocate(S2,nAc,nAc,label='GS2')
  call mma_allocate(DDf,nI,nI,label='GDDf')
  DDf(:,:) = Zero
  call F12_DGEMM('N','N',Da,Tw,S1)
  DDf(a0+1:nI,a0+1:nI) = Half*(S1(:,:)+transpose(S1(:,:)))
  ! F12_Make_I2: FK = 1/2 sum_tu DD_tu (ct|ud) = A of newfock.F90 (its
  ! XMAT loop runs over r >= s with the diagonal halved: 1/2 sum_rs)
  call mma_allocate(AU,nUT,nUT,label='GAU')
  call mma_allocate(JU,nUT,nUT,label='GJU')
  call F12_Make_I2(.false.,CI,nI,JU,AU,DDf)
  call mma_deallocate(JU)
  call mma_allocate(AP,nP,nP,label='GAP')
  call F12_Sandw(AU,CP,nP,AP)
  call mma_deallocate(AU)
  select case (GFock)
    case ('G1')
      ! active-inactive: - (2-D) A(act,inact)
      do n_=1,a0
        if (.not. lCorr(n_)) cycle
        do m_=1,nAc
          dFG(a0+m_,n_) = -sum(Tw(m_,:)*AP(a0+1:nI,n_))
          dFG(n_,a0+m_) = dFG(a0+m_,n_)
        end do
        ! external-inactive: - 2 A
        dFG(nI+1:nP,n_) = -Two*AP(nI+1:nP,n_)
        dFG(n_,nI+1:nP) = dFG(nI+1:nP,n_)
      end do
      ! active-active: - 1/2 (D A (2-D) + transpose)
      S2(:,:) = AP(a0+1:nI,a0+1:nI)
      call F12_DGEMM('N','N',Da,S2,S1)
      call F12_DGEMM('N','N',S1,Tw,S2)
      dFG(a0+1:nI,a0+1:nI) = -Half*(S2(:,:)+transpose(S2(:,:)))
      ! external-active: - A(ext,act) D
      if (nP > nI) then
        do m_=1,nAc
          do n_=nI+1,nP
            dFG(n_,a0+m_) = -sum(AP(n_,a0+1:nI)*Da(:,m_))
            dFG(a0+m_,n_) = dFG(n_,a0+m_)
          end do
        end do
      end if
    case ('G2','G3')
      ! active-active only: - Sel A Sel, Sel = DD^(1/2) (G2) or DD (G3)
      call mma_allocate(Ev,nAc,nAc,label='GEv')
      call mma_allocate(W,nAc,label='GW')
      Ev(:,:) = DDf(a0+1:nI,a0+1:nI)
      call F12_Syev(Ev,W)
      call mma_allocate(Sel,nAc,nAc,label='GSel')
      do m_=1,nAc
        if (GFock == 'G2') then
          S1(:,m_) = sqrt(max(Zero,W(m_)))*Ev(:,m_)
        else
          S1(:,m_) = W(m_)*Ev(:,m_)
        end if
      end do
      call F12_DGEMM('N','T',Ev,S1,Sel)
      S2(:,:) = AP(a0+1:nI,a0+1:nI)
      call F12_DGEMM('N','N',Sel,S2,S1)
      call F12_DGEMM('N','N',S1,Sel,S2)
      dFG(a0+1:nI,a0+1:nI) = -S2(:,:)
      call mma_deallocate(Sel)
      call mma_deallocate(W)
      call mma_deallocate(Ev)
    case default
      call WarningMessage(2,'F12: unknown FOCKtype '//GFock)
      call Abend()
  end select
  write(u6,'(4x,a,a,a,es12.4)') 'F12 Fock operator with FOCKtype ',trim(GFock),', max |dF|:',maxval(abs(dFG))
  call mma_deallocate(S2)
  call mma_deallocate(S1)
  call mma_deallocate(AP)
  call mma_deallocate(DDf)
  call mma_deallocate(Tw)
  call mma_deallocate(Da)
end subroutine F12_G_Fock_Delta

! Ao = C^T Au C (union AO basis -> nc orbitals)
subroutine F12_Sandw(Au,C,nc,Ao)
  integer(kind=iwp), intent(in) :: nc
  real(kind=wp), intent(in) :: Au(nUT,nUT), C(nUT,nc)
  real(kind=wp), intent(out) :: Ao(nc,nc)
  real(kind=wp), allocatable :: Tm(:,:)
  call mma_allocate(Tm,nUT,nc,label='Tm')
  call F12_DGEMM('N','N',Au,C,Tm)
  call F12_DGEMM('T','N',C,Tm,Ao)
  call mma_deallocate(Tm)
end subroutine F12_Sandw

! the 1- and 2-RDM of the state kept in MS
subroutine F12_MS_RDMs(MS,D1,D2)
  type(F12_MS_Data), intent(in) :: MS
  real(kind=wp), intent(out) :: D1(MS%nI,MS%nI), D2(MS%nI,MS%nI,MS%nI,MS%nI)
  D1(:,:) = MS%D1(:,:)
  D2(:,:,:,:) = MS%D2(:,:,:,:)
end subroutine F12_MS_RDMs

! release the kept state data
subroutine F12_MS_Free(MS)
  type(F12_MS_Data), intent(inout) :: MS
  call RP_Free(MS%R)
  call mma_deallocate(MS%Goo,safe='*')
  call mma_deallocate(MS%Gai,safe='*')
  call mma_deallocate(MS%Y,safe='*')
  call mma_deallocate(MS%hA,safe='*')
  call mma_deallocate(MS%hI,safe='*')
  call mma_deallocate(MS%D1,safe='*')
  call mma_deallocate(MS%D2,safe='*')
  call mma_deallocate(MS%Corr,safe='*')
  call mma_deallocate(MS%U,safe='*')
  call mma_deallocate(MS%GW,safe='*')
  call mma_deallocate(MS%F,safe='*')
  call mma_deallocate(MS%Sc,safe='*')
  call mma_deallocate(MS%T1,safe='*')
  MS%nI = 0
end subroutine F12_MS_Free

! F12 coupling between states (MS-CASPT2-F12): M = <I|H Omega_J|J>, with
! Omega_J the geminal operator of state J (SP amplitudes, singles projection
! with the RDMs of J), from the transition RDMs over the internal orbitals
! of the state J kept by the last driver call (MS%Keep):
!   G1(y,x) = <I|E^y_x|J>, G2(y,z,p,q) = <I|E^{yz}_{pq}|J>,
!   G3(y,z,x,p,w,q) = <I|E^{yzx}_{pwq}|J>, which enters only through
!   GW(A,x,p,q) = sum_{yzw} (yA|zw) G3(y,z,x,p,w,q) (built by the caller with
!   MS%GW, without storing G3).
!   M = 1/2 sum t^{pq}_{rs} G2(yz,pq) [Y(yr,zs) - sum_{xx' OBS} (yx|zx') r^{rs}_{xx'}]
!     + sum T^{pq}_{Ax} [h_yA G2(yx,pq) + sum (yA|zw) G3(yzx,pwq)]          (x internal)
!     - sum T^{pq}_{Ak} (D_J^-1)_{ij} G_J^{jk}_{pq} [h_yA G1(y,i) + sum (yA|zw) G2(yz,iw)]
! T^{pq}_{mu nu} = 3/8 <mu nu|f|pq> + 1/8 <mu nu|f|qp>. For I = J this is V/2
! of SF-[2]_R12 (printed as a check); verified for two electrons against
! a brute force (supplement f12int/tests/ms_coupling_bf.py).
subroutine F12_MS_Coupling(MS,G1,G2,GW,M,Vhalf)

  ! MS: data of the state J kept by the driver
  type(F12_MS_Data), intent(in) :: MS
  real(kind=wp), intent(in) :: G1(MS%nI,MS%nI), G2(MS%nI,MS%nI,MS%nI,MS%nI), GW(max(MS%nP-MS%nOrb,1),MS%nI,MS%nI,MS%nI)
  real(kind=wp), intent(out) :: M
  real(kind=wp), intent(out), optional :: Vhalf
  integer(kind=iwp) :: a, i, k, nA, nI_, nO_, nP_, o, o2, p, q, r_, s, w, x, z
  real(kind=wp) :: Sm, Tpq, tw
  real(kind=wp), allocatable :: Cq(:,:,:), Cz(:,:), Di(:,:), Ek(:,:), Gz(:,:), Hy(:,:,:,:), Pr(:,:,:,:), R2t(:,:), Ta3(:,:), &
                                Wk(:,:), Xb(:,:)

  nI_ = MS%nI
  nO_ = MS%nOrb
  nP_ = MS%nP
  nA = nP_-nO_
  M = Zero
  ! (1)+(2, two-electron delta part): 1/2 t G2 [Y - sum_OBS g r]
  call mma_allocate(Hy,nI_,nI_,nI_,nI_,label='Hy')        ! Hy(y,z,r,s) = Y(y,r,z,s) - sum (yx|zx') R(r,x,s,x')
  ! as DGEMMs: R2t((x,x'),(r,s)) = R(r,x,s,x'), Gz(y,(x,x')) = (yx|zx'), per z
  call mma_allocate(R2t,nO_*nO_,nI_*nI_,label='R2t')
  call mma_allocate(Gz,nI_,nO_*nO_,label='Gz')
  call mma_allocate(Cz,nI_,nI_*nI_,label='Cz')
  ! (column slabs of the packed R: Cq(r,x,s) = R(r,x,s,x'))
  call mma_allocate(Cq,nI_,nO_,nI_,label='Cq')
  do o2=1,nO_
    call RP_Col(MS%R,o2,Cq,1,nO_)
    do s=1,nI_
      do r_=1,nI_
        R2t(1+nO_*(o2-1):nO_*o2,r_+nI_*(s-1)) = Cq(r_,:,s)
      end do
    end do
  end do
  call mma_deallocate(Cq)
  do z=1,nI_
    do o2=1,nO_
      do o=1,nO_
        Gz(:,o+nO_*(o2-1)) = MS%Goo(:,o,z,o2)
      end do
    end do
    call F12_DGEMM('N','N',Gz,R2t,Cz)
    do s=1,nI_
      do r_=1,nI_
        Hy(:,z,r_,s) = MS%Y(:,r_,z,s)-Cz(:,r_+nI_*(s-1))
      end do
    end do
  end do
  call mma_deallocate(Cz)
  call mma_deallocate(Gz)
  call mma_deallocate(R2t)
  do s=1,nI_
    do r_=1,nI_
      do q=1,nI_
        do p=1,nI_
          tw = tSP(p,q,r_,s)
          if (tw == Zero) cycle
          M = M+Half*tw*sum(G2(:,:,p,q)*Hy(:,:,r_,s))
        end do
      end do
    end do
  end do
  call mma_deallocate(Hy)
  if (nA <= 0) return
  ! (2): sum_{pq} sum_{A, x internal} T^{pq}_{Ax} [sum_y h_yA G2(y,x,p,q) + GW(A,x,p,q)]
  call mma_allocate(Xb,nI_,nI_,label='Xb')
  do x=1,nI_
    do a=1,nA
      ! Xb(p,q) = R(p,A,q,x)
      call RP_Get_Blk(MS%R,nO_+a,x,Xb)
      do q=1,nI_
        do p=1,nI_
          if (.not. (MS%Corr(p) .and. MS%Corr(q))) cycle
          Tpq = 0.375_wp*Xb(p,q)+0.125_wp*Xb(q,p)
          Sm = sum(MS%hA(1:nI_,a)*G2(1:nI_,x,p,q))+GW(a,x,p,q)
          M = M+Tpq*Sm
        end do
      end do
    end do
  end do
  call mma_deallocate(Xb)
  ! (3): singles projection with the RDMs of J
  call mma_allocate(Di,nI_,nI_,label='Di')
  call PInv_D1(MS%D1,Di,nI_)
  call mma_allocate(Pr,nA,nI_,1,1,label='Pr')                ! Pr(A,i) = h_yA G1(y,i) + sum (yA|zw) G2(y,z,i,w)
  do i=1,nI_
    do a=1,nA
      Pr(a,i,1,1) = sum(MS%hA(1:nI_,a)*G1(1:nI_,i))
      do w=1,nI_
        do z=1,nI_
          Pr(a,i,1,1) = Pr(a,i,1,1)+sum(MS%Gai(1:nI_,a,z,w)*G2(1:nI_,z,i,w))
        end do
      end do
    end do
  end do
  ! - sum T^{pq}_{Ak} [sum_j Di(i,j) G_J(j,k,p,q)] Pr(A,i), as DGEMMs:
  ! Wk(i,(k,p,q)) = sum_A Pr(A,i) T(A,(k,p,q)), Ek(i,(k,p,q)) = sum_j Di(i,j) G_J(j,(k,p,q))
  call mma_allocate(Ta3,nA,nI_**3,label='Ta3')
  Ta3(:,:) = Zero
  call mma_allocate(Cq,nI_,nA,nI_,label='Cq')
  do k=1,nI_
    ! Cq(p,A,q) = R(p,A,q,k)
    call RP_Col(MS%R,k,Cq,nO_+1,nP_)
    do q=1,nI_
      do p=1,nI_
        if (.not. (MS%Corr(p) .and. MS%Corr(q))) cycle
        Ta3(:,k+nI_*(p-1+nI_*(q-1))) = 0.375_wp*Cq(p,:,q)+0.125_wp*Cq(q,:,p)
      end do
    end do
  end do
  call mma_deallocate(Cq)
  call mma_allocate(Wk,nI_,nI_**3,label='Wk')
  call F12_DGEMM('T','N',Pr(:,:,1,1),Ta3,Wk)
  call mma_deallocate(Ta3)
  call mma_allocate(Ek,nI_,nI_**3,label='Ek')
  call F12_DGEMM('N','N',Di,reshape(MS%D2,[nI_,nI_**3]),Ek)
  M = M-sum(Wk*Ek)
  call mma_deallocate(Wk)
  call mma_deallocate(Ek)
  call mma_deallocate(Pr)
  call mma_deallocate(Di)
  if (present(Vhalf)) Vhalf = Half*MS%EV

  contains

  ! SP amplitude t^{pq}_{rs} (geminal pairs of the kept state only)
  function tSP(pp,qq,rr,ss) result(tv)
    real(kind=wp) :: tv
    integer(kind=iwp), intent(in) :: pp, qq, rr, ss
    tv = Zero
    if (.not. (MS%Corr(pp) .and. MS%Corr(qq))) return
    if ((pp == rr) .and. (qq == ss)) tv = tv+0.375_wp
    if ((pp == ss) .and. (qq == rr)) tv = tv+0.125_wp
  end function tSP

end subroutine F12_MS_Coupling

! Doubly external part of the exact <psi1|F-E0|psi1> (Hylleraas functional,
! Kong, Valeev, JCP 135, 214105 (2011), eq. 7; see caspt2_f12_exactb.F90):
!   EDDc = Gamma.(T_D f T_D - T f T) over the RI space P (with EBT1 = DD_ext),
!   EDDi = 1/2 S_D.GamF - S_D(a,b,c,d) f_cn Gamma(a,b,n,d),  S_D = Sc + T_D.T_D - T.T,
! T^{pq}_{PQ} = t1 R(p,P,q,Q) + t2 R(q,P,p,Q) (geminal orbitals lCorr), T_D: P, Q
! external, not both OBS virtual; GamF(a,b,c,d) = <E^{ab}_{cd} (F-E0)> (absent:
! zero, closed-shell determinants). fInt: the internal block f_cn of EDDi, the
! same as in GamF, if it is not F(1:nI,1:nI) (absent: F); EDDc has the full F,
! as EBT1 (the internal rows and columns of F cancel in their sum).
! For a closed-shell determinant psi_S = 0 and EBT1+EDDc+EDDi is the exact Hylleraas F12-F12 term (MP2-F12 with
! Q12 = (1-o1)(1-o2) - v1 v2 and the full Fock matrix, no GBC/EBC).
subroutine F12_ExactB_DD(nI,nOrb,nP,lCorr,G2,R,F,Sc,EDDc,EDDi,GamF,fInt)
  integer(kind=iwp), intent(in) :: nI, nOrb, nP
  logical(kind=iwp), intent(in) :: lCorr(nI)
  real(kind=wp), intent(in) :: G2(nI,nI,nI,nI), F(nP,nP), Sc(nI,nI,nI,nI)
  type(RPk_Type), intent(in) :: R
  real(kind=wp), intent(out) :: EDDc, EDDi
  real(kind=wp), intent(in), optional :: GamF(nI,nI,nI,nI), fInt(nI,nI)
  integer(kind=iwp) :: a, b, c, d, g, iq, iR, iT, k, ldX, MaxMem, n2, nG_, nQ, nThr, Q, Q0, Q1, QA, QB, qHi, qLo, sR
  real(kind=wp) :: tw
  real(kind=wp), allocatable :: Cs(:,:,:,:), fC(:,:), Gm(:,:), SD(:,:), X(:,:), XD(:,:), XS(:), Z(:), ZD(:)
  ! Gram-type matrices over the pair space, per column Q of R (one pass over
  ! the packed block). With X = T, XD = T_D and XO = X - XD (support: the
  ! leading rows P = 1..s(Q), s = nP for Q internal, nOrb for Q OBS virtual,
  ! nI for Q CABS; disjoint from that of XD):
  !   Gm = XD^T F XD - X^T F X = -(XS^T Z + ZD^T XS),  SD = XD^T XD - X^T X = -XS^T XS,
  !   XS = X(1:s,:), Z = F(1:s,:) X, ZD = F(1:s,:) XD
  ! (exact; the work per CABS column scales with nI instead of nP). Columns
  ! of equal s are grouped; parallel: each process takes a share qLo..qHi
  n2 = nI*nI
  call F12_Slice(nP,qLo,qHi)
  nQ = max(0,qHi-qLo+1)
  nThr = 1
# ifdef _OPENMP
  nThr = omp_get_max_threads()
# endif
  call mma_allocate(Gm,n2,n2,label='Gm')
  call mma_allocate(SD,n2,n2,label='SD')
  Gm(:,:) = Zero
  SD(:,:) = Zero
  call mma_allocate(Cs,nI,nP,nI,nThr,label='DDCs')
  call mma_maxDBLE(MaxMem)
  ! X, XD (nP), XS, Z, ZD (<= nP) per column: 5 nP n2
  g = max(1,min(max(nQ,1),(MaxMem/2)/max(1,5*nP*n2)))
  ldX = nP*g
  call mma_allocate(X,ldX,n2,label='DDX')
  call mma_allocate(XD,ldX,n2,label='DDXD')
  ! XS, Z, ZD: flat ((P,iq),k) matrices with leading dimension s g
  call mma_allocate(XS,ldX*n2,label='DDXS')
  call mma_allocate(Z,ldX*n2,label='DDZ')
  call mma_allocate(ZD,ldX*n2,label='DDZD')
  ! the three column ranges of equal support s
  do iR=1,3
    select case (iR)
      case (1)
        QA = 1
        QB = nI
        sR = nP
      case (2)
        QA = nI+1
        QB = nOrb
        sR = nOrb
      case default
        QA = nOrb+1
        QB = nP
        sR = nI
    end select
    QA = max(QA,qLo)
    QB = min(QB,qHi)
    do Q0=QA,QB,g
      Q1 = min(QB,Q0+g-1)
      nG_ = Q1-Q0+1
!$omp parallel do default(shared) private(iq,Q,iT,k) schedule(dynamic)
      do iq=1,nG_
        Q = Q0+iq-1
        iT = 1
#       ifdef _OPENMP
        iT = omp_get_thread_num()+1
#       endif
        call RP_Col(R,Q,Cs(:,:,:,iT))
        call Make_X(Q,iq,Cs(:,:,:,iT),X,XD)
        ! XS((P,iq),k) = X(P,iq,k), P = 1..s
        do k=1,n2
          XS(1+sR*(iq-1)+sR*g*(k-1):sR*iq+sR*g*(k-1)) = X(1+nP*(iq-1):sR+nP*(iq-1),k)
        end do
      end do
!$omp end parallel do
      ! a last, partial batch leaves the blocks iq > nG_ of X and XD unset
      ! (stale or never initialized); the GEMMs below run over all g blocks
      ! (unused results), so zero them to keep them finite
      if (nG_ < g) then
        X(nP*nG_+1:ldX,:) = Zero
        XD(nP*nG_+1:ldX,:) = Zero
      end if
      ! Z((P,iq),k) = sum_P' F(P,P') X(P',iq,k): X as an nP x (g n2) matrix,
      ! the result as an s x (g n2) matrix = ((P,iq),k) with leading dim s g
      call dgemm_('N','N',sR,g*n2,nP,One,F,nP,X,nP,Zero,Z,sR)
      call dgemm_('N','N',sR,g*n2,nP,One,F,nP,XD,nP,Zero,ZD,sR)
      call Up_Gemm(XS,Z,sR*g,sR*nG_,-One,Gm)
      call Up_Gemm(ZD,XS,sR*g,sR*nG_,-One,Gm)
      call Up_Gemm(XS,XS,sR*g,sR*nG_,-One,SD)
    end do
  end do
  call mma_deallocate(X)
  call mma_deallocate(XD)
  call mma_deallocate(XS)
  call mma_deallocate(Z)
  call mma_deallocate(ZD)
  call mma_deallocate(Cs)
  ! lower triangles from the upper ones (the diagonal tiles are complete)
  do b=1,n2
    do a=b+1,n2
      if ((a-1)/128 == (b-1)/128) cycle
      Gm(a,b) = Gm(b,a)
      SD(a,b) = SD(b,a)
    end do
  end do
  if (F12_Par()) then
    call F12_GSum(Gm,n2*n2)
    call F12_GSum(SD,n2*n2)
  end if
  EDDc = sum(Gm*reshape(G2,[n2,n2]))
  call mma_deallocate(Gm)
  SD(:,:) = SD(:,:)+reshape(Sc,[n2,n2])
  call mma_allocate(fC,nI,nI,label='DDfC')
  if (present(fInt)) then
    fC(:,:) = fInt(:,:)
  else
    fC(:,:) = F(1:nI,1:nI)
  end if
  EDDi = Zero
  do d=1,nI
    do c=1,nI
      do b=1,nI
        do a=1,nI
          tw = SD(a+nI*(b-1),c+nI*(d-1))
          if (tw == Zero) cycle
          EDDi = EDDi-tw*sum(fC(c,:)*G2(a,b,:,d))
          if (present(GamF)) EDDi = EDDi+Half*tw*GamF(a,b,c,d)
        end do
      end do
    end do
  end do
  call mma_deallocate(fC)
  call mma_deallocate(SD)

  contains

  ! columns of X, XD for Q (position iq of the group, nGr columns):
  ! X((P,iq),(p,q)) = t1 R(p,P,q,Q) + t2 R(q,P,p,Q), C(i,P,j) = R(i,P,j,Q);
  ! T_D: zero for P internal, for Q internal, and for P, Q both OBS virtual
  subroutine Make_X(Qc,iq_,C,Xm,XDm)
    integer(kind=iwp), intent(in) :: Qc, iq_
    real(kind=wp), intent(in) :: C(nI,nP,nI)
    real(kind=wp), intent(inout) :: Xm(ldX,n2), XDm(ldX,n2)
    integer(kind=iwp) :: kk, pp, qq, r0
    r0 = nP*(iq_-1)
    do qq=1,nI
      do pp=1,nI
        kk = pp+nI*(qq-1)
        if (lCorr(pp) .and. lCorr(qq)) then
          Xm(r0+1:r0+nP,kk) = t1*C(pp,:,qq)+t2*C(qq,:,pp)
        else
          Xm(r0+1:r0+nP,kk) = Zero
        end if
        if (Qc <= nI) then
          XDm(r0+1:r0+nP,kk) = Zero
        else
          XDm(r0+1:r0+nP,kk) = Xm(r0+1:r0+nP,kk)
          XDm(r0+1:r0+nI,kk) = Zero
          if (Qc <= nOrb) XDm(r0+nI+1:r0+nOrb,kk) = Zero
        end if
      end do
    end do
  end subroutine Make_X

  ! upper block triangle of C += fac A^T B (k rows, leading dimension ld;
  ! used where the sum of such products is symmetric), tiles of nb columns
  subroutine Up_Gemm(A_,B_,ld,kr,fac,C)
    integer(kind=iwp), intent(in) :: ld, kr
    real(kind=wp), intent(in) :: A_(ld,n2), B_(ld,n2), fac
    real(kind=wp), intent(inout) :: C(n2,n2)
    integer(kind=iwp) :: i0, j0, ni, nj
    integer(kind=iwp), parameter :: nb = 128
    if (kr <= 0) return
    do j0=1,n2,nb
      nj = min(nb,n2-j0+1)
      do i0=1,j0,nb
        ni = min(nb,n2-i0+1)
        call dgemm_('T','N',ni,nj,kr,fac,A_(1,i0),ld,B_(1,j0),ld,One,C(i0,j0),n2)
      end do
    end do
  end subroutine Up_Gemm

end subroutine F12_ExactB_DD

! orbital rotation of one index of A(n1,n2,n3) (the first nU entries of
! index 2): A(:,a,k) <- sum_r A(:,r,k) M(r,a), new orbital a = sum_r old r M(r,a)
subroutine Rot_Index(A,n1,n2,n3,nU,M)
  integer(kind=iwp), intent(in) :: n1, n2, n3, nU
  real(kind=wp), intent(inout) :: A(n1,n2,n3)
  real(kind=wp), intent(in) :: M(nU,nU)
  integer(kind=iwp) :: k
  real(kind=wp), allocatable :: Tm(:,:)
  if (nU == 0) return
  call mma_allocate(Tm,n1,nU,label='RotTm')
  do k=1,n3
    call dgemm_('N','N',n1,nU,nU,One,A(1,1,k),n1,M,nU,Zero,Tm,n1)
    A(:,1:nU,k) = Tm(:,:)
  end do
  call mma_deallocate(Tm)
end subroutine Rot_Index

! all four indices of A(d1,d2,d3,d4) (the first nU entries of each)
subroutine Rot4D(A,d1,d2,d3,d4,M)
  integer(kind=iwp), intent(in) :: d1, d2, d3, d4
  real(kind=wp), intent(inout) :: A(d1,d2,d3,d4)
  real(kind=wp), intent(in) :: M(:,:)
  integer(kind=iwp) :: nU
  nU = size(M,1,kind=iwp)
  call Rot_Index(A,1,d1,d2*d3*d4,nU,M)
  call Rot_Index(A,d1,d2,d3*d4,nU,M)
  call Rot_Index(A,d1*d2,d3,d4,nU,M)
  call Rot_Index(A,d1*d2*d3,d4,1,nU,M)
end subroutine Rot4D

! pseudo-inverse of the (symmetric) 1-RDM in its natural orbitals: the
! singles metric <J|E_ji|J> is singular for an empty natural orbital y
! (E_Ay|J> = 0), and Q_S projects onto span{E_Ai|J>}, i.e. occupations
! > OccThr only (as in F12_Singles_MR); a plain inverse amplified rounding
! noise (H3 CAS(1,2) with an empty active orbital: V exact scattered 1e-4).
! Used by the exact V / MS couplings and the coupling dressing DressS.
subroutine PInv_D1(A,B,n)
  integer(kind=iwp), intent(in) :: n
  real(kind=wp), intent(in) :: A(n,n)
  real(kind=wp), intent(out) :: B(n,n)
  integer(kind=iwp) :: ii, jj
  real(kind=wp), allocatable :: ev(:), Wk(:,:)
  real(kind=wp), parameter :: OccThr = 1.0e-10_wp
  call mma_allocate(Wk,n,n,label='Wk')
  call mma_allocate(ev,n,label='ev')
  Wk(:,:) = A(:,:)
  call F12_Syev(Wk,ev)
  B(:,:) = Zero
  do ii=1,n
    if (ev(ii) <= OccThr) cycle
    do jj=1,n
      B(:,jj) = B(:,jj)+Wk(:,ii)*(Wk(jj,ii)/ev(ii))
    end do
  end do
  call mma_deallocate(Wk)
  call mma_deallocate(ev)
end subroutine PInv_D1

! release the geminal-block cache (after the last state)
subroutine F12_SF2R12_Cache_Free()
  call mma_deallocate(CacheCI,safe='*')
  call mma_deallocate(CacheCS,safe='*')
  call mma_deallocate(CacheCABS,safe='*')
  call RP_Free(CR)
  call mma_deallocate(CY,safe='*')
  call mma_deallocate(CX2,safe='*')
  call mma_deallocate(CTau,safe='*')
  CacheGamma = -One
end subroutine F12_SF2R12_Cache_Free

! [2]_S (Kong, Valeev, J. Chem. Phys. 133, 174126 (2010)), zeroth-order
! Hamiltonian H_D (eq. 26), spin-adapted: first-order space of spin-free
! excitations E_{ay}|0> (as in Molpro CASPT2-F12/MRCI-F12) and the
! spin-averaged Fock operator (the CASPT2 one), valid for any spin
! multiplicity; written per spin of a singlet, gamma = D/2,
! M^x_y = f^i_y gamma^x_i + 1/2 v^{ij}_{yk} lambda^{xk}_{ij}
! = 1/2 (h D + g Gamma)_{generalized Fock}; the first-order equations (15)
!   gamma C f - M C = R,  R(x,b) = -sum_j gamma(x,j) f(j,b) (b in CABS)
! over C(y,a), a in {OBS virtuals, CABS}, are solved in the eigenbasis of f
! (one system per virtual), E = 2 sum C(j,b) f(b,i) gamma(i,j). The systems
! are solved in the natural orbitals of D with occupation > OccThr (an
! empty natural orbital y gives E_{ay}|0> = 0, a zero row and column).
! The spin-orbital variant of the paper (per-spin excitations, spin-
! dependent Fock) differs for open shells and is not spin-adapted
! (supplement f12int/tests/s2_openshell_bf.py: doublets and triplets, both variants).
! Single determinant: the CABS singles of MBPT2. Eq. 26 is the exact
! <0|a^x_b (H_D - E0) a^a_y|0> for a Dyall-type H_D (full interaction
! among the internal orbitals, Fock operator for OBS virtuals and CABS
! including their couplings), verified by brute force (two electrons) in
! supplement f12int/tests/sf2r12_bruteforce.py.
subroutine F12_Singles_MR(nI,nOrb,nP,D1,D2,hI,Goo,FP,lCorr,ES)

  integer(kind=iwp), intent(in) :: nI, nOrb, nP
  real(kind=wp), intent(in) :: D1(nI,nI), D2(nI,nI,nI,nI), hI(nI,nI), Goo(nI,nOrb,nI,nOrb), FP(nP,nP)
  logical(kind=iwp), intent(in) :: lCorr(nI)
  real(kind=wp), intent(out) :: ES
  integer(kind=iwp) :: i, j, k, nV, x, y
  real(kind=wp) :: ESv
  character(len=8) :: EnvS
  real(kind=wp), allocatable :: eps(:), gam(:,:), M(:,:), U(:,:)
  logical(kind=iwp), allocatable :: lAll(:)
  real(kind=wp), parameter :: OccThr = 1.0e-10_wp

  ES = Zero
  nV = nP-nI
  if (nP <= nOrb) return
  call mma_allocate(gam,nI,nI,label='gam')
  call mma_allocate(M,nI,nI,label='M')
  gam(:,:) = Half*D1(:,:)
  do y=1,nI
    do x=1,nI
      M(x,y) = sum(hI(y,:)*D1(x,:))
      do j=1,nI
        do i=1,nI
          do k=1,nI
            M(x,y) = M(x,y)+Goo(y,i,k,j)*D2(x,k,i,j)
          end do
        end do
      end do
    end do
  end do
  M(:,:) = Half*M(:,:)
  ! eigenbasis of f over the virtual space (OBS virtuals + CABS)
  call mma_allocate(U,nV,nV,label='U')
  call mma_allocate(eps,nV,label='eps')
  U(:,:) = FP(nI+1:nP,nI+1:nP)
  call F12_Syev(U,eps)
  ! all internal orbitals (default) and without the frozen ones (the
  ! amplitudes C(y,a) restricted to correlated y: a variational restriction
  ! of the same functional; closed shell = frozen-core MBPT2 singles);
  ! MOLCAS_F12_FCSINGLES=1 uses the latter, e.g. for relativistically
  ! contracted basis sets in a non-relativistic run, where the core singles
  ! mostly repair the core HF error
  call mma_allocate(lAll,nI,label='lAll')
  lAll(:) = .true.
  ES = Solve(lAll)
  call mma_deallocate(lAll)
  ESv = ES
  if (.not. all(lCorr(:))) ESv = Solve(lCorr)
  write(u6,'(4x,a,f20.12)') '[2]_S CABS singles, frozen core excl.:',ESv
  call get_environment_variable('MOLCAS_F12_FCSINGLES',EnvS)
  if (EnvS(1:1) == '1') ES = ESv
  call mma_deallocate(eps)
  call mma_deallocate(U)
  call mma_deallocate(M)
  call mma_deallocate(gam)

  contains

  ! [2]_S with the amplitudes C(y,a) restricted to the internal orbitals y
  ! with lSel(y) (orbitals x, y, i, j of the equations in that subset)
  function Solve(lSel) result(E)
    real(kind=wp) :: E
    logical(kind=iwp), intent(in) :: lSel(nI)
    integer(kind=iwp) :: a, b, iL, infoS, jL, nK, nL
    integer(kind=iwp), allocatable :: iPiv(:), Li(:)
    real(kind=wp), allocatable :: Amat(:,:), C(:,:), Cp(:,:), CpK(:,:), DL(:,:), gK(:,:), gL(:,:), MK(:,:), ML(:,:), occ(:), &
                                  Rh(:,:), RK(:,:), Tmp(:,:), UK(:,:), UN(:,:)
    E = Zero
    nL = count(lSel,kind=iwp)
    if (nL == 0) return
    call mma_allocate(Li,nL,label='Li')
    Li(:) = pack([(iL,iL=1,nI)],lSel)
    call mma_allocate(gL,nL,nL,label='gL')
    call mma_allocate(ML,nL,nL,label='ML')
    call mma_allocate(DL,nL,nL,label='DL')
    do jL=1,nL
      do iL=1,nL
        gL(iL,jL) = gam(Li(iL),Li(jL))
        ML(iL,jL) = M(Li(iL),Li(jL))
        DL(iL,jL) = D1(Li(iL),Li(jL))
      end do
    end do
    ! right-hand side, transformed: Rh(x,a) = sum_b R(x,b) U(b,a)
    call mma_allocate(Rh,nL,nV,label='Rh')
    call mma_allocate(C,nL,nV,label='C')
    C(:,:) = Zero
    do b=nOrb+1,nP
      do iL=1,nL
        C(iL,b-nI) = -sum(gL(iL,:)*FP(Li(:),b))
      end do
    end do
    call F12_DGEMM('N','N',C,U,Rh)
    ! natural orbitals of D (ascending occupations); keep the nK occupied ones
    call mma_allocate(UN,nL,nL,label='UN')
    call mma_allocate(occ,nL,label='occ')
    UN(:,:) = DL(:,:)
    call F12_Syev(UN,occ)
    nK = count(occ(:) > OccThr,kind=iwp)
    call mma_allocate(UK,nL,nK,label='UK')
    UK(:,:) = UN(:,nL-nK+1:nL)
    call mma_allocate(Tmp,nL,nK,label='Tmp')
    call mma_allocate(gK,nK,nK,label='gK')
    call mma_allocate(MK,nK,nK,label='MK')
    call F12_DGEMM('N','N',gL,UK,Tmp)
    call F12_DGEMM('T','N',UK,Tmp,gK)
    call F12_DGEMM('N','N',ML,UK,Tmp)
    call F12_DGEMM('T','N',UK,Tmp,MK)
    call mma_allocate(RK,nK,nV,label='RK')
    call mma_allocate(CpK,nK,nV,label='CpK')
    call F12_DGEMM('T','N',UK,Rh,RK)
    ! (eps_a gamma - M) c_a = Rh(:,a) in the occupied natural orbitals
    call mma_allocate(Amat,nK,nK,label='Amat')
    call mma_allocate(iPiv,nK,label='iPiv')
    do a=1,nV
      Amat(:,:) = eps(a)*gK(:,:)-MK(:,:)
      CpK(:,a) = RK(:,a)
      call dgesv_(nK,1,Amat,nK,iPiv,CpK(:,a),nK,infoS)
      if (infoS /= 0) then
        write(u6,*) 'F12_Singles_MR: singular system for virtual',a,eps(a)
        call Abend()
      end if
    end do
    call mma_deallocate(iPiv)
    call mma_deallocate(Amat)
    call mma_allocate(Cp,nL,nV,label='Cp')
    call F12_DGEMM('N','N',UK,CpK,Cp)
    call mma_deallocate(CpK)
    call mma_deallocate(RK)
    call mma_deallocate(MK)
    call mma_deallocate(gK)
    call mma_deallocate(Tmp)
    call mma_deallocate(UK)
    call mma_deallocate(occ)
    call mma_deallocate(UN)
    ! back: C(y,b) = sum_a Cp(y,a) U(b,a)
    call F12_DGEMM('N','T',Cp,U,C)
    do b=nOrb+1,nP
      do jL=1,nL
        E = E+C(jL,b-nI)*sum(FP(b,Li(:))*gL(:,jL))
      end do
    end do
    E = Two*E
    call mma_deallocate(Cp)
    call mma_deallocate(C)
    call mma_deallocate(Rh)
    call mma_deallocate(DL)
    call mma_deallocate(ML)
    call mma_deallocate(gL)
    call mma_deallocate(Li)
  end function Solve

end subroutine F12_Singles_MR

end module F12_SF2R12

