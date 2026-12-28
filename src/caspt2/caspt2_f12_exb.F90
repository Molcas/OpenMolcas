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
! Exact F12-F12 part of SF-[2]_R12 with fixed SP amplitudes,
!   <psi1|F - E0|psi1>,  psi1 = Omega_J |J>,
! i.e. the Hylleraas functional of Kong, Valeev, JCP 135, 214105, eq. 7,
! without the cumulant/screening approximations of B0, X, Delta (eqs. 9-14)
! and without the neglect of <psi1|Omega F_N|0> (eq. 8). Only the RI
! (CABS) approximations remain, as for the other F12 terms.
!
! psi1 = psi_D + psi_S:
!   psi_D = 1/2 T^{pq}_{PQ} E^{PQ}_{pq}|0>, P, Q external (OBS virtual or
!           CABS, not both OBS virtual),
!   psi_S = sum_{A,p} E_{Ap} chi^A_p |0>, A CABS, chi^A_p = sum_{x,q} T^{pq}_{Ax}
!           E_{xq} - s_{Ap}, x internal (internal-CABS pairs and the
!           singles projector), s_{Aq} = sum_p T^{pq}_{Ap} + c_{Aq},
!   T^{pq}_{PQ} = sum_rs t^{pq}_{rs} <PQ|f12|rs> (SP amplitudes).
! With E^{PQ}_{pq} = E_Pp E_Qq and E_pA E_Bq -> delta_AB E_pq between
! states without external electrons:
!   <psi1|F-E0|psi1> = DD_ext + DD_int + DS + SS,
!   DD_ext = Gamma.(T_D f T_D) = EB_T1 + Gamma.(T_D f T_D - T f T)    (EB_T1:
!            complete-basis term of B0, the rest over the RI space P),
!   DD_int = 1/2 S_D.<E^{ab}_{cd} F'> - S_D(a,b,c,d) f_cn Gamma^{ab}_{nd},
!            S_D = Sc + (T_D.T_D - T.T)  (Sc: complete f12^2),
!   DS     = 2 sum f_Rm T^{p'q'}_{RA} <E^{p'q'}_{mp} chi^A_p>,
!   SS     = sum f_AB <chi^A_p|E_pq|chi^B_q>
!          + sum_A <chi^A_p|E_pq F' - f_qn E_pn|chi^A_q>,
! F' = F - E0 acting on the right; all internal expectation values are
! products of at most three E's, with or without F' at the right end:
!   P1..P3 = <E..E>, P1F..P3F = <E..E F'>.
! <X F'> = <0|X|0'>, |0'> = (sum f_tu E_tu + 2 sum_i f_ii - E0)|0> (a CI
! vector, MKTG3 transition RDMs) + sum f_ti <X E_ti> (core -> active, by
! Wick's theorem). With several active partitions (RAS and GAS references)
! f_tu between different partitions is left out of F, as in the H0 of
! CASPT2 (pseudo-canonical orbitals per partition): |0'> then stays in the
! CI space of the reference, where GETSGM2 and MKTG3 are exact. Kept, it
! would take |0'> out of that space. Validated term by term against the
! RI-model brute force (supplement f12int/tests/sf2r12_openshell_bf.py,
! option exactb).
! The three-E tables (3-RDM level) are kept as sparse lists in the CASPT2
! orbitals (core orbitals doubly occupied: only core-balanced index
! patterns), the six-index amplitude contractions are evaluated at their
! non-zero entries; with NO truncation the amplitude side is rotated back
! to the CASPT2 orbitals. Memory O(nCABS nI^3 + nI^4 + nnz), no nI^6 arrays.
!
! F12-F12 coupling between two states (MS-CASPT2-F12, I /= J):
!   B(I,J) = <psi1_I|F - E0_J|psi1_J>,  F, E0 of the ket state J,
! with the same formulas over transition tables: <I|..|J> and <I|..|J'>,
! |J'> = (F - E0_J)|J>; the bra singles s_I from the RDMs of I (<I|..|I>),
! the ket singles s_J; DS (no F' and no symmetry between bra and ket) as
! <psi_D,I|F|psi_S,J> + <psi_D,J|F|psi_S,I> (tables <I|..|J>, s_J and
! <J|..|I>, s_I); DD_ext(T1) = complete-basis B0 tensor . Gamma^{IJ}.
! The symmetrization of HEFF (MLTCTL) then gives (B(I,J) + B(J,I))/2, i.e.
! the Fock operators and E0 of both states averaged. Not with NO
! truncation (state-specific geminal generators).

module CASPT2_F12_ExB

use caspt2_module, only: ISCF, MxCI, NAPART, NAPORB, NASHT, NCONF, NFRO, NISH, NSTATE, nSym
use BLAS_wrappers, only: ddot_, dgemm_
use Constants, only: Zero, One, Two, Half
use Definitions, only: wp, iwp, u6

implicit none
private

! the sets of active transition RDMs: 0 = <I|..|J>, 1 = <I|..|J'>, and
! for I /= J: 2 = <J|..|I>, 3 = <I|..|I> (I = J: <0|..|0>, <0|..|0'>);
! iS0: the set of the plain (no F') tables evaluated by Prod
integer(kind=iwp) :: iS0 = 0, nAs = 0, nCo = 0
real(kind=wp) :: Ov(0:3)
real(kind=wp), allocatable :: A1(:,:,:), A2(:,:,:,:,:), A3(:,:), fPC(:,:)

public :: CASPT2_F12_ExactB, F12_Read_CI_Pair, F12_Wick_RDM

contains

! EF = <psi1_I|F - E0_J|psi1_J> (IState = JState: the exact F12-F12 term
! of the state; else the coupling B(I,J)), see the module header
subroutine CASPT2_F12_ExactB(MSt,IState,JState,EF)

  use F12_RPack, only: RP_Col
  use F12_SF2R12, only: F12_ExactB_DD, F12_MS_Data, F12_TT, PInv_D1, Rot_Index
  use CI_Lib_Info, only: CI_Lib_Space
  use Index_Functions, only: nTri3_Elem
# ifdef _OPENMP
  use omp_lib, only: omp_get_max_threads, omp_get_thread_num
# endif
  use stdalloc, only: mma_allocate, mma_deallocate

  ! MSt: data of the ket state J kept by F12_SF2R12_Driver
  type(F12_MS_Data), intent(in) :: MSt
  integer(kind=iwp), intent(in) :: IState, JState
  real(kind=wp), intent(out) :: EF
  integer(kind=iwp) :: a, ab, b, c, d, e, i, iL, iT, Lev(64), nA, nI, nO, nP, nR, nTG3, nThr, p, q, x
  real(kind=wp) :: E0, EBT1, EDDc, EDDi, EDS, ESS
  logical(kind=iwp) :: Diag, Rot
  integer(kind=iwp), allocatable :: I3(:,:), I3F(:,:), I3x(:,:)
  real(kind=wp), allocatable :: CI(:), CIb(:), CIp(:), Cq(:,:,:), CRe(:,:,:,:), D1B(:,:), D2B(:,:,:,:), fD(:,:), fI(:,:), &
                                GIJ(:,:,:,:), Mm(:,:), Ms(:,:), MT(:,:), P1(:,:), P1F(:,:), P1Fn(:,:), P1n(:,:), P1x(:,:), &
                                P2(:,:,:,:), P2F(:,:,:,:), P2Fn(:,:,:,:), P2n(:,:,:,:), P2x(:,:,:,:), Q1(:,:), Q2(:,:,:,:), &
                                Q2x(:,:,:,:), sA(:,:), sB(:,:), SG(:), TAm(:,:), TRe(:,:,:), Um(:,:), UT(:,:), V3(:), V3F(:), &
                                V3x(:), W0(:,:), Wb(:,:), Wk(:,:), YRe(:,:,:)
  real(kind=wp), parameter :: t1 = 0.375_wp, t2 = 0.125_wp

  EF = Zero
  nI = MSt%nI
  nO = MSt%nOrb
  nP = MSt%nP
  nA = nP-nO
  nCo = sum(NFRO(1:nSym)+NISH(1:nSym))
  nAs = NASHT
  Rot = allocated(MSt%U)
  Diag = IState == JState
  iS0 = 0
  if (Rot .and. (.not. Diag)) then
    write(u6,*) 'CASPT2_F12_ExactB: no coupling between states with NO truncation'
    call Abend()
  end if
  if (nAs > size(Lev,kind=iwp)) then
    write(u6,*) 'CASPT2_F12_ExactB: too many active orbitals'
    call Abend()
  end if

  ! internal Fock block in the CASPT2 orbitals (the RDMs are evaluated there)
  call mma_allocate(fI,nI,nI,label='fI')
  call mma_allocate(fPC,nI,nI,label='fPC')
  fI(:,:) = MSt%F(1:nI,1:nI)
  fPC(:,:) = fI(:,:)
  if (Rot) then
    call mma_allocate(Mm,nI,nI,label='Mm')
    Mm(:,:) = matmul_(MSt%U,fI,'N','N')
    fPC(:,:) = matmul_(Mm,MSt%U,'N','T')
    call mma_deallocate(Mm)
  end if
  ! the elements between different active partitions are not part of H0
  call mma_allocate(fD,nI,nI,label='fD')
  call Part_Fock(fPC,fD)
  if (any(fD(:,:) /= Zero)) then
    if (Diag) write(u6,'(4x,a,es10.2)') 'F12 exact B: max |f_tu| between active partitions (not in H0):',maxval(abs(fD(:,:)))
    fPC(:,:) = fPC(:,:)-fD(:,:)
    if (Rot) then
      ! in the natural orbitals: U^T fD U
      call mma_allocate(Mm,nI,nI,label='Mm')
      Mm(:,:) = matmul_(MSt%U,fD,'T','N')
      fD(:,:) = matmul_(Mm,MSt%U,'N','N')
      call mma_deallocate(Mm)
    end if
    fI(:,:) = fI(:,:)-fD(:,:)
  end if
  call mma_deallocate(fD)

  ! ---- active transition RDMs: set 0 <0|..|0>, set 1 <0|..|0'>
  nTG3 = max(1,nTri3_Elem(nAs**2))
  call mma_allocate(A1,[1,max(nAs,1)],[1,max(nAs,1)],[0,3],label='A1')
  call mma_allocate(A2,[1,max(nAs,1)],[1,max(nAs,1)],[1,max(nAs,1)],[1,max(nAs,1)],[0,3],label='A2')
  call mma_allocate(A3,[1,nTG3],[0,3],label='A3')
  A1(:,:,:) = Zero
  A2(:,:,:,:,:) = Zero
  A3(:,:) = Zero
  Ov(:) = Zero
  call mma_allocate(CI,MxCI,label='CI')
  call mma_allocate(CIb,MxCI,label='CIb')
  call mma_allocate(CIp,MxCI,label='CIp')
  call mma_allocate(SG,MxCI,label='SG')
  CI(:) = Zero
  CIb(:) = Zero
  ! CI = ket |J>, CIb = bra |I> (in the orbitals of J, as in HEFVAL)
  call F12_Read_CI_Pair(IState,JState,size(CI,kind=iwp),CIb,CI)
  ! (also for ISCF /= 0, where nothing is read and CI was set above)
  if (Diag) CIb(:) = CI(:)
  call MKTG3(CI_Lib_Space(1)%STSym,CI_Lib_Space(1)%STSym,CIb,CI,Ov(0),A1(:,:,0),A2(:,:,:,:,0),nTG3,A3(:,0))
  if (.not. Diag) then
    call MKTG3(CI_Lib_Space(1)%STSym,CI_Lib_Space(1)%STSym,CI,CIb,Ov(2),A1(:,:,2),A2(:,:,:,:,2),nTG3,A3(:,2))
    call MKTG3(CI_Lib_Space(1)%STSym,CI_Lib_Space(1)%STSym,CIb,CIb,Ov(3),A1(:,:,3),A2(:,:,:,:,3),nTG3,A3(:,3))
  end if
  ! E0 = <J|F|J> = sum f_pq D_pq (state RDM of the CASPT2 orbitals)
  E0 = Zero
  if (Diag) then
    do i=1,nCo
      E0 = E0+Two*fPC(i,i)
    end do
    do p=1,nAs
      do q=1,nAs
        E0 = E0+fPC(nCo+p,nCo+q)*A1(p,q,0)
      end do
    end do
  else
    ! (no rotation for I /= J: MSt%D1 in the CASPT2 orbitals)
    E0 = sum(fPC(:,:)*MSt%D1(:,:))
  end if
  if ((ISCF == 0) .and. (nAs > 0)) then
    ! |0'_CAS> = (sum_tu f_tu E_tu + 2 sum_i f_ii - E0)|0>
    do iL=1,nAs
      Lev(CI_Lib_Space(1)%L2Act(iL)) = iL
    end do
    CIp(1:NCONF) = (Two*sum([(fPC(i,i),i=1,nCo)])-E0)*CI(1:NCONF)
    do p=1,nAs
      do q=1,nAs
        if (fPC(nCo+p,nCo+q) == Zero) cycle
        if (CI_Lib_Space(1)%ISm(Lev(p)) /= CI_Lib_Space(1)%ISm(Lev(q))) cycle
        call GETSGM2(Lev(p),Lev(q),CI_Lib_Space(1)%STSym,CI,NCONF,SG,MxCI)
        CIp(1:NCONF) = CIp(1:NCONF)+fPC(nCo+p,nCo+q)*SG(1:NCONF)
      end do
    end do
    call MKTG3(CI_Lib_Space(1)%STSym,CI_Lib_Space(1)%STSym,CIb,CIp,Ov(1),A1(:,:,1),A2(:,:,:,:,1),nTG3,A3(:,1))
  end if
  ! (ISCF /= 0: single closed-shell/high-spin CSF, |0'_CAS> = 0)
  call mma_deallocate(CI)
  call mma_deallocate(CIb)
  call mma_deallocate(CIp)
  call mma_deallocate(SG)
  if (Diag) write(u6,'(4x,a,es10.2)') 'F12 exact B: <0|F-E0|0> (CAS part, must vanish) :',Ov(1)

  ! ---- tables over the internal orbitals, in the CASPT2 orbitals: P1, P2
  !      (and F') dense, P3, P3F as sparse lists (core orbitals doubly
  !      occupied: each core orbital must occur as often as creator as as
  !      annihilator, P3F: one extra core creator from f_ti E_ti)
  call mma_allocate(P1,nI,nI,label='P1')
  call mma_allocate(P1F,nI,nI,label='P1F')
  call mma_allocate(P2,nI,nI,nI,nI,label='P2')
  call mma_allocate(P2F,nI,nI,nI,nI,label='P2F')
  do b=1,nI
    do a=1,nI
      P1(a,b) = Prod(1,[a,b,0,0,0,0],.false.)
      P1F(a,b) = Prod(1,[a,b,0,0,0,0],.true.)
      do d=1,nI
        do c=1,nI
          P2(a,b,c,d) = Prod(2,[a,b,c,d,0,0],.false.)
          P2F(a,b,c,d) = Prod(2,[a,b,c,d,0,0],.true.)
        end do
      end do
    end do
  end do
  call Sparse3(.false.,I3,V3)
  call Sparse3(.true.,I3F,V3F)
  if (Diag) write(u6,'(4x,a,2i12,a,i14)') 'F12 exact B: non-zero 3-RDM table entries (E, E F) :',size(V3,kind=iwp), &
                                          size(V3F,kind=iwp),' of',nI**6
  ! I /= J: plain tables <J|..|I> (second half of DS), RDMs of the bra state I
  if (.not. Diag) then
    call mma_allocate(P1x,nI,nI,label='P1x')
    call mma_allocate(P2x,nI,nI,nI,nI,label='P2x')
    call mma_allocate(D1B,nI,nI,label='D1B')
    call mma_allocate(D2B,nI,nI,nI,nI,label='D2B')
    iS0 = 2
    do b=1,nI
      do a=1,nI
        P1x(a,b) = Prod(1,[a,b,0,0,0,0],.false.)
        do d=1,nI
          do c=1,nI
            P2x(a,b,c,d) = Prod(2,[a,b,c,d,0,0],.false.)
          end do
        end do
      end do
    end do
    call Sparse3(.false.,I3x,V3x)
    ! D1B(a,b) = <I|E_ab|I>, D2B(a,b,c,d) = <I|E^{ab}_{cd}|I> (as MSt%D1, MSt%D2)
    do b=1,nI
      do a=1,nI
        D1B(a,b) = GamS(3,1,[a,0,0,0],[b,0,0,0])
        do d=1,nI
          do c=1,nI
            D2B(a,b,c,d) = GamS(3,2,[a,b,0,0],[c,d,0,0])
          end do
        end do
      end do
    end do
    iS0 = 0
  end if
  call mma_deallocate(A1)
  call mma_deallocate(A2)
  call mma_deallocate(A3)
  if (Diag .and. (.not. Rot) .and. (nAs > 0)) call Check_Singles()

  ! NO copies for the doubly external part (F12_ExactB_DD works in the NOs)
  call mma_allocate(P1n,nI,nI,label='P1n')
  call mma_allocate(P1Fn,nI,nI,label='P1Fn')
  call mma_allocate(P2n,nI,nI,nI,nI,label='P2n')
  call mma_allocate(P2Fn,nI,nI,nI,nI,label='P2Fn')
  P1n(:,:) = P1(:,:)
  P1Fn(:,:) = P1F(:,:)
  P2n(:,:,:,:) = P2(:,:,:,:)
  P2Fn(:,:,:,:) = P2F(:,:,:,:)
  if (Rot) then
    call Rot_N(P1n,2,MSt%U)
    call Rot_N(P1Fn,2,MSt%U)
    call Rot_N(P2n,4,MSt%U)
    call Rot_N(P2Fn,4,MSt%U)
  end if
  if (Diag) write(u6,'(4x,a,2es10.2)') 'F12 exact B: |P1 - D1|, |Gamma(P2) - D2|           :', &
                                       maxval(abs(P1n-transpose(MSt%D1))),Gam_Check()
  ! Gamma^{IJ}(a,b,c,d) = <I|E^{ab}_{cd}|J> = P2(a,c,b,d) - d_cb P1(a,d)
  if (.not. Diag) then
    call mma_allocate(GIJ,nI,nI,nI,nI,label='GIJ')
    call Make_Gam(P1n,P2n,GIJ)
  end if

  ! ---- DD_ext correction and DD_int (shared with the closed-shell MBPT2 limit)
  call mma_allocate(Q2,nI,nI,nI,nI,label='Q2')
  do d=1,nI
    do c=1,nI
      do b=1,nI
        do a=1,nI
          Q2(a,b,c,d) = P2Fn(a,c,b,d)-merge(P1Fn(a,d),Zero,c == b)
        end do
      end do
    end do
  end do
  if (Diag) then
    call F12_ExactB_DD(nI,nO,nP,MSt%Corr,MSt%D2,MSt%R,MSt%F,MSt%Sc,EDDc,EDDi,Q2,fI)
    EBT1 = MSt%EBT1
  else
    call F12_ExactB_DD(nI,nO,nP,MSt%Corr,GIJ,MSt%R,MSt%F,MSt%Sc,EDDc,EDDi,Q2,fI)
    EBT1 = F12_TT(nI,MSt%Corr,MSt%T1,GIJ)
    call mma_deallocate(GIJ)
  end if
  call mma_deallocate(Q2)
  call mma_deallocate(P1n)
  call mma_deallocate(P1Fn)
  call mma_deallocate(P2n)
  call mma_deallocate(P2Fn)

  ! TAm(A,(x,p,q)) = T^{pq}_{Ax} = t1 R(p,A,q,x) + t2 R(q,A,p,x) (CABS rows only)
  call mma_allocate(TAm,max(nA,1),nI**3,label='TAm')
  TAm(:,:) = Zero
  if (nA > 0) then
    call mma_allocate(Cq,nI,nA,nI,label='Cq')
    do x=1,nI
      ! Cq(p,A,q) = R(p,A,q,x) (column slab of the packed R)
      call RP_Col(MSt%R,x,Cq,nO+1,nP)
      do q=1,nI
        do p=1,nI
          if (.not. (MSt%Corr(p) .and. MSt%Corr(q))) cycle
          TAm(1:nA,x+nI*(p-1+nI*(q-1))) = t1*Cq(p,:,q)+t2*Cq(q,:,p)
        end do
      end do
    end do
    call mma_deallocate(Cq)
  end if

  ! ---- singles part s(A,q) = sum_p T^{pq}_{Ap} + c(A,q),
  !      c(A,i) = sum_{pq,k,j} T^{pq}_{Ak} Di(i,j) Gamma^{jk}_{pq}
  ! (ket: RDMs of J; bra sB: RDMs of I)
  call mma_allocate(sA,max(nA,1),nI,label='sA')
  call Make_s(MSt%D1,MSt%D2,sA)
  call mma_allocate(sB,max(nA,1),nI,label='sB')
  if (Diag) then
    sB(:,:) = sA(:,:)
  else
    call Make_s(D1B,D2B,sB)
    call mma_deallocate(D1B)
    call mma_deallocate(D2B)
  end if

  ! U(A,m,p',q') = sum_R f_Rm T_D(R,A,p',q'), T_D(R,A,a,b) = t1 R(a,R,b,A) + t2 R(b,R,a,A)
  call mma_allocate(Um,max(nA,1),nI**3,label='Um')
  ! per CABS orbital A = nO+e: column slab C(a,R,b) = R(a,R,b,A) (R = nI+1..nP),
  ! TRe(R,(a,b)) = t1 C(a,R,b) + t2 C(b,R,a), Y(m,(a,b)) = sum_R f(R,m) TRe(R,(a,b))
  Um(:,:) = Zero
  nR = nP-nI
  if ((nA > 0) .and. (nR > 0)) then
    nThr = 1
#   ifdef _OPENMP
    nThr = omp_get_max_threads()
#   endif
    call mma_allocate(CRe,nI,nR,nI,nThr,label='CRe')
    call mma_allocate(TRe,nR,nI*nI,nThr,label='TRe')
    call mma_allocate(YRe,nI,nI*nI,nThr,label='YRe')
!$omp parallel do default(shared) private(e,iT,a,b,ab) schedule(dynamic)
    do e=1,nA
      iT = 1
#     ifdef _OPENMP
      iT = omp_get_thread_num()+1
#     endif
      call RP_Col(MSt%R,nO+e,CRe(:,:,:,iT),nI+1,nP)
      do b=1,nI
        do a=1,nI
          ab = a+nI*(b-1)
          if (MSt%Corr(a) .and. MSt%Corr(b)) then
            TRe(:,ab,iT) = t1*CRe(a,:,b,iT)+t2*CRe(b,:,a,iT)
          else
            TRe(:,ab,iT) = Zero
          end if
        end do
      end do
      call dgemm_('T','N',nI,nI*nI,nR,One,MSt%F(nI+1,1),nP,TRe(1,1,iT),nR,Zero,YRe(1,1,iT),nI)
      ! Um(e,(m,a,b)) = Y(m,(a,b))
      do ab=1,nI*nI
        Um(e,1+nI*(ab-1):nI*ab) = YRe(:,ab,iT)
      end do
    end do
!$omp end parallel do
    call mma_deallocate(CRe)
    call mma_deallocate(TRe)
    call mma_deallocate(YRe)
  end if

  ! the amplitude side to the CASPT2 orbitals (the RDM tables stay there:
  ! a rotation would destroy the sparsity of P3); with W_NO . P_NO =
  ! (W_NO x U^T) . P_C, fPC = U f U^T the Fock matrix in the same basis
  if (Rot) then
    call mma_allocate(UT,nI,nI,label='UT')
    UT(:,:) = transpose(MSt%U)
    call Rot_Ops(TAm)
    call Rot_Ops(Um)
    call Rot_Index(sA,size(sA,1,kind=iwp),nI,1,nI,UT)
    call Rot_Index(sB,size(sB,1,kind=iwp),nI,1,nI,UT)
    call mma_deallocate(UT)
  end if
  ! Gamma^{ab}_{mp} = P2(a,m,b,p) - d_mb P1(a,p) in the CASPT2 orbitals
  call mma_allocate(Q2,nI,nI,nI,nI,label='Q2')
  call Make_Gam(P1,P2,Q2)

  ! ---- DS = 2 sum U(A,m,p',q') [T(A,x,p,q) Y3(p',q',m,p,x,q) - s(A,p) Gamma(p',q',m,p)],
  !      Y3(p',q',m,p,x,q) = P3(p',m,q',p,x,q) - d_mq' P2(p',p,x,q),
  !      V(m,a,b;x,p,q) = sum_A U(A,m,a,b) T(A,x,p,q) evaluated where needed;
  !      I /= J: <psi_D,I|F|psi_S,J> + <psi_D,J|F|psi_S,I>
  if (Diag) then
    EDS = Two*DS_Part(V3,I3,P2,Q2,sA)
  else
    EDS = DS_Part(V3,I3,P2,Q2,sA)
    call mma_allocate(Q2x,nI,nI,nI,nI,label='Q2x')
    call Make_Gam(P1x,P2x,Q2x)
    EDS = EDS+DS_Part(V3x,I3x,P2x,Q2x,sB)
    call mma_deallocate(Q2x)
    call mma_deallocate(P1x)
    call mma_deallocate(P2x)
    call mma_deallocate(I3x)
    call mma_deallocate(V3x)
  end if
  call mma_deallocate(Um)

  ! ---- SS: M = f_AB with the plain tables, M = 1 with the F' combinations
  !      W(q',x',p,q,x,q'') = sum T(A,x',p,q') M_AB T(B,x,q,q'') (evaluated at
  !      the non-zero P3 entries); Wb((x',p,q'),q) (ket s); Wk(p,(x,q,q''))
  !      (bra s), W0 (both)
  !   F' combinations (f symmetric; X x_k f = mode-k product):
  !      W: P3F + P3 x_5 f - P3 x_6 f - P3 x_4 f;  Wb: P2F - P2 x_4 f
  !      Wk: P2F + P2 x_3 f - P2 x_4 f - P2 x_2 f;  W0: P1F - P1 x_2 f
  !   W . (P3 x_k f) = (W x_k f) . P3, and modes 4, 5, 6 belong to the right
  !   factor: T'' = T x_x f - T x_q'' f - T x_q f
  call mma_allocate(Q1,nI,nI,label='Q1')
  call mma_allocate(MT,max(nA,1),nI**3,label='MT')
  call mma_allocate(Ms,max(nA,1),nI,label='Ms')
  call mma_allocate(Wb,nI**3,nI,label='Wb')
  call mma_allocate(Wk,nI,nI**3,label='Wk')
  call mma_allocate(W0,nI,nI,label='W0')
  ESS = Zero
  ! M = f_AB
  call dgemm_('N','N',nA,nI**3,nA,One,MSt%F(nO+1,nO+1),nP,TAm,max(nA,1),Zero,MT,max(nA,1))
  call dgemm_('N','N',nA,nI,nA,One,MSt%F(nO+1,nO+1),nP,sA,max(nA,1),Zero,Ms,max(nA,1))
  call Make_W()
  ESS = ESS+Contract3(V3,I3,MT)-Contract_b(P2)-Contract_k(P2)+sum(W0*P1)
  ! M = 1, F' combinations
  MT(:,:) = TAm(:,:)
  Ms(:,:) = sA(:,:)
  call Make_W()
  ESS = ESS+Contract3(V3F,I3F,TAm)
  ! T'' (in MT)
  MT(:,:) = Zero
  call Mode_T(1,One)
  call Mode_T(3,-One)
  call Mode_T(2,-One)
  ESS = ESS+Contract3(V3,I3,MT)
  Q2(:,:,:,:) = P2F(:,:,:,:)
  call Mode_Add(P2,Q2,4,4,-One)
  ESS = ESS-Contract_b(Q2)
  Q2(:,:,:,:) = P2F(:,:,:,:)
  call Mode_Add(P2,Q2,4,3,One)
  call Mode_Add(P2,Q2,4,4,-One)
  call Mode_Add(P2,Q2,4,2,-One)
  ESS = ESS-Contract_k(Q2)
  Q1(:,:) = P1F(:,:)
  call Mode_Add(P1,Q1,2,2,-One)
  ESS = ESS+sum(W0*Q1)
  call mma_deallocate(Q2)
  call mma_deallocate(Q1)
  call mma_deallocate(MT)
  call mma_deallocate(Ms)
  call mma_deallocate(Wb)
  call mma_deallocate(Wk)
  call mma_deallocate(W0)
  call mma_deallocate(TAm)
  call mma_deallocate(sA)
  call mma_deallocate(sB)
  call mma_deallocate(P1)
  call mma_deallocate(P1F)
  call mma_deallocate(P2)
  call mma_deallocate(P2F)
  call mma_deallocate(I3)
  call mma_deallocate(V3)
  call mma_deallocate(I3F)
  call mma_deallocate(V3F)
  call mma_deallocate(fI)
  call mma_deallocate(fPC)

  EF = EBT1+EDDc+EDDi+EDS+ESS
  if (Diag) then
    write(u6,'(4x,a,5f16.10)') 'F12 exact B: DD_ext(T1), DD_ext corr, DD_int, DS, SS:',EBT1,EDDc,EDDi,EDS,ESS
  else
    write(u6,'(4x,a,i0,a,i0,a,5es14.6)') 'F12 exact B(',IState,',',JState,'): DD_ext(T1), corr, DD_int, DS, SS:',EBT1, &
                                         EDDc,EDDi,EDS,ESS
  end if

  contains

  ! op(Aa) op(Bb) by DGEMM (MATMUL is not allowed)
  function matmul_(Aa,Bb,ta,tb) result(Cc)
    real(kind=wp), intent(in) :: Aa(:,:), Bb(:,:)
    real(kind=wp) :: Cc(size(Aa,1),size(Bb,2))
    character, intent(in) :: ta, tb
    call dgemm_(ta,tb,size(Aa,1,kind=iwp),size(Bb,2,kind=iwp),size(Aa,2,kind=iwp),One,Aa,size(Aa,1,kind=iwp),Bb, &
                size(Bb,1,kind=iwp),Zero,Cc,size(Aa,1,kind=iwp))
  end function matmul_

  ! The [2]_S correction (F12_Singles_MR) replaces <0|a+_x (H-E) a_y|0> by the
  ! commutator <0|a+_x [H,a_y]|0>, i.e. it leaves out N(x,y) = <0|E_xy (H-E)|0>.
  ! For active x, y N vanishes if |0> is an eigenvector of H in a space closed
  ! under E_xy: a CAS, not RAS and GAS references (x, y in different
  ! partitions) nor the rotated states of XMS. Print max |N|, in the CASPT2
  ! orbitals, H = sum h_tu E_tu + 1/2 sum (tu|vw) (E_tu E_vw - d_uv E_tw)
  subroutine Check_Singles()
    integer(kind=iwp) :: ie, t, u, v
    real(kind=wp) :: Eref
    real(kind=wp), allocatable :: hE(:,:), xN(:,:)
    ! hE(t,w) = h_tw - 1/2 sum_u (tu|uw)
    call mma_allocate(hE,nI,nI,label='hE')
    hE(:,:) = MSt%hI(:,:)
    do u=1,nI
      hE(:,:) = hE(:,:)-Half*MSt%Goo(:,u,u,1:nI)
    end do
    Eref = sum(hE(:,:)*P1(:,:))
    do v=1,nI
      do u=1,nI
        do t=1,nI
          Eref = Eref+Half*sum(MSt%Goo(t,u,v,1:nI)*P2(t,u,v,:))
        end do
      end do
    end do
    call mma_allocate(xN,nI,nI,label='xN')
    xN(:,:) = -Eref*P1(:,:)
    do v=1,nI
      do u=1,nI
        xN(:,:) = xN(:,:)+hE(u,v)*P2(:,:,u,v)
      end do
    end do
    ! P3 entries: <E_o1o2 E_o3o4 E_o5o6>
    do ie=1,size(V3,kind=iwp)
      xN(I3(1,ie),I3(2,ie)) = xN(I3(1,ie),I3(2,ie))+Half*MSt%Goo(I3(3,ie),I3(4,ie),I3(5,ie),I3(6,ie))*V3(ie)
    end do
    write(u6,'(4x,a,es10.2)') '[2]_S: max |<0|E_xy (H-E)|0>| (active, neglected)  :',maxval(abs(xN(nCo+1:nI,nCo+1:nI)))
    call mma_deallocate(hE)
    call mma_deallocate(xN)
  end subroutine Check_Singles

  ! fOff(p,q) = fIn(p,q) for active p, q in different partitions of the
  ! reference (RAS1/RAS2/RAS3 or the GAS spaces), else zero. The active
  ! orbitals are ordered by symmetry, then by partition (NAPORB)
  subroutine Part_Fock(fIn,fOff)
    real(kind=wp), intent(in) :: fIn(nI,nI)
    real(kind=wp), intent(out) :: fOff(nI,nI)
    integer(kind=iwp) :: iSym, kP, n, n0, nS
    fOff(:,:) = Zero
    n0 = nCo
    do iSym=1,nSym
      nS = sum(NAPORB(1:NAPART,iSym))
      fOff(n0+1:n0+nS,n0+1:n0+nS) = fIn(n0+1:n0+nS,n0+1:n0+nS)
      do kP=1,NAPART
        n = NAPORB(kP,iSym)
        fOff(n0+1:n0+n,n0+1:n0+n) = Zero
        n0 = n0+n
      end do
    end do
  end subroutine Part_Fock

  ! Gm(a,b,c,d) = <E^{ab}_{cd}> = X2(a,c,b,d) - d_cb X1(a,d)
  subroutine Make_Gam(X1,X2,Gm)
    real(kind=wp), intent(in) :: X1(nI,nI), X2(nI,nI,nI,nI)
    real(kind=wp), intent(out) :: Gm(nI,nI,nI,nI)
    integer(kind=iwp) :: i1, i2, i3, i4
    do i4=1,nI
      do i3=1,nI
        do i2=1,nI
          do i1=1,nI
            Gm(i1,i2,i3,i4) = X2(i1,i3,i2,i4)-merge(X1(i1,i4),Zero,i3 == i2)
          end do
        end do
      end do
    end do
  end subroutine Make_Gam

  ! singles part sx(A,q) = sum_p T^{pq}_{Ap} + c(A,q) of the state with the
  ! RDMs D1x, D2x: c(A,i) = sum_{pq,x,j} T^{pq}_{Ax} Di(i,j) Gamma^{jx}_{pq}
  subroutine Make_s(D1x,D2x,sx)
    real(kind=wp), intent(in) :: D1x(nI,nI), D2x(nI,nI,nI,nI)
    real(kind=wp), intent(out) :: sx(:,:)
    integer(kind=iwp) :: ii, pp, qq, xx
    real(kind=wp) :: tw
    real(kind=wp), allocatable :: cA(:,:), Di(:,:)
    call mma_allocate(Di,nI,nI,label='Di')
    call PInv_D1(D1x,Di,nI)
    call mma_allocate(cA,max(nA,1),nI,label='cA')
    sx(:,:) = Zero
    cA(:,:) = Zero
    do qq=1,nI
      do pp=1,nI
        if (.not. (MSt%Corr(pp) .and. MSt%Corr(qq))) cycle
        sx(1:nA,qq) = sx(1:nA,qq)+TAm(1:nA,pp+nI*(pp-1+nI*(qq-1)))
        do ii=1,nI
          do xx=1,nI
            tw = sum(Di(ii,:)*D2x(:,xx,pp,qq))
            if (tw /= Zero) cA(1:nA,ii) = cA(1:nA,ii)+TAm(1:nA,xx+nI*(pp-1+nI*(qq-1)))*tw
          end do
        end do
      end do
    end do
    sx(:,:) = sx(:,:)+cA(:,:)
    call mma_deallocate(cA)
    call mma_deallocate(Di)
  end subroutine Make_s

  ! sum U(A,m,p',q') [T(A,x,p,q) Y3(p',q',m,p,x,q) - sx(A,p) Gx(p',q',m,p)]
  ! (one half of DS: bra psi_D, ket psi_S with singles sx; tables V3x/I3x =
  ! P3, P2x, Gx = Gamma of the same bra/ket pair)
  function DS_Part(V3y,I3y,P2y,Gy,sx) result(Ev)
    real(kind=wp) :: Ev
    real(kind=wp), intent(in) :: V3y(:), P2y(nI,nI,nI,nI), Gy(nI,nI,nI,nI), sx(:,:)
    integer(kind=iwp), intent(in) :: I3y(:,:)
    integer(kind=iwp) :: aa, bb, mm, nn, pp, qq, xx
    real(kind=wp) :: E1
    real(kind=wp), allocatable :: Sb(:,:), Vr(:,:), Zr(:,:)
    E1 = Zero
!$omp parallel do default(shared) private(nn,aa,mm,bb,pp,xx,qq) reduction(+:E1) schedule(static)
    do nn=1,size(V3y,kind=iwp)
      ! P3(a,m,b,p,x,q)
      aa = I3y(1,nn)
      mm = I3y(2,nn)
      bb = I3y(3,nn)
      pp = I3y(4,nn)
      xx = I3y(5,nn)
      qq = I3y(6,nn)
      E1 = E1+V3y(nn)*ddot_(nA,Um(1,mm+nI*(aa-1+nI*(bb-1))),1,TAm(1,xx+nI*(pp-1+nI*(qq-1))),1)
    end do
!$omp end parallel do
    Ev = E1
    if (nA == 0) return
    ! - sum_{a,b} V(b,a,b;x,p,q) P2(a,p,x,q): P2 does not depend on b ->
    ! Sb(A,a) = sum_b U(A,b,a,b), Vr((x,p,q),a) = sum_A TAm(A,(x,p,q)) Sb(A,a)
    call mma_allocate(Sb,nA,nI,label='Sb')
    Sb(:,:) = Zero
    do aa=1,nI
      do bb=1,nI
        Sb(:,aa) = Sb(:,aa)+Um(1:nA,bb+nI*(aa-1+nI*(bb-1)))
      end do
    end do
    call mma_allocate(Vr,nI**3,nI,label='Vr')
    call dgemm_('T','N',nI**3,nI,nA,One,TAm,max(nA,1),Sb,nA,Zero,Vr,nI**3)
    call mma_deallocate(Sb)
    do aa=1,nI
      do qq=1,nI
        do pp=1,nI
          do xx=1,nI
            Ev = Ev-Vr(xx+nI*(pp-1+nI*(qq-1)),aa)*P2y(aa,pp,xx,qq)
          end do
        end do
      end do
    end do
    call mma_deallocate(Vr)
    ! - sum U(A,m,a,b) s(A,p) Gamma(a,b,m,p): Zr((m,a,b),p) = U^T s
    call mma_allocate(Zr,nI**3,nI,label='Zr')
    call dgemm_('T','N',nI**3,nI,nA,One,Um,max(nA,1),sx,size(sx,1,kind=iwp),Zero,Zr,nI**3)
    do pp=1,nI
      do bb=1,nI
        do aa=1,nI
          do mm=1,nI
            Ev = Ev-Zr(mm+nI*(aa-1+nI*(bb-1)),pp)*Gy(aa,bb,mm,pp)
          end do
        end do
      end do
    end do
    call mma_deallocate(Zr)
  end function DS_Part

  ! max |Gamma from P2/P1 - D2| (NO copies), Gamma^{ab}_{cd} = P2(a,c,b,d) - d_cb P1(a,d)
  function Gam_Check() result(dv)
    real(kind=wp) :: dv
    integer(kind=iwp) :: i1, i2, i3, i4
    dv = Zero
    do i4=1,nI
      do i3=1,nI
        do i2=1,nI
          do i1=1,nI
            dv = max(dv,abs(P2n(i1,i3,i2,i4)-merge(P1n(i1,i4),Zero,i3 == i2)-MSt%D2(i1,i2,i3,i4)))
          end do
        end do
      end do
    end do
  end function Gam_Check

  ! all n indices of A (n = 2, 4) with Rot_Index and M
  subroutine Rot_N(Aa,nn,Mr)
    integer(kind=iwp), intent(in) :: nn
    real(kind=wp), intent(inout) :: Aa(nI**nn)
    real(kind=wp), intent(in) :: Mr(nI,nI)
    integer(kind=iwp) :: kk
    do kk=1,nn
      call Rot_Index(Aa,nI**(kk-1),nI,nI**(nn-kk),nI,Mr)
    end do
  end subroutine Rot_N

  ! the three internal indices of Op(A,i,j,k) with UT
  subroutine Rot_Ops(Op)
    real(kind=wp), intent(inout) :: Op(:,:)
    integer(kind=iwp) :: n1
    n1 = size(Op,1,kind=iwp)
    call Rot_Index(Op,n1,nI,nI*nI,nI,UT)
    call Rot_Index(Op,n1*nI,nI,nI,nI,UT)
    call Rot_Index(Op,n1*nI*nI,nI,1,nI,UT)
  end subroutine Rot_Ops

  ! Bo += fac * (Aa x_k f): Bo(..,i_k,..) += fac sum_m Aa(..,m,..) f(m,i_k)
  ! (f = fPC, the Fock matrix of the CASPT2 orbitals)
  subroutine Mode_Add(Aa,Bo,nn,kk,fac)
    integer(kind=iwp), intent(in) :: nn, kk
    real(kind=wp), intent(in) :: Aa(nI**nn), fac
    real(kind=wp), intent(inout) :: Bo(nI**nn)
    integer(kind=iwp) :: l, n1, n3
    n1 = nI**(kk-1)
    n3 = nI**(nn-kk)
    do l=0,n3-1
      call dgemm_('N','N',n1,nI,nI,fac,Aa(1+l*n1*nI),n1,fPC,nI,One,Bo(1+l*n1*nI),n1)
    end do
  end subroutine Mode_Add

  ! MT += fac * (TAm x_k f) over internal index k (1..3) of TAm(A,i1,i2,i3)
  ! (blocks of n1 = nA' nI^(k-1) rows, nA' = leading dimension)
  subroutine Mode_T(kk,fac)
    integer(kind=iwp), intent(in) :: kk
    real(kind=wp), intent(in) :: fac
    integer(kind=iwp) :: jc, l, n1, n3
    n1 = size(TAm,1,kind=iwp)*nI**(kk-1)
    n3 = nI**(3-kk)
    do l=0,n3-1
      ! first column of block l
      jc = 1+l*nI**kk
      call dgemm_('N','N',n1,nI,nI,fac,TAm(1,jc),n1,fPC,nI,One,MT(1,jc),n1)
    end do
  end subroutine Mode_T

  ! Wb, Wk, W0 from MT = M T (nA x nI^3) and Ms = M s (ket singles s_J; bra sB = s_I)
  subroutine Make_W()
    call dgemm_('T','N',nI**3,nI,nA,One,TAm,max(nA,1),Ms,max(nA,1),Zero,Wb,nI**3)
    call dgemm_('T','N',nI,nI**3,nA,One,sB,max(nA,1),MT,max(nA,1),Zero,Wk,nI)
    call dgemm_('T','N',nI,nI,nA,One,sB,max(nA,1),Ms,max(nA,1),Zero,W0,nI)
  end subroutine Make_W

  ! sum W(q',x',p,q,x,q'') X3(q',x',p,q,x,q'') over the non-zero entries of
  ! X3, W = sum_A TAm(A,(x',p,q')) Rt(A,(x,q,q''))
  function Contract3(Vx,Ix,Rt) result(Ev)
    real(kind=wp) :: Ev
    real(kind=wp), intent(in) :: Vx(:), Rt(max(nA,1),nI**3)
    integer(kind=iwp), intent(in) :: Ix(:,:)
    integer(kind=iwp) :: ic, ir, k
    real(kind=wp) :: E1
    E1 = Zero
!$omp parallel do default(shared) private(k,ir,ic) reduction(+:E1) schedule(static)
    do k=1,size(Vx,kind=iwp)
      ! i1=q', i2=x', i3=p, i4=q, i5=x, i6=q''
      ir = Ix(2,k)+nI*(Ix(3,k)-1+nI*(Ix(1,k)-1))
      ic = Ix(5,k)+nI*(Ix(4,k)-1+nI*(Ix(6,k)-1))
      E1 = E1+Vx(k)*ddot_(nA,TAm(1,ir),1,Rt(1,ic),1)
    end do
!$omp end parallel do
    Ev = E1
  end function Contract3

  ! sum Wb(q',x',p,q) X2(q',x',p,q)
  function Contract_b(X2) result(Ev)
    real(kind=wp) :: Ev
    real(kind=wp), intent(in) :: X2(nI,nI,nI,nI)
    integer(kind=iwp) :: i1, i2, i3, i4
    Ev = Zero
    do i4=1,nI
      do i3=1,nI
        do i2=1,nI
          do i1=1,nI
            Ev = Ev+Wb(i2+nI*(i3-1+nI*(i1-1)),i4)*X2(i1,i2,i3,i4)
          end do
        end do
      end do
    end do
  end function Contract_b

  ! sum Wk(p,q,x,q'') X2(p,q,x,q'')
  function Contract_k(X2) result(Ev)
    real(kind=wp) :: Ev
    real(kind=wp), intent(in) :: X2(nI,nI,nI,nI)
    integer(kind=iwp) :: i1, i2, i3, i4
    Ev = Zero
    do i4=1,nI
      do i3=1,nI
        do i2=1,nI
          do i1=1,nI
            Ev = Ev+Wk(i1,i3+nI*(i2-1+nI*(i4-1)))*X2(i1,i2,i3,i4)
          end do
        end do
      end do
    end do
  end function Contract_k

  ! non-zero entries of <E_o1o2 E_o3o4 E_o5o6 [F']> (Prod) as a list:
  ! creators o1, o3, o5, annihilators o2, o4, o6; with the core orbitals
  ! 1..nCo doubly occupied an entry vanishes unless every core orbital
  ! occurs as often among the creators as among the annihilators (F': or
  ! once more among the creators, f_ti E_ti with i core). Annihilators are
  ! therefore active or a core orbital among the creators.
  subroutine Sparse3(WithF,Ix,Vx)
    logical(kind=iwp), intent(in) :: WithF
    integer(kind=iwp), allocatable, intent(out) :: Ix(:,:)
    real(kind=wp), allocatable, intent(out) :: Vx(:)
    integer(kind=iwp) :: ip, j1, j2, j3, k1, k3, k5, kk, L(64), nCnt, nL, nTot, o(6)
    real(kind=wp) :: v
    logical(kind=iwp) :: Fill
    nTot = 0
    do ip=1,2
      Fill = ip == 2
      if (Fill) then
        call mma_allocate(Ix,6,max(nTot,1),label='I3')
        call mma_allocate(Vx,max(nTot,1),label='V3')
        nCnt = 0
      end if
      do k5=1,nI
        o(5) = k5
        do k3=1,nI
          o(3) = k3
          do k1=1,nI
            o(1) = k1
            ! candidates for the annihilators: active, core among creators
            nL = 0
            do kk=nCo+1,nI
              nL = nL+1
              L(nL) = kk
            end do
            do kk=1,5,2
              if (o(kk) > nCo) cycle
              if (any(L(nAs+1:nL) == o(kk))) cycle
              nL = nL+1
              L(nL) = o(kk)
            end do
            do j3=1,nL
              o(6) = L(j3)
              do j2=1,nL
                o(4) = L(j2)
                do j1=1,nL
                  o(2) = L(j1)
                  if (.not. Balanced(o,WithF)) cycle
                  if (.not. Fill) then
                    nTot = nTot+1
                    cycle
                  end if
                  v = Prod(3,o,WithF)
                  if (v == Zero) cycle
                  nCnt = nCnt+1
                  Ix(:,nCnt) = o(:)
                  Vx(nCnt) = v
                end do
              end do
            end do
          end do
        end do
      end do
    end do
    ! shrink to the non-zero entries
    call Shrink(Ix,Vx,nCnt)
  end subroutine Sparse3

  ! core balance (annihilator cores are among the creator cores)
  function Balanced(o,WithF) result(Ok)
    logical(kind=iwp) :: Ok
    integer(kind=iwp), intent(in) :: o(6)
    logical(kind=iwp), intent(in) :: WithF
    integer(kind=iwp) :: dExtra, kk, ll, na, nc
    dExtra = 0
    Ok = .true.
    ! every core orbital among the six indices: no more annihilators than creators
    do kk=1,6
      if (o(kk) > nCo) cycle
      nc = 0
      na = 0
      do ll=1,5,2
        if (o(ll) == o(kk)) nc = nc+1
        if (o(ll+1) == o(kk)) na = na+1
      end do
      if (na > nc) then
        Ok = .false.
        return
      end if
    end do
    ! number of core creators minus core annihilators
    do kk=1,5,2
      if (o(kk) <= nCo) dExtra = dExtra+1
      if (o(kk+1) <= nCo) dExtra = dExtra-1
    end do
    if (WithF) then
      Ok = (dExtra == 0) .or. (dExtra == 1)
    else
      Ok = dExtra == 0
    end if
  end function Balanced

  ! keep the first n entries of the sparse list (Ix(6,:), Vx)
  subroutine Shrink(Ix,Vx,n)
    integer(kind=iwp), allocatable, intent(inout) :: Ix(:,:)
    real(kind=wp), allocatable, intent(inout) :: Vx(:)
    integer(kind=iwp), intent(in) :: n
    integer(kind=iwp), allocatable :: It(:,:)
    real(kind=wp), allocatable :: Vt(:)
    call mma_allocate(It,6,n,label='I3s')
    call mma_allocate(Vt,n,label='V3s')
    It(:,1:n) = Ix(:,1:n)
    Vt(1:n) = Vx(1:n)
    call mma_deallocate(Ix)
    call mma_deallocate(Vx)
    call mma_allocate(Ix,6,n,label='I3')
    call mma_allocate(Vx,n,label='V3')
    Ix(:,:) = It(:,:)
    Vx(:) = Vt(:)
    call mma_deallocate(It)
    call mma_deallocate(Vt)
  end subroutine Shrink

end subroutine CASPT2_F12_ExactB

! <0|E_{o1 o2} E_{o3 o4} ... [F']|0> for n = 1..3 E's (pairs in o(1:2n)),
! normal ordered from the right: E_pq E^C_A = E^{pC}_{qA} + sum_m d_{q c_m} E^{C[m->p]}_A
function Prod(nE,o,WithF) result(V)
  real(kind=wp) :: V
  integer(kind=iwp), intent(in) :: nE, o(6)
  logical(kind=iwp), intent(in) :: WithF
  integer(kind=iwp) :: a(4), c(4)
  c(:) = 0
  a(:) = 0
  c(1) = o(2*nE-1)
  a(1) = o(2*nE)
  V = Zero
  call Expand(nE-1,1,c,a,One,V)
  contains
  ! Acc += cf <E^{cc}_{aa} ...>: recursive normal ordering of the product of
  ! single excitations (level lv, slot k) into RDM elements (GamS/GamF)
  recursive subroutine Expand(lv,k,cc,aa,cf,Acc)
    integer(kind=iwp), intent(in) :: lv, k, cc(4), aa(4)
    real(kind=wp), intent(in) :: cf
    real(kind=wp), intent(inout) :: Acc
    integer(kind=iwp) :: aw(4), cw(4), m_, p_, q_
    if (lv == 0) then
      if (WithF) then
        Acc = Acc+cf*GamF(k,cc,aa)
      else
        Acc = Acc+cf*GamS(iS0,k,cc,aa)
      end if
      return
    end if
    p_ = o(2*lv-1)
    q_ = o(2*lv)
    cw(:) = 0
    aw(:) = 0
    cw(1) = p_
    aw(1) = q_
    cw(2:k+1) = cc(1:k)
    aw(2:k+1) = aa(1:k)
    call Expand(lv-1,k+1,cw,aw,cf,Acc)
    do m_=1,k
      if (cc(m_) /= q_) cycle
      cw(1:k) = cc(1:k)
      cw(m_) = p_
      call Expand(lv-1,k,cw,aa,cf,Acc)
    end do
  end subroutine Expand
end function Prod

! <0|E^{c}_{a} F'|0> = <0|E^c_a|0'_CAS> + sum_{t,i} f_ti <0|E^c_a E_ti|0>,
! E^c_a E_ti = E^{c t}_{a i} + sum_m d_{a_m t} E^{c}_{a[m->i]}
function GamF(k,c,a) result(G)
  real(kind=wp) :: G
  integer(kind=iwp), intent(in) :: k, c(4), a(4)
  integer(kind=iwp) :: aw(4), cw(4), i, m, t
  G = GamS(1,k,c,a)
  do i=1,nCo
    do t=nCo+1,nCo+nAs
      if (fPC(t,i) == Zero) cycle
      cw(:) = c(:)
      aw(:) = a(:)
      cw(k+1) = t
      aw(k+1) = i
      G = G+fPC(t,i)*GamS(0,k+1,cw,aw)
      do m=1,k
        if (a(m) /= t) cycle
        aw(1:k) = a(1:k)
        aw(m) = i
        G = G+fPC(t,i)*GamS(0,k,c,aw)
      end do
    end do
  end do
end function GamF

! spin-free <0|E^{c1..ck}_{a1..ak}|X> (set is of A1-A3, e.g. 0: X = 0,
! 1: X = 0'_CAS) over the internal orbitals (see F12_Wick_RDM)
function GamS(is,k,c,a) result(G)
  real(kind=wp) :: G
  integer(kind=iwp), intent(in) :: is, k, c(4), a(4)
  G = F12_Wick_RDM(k,c,a,nCo,nAs,size(A3,1,kind=iwp),Ov(is),A1(:,:,is),A2(:,:,:,:,is),A3(:,is))
end function GamS

! spin-free RDM element <0|E^{c1..ck}_{a1..ak}|X> (k <= 3 with active
! indices only after the reduction) over internal orbitals 1..nCore
! (doubly occupied core), then nAct active ones, from the active-space
! tables Ov = <0|X>, T1(t,u) = <0|E_tu|X>, T2(t,u,v,x) = <0|E_tuvx|X> and
! T3 (packed as get_tg3_index), by Wick's theorem for the core: a core
! creation index in slot a contracted with an equal annihilation index in
! slot b gives 2 x (k-1)-RDM (a = b) or -1 x (k-1)-RDM with the
! annihilation index of slot a moved to slot b. Used for the transition
! RDMs of the MS couplings (F12_HOmega) and the exact B (CASPT2_F12_ExactB).
recursive function F12_Wick_RDM(k,c,a,nCore,nAct,nT3,Ov,T1,T2,T3) result(G)
  real(kind=wp) :: G
  integer(kind=iwp), intent(in) :: k, c(:), a(:), nCore, nAct, nT3
  real(kind=wp), intent(in) :: Ov, T1(max(nAct,1),max(nAct,1)), T2(max(nAct,1),max(nAct,1),max(nAct,1),max(nAct,1)), T3(nT3)
  integer(kind=iwp) :: aw(size(c)), cw(size(c)), ia, ib, it(size(c)), ix, jj, kk
  G = Zero
  if (k == 0) then
    G = Ov
    return
  end if
  ia = 0
  do jj=1,k
    if (c(jj) <= nCore) then
      ia = jj
      exit
    end if
  end do
  if (ia == 0) then
    ! no core creation index: a core annihilation index gives zero
    do jj=1,k
      if (a(jj) <= nCore) return
    end do
    if (nAct == 0) return
    do jj=1,k
      it(jj) = c(jj)-nCore
    end do
    select case (k)
      case (1)
        G = T1(it(1),a(1)-nCore)
      case (2)
        G = T2(it(1),a(1)-nCore,it(2),a(2)-nCore)
      case (3)
        call get_tg3_index(it(1),a(1)-nCore,it(2),a(2)-nCore,it(3),a(3)-nCore,nAct,ix)
        G = T3(ix)
      case default
        write(u6,*) 'F12_Wick_RDM: active 4-RDM required'
        call Abend()
    end select
    return
  end if
  do ib=1,k
    if (a(ib) /= c(ia)) cycle
    cw(:) = 0
    aw(:) = 0
    jj = 0
    do kk=1,k
      if (kk == ia) cycle
      jj = jj+1
      cw(jj) = c(kk)
      ! the annihilation index of slot ia moves to slot ib (ib /= ia)
      aw(jj) = merge(a(ia),a(kk),(kk == ib) .and. (ib /= ia))
    end do
    if (ib == ia) then
      G = G+Two*F12_Wick_RDM(k-1,cw,aw,nCore,nAct,nT3,Ov,T1,T2,T3)
    else
      G = G-F12_Wick_RDM(k-1,cw,aw,nCore,nAct,nT3,Ov,T1,T2,T3)
    end if
  end do
end function F12_Wick_RDM

! CI vectors of the roots IState (CIa) and JState (CIb) from LUCIEX (as
! HEFVAL; equal roots: CIb = CIa). Nothing is read for ISCF /= 0 (closed
! shell or high-spin reference: the arrays stay as given).
subroutine F12_Read_CI_Pair(IState,JState,nCI,CIa,CIb)
  use caspt2_global, only: IDTCEX, LUCIEX
  integer(kind=iwp), intent(in) :: IState, JState, nCI
  real(kind=wp), intent(inout) :: CIa(nCI), CIb(nCI)
  integer(kind=iwp) :: i, IDCI
  real(kind=wp) :: dummy(1)
  if (ISCF /= 0) return
  IDCI = IDTCEX(1)
  do i=1,NSTATE
    if (i == IState) then
      call ddafile(LUCIEX,2,CIa,NCONF,IDCI)
      if (i == JState) CIb(1:NCONF) = CIa(1:NCONF)
    else if (i == JState) then
      call ddafile(LUCIEX,2,CIb,NCONF,IDCI)
    else
      call ddafile(LUCIEX,0,dummy,NCONF,IDCI)
    end if
  end do
end subroutine F12_Read_CI_Pair

end module CASPT2_F12_ExB
