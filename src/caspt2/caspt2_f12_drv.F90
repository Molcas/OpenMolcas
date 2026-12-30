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

! Entry points of CASPT2-F12 called from the CASPT2 program (caspt2,
! eqctl2): energy correction per state, RHS dressing, MS couplings.

! F12 for CASPT2 (GATEWAY keyword F12): SF-[2]_R12 correction for the
! current state (Kong, Valeev 2011; F12_SF2R12) from the CASPT2 orbitals
! (CMOPT2, PCO basis of the CI vector) and the exact active RDMs of the
! state (GAMMA1, GAMMA2 of POLY3). Internal orbitals: frozen, inactive,
! active; frozen orbitals are not correlated by the geminals.
! CASPT2_F12 is called for state JState before its CASPT2 equations are
! solved (EQCTL2): it computes EF12S = SF-[2]_R12 + [2]_S (added by the
! caller to the CASPT2 energy and, for MS, to the diagonal of HEFF) and the
! coupling operator that dresses the RHS (CASPT2_F12_Dress_RHS, undone by
! CASPT2_F12_Undress). The F12 couplings between states (MS/XMS/RMS) are
! added to HEFF by CASPT2_F12_MS after MCCTL.

module CASPT2_F12_Drv

use CASPT2_F12_Dress, only: DressOn, DressS, DressT, F12_Coul_Dress, F12_Exch_Dress, F12_FIMO_Dress, F12_HOmega, F12MS, F12Opt, &
                            iCaseSav, IVECSAV, nIDr, nInac, offA, offFI, offS
use EQSOLV, only: IVECC2, IVECW
use caspt2_global, only: CMOPT2, DMIX, FIFA, FIMO, LUONEM, Weight
use caspt2_module, only: EPSA, EPSE, EPSI, EREF, FockType, IAD1M, IFMSCOUP, IFSADREF, MState, NAPART, NAPORB, NASHT, NASUP, NBAS, &
                         NDEL, NFRO, NG1, NG2, NINDEP, NISH, NISUP, NLYROOT, NOMX, NSSH, NSTATE, NSYM, POTNUC
use F12_SF2R12, only: F12_MS_Free, F12_SF2R12_Cache_Free, F12_SF2R12_Driver
use CASPT2_F12_ExB, only: CASPT2_F12_ExactB
use Index_Functions, only: iTri, nTri_Elem
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two, Four
use Definitions, only: wp, iwp, u6

implicit none
private

public :: CASPT2_F12, CASPT2_F12_Dress_RHS, CASPT2_F12_MS, CASPT2_F12_Undress, CASPT2_F12_VExact

contains

! add the F12 coupling to the RHS (contravariant) on vector iVec (IVECW): all cases, or
! only the doubly external ones if MOLCAS_F12_NOSEMI=1 (development aid);
! the undressed blocks are saved on RHS vector IVECSAV (7, otherwise only a
! temporary of DENS, after MCCTL)
subroutine CASPT2_F12_Dress_RHS(iVec)

  use Exch_Hook_Mod, only: Coul_Hook, Exch_Hook

  integer(kind=iwp), intent(in) :: iVec
  integer(kind=iwp) :: ICASE, iCase0, ISYM, lg1, lg2, NAS, NERI, NFD, NIS
  logical(kind=iwp) :: Semi
  character(len=8) :: EnvC
  real(kind=wp), allocatable :: ERI(:), FD(:), SCR(:)

  if (.not. DressOn) return
  call get_environment_variable('MOLCAS_F12_NOSEMI',EnvC)
  Semi = EnvC(1:1) /= '1'
  NERI = NOMX**2
  call mma_allocate(ERI,2*NERI,label='ERI')
  call mma_allocate(SCR,NERI,label='SCR')
  NFD = size(FIMO,kind=iwp)
  call mma_allocate(FD,NFD,label='FD')
  call F12_FIMO_Dress(FD,NFD)
  ! all blocks of the scratch vector exist (builders skip empty cases)
  call RHS_ZERO(IVECC2)
  Exch_Hook => F12_Exch_Dress
  Coul_Hook => F12_Coul_Dress
  if (NASHT > 0) then
    if (Semi) then
      call MKRHSA(IVECC2,FD,NFD,ERI,2*NERI,SCR,NERI)
      call MKRHSB(IVECC2,ERI,2*NERI,SCR,NERI)
      call MKRHSC(IVECC2,FD,NFD,ERI,2*NERI,SCR,NERI)
      call MKRHSD(IVECC2,FD,NFD,ERI(1:NERI),NERI,ERI(NERI+1:),NERI,SCR,NERI)
      call MKRHSE(IVECC2,ERI(1:NERI),NERI,ERI(NERI+1:),NERI,SCR,NERI)
    end if
    call MKRHSF(IVECC2,ERI(1:NERI),NERI,ERI(NERI+1:),NERI,SCR,NERI)
    call MKRHSG(IVECC2,ERI(1:NERI),NERI,ERI(NERI+1:),NERI,SCR,NERI)
  end if
  call MKRHSH(IVECC2,ERI(1:NERI),NERI,ERI(NERI+1:),NERI,SCR,NERI)
  nullify(Exch_Hook)
  nullify(Coul_Hook)
  iCase0 = 8
  if (Semi) iCase0 = 1
  iCaseSav = iCase0
  do ICASE=iCase0,13
    do ISYM=1,NSYM
      NAS = NASUP(ISYM,ICASE)
      NIS = NISUP(ISYM,ICASE)
      ! blocks without independent configurations are not written by MKRHS*
      if ((NAS*NIS == 0) .or. (NINDEP(ISYM,ICASE) == 0)) cycle
      call RHS_ALLO(NAS,NIS,lg1)
      call RHS_ALLO(NAS,NIS,lg2)
      call RHS_READ(NAS,NIS,lg1,ICASE,ISYM,IVECC2)
      call RHS_READ(NAS,NIS,lg2,ICASE,ISYM,iVec)
      ! keep the undressed RHS (H only) for the MS couplings <I|H|T_J>
      ! (HEFVAL contracts T_J with IVECW), restored by CASPT2_F12_Undress
      call RHS_SAVE(NAS,NIS,lg2,ICASE,ISYM,IVECSAV)
      call RHS_DAXPY(NAS,NIS,One,lg1,lg2)
      call RHS_SAVE(NAS,NIS,lg2,ICASE,ISYM,iVec)
      call RHS_FREE(lg1)
      call RHS_FREE(lg2)
    end do
  end do
  call mma_deallocate(ERI)
  call mma_deallocate(SCR)
  call mma_deallocate(FD)
  if (Semi) then
    write(u6,'(4x,a)') 'F12: RHS dressed with the geminal coupling, doubly external and semi-internal (CASPT2-F12)'
  else
    write(u6,'(4x,a)') 'F12: doubly external RHS dressed with the geminal coupling (CASPT2-F12, no semi-internal)'
  end if

end subroutine CASPT2_F12_Dress_RHS

! end of the dressing for the current state (after EQCTL2, before MCCTL):
! restore the undressed RHS on IVECW, since HEFVAL uses IVECW as the
! representation of H for the MS couplings <I|H|T_J>
subroutine CASPT2_F12_Undress()
  integer(kind=iwp) :: ICASE, ISYM, lg1, NAS, NIS
  do ICASE=iCaseSav,13
    do ISYM=1,NSYM
      NAS = NASUP(ISYM,ICASE)
      NIS = NISUP(ISYM,ICASE)
      if ((NAS*NIS == 0) .or. (NINDEP(ISYM,ICASE) == 0)) cycle
      call RHS_ALLO(NAS,NIS,lg1)
      call RHS_READ(NAS,NIS,lg1,ICASE,ISYM,IVECSAV)
      call RHS_SAVE(NAS,NIS,lg1,ICASE,ISYM,IVECW)
      call RHS_FREE(lg1)
    end do
  end do
  iCaseSav = 14
  DressOn = .false.
  call mma_deallocate(DressT,safe='*')
  call mma_deallocate(DressS,safe='*')
end subroutine CASPT2_F12_Undress

! JState: the state; EF12S: SF-[2]_R12 + [2]_S of the state (see the header)
subroutine CASPT2_F12(JState,EF12S)

  use Orbital_Spaces, only: NASH
  use F12_Union, only: F12_Union_Free, F12_Union_Init, iOffU, nUT
  use F12_Transform, only: F12_Use_DF
  use F12_MP2F12, only: F12_Gamma
  use F12_Kernel_Data, only: STG_nGauss
  use Basis_Info, only: nBas_Aux

  integer(kind=iwp), intent(in) :: JState
  real(kind=wp), intent(out) :: EF12S
  integer(kind=iwp) :: i, iEx12, iOff, iSym, j, k, m, nActOff, nC, nCABS, nDiff, nI, nS, t, u, v, x
  real(kind=wp) :: EB, EBX, ED, Eel, EF12, ES, EV, EVc, EX, TC_, TW0, TW1, TW2
  logical(kind=iwp) :: Found12, MSCoup
  real(kind=wp), allocatable :: CI_(:,:), CS_(:,:), D1(:,:), D2(:,:,:,:), DFockU(:,:), FObs(:,:), G1(:), G2(:)
  logical(kind=iwp), allocatable :: lCorr(:)

  nInac = sum(NFRO(1:nSym)+NISH(1:nSym))
  nI = nInac+NASHT
  nS = sum(NSSH(1:nSym)+NDEL(1:nSym))

  nDiff = 0
  call IniSew(.true.,nDiff)
  call F12_Union_Init(.true.)
  F12_Use_DF = sum(nBas_Aux(0:nSym-1)) > 0
  ! GATEWAY options F12NGauss and F12Exact
  call qpg_iScalar('F12 NGauss',Found12)
  if (Found12) call Get_iScalar('F12 NGauss',STG_nGauss)
  call qpg_iScalar('F12 Exact',Found12)
  if (Found12) then
    call Get_iScalar('F12 Exact',iEx12)
    if (iEx12 /= 0) F12_Use_DF = .false.
  end if

  ! orbitals in the union AO basis: internal (frozen+inactive, then active) and the rest
  call mma_allocate(CI_,nUT,nI,label='CI_')
  call mma_allocate(CS_,nUT,max(nS,1),label='CS_')
  call mma_allocate(lCorr,nI,label='lCorr')
  CI_(:,:) = Zero
  CS_(:,:) = Zero
  lCorr(:) = .true.
  i = 0
  iOff = 0
  do iSym=1,nSym
    do m=1,NFRO(iSym)+NISH(iSym)
      i = i+1
      CI_(iOffU(iSym-1)+1:iOffU(iSym-1)+NBAS(iSym),i) = CMOPT2(iOff+(m-1)*NBAS(iSym)+1:iOff+m*NBAS(iSym))
      if (m <= NFRO(iSym)) lCorr(i) = .false.
    end do
    iOff = iOff+NBAS(iSym)**2
  end do
  iOff = 0
  do iSym=1,nSym
    nC = NFRO(iSym)+NISH(iSym)
    do m=nC+1,nC+NASH(iSym)
      i = i+1
      CI_(iOffU(iSym-1)+1:iOffU(iSym-1)+NBAS(iSym),i) = CMOPT2(iOff+(m-1)*NBAS(iSym)+1:iOff+m*NBAS(iSym))
    end do
    iOff = iOff+NBAS(iSym)**2
  end do
  j = 0
  iOff = 0
  do iSym=1,nSym
    nC = NFRO(iSym)+NISH(iSym)+NASH(iSym)
    do m=nC+1,NBAS(iSym)
      j = j+1
      CS_(iOffU(iSym-1)+1:iOffU(iSym-1)+NBAS(iSym),j) = CMOPT2(iOff+(m-1)*NBAS(iSym)+1:iOff+m*NBAS(iSym))
    end do
    iOff = iOff+NBAS(iSym)**2
  end do

  ! RDMs over the internal orbitals: D1(x,y) = <a+_x a_y>, D2(p,q,r,s) = <a+_p a+_q a_s a_r>
  call mma_allocate(D1,nI,nI,label='D1')
  call mma_allocate(D2,nI,nI,nI,nI,label='D2')
  D1(:,:) = Zero
  D2(:,:,:,:) = Zero
  call mma_allocate(G1,max(NG1,1),label='G1')
  call mma_allocate(G2,max(NG2,1),label='G2')
  if (NASHT > 0) then
    call PT2_GET(NG1,'GAMMA1',G1)
    call PT2_GET(NG2,'GAMMA2',G2)
  end if
  nActOff = nInac
  ! G1 is the NASHT x NASHT active block, column by column
  do u=1,NASHT
    D1(nActOff+1:nActOff+NASHT,nActOff+u) = G1(1+NASHT*(u-1):NASHT*u)
  end do
  ! active: GAMMA2(t,u,v,x) = <E_tuvx> = <a+_t a+_v a_x a_u>  ->  D2(t,v,u,x)
  do x=1,NASHT
    do v=1,NASHT
      do u=1,NASHT
        do t=1,NASHT
          D2(nActOff+t,nActOff+v,nActOff+u,nActOff+x) = G2(t+NASHT*(u-1+NASHT*(v-1+NASHT*(x-1))))
        end do
      end do
    end do
  end do
  do i=1,nInac
    D1(i,i) = Two
    do j=1,nInac
      D2(i,j,i,j) = D2(i,j,i,j)+Four
      D2(i,j,j,i) = D2(i,j,j,i)-Two
    end do
    do t=nActOff+1,nI
      do u=nActOff+1,nI
        D2(i,t,i,u) = D2(i,t,i,u)+Two*D1(t,u)
        D2(t,i,u,i) = D2(t,i,u,i)+Two*D1(t,u)
        D2(i,t,u,i) = D2(i,t,u,i)-D1(t,u)
        D2(t,i,i,u) = D2(t,i,i,u)-D1(t,u)
      end do
    end do
  end do
  call mma_deallocate(G1)
  call mma_deallocate(G2)

  write(u6,'(/,a)') repeat('*',80)
  write(u6,'(2x,a,i0)') 'SF-[2]_R12 correction (F12), state ',MState(JState)
  write(u6,'(a)') repeat('-',80)
  write(u6,'(4x,a,f8.4)') 'geminal exponent gamma              :',F12_Gamma
  write(u6,'(4x,a,i0,a)') 'Slater geminal fit                  : STG-',STG_nGauss,'G'
  write(u6,'(4x,a,3i6)') 'internal (frozen+inactive), active  :',nInac,NASHT
  if (F12_Use_DF) write(u6,'(4x,a)') 'F12 integrals by robust density fitting (RI basis of GATEWAY)'
  call mma_deallocate(DressT,safe='*')
  call mma_deallocate(DressS,safe='*')
  call mma_allocate(DressT,nI+nS,nI+nS,nI,nI,label='DressT')
  call mma_allocate(DressS,nI+nS,nI,label='DressS')
  ! density of the CASPT2 zeroth-order Fock operator of this state (as in
  ! GRPINI: DMIX(:,JState), or the weighted average with SADREF), in the
  ! CASSCF natural orbitals on LUONEM -> union AO basis; state-averaged for
  ! XMS-CASPT2, state-specific for MS/RMS-CASPT2
  call Fock_Density(DFockU)
  ! keep the integrals and RDMs of this state for the F12 couplings to the
  ! other states (MS-CASPT2-F12, CASPT2_F12_MS after MCCTL)
  ! other states (MS-CASPT2-F12, CASPT2_F12_MS after MCCTL) and for the
  ! exact V term of this state (CASPT2_F12_VExact)
  MSCoup = IFMSCOUP .and. (NSTATE > 1)
  F12MS%Keep = MSCoup .or. (.not. F12Opt%CumV)
  call mma_allocate(FObs,nI+nS,nI+nS,label='FObs')
  ! more states to come (cached geminal blocks also with F12NOThreshold)
  F12Opt%MultiState = (JState < NSTATE) .and. (NLYROOT == 0)
  ! FOCKtype G1/G2/G3: same correction in the F12 Fock operator (CABS = external)
  F12Opt%GFock = FockType
  F12Opt%nActG = NASHT
  call F12_SF2R12_Driver(F12Opt,F12MS,nI,CI_,nS,CS_,lCorr,D1,D2,F12_Gamma,EV,EB,EX,ED,Eel,nCABS,ES,DressT,DressS,DFockU,FObs)
  call mma_deallocate(DFockU)
  call Fock_Check(FObs)
  call mma_deallocate(FObs)
  ! index maps CASPT2 orbital numbering -> F12 lists
  nIDr = nI
  iOff = 0
  j = 0
  m = 0
  do iSym=1,nSym
    offFI(iSym) = iOff
    offA(iSym) = j
    offS(iSym) = m
    iOff = iOff+NFRO(iSym)+NISH(iSym)
    j = j+NASH(iSym)
    m = m+NSSH(iSym)+NDEL(iSym)
  end do
  DressOn = .true.
  write(u6,'(4x,a,i6)') 'CABS functions                      :',nCABS
  write(u6,'(4x,a,f20.12,a,es9.2)') 'reference energy from the RDMs      :',Eel+POTNUC,'   dev vs EREF',Eel+POTNUC-EREF
  write(u6,'(4x,a,4f16.10)') 'terms V, B0, X, Delta               :',EV,EB,EX,ED
  if (.not. F12Opt%CumV) then
    ! exact V = 2 <J|H Omega_J|J> with the true 3-RDM instead of the
    ! cumulant-approximated V of the paper (exact for closed-shell
    ! determinants only)
    EVc = EV
    call CWTime(TC_,TW0)
    call CASPT2_F12_VExact(JState,EV)
    call CWTime(TC_,TW1)
    write(u6,'(4x,a,2f20.12)') 'V exact (true 3-RDM), V cumulant    :',EV,EVc
    ! exact <psi1|F-E0|psi1> (Hylleraas functional, eq. 7) instead of B0+X+Delta
    call CASPT2_F12_ExactB(F12MS,JState,JState,EBX)
    call CWTime(TC_,TW2)
    write(u6,'(4x,a,2f10.2)') 'F12 wall times (s): exact V, exact B          :',TW1-TW0,TW2-TW1
    write(u6,'(4x,a,2f20.12)') 'B exact <psi1|F-E0|psi1>, B0+X+Delta:',EBX,EB+EX+ED
    ! RAS and GAS references: two different Fock operators
    if (count([(any(NAPORB(k,1:NSYM) > 0),k=1,NAPART)],kind=iwp) > 1) &
      write(u6,'(4x,a)') '(B exact without, B0+X+Delta with the Fock elements between active partitions)'
    if (.not. MSCoup) call F12_MS_Free(F12MS)
    EF12 = EV+EBX
  else
    write(u6,'(4x,a)') 'V, B0, X, Delta as published (cumulant 3-RDM, screening; keyword F12Cumulant)'
    EF12 = EV+EB+EX+ED
  end if
  write(u6,'(4x,a,f20.12)') 'SF-[2]_R12 correction               :',EF12
  write(u6,'(4x,a,f20.12)') '[2]_S CABS singles correction       :',ES
  EF12S = EF12+ES
  write(u6,'(4x,a)') '(added to the CASPT2 energy, whose amplitudes are coupled to the geminals)'
  write(u6,'(a)') repeat('*',80)
  call Add_Info('E_SF2R12',[EF12],1,8)
  call Add_Info('E_2S',[ES],1,8)

  F12_Use_DF = .false.
  ! the cached geminal blocks are not needed after the last state
  if ((JState == NSTATE) .or. (NLYROOT /= 0)) call F12_SF2R12_Cache_Free()
  call mma_deallocate(D1)
  call mma_deallocate(D2)
  call mma_deallocate(CI_)
  call mma_deallocate(CS_)
  call mma_deallocate(lCorr)
  call F12_Union_Free()
  call ClsSew()

  contains

  ! the F12 Fock operator in the CASPT2 (PCO) orbitals vs the CASPT2 H0
  ! Fock matrix: diagonal EPSI/EPSA/EPSE, inactive and secondary blocks
  ! diagonal (quasi-canonical)
  subroutine Fock_Check(F)
    real(kind=wp), intent(in) :: F(nI+nS,nI+nS)
    integer(kind=iwp) :: eA, eI, eS, is_, k_, l_, MapO(nI+nS), nAc, nIn, nSe, oA, oI, oS, p_, q_
    real(kind=wp) :: Dv
    Dv = Zero
    oI = 0
    oA = nInac
    oS = nI
    eI = 0
    eA = 0
    eS = 0
    do is_=1,nSym
      nIn = NISH(is_)
      nAc = NASH(is_)
      nSe = NSSH(is_)
      do k_=1,nIn
        p_ = oI+NFRO(is_)+k_
        Dv = max(Dv,abs(F(p_,p_)-EPSI(eI+k_)))
        do l_=1,k_-1
          Dv = max(Dv,abs(F(p_,oI+NFRO(is_)+l_)))
        end do
      end do
      do k_=1,nAc
        p_ = oA+k_
        Dv = max(Dv,abs(F(p_,p_)-EPSA(eA+k_)))
      end do
      do k_=1,nSe
        q_ = oS+k_
        Dv = max(Dv,abs(F(q_,q_)-EPSE(eS+k_)))
        do l_=1,k_-1
          Dv = max(Dv,abs(F(q_,oS+l_)))
        end do
      end do
      oI = oI+NFRO(is_)+nIn
      oA = oA+nAc
      oS = oS+nSe+NDEL(is_)
      eI = eI+nIn
      eA = eA+nAc
      eS = eS+nSe
    end do
    write(u6,'(4x,a,es10.2)') 'F12 Fock operator vs CASPT2 H0 Fock (PCO), max dev:',Dv
    ! all blocks (inactive, active, secondary of each irrep) vs FIFA
    Dv = Zero
    oI = 0
    oA = nInac
    oS = nI
    eI = 0
    do is_=1,nSym
      nIn = NISH(is_)
      nAc = NASH(is_)
      nSe = NSSH(is_)
      do k_=1,nIn+nAc+nSe
        if (k_ <= nIn) then
          MapO(k_) = oI+NFRO(is_)+k_
        else if (k_ <= nIn+nAc) then
          MapO(k_) = oA+k_-nIn
        else
          MapO(k_) = oS+k_-nIn-nAc
        end if
      end do
      do k_=1,nIn+nAc+nSe
        p_ = MapO(k_)
        do l_=1,k_
          q_ = MapO(l_)
          Dv = max(Dv,abs(F(p_,q_)-FIFA(eI+iTri(k_,l_))))
        end do
      end do
      oI = oI+NFRO(is_)+nIn
      oA = oA+nAc
      oS = oS+nSe+NDEL(is_)
      eI = eI+nTri_Elem(nIn+nAc+nSe)
    end do
    write(u6,'(4x,a,es10.2)') 'F12 Fock operator vs CASPT2 FIFA (all OBS blocks), max dev:',Dv
  end subroutine Fock_Check

  ! DU(nUT,nUT): the density of the CASPT2 H0 Fock operator (state-specific
  ! or state-averaged, as FIFA) in the union AO basis, allocated here
  subroutine Fock_Density(DU)
    real(kind=wp), allocatable, intent(out) :: DU(:,:)
    integer(kind=iwp) :: iDisk, iO, is_, k_, n_, nB, nCMOn, ta, ua
    real(kind=wp), allocatable :: Ca(:,:), CMOn(:), DA(:), T2(:,:)
    call mma_allocate(DU,nUT,nUT,label='DFockU')
    DU(:,:) = Zero
    nCMOn = sum(NBAS(1:nSym)**2)
    call mma_allocate(CMOn,nCMOn,label='CMOn')
    iDisk = IAD1M(1)
    call ddafile(LUONEM,2,CMOn,nCMOn,iDisk)
    ! active density (triangular, all active orbitals)
    call mma_allocate(DA,size(DMIX,1,kind=iwp),label='DA')
    if (IFSADREF) then
      DA(:) = Zero
      do k_=1,NSTATE
        DA(:) = DA(:)+Weight(k_)*DMIX(:,k_)
      end do
    else
      DA(:) = DMIX(:,JState)
    end if
    ! C of the active orbitals in the union basis, and 2 C C^T of frozen+inactive
    call mma_allocate(Ca,nUT,max(NASHT,1),label='Ca')
    Ca(:,:) = Zero
    iO = 0
    ta = 0
    do is_=1,nSym
      nB = NBAS(is_)
      do k_=1,NFRO(is_)+NISH(is_)+NASH(is_)
        if (k_ <= NFRO(is_)+NISH(is_)) then
          do n_=1,nB
            DU(iOffU(is_-1)+1:iOffU(is_-1)+nB,iOffU(is_-1)+n_) = DU(iOffU(is_-1)+1:iOffU(is_-1)+nB,iOffU(is_-1)+n_)+ &
                                                                 Two*CMOn(iO+(k_-1)*nB+1:iO+k_*nB)*CMOn(iO+(k_-1)*nB+n_)
          end do
        else
          ta = ta+1
          Ca(iOffU(is_-1)+1:iOffU(is_-1)+nB,ta) = CMOn(iO+(k_-1)*nB+1:iO+k_*nB)
        end if
      end do
      iO = iO+nB**2
    end do
    if (NASHT > 0) then
      call mma_allocate(T2,NASHT,NASHT,label='T2')
      do ta=1,NASHT
        do ua=1,NASHT
          T2(ta,ua) = DA(iTri(ta,ua))
        end do
      end do
      do ua=1,NASHT
        do ta=1,NASHT
          if (T2(ta,ua) == Zero) cycle
          do n_=1,nUT
            if (Ca(n_,ua) /= Zero) DU(:,n_) = DU(:,n_)+T2(ta,ua)*Ca(:,ta)*Ca(n_,ua)
          end do
        end do
      end do
      call mma_deallocate(T2)
    end if
    call mma_deallocate(Ca)
    call mma_deallocate(DA)
    call mma_deallocate(CMOn)
  end subroutine Fock_Density

end subroutine CASPT2_F12

! F12 couplings between states (MS-CASPT2-F12), for all I /= J, from the
! transition RDMs <I|...|J> in the orbitals of the state J (MKTG3 on the CI
! vectors in LUCIEX, as in HEFVAL), with the closed frozen+inactive core
! added by Wick's theorem. Default (exact B, no NO truncation): Hylleraas
! form, as on the diagonal (2V + B):
!   HEFF(I,J) += 2 <I|H Omega_J|J> + <psi1_I|F_J - E0_J|psi1_J>,
! which the symmetrization of HEFF (MLTCTL) turns into
!   <I|H Omega_J|J> + <J|H Omega_I|I> + (B(I,J) + B(J,I))/2.
! Projective form (F12Cumulant, F12NOThreshold, or MOLCAS_F12_MSPROJ=1):
!   HEFF(I,J) += <I|H Omega_J|J>.
! The diagonal I = J (CASPT2_F12_VExact, called from CASPT2_F12) is the
! exact V/2 of SF-[2]_R12; the published V (cumulant-approximated 3-RDM,
! keyword F12Cumulant) differs except for closed-shell determinants.
subroutine CASPT2_F12_MS(HEFF,JState)

  real(kind=wp), intent(inout) :: HEFF(NSTATE,NSTATE)
  integer(kind=iwp), intent(in) :: JState
  integer(kind=iwp) :: IState
  real(kind=wp) :: BIJ, EVd
  logical(kind=iwp) :: Hyl
  character(len=8) :: EnvC

  call get_environment_variable('MOLCAS_F12_MSPROJ',EnvC)
  Hyl = (.not. F12Opt%CumV) .and. (.not. allocated(F12MS%U)) .and. (EnvC /= '1')
  if (Hyl) then
    call F12_HOmega(HEFF,JState,.false.,EVd,Two)
    do IState=1,NSTATE
      if (IState == JState) cycle
      call CASPT2_F12_ExactB(F12MS,IState,JState,BIJ)
      write(u6,'(4x,a,i0,a,i0,a,f18.12)') 'F12 MS coupling <psi1_',IState,'|F-E0|psi1_',JState,'> :',BIJ
      HEFF(IState,JState) = HEFF(IState,JState)+BIJ
    end do
    write(u6,'(4x,a)') 'F12 MS couplings: Hylleraas form 2 <I|H Omega_J|J> + B(I,J) (symmetrized in MLTCTL)'
  else
    call F12_HOmega(HEFF,JState,.false.,EVd,One)
    write(u6,'(4x,a)') 'F12 MS couplings: projective form <I|H Omega_J|J> (symmetrized in MLTCTL)'
  end if
  call F12_MS_Free(F12MS)

end subroutine CASPT2_F12_MS

! exact V term of SF-[2]_R12 for the state J: 2 <J|H Omega_J|J> with the
! true 3-RDM, replacing the cumulant form of eq. 11 (Kong, Valeev 2011)
subroutine CASPT2_F12_VExact(JState,EV)

  integer(kind=iwp), intent(in) :: JState
  real(kind=wp), intent(out) :: EV
  real(kind=wp), allocatable :: HD(:,:)

  call mma_allocate(HD,NSTATE,NSTATE,label='HD')
  call F12_HOmega(HD,JState,.true.,EV,One)
  call mma_deallocate(HD)

end subroutine CASPT2_F12_VExact

end module CASPT2_F12_Drv
