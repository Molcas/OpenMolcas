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
! Copyright (C) 2022-2026, Andy Kaiser                                 *
!***********************************************************************

subroutine exccoupl()
! Excitonic couplings <(i)A(k)B|v|(j)A(l)B> between the product states:
!   elstat = Coulomb (Cholesky intermediates WK) + eA*nucB + eB*nucA + nucA*nucB
!   P1EX  : + exchange and overlap terms (calc_sapt), ordinary eigenvalue problem
!   KCOUL : + exchange K = HP + PH (= 2*HP) only, ordinary eigenvalue problem
! The former exchange via spin-density intermediates is replaced by calc_sapt.
!
! The Coulomb part builds on the Cholesky intermediates of F. Aquilante and
! F. Segatta (Bologna, 2015), see Exc_Cho_TrDens.

use Index_Functions, only: iTri, nTri_Elem
use Symmetry_Info, only: nIrrep
use Basis_Info, only: nBas
use Exc_IO, only: Exc_GetR, Exc_Len, Exc_nState, ExcWK
use frenkel_global_vars, only: CHOAA, CHOAB, CHOBA, CHOBB, DevCoul, doK, doS4, doSAPT, E1_AB, E2_BA, E_SAPT, eNucB, Epot1_MO, &
                               Epot2_MO, excl, free_sapt_integrals, iTyp, jTyp, nbas_totA, nbas_totAB, nbas_totB, nestla, nestlb, &
                               p1ex, S2S4, SizeCons, SMO, valst
use RASSI_aux, only: IPGLOB
use Cntrl, only: IFSO
use Molcas, only: mxroot
use BLAS_wrappers, only: ddot_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, auToEV
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp) :: a, b, dimn, I, ihh, imm, inn, ipA, ipB, iss, iState, jn, jState, kn, kState, ln, lstate, lWK, N, nAtoms, &
                     nbas_tot, nijkl, nstat1, nstat2, run, swapA, swapB
real(kind=wp) :: AB_Nuc, Certina_1, Certina_2, Certina_3, Discrim, dum1, dum2, dum3, EANucB, EBNucA, EECoupl, elstat, elstat_K, &
                 exCoupl, Kexch, sapt_tot, siteovlp, tot_coupl, tsapt_tot, Vnn_AB, VNN_AB_perm
logical(kind=iwp) :: paar1, paar2
character :: labi, labj
! WKA, WKB: Coulomb intermediates of all state pairs of A and B, read once
!   WKA(:,ip), WKB(:,ip) with ip = p*(p-1)/2+q, p >= q
! WKA_exists, WKB_exists: 1 if the intermediate of the pair exists, 0 otherwise
integer(kind=iwp), allocatable :: nestl_tmp(:), WKA_exists(:), WKB_exists(:)
! FrenK, H0K, K_unknwn, ovlpK: KCOUL, H = E + elstat + K (HP exchange), ordinary eigenvalue problem
real(kind=wp), allocatable :: Charge(:), FrenK(:), Frenkeltri(:), Frenkelunknwn(:), H0_arr(:), H0_unknwn(:), H0K(:), K_unknwn(:), &
                              ovlp(:), ovlp_unknwn(:), ovlpK(:), rBvA(:), WKA(:,:), WKB(:,:)
#ifdef _DEBUGPRINT_
logical(kind=iwp), parameter :: debug_rassi_code = .true.
#else
logical(kind=iwp), parameter :: debug_rassi_code = .false.
#endif

call StatusLine('RASSI:','Starting Excitonic Coupling Section')
labi = 'A'
labj = 'B'
if (iTyp == 0) then
  write(u6,*) ' MONA or MONB keyword missing!'
  call Abend()
else
  jTyp = 1+mod(iTyp,2)    ! 1 or 2
  if (jTyp == 1) then
    labi = 'B'
    labj = 'A'
  end if
end if

! EXAL and EXBL are the state lists of monomers A and B; from here on nestla belongs to the
! monomer of this RASSI run (iTyp, outer loops) and nestlb to the other one (jTyp)
if (excl) then
  if ((.not. allocated(nestla)) .or. (.not. allocated(nestlb))) then
    write(u6,*) ' EXAL and EXBL must be given together!'
    call Quit_OnUserError()
  end if
  if (iTyp == 2) then
    call move_alloc(nestla,nestl_tmp)
    call move_alloc(nestlb,nestla)
    call move_alloc(nestl_tmp,nestlb)
  end if
end if

call NameRun('AUXRFIL1')
if (debug_rassi_code) write(u6,*) 'nIrrep exccoupl',nIrrep
call Get_iArray('nBas',nBas,1)
nbas_tot = nBas(0)
nbas_totAB(1) = nBas(0)
call NameRun('#Pop')    ! switch back to old RUNFILE
if (IPGLOB >= 3) write(u6,*) 'total num of basis functions exccoupl',nbas_tot

write(u6,*)
write(u6,'(1X,A)') repeat('*',72)
write(u6,'(1X,A)') ' Excitonic couplings section'
write(u6,'(1X,A)') ' Matrix elements between the product states |I> = |(i)A(k)B>,'
write(u6,'(1X,A)') ' |J> = |(j)A(l)B>, WITHOUT the monomer energies, the normalisation'
write(u6,'(1X,A)') ' term and the Lowdin term (these are added in the Frenkel'
write(u6,'(1X,A)') ' Hamiltonian section below):'
write(u6,'(1X,A)') '   S      <I|(1+P)^2|J> = delta_IJ + 2P_IJ (HP+PH), not normalised [P1EX]'
write(u6,'(1X,A)') '   elstat eA*eB + eA*nucB + eB*nucA + nucA*nucB'
write(u6,'(1X,A)') '   K      exchange K = HP + PH = 2*HP                      [P1EX, KCOUL]'
write(u6,'(1X,A)') '          HP = -2*sum (rhoA/2)*(rhoB/2)*(AB|BA) = -1/2*sum rhoA*rhoB*(AB|BA)'
write(u6,'(1X,A)') '          (rho: spin-summed 1-TDMs), PH = HP (same sum, indices renamed)'
write(u6,'(1X,A)') '   Vexch  <I|VP+PV|J>, all exchange/overlap terms, incl. K   [P1EX]'
write(u6,'(1X,A)') '   H      elstat + Vexch (P1EX), elstat + K (KCOUL), elstat (Coulomb)'
write(u6,'(1X,A)') ' With SIZE, H is set to zero between |11> and the excited states.'
write(u6,'(1X,A)') repeat('*',72)
write(u6,*)

if (debug_rassi_code) then
  write(u6,*) 'nbas AB',nbas_totAB
  write(u6,*) 'nbas A',nbas_totA
  write(u6,*) 'nbas B',nbas_totB
  write(u6,*) 'mxroot',mxroot
end if

call mma_allocate(rBvA,nTri_Elem(mxroot),Label='Wnn_ab')
rBvA(:) = Zero
! <rhoB|VnucA> from the renamed runfile AUXRFIL1
call NameRun('AUXRFIL1')
call Get_dArray('<rhoB|VnucA>',rBvA,nTri_Elem(mxroot))
call Get_iScalar('Unique atoms',nAtoms)
if (debug_rassi_code) write(u6,*) 'nAtoms',nAtoms
call mma_allocate(Charge,nAtoms,Label='Zcharge')
call Get_dArray('Effective nuclear Charge',Charge,nAtoms)
call NameRun('#Pop')    ! switch back to old RUNFILE
Vnn_AB = Zero
call NameRun('AUXRFIL2')
call PotNuc_nad(1,nAtoms,Charge,Vnn_AB)
if (IPGLOB >= 3) write(u6,*) 'VNN_AB (nuc-nuc interaction)',Vnn_AB
VNN_AB_perm = Vnn_AB
call mma_deallocate(Charge)
call NameRun('#Pop')    ! switch back to old RUNFILE
! number of states on each monomer
nstat1 = Exc_nState(iTyp)
nstat2 = Exc_nState(jTyp)

! number of basis states, counted with the same selection as in the loops below
dimn = 0
do iState=1,nstat1
  do kState=1,nstat2
    if ((iState /= 1) .or. (kState /= 1)) then
      if (excl) then
        if ((all(nestla /= iState)) .or. (all(nestlb /= kState))) cycle
      else
        if ((iState <= valst) .and. (kState <= valst)) cycle
        if ((iState > valst) .and. (kState > valst)) cycle
      end if
    end if
    dimn = dimn+1
  end do
end do
if (debug_rassi_code) write(u6,*) 'number of basis states',dimn
! allocate array with more entries than needed first
call mma_allocate(Frenkelunknwn,nTri_Elem(dimn))
Frenkelunknwn(:) = Zero
call mma_allocate(ovlp_unknwn,nTri_Elem(dimn))
ovlp_unknwn(:) = Zero
call mma_allocate(H0_unknwn,nTri_Elem(dimn))
H0_unknwn(:) = Zero
call mma_allocate(K_unknwn,nTri_Elem(dimn))
K_unknwn(:) = Zero

! SAPT and S4OV belong to the exchange and overlap terms of P1EX
if ((doSAPT .or. doS4) .and. (.not. p1ex)) call WarningMessage(1,'Excitonic couplings: SAPT and S4OV need P1EX, they are ignored.')

! prepare sapt if K (P1EX or KCOUL)
if (p1ex .or. doK) then
  call Timing(dum1,dum2,Certina_1,dum3)
  call prep_sapt()
  call Timing(dum1,dum2,Certina_2,dum3)
  Certina_3 = Certina_2-Certina_1
  ihh = int(Certina_3/3600,kind=iwp)
  imm = int(Certina_3-ihh*3600,kind=iwp)/60
  iss = int(Certina_3-ihh*3600-imm*60,kind=iwp)
  write(u6,'(6X,a,I5,A1,I2.2,A1,I2.2/)') 'Total time spent (hh:mm:ss) prep:        ',ihh,':',imm,':',iss
end if

!=======================================================================
! read the Coulomb intermediates WK of all state pairs of A and B once
!=======================================================================
lWK = Exc_Len(iTyp,ExcWK,1,1)
call mma_allocate(WKA,lWK,nTri_Elem(nstat1),Label='WKA')
call mma_allocate(WKB,lWK,nTri_Elem(nstat2),Label='WKB')
call mma_allocate(WKA_exists,nTri_Elem(nstat1),Label='WKAex')
call mma_allocate(WKB_exists,nTri_Elem(nstat2),Label='WKBex')
do iState=1,nstat1
  do jState=1,iState
    ipA = nTri_Elem(iState-1)+jState
    WKA(:,ipA) = Zero
    WKA_exists(ipA) = 0
    if (Exc_Len(iTyp,ExcWK,iState,jState) > 0) then
      call read_wk(iTyp,iState,jState,WKA(:,ipA))
      WKA_exists(ipA) = 1
    end if
  end do
end do
do kState=1,nstat2
  do lstate=1,kState
    ipB = nTri_Elem(kState-1)+lstate
    WKB(:,ipB) = Zero
    WKB_exists(ipB) = 0
    if (Exc_Len(jTyp,ExcWK,kState,lstate) > 0) then
      call read_wk(jTyp,kState,lstate,WKB(:,ipB))
      WKB_exists(ipB) = 1
    end if
  end do
end do

nijkl = 0
tsapt_tot = Zero
DevCoul = Zero

b = 0
a = 0
run = 0
! loop over I
do iState=1,nstat1
  ! loop over K
  do kState=1,nstat2
    if ((iState /= 1) .or. (kState /= 1)) then
      if (excl) then
        if ((all(nestla /= iState)) .or. (all(nestlb /= kState))) cycle
      else
        if ((iState <= valst) .and. (kState <= valst)) cycle
        if ((iState > valst) .and. (kState > valst)) cycle
      end if
    end if
    b = b+1
    a = 0
    ! loop over J
    do jState=1,nstat1
      ! Coulomb intermediate of the pair (istate,jstate) of A
      ipA = iTri(iState,jState)
      if (WKA_exists(ipA) == 0) then
        write(u6,*) ' Coulomb intermediate missing: monomer',iTyp,', states',max(iState,jState),min(iState,jState)
        call Abend()
      end if

      ! loop over L
      do lstate=1,nstat2
        if ((jState /= 1) .or. (lstate /= 1)) then
          if (excl) then
            if ((all(nestla /= jState)) .or. (all(nestlb /= lstate))) cycle
          else
            if ((jState <= valst) .and. (lstate <= valst)) cycle
            if ((jState > valst) .and. (lstate > valst)) cycle
          end if
        end if
        a = a+1
        if (a <= b) then
          ipB = iTri(kState,lstate)
          if (WKB_exists(ipB) == 0) then
            write(u6,*) ' Coulomb intermediate missing: monomer',jTyp,', states',max(kState,lstate),min(kState,lstate)
            call Abend()
          end if
          AB_Nuc = Zero
          EBNucA = Zero
          if (iState == jState) EBNucA = rBvA(nTri_Elem(kState-1)+lstate)
          EANucB = Zero
          if (kState == lstate) then
            EANucB = eNucB(nTri_Elem(iState-1)+jState)
            if (iState == jState) AB_Nuc = Vnn_AB
          end if

          EECoupl = ddot_(lWK,WKA(1,ipA),1,WKB(1,ipB),1)
          if (IPGLOB >= 3) write(u6,*) 'Coulomb = ',EECoupl

          swapA = 0
          swapB = 0
          inn = iState
          jn = jState
          kn = kState
          ln = lstate
          if (iTyp == 1) then
            if (iState < jState) then
              if (debug_rassi_code) then
                write(u6,*) 'ityp',iTyp
                write(u6,*) 'istate jstate',iState,jState
                write(u6,*) 'dens of A swapped'
              end if
              swapA = 1
              inn = jState
              jn = iState
            end if
            if (kState < lstate) then
              if (debug_rassi_code) then
                write(u6,*) 'ityp',iTyp
                write(u6,*) 'kstate lstate',kState,lstate
                write(u6,*) 'dens of B swapped'
              end if
              swapB = 1
              kn = lstate
              ln = kState
            end if
          end if

          if (iTyp == 2) then
            inn = kState
            jn = lstate
            kn = iState
            ln = jState
            if (kState < lstate) then
              if (debug_rassi_code) then
                write(u6,*) 'ityp',iTyp
                write(u6,*) 'kstate lstate',kState,lstate
                write(u6,*) 'dens of A swapped'
              end if
              swapA = 1
              inn = lstate
              jn = kState
            end if
            if (iState < jState) then
              if (debug_rassi_code) then
                write(u6,*) 'ityp',iTyp
                write(u6,*) 'istate jstate',iState,jState
                write(u6,*) 'dens of B swapped'
              end if
              swapB = 1
              kn = jState
              ln = iState
            end if
          end if

          call Timing(dum1,dum2,Certina_1,dum3)

          ! defaults without exchange/overlap (pure Coulomb): no SAPT terms, S = 1
          sapt_tot = Zero
          Kexch = Zero
          if ((inn == jn) .and. (kn == ln)) then
            siteovlp = One
          else
            siteovlp = Zero
          end if
          if (p1ex .or. doK) then
            if (nIrrep > 1) then
              call calc_sapt_symm(inn,jn,kn,ln,EECoupl,EANucB,EBNucA,AB_Nuc,VNN_AB_perm,sapt_tot,siteovlp,exCoupl,Kexch,swapA, &
                                  swapB)
            else
              if (debug_rassi_code) write(u6,*) 'swapA & swapB in exccoupl',swapA,swapB
              call calc_sapt(inn,jn,kn,ln,EECoupl,EANucB,EBNucA,AB_Nuc,VNN_AB_perm,sapt_tot,siteovlp,exCoupl,Kexch,swapA,swapB)
              ! calc_sapt is an optimised version of the original reference implementation
              ! sapt (not part of OpenMolcas).
            end if
          end if

          ! time for calc_sapt, summed up and printed once after the loops
          call Timing(dum1,dum2,Certina_2,dum3)
          tsapt_tot = tsapt_tot+(Certina_2-Certina_1)
          if (debug_rassi_code) then
            Certina_3 = Certina_2-Certina_1
            ihh = int(Certina_3/3600,kind=iwp)
            imm = int(Certina_3-ihh*3600,kind=iwp)/60
            iss = int(Certina_3-ihh*3600-imm*60,kind=iwp)
            write(u6,'(6X,a,I5,A1,I2.2,A1,I2.2/)') 'Time spent (hh:mm:ss) SAPT this pair:    ',ihh,':',imm,':',iss
          end if

          ! electrostatic coupling
          elstat = EECoupl+EANucB+EBNucA+AB_Nuc

          ! main quantities of this coupling, before SIZE (the single HP/PH terms of
          ! calc_sapt are printed with print level VERBOSE)
          write(u6,'(3X,A,I3.3,A,A,A,I3.3,A,A,A,I3.3,A,A,A,I3.3,A,A,A)') '<(',iState,')',labi,'(',kState,')',labj,'|v|(',jState, &
                                                                         ')',labi,'(',lstate,')',labj,'>'
          if (p1ex) write(u6,'(5X,A,T50,ES18.8)') 'S (not normalised)',siteovlp
          call prt_ev('elstat',elstat)
          if (p1ex .or. doK) call prt_ev('K',Kexch)
          if (p1ex) call prt_ev('Vexch (incl. K)',sapt_tot)
          ! keyword SAPT: the first-order SAPT exchange energy in the S^2 approximation
          ! (for comparison, not used in the couplings)
          if (p1ex .and. doSAPT) then
            call prt_ev('SAPT E(10)exch(S^2)',E_SAPT)
            ! (absolute values: the sign depends on the phases of the states)
            call Add_Info('EXC_SAPT',[abs(E_SAPT)],1,6)
          end if
          ! keyword S4OV: the overlap terms S2 and S4 (S4 is not used in the couplings)
          if (p1ex .and. doS4) then
            write(u6,'(5X,A,T50,ES18.8)') 'S2',S2S4(1)
            write(u6,'(5X,A,T50,ES18.8)') 'S4',S2S4(2)
            call Add_Info('EXC_S2S4',abs(S2S4),2,7)
          end if

          ! total coupling for P1EX (exchange and overlap terms in sapt_tot)
          tot_coupl = elstat+sapt_tot

          if (debug_rassi_code) then
            write(u6,*) 'istate jstate kstate lstate',iState,jState,kState,lstate
            write(u6,*) 'iin jn kn ln',inn,jn,kn,ln
          end if
          paar1 = ((iState == 1) .and. (kState == 1))
          paar2 = ((jState == 1) .and. (lstate == 1))
          ! keyword SIZE: no couplings between the ground state |11> and excited states
          if (SizeCons .and. (paar1 .neqv. paar2)) then
            tot_coupl = Zero
            Kexch = Zero
            elstat_K = Zero
          else
            elstat_K = elstat
          end if
          ! total couplings (zero between |11> and the excited states with SIZE)
          if (p1ex) then
            call prt_ev('H P1EX  = elstat + Vexch',tot_coupl)
          else if (.not. doK) then
            call prt_ev('H       = elstat',tot_coupl)
          end if
          if (doK) call prt_ev('H KCOUL = elstat + K',elstat_K+Kexch)
          write(u6,*)

          run = run+1
          if (debug_rassi_code) write(u6,'(4(A,1x,E18.8,1x))') 'eeCoupl',EECoupl,'eAnucB',EANucB,'eBnucA',EBNucA,'AB_nuc',AB_Nuc
          ! write into the Frenkel basis matrix (triangular)
          ! H0 = Coulomb part without exchange (exCoupl is contained in sapt_tot)
          H0_unknwn(run) = elstat
          Frenkelunknwn(run) = tot_coupl
          ovlp_unknwn(run) = siteovlp
          K_unknwn(run) = elstat_K+Kexch
          nijkl = nijkl+1
        end if    ! a <= b
      end do    ! L
    end do    ! J
  end do    ! K
end do    ! I

call mma_deallocate(WKA)
call mma_deallocate(WKB)
call mma_deallocate(WKA_exists)
call mma_deallocate(WKB_exists)

if (p1ex .or. doK) then
  ihh = int(tsapt_tot/3600,kind=iwp)
  imm = int(tsapt_tot-ihh*3600,kind=iwp)/60
  iss = int(tsapt_tot-ihh*3600-imm*60,kind=iwp)
  write(u6,'(6X,a,I5,A1,I2.2,A1,I2.2/)') 'Total time spent (hh:mm:ss) SAPT:        ',ihh,':',imm,':',iss
  ! check of the densities and orbitals used for K and Vexch (see calc_sapt)
  write(u6,'(6X,A,ES9.1,A/)') 'Check: Coulomb term from the densities of K and Vexch, largest deviation:',DevCoul,' Eh'
  if (DevCoul > 1.0e-5_wp) &
    call WarningMessage(1,'Excitonic couplings: the densities used for K and Vexch do not give the Coulomb term.')
end if

write(u6,*)
write(u6,*) '  Total Nr of couplings: ',nijkl
write(u6,*) ' ************************************************'
write(u6,*)
! determine dimensions of Hamiltonian
Discrim = 1+4*2*nijkl
dimn = int((-1+sqrt(Discrim))/2,kind=iwp)
write(u6,'(A,I3.3,A,I3.3)') 'determined Hamiltonian dimensions:',dimn,'x',dimn

call mma_allocate(Frenkeltri,nTri_Elem(dimn),Label='frenkeltri')
Frenkeltri(:) = Zero
N = nTri_Elem(dimn)
do I=1,N
  Frenkeltri(I) = Frenkelunknwn(I)
end do
call mma_allocate(ovlp,nTri_Elem(dimn))
ovlp(:) = Zero
do I=1,N
  ovlp(I) = ovlp_unknwn(I)
end do
call mma_allocate(H0_arr,nTri_Elem(dimn),Label='H0_arr')
H0_arr(:) = Zero
do I=1,N
  H0_arr(I) = H0_unknwn(I)
end do

if (.not. IFSO) then
  ! P1EX (or pure Coulomb): Lowdin-transformed H up to O(S^2), ordinary
  ! eigenvalue problem; K_unknwn = elstat + K is M of the Lowdin term
  if (p1ex .or. (.not. doK)) call frenkelexc(Frenkeltri,dimn,nstat1,nstat2,ovlp,H0_arr,K_unknwn(1:N),'')
  ! KCOUL: H = E + elstat + K (HP + PH exchange) in an orthogonal basis,
  ! S = 1 (then P_I = 0, no normalisation term)
  if (doK) then
    call mma_allocate(FrenK,N,Label='FrenK')
    call mma_allocate(ovlpK,N,Label='ovlpK')
    call mma_allocate(H0K,N,Label='H0K')
    FrenK(:) = K_unknwn(1:N)
    H0K(:) = H0_unknwn(1:N)
    ovlpK(:) = Zero
    do I=1,dimn
      ovlpK(nTri_Elem(I)) = One
    end do
    call frenkelexc(FrenK,dimn,nstat1,nstat2,ovlpK,H0K,K_unknwn(1:N),'_K')
    call mma_deallocate(FrenK)
    call mma_deallocate(ovlpK)
    call mma_deallocate(H0K)
  end if
end if

if (IFSO) write(u6,*) 'SOC called in excitons'

! free the 2e integral blocks cached by calc_sapt and the MO quantities
! allocated by prep_sapt (P1EX or KCOUL)
call free_sapt_integrals()
call mma_deallocate(CHOAA,safe='*')
call mma_deallocate(CHOAB,safe='*')
call mma_deallocate(CHOBA,safe='*')
call mma_deallocate(CHOBB,safe='*')
call mma_deallocate(SMO,safe='*')
call mma_deallocate(E1_AB,safe='*')
call mma_deallocate(E2_BA,safe='*')
call mma_deallocate(Epot1_MO,safe='*')
call mma_deallocate(Epot2_MO,safe='*')

call mma_deallocate(Frenkeltri)
call mma_deallocate(ovlp)
call mma_deallocate(Frenkelunknwn)
call mma_deallocate(ovlp_unknwn)
call mma_deallocate(H0_arr)
call mma_deallocate(H0_unknwn)
call mma_deallocate(K_unknwn)
call mma_deallocate(rBvA)
if (excl) then
  call mma_deallocate(nestla)
  call mma_deallocate(nestlb)
end if

contains

subroutine read_wk(iMon,i1,i2,wk)
  ! read one Coulomb intermediate of monomer iMon, state pair (i1,i2)
  integer(kind=iwp), intent(in) :: iMon, i1, i2
  real(kind=wp), intent(out) :: wk(:)
  integer(kind=iwp) :: lw
  lw = Exc_Len(iMon,ExcWK,i1,i2)
  if (lw /= size(wk,kind=iwp)) then
    write(u6,*) ' Size of WK array mismatch!',iMon,i1,i2,lw,size(wk,kind=iwp)
    call Abend()
  end if
  call Exc_GetR(iMon,ExcWK,i1,i2,wk,lw)
end subroutine read_wk

subroutine prt_ev(lab,val)
  ! one quantity of the coupling in hartree and eV
  character(len=*), intent(in) :: lab
  real(kind=wp), intent(in) :: val
  write(u6,'(5X,A,T50,ES18.8,A,ES18.8,A)') lab,val,' Eh',val*auToEV,' eV'
end subroutine prt_ev

end subroutine exccoupl
