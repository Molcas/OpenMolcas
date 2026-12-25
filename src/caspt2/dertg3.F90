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
! Copyright (C) 2021, Yoshio Nishimoto                                 *
!***********************************************************************

subroutine DERTG3(LSYM1,LSYM2,NCONF,NASHT,CI1,CI2,OVL,DTG1,DTG2,NTG3,DTG3,CLAG1,CLAG2)
! Procedure for computing 1-body, 2-body, and 3-body transition
! density elements with active indices only.

! In: Wave functions CI1, with symmetry LSYM1, and CI2, with
!  symmetry LSYM2.
!
! Out: Transition density matrices, denoted here TG1, TG2 and TG3.
! Storage: TG1 and TG2 are simple two- and four-index arrays, and
! includes also such zeroes that are implied by symmetry.
! But TG3 is quite large, and while it is stored with zeroes, it
! is made more compact by the following addressing:

! <Psi1|E_tuvxyz|Psi2> is stored in TG3(ITG3) where
!    ITG3= nTri3_Elem(i-1)) + nTri_Elem(j-1) + k
!     i  = max(tu,vx,yz)
!     j  = mid(tu,vx,yz)
!     k  = min(tu,vx,yz)
! tu stands for the pair index tu= t + NASHT*(u-1), etc., and t is
! the usual active orbital number, when they are enumerated across
! all the symmetries (The ''absolute'' active index).

use Symmetry_Info, only: Mul
use CI_Lib_Core, only: CI_Lib_Epq_Psi, CI_New_Tag
use CI_Lib_Info, only: CI_Lib_Space
use caspt2_module, only: IASYM, ISCF, MXCI
#ifdef _MOLCAS_MPP_
use Para_Info, only: Is_Real_Par
use GA_Wrapper, only: GA_NNodes, GA_NodeId
#endif
use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate, mma_MaxDBLE
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: LSYM1, LSYM2, NCONF, NASHT, NTG3
real(kind=wp), intent(in) :: CI1(NCONF), CI2(NCONF), OVL
! DTG1/DTG2/DTG3 must be replicated, and CLAG1/CLAG2 must be summed later
real(kind=wp), intent(inout) :: DTG1(NASHT,NASHT), DTG2(NASHT,NASHT,NASHT,NASHT), DTG3(NTG3), CLAG1(NCONF), CLAG2(NCONF)
integer(kind=iwp) :: ibmn, ibmx, ibuf, IL, IM, IP, IP1, IP1END, IP1STA, IP2, IP2STA, IP3, IP3END, IP3STA, IS1, IS2, IS3, ISSG1, &
                     ISSG2, ISTAU, IT, ITS, IU, IUS, IV, IVEC, IVS, IX, IXS, IY, IYS, IZ, IZS, JL, JM, JTUVXYZ, LFROM, LFROMD, &
                     LSGM1, LSGM2, LTO, MyRank, NB, NCI1, NLEV, nProcs, NTAU, NTG3WRK, NTUBUF, NVEC, NVECS, NVXBUF, NYZBUF, TAG1, &
                     TAG2
real(kind=wp) :: VAL
integer(kind=iwp), allocatable :: IP2_tmp(:), ISTAU_tmp(:), P2LEV(:,:), TAG_S2(:)
real(kind=wp), allocatable :: BUFX(:,:), CG(:,:), DTU(:,:), DYZ(:,:), TG3WRK(:)
integer(kind=iwp), parameter :: istate = 1

MyRank = 0
nProcs = 1
#ifdef _MOLCAS_MPP_
if (Is_Real_Par()) then
  MyRank = GA_NodeId()
  nProcs = GA_NNodes()
end if
#endif

! Put in zeroes. Recognize special cases:
!OVL = One
if (NASHT == 0) return
if (CI_Lib_Space(iState)%nActEl == 0) return
!if (LSYM1 /= LSYM2) OVL = Zero
!TG1(:,:) = Zero
!TG2(:,:,:,:) = Zero
!TG3(1:NTG3) = Zero

if (ISCF /= 0) then
  ! -Special code for the closed-shell or hi-spin cases:
  ! ISCF=1 for closed-shell, =2 for hispin
  write(u6,*) 'Here is the special case'
  write(u6,*) 'not yet'
  call abend()
end if
! Here, for regular CAS or RAS cases.

! Special pair index allows true RAS cases to be handled:
call mma_allocate(P2LEV,2,NASHT**2,Label='P2LEV')
IP = 0
! First, IL < JL pairs.
do IL=1,CI_Lib_Space(iState)%nLev-1
  P2LEV(1,IP+1:IP+CI_Lib_Space(iState)%nLev-IL) = IL
  P2LEV(2,IP+1:IP+CI_Lib_Space(iState)%nLev-IL) = [(JL,JL=IL+1,CI_Lib_Space(iState)%nLev)]
  IP = IP+CI_Lib_Space(iState)%nLev-IL
end do
! Then, IL = JL pairs.
P2LEV(1,IP+1:IP+CI_Lib_Space(iState)%nLev) = [(IL,IL=1,CI_Lib_Space(iState)%nLev)]
P2LEV(2,IP+1:IP+CI_Lib_Space(iState)%nLev) = [(IL,IL=1,CI_Lib_Space(iState)%nLev)]
IP = IP+CI_Lib_Space(iState)%nLev
! Last, IL > JL pairs.
do IL=2,CI_Lib_Space(iState)%nLev
  P2LEV(1,IP+1:IP+IL-1) = IL
  P2LEV(2,IP+1:IP+IL-1) = [(JL,JL=1,IL-1)]
  IP = IP+IL-1
end do

! First, the 3-particle density matrix:
! <PSI1|E(T,U,V,X,Y,Z)|PSI2>  = <PSI1|E(TU)E(VX)E(YZ)|PSI2>
! -D(Y,X)*(TG2(T,U,V,Z)+D(V,U)*TG1(T,Z))
! -D(V,U)*TG2(T,X,Y,Z) C -D(Y,U)*TG2(V,X,T,Z)
do IP1=1,NASHT**2
  IT = CI_Lib_Space(istate)%L2Act(P2LEV(1,IP1))
  IU = CI_Lib_Space(istate)%L2Act(P2LEV(2,IP1))
  ITS = IASYM(IT)
  IUS = IASYM(IU)
  IS1 = Mul(Mul(ITS,IUS),LSYM1)
  do IP2=1,IP1
    IV = CI_Lib_Space(istate)%L2Act(P2LEV(1,IP2))
    IX = CI_Lib_Space(istate)%L2Act(P2LEV(2,IP2))
    IVS = IASYM(IV)
    IXS = IASYM(IX)
    IS2 = Mul(Mul(IVS,IXS),IS1)
    do IP3=1,IP2
      IY = CI_Lib_Space(istate)%L2Act(P2LEV(1,IP3))
      IZ = CI_Lib_Space(istate)%L2Act(P2LEV(2,IP3))
      IYS = IASYM(IY)
      IZS = IASYM(IZ)
      IS3 = Mul(Mul(IYS,IZS),IS2)
      if (IS3 == LSYM2) then
        call get_tg3_index(IT,IU,IV,IX,IY,IZ,NASHT,JTUVXYZ)
        VAL = DTG3(JTUVXYZ)
        if (IY == IX) then
          DTG2(IT,IU,IV,IZ) = DTG2(IT,IU,IV,IZ)-VAL
          if (IV == IU) DTG1(IT,IZ) = DTG1(IT,IZ)-VAL
        end if
        if (IV == IU) DTG2(IT,IX,IY,IZ) = DTG2(IT,IX,IY,IZ)-VAL
        if (IY == IU) DTG2(IV,IX,IT,IZ) = DTG2(IV,IX,IT,IZ)-VAL
      end if
    end do
  end do
end do

! Then, the 2-particle density matrix:
! <PSI1|E(T,U,V,X)|PSI2>  = <PSI1|E(TU)E(VX)|PSI2> - D(V,U)*TG2(T,U,V,X)
do IP1=1,NASHT**2
  IT = CI_Lib_Space(istate)%L2Act(P2LEV(1,IP1))
  IU = CI_Lib_Space(istate)%L2Act(P2LEV(2,IP1))
  do IP2=1,IP1
    IV = CI_Lib_Space(istate)%L2Act(P2LEV(1,IP2))
    IX = CI_Lib_Space(istate)%L2Act(P2LEV(2,IP2))
    if (IP1 /= IP2) then
      DTG2(IT,IU,IV,IX) = DTG2(IT,IU,IV,IX)+DTG2(IV,IX,IT,IU)
      DTG2(IV,IX,IT,IU) = Zero
    end if
    if (IV == IU) DTG1(IT,IX) = DTG1(IT,IX)-DTG2(IT,IU,IV,IX)
  end do
end do

! If now any matrix element E(t1u1)E(t2u2)..E(tnun) is arranged
! such that the pair indices are non-decreasing, then the matrix
! element can be correctly computed by performing explicit
! excitations within the RAS space.
! But we also need the 'usual' pair index in order to use the
! packed addressing.

NCI1 = CI_Lib_Space(istate)%nCSF(LSYM1)
! Overlap:
!if (LSYM1 == LSYM2) OVL = DDOT_(NCI1,CI1,1,CI2,1)
if (LSYM1 == LSYM2) then
  CLAG2(1:NCI1) = CLAG2(1:NCI1)+OVL*CI1(1:NCI1)
  CLAG1(1:NCI1) = CLAG1(1:NCI1)+OVL*CI2(1:NCI1)
end if
!write(u6,*) 'overlap = ',DDOT_(NCI1,CI1,1,CI2,1)
! Allocate as many vectors as possible:
! Wishful thinking:
NVECS = 2*NASHT**2
NLEV = CI_Lib_Space(istate)%nLev
! But what is really available?
! tags of the CI vectors for CI_Lib_Epq_Psi: CI1, CI2 and each buffered
! Sigma2 = E(YZ) Psi2 (applied for every IP2)
call mma_allocate(TAG_S2,NASHT**2,Label='TAG_S2')
TAG1 = CI_New_Tag()
TAG2 = CI_New_Tag()
call mma_MaxDBLE(NTG3WRK)
NTG3WRK = NTG3WRK-NLEV*(MXCI+NASHT**2+2) ! for BUFX, CG, IP2_tmp, and ISTAU_tmp, allocated later
! Number of consecutive IP2 batched into one DGEMM: at least NLEV, and at most 32 (= NCOL*NBATMX = 32 in mkfg3.F90)
NVXBUF = max(NLEV,min(32,NLEV+(NTG3WRK-2*MXCI*NVECS)/(MXCI+NASHT**2+2)))
NTG3WRK = NTG3WRK-(NVXBUF-NLEV)*(MXCI+NASHT**2+2)
NTG3WRK = NTG3WRK/2
NTG3WRK = min(MXCI*NVECS,NTG3WRK)
NVECS = NTG3WRK/MXCI
NTG3WRK = NVECS*MXCI
! Find optimal subdivision of available vectors:
NYZBUF = nint(real(NVECS,kind=wp)/real(NASHT,kind=wp),kind=iwp)
NYZBUF = max(1,NYZBUF)
NTUBUF = min(NASHT**2,NVECS-NYZBUF)
NYZBUF = NVECS-NTUBUF
! Insufficient memory?
if (NTUBUF <= 0) then
  write(u6,*) ' Too little memory left for MKTG3.'
  write(u6,*) ' Need at least 6 vectors of length MXCI=',MXCI
  call ABEND()
end if
if (NTUBUF <= (NASHT**2)/5) then
  write(u6,*) ' WARNING: MKTG3 will be inefficient owing to'
  write(u6,*) ' small memory.'
end if
call mma_allocate(TG3WRK,NTG3WRK,Label='TG3WRK')
call mma_allocate(BUFX,MXCI,NVXBUF,Label='BUFX')
call mma_allocate(CG,NVXBUF,NTUBUF,Label='CG')
call mma_allocate(IP2_tmp,NVXBUF,Label='IP2_tmp')
call mma_allocate(ISTAU_tmp,NVXBUF,Label='ISTAU_tmp')

call mma_allocate(DTU,MXCI,NTUBUF,Label='DTU')
call mma_allocate(DYZ,MXCI,NYZBUF,Label='DYZ')

! And divide it up:
!! LSGM1: NTUBUF vectors
!! LSGM2: NYZBUF vectors
LSGM1 = 1
LSGM2 = LSGM1+NTUBUF*MXCI

! Sectioning loops over pair indices IP3 (ket side):
do IP3STA=1,NASHT**2,NYZBUF
  IP3END = min(NASHT**2,IP3STA-1+NYZBUF)
  ! Compute a section of sigma vectors E(YZ)*PSI2 to memory:
  LTO = LSGM2
  do IP3=IP3STA,IP3END
    ! Translate to levels in the SGUGA coupling order:
    IL = P2LEV(1,IP3)
    JL = P2LEV(2,IP3)
    IY = CI_Lib_Space(istate)%L2Act(IL)
    IZ = CI_Lib_Space(istate)%L2Act(JL)
    IYS = IASYM(IY)
    IZS = IASYM(IZ)
    ISSG2 = Mul(Mul(IYS,IZS),LSYM2)
    ! Only the IP3 of this rank need Sigma2
    if (IP3_Rank(IP3) /= MyRank) then
      LTO = LTO+MXCI
      cycle
    end if
    TG3WRK(LTO:LTO+MXCI-1) = Zero
    ! LTO is first element of Sigma2 = E(YZ) Psi2
    call CI_Lib_Epq_Psi(istate,IL,JL,One,LSYM2,CI2,TG3WRK(LTO),TAG2)
    TAG_S2(IP3-IP3STA+1) = CI_New_Tag()
    !! It is possible to calculate the contribution using
    !! DGEMV, but DAXPY seems to be faster than DGEMV
    if ((ISSG2 == LSYM1) .and. (DTG1(IY,IZ) /= Zero)) CLAG1(1:NCI1) = CLAG1(1:NCI1)+DTG1(IY,IZ)*TG3WRK(LTO:LTO+NCI1-1)
    LTO = LTO+MXCI
  end do

  DYZ(1:MXCI,1:NYZBUF) = Zero
  ! Sectioning loops over pair indices IP1 (bra side):
  do IP1STA=IP3STA,NASHT**2,NTUBUF
    IP1END = min(NASHT**2,IP1STA-1+NTUBUF)
    ! Compute a section of sigma vectors E(UT)*PSI1 to memory:
    LTO = LSGM1
    !! <Psi1|E(TU)
    do IP1=IP1STA,IP1END
      ! Translate to levels:
      JL = P2LEV(1,IP1)
      IL = P2LEV(2,IP1)
      IT = CI_Lib_Space(istate)%L2Act(IL)
      IU = CI_Lib_Space(istate)%L2Act(JL)
      ITS = IASYM(IT)
      IUS = IASYM(IU)
      ISSG1 = Mul(Mul(ITS,IUS),LSYM1)
      TG3WRK(LTO:LTO+MXCI-1) = Zero
      call CI_Lib_Epq_Psi(istate,IL,JL,One,LSYM1,CI1,TG3WRK(LTO),TAG1)
      if ((mod(IP1-1,nProcs) == MyRank) .and. (ISSG1 == LSYM1) .and. (DTG1(IU,IT) /= Zero) .and. (IP3STA == 1)) &
        CLAG2(1:NCI1) = CLAG2(1:NCI1)+DTG1(IU,IT)*TG3WRK(LTO:LTO+NCI1-1)
      LTO = LTO+MXCI
    end do

    DTU(1:MXCI,1:NTUBUF) = Zero
    ! Now compute as many elements as possible:
    LFROM = LSGM2
    LFROMD = 1
    do IP3=IP3STA,IP3END
      if (IP3_Rank(IP3) /= MyRank) then
        LFROM = LFROM+MXCI
        LFROMD = LFROMD+1
        cycle
      end if
      IY = CI_Lib_Space(istate)%L2Act(P2LEV(1,IP3))
      IZ = CI_Lib_Space(istate)%L2Act(P2LEV(2,IP3))
      ! LFROM will be start element of Sigma2=E(YZ) Psi2
      IYS = IASYM(IY)
      IZS = IASYM(IZ)
      ISSG2 = Mul(Mul(IYS,IZS),LSYM2)
      IM = P2LEV(1,IP3)
      JM = P2LEV(2,IP3)
      ! Batch NVXBUF consecutive IP2 so that the sums over IP1 become DGEMM.
      do IP2STA=IP3,IP1END,NVXBUF
        NVEC = 0
        do IP2=IP2STA,min(IP2STA+NVXBUF-1,IP1END)
          NVEC = NVEC+1
          IL = P2LEV(1,IP2)
          JL = P2LEV(2,IP2)
          IV = CI_Lib_Space(istate)%L2Act(IL)
          IX = CI_Lib_Space(istate)%L2Act(JL)
          IP2_tmp(NVEC) = IP2
          ISTAU_tmp(NVEC) = Mul(Mul(IASYM(IV),IASYM(IX)),ISSG2)
          BUFX(:,NVEC) = Zero
          ! BUFX(:,NVEC) = E(VX) Sigma2 = E(VX) E(YZ) Psi2
          call CI_Lib_Epq_Psi(istate,IL,JL,One,ISSG2,TG3WRK(LFROM),BUFX(1,NVEC),TAG_S2(IP3-IP3STA+1))
        end do
        ibmx = IP1END-IP1STA+1
        ibmn = max(IP2STA,IP1STA)-IP1STA+1
        NB = ibmx-ibmn+1
        CG(1:NVEC,ibmn:ibmx) = Zero
        do IVEC=1,NVEC
          IP2 = IP2_tmp(IVEC)
          ISTAU = ISTAU_tmp(IVEC)
          NTAU = CI_Lib_Space(istate)%nCSF(ISTAU)
          IL = P2LEV(1,IP2)
          JL = P2LEV(2,IP2)
          IV = CI_Lib_Space(istate)%L2Act(IL)
          IX = CI_Lib_Space(istate)%L2Act(JL)
          if ((ISTAU == LSYM1) .and. (DTG2(IV,IX,IY,IZ) /= Zero)) then
            !! For left derivative: <I|Evx Eyz|Psi2>
            CLAG1(1:NTAU) = CLAG1(1:NTAU)+DTG2(IV,IX,IY,IZ)*BUFX(1:NTAU,IVEC)
            !! For right derivative: <Psi1|Evx Eyz|I>
            if ((IP2 >= IP1STA) .and. (IP2 <= IP1END)) then
              ibuf = lsgm1+mxci*(ip2-ip1sta)
              DYZ(1:MXCI,LFROMD) = DYZ(1:MXCI,LFROMD)+DTG2(IV,IX,IY,IZ)*TG3WRK(IBUF:IBUF+MXCI-1)
            else if (abs(DTG2(IV,IX,IY,IZ)) < 1.0e-12_wp) then
              call CI_Lib_Epq_Psi(istate,JL,IL,DTG2(IV,IX,IY,IZ),ISSG2,CI1,DYZ(1,LFROMD),TAG1)
            end if
            DTG2(IV,IX,IY,IZ) = Zero
          end if
          ! Coefficients Dtuvxyz of the IP1 sigma vectors with the symmetry of Tau
          do IP1=max(IP2,IP1STA),IP1END
            IT = CI_Lib_Space(istate)%L2Act(P2LEV(1,IP1))
            IU = CI_Lib_Space(istate)%L2Act(P2LEV(2,IP1))
            ISSG1 = Mul(Mul(IASYM(IT),IASYM(IU)),LSYM1)
            if (ISSG1 /= ISTAU) cycle
            ! Here the value is <PSI1|E(IT1,IU1)E(IT2,IU2)E(IT3,IU3)|PSI2>
            call get_tg3_index(IT,IU,IV,IX,IY,IZ,NASHT,JTUVXYZ)
            CG(IVEC,1+IP1-IP1STA) = DTG3(JTUVXYZ)
          end do
        end do
        ! For left derivative: <I|Evx Eyz|Psi2> * Dtuvxyz
        call DGEMM_('N','N',MXCI,NB,NVEC,One,BUFX,MXCI,CG(1,ibmn),NVXBUF,One,DTU(1,ibmn),MXCI)
        ! For right derivative: <Psi1|Etu|I> * Dtuvxyz
        call DGEMM_('N','T',MXCI,NVEC,NB,One,TG3WRK(LSGM1+MXCI*(ibmn-1)),MXCI,CG(1,ibmn),NVXBUF,Zero,BUFX,MXCI)
        ! Second operator for the right derivative: <Psi1|Etu Evx|I> * Dtuvxyz
        do IVEC=1,NVEC
          IL = P2LEV(1,IP2_tmp(IVEC))
          JL = P2LEV(2,IP2_tmp(IVEC))
          call CI_Lib_Epq_Psi(istate,JL,IL,One,ISTAU_tmp(IVEC),BUFX(1,IVEC),DYZ(1,LFROMD))
        end do
      end do
      LFROM = LFROM+MXCI
      LFROMD = LFROMD+1
      ! End of IP3 loop.
    end do

    LTO = 1
    !! <I|Etu Evx Eyz|Psi2> * Dtuvxyz
    do IP1=IP1STA,IP1END
      ! Translate to levels:
      IL = P2LEV(1,IP1)
      JL = P2LEV(2,IP1)
      IT = CI_Lib_Space(istate)%L2Act(IL)
      IU = CI_Lib_Space(istate)%L2Act(JL)
      ITS = IASYM(IT)
      IUS = IASYM(IU)
      ISSG1 = Mul(Mul(ITS,IUS),LSYM1)
      call CI_Lib_Epq_Psi(istate,IL,JL,One,LSYM1,DTU(1,LTO),CLAG1)
      LTO = LTO+1
    end do
    ! End of IP1STA sectioning loop
  end do

  LTO = 1
  do IP3=IP3STA,IP3END
    if (IP3_Rank(IP3) /= MyRank) then
      LTO = LTO+1
      cycle
    end if
    IY = CI_Lib_Space(istate)%L2Act(P2LEV(1,IP3))
    IZ = CI_Lib_Space(istate)%L2Act(P2LEV(2,IP3))
    ! LFROM will be start element of Sigma2=E(YZ) Psi2
    IYS = IASYM(IY)
    IZS = IASYM(IZ)
    ISSG2 = Mul(Mul(IYS,IZS),LSYM2)
    IM = P2LEV(1,IP3)
    JM = P2LEV(2,IP3)
    ! LTO is first element of Sigma2 = E(YZ) Psi2
    call CI_Lib_Epq_Psi(istate,JM,IM,One,LSYM2,DYZ(1,LTO),CLAG2)
    LTO = LTO+1
  end do
  ! End of IP3STA sectioning loop
end do

call mma_deallocate(TG3WRK)
call mma_deallocate(TAG_S2)
call mma_deallocate(BUFX)
call mma_deallocate(CG)
call mma_deallocate(IP2_tmp)
call mma_deallocate(ISTAU_tmp)
call mma_deallocate(DTU)
call mma_deallocate(DYZ)
call mma_deallocate(P2LEV)

contains

function IP3_Rank(IP3_)

  integer(kind=iwp) :: IP3_Rank
  integer(kind=iwp), intent(in) :: IP3_

  ! Rank (0-based) that handles the pair index IP3_.
  ! The work per IP3 decreases with IP3, so the ranks are dealt in turn
  ! forward and backward (0..nProcs-1, nProcs-1..0, ...) to balance it.

  IP3_Rank = mod(IP3_-1,nProcs)
  if (mod((IP3_-1)/nProcs,2) == 1) IP3_Rank = nProcs-1-IP3_Rank

end function IP3_Rank

end subroutine DERTG3
