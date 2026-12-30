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

! MKTG3 for vectors CI1, CI2 (length nCIv) of the product state
! iPrd = CI_Lib_Prod_State(1). Boxed (GAS only): the products only where they
! can be non-zero (Box_Sections); else in the whole space.
subroutine MKTG3_Core(Boxed,LSYM1,LSYM2,nCIv,CI1,CI2,OVL,TG1,TG2,NTG3,TG3)

use Index_Functions, only: nTri_Elem, nTri3_Elem
use Symmetry_Info, only: Mul
use CI_Lib_Core, only: CI_Lib_Epq_Psi, CI_Lib_Prod_Allowed, CI_Lib_Prod_Boxes, CI_Lib_Prod_Boxes_Free, CI_Lib_Prod_Shifts, &
                       CI_Lib_Prod_State, CI_New_Tag, SG_Box_Gather, SG_Box_Type
use CI_Lib_Info, only: CI_Lib_Space
use caspt2_module, only: IASYM, ISCF, NASHT, nSym
#ifdef _MOLCAS_MPP_
use Para_Info, only: Is_Real_Par
use GA_Wrapper, only: GA_NNodes, GA_NodeId
#endif
use BLAS_wrappers, only: ddot_, dgemm_
use stdalloc, only: mma_allocate, mma_deallocate, mma_MaxDBLE
use Constants, only: Zero, One, Two
use Definitions, only: wp, iwp, u6

implicit none
logical(kind=iwp), intent(in) :: Boxed
integer(kind=iwp), intent(in) :: LSYM1, LSYM2, nCIv, NTG3
real(kind=wp), intent(in) :: CI1(nCIv), CI2(nCIv)
real(kind=wp), intent(out) :: OVL, TG1(NASHT,NASHT), TG2(NASHT,NASHT,NASHT,NASHT), TG3(NTG3)
integer(kind=iwp) :: IL, IND1, IND2, IND3, IP, IP1, IP1END, IP1STA, IP1STAU, IP2, IP3, IP3END, IP3STA, iPrd, IS1, IS2, IS3, ISSG1, &
                     ISSG2, ISTAU, IT, IT1, IT2, IT3, ITG3, ITS, IU, IU1, IU2, IU3, IUS, IV, IVS, IVX, IX, IXS, IY, IYS, IZ, IZS, &
                     JL, jtuvxyz, L, LFROM, LSGM1, LSGM2, LTAU, LTO, MXCI, MyRank, NB, NCI1, nProcs, NTAU, NTG3WRK, NTUBUF, NVECS, &
                     NVX, NVXBUF, NYZBUF, TAG1, TAG2
real(kind=wp) :: OCC, VAL
integer(kind=iwp), allocatable :: P2LEV(:,:), TAG_S2(:)
real(kind=wp), allocatable :: TG3BUF(:), TG3WRK(:)
integer(kind=iwp), parameter :: istate = 1

! the state of the products and its largest CI length
iPrd = CI_Lib_Prod_State(iState)
MXCI = maxval(CI_Lib_Space(iPrd)%nCSF(1:nSym))

MyRank = 0
nProcs = 1
#ifdef _MOLCAS_MPP_
if (Is_Real_Par()) then
  MyRank = GA_NodeId()
  nProcs = GA_NNodes()
end if
#endif

! Put in zeroes. Recognize special cases:
OVL = One
if (NASHT == 0) return
if (LSYM1 /= LSYM2) OVL = Zero
TG1(:,:) = Zero
TG2(:,:,:,:) = Zero
TG3(:) = Zero

if (CI_Lib_Space(iState)%nActEl == 0) return

if (ISCF == 0) then

  ! Here, for regular CAS or RAS cases.

  ! Special pair index allows true RAS cases to be handled:
  call mma_allocate(P2LEV,2,NASHT**2,Label='P2LEV')
  ! Small buffer for batching <Sigma1|Tau> over the IP1 column block and tau vectors (VX pairs) into a single DGEMM
  call mma_allocate(TG3BUF,NASHT**4,Label='TG3BUF')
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
  ! If now any matrix element E(t1u1)E(t2u2)..E(tnun) is arranged
  ! such that the pair indices are non-decreasing, then the matrix
  ! element can be correctly computed by performing explicit
  ! excitations within the RAS space.
  ! But we also need the 'usual' pair index in order to use the
  ! packed addressing.

  NCI1 = CI_Lib_Space(iPrd)%nCSF(LSYM1)
  ! Overlap:
  if (LSYM1 == LSYM2) OVL = DDOT_(NCI1,CI1,1,CI2,1)
  ! Allocate as many vectors as possible:
  ! Wishful thinking:
  NVECS = 3*NASHT**2
  ! But what is really available?
  ! tags of the CI vectors for CI_Lib_Epq_Psi: CI1, CI2 and each buffered
  ! Sigma2 = E(YZ) Psi2 (applied for every IP2)
  call mma_allocate(TAG_S2,NASHT**2,Label='TAG_S2')
  TAG1 = CI_New_Tag()
  TAG2 = CI_New_Tag()
  if (Boxed) then
    call Box_Sections()
  else
    call mma_MaxDBLE(NTG3WRK)
    NTG3WRK = min(MXCI*NVECS,NTG3WRK)
    NVECS = NTG3WRK/MXCI
    NTG3WRK = NVECS*MXCI
    ! Find optimal subdivision of available vectors.
    ! Tau vectors get what the full sigma buffers leave, but at least 1/(2*NASHT+1) of the vectors,
    ! and at most 32 (= NCOL*NBATMX = 32 in mkfg3.F90)
    NVXBUF = min(32,max(1,NVECS/(2*NASHT+1),NVECS-2*NASHT**2))
    NYZBUF = nint(real(NVECS-NVXBUF,kind=wp)/real(NASHT,kind=wp),kind=iwp)
    NYZBUF = max(1,NYZBUF)
    NTUBUF = min(NASHT**2,NVECS-NVXBUF-NYZBUF)
    NYZBUF = NVECS-NVXBUF-NTUBUF
    ! Insufficient memory?
    if (NTUBUF <= 0) then
      write(u6,*) ' Too little memory left for MKTG3.'
      write(u6,*) ' Need at least 3 vectors of length MXCI=',MXCI
      call ABEND()
    end if
    if (NTUBUF <= (NASHT**2)/5) then
      write(u6,*) ' WARNING: MKTG3 will be inefficient owing to'
      write(u6,*) ' small memory.'
    end if
    call mma_allocate(TG3WRK,NTG3WRK,Label='TG3WRK')
    ! And divide it up:
    LSGM1 = 1
    LTAU = LSGM1+NTUBUF*MXCI
    LSGM2 = LTAU+NVXBUF*MXCI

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
        call CI_Lib_Epq_Psi(iPrd,IL,JL,One,LSYM2,CI2,TG3WRK(LTO),TAG2)
        TAG_S2(IP3-IP3STA+1) = CI_New_Tag()
        if (ISSG2 == LSYM1) TG1(IY,IZ) = DDOT_(NCI1,CI1,1,TG3WRK(LTO),1)
        LTO = LTO+MXCI
      end do
      ! Sectioning loops over pair indices IP1 (bra side):
      do IP1STA=IP3STA,NASHT**2,NTUBUF
        IP1END = min(NASHT**2,IP1STA-1+NTUBUF)
        ! Compute a section of sigma vectors E(UT)*PSI1 to memory:
        LTO = LSGM1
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
          call CI_Lib_Epq_Psi(iPrd,IL,JL,One,LSYM1,CI1,TG3WRK(LTO),TAG1)
          LTO = LTO+MXCI
        end do
        ! Now compute as many elements as possible:
        LFROM = LSGM2
        do IP3=IP3STA,IP3END
          if (IP3_Rank(IP3) /= MyRank) then
            LFROM = LFROM+MXCI
            cycle
          end if
          IY = CI_Lib_Space(istate)%L2Act(P2LEV(1,IP3))
          IZ = CI_Lib_Space(istate)%L2Act(P2LEV(2,IP3))
          ! LFROM will be start element of Sigma2=E(YZ) Psi2
          IYS = IASYM(IY)
          IZS = IASYM(IZ)
          ISSG2 = Mul(Mul(IYS,IZS),LSYM2)
          NVX = 0
          do IP2=IP3,IP1END
            IL = P2LEV(1,IP2)
            JL = P2LEV(2,IP2)
            IV = CI_Lib_Space(istate)%L2Act(IL)
            IX = CI_Lib_Space(istate)%L2Act(JL)
            IVS = IASYM(IV)
            IXS = IASYM(IX)
            ISTAU = Mul(Mul(IVS,IXS),ISSG2)
            NTAU = CI_Lib_Space(iPrd)%nCSF(ISTAU)
            L = LTAU+NVX*MXCI
            TG3WRK(L:L+MXCI-1) = Zero
            ! L will be start element of Tau=E(VX) Sigma2=E(VX) E(YZ) Psi2
            call CI_Lib_Epq_Psi(iPrd,IL,JL,One,ISSG2,TG3WRK(LFROM),TG3WRK(L),TAG_S2(IP3-IP3STA+1))
            if (ISTAU == LSYM1) TG2(IV,IX,IY,IZ) = DDOT_(NTAU,TG3WRK(L),1,CI1,1)
            NVX = NVX+1
            ! Collect tau vectors of the same symmetry and contract them at once with DGEMM
            if ((NVX < NVXBUF) .and. (IP2 < IP1END)) then
              IVS = IASYM(CI_Lib_Space(istate)%L2Act(P2LEV(1,IP2+1)))
              IXS = IASYM(CI_Lib_Space(istate)%L2Act(P2LEV(2,IP2+1)))
              if (Mul(Mul(IVS,IXS),ISSG2) == ISTAU) cycle
            end if
            IP1STAU = max(IP2-NVX+1,IP1STA)
            NB = IP1END-IP1STAU+1
            if (NB > 0) then
              L = LSGM1+MXCI*(IP1STAU-IP1STA)
              call DGEMM_('T','N',NB,NVX,NTAU,One,TG3WRK(L),MXCI,TG3WRK(LTAU),MXCI,Zero,TG3BUF,NB)
              do IVX=1,NVX
                IV = CI_Lib_Space(istate)%L2Act(P2LEV(1,IP2-NVX+IVX))
                IX = CI_Lib_Space(istate)%L2Act(P2LEV(2,IP2-NVX+IVX))
                do IP1=max(IP2-NVX+IVX,IP1STA),IP1END
                  IT = CI_Lib_Space(istate)%L2Act(P2LEV(1,IP1))
                  IU = CI_Lib_Space(istate)%L2Act(P2LEV(2,IP1))
                  ITS = IASYM(IT)
                  IUS = IASYM(IU)
                  ISSG1 = Mul(Mul(ITS,IUS),LSYM1)
                  if (ISSG1 == ISTAU) then
                    ! Here VAL is the value <PSI1|E(IT1,IU1)E(IT2,IU2)E(IT3,IU3)|PSI2>
                    ! Code to put it in correct place:
                    call get_tg3_index(IT,IU,IV,IX,IY,IZ,NASHT,jtuvxyz)
                    TG3(JTUVXYZ) = TG3BUF(IP1-IP1STAU+1+NB*(IVX-1))
                  end if
                  ! End of symmetry requirement IF-clause:
                end do
                ! End of IP1 loop.
              end do
            end if
            NVX = 0
            ! End of IP2 loop.
          end do
          LFROM = LFROM+MXCI
          ! End of IP3 loop.
        end do
        ! End of IP1STA sectioning loop
      end do
      ! End of IP3STA sectioning loop
    end do
    call mma_deallocate(TG3WRK)
  end if
  call mma_deallocate(TAG_S2)
  ! Now the computed elements of TG2 contain <PSI1|E(IT1,IU1)E(IT2,IU2)|PSI2>
  ! and TG3 contains <PSI1|E(IT1,IU1)E(IT2,IU2)E(IT3,IU3)|PSI2>
  ! Add here the necessary Kronecker deltas times 2-body matrix
  ! elements and lower, so we get a true normal-ordered density matrix
  ! element.

# ifdef _MOLCAS_MPP_
  if (Is_Real_Par()) then
    call GADGOP(TG1,NASHT**2,'+')
    call GADGOP(TG2,NASHT**4,'+')
    call GADGOP(TG3,NTG3,'+')
  end if
# endif

  ! First, the 2-particle density matrix:
  ! <PSI1|E(T,U,V,X)|PSI2>  = <PSI1|E(TU)E(VX)|PSI2> - D(V,U)*TG2(T,U,V,X)
  do IP1=1,NASHT**2
    IT = CI_Lib_Space(istate)%L2Act(P2LEV(1,IP1))
    IU = CI_Lib_Space(istate)%L2Act(P2LEV(2,IP1))
    do IP2=1,IP1
      IV = CI_Lib_Space(istate)%L2Act(P2LEV(1,IP2))
      IX = CI_Lib_Space(istate)%L2Act(P2LEV(2,IP2))
      if (IV == IU) TG2(IT,IU,IV,IX) = TG2(IT,IU,IV,IX)-TG1(IT,IX)
      TG2(IV,IX,IT,IU) = TG2(IT,IU,IV,IX)
    end do
  end do
  ! and then the 3-particle density matrix:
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
          call get_tg3_index(IT,IU,IV,IX,IY,IZ,NASHT,jtuvxyz)
          VAL = TG3(JTUVXYZ)
          if (IY == IX) then
            VAL = VAL-TG2(IT,IU,IV,IZ)
            if (IV == IU) VAL = VAL-TG1(IT,IZ)
          end if
          if (IV == IU) VAL = VAL-TG2(IT,IX,IY,IZ)
          if (IY == IU) VAL = VAL-TG2(IV,IX,IT,IZ)
          TG3(JTUVXYZ) = VAL
        end if
      end do
    end do
  end do
  call mma_deallocate(P2LEV)
  call mma_deallocate(TG3BUF)

else

  ! -Special code for the closed-shell or hi-spin cases:
  ! ISCF=1 for closed-shell, =2 for hispin
  OCC = Two
  if (ISCF == 2) OCC = One
  do IT=1,NASHT
    TG1(IT,IT) = OCC
  end do
  if (CI_Lib_Space(iState)%nActEl == 1) return
  do IT=1,NASHT
    do IU=1,NASHT
      TG2(IT,IT,IU,IU) = TG1(IT,IT)*TG1(IU,IU)
      if (IU == IT) then
        TG2(IT,IT,IU,IU) = TG2(IT,IT,IU,IU)-TG1(IT,IU)
      else
        TG2(IT,IU,IU,IT) = -TG1(IT,IT)
      end if
    end do
  end do
  if (CI_Lib_Space(iState)%nActEl == 2) return
  do IT1=1,CI_Lib_Space(iState)%nLev
    do IU1=1,CI_Lib_Space(iState)%nLev
      IND1 = IT1+NASHT*(IU1-1)
      do IT2=1,CI_Lib_Space(iState)%nLev
        do IU2=1,IU1
          IND2 = IT2+NASHT*(IU2-1)
          if (IND2 > IND1) cycle
          do IT3=1,CI_Lib_Space(iState)%nLev
            do IU3=1,IU2
              IND3 = IT3+NASHT*(IU3-1)
              if (IND3 > IND2) cycle
              VAL = TG1(IT1,IU1)*TG1(IT2,IU2)*TG1(IT3,IU3)

              ! Here VAL is the value <PSI1|E(IT1,IU1)E(IT2,IU2)E(IT3,IU3)|PSI2>
              ! Add here the necessary Kronecker deltas times 2-body matrix
              ! elements and lower, so we get a true normal-ordered density matrix
              ! element.

              ! <PSI1|E(T1,U1,T2,U2,T3,U3)|PSI2>
              ! = <PSI1|E(T1,U1)E(T2,U2)E(T3,U3)|PSI2>
              ! -D(T3,U2)*(TG2(T1,U1,T2,U3)+D(T2,U1)*TG1(T1,U3))
              ! -D(T2,U1)*TG2(T1,U2,T3,U3)
              ! -D(T3,U1)*TG2(T2,U2,T1,U3)

              if (IT3 == IU2) then
                VAL = VAL-TG2(IT1,IU1,IT2,IU3)
                if (IT2 == IU1) VAL = VAL-TG1(IT1,IU3)
              end if
              if (IT2 == IU1) VAL = VAL-TG2(IT1,IU2,IT3,IU3)
              if (IT3 == IU1) VAL = VAL-TG2(IT2,IU2,IT1,IU3)

              ! VAL is now =<PSI1|E(IT1,IU1,IT2,IU2,IT3,IU3)|PSI2>
              ITG3 = nTri3_Elem(IND1-1)+nTri_Elem(IND2-1)+IND3
              TG3(ITG3) = VAL

            end do
          end do
        end do
      end do
    end do
  end do

end if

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

!> The active orbitals of the pair index IP_.
subroutine Act_Orb(IP_,I_,J_)

  integer(kind=iwp), intent(in) :: IP_
  integer(kind=iwp), intent(out) :: I_, J_

  I_ = CI_Lib_Space(iState)%L2Act(P2LEV(1,IP_))
  J_ = CI_Lib_Space(iState)%L2Act(P2LEV(2,IP_))

end subroutine Act_Orb

!> Boxed (GAS): the products <PSI1|E(TU)E(VX)E(YZ)|PSI2> (TG3), and TG2 and
!> TG1, only where they can be non-zero. E_pq|Psi> is zero outside the box
!> P + s of the GAS space P, s = Shf(:,iShf(p,q)) (CI_Lib_Prod_Shifts). The
!> bra vectors E(UT)*PSI1 (Buf1) and the ket vectors (BufT, a batch for each
!> of the nCmp bra boxes that one ket vector can overlap) hold only the
!> components in the box Box(s,iSym) of the bra. A product that is skipped is
!> zero; its element still gets the Kronecker-delta terms below.
subroutine Box_Sections()

  integer(kind=iwp) :: iBox, iBra, iC1, iC2, iP1_, iP1E, iP1S, iP2_, iP3_, iP3E, iP3S, iSym, iSym1, iSym2, iSymT, iVX_, iYZ_, &
                       jBra, k, k0, LDB, n, nBra, nCmp, nK, nList, nPair, nS, nT, nV, nY
  logical(kind=iwp) :: LTG2
  integer(kind=iwp), allocatable :: iBras(:), iBx1(:), iCol(:), iList(:), iShf(:,:), iSymP(:), nBx1(:,:), Shf(:,:)
  real(kind=wp), allocatable :: Buf1(:,:), Buf2(:,:), BufK(:), BufT(:,:)
  type(SG_Box_Type), allocatable :: Box(:,:)

  nPair = NASHT**2
  call CI_Lib_Prod_Shifts(iState,iShf,Shf,nCmp)
  nS = size(Shf,2,kind=iwp)
  call CI_Lib_Prod_Boxes(iState,Shf,Box)
  LDB = 1
  do iSym=1,nSym
    LDB = max(LDB,maxval(Box(:,iSym)%nCSF))
  end do
  ! iSymP(ip): the symmetry of the pair ip; for the bra ip1 in Buf1, iBx1 its
  ! box and iCol its column (grouped by box and symmetry, nBx1 columns each)
  call mma_allocate(iSymP,nPair,Label='iSymP')
  call mma_allocate(iBx1,nPair,Label='iBx1')
  call mma_allocate(iCol,nPair,Label='iCol')
  call mma_allocate(nBx1,nS,nSym,Label='nBx1')
  call mma_allocate(iBras,nS,Label='iBras')
  call mma_allocate(iList,nPair,Label='iList')
  do iP1_=1,nPair
    call Act_Orb(iP1_,IT,IU)
    iSymP(iP1_) = Mul(IASYM(IT),IASYM(IU))
    iBx1(iP1_) = iShf(P2LEV(2,iP1_),P2LEV(1,iP1_))
  end do

  ! The memory: nV ket vectors per batch, nT bra vectors, nY vectors
  ! E(YZ)*PSI2 (whole space); all of them if possible, else a small nY.
  call mma_allocate(BufK,MXCI,Label='BufK')
  call mma_MaxDBLE(n)
  nV = min(32,nPair)
  if (nV*nCmp*LDB > n/4) nV = max(1,n/(4*nCmp*LDB))
  n = n-nV*nCmp*LDB
  nY = nPair
  if (nPair*(LDB+MXCI) > n) nY = min(nPair,max(1,n/(NASHT*MXCI)))
  nT = min(nPair,(n-nY*MXCI)/LDB)
  if (nT <= 0) then
    write(u6,*) ' Too little memory left for MKTG3.'
    write(u6,*) ' Lengths of the vectors (whole space, box):',MXCI,LDB
    call ABEND()
  end if
  call mma_allocate(BufT,LDB,nV*nCmp,Label='BufT')
  call mma_allocate(Buf1,LDB,nT,Label='Buf1')
  call mma_allocate(Buf2,MXCI,nY,Label='Buf2')

  do iP3S=1,nPair,nY
    iP3E = min(nPair,iP3S-1+nY)
    ! E(YZ)*PSI2 (only the IP3 of this rank)
    do iP3_=iP3S,iP3E
      if (IP3_Rank(iP3_) /= MyRank) cycle
      Buf2(:,iP3_-iP3S+1) = Zero
      call CI_Lib_Epq_Psi(iPrd,P2LEV(1,iP3_),P2LEV(2,iP3_),One,LSYM2,CI2,Buf2(:,iP3_-iP3S+1),TAG2)
      TAG_S2(iP3_-iP3S+1) = CI_New_Tag()
      call Act_Orb(iP3_,IY,IZ)
      if (Mul(iSymP(iP3_),LSYM2) == LSYM1) TG1(IY,IZ) = DDOT_(NCI1,CI1,1,Buf2(:,iP3_-iP3S+1),1)
    end do
    do iP1S=iP3S,nPair,nT
      iP1E = min(nPair,iP1S-1+nT)
      ! E(UT)*PSI1, grouped by box and symmetry
      n = 0
      do iSym=1,nSym
        do iBox=1,nS
          nBx1(iBox,iSym) = 0
          do iP1_=iP1S,iP1E
            if ((iBx1(iP1_) /= iBox) .or. (Mul(iSymP(iP1_),LSYM1) /= iSym)) cycle
            n = n+1
            iCol(iP1_) = n
            nBx1(iBox,iSym) = nBx1(iBox,iSym)+1
          end do
        end do
      end do
      do iP1_=iP1S,iP1E
        iSym1 = Mul(iSymP(iP1_),LSYM1)
        if (Box(iBx1(iP1_),iSym1)%nCSF == 0) cycle
        BufK(:) = Zero
        call CI_Lib_Epq_Psi(iPrd,P2LEV(2,iP1_),P2LEV(1,iP1_),One,LSYM1,CI1,BufK,TAG1)
        call SG_Box_Gather(Box(iBx1(iP1_),iSym1),BufK,Buf1(:,iCol(iP1_)))
      end do

      do iP3_=iP3S,iP3E
        if (IP3_Rank(iP3_) /= MyRank) cycle
        iSym2 = Mul(iSymP(iP3_),LSYM2)
        iYZ_ = iShf(P2LEV(1,iP3_),P2LEV(2,iP3_))
        ! E(YZ)*PSI2 = 0
        if (Box(iYZ_,iSym2)%nCSF == 0) cycle
        call Act_Orb(iP3_,IY,IZ)
        ! the operators E(VX) of the same symmetry and shift need the same boxes
        do iSym=1,nSym
          iSymT = Mul(iSym,iSym2)
          do iVX_=1,nS
            LTG2 = (iSymT == LSYM1) .and. CI_Lib_Prod_Allowed(iState,Shf(:,iYZ_)+Shf(:,iVX_))
            nBra = 0
            do iBra=1,nS
              if ((nBx1(iBra,iSymT) == 0) .or. (Box(iBra,iSymT)%nCSF == 0)) cycle
              if (.not. CI_Lib_Prod_Allowed(iState,Shf(:,iYZ_)+Shf(:,iVX_)-Shf(:,iBra))) cycle
              nBra = nBra+1
              iBras(nBra) = iBra
            end do
            if ((nBra == 0) .and. (.not. LTG2)) cycle
            nList = 0
            do iP2_=iP3_,iP1E
              if ((iSymP(iP2_) /= iSym) .or. (iShf(P2LEV(1,iP2_),P2LEV(2,iP2_)) /= iVX_)) cycle
              nList = nList+1
              iList(nList) = iP2_
            end do
            do k0=0,nList-1,nV
              nK = min(nV,nList-k0)
              do k=1,nK
                iP2_ = iList(k0+k)
                ! E(VX) E(YZ)*PSI2
                BufK(:) = Zero
                call CI_Lib_Epq_Psi(iPrd,P2LEV(1,iP2_),P2LEV(2,iP2_),One,iSym2,Buf2(:,iP3_-iP3S+1),BufK,TAG_S2(iP3_-iP3S+1))
                if (LTG2) then
                  call Act_Orb(iP2_,IV,IX)
                  TG2(IV,IX,IY,IZ) = DDOT_(NCI1,BufK,1,CI1,1)
                end if
                do jBra=1,nBra
                  call SG_Box_Gather(Box(iBras(jBra),iSymT),BufK,BufT(:,(jBra-1)*nV+k))
                end do
              end do
              do jBra=1,nBra
                iBra = iBras(jBra)
                ! the columns iC1..iC2 of Buf1 with IP1 >= IP2
                iC1 = huge(iC1)
                iC2 = 0
                do iP1_=max(iP1S,iList(k0+1)),iP1E
                  if ((iBx1(iP1_) /= iBra) .or. (Mul(iSymP(iP1_),LSYM1) /= iSymT)) cycle
                  iC1 = min(iC1,iCol(iP1_))
                  iC2 = max(iC2,iCol(iP1_))
                end do
                if (iC2 == 0) cycle
                ! (all columns that DGEMM reads: from a single one, ifort 13 may pass a copy)
                k = (jBra-1)*nV
                call DGEMM_('T','N',iC2-iC1+1,nK,Box(iBra,iSymT)%nCSF,One,Buf1(:,iC1:iC2),LDB,BufT(:,k+1:k+nK),LDB,Zero,TG3BUF, &
                            iC2-iC1+1)
                do k=1,nK
                  call Act_Orb(iList(k0+k),IV,IX)
                  do iP1_=max(iP1S,iList(k0+k)),iP1E
                    if ((iBx1(iP1_) /= iBra) .or. (Mul(iSymP(iP1_),LSYM1) /= iSymT)) cycle
                    call Act_Orb(iP1_,IT,IU)
                    call get_tg3_index(IT,IU,IV,IX,IY,IZ,NASHT,jtuvxyz)
                    TG3(JTUVXYZ) = TG3BUF(iCol(iP1_)-iC1+1+(iC2-iC1+1)*(k-1))
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
    end do
  end do

  call CI_Lib_Prod_Boxes_Free(Box)
  call mma_deallocate(iBras)
  call mma_deallocate(iBx1)
  call mma_deallocate(iCol)
  call mma_deallocate(iList)
  call mma_deallocate(iShf)
  call mma_deallocate(iSymP)
  call mma_deallocate(nBx1)
  call mma_deallocate(Shf)
  call mma_deallocate(Buf1)
  call mma_deallocate(Buf2)
  call mma_deallocate(BufK)
  call mma_deallocate(BufT)

end subroutine Box_Sections

end subroutine MKTG3_Core
