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
! Copyright (C) 1994, Per Ake Malmqvist                                *
!               2026, Roland Lindh                                     *
!***********************************************************************

!#define _DEBUGPRINT_
! E_pq|Psi> in the split graph (SG_Epq_Psi) and the operators built on it
! (E_pq E_qp diagonal, CI transformation SG_TRACI).
! (The interface is the module SGUGA.)
module SGUGA_Epq

use Index_Functions, only: iTri
use SGUGA_Core, only: CIS, CIStruct, EXS, EXStruct, Index_Coup_Block, SG_Checks, SGS, SGStruct
use CSF_Graph, only: CSFG_nPack
use Symmetry_Info, only: Mul
use BLAS_wrappers, only: daxpy_, dnrm2_
use Constants, only: Zero, One, Three, Half
use Definitions, only: wp, iwp, u6

#include "intent.fh"

implicit none
private

public :: SG_Epq_Psi, SG_EpqEqp_Diag, SG_Occ_Diag, SG_TRACI

contains

subroutine SG_Epq_Psi(SGS,CIS,EXS,IP,IQ,CPQ,ISYCI,CI,SGM,CI_Tag)

  use SGUGA_GPU_Rec, only: SG_Rec_Add, SG_Rec_Add_Fac, SG_Rec_Col, SG_Rec_Cross, SG_Rec_DiagL, SG_Rec_DiagU, SG_Rec_On, SG_Rec_Row
  use stdalloc, only: mma_allocate, mma_deallocate

# include "intent.fh"

  type(SGStruct), intent(in) :: SGS
  type(CIStruct), intent(in) :: CIS
  type(EXStruct), intent(inout), target :: EXS
  integer(kind=iwp), intent(in) :: IP, IQ, ISYCI
  real(kind=wp), intent(in) :: CPQ, CI(*)
  real(kind=wp), intent(_OUT_) :: SGM(*)
  ! CI_Tag: the tag of the vector CI (SG_New_Tag); the intermediates of a
  ! previous call with the same tag may be reused. SG_No_Reuse: no reuse.
  ! Without it the vector is recognized by its fingerprints (CI_Fingerprint,
  ! a pass over the vector).
  integer(kind=iwp), intent(in), optional :: CI_Tag
  integer(kind=iwp) :: I, IC, ICS, INDEO, IOC, iOff, IOLW, IOUW, IPPOW, IPSHFT, ISGSTA, ISTA, ISYDC, ISYDSG, ISYP, ISYPQ, ISYQ, &
                       ISYSGM, ISYUC, ISYUSG, iTag, J, JC, jOff, JP, JQ, JSTA, LICP, LICP1, LICP2, LLW, LUW, MV, MVSGM, MVX, NCP, &
                       NCP1, NCP2, nCSFs, NDWNC, NDWNSG, NS1, NUPC, NUPSG
  real(kind=wp) :: CI_ID(2), X
  real(kind=wp), allocatable :: Fac(:)
  logical(kind=iwp) :: Moved, Reuse_Sigma, Same_Key, Swap, Tagged, Test1, Test2
  ! declarations to facilitate the reuse of sigma vectors if possible (the key
  ! is kept in EXS, next to SGTMP)
  !   Reuse_Sigma, Swap, Test1, Test2, Moved, Tagged, Same_Key, iTag, CI_ID, iOff, jOff

  !*********************************************************************
  !  GIVEN ACTIVE LEVEL INDICES IP AND IQ, AND INPUT CI ARRAYS
  !  CI AND SGM, THIS ROUTINE ADDS TO SGM THE RESULT OF ACTING ON
  !  CI WITH THE NUMBER CPQ TIMES THE EXCITATION OPERATOR E(IP,IQ).
  !  THE ADDITIONAL ENTRIES IN THE PARAMETER LIST ARE TABLES THAT
  !  WERE PREPARED BY GINIT AND ITS SUBROUTINES.
  !*********************************************************************

  nCSFs = CIS%NCSF(ISYCI)
  ! SYMMETRY OF ORBITALS:
  ISYP = SGS%ISm(IP)
  ISYQ = SGS%ISm(IQ)
  ISYPQ = Mul(ISYP,ISYQ)
  ! SYMMETRY OF SIGMA ARRAY:
  ISYSGM = Mul(ISYPQ,ISYCI)

  if (IQ /= IP) then

    ! Unified code for the case P/=Q
    Swap = IQ > IP
    Test1 = merge(IQ <= SGS%MidLev,IP <= SGS%MidLev,Swap)
    Test2 = merge(SGS%MidLev < IP,SGS%MidLev < IQ,Swap)

    if (Test1) then

      ! EXCITING CASE, IQ<IP<=MIDLEV.
      INDEO = 2*SGS%nLev+iTri(IP,IQ)
      do MVSGM=1,CIS%nMidV
        do ISYUSG=1,SGS%nSym

          NS1 = CIS%NOCSF(ISYUSG,MVSGM,ISYSGM)
          if (NS1 == 0) cycle
          ISYDSG = Mul(ISYUSG,ISYSGM)           ! compute the lower symmetry
          ISYDC = Mul(ISYPQ,ISYDSG)             ! compute the symmetry of the sigma vector
          NDWNC = CIS%NOW(2,ISYDC,MVSGM)
          if (NDWNC == 0) cycle
          ISGSTA = CIS%IOCSF(ISYUSG,MVSGM,ISYSGM) ! get the off-set to the sigma vector block
          NUPSG = CIS%NOW(1,ISYUSG,MVSGM)           ! number of upper half-walks by symmetry and midvertex.
          IOC = CIS%IOCSF(ISYUSG,MVSGM,ISYCI)       ! get the off-set to the CI vector block
          NCP = merge(EXS%NOCP(INDEO,ISYDSG,MVSGM),EXS%NOCP(INDEO,ISYDC,MVSGM),Swap)
          if (NCP == 0) cycle
          NDWNSG = CIS%NOW(2,ISYDSG,MVSGM)

          ! get the off-set to the block of compressed coupling coefficients.
          LICP = merge(EXS%IOCP(INDEO,ISYDSG,MVSGM),EXS%IOCP(INDEO,ISYDC,MVSGM),Swap)
          ! CASE IS: LOWER HALF, EXCITE:
          call sort_icoup_block(EXS%ICOUP(1,LICP+1),NCP,Swap,Moved)
          ! the walk index (EXS%IOrd) of a reordered block must follow
          if (Moved .and. allocated(EXS%IOrd)) call Index_Coup_Block(EXS,LICP,NCP)
          if (SG_Rec_On) then
            call SG_Rec_Add(SG_Rec_Col,IOC,ISGSTA,NUPSG,NDWNC,NUPSG,NDWNSG,LICP,NCP,Swap,0,0,CPQ)
          else
            call Apply_col(CPQ,NUPSG,NDWNC,CI(IOC+1),NDWNSG,SGM(ISGSTA+1),NCP,EXS%ICOUP(1,LICP+1),swap=Swap)
          end if

        end do
      end do
    else if (Test2) then
      ! EXCITING CASE, MIDLEV<IQ<IP
      INDEO = 2*SGS%nLev+iTri(IP,IQ)
      do MVSGM=1,CIS%nMidV
        do ISYUSG=1,SGS%nSym
          NS1 = CIS%NOCSF(ISYUSG,MVSGM,ISYSGM)
          if (NS1 == 0) cycle
          ISYUC = Mul(ISYPQ,ISYUSG)
          NUPC = CIS%NOW(1,ISYUC,MVSGM)
          if (NUPC == 0) cycle
          ISGSTA = CIS%IOCSF(ISYUSG,MVSGM,ISYSGM)
          NUPSG = CIS%NOW(1,ISYUSG,MVSGM)
          ISYDSG = Mul(ISYUSG,ISYSGM)
          NDWNSG = CIS%NOW(2,ISYDSG,MVSGM)
          IOC = CIS%IOCSF(ISYUC,MVSGM,ISYCI)
          NCP = merge(EXS%NOCP(INDEO,ISYUSG,MVSGM),EXS%NOCP(INDEO,ISYUC,MVSGM),Swap)
          if (NCP == 0) cycle
          LICP = merge(EXS%IOCP(INDEO,ISYUSG,MVSGM),EXS%IOCP(INDEO,ISYUC,MVSGM),Swap)
          ! CASE IS: UPPER HALF, EXCITE:
          if (SG_Rec_On) then
            call SG_Rec_Add(SG_Rec_Row,IOC,ISGSTA,NUPC,NDWNSG,NUPSG,NDWNSG,LICP,NCP,Swap,0,0,CPQ)
          else
            call apply_row(CPQ,NDWNSG,NUPC,CI(IOC+1),NUPSG,SGM(ISGSTA+1),NCP,EXS%ICOUP(1,LICP+1),swap=Swap)
          end if
        end do
      end do
    else
      ! EXCITING CASE, IQ<=MIDLEV<IP
      !
      !   The canonical case, p>q
      !   sigma(Jl(m),Ju(m)) = Sum(Il(m'),Iu(m')) C(Il(m'),Iu(m'))
      !                       x A^p(Ju(m),Iu(m')) x A^q(Ju(m),Iu(m'))
      iOff = 1
      JP = merge(IQ,IP,SWAP)
      JQ = merge(IP,IQ,SWAP)
      ! The intermediates depend on the CI vector, on the upper-half orbital JP
      ! and on the symmetry of the lower-half orbital JQ.
      ! A tagged vector is recognized by its tag (the fingerprints only as the
      ! sanity check of SG_Checks), an untagged one by its fingerprints.
      Reuse_Sigma = .false.
      CI_ID(:) = Zero
      iTag = 0
      if (present(CI_Tag)) iTag = CI_Tag
      Tagged = iTag > 0
      if (EXS%Reuse_SGTMP .and. (iTag >= 0)) then
        Same_Key = EXS%Save_Valid .and. (EXS%Save_Owner == 1) .and. (EXS%Save_Swap .eqv. Swap) .and. (EXS%Save_U == JP) .and. &
                   (EXS%Save_LSym == SGS%ISm(JQ)) .and. (EXS%Save_CISym == ISYCI) .and. (EXS%Save_nCSF == nCSFs) .and. &
                   (EXS%Save_Tag == iTag)
        if (Tagged) then
          Reuse_Sigma = Same_Key
          if (SG_Checks) then
            CI_ID(:) = CI_Fingerprint(CI,nCSFs)
            if (Reuse_Sigma .and. any(EXS%Save_ID(:) /= CI_ID(:))) then
              write(u6,*) 'SG_Epq_Psi: the same tag for different CI vectors, tag ',iTag
              call Abend()
            end if
          end if
        else
          CI_ID(:) = CI_Fingerprint(CI,nCSFs)
          Reuse_Sigma = Same_Key .and. all(EXS%Save_ID(:) == CI_ID(:))
        end if
      end if
      ! Loop over all mid vertex
      do MVSGM=1,CIS%nMidV  ! m
        ! loop over delta b = -1 and +1
        do MV=1,2
          ! Find the connecting vertex, MVX=m' , in the case it exist.
          !
          ! In the the canonical case, p>q, we have the matrix element
          !
          !   A^p(Ju(m),Iu(m')), m'>m
          !
          !   Accessed INDEO,Gamma(Iu),m'
          MVX = merge(EXS%MVR(MVSGM,MV),EXS%MVL(MVSGM,MV),SWAP)
          if (MVX == 0) cycle
          if ((Swap .and. (MVX < MVSGM)) .or. ((.not. Swap) .and. (MVX > MVSGM))) then
            write(u6,*) 'SG_Epq_Psi: midvertex partner in the wrong order (MV, MVSGM, MVX, Swap):',MV,MVSGM,MVX,Swap
            call Abend()
          end if

          do ISYUSG=1,SGS%nSym
            NS1 = CIS%NOCSF(ISYUSG,MVSGM,ISYSGM)
            if (NS1 == 0) cycle
            ISGSTA = CIS%IOCSF(ISYUSG,MVSGM,ISYSGM)
            NUPSG = CIS%NOW(1,ISYUSG,MVSGM)
            ISYDSG = Mul(ISYUSG,ISYSGM)
            ISYUC = merge(Mul(ISYQ,ISYUSG),Mul(ISYP,ISYUSG),Swap)
            ISYDC = merge(Mul(ISYP,ISYDSG),Mul(ISYQ,ISYDSG),Swap)

            NUPC = CIS%NOW(1,ISYUC,MVX)
            if (NUPC == 0) cycle
            NDWNC = CIS%NOW(2,ISYDC,MVX)
            if (NDWNC == 0) cycle

            !       INDEO =merge(JP, SGS%nLev+JP, MV==1)
            INDEO = (MV-1)*SGS%nLev+JP
            NCP1 = merge(EXS%NOCP(INDEO,ISYUSG,MVSGM),EXS%NOCP(INDEO,ISYUC,MVX),Swap)
            if (NCP1 == 0) cycle

            ! CASE IS: UPPER HALF, EXCITE:
            LICP1 = merge(EXS%IOCP(INDEO,ISYUSG,MVSGM),EXS%IOCP(INDEO,ISYUC,MVX),Swap)
            IOC = CIS%IOCSF(ISYUC,MVX,ISYCI)

            ! IN CASE OF REUSE COMPUTE THE TEMPORARY SIGMA VECTOR REGARDLESS OF THE NCP2 VALUE.
            ! Put it at the offset jOff
            jOff = iOff
            if (EXS%Reuse_SGTMP .and. (.not. Reuse_Sigma) .and. (.not. SG_Rec_On)) &
              call Build_Crossing_Temporary(NDWNC,NUPC,CI(IOC+1),NUPSG,EXS%SGTMP(jOff),NCP1,EXS%ICOUP(1,LICP1+1),Swap)

            ! Update the pointer in SGTMP to the next slot.
            if (EXS%Reuse_SGTMP) then
              iOff = iOff+NUPSG*NDWNC
              if (iOff-1 > size(EXS%SGTMP,kind=iwp)) then
                write(u6,*) 'iOff-1>SIZE(EXS%SGTMP) -- 1'
                write(u6,*) iOff-1,size(EXS%SGTMP,kind=iwp)
                call Abend()
              end if
            end if

            !       INDEO = merge(JQ, SGS%nLev+JQ, MV==1)
            INDEO = (MV-1)*SGS%nLev+JQ
            NCP2 = merge(EXS%NOCP(INDEO,ISYDSG,MVSGM),EXS%NOCP(INDEO,ISYDC,MVX),Swap)
            if (NCP2 == 0) cycle

            ! In case of no reuse compute the sigma vector here.
            if ((.not. EXS%Reuse_SGTMP) .and. (.not. SG_Rec_On)) then
              jOff = 1
              call Build_Crossing_Temporary(NDWNC,NUPC,CI(IOC+1),NUPSG,EXS%SGTMP(jOff),NCP1,EXS%ICOUP(1,LICP1+1),Swap)
            end if

            ! CASE IS: LOWER HALF, EXCITE:
            NDWNSG = CIS%NOW(2,ISYDSG,MVSGM)
            LICP2 = merge(EXS%IOCP(INDEO,ISYDSG,MVSGM),EXS%IOCP(INDEO,ISYDC,MVX),Swap)
            if (SG_Rec_On) then
              call SG_Rec_Add(SG_Rec_Cross,IOC,ISGSTA,NUPC,NDWNC,NUPSG,NDWNSG,LICP1,NCP1,Swap,LICP2,NCP2,CPQ)
            else
              call Contract_Crossing_Temporary(CPQ,NUPSG,NDWNC,EXS%SGTMP(jOff),NDWNSG,SGM(ISGSTA+1),NCP2,EXS%ICOUP(1,LICP2+1), &
                                               Swap)
            end if

          end do
        end do
      end do

      if (EXS%Reuse_SGTMP) then
        if (.not. Reuse_Sigma) then
          EXS%Save_Valid = .true.
          EXS%Save_Owner = 1
          EXS%Save_Swap = Swap
          EXS%Save_U = JP
          EXS%Save_LSym = SGS%ISm(JQ)
          EXS%Save_CISym = ISYCI
          EXS%Save_nCSF = nCSFs
          EXS%Save_Tag = iTag
          EXS%Save_ID(:) = CI_ID(:)
          ! a vector used only once leaves nothing to reuse
          if (iTag < 0) EXS%Save_Valid = .false.
        end if
      else
        ! SGTMP was overwritten
        EXS%Save_Valid = .false.
      end if

    end if

  else

    ! THEN THIS IS A SPECIAL CASE.
    if (IP > SGS%MidLev) then

      ! SPECIAL CASE: WEIGHT OPERATOR, IP=IQ.
      ! IP=IQ>MIDLEV
      do MVSGM=1,CIS%nMidV
        do ISYUSG=1,SGS%nSym
          NS1 = CIS%NOCSF(ISYUSG,MVSGM,ISYSGM)
          if (NS1 == 0) cycle
          ISGSTA = CIS%IOCSF(ISYUSG,MVSGM,ISYSGM)
          NUPSG = CIS%NOW(1,ISYUSG,MVSGM)
          ISYDSG = Mul(ISYUSG,ISYSGM)
          NDWNSG = CIS%NOW(2,ISYDSG,MVSGM)
          IOUW = CIS%IOW(1,ISYUSG,MVSGM)
          IPSHFT = 2*(IP-1-SGS%MidLev)
          LUW = 1+IOUW-CIS%nIpWlk+IPSHFT/(2*CSFG_nPack)
          IPSHFT = mod(IPSHFT,2*CSFG_nPack)
          IPPOW = 2**IPSHFT
          if (SG_Rec_On) then
            ! factors (1+ICS)/2 of the upper walks: 0, 1, 1, 2 for the steps 0 to 3
            call SG_Rec_Add(SG_Rec_DiagU,ISGSTA,ISGSTA,NUPSG,NDWNSG,NUPSG,NDWNSG,0,0,.false.,0,0,CPQ)
            call mma_allocate(Fac,NUPSG,Label='SG_Rec_Fac')
            do I=1,NUPSG
              IC = CIS%ICase(LUW+I*CIS%nIpWlk)
              Fac(I) = real((1+mod(IC/IPPOW,4))/2,kind=wp)
            end do
            call SG_Rec_Add_Fac(NUPSG,Fac)
            call mma_deallocate(Fac)
            cycle
          end if
          do I=1,NUPSG
            IC = CIS%ICase(LUW+I*CIS%nIpWlk)
            ICS = mod(IC/IPPOW,4)
            if (ICS == 0) cycle
            X = CPQ*real((1+ICS)/2,kind=wp)
            ISTA = ISGSTA+I
            call DAXPY_(NDWNSG,X,CI(ISTA),NUPSG,SGM(ISTA),NUPSG)
          end do
        end do
      end do

    else

      ! SPECIAL CASE: WEIGHT OPERATOR, IP=IQ.
      ! IP=IQ < MIDLEV.
      do MVSGM=1,CIS%nMidV
        do ISYUSG=1,SGS%nSym
          NS1 = CIS%NOCSF(ISYUSG,MVSGM,ISYSGM)
          if (NS1 == 0) cycle
          ISGSTA = CIS%IOCSF(ISYUSG,MVSGM,ISYSGM)
          NUPSG = CIS%NOW(1,ISYUSG,MVSGM)
          ISYDSG = Mul(ISYUSG,ISYSGM)
          NDWNSG = CIS%NOW(2,ISYDSG,MVSGM)
          IOLW = CIS%IOW(2,ISYDSG,MVSGM)
          IPSHFT = 2*(IP-1)
          LLW = 1+IOLW-CIS%nIpWlk+IPSHFT/(2*CSFG_nPack)
          IPSHFT = mod(IPSHFT,2*CSFG_nPack)
          IPPOW = 2**IPSHFT
          if (SG_Rec_On) then
            ! factors (1+ICS)/2 of the lower walks
            call SG_Rec_Add(SG_Rec_DiagL,ISGSTA,ISGSTA,NUPSG,NDWNSG,NUPSG,NDWNSG,0,0,.false.,0,0,CPQ)
            call mma_allocate(Fac,NDWNSG,Label='SG_Rec_Fac')
            do J=1,NDWNSG
              JC = CIS%ICase(LLW+J*CIS%nIpWlk)
              Fac(J) = real((1+mod(JC/IPPOW,4))/2,kind=wp)
            end do
            call SG_Rec_Add_Fac(NDWNSG,Fac)
            call mma_deallocate(Fac)
            cycle
          end if
          do J=1,NDWNSG
            JC = CIS%ICase(LLW+J*CIS%nIpWlk)
            ICS = mod(JC/IPPOW,4)
            if (ICS == 0) cycle
            X = CPQ*real((1+ICS)/2,kind=wp)
            JSTA = ISGSTA+NUPSG*(J-1)+1
            SGM(JSTA:JSTA+NUPSG-1) = SGM(JSTA:JSTA+NUPSG-1)+X*CI(JSTA:JSTA+NUPSG-1)
          end do
        end do
      end do

    end if
  end if

  contains

  ! Two weighted checksums of the CI vector, with distinct, non-repeating
  ! weights 1+frac(i*w), so that vectors with equal component sums (e.g.
  ! E_pq e_I = c e_J) are told apart.
  function CI_Fingerprint(C,n) result(F)
    real(kind=wp) :: F(2)
    integer(kind=iwp), intent(in) :: n
    real(kind=wp), intent(in) :: C(n)
    integer(kind=iwp) :: k
    real(kind=wp) :: X
    real(kind=wp), parameter :: W1 = 0.6180339887498949_wp, W2 = 0.4142135623730951_wp
    F(:) = Zero
    do k=1,n
      X = real(k,kind=wp)
      F(1) = F(1)+C(k)*(One+(X*W1-aint(X*W1)))
      F(2) = F(2)+C(k)*(One+(X*W2-aint(X*W2)))
    end do
  end function CI_Fingerprint

  subroutine sort_icoup_block(ICOUP,NCP,swap,Moved)

    integer(kind=iwp), intent(in) :: NCP
    integer(kind=iwp), intent(inout) :: ICOUP(3,NCP)
    logical(kind=iwp), intent(in) :: swap
    logical(kind=iwp), intent(out) :: Moved
    integer(kind=iwp) :: i, j, temp(3)

    Moved = .false.
    do i=2,NCP
      temp(:) = ICOUP(:,i)
      j = i-1
      do while (j >= 1)
        if (swap) then
          if (ICOUP(1,j) <= temp(1)) exit
        else
          if (ICOUP(2,j) <= temp(2)) exit
        end if
        ICOUP(:,j+1) = ICOUP(:,j)
        j = j-1
        Moved = .true.
      end do
      ICOUP(:,j+1) = temp(:)
    end do
  end subroutine sort_icoup_block

  ! Reusable construction stage for a crossing excitation operator.
  subroutine Build_Crossing_Temporary(NDWN,NUPC,CI,NUPSG,TMP,NCP,ICOUP,Swap)
    integer(kind=iwp), intent(in) :: NDWN, NUPC, NUPSG, NCP, ICOUP(3,NCP)
    real(kind=wp), intent(in) :: CI(NUPC,NDWN)
    real(kind=wp), intent(out) :: TMP(NUPSG,NDWN)
    logical(kind=iwp), intent(in) :: Swap
    TMP(:,:) = Zero
    call Apply_row(One,NDWN,NUPC,CI,NUPSG,TMP,NCP,ICOUP,swap=Swap)
  end subroutine Build_Crossing_Temporary

  ! Reusable contraction stage for a crossing excitation operator.
  subroutine Contract_Crossing_Temporary(Scale,NUP,NDWNC,TMP,NDWNSG,SIGMA,NCP,ICOUP,Swap)
    integer(kind=iwp), intent(in) :: NUP, NDWNC, NDWNSG, NCP, ICOUP(3,NCP)
    real(kind=wp), intent(in) :: Scale, TMP(NUP,NDWNC)
    real(kind=wp), intent(inout) :: SIGMA(NUP,NDWNSG)
    logical(kind=iwp), intent(in) :: Swap
    call Apply_col(Scale,NUP,NDWNC,TMP,NDWNSG,SIGMA,NCP,ICOUP,swap=Swap)
  end subroutine Contract_Crossing_Temporary

  subroutine apply_col(CPQ,NUP,NDWNC,CI,NDWNSG,SIGMA,NCP,ICOUP,swap)

    ! SIGMA(:,I2) = SIGMA(:,I2) + CPQ*V*CI(:,I1) for every coupling (I1,I2,V)
    ! of the lower half (columns of the CSF block). One contiguous column update
    ! per coupling: the blocks are small, so gathering the columns for a GEMM
    ! cost more (copies, temporaries, call overhead) than it gained.
    integer(kind=iwp), intent(in) :: NUP, NDWNC, NDWNSG, NCP, ICOUP(3,NCP)
    real(kind=wp), intent(in) :: CPQ, CI(NUP,NDWNC)
    real(kind=wp), intent(inout) :: SIGMA(NUP,NDWNSG)
    logical(kind=iwp), intent(in) :: swap
    integer(kind=iwp) :: I1, I2, ICP, iFrom, iTo
    real(kind=wp) :: X

    ! with swap the roles of the walk indices are exchanged
    iTo = merge(1,2,swap)
    iFrom = merge(2,1,swap)
    do ICP=1,NCP
      I2 = ICOUP(iTo,ICP)
      I1 = ICOUP(iFrom,ICP)
      X = CPQ*EXS%VTab(ICOUP(3,ICP))
      SIGMA(:,I2) = SIGMA(:,I2)+X*CI(:,I1)
    end do

  end subroutine apply_col

  subroutine apply_row(CPQ,NDWN,NUPC,CI,NUPSG,SIGMA,NCP,ICOUP,swap)

    ! SIGMA(I2,:) = SIGMA(I2,:) + CPQ*V*CI(I1,:) for every coupling (I1,I2,V)
    ! of the upper half (rows of the CSF block). Columns outside, couplings
    ! inside: every access stays within one column of CI and of SIGMA (no
    ! strided rows, no tile copies).
    integer(kind=iwp), intent(in) :: NDWN, NUPC, NUPSG, NCP, ICOUP(3,NCP)
    real(kind=wp), intent(in) :: CPQ, CI(NUPC,NDWN)
    real(kind=wp), intent(inout) :: SIGMA(NUPSG,NDWN)
    logical(kind=iwp), intent(in) :: swap
    integer(kind=iwp) :: ICP, IDWN
    integer(kind=iwp), pointer :: I1LIST(:), I2LIST(:)
    real(kind=wp), pointer :: XLIST(:)

    XLIST => EXS%XLIST
    I1LIST => EXS%I1LIST
    I2LIST => EXS%I2LIST

    if (swap) then
      do ICP=1,NCP
        I1list(ICP) = ICOUP(2,ICP)
        I2list(ICP) = ICOUP(1,ICP)
        Xlist(ICP) = CPQ*EXS%VTab(ICOUP(3,ICP))
      end do
    else
      do ICP=1,NCP
        I1list(ICP) = ICOUP(1,ICP)
        I2list(ICP) = ICOUP(2,ICP)
        Xlist(ICP) = CPQ*EXS%VTab(ICOUP(3,ICP))
      end do
    end if

    do IDWN=1,NDWN
      do ICP=1,NCP
        SIGMA(I2list(ICP),IDWN) = SIGMA(I2list(ICP),IDWN)+Xlist(ICP)*CI(I1list(ICP),IDWN)
      end do
    end do

    nullify(XLIST,I1LIST,I2LIST)

  end subroutine apply_row

end subroutine SG_Epq_Psi

subroutine SG_Apply_Ak_Psi(iState,LSM,T,k,Scale,CI,Sigma)

  integer(kind=iwp), intent(in) :: iState, LSM, k
  real(kind=wp), intent(in) :: T(:,:), Scale, CI(:)
  real(kind=wp), intent(inout) :: Sigma(:)
  integer(kind=iwp) :: nLev, p
  real(kind=wp) :: CPK
  logical(kind=iwp) :: Save_Reuse
  real(kind=wp), parameter :: Thr = 1.0e-14_wp

  Save_reuse = EXS(istate)%Reuse_SGTMP
  EXS(istate)%Reuse_SGTMP = .false.

  nLev = size(T,1,kind=iwp)

  ! Sigma += Scale * sum_p (T_pk - delta_pk) E_pk CI, accumulated directly
  ! (the summation order of Malmqvist's original single-orbital step)
  do p=1,nLev

    ! Symmetry constraint

    if (SGS(iState)%ISm(p) /= SGS(iState)%ISm(k)) cycle

    ! CPK = Tpk - delta_pk

    CPK = T(p,k)

    if (p == k) CPK = CPK-One

    CPK = Scale*CPK

    if (abs(CPK) < Thr) cycle

    call SG_Epq_Psi(SGS(iState),CIS(iState),EXS(iState),p,k,CPK,LSM,CI,Sigma)

  end do

  EXS(istate)%Reuse_SGTMP = Save_reuse
end subroutine SG_Apply_Ak_Psi

subroutine SG_EpqEqp_Diag(SGS,CIS,EXS,IP,IQ,CPQ,ISYCI,CI,DIAG)

# include "intent.fh"

  type(SGStruct), intent(in) :: SGS
  type(CIStruct), intent(in) :: CIS
  type(EXStruct), intent(inout), target :: EXS
  integer(kind=iwp), intent(in) :: IP, IQ, ISYCI
  real(kind=wp), intent(in) :: CPQ
  real(kind=wp), intent(inout) :: CI(*)
  real(kind=wp), intent(_OUT_) :: DIAG(*)
  integer(kind=iwp) :: INDEO, IOC, iOff, ISYDC, ISYDSG, ISYP, ISYPQ, ISYQ, ISYSGM, ISYUC, ISYUSG, jOff, JP, JQ, LICP, LICP1, &
                       LICP2, MV, MVSGM, MVX, NCP, NCP1, NCP2, nCSFs, NDWNC, NDWNSG, NS1, NTMP, NUPC, NUPSG
  logical(kind=iwp) :: Reuse_Sigma, Swap, Test1, Test2
  ! declarations to facilitate the reuse of the intermediates in SGTMP (the key
  ! is kept in EXS; here they depend only on the couplings, not on CI)
  !   Reuse_Sigma, Swap, Test1, Test2, iOff, jOff, JP, JQ

  !*********************************************************************
  !  GIVEN ACTIVE LEVEL INDICES IP AND IQ, AND INPUT CI ARRAYS
  !  CI AND SGM, THIS ROUTINE ADDS TO SGM THE RESULT OF ACTING ON
  !  CI WITH THE NUMBER CPQ TIMES THE EXCITATION OPERATOR E(IP,IQ).
  !  THE ADDITIONAL ENTRIES IN THE PARAMETER LIST ARE TABLES THAT
  !  WERE PREPARED BY GINIT AND ITS SUBROUTINES.
  !*********************************************************************

  nCSFs = CIS%NCSF(ISYCI)
  ! SYMMETRY OF ORBITALS:
  ISYP = SGS%ISm(IP)
  ISYQ = SGS%ISm(IQ)
  ISYPQ = Mul(ISYP,ISYQ)
  ! SYMMETRY OF SIGMA ARRAY:
  ISYSGM = Mul(ISYPQ,ISYCI)

  Swap = IQ > IP
  Test1 = merge(IQ <= SGS%MidLev,IP <= SGS%MidLev,Swap)
  Test2 = merge(SGS%MidLev < IP,SGS%MidLev < IQ,Swap)

  if (IQ /= IP) then
    Swap = IQ > IP
    Test1 = merge(IQ <= SGS%MidLev,IP <= SGS%MidLev,Swap)
    Test2 = merge(SGS%MidLev < IP,SGS%MidLev < IQ,Swap)
    if (Test1) then
      ! EXCITING CASE, IQ<IP<=MIDLEV.
      INDEO = 2*SGS%nLev+iTri(IP,IQ)
      do MVSGM=1,CIS%nMidV
        do ISYUSG=1,SGS%nSym

          NS1 = CIS%NOCSF(ISYUSG,MVSGM,ISYSGM)
          if (NS1 == 0) cycle
          ISYDSG = Mul(ISYUSG,ISYSGM)           ! compute the lower symmetry
          ISYDC = Mul(ISYPQ,ISYDSG)             ! compute the symmetry of the sigma vector
          NDWNC = CIS%NOW(2,ISYDC,MVSGM)
          if (NDWNC == 0) cycle
          !       ISGSTA = CIS%IOCSF(ISYUSG,MVSGM,ISYSGM) ! get the off-set to the sigma vector block
          NUPSG = CIS%NOW(1,ISYUSG,MVSGM)           ! number of upper half-walks by symmetry and midvertex.
          IOC = CIS%IOCSF(ISYUSG,MVSGM,ISYCI)       ! get the off-set to the CI vector block
          NCP = merge(EXS%NOCP(INDEO,ISYDSG,MVSGM),EXS%NOCP(INDEO,ISYDC,MVSGM),SWAP)
          if (NCP == 0) cycle
          NDWNSG = CIS%NOW(2,ISYDSG,MVSGM)

          ! off-set to the block of compressed coupling coefficients.
          LICP = merge(EXS%IOCP(INDEO,ISYDSG,MVSGM),EXS%IOCP(INDEO,ISYDC,MVSGM),SWAP)
          ! CASE IS: LOWER HALF, EXCITE:

          !       call sort_icoup_block(EXS%ICOUP(1,LICP+1),NCP,Swap)
          !       call Apply_col(CPQ,NUPSG,NDWNC,CI(IOC+1),NDWNSG,SGM(ISGSTA+1),NCP,EXS%ICOUP(1,LICP+1),swap=Swap)
          call Apply_colX(CPQ,NUPSG,NDWNC,DIAG(IOC+1),NCP,EXS%ICOUP(1,LICP+1),swap=Swap)

        end do
      end do
    else if (Test2) then
      ! EXCITING CASE, MIDLEV<IQ<IP
      INDEO = 2*SGS%nLev+iTri(IP,IQ)
      do MVSGM=1,CIS%nMidV
        do ISYUSG=1,SGS%nSym
          NS1 = CIS%NOCSF(ISYUSG,MVSGM,ISYSGM)
          if (NS1 == 0) cycle
          ISYUC = Mul(ISYPQ,ISYUSG)
          NUPC = CIS%NOW(1,ISYUC,MVSGM)
          if (NUPC == 0) cycle
          !       ISGSTA = CIS%IOCSF(ISYUSG,MVSGM,ISYSGM)
          NUPSG = CIS%NOW(1,ISYUSG,MVSGM)
          ISYDSG = Mul(ISYUSG,ISYSGM)
          NDWNSG = CIS%NOW(2,ISYDSG,MVSGM)
          IOC = CIS%IOCSF(ISYUC,MVSGM,ISYCI)
          NCP = merge(EXS%NOCP(INDEO,ISYUSG,MVSGM),EXS%NOCP(INDEO,ISYUC,MVSGM),SWAP)
          if (NCP == 0) cycle
          LICP = merge(EXS%IOCP(INDEO,ISYUSG,MVSGM),EXS%IOCP(INDEO,ISYUC,MVSGM),SWAP)
          ! CASE IS: UPPER HALF, EXCITE:
          !       call apply_row(CPQ,NDWNSG,NUPC,CI(IOC+1),NUPSG,SGM(ISGSTA+1),NCP,EXS%ICOUP(1,LICP+1),swap=Swap)
          call apply_rowX(CPQ,NDWNSG,NUPC,DIAG(IOC+1),NCP,EXS%ICOUP(1,LICP+1),swap=Swap)
        end do
      end do
    else

      ! EXCITING CASE, IQ<=MIDLEV<IP

      iOff = 1
      JP = merge(IQ,IP,SWAP)
      JQ = merge(IP,IQ,SWAP)
      Reuse_Sigma = EXS%Reuse_SGTMP .and. EXS%Save_Valid .and. (EXS%Save_Owner == 2) .and. (EXS%Save_Swap .eqv. Swap) .and. &
                    (EXS%Save_U == JP) .and. (EXS%Save_LSym == SGS%ISm(JQ)) .and. (EXS%Save_CISym == ISYCI)

      do MVSGM=1,CIS%nMidV
        do MV=1,2
          MVX = merge(EXS%MVR(MVSGM,MV),EXS%MVL(MVSGM,MV),SWAP)
          if (MVX == 0) cycle
          do ISYUSG=1,SGS%nSym
            NS1 = CIS%NOCSF(ISYUSG,MVSGM,ISYSGM)
            if (NS1 == 0) cycle
            !         ISGSTA = CIS%IOCSF(ISYUSG,MVSGM,ISYSGM)
            NUPSG = CIS%NOW(1,ISYUSG,MVSGM)
            ISYDSG = Mul(ISYUSG,ISYSGM)
            ISYUC = merge(Mul(ISYQ,ISYUSG),Mul(ISYP,ISYUSG),SWAP)
            ISYDC = merge(Mul(ISYP,ISYDSG),Mul(ISYQ,ISYDSG),SWAP)

            NUPC = CIS%NOW(1,ISYUC,MVX)
            if (NUPC == 0) cycle
            NDWNC = CIS%NOW(2,ISYDC,MVX)
            if (NDWNC == 0) cycle

            INDEO = merge(merge(IQ,SGS%nLev+IQ,MV == 1),merge(IP,SGS%nLev+IP,MV == 1),SWAP)
            NCP1 = merge(EXS%NOCP(INDEO,ISYUSG,MVSGM),EXS%NOCP(INDEO,ISYUC,MVX),SWAP)
            if (NCP1 == 0) cycle

            ! CASE IS: UPPER HALF, EXCITE:
            LICP1 = merge(EXS%IOCP(INDEO,ISYUSG,MVSGM),EXS%IOCP(INDEO,ISYUC,MVX),Swap)
            IOC = CIS%IOCSF(ISYUC,MVX,ISYCI)

            ! IN CASE OF REUSE COMPUTE THE TEMPORARY SIGMA VECTOR REGARDLESS OF THE NCP2 VALUE.
            if (EXS%Reuse_SGTMP .and. (.not. Reuse_Sigma)) then
              NTMP = NUPC
              EXS%SGTMP(iOff:iOff+NTMP-1) = Zero
              !            call Apply_row(One,NDWNC,NUPC,CI(IOC+1),NUPSG,EXS%SGTMP(iOff),NCP1,EXS%ICOUP(1,LICP1+1),swap=Swap)
              call Apply_rowY(One,NUPC,EXS%SGTMP(iOff),NCP1,EXS%ICOUP(1,LICP1+1),swap=Swap)
            end if

            jOff = iOff
            if (EXS%Reuse_SGTMP) then
              iOff = iOff+NUPC
              if (iOff-1 > size(EXS%SGTMP,kind=iwp)) then
                write(u6,*) 'iOff-1>SIZE(EXS%SGTMP) -- 1'
                write(u6,*) iOff-1,size(EXS%SGTMP,kind=iwp)
                call Abend()
              end if
            end if

            INDEO = merge(merge(IP,SGS%nLev+IP,MV == 1),merge(IQ,SGS%nLev+IQ,MV == 1),SWAP)
            NCP2 = merge(EXS%NOCP(INDEO,ISYDSG,MVSGM),EXS%NOCP(INDEO,ISYDC,MVX),SWAP)
            if (NCP2 == 0) cycle

            if (.not. EXS%Reuse_SGTMP) then
              NTMP = NUPC
              EXS%SGTMP(jOff:jOff+NTMP-1) = Zero
              !            call Apply_row(One,NDWNC,NUPC,CI(IOC+1),NUPSG,EXS%SGTMP(jOff),NCP1,EXS%ICOUP(1,LICP1+1),swap=Swap)
              call Apply_rowY(One,NUPC,EXS%SGTMP(jOff),NCP1,EXS%ICOUP(1,LICP1+1),swap=Swap)
            end if

            ! CASE IS: LOWER HALF, EXCITE:
            NDWNSG = CIS%NOW(2,ISYDSG,MVSGM)
            LICP2 = merge(EXS%IOCP(INDEO,ISYDSG,MVSGM),EXS%IOCP(INDEO,ISYDC,MVX),SWAP)
            !         call Apply_col(CPQ,NUPSG,NDWNC,EXS%SGTMP(jOff),NDWNSG,SGM(ISGSTA+1),NCP2,EXS%ICOUP(1,LICP2+1),swap=Swap)
            call Apply_colY(CPQ,NUPC,EXS%SGTMP(jOff),NDWNC,DIAG(IOC+1),NCP2,EXS%ICOUP(1,LICP2+1),swap=Swap)

          end do
        end do
      end do
      if (EXS%Reuse_SGTMP) then
        if (.not. Reuse_Sigma) then
          EXS%Save_Valid = .true.
          EXS%Save_Owner = 2
          EXS%Save_Swap = Swap
          EXS%Save_U = JP
          EXS%Save_LSym = SGS%ISm(JQ)
          EXS%Save_CISym = ISYCI
          EXS%Save_nCSF = nCSFs
        end if
      else
        ! SGTMP was overwritten
        EXS%Save_Valid = .false.
      end if
    end if
  else
    CI(1:nCSFs) = One
    call SG_Epq_Psi(SGS,CIS,EXS,IP,IQ,CPQ,ISYCI,CI,DIAG)
    DIAG(1:nCSFs) = DIAG(1:nCSFs)**2
  end if

  contains

  subroutine apply_colX(CPQ,NUP,NDWNSG,SIGMA,NCP,ICOUP,swap)
    integer(kind=iwp), intent(in) :: NUP, NDWNSG, NCP, ICOUP(3,NCP)
    real(kind=wp), intent(in) :: CPQ
    real(kind=wp), intent(inout) :: SIGMA(NUP,NDWNSG)
    logical(kind=iwp), intent(in) :: swap   ! =.false. (EXC1), =.true. (DEX1)
    integer(kind=iwp) :: I1, ICP, idx, IUP, JLFT, JRGT
    real(kind=wp) :: X
    real(kind=wp), pointer :: VTAB(:)

    vTab => EXS%VTab
    do ICP=1,NCP
      JLFT = ICOUP(1,ICP)
      JRGT = ICOUP(2,ICP)

      I1 = merge(JRGT,JLFT,Swap)

      idx = ICOUP(3,ICP)
      X = (CPQ*VTab(idx))**2
!$OMP SIMD
      do IUP=1,NUP
        SIGMA(IUP,I1) = SIGMA(IUP,I1)+X
      end do
    end do
    nullify(vTab)
  end subroutine apply_colX

  subroutine apply_rowX(CPQ,NDWN,NUPSG,SIGMA,NCP,ICOUP,swap)
    integer(kind=iwp), intent(in) :: NDWN, NUPSG, NCP, ICOUP(3,NCP)
    real(kind=wp), intent(in) :: CPQ
    real(kind=wp), intent(inout) :: SIGMA(NUPSG,NDWN)
    logical(kind=iwp), intent(in) :: swap   ! =.false. (EXC2), =.true. (DEX2)
    integer(kind=iwp) :: I1, ICP, IDWN, idx, ILFT, IRGT
    real(kind=wp) :: X
    real(kind=wp), pointer :: VTAB(:)

    vTab => EXS%VTab
    do ICP=1,NCP
      ILFT = ICOUP(1,ICP)
      IRGT = ICOUP(2,ICP)

      I1 = merge(IRGT,ILFT,Swap)

      idx = ICOUP(3,ICP)
      X = (CPQ*VTab(idx))**2
!$OMP SIMD
      do IDWN=1,NDWN
        SIGMA(I1,IDWN) = SIGMA(I1,IDWN)+X
      end do
    end do
    nullify(vTab)
  end subroutine apply_rowX

  subroutine apply_rowY(CPQ,NUPSG,UP,NCP,ICOUP,swap)
    integer(kind=iwp), intent(in) :: NUPSG, NCP, ICOUP(3,NCP)
    real(kind=wp), intent(in) :: CPQ
    real(kind=wp), intent(inout) :: UP(NUPSG)
    logical(kind=iwp), intent(in) :: swap   ! =.false. (EXC2), =.true. (DEX2)
    integer(kind=iwp) :: I1, ICP, idx, ILFT, IRGT
    real(kind=wp) :: X
    real(kind=wp), pointer :: VTAB(:)

    vTab => EXS%VTab
    do ICP=1,NCP
      ILFT = ICOUP(1,ICP)
      IRGT = ICOUP(2,ICP)

      I1 = merge(IRGT,ILFT,SWAP)
      ! I2=MERGE(ILFT,IRGT,SWAP)

      idx = ICOUP(3,ICP)
      X = (CPQ*VTab(idx))**2
      UP(I1) = UP(I1)+X
    end do
    nullify(vTab)
  end subroutine apply_rowY

  subroutine apply_colY(CPQ,NUP,Up,NDWNSG,SIGMA,NCP,ICOUP,swap)
    integer(kind=iwp), intent(in) :: NUP, NDWNSG, NCP, ICOUP(3,NCP)
    real(kind=wp), intent(in) :: CPQ, Up(NUP)
    real(kind=wp), intent(inout) :: SIGMA(NUP,NDWNSG)
    logical(kind=iwp), intent(in) :: swap   ! =.false. (EXC1), =.true. (DEX1)
    integer(kind=iwp) :: I1, ICP, idx, IUP, JLFT, JRGT
    real(kind=wp) :: X
    real(kind=wp), pointer :: VTAB(:)

    vTab => EXS%VTab
    do ICP=1,NCP
      JLFT = ICOUP(1,ICP)
      JRGT = ICOUP(2,ICP)

      I1 = merge(JRGT,JLFT,Swap)
      ! I2=MERGE(JLFT,JRGT,Swap)

      idx = ICOUP(3,ICP)
      X = (CPQ*VTab(idx))**2
!$OMP SIMD
      do IUP=1,NUP
        SIGMA(IUP,I1) = SIGMA(IUP,I1)+X*Up(IUP)
      end do
    end do
    nullify(vTab)
  end subroutine apply_colY

end subroutine SG_EpqEqp_Diag

!> DIAG(I) = sum_lev n_lev(I) ETA(lev) for the CSFs I of symmetry ISYCI of
!> state iState (n the occupation numbers of the levels); from H0DIAG and
!> DIELMV of CASPT2: the upper and lower half walks of each (midvertex,
!> upper symmetry) block separately.
subroutine SG_Occ_Diag(iState,ISYCI,ETA,DIAG,nDiag)

  integer(kind=iwp), intent(in) :: iState, ISYCI, nDiag
  real(kind=wp), intent(in) :: ETA(*)
  real(kind=wp), intent(out) :: DIAG(nDiag)
  integer(kind=iwp) :: ICS, IEMU, ISYDWN, ISYUP, JCS, MV, NDWN, NUP

  DIAG(:) = Zero
  IEMU = 1
  do MV=1,CIS(iState)%nMidV
    do ISYUP=1,SGS(iState)%nSym
      NUP = CIS(iState)%NOW(1,ISYUP,MV)
      if (NUP == 0) cycle
      ISYDWN = Mul(ISYUP,ISYCI)
      NDWN = CIS(iState)%NOW(2,ISYDWN,MV)
      if (NDWN == 0) cycle
      ICS = 1+CIS(iState)%IOW(1,ISYUP,MV)
      JCS = 1+CIS(iState)%IOW(2,ISYDWN,MV)
      call Block_Diag(ICS,JCS,NUP,NDWN,DIAG(IEMU))
      IEMU = IEMU+NUP*NDWN
    end do
  end do

  contains

  subroutine Block_Diag(ICS,JCS,NUP,NDWN,EMU)
    integer(kind=iwp), intent(in) :: ICS, JCS, NUP, NDWN
    real(kind=wp), intent(inout) :: EMU(NUP,NDWN)
    integer(kind=iwp) :: I, IC, IC1, II, IOC, ISTEP, LEV, LV1, MidLev, nIpWlk, nLev
    real(kind=wp) :: rSum

    nIpWlk = CIS(iState)%nIpWlk
    nLev = SGS(iState)%nLev
    MidLev = SGS(iState)%MidLev
    ! the upper half walks
    do I=1,NUP
      II = ICS-1+NIPWLK*(I-1)
      rSum = Zero
      do LV1=MidLev+1,nLev,CSFG_nPack
        II = II+1
        IC = CIS(iState)%ICase(II)
        do LEV=LV1,min(LV1+(CSFG_nPack-1),nLev)
          IC1 = IC/4
          ISTEP = IC-4*IC1
          IOC = (ISTEP+1)/2
          rSum = rSum+real(IOC,kind=wp)*ETA(LEV)
          IC = IC1
        end do
      end do
      EMU(I,:) = EMU(I,:)+rSum
    end do
    ! the lower half walks
    do I=1,NDWN
      II = JCS-1+NIPWLK*(I-1)
      rSum = Zero
      do LV1=1,MidLev,CSFG_nPack
        II = II+1
        IC = CIS(iState)%ICase(II)
        do LEV=LV1,min(LV1+(CSFG_nPack-1),MidLev)
          IC1 = IC/4
          ISTEP = IC-4*IC1
          IOC = (ISTEP+1)/2
          rSum = rSum+real(IOC,kind=wp)*ETA(LEV)
          IC = IC1
        end do
      end do
      EMU(:,I) = EMU(:,I)+rSum
    end do
  end subroutine Block_Diag

end subroutine SG_Occ_Diag

!> The CI transformation for the orbital transformation T (square blocks per
!> symmetry, levels in symmetry order): Malmqvist's single-orbital steps,
!> symmetry by symmetry and in level order within a symmetry (steps of
!> different symmetries commute). Step k, as in Faro_RAS_traci:
!>   v0 = t_kk^n_k CI   (n_k the occupation of level k in each CSF),
!>   CI = v0 + H v0 + 1/2 H^2 v0,   H = sum_{p /= k} (t_pk/t_kk) E_pk;
!> the factor t_kk^n_k is applied exactly, not as a polynomial in t_kk-1.
!> Cancel (optional): the largest cancellation in the sum of a step,
!> max_k (||v0|| + ||CI_k - v0||)/||CI_k|| (CI_k the result of step k; for
!> t_kk = 0, where the expanded step is used, v0 = the input of the step), at
!> least 1. epsilon(1.0) * Cancel estimates the relative error of the result,
!> log10(Cancel) the digits lost; Cancel >= 1/epsilon(1.0) means that all
!> digits are lost (a caller should stop), huge(1.0) if a step cancels
!> exactly to a zero vector from nonzero terms. The
!> growth of the vector by H and its later return lose no digits and do not
!> count; neither does a loss inside the application of E_pk (none in
!> SGUGA, whose coupling coefficients are exact), nor the loss from the
!> rounding of T itself (about epsilon(1.0)/|t_kk|).
subroutine SG_TRACI(iState,LSM,T,nT,CI,nCSF,Cancel)

  use molcas, only: MxAct
  use stdalloc, only: mma_allocate, mma_deallocate

  integer(kind=iwp), intent(in) :: iState, LSM, nT, nCSF
  real(kind=wp), intent(in), target :: T(nT)
  real(kind=wp), intent(inout) :: CI(nCSF)
  real(kind=wp), intent(out), optional :: Cancel
  integer(kind=iwp) :: I, iOff, iSym, k, kLocal, Level(MxAct), nAct, nLev, p, pLocal
  real(kind=wp) :: fac(0:2), tkk, X
  real(kind=wp), allocatable :: Eta(:), nOcc(:), T2(:,:), TH(:,:), Tmp(:), V0(:)

  nLev = SGS(iState)%nLev

  call mma_allocate(T2,nLev,nLev,Label='T2')

  T2(:,:) = Zero
  iOff = 0

  do iSym=1,SGS(iState)%nSym

    nAct = 0

    do p=1,nLev
      if (SGS(iState)%ISm(p) == iSym) then
        nAct = nAct+1
        Level(nAct) = p
      end if
    end do

    do kLocal=1,nAct
      k = Level(kLocal)

      do pLocal=1,nAct
        p = Level(pLocal)
        T2(p,k) = T(iOff+pLocal+(kLocal-1)*nAct)
      end do
    end do
    iOff = iOff+nAct*nAct
  end do

  ! Work arrays: TH(:,k) = column k of H (t_pk/t_kk, and 1 on the diagonal,
  ! so that SG_Apply_Ak_Psi skips p = k); nOcc = n_k of the CSFs; V0 = v0
  ! of the step (for Cancel only)

  call mma_allocate(Tmp,nCSF,Label='tmp')
  call mma_allocate(nOcc,nCSF,Label='nOcc')
  call mma_allocate(Eta,nLev,Label='Eta')
  call mma_allocate(TH,nLev,nLev,Label='TH')
  if (present(Cancel)) then
    call mma_allocate(V0,nCSF,Label='V0')
    Cancel = One
  end if

  TH(:,:) = Zero

  do iSym=1,SGS(iState)%nSym
    do k=1,nLev
      if (SGS(iState)%ISm(k) /= iSym) cycle

      tkk = T2(k,k)
      TMP(:) = Zero

      if (tkk == Zero) then

        ! the factorized step divides by t_kk; the expansion around t_kk = 1
        ! is exact here (t_kk^n_k = 0 for n_k > 0):
        ! CI = CI + (3-t_kk)/2 A CI + 1/2 A^2 CI, A = sum_p (t_pk-delta_pk) E_pk
        if (present(Cancel)) V0(:) = CI(:)
        call SG_Apply_Ak_Psi(iState,LSM,T2,k,Half,CI,TMP)
        X = Three-tkk
        CI(:) = CI(:)+X*TMP(:)
        call SG_Apply_Ak_Psi(iState,LSM,T2,k,One,TMP,CI)

      else

        ! v0 = t_kk^n_k CI
        Eta(:) = Zero
        Eta(k) = One
        call SG_Occ_Diag(iState,LSM,Eta,nOcc,nCSF)
        fac(0) = One
        fac(1) = tkk
        fac(2) = tkk*tkk
        do I=1,nCSF
          CI(I) = fac(nint(nOcc(I),kind=iwp))*CI(I)
        end do

        ! CI = v0 + H (v0 + 1/2 H v0)
        TH(:,k) = T2(:,k)/tkk
        TH(k,k) = One
        TMP(:) = CI(:)
        if (present(Cancel)) V0(:) = CI(:)
        call SG_Apply_Ak_Psi(iState,LSM,TH,k,Half,CI,TMP)
        call SG_Apply_Ak_Psi(iState,LSM,TH,k,One,TMP,CI)

      end if

      if (present(Cancel)) Cancel = max(Cancel,SG_Step_Cancel(nCSF,V0,CI))

    end do
  end do

  ! Cleanup

  call mma_deallocate(Tmp)
  call mma_deallocate(nOcc)
  call mma_deallocate(Eta)
  call mma_deallocate(TH)
  call mma_deallocate(T2)
  if (present(Cancel)) call mma_deallocate(V0)

end subroutine SG_TRACI

!> The cancellation of one step of SG_TRACI, (||v0|| + ||Out - v0||)/||Out||:
!> 1 for a zero step, huge(1.0) if nonzero terms cancel exactly to a zero
!> vector. V0 is overwritten.
function SG_Step_Cancel(n,V0,Out) result(Cancel)

  integer(kind=iwp), intent(in) :: n
  real(kind=wp), intent(inout) :: V0(n)
  real(kind=wp), intent(in) :: Out(n)
  real(kind=wp) :: Cancel
  real(kind=wp) :: NormOut, Terms

  Terms = dnrm2_(n,V0,1)
  V0(:) = Out(:)-V0(:)
  Terms = Terms+dnrm2_(n,V0,1)
  NormOut = dnrm2_(n,Out,1)
  if (NormOut > Zero) then
    Cancel = Terms/NormOut
  else if (Terms > Zero) then
    Cancel = huge(Cancel)
  else
    Cancel = One
  end if

end function SG_Step_Cancel

end module SGUGA_Epq
