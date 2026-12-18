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
!#define _TEST_CSFDET_
! CSF <-> determinant expansion of the open shells (CDC, Mk_CDC) and the
! CSF/determinant reordering tables (Mk_SDREO_SGUGA).
! (The interface is the module SGUGA.)
module SGUGA_Dets

use Molcas, only: MxLev
use SGUGA_Core, only: Allocate_CDCInfo, Binomial, SG_Checks, SGStruct
use Symmetry_Info, only: Mul
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two, Half
use Definitions, only: wp, iwp, u6

#include "intent.fh"

implicit none
private

public :: generate_detspin, generate_twos, Mk_CDC, Mk_SDREO_SGUGA, sg_csfdet

contains

!> The CSF/determinant tables of the CAS graph SGS (CDCInfo): the CSFs of
!> spin S (2S+1 = SGS%iSpin) expanded in determinants of 2M_S = ms2 (default
!> ms2 = 2S; 0 <= ms2 <= 2S, ms2 of the parity of 2S)
subroutine Mk_CDC(SGS,ms2_In)

  type(SGStruct), intent(inout) :: SGS
  integer(kind=iwp), intent(in), optional :: ms2_In
  integer(kind=iwp) :: DOCOcc(SGS%nLev), i, iDOC, iOC, iOpen, iSOC, iStart, iSym, j, MaxOpen, MinOpen, ms2, mult, nClosed, &
                       nClosedOCP, nConf, nCSF, nDet, nDetSC, nDOC, nDOCList, nElec, NoNew, nSOC, nSOCList, SOCOcc(SGS%nLev)
  character(len=40) :: Txt
  integer(kind=iwp), allocatable :: detspin(:,:), nSOCSym(:), twos(:,:)

  call Allocate_CDCInfo(SGS%CDCInfo,[0,SGS%nLev],[SGS%iSpin,SGS%iSpin])
  SGS%CDCInfo(:,:)%nDet = 0

  mult = SGS%iSpin
  ms2 = mult-1
  if (present(ms2_In)) ms2 = ms2_In
  if ((ms2 < 0) .or. (ms2 > mult-1) .or. (mod(mult-1-ms2,2) /= 0)) then
    write(Txt,'(A,I0,A,I0)') '2M_S = ',ms2,', 2S+1 = ',mult
    call SysAbendMsg('Mk_CDC','invalid spin projection of the determinants:',trim(Txt))
  end if
  SGS%Det_MS2 = ms2

  ! the CSFs need at least 2S open shells (their determinants, any M_S <= S)
  MinOpen = mult-1
  MaxOpen = min(SGS%nActEl,2*SGS%nLev-SGS%nActel)
  if (mod(MaxOpen-MinOpen,2) /= 0) MaxOpen = MaxOpen-1

  call mma_allocate(nSOCSym,SGS%nSym,Label='nSOCSym')
  do iOpen=MinOpen,MaxOpen,2

    call count_detspin(iOpen,ms2,nDet)
    call count_twos(iOpen,mult,nCSF)

    SGS%CDCInfo(iOpen,mult)%nDet = nDet
    SGS%CDCInfo(iOpen,mult)%nCSF = nCSF

    nClosed = (SGS%nActEl-iOpen)/2
    SGS%CDCInfo(iOpen,Mult)%nClosed = nClosed

    nClosedOCP = binomial(nClosed,SGS%nLev)
    SGS%CDCInfo(iOpen,Mult)%nClosedOCP = nClosedOCP

    nSOC = binomial(iOpen,SGS%nLev)

    if (nClosed > 0) then
      call mma_allocate(SGS%CDCInfo(iOpen,mult)%DOC,nClosed,nClosedOCP,Label='DOC')
      iDOC = 0
      call Make_DOCs(1,1)
      if (SG_Checks) then  ! sanity check, only when verifying CI developments
        if (iDOC /= SGS%CDCInfo(iOpen,mult)%nClosedOCP) then
          write(u6,*) 'DOC generation failed'
          write(u6,*) 'Generated = ',iDOC
          write(u6,*) 'Expected  = ',SGS%CDCInfo(iOpen,mult)%nClosedOCP
          call Abend()
        end if
      end if
    end if

    nSOCSym(:) = 0

    call mma_allocate(SGS%CDCInfo(iOpen,mult)%nOCP,SGS%nSym,Label='nOCP')

    call mma_allocate(SGS%CDCInfo(iOpen,mult)%nOpenOCP,SGS%nSym,Label='nOpenOCP')
    SGS%CDCInfo(iOpen,mult)%nOpenOCP(:) = 0

    call Count_OpenShell_OCPs(SGS%ISm,SGS%nLev,iOpen,SGS%nSym,SGS%CDCInfo(iOpen,mult)%nOpenOCP)

    SGS%CDCInfo(iOpen,mult)%nOCP(:) = SGS%CDCInfo(iOpen,mult)%nOpenOCP(:)*SGS%CDCInfo(iOpen,mult)%nClosedOCP

    if (iOpen > 0) then
      call mma_allocate(SGS%CDCInfo(iOpen,mult)%SOC,iOpen,nSOC,Label='SOC')

      call mma_allocate(SGS%CDCInfo(iOpen,mult)%SOCSym,nSOC,Label='SOCSym')
      iSOC = 0
      nSOCSym(:) = 0
      call Make_SOCs(1,1,1)

      if (SG_Checks) then  ! sanity check, only when verifying CI developments
        if (iSOC /= nSOC) then
          write(u6,*) 'SOC generation failed'
          write(u6,*) 'Generated = ',iSOC
          write(u6,*) 'Expected  = ',nSOC
          call Abend()
        end if
        do iSym=1,SGS%nSym
          if (nSOCSym(iSym) /= SGS%CDCInfo(iOpen,mult)%nOpenOCP(iSym)) then
            write(u6,*) 'SOC symmetry count mismatch'
            write(u6,*) 'ISYM     = ',iSym
            write(u6,*) 'GENERATED= ',nSOCSym(iSym)
            write(u6,*) 'EXPECTED = ',SGS%CDCInfo(iOpen,mult)%nOpenOCP(iSym)
            call Abend()
          end if
        end do
      end if

    end if

    ! Allocate and initialize the reverse list: iDOC,iSOC -> iOC

    if (allocated(SGS%CDCInfo(iOpen,mult)%DOC)) then
      nDOCList = size(SGS%CDCInfo(iOpen,mult)%DOC,2,kind=iwp)
    else
      nDOCList = 1
    end if
    if (allocated(SGS%CDCInfo(iOpen,mult)%SOC)) then
      nSOCList = size(SGS%CDCInfo(iOpen,mult)%SOC,2,kind=iwp)
    else
      nSOCList = 1
    end if
    call mma_allocate(SGS%CDCInfo(iOpen,mult)%OCReverse,nDOCList,nSOCList,SGS%nSym,Label='OCReverse')

    SGS%CDCInfo(iOpen,mult)%OCReverse(:,:,:) = 0

    if ((SGS%CDCInfo(iOpen,mult)%nDet > 0) .and. (SGS%CDCInfo(iOpen,mult)%nCSF > 0)) then

      call generate_detspin(iOpen,ms2,detspin,nDet)

      call mma_allocate(SGS%CDCInfo(iOpen,mult)%DetSpin,[lbound(detspin,1,kind=iwp),ubound(detspin,1,kind=iwp)], &
                        [lbound(detspin,2,kind=iwp),ubound(detspin,2,kind=iwp)],Label='DetSpin')

      SGS%CDCInfo(iOpen,mult)%DetSpin(:,:) = detspin(:,:)

      call generate_twos(iOpen,mult,twos,nCSF)
      call mma_allocate(SGS%CDCInfo(iOpen,mult)%Twos,[lbound(twos,1,kind=iwp),ubound(twos,1,kind=iwp)], &
                        [lbound(twos,2,kind=iwp),ubound(twos,2,kind=iwp)],Label='Twos')

      SGS%CDCInfo(iOpen,mult)%Twos(:,:) = twos(:,:)

      call mma_allocate(SGS%CDCInfo(iOpen,mult)%CDC,nDet,nCSF,Label='CDC')

      call sg_csfdet(iOpen,nDet,detspin,nCSF,twos,SGS%CDCInfo(iOpen,mult)%CDC)

      ! keep this for the time being.
      if (mult == 1) then

        nDetSC = max(1,nDet/2)
        SGS%CDCInfo(iOpen,mult)%nDetSC = nDetSC

        call mma_allocate(SGS%CDCInfo(iOpen,mult)%DTOC,nDetSC,nCSF,Label='DTOC')

        call mma_allocate(SGS%CDCInfo(iOpen,mult)%Pair,nDet,Label='Pair')

        if (nDet > 1) then
          call mk_dtoc_singlet(nDet,nCSF,SGS%CDCInfo(iOpen,mult)%DetSpin,SGS%CDCInfo(iOpen,mult)%CDC,SGS%CDCInfo(iOpen,mult)%Pair, &
                               SGS%CDCInfo(iOpen,mult)%DTOC)
        else if (nDet == 1) then
          SGS%CDCInfo(iOpen,mult)%Pair(1) = 1
          SGS%CDCInfo(iOpen,mult)%DTOC(1,1) = SGS%CDCInfo(iOpen,mult)%CDC(1,1)
        else
          write(u6,*) 'Mk_CDC: illegal nDet value: nDet<0'
          call Abend()
        end if
      end if

      call mma_deallocate(detspin)
      call mma_deallocate(twos)

    end if

    if (SG_Checks) then  ! sanity check, only when verifying CI developments
      do iSym=1,SGS%nSym
        if (SGS%CDCInfo(iOpen,mult)%nOCP(iSym) /= SGS%CDCInfo(iOpen,mult)%nOpenOCP(iSym)*SGS%CDCInfo(iOpen,mult)%nClosedOCP) &
          call Abend()
      end do

      if (sum(SGS%CDCInfo(iOpen,mult)%nOpenOCP) /= binomial(iOpen,SGS%nLev)) call Abend()
    end if

    ! Compute the number of orbital occupatation configurations per symmetry.
    ! Here the order doesn't matter, we will deal with that in the next loop
    ! where we copy the Lucia order.

    call mma_allocate(SGS%CDCInfo(iOpen,Mult)%nOCSym,SGS%nSym,Label='nOCSym')

    SGS%CDCInfo(iOpen,mult)%nOCSym(:) = SGS%CDCInfo(iOpen,mult)%nClosedOCP*SGS%CDCInfo(iOpen,mult)%nOpenOCP(:)

    call mma_allocate(SGS%CDCInfo(iOpen,mult)%OCDOC,maxval(SGS%CDCInfo(iOpen,mult)%nOCSym),SGS%nSym,Label='OCDOC')

    call mma_allocate(SGS%CDCInfo(iOpen,mult)%OCSOC,maxval(SGS%CDCInfo(iOpen,mult)%nOCSym),SGS%nSym,Label='OCSOC')

    SGS%CDCInfo(iOpen,mult)%OCDOC(:,:) = 0
    SGS%CDCInfo(iOpen,mult)%OCSOC(:,:) = 0
  end do

  call mma_deallocate(nSOCSym)

  call mma_allocate(SGS%OC,SGS%nActel,Label='OC')

  ! Now loop over the Orbital Configurations a la Lucia.
  ! For each OC identify the symmtry and store away the iDOC and iSOC indicies.

  ! Reset and use now as a counter
  do iOpen=MinOpen,MaxOpen,2
    SGS%CDCInfo(iOpen,mult)%nOCSym(:) = 0
  end do

  nElec = SGS%nActEl
  nConf = 0
  NoNew = 0
  call Nxt_OC(SGS%OC,nElec,SGS%nLev,1,NoNew)

  do while (NoNew == 0)
    nConf = nConf+1

    call Decode_OC(SGS%OC,nElec,nDOC,DOCOcc,nSOC,SOCOcc)

    if ((nSOC < MinOpen) .or. (nSOC > MaxOpen)) then
      call Nxt_OC(SGS%OC,nElec,SGS%nLev,0,NoNew)
      cycle
    end if

    iDOC = 1
    do i=1,nDOC
      if (i == 1) then
        iStart = 1
      else
        iStart = DOCOcc(i-1)+1
      end if
      do j=iStart,DOCOcc(i)-1
        iDOC = iDOC+Binomial(nDOC-i,SGS%nLev-j)
      end do
    end do

    if (SG_Checks) then  ! sanity check, only when verifying CI developments
      if (nDOC > 0) then
        do i=1,nDOC
          if (DOCOcc(i) /= SGS%CDCInfo(nSOC,mult)%DOC(i,iDOC)) then
            write(u6,*) 'DOC ranking mismatch'
            write(u6,'(A,20I4)') 'DOC OCC = ',DOCOcc(1:nDOC)
            write(u6,'(A,I6)') 'iDOC    = ',iDOC
            write(u6,'(A,20I4)') 'DOC TAB = ',SGS%CDCInfo(nSOC,mult)%DOC(1:nDOC,iDOC)
            call Abend()
          end if
        end do
      end if
    end if

    iSOC = 1
    do i=1,nSOC

      if (i == 1) then
        iStart = 1
      else
        iStart = SOCOcc(i-1)+1
      end if

      do j=iStart,SOCOcc(i)-1
        iSOC = iSOC+Binomial(nSOC-i,SGS%nLev-j)
      end do

    end do

    if (SG_Checks) then  ! sanity check, only when verifying CI developments
      if (nSOC > 0) then
        do i=1,nSOC
          if (SOCOcc(i) /= SGS%CDCInfo(nSOC,mult)%SOC(i,iSOC)) then
            write(u6,*) 'SOC ranking mismatch'
            write(u6,'(A,20I4)') 'SOC OCC = ',SOCOcc(1:nSOC)
            write(u6,'(A,I6)') 'iSOC    = ',iSOC
            write(u6,'(A,20I4)') 'SOC TAB = ',SGS%CDCInfo(nSOC,mult)%SOC(1:nSOC,iSOC)
            call Abend()
          end if
        end do
      end if
      !  Write(u6,'(A,4I8)') 'OC:', nConf,nSOC,iDOC,iSOC
    end if

    if (nSOC == 0) then
      iSym = 1
      iSOC = 1
    else
      iSym = SOC_Sym(SGS%ISm,nSOC,SOCOcc)

      if (SG_Checks) then  ! sanity check, only when verifying CI developments
        do i=1,nSOC
          if (SOCOcc(i) /= SGS%CDCInfo(nSOC,mult)%SOC(i,iSOC)) then
            write(u6,*) 'SOC ranking mismatch'
            write(u6,'(A,20I4)') 'SOC OCC = ',SOCOcc(1:nSOC)
            write(u6,'(A,I6)') 'iSOC    = ',iSOC
            write(u6,'(A,20I4)') 'SOC TAB = ',SGS%CDCInfo(nSOC,mult)%SOC(1:nSOC,iSOC)
            call Abend()
          end if
        end do

        if (iSym /= SGS%CDCInfo(nSOC,mult)%SOCSym(iSOC)) then
          write(u6,*) 'SOC symmetry mismatch'
          call Abend()
        end if
      end if
    end if

    SGS%CDCInfo(nSOC,mult)%nOCSym(iSym) = SGS%CDCInfo(nSOC,mult)%nOCSym(iSym)+1

    iOC = SGS%CDCInfo(nSOC,mult)%nOCSym(iSym)

    SGS%CDCInfo(nSOC,mult)%OCDOC(iOC,iSym) = iDOC
    SGS%CDCInfo(nSOC,mult)%OCSOC(iOC,iSym) = iSOC

    SGS%CDCInfo(nSOC,mult)%OCReverse(iDOC,iSOC,iSym) = iOC

    call Nxt_OC(SGS%OC,nElec,SGS%nLev,0,NoNew)

  end do

  contains

  subroutine mk_dtoc_singlet(nDet,nCSF,DetSpin,CDC,Pair,DTOC)

    integer(kind=iwp), intent(in) :: nDet, nCSF, DetSpin(:,:)
    real(kind=wp), intent(in) :: CDC(nDet,nCSF)
    integer(kind=iwp), intent(out) :: Pair(nDet)
    real(kind=wp), intent(out) :: DTOC(nDet/2,nCSF)
    integer(kind=iwp) :: iDet, iRow, jDet

    Pair(:) = 0

    ! Determine spin-reversal partner for every determinant

    do iDet=1,nDet

      do jDet=1,nDet

        if (all(DetSpin(:,iDet) == 1-DetSpin(:,jDet))) then
          Pair(iDet) = jDet
          exit
        end if

      end do

      if (Pair(iDet) == 0) then
        write(u6,*) 'MK_DTOC_SINGLET: partner not found'
        write(u6,*) 'IDET =',iDet
        call Abend()
      end if

    end do

    ! Generate Lucia DTOC matrix.
    !
    ! Keep one determinant from every spin-reversal pair
    ! and renormalize by sqrt(2).

    iRow = 0

    do iDet=1,nDet

      ! Lucia/SPNCOM ordering:
      ! keep determinants with first spin = alpha

      if (DetSpin(1,iDet) == 1) then

        iRow = iRow+1

        DTOC(iRow,:) = sqrt(Two)*CDC(iDet,:)

      end if

    end do

    if (iRow /= max(1,nDet/2)) then
      write(u6,*) 'MK_DTOC_SINGLET: incorrect number of pairs'
      write(u6,*) 'Generated =',iRow
      write(u6,*) 'Expected  =',max(1,nDet/2)
      call Abend()
    end if

  end subroutine mk_dtoc_singlet

  recursive subroutine Make_SOCs(iPos,iStart,iSym)

    integer(kind=iwp), intent(in) :: iPos, iStart, iSym
    integer(kind=iwp) :: i
    integer(kind=iwp), save :: work(MxLev)

    if (iPos > iOpen) then

      iSOC = iSOC+1

      SGS%CDCInfo(iOpen,mult)%SOC(:,iSOC) = work(1:iOpen)
      SGS%CDCInfo(iOpen,mult)%SOCSym(iSOC) = iSym

      nSOCSym(iSym) = nSOCSym(iSym)+1

#     ifdef _DEBUGPRINT_
      write(u6,*) 'ISm = ',SGS%ISm(1:SGS%nLev)
      write(u6,*) 'NOPEN=',iOpen,' SOC=',iSOC,' OCC=',work(1:iOpen),' SYM=',iSym
#     endif
      return
    end if

    do i=iStart,SGS%nLev-(iOpen-iPos)

      work(iPos) = i

      call Make_SOCs(iPos+1,i+1,Mul(iSym,SGS%ISm(i)))

    end do

  end subroutine Make_SOCs
  recursive subroutine Make_DOCs(iPos,iStart)

    integer(kind=iwp), intent(in) :: iPos, iStart
    integer(kind=iwp) :: i
    integer(kind=iwp), save :: work(MxLev)

    !  Completed DOC

    if (iPos > nClosed) then
      iDOC = iDOC+1
      SGS%CDCInfo(iOpen,mult)%DOC(:,iDOC) = work(1:nClosed)
#     ifdef _DEBUGPRINT_
      write(u6,'(A,I4,A,100I4)') 'NOPEN=',iOpen,' DOC=',iDOC,SGS%CDCInfo(iOpen,mult)%DOC(:,iDOC)
#     endif
      return
    end if

    !  Lexical combinations

    do i=iStart,SGS%nLev-(nClosed-iPos)
      work(iPos) = i
      call Make_DOCs(iPos+1,i+1)
    end do

  end subroutine Make_DOCs

  subroutine count_detspin(nopen,ms2,ndet)

    integer(kind=iwp), intent(in) :: nopen, ms2
    integer(kind=iwp), intent(out) :: ndet
    integer(kind=iwp) :: ibit, mx

    ndet = 0
    mx = 2**nopen

    do ibit=0,mx-1
      if (2*popcnt(ibit)-nopen == ms2) ndet = ndet+1
    end do

  end subroutine count_detspin

  subroutine count_twos(nopen,mult,ncsf)

    integer(kind=iwp), intent(in) :: nopen, mult
    integer(kind=iwp), intent(out) :: ncsf
    integer(kind=iwp) :: i, ibit, ms2l, mx
    logical(kind=iwp) :: upper

    ncsf = 0
    mx = 2**nopen

    do ibit=0,mx-1

      ms2l = 0
      upper = .true.

      do i=1,nopen

        if (ibits(ibit,i-1,1) == 1) then
          ms2l = ms2l+1
        else
          ms2l = ms2l-1
        end if

        if (ms2l < 0) then
          upper = .false.
          exit
        end if

      end do

      if (.not. upper) cycle
      if (ms2l /= mult-1) cycle

      ncsf = ncsf+1

    end do

  end subroutine count_twos

end subroutine Mk_CDC

!***********************************************************************
! Construct the SD reordering information required by the SGUGA-based
! CAS SD-CSF codec.
!
! Initial version:
!   Loop over the alpha and beta string symmetry pairs compatible with
!   the requested total spatial symmetry.
!***********************************************************************

subroutine Mk_SDREO_SGUGA(SGS)

  use Data_Structures, only: Allocate_DT

  type(SGStruct), intent(inout) :: SGS
  integer(kind=iwp) :: DOCOcc(SGS%nActel), i, iAdr, iAdrSDConfOrder, iAlphaS, iASm, iBetaS, iBSm, iDet, iDetOC(SGS%nActEl), &
                       iDetSP(SGS%nActEl), iDOC, iOC, iOpen, iOpenOffset(0:SGS%nLev), iRefSm, iSign, iSOC, iSpinPattern, jOpen, &
                       MaxOpen, MinOpen, mult, nAlpha, nAlphaS, nAlphaSSym(SGS%nSym), nBeta, nBetaS, nBetaSSym(SGS%nSym), &
                       nDetSector, nDetTotal, nDouble, nMapped, nOC, nOCSector, nOpen, nSym, OpenSP(SGS%nActel), SOCOcc(SGS%nActel)
  integer(kind=iwp), allocatable :: AlphaStrings(:,:), BetaStrings(:,:)

  nSym = SGS%nSym
  mult = SGS%iSpin

  ! There is one SD reorder list for each total symmetry.

  call Allocate_DT(SGS%SDREO,[1,nSym],'SGS%SDREO')

  ! The determinants of the CDC tables (Mk_CDC: 2M_S = Det_MS2, by default
  ! the highest component M_S = S):
  !
  !   nAlpha + nBeta = nActEl
  !   nAlpha - nBeta = 2*Ms = Det_MS2
  !
  ! For M_S < S the determinants with fewer than 2S open shells hold no
  ! CSF of spin S: they keep their positions in the determinant vector
  ! (Det_nDet), but SDREO maps only the others.

  nAlpha = (SGS%nActEl+SGS%Det_MS2)/2
  nBeta = (SGS%nActEl-SGS%Det_MS2)/2
  call mma_deallocate(SGS%Det_nDet,safe='*')
  call mma_allocate(SGS%Det_nDet,nSym,Label='Det_nDet')

  call Count_Strings_By_Symmetry(SGS,nAlpha,nAlphaSSym)
  call Count_Strings_By_Symmetry(SGS,nBeta,nBetaSSym)

  ! Outer loop over possible total spatial symmetries.
  do iRefSm=1,nSym

    MinOpen = mult-1

    MaxOpen = min(SGS%nActEl,2*SGS%nLev-SGS%nActEl)
    if (mod(MaxOpen-MinOpen,2) /= 0) MaxOpen = MaxOpen-1

    iOpenOffset(:) = 0
    iAdr = 0
    do jOpen=MinOpen,MaxOpen,2
      iOpenOffset(jOpen) = iAdr
      nOCSector = SGS%CDCInfo(jOpen,mult)%nOCSym(iRefSm)
      nDetSector = SGS%CDCInfo(jOpen,mult)%nDet

      iAdr = iAdr+nOCSector*nDetSector
    end do
    nDetTotal = iAdr

    call mma_deallocate(SGS%SDREO(iRefSm)%A,safe='*')

    call mma_allocate(SGS%SDREO(iRefSm)%A,nDetTotal,Label='List')

    SGS%SDREO(iRefSm)%A(:) = 0

    ! Loop over symmetry blocks in the same order as LUCIA.
    iDet = 0
    nMapped = 0

    do iASm=1,nSym

      iBSm = Mul(iASm,iRefSm)

      nAlphaS = nAlphaSSym(iASm)
      nBetaS = nBetaSSym(iBSm)

      if (nAlphaS*nBetaS == 0) cycle

      call mma_allocate(AlphaStrings,max(1,nAlpha),nAlphaS,Label='AStrings')
      call mma_allocate(BetaStrings,max(1,nBeta),nBetaS,Label='BStrings')

      AlphaStrings(:,:) = 0
      BetaStrings(:,:) = 0

      call GenerateStringSet(nAlpha,iASm,nAlphaS,AlphaStrings)
      call GenerateStringSet(nBeta,iBSm,nBetaS,BetaStrings)

      do iBetaS=1,nBetaS
        do iAlphaS=1,nAlphaS

          call BuildOrderedDeterminant(AlphaStrings(:,iAlphaS),BetaStrings(:,iBetaS),nAlpha,nBeta,iDetOC,iDetSP,iSign)

          call ExtractOccupationPattern(iDetOC,iDetSP,SGS%nActEl,DOCOcc,SOCOcc,OpenSP,nDouble,nOpen)

          ! iDet: the position in the determinant vector
          iDet = iDet+1
          if (nOpen < mult-1) cycle
          nMapped = nMapped+1

          iOpen = nOpen

          if (SG_Checks) then  ! sanity check, only when verifying CI developments
            if (2*nDouble+iOpen /= SGS%nActEl) then
              write(u6,*) 'Mk_SDREO_SGUGA_new: inconsistent occupation counts'
              call Abend()
            end if
            if (mod(iOpen,2) /= mod(SGS%nActEl,2)) then
              write(u6,*) 'Mk_SDREO_SGUGA_new: invalid number of open orbitals'
              call Abend()
            end if

            if (iOpen > 0) then
              if (count(OpenSP(1:iOpen) == 1,kind=iwp) /= nAlpha-nDouble) then
                write(u6,*) 'Mk_SDREO_SGUGA_new: incorrect open alpha count'
                call Abend()
              end if
              if (count(OpenSP(1:iOpen) == -1,kind=iwp) /= nBeta-nDouble) then
                write(u6,*) 'Mk_SDREO_SGUGA_new: incorrect open beta count'
                call Abend()
              end if
            else
              if ((nAlpha /= nDouble) .or. (nBeta /= nDouble)) then
                write(u6,*) 'Mk_SDREO_SGUGA_new: invalid closed-shell determinant'
                call Abend()
              end if
            end if
            if ((nDouble /= 0) .and. (.not. allocated(SGS%CDCInfo(nOpen,mult)%DOC))) then
              write(u6,*) 'Mk_SDREO_SGUGA_new: ...%DOC not allocated while nDouble /= 0!'
              call Abend()
            end if
          end if
          if (nDouble == 0) then
            iDOC = 1
          else
            call FindDOCIndex(iDetOC,nAlpha+nBeta,SGS%CDCInfo(nOpen,mult)%DOC,iDOC)
          end if

          if (nOpen == 0) then
            iSOC = 1
          else
            call FindSOCIndex(iDetOC,nAlpha+nBeta,SGS%CDCInfo(nOpen,mult)%SOC,iSOC)
          end if

          nOC = SGS%CDCInfo(nOpen,mult)%nOCSym(iRefSm)

          call FindOCIndex(iDOC,iSOC,SGS%CDCInfo(nOpen,mult)%OCDOC(:,iRefSm),SGS%CDCInfo(nOpen,mult)%OCSOC(:,iRefSm),nOC,iOC)

          if (SG_Checks) then  ! sanity check, only when verifying CI developments
            if (SGS%CDCInfo(nOpen,Mult)%OCReverse(iDOC,iSOC,iRefSm) /= iOC) then
              write(u6,'(A)') 'SGS%CDCInfo(nOpen,Mult)%OCReverse(iDOC,iSOC,iRefSm) /= iOC'
              call Abend()
            end if
          end if

          call FindSpinIndex(OpenSP,iOpen,SGS%CDCInfo(iOpen,mult)%DetSpin,iSpinPattern)

          if (SG_Checks) then  ! sanity check, only when verifying CI developments
            do i=1,iOpen
              if (OpenSP(i) == 1) then
                if (SGS%CDCInfo(iOpen,mult)%DetSpin(i,iSpinPattern) /= 1) then
                  write(u6,'(A)') 'Mk_SDREO_SGUGA_New: alpha-spin mismatch'
                  call Abend()
                end if
              else
                if (SGS%CDCInfo(iOpen,mult)%DetSpin(i,iSpinPattern) /= 0) then
                  write(u6,'(A)') 'Mk_SDREO_SGUGA_New: beta-spin mismatch'
                  call Abend()
                end if
              end if
            end do
          end if
          iAdrSDConfOrder = iOpenOffset(iOpen)+(iOC-1)*SGS%CDCInfo(iOpen,mult)%nDet+iSpinPattern
          if (SG_Checks) then  ! sanity check, only when verifying CI developments
            if ((iAdrSDConfOrder < 1) .or. (iAdrSDConfOrder > nDetTotal)) then
              write(u6,'(A,2(1X,I0))') 'ADDRESS RANGE',iAdrSDConfOrder,nDetTotal
              write(u6,'(A)') 'Mk_SDREO_SGUGA_New: invalid configuration address'
              call Abend()
            end if
            if (SGS%SDREO(iRefSm)%A(iAdrSDConfOrder) /= 0) then
              write(u6,'(A,3(1X,I0))') 'DUPLICATE SDREO',iRefSm,iAdrSDConfOrder,iDet
              write(u6,'(A)') 'Mk_SDREO_SGUGA: duplicate SDREO address'
              call Abend()
            end if
          end if

          SGS%SDREO(iRefSm)%A(iAdrSDConfOrder) = iSign*iDet

        end do
      end do

      call mma_deallocate(AlphaStrings)
      call mma_deallocate(BetaStrings)

    end do
    if (SG_Checks) then  ! sanity check, only when verifying CI developments
      if (nMapped /= nDetTotal) then
        write(u6,'(A,3(1X,I0))') 'SDREO SIZE MISMATCH',iRefSm,nMapped,nDetTotal
        write(u6,'(A)') 'Mk_SDREO_SGUGA: incorrect determinant count'
        call Abend()
      end if

      if (any(SGS%SDREO(iRefSm)%A == 0)) then
        write(u6,'(A,1X,I0)') 'INCOMPLETE SDREO FOR SYMMETRY',iRefSm
        write(u6,'(A)') 'Mk_SDREO_SGUGA: incomplete SDREO vector'
        call Abend()
      end if
    end if
    SGS%Det_nDet(iRefSm) = iDet

  end do

  contains

  subroutine FindSpinIndex(OpenSP,iOpen,DetSpin,iSpinPattern)

    integer(kind=iwp), intent(in) :: iOpen, OpenSP(max(1,iOpen)), DetSpin(:,:)
    integer(kind=iwp), intent(out) :: iSpinPattern
    integer(kind=iwp) :: i, j, nMatch, nSpin, SpinValue
    logical(kind=iwp) :: Match

    nSpin = size(DetSpin,2,kind=iwp)
    iSpinPattern = 0
    nMatch = 0

    if (iOpen == 0) then

      if (nSpin /= 1) then
        write(u6,'(A)') 'FindSpinIndex: invalid closed-shell spin table'
        call Abend()
      end if

      iSpinPattern = 1
      return

    end if

    if (size(DetSpin,1,kind=iwp) < iOpen) then
      write(u6,'(A)') 'FindSpinIndex: spin table has too few rows'
      call Abend()
    end if

    SpinValue = -1
    do j=1,nSpin

      Match = .true.

      do i=1,iOpen

        if (OpenSP(i) == 1) then
          SpinValue = 1
        else if (OpenSP(i) == -1) then
          SpinValue = 0
        else
          write(u6,'(A)') 'FindSpinIndex: invalid open-shell spin'
          call Abend()
        end if

        if (DetSpin(i,j) /= SpinValue) then
          Match = .false.
          exit
        end if

      end do

      if (Match) then
        iSpinPattern = j
        nMatch = nMatch+1
      end if

    end do

    if (nMatch == 0) then
      write(u6,'(A)') 'FindSpinIndex: open-spin pattern not found'
      write(u6,'(A,2(1X,I0))') 'IOPEN NSPIN',iOpen,nSpin
      write(u6,'(A)') 'FindSpinIndex: spin pattern not found'
      call Abend()
    end if

    if (nMatch > 1) then
      write(u6,'(A,1X,I0)') 'FindSpinIndex: duplicate count',nMatch
      write(u6,'(A)') 'FindSpinIndex: duplicate spin pattern'
      call Abend()
    end if

  end subroutine FindSpinIndex

  subroutine FindOCIndex(iDOC,iSOC,OCDOC,OCSOC,nOC,iOC)

    integer(kind=iwp), intent(in) :: iDOC, iSOC, OCDOC(:), OCSOC(:), nOC
    integer(kind=iwp), intent(out) :: iOC
    integer(kind=iwp) :: i, nMatch

    if (nOC < 1) then
      write(u6,'(A)') 'FindOCIndex: no configurations for symmetry'
      call Abend()
    end if

    if ((nOC > size(OCDOC,kind=iwp)) .or. (nOC > size(OCSOC,kind=iwp))) then
      write(u6,'(A)') 'FindOCIndex: invalid configuration count'
      call Abend()
    end if

    iOC = 0
    nMatch = 0

    do i=1,nOC

      if (OCDOC(i) /= iDOC) cycle
      if (OCSOC(i) /= iSOC) cycle

      iOC = i
      nMatch = nMatch+1

    end do

    if (nMatch == 0) then
      write(u6,'(A)') 'FindOCIndex: occupation configuration not found'
      write(u6,'(A,2(1X,I0))') 'IDOC ISOC',iDOC,iSOC
      write(u6,'(A,1X,I0)') 'NOC',nOC
      write(u6,'(A)') 'FindOCIndex: configuration not found'
      call Abend()
    end if

    if (nMatch > 1) then
      write(u6,'(A)') 'FindOCIndex: duplicate occupation configuration'
      write(u6,'(A,2(1X,I0))') 'IDOC ISOC',iDOC,iSOC
      write(u6,'(A,1X,I0)') 'NMATCH',nMatch
      write(u6,'(A)') 'FindOCIndex: duplicate configuration'
      call Abend()
    end if

  end subroutine FindOCIndex

  subroutine FindSOCIndex(iDetOC,nElec,SOCTable,iSOC)

    integer(kind=iwp), intent(in) :: nElec, iDetOC(nElec), SOCTable(:,:)
    integer(kind=iwp), intent(out) :: iSOC
    integer(kind=iwp) :: i, j, nSOC
    logical(kind=iwp) :: Match

    nSOC = size(SOCTable,1,kind=iwp)
    iSOC = 0

    do j=1,size(SOCTable,2,kind=iwp)

      Match = .true.

      do i=1,nSOC
        if (count(iDetOC == SOCTable(i,j),kind=iwp) /= 1) then
          Match = .false.
          exit
        end if
      end do

      if (Match) then
        iSOC = j
        exit
      end if

    end do

    if (iSOC == 0) Error stop 'FindSOCIndex: SOC list not found'

  end subroutine FindSOCIndex

  subroutine FindDOCIndex(iDetOC,nElec,DOCTable,iDOC)

    integer(kind=iwp), intent(in) :: nElec, iDetOC(nElec), DOCTable(:,:)
    integer(kind=iwp), intent(out) :: iDOC
    integer(kind=iwp) :: DOCOcc(size(DOCTable,1)), iElec, jDOC, nDOC, nDOCTable

    nDOC = 0
    nDOCTable = size(DOCTable,2,kind=iwp)
    iElec = 1
    iDOC = 0

    do while (iElec <= nElec)

      if (iElec < nElec) then
        if (iDetOC(iElec) == iDetOC(iElec+1)) then

          nDOC = nDOC+1

          if (nDOC > size(DOCOcc,kind=iwp)) Error stop 'FindDOCIndex: too many double occupations'

          DOCOcc(nDOC) = iDetOC(iElec)
          iElec = iElec+2
          cycle

        end if
      end if

      iElec = iElec+1

    end do

    if (nDOC == 0) then

      if (size(DOCTable,1,kind=iwp) /= 0) Error stop 'FindDOCIndex: expected zero-length DOC table'

      if (size(DOCTable,2,kind=iwp) /= 1) Error stop 'FindDOCIndex: invalid empty DOC table'

      iDOC = 1
      return

    end if

    if (nDOC /= size(DOCTable,1,kind=iwp)) Error stop 'FindDOCIndex: inconsistent number of double occupations'

    do jDOC=1,nDOCTable
      if (all(DOCOcc(1:nDOC) == DOCTable(:,jDOC))) then
        iDOC = jDOC
        exit
      end if
    end do

    if (iDOC == 0) Error stop 'FindDOCIndex: DOC occupation not found'

  end subroutine FindDOCIndex

  subroutine ExtractOccupationPattern(iDetOC,iDetSP,nElec,DOCOcc,SOCOcc,OpenSP,nDouble,nOpen)

    integer(kind=iwp), intent(in) :: nElec, iDetOC(nElec), iDetSP(nElec)
    integer(kind=iwp), intent(out) :: DOCOcc(nElec), SOCOcc(nElec), OpenSP(nElec), nDouble, nOpen
    integer(kind=iwp) :: iElec

    DOCOcc(:) = 0
    SOCOcc(:) = 0
    OpenSP(:) = 0

    nDouble = 0
    nOpen = 0

    iElec = 1

    do while (iElec <= nElec)

      if (iElec < nElec) then

        if (iDetOC(iElec) == iDetOC(iElec+1)) then

          ! A repeated orbital number represents a doubly
          ! occupied orbital. BuildOrderedDeterminant places
          ! the alpha electron before the beta electron.

          if ((iDetSP(iElec) /= 1) .or. (iDetSP(iElec+1) /= -1)) Error stop 'ExtractOccupationPattern: invalid double occupation'

          nDouble = nDouble+1
          DOCOcc(nDouble) = iDetOC(iElec)

          iElec = iElec+2
          cycle

        end if

      end if

      ! A non-repeated orbital number represents a singly
      ! occupied orbital.

      if (abs(iDetSP(iElec)) /= 1) Error stop 'ExtractOccupationPattern: invalid spin label'

      nOpen = nOpen+1
      SOCOcc(nOpen) = iDetOC(iElec)
      OpenSP(nOpen) = iDetSP(iElec)

      iElec = iElec+1

    end do

    ! Every electron must belong either to a doubly occupied
    ! orbital or to a singly occupied orbital.

    if (2*nDouble+nOpen /= nElec) Error stop 'ExtractOccupationPattern:*inconsistent electron count'

  end subroutine ExtractOccupationpattern

  subroutine BuildOrderedDeterminant(AlphaString,BetaString,nAlpha,nBeta,iDetOC,iDetSP,iSign)

    integer(kind=iwp), intent(in) :: nAlpha, nBeta, AlphaString(max(1,nAlpha)), BetaString(max(1,nBeta))
    integer(kind=iwp), intent(out) :: iDetOC(nAlpha+nBeta), iDetSP(nAlpha+nBeta), iSign
    integer(kind=iwp) :: iAlpha, iBeta, iElec, nCross

    iAlpha = 1
    iBeta = 1
    iSign = 1

    do iElec=1,nAlpha+nBeta

      if ((iAlpha <= nAlpha) .and. (iBeta <= nBeta)) then

        if (AlphaString(iAlpha) <= BetaString(iBeta)) then

          ! Add the next alpha electron.  The use of <= ensures
          ! that alpha precedes beta in a doubly occupied orbital.

          iDetOC(iElec) = AlphaString(iAlpha)
          iDetSP(iElec) = 1

          iAlpha = iAlpha+1

        else

          ! Add the next beta electron.

          iDetOC(iElec) = BetaString(iBeta)
          iDetSP(iElec) = -1

          ! This beta electron passes all remaining alpha electrons.

          nCross = nAlpha-iAlpha+1

          if (mod(nCross,2) /= 0) iSign = -iSign

          iBeta = iBeta+1

        end if

      else if (iBeta > nBeta) then

        ! No beta electrons remain.

        iDetOC(iElec) = AlphaString(iAlpha)
        iDetSP(iElec) = 1

        iAlpha = iAlpha+1

      else

        ! No alpha electrons remain.

        iDetOC(iElec) = BetaString(iBeta)
        iDetSP(iElec) = -1

        iBeta = iBeta+1

      end if

    end do

    ! Basic consistency checks.

    do iElec=2,nAlpha+nBeta
      if (iDetOC(iElec) < iDetOC(iElec-1)) Error stop 'BuildOrderedDeterminant: unordered occupation list'

      if (iDetOC(iElec) == iDetOC(iElec-1)) then
        if ((iDetSP(iElec-1) /= 1) .or. (iDetSP(iElec) /= -1)) Error stop 'BuildOrderedDeterminant: invalid double occupation'
      end if
    end do

  end subroutine BuildOrderedDeterminant

  subroutine Count_Strings_By_Symmetry(SGS,nElec,nStringSym)

    type(SGStruct), intent(in) :: SGS
    integer(kind=iwp), intent(in) :: nElec
    integer(kind=iwp), intent(out) :: nStringSym(SGS%nSym)
    integer(kind=iwp) :: iOrb, iSym, newSym, nOcc, nString(0:nElec,SGS%nSym), nStringNew(0:nElec,SGS%nSym)

    ! nString(nOcc,iSym) is the number of strings constructed
    ! from the orbitals processed so far that contain nOcc
    ! electrons and have spatial symmetry iSym.
    nString(:,:) = 0

    ! The empty string is totally symmetric.
    nString(0,1) = 1

    do iOrb=1,SGS%nLev

      ! Contributions in which orbital iOrb is unoccupied.
      nStringNew(:,:) = nString(:,:)

      ! Contributions in which orbital iOrb is occupied.
      do nOcc=0,min(nElec-1,iOrb-1)
        do iSym=1,SGS%nSym

          if (nString(nOcc,iSym) == 0) cycle

          newSym = Mul(iSym,SGS%ISm(iOrb))

          nStringNew(nOcc+1,newSym) = nStringNew(nOcc+1,newSym)+nString(nOcc,iSym)

        end do
      end do

      nString(:,:) = nStringNew(:,:)

    end do

    nStringSym(:) = nString(nElec,:)

  end subroutine Count_Strings_By_Symmetry

  subroutine GenerateStringSet(nElec,targetSym,nStrings,Strings)

    integer(kind=iwp), intent(in) :: nElec, targetSym, nStrings
    integer(kind=iwp), intent(out) :: Strings(max(1,nElec),nStrings)
    integer(kind=iwp) :: iString, nOrb
    integer(kind=iwp), allocatable :: String(:)

    nOrb = SGS%nLev

    Strings(:,:) = 0
    iString = 0

    ! The empty string has totally symmetric spatial symmetry.
    if (nElec == 0) then

      if (targetSym == 1) then
        if (nStrings /= 1) error stop 'GenerateStringSet: invalid empty-string count'
      else
        if (nStrings /= 0) error stop 'GenerateStringSet: invalid empty-string symmetry'
      end if

      return

    end if

    if ((nElec < 0) .or. (nElec > nOrb)) error stop 'GenerateStringSet: invalid electron count'

    call mma_allocate(String,nElec,Label='String')
    String(:) = 0

    ! Generate combinations in the same colexicographic order
    ! used by LUCIA.
    call GenerateLevel(nElec,nOrb,nElec,targetSym,nStrings,String,Strings,iString)

    if (iString /= nStrings) error stop 'GenerateStringSet: incorrect number of strings'

    call mma_deallocate(String)

  end subroutine GenerateStringSet

  recursive subroutine GenerateLevel(nChoose,maxOrb,nElec,targetSym,nStrings,String,Strings,iString)

    integer(kind=iwp), intent(in) :: nChoose, maxOrb, nElec, targetSym, nStrings
    integer(kind=iwp), intent(inout) :: String(nElec), iString
    integer(kind=iwp), intent(out) :: Strings(nElec,nStrings)
    integer(kind=iwp) :: i, iOrb, iSym

    if (nChoose == 0) then

      iSym = 1

      do i=1,nElec
        iSym = Mul(iSym,SGS%ISm(String(i)))
      end do

      if (iSym == targetSym) then

        iString = iString+1

        if (iString > nStrings) error stop 'GenerateLevel: too many strings'

        Strings(:,iString) = String(:)

      end if

      return

    end if

    ! Generate strings in colexicographic order. The highest
    ! occupied orbital is the outermost ordering criterion.
    do iOrb=nChoose,maxOrb

      String(nChoose) = iOrb

      call GenerateLevel(nChoose-1,iOrb-1,nElec,targetSym,nStrings,String,Strings,iString)

    end do

  end subroutine GenerateLevel

end subroutine Mk_SDREO_SGUGA

pure function SOC_Sym(ISm,nSOC,SOCOcc) result(iSym)

  integer(kind=iwp) :: iSym
  integer(kind=iwp), intent(in) :: ISm(:), nSOC, SOCOcc(:)
  integer(kind=iwp) :: i

  iSym = 1
  do i=1,nSOC
    iSym = Mul(iSym,ISm(SOCOcc(i)))
  end do

end function SOC_Sym

subroutine Count_OpenShell_OCPs(ISm,nLev,nOpen,nSym,nOpenOCP)

  integer(kind=iwp), intent(in) :: nLev, ISm(nLev), nOpen, nSym
  integer(kind=iwp), intent(out) :: nOpenOCP(nSym)

  nOpenOCP(:) = 0

  if (nOpen == 0) then
    nOpenOCP(1) = 1
    return
  end if

  call recurse(1,1,1)

  if (sum(nOpenOCP) /= binomial(nOpen,nLev)) then
    write(u6,*) 'Count_OpenShell_OCPs failed'
    write(u6,*) 'NOPEN = ',nOpen
    write(u6,*) 'SUM(NOPENOCP) = ',sum(nOpenOCP)
    write(u6,*) 'EXPECTED      = ',binomial(nOpen,nLev)
    call Abend()
  end if

  if (any(nOpenOCP < 0)) then
    write(u6,*) 'Count_OpenShell_OCPs failed'
    write(u6,*) 'Negative count encountered'
    call Abend()
  end if

  contains

  recursive subroutine recurse(iPicked,iStart,iSymProd)

    integer(kind=iwp), intent(in) :: iPicked, iStart, iSymProd
    integer(kind=iwp) :: i

    if (iPicked > nOpen) then
      nOpenOCP(iSymProd) = nOpenOCP(iSymProd)+1
      return
    end if

    do i=iStart,nLev-(nOpen-iPicked)

      call recurse(iPicked+1,i+1,Mul(iSymProd,ISm(i)))

    end do

  end subroutine recurse

end subroutine Count_OpenShell_OCPs

subroutine sg_csfdet(nopen,ndet,detspin,ncsf,twos,cdc)

  integer(kind=iwp), intent(in) :: nopen, ndet, detspin(nopen,ndet), ncsf, twos(0:nopen,ncsf)
  real(kind=wp), intent(out) :: cdc(ndet,ncsf)
  integer(kind=iwp) :: i, icsf, idet
  real(kind=wp) :: coef, m(max(1,nopen)), norm, s, sign
  logical(kind=iwp) :: up

# ifdef _DEBUGPRINT_
  write(u6,*)
  write(u6,*) '========================================'
  write(u6,*) ' SG_CSFDET'
  write(u6,*) '========================================'
  write(u6,*) ' NOPEN, nDet, nCSF = ',nopen,ndet,ncsf
  write(u6,*)
# endif

  do idet=1,ndet
    call det_mchain(nopen,detspin(:,idet),m)

#   ifdef _DEBUGPRINT_
    write(u6,*)
    write(u6,*) '----------------------------------------'
    write(u6,*) ' Determinant ',idet
    write(u6,*) '----------------------------------------'
    write(u6,'(A,100I3)') ' DETSPIN = ',(detspin(i,idet),i=1,nopen)
    write(u6,'(A,100F8.3)') ' MCHAIN  = ',(m(i),i=1,nopen)
#   endif

    do icsf=1,ncsf

#     ifdef _DEBUGPRINT_
      write(u6,*)
      write(u6,*) ' CSF = ',icsf
      write(u6,'(A,100I3)') ' TWOS = ',(twos(i,icsf),i=0,nopen)
      write(u6,'(A)',advance='no')
      write(u6,*) ' SCHAIN:'
      do i=1,nopen
        write(u6,'(I4,F10.4)') i,Half*real(twos(i,icsf),wp)
      end do
#     endif

      coef = One
      sign = One

      do i=1,nopen
        s = Half*real(twos(i,icsf),wp)
        ! walk step:
        ! twos(i)=twos(i-1)+1  => up
        ! twos(i)=twos(i-1)-1  => down

        up = (twos(i,icsf) > twos(i-1,icsf))
        if (up) then
          if (detspin(i,idet) == 1) then
            coef = coef*(s+m(i))/(Two*s)
          else
            coef = coef*(s-m(i))/(Two*s)
          end if

        else

          if (detspin(i,idet) == 1) then
            coef = coef*(s-m(i)+One)/(Two*s+Two)
            sign = -sign
          else
            coef = coef*(s+m(i)+One)/(Two*s+Two)
          end if

        end if

#       ifdef _DEBUGPRINT_
        write(u6,*)
        write(u6,*) ' Step i = ',i
        write(u6,*) ' twos(i-1) = ',twos(i-1,icsf)
        write(u6,*) ' twos(i)   = ',twos(i,icsf)
        write(u6,*) ' S = ',s
        write(u6,*) ' M = ',m(i)

        if (up) then
          write(u6,*) ' walk step = UP'
        else
          write(u6,*) ' walk step = DOWN'
        end if

        if (detspin(i,idet) == 1) then
          write(u6,*) ' determinant spin = ALPHA'
        else
          write(u6,*) ' determinant spin = BETA'
        end if
#       endif

      end do

#     ifdef _DEBUGPRINT_
      write(u6,*)
      write(u6,*) ' FINAL PRODUCT = ',coef
      write(u6,*) ' FINAL SIGN    = ',sign
#     endif

      if (coef < Zero) then
        cdc(idet,icsf) = Zero
      else
        cdc(idet,icsf) = sign*sqrt(coef)
      end if

#     ifdef _DEBUGPRINT_
      write(u6,*) ' CDC(',idet,',',icsf,') = ',cdc(idet,icsf)
#     endif

    end do
  end do

# ifdef _DEBUGPRINT_
  call RecPrt('Final CDC matrix',' ',cdc,ndet,ncsf)
# endif

  do icsf=1,ncsf
    norm = Zero

    do idet=1,ndet
      norm = norm+cdc(idet,icsf)**2
    end do

    if (abs(One-Norm) > 1.0e-12_wp) then
      write(u6,*)
      write(u6,*) ' CSF ',icsf,' norm = ',norm
      call Abend()
    end if

  end do

  contains
  subroutine det_mchain(nopen,det,m)

    integer(kind=iwp), intent(in) :: nopen, det(max(1,nopen))
    real(kind=wp), intent(out) :: m(max(1,nopen))
    integer(kind=iwp) :: i

    m(1) = real(det(1),wp)-Half

    do i=2,nopen
      m(i) = m(i-1)+real(det(i),wp)-Half
    end do

  end subroutine det_mchain

end subroutine sg_csfdet

#ifdef _TEST_CSFDET_
subroutine test_sg_csfdet()

  integer(kind=iwp), parameter :: maxopen = 8
  integer(kind=iwp) :: ms2, mult, ncsf, ndet, nopen
# ifdef _DEBUGPRINT_
  integer(kind=iwp) :: i, icsf, idet
  character :: str(Maxopen), walk(Maxopen)
# endif
  integer(kind=iwp), allocatable :: detspin(:,:), twos(:,:)
  real(kind=wp), allocatable :: cdc(:,:)

# ifdef _DEBUGPRINT_

  write(u6,*)
  write(u6,*) '===================================='
  write(u6,*) ' TEST SG_CSFDET'
  write(u6,*) '===================================='
  write(u6,*)
# endif

  do nopen=1,maxopen

#   ifdef _DEBUGPRINT_
    write(u6,*)
    write(u6,*) '========================================='
    write(u6,*) 'NOPEN = ',nopen
    write(u6,*) '========================================='
#   endif

    do mult=mod(nopen,2)+1,nopen+1,2

      ms2 = mult-1

#     ifdef _DEBUGPRINT_
      write(u6,*)
      write(u6,*) 'MULT = ',mult
      write(u6,*) 'MS2  = ',ms2
#     endif

      call generate_detspin(nopen,ms2,detspin,ndet)
#     ifdef _DEBUGPRINT_
      write(u6,*)
      write(u6,*) 'Determinant strings'
      do idet=1,ndet
        do i=1,nopen
          if (detspin(i,idet) == 1) then
            str(i) = 'a'
          else
            str(i) = 'b'
          end if
        end do
        write(u6,'(I4,2X,100A1)') idet,(str(i),i=1,nopen)
      end do
#     endif

      call generate_twos(nopen,mult,twos,ncsf)
#     ifdef _DEBUGPRINT_
      write(u6,*)
      write(u6,*) 'CSF walks'
      do icsf=1,ncsf
        do i=1,nopen
          if (twos(i,icsf) > twos(i-1,icsf)) then
            walk(i) = 'u'
          else
            walk(i) = 'd'
          end if
        end do
        write(u6,'(I4,2X,100A1)') icsf,(walk(i),i=1,nopen)
      end do
#     endif

#     ifdef _TEST_CODE_
      if (ms2 == mult-1) call check_twos(nopen,ndet,detspin,ncsf,twos)
#     endif

      call mma_allocate(cdc,nDet,nCSF,Label='cdc')
      call sg_csfdet(nopen,ndet,detspin,ncsf,twos,cdc)

      call mma_deallocate(detspin)
      call mma_deallocate(twos)
      call mma_deallocate(cdc)

    end do

  end do

end subroutine test_sg_csfdet
#endif

subroutine generate_detspin(nopen,ms2,detspin,ndet)

  integer(kind=iwp), intent(in) :: nopen, ms2
  integer(kind=iwp), allocatable, intent(out) :: detspin(:,:)
  integer(kind=iwp), intent(out) :: ndet
  integer(kind=iwp) :: i, ibit, idet, mx

  ! Count determinants

  ndet = 0
  mx = 2**nopen

  do ibit=0,mx-1

    if (2*popcnt(ibit)-nopen == ms2) ndet = ndet+1

  end do

  call mma_allocate(detspin,[1,max(1,nopen)],[1,ndet],Label='detspin')

  ! Build determinant list

  idet = 0

  do ibit=0,mx-1

    if (2*popcnt(ibit)-nopen /= ms2) cycle

    idet = idet+1

    do i=1,nopen
      detspin(i,idet) = ibits(ibit,i-1,1)
    end do

  end do

end subroutine generate_detspin

subroutine generate_twos(nopen,mult,twos,ncsf)

  integer(kind=iwp), intent(in) :: nopen, mult
  integer(kind=iwp), allocatable, intent(out) :: twos(:,:)
  integer(kind=iwp), intent(out) :: ncsf
  integer(kind=iwp) :: i, ibit, icsf, ms2l, mx
  logical(kind=iwp) :: upper

  ! Count walks

  ncsf = 0
  mx = 2**nopen

  do ibit=0,mx-1
    ms2l = 0
    upper = .true.
    do i=1,nopen
      if (ibits(ibit,nopen-i,1) == 1) then
        ms2l = ms2l+1
      else
        ms2l = ms2l-1
      end if

      if (ms2l < 0) then
        upper = .false.
        exit
      end if
    end do

    if (.not. upper) cycle
    if (ms2l /= mult-1) cycle
    ncsf = ncsf+1

  end do

  call mma_allocate(twos,[0,nopen],[1,ncsf],Label='twos')

  ! Build walks

  icsf = 0
  do ibit=0,mx-1

    ms2l = 0
    upper = .true.
    do i=1,nopen
      if (ibits(ibit,i-1,1) == 1) then
        ms2l = ms2l+1
      else
        ms2l = ms2l-1
      end if

      if (ms2l < 0) then
        upper = .false.
        exit
      end if
    end do

    if (.not. upper) cycle
    if (ms2l /= mult-1) cycle

    icsf = icsf+1
    twos(0,icsf) = 0
    ms2l = 0

    do i=1,nopen
      if (ibits(ibit,i-1,1) == 1) then
        ms2l = ms2l+1
      else
        ms2l = ms2l-1
      end if

      twos(i,icsf) = ms2l
    end do
  end do

end subroutine generate_twos

#ifdef _TEST_CODE_
subroutine check_twos(nopen,ndet,detspin,ncsf,twos)

  integer(kind=iwp), intent(in) :: nopen, ndet, detspin(nopen,ndet), ncsf, twos(0:nopen,ncsf)
  integer(kind=iwp) :: i, idet, iup, ms2l, step
  logical(kind=iwp) :: upper

  iup = 0

  do idet=1,ndet

    upper = .true.
    ms2l = 0

    do i=1,nopen

      if (detspin(i,idet) == 1) then
        ms2l = ms2l+1
      else
        ms2l = ms2l-1
      end if

      if (ms2l < 0) then
        upper = .false.
        exit
      end if

    end do

    if (.not. upper) cycle

    iup = iup+1

    if (iup > ncsf) then
      write(u6,*) 'CHECK_TWOS FAILED'
      write(u6,*) 'Too many upper determinants'
      write(u6,*) 'IUP  = ',iup
      write(u6,*) 'NCSF = ',ncsf
      call Abend()
    end if

    do i=1,nopen

      step = twos(i,iup)-twos(i-1,iup)

      if (detspin(i,idet) == 1) then

        if (step /= 1) then
          write(u6,*) 'CHECK_TWOS FAILED'
          write(u6,*) 'IDET = ',idet
          write(u6,*) 'IUP  = ',iup
          write(u6,*) 'POSITION = ',i
          call Abend()
        end if

      else

        if (step /= -1) then
          write(u6,*) 'CHECK_TWOS FAILED'
          write(u6,*) 'IDET = ',idet
          write(u6,*) 'IUP  = ',iup
          write(u6,*) 'POSITION = ',i
          call Abend()
        end if

      end if

    end do

  end do

  if (iup /= ncsf) then
    write(u6,*) 'CHECK_TWOS FAILED'
    write(u6,*) 'Number of upper determinants /= number of CSFs'
    write(u6,*) 'IUP  = ',iup
    write(u6,*) 'NCSF = ',ncsf
    call Abend()
  end if

end subroutine check_twos
#endif

#ifdef _GOSPER_
!Todo: implement in generate_detspin and generate_twos
subroutine next_combination(x)
  integer(kind=iwp), intent(inout) :: x
  integer(kind=iwp) :: c, r

  c = iand(x,-x)
  r = x+c
  x = ior(r,ishft(ieor(r,x)/c,-2))

end subroutine next_combination
integer(kind=iwp) :: x, m, n

m = 5
n = 3

x = 2**n-1

do while (x < 2**m)

  write(u6,'(I4,2X,B5.5)') x,x

  call next_combination(x)

end do
#endif

!***********************************************************************
! Generate the next orbital occupation configuration in Lucia order.
!
! Occupations are represented by the occupied orbital index of each
! electron:
!
!    OC = (1,1,2,2,3)
!
! corresponds to
!
!    DOC = (1,2)
!    SOC = (3)
!
! The occupation list is stored in nondecreasing order and no orbital
! may occur more than twice. With INI=1 the first configuration is
! generated. With INI=0 the next configuration in lexical Lucia order
! is generated.
!
! Input:
!    nElec  - number of electrons
!    nLev   - number of active orbitals
!    Ini    - 1: initialize, 0: increment
!
! Output:
!    OC     - orbital occupation configuration
!    NoNew  - 0: new configuration generated
!             1: no further configuration exists
!
!***********************************************************************
subroutine Nxt_OC(OC,nElec,nLev,Ini,NoNew)

  integer(kind=iwp), intent(in) :: nElec, nLev, Ini
  integer(kind=iwp), intent(inout) :: OC(nElec)
  integer(kind=iwp), intent(out) :: NoNew
  integer(kind=iwp) :: I, IAdd, IEL, Increase, JOrb, nDouble

  if (Ini == 1) then
    if (nElec <= 2*nLev) then
      NoNew = 0
      nDouble = nElec/2
      do I=1,nDouble
        OC(2*I-1) = I
        OC(2*I) = I
      end do
      if (2*nDouble /= nElec) OC(2*nDouble+1) = nDouble+1
    else
      NoNew = 1
    end if
  else
    IAdd = 1
    IEL = 0
    do while (IAdd == 1)
      IEL = IEL+1
      Increase = 0
      if (IEL < nElec) then
        if (OC(IEL) < OC(IEL+1)-1) then
          Increase = 1
        else if (OC(IEL) == OC(IEL+1)-1) then
          if (IEL == nElec-1) then
            Increase = 1
          else if (OC(IEL+1) /= OC(IEL+2)) then
            Increase = 1
          end if
        end if
      else if (IEL == nElec) then
        if (OC(IEL) < nLev) then
          Increase = 1
        else
          NoNew = 1
          exit
        end if
      else
        NoNew = 1
        exit
      end if

      if (Increase == 1) then
        NoNew = 0
        OC(IEL) = OC(IEL)+1
        nDouble = (IEL-1)/2
        do JOrb=1,nDouble
          OC(2*JOrb-1) = JOrb
          OC(2*JOrb) = JOrb
        end do
        if (2*nDouble < IEL-1) OC(IEL-1) = nDouble+1
        IAdd = 0
      end if
    end do
  end if

end subroutine Nxt_OC

subroutine Decode_OC(OC,nElec,nDOC,DOCOcc,nSOC,SOCOcc)

  integer(kind=iwp), intent(in) :: nElec, OC(nElec)
  integer(kind=iwp), intent(out) :: nDOC, DOCOcc(:), nSOC, SOCOcc(:)
  integer(kind=iwp) :: i

  nDOC = 0
  nSOC = 0
  i = 1

  do while (i <= nElec)

    if (i < nElec) then
      if (OC(i) == OC(i+1)) then
        nDOC = nDOC+1
        DOCOcc(nDOC) = OC(i)
        i = i+2
      else
        nSOC = nSOC+1
        SOCOcc(nSOC) = OC(i)
        i = i+1
      end if
    else
      nSOC = nSOC+1
      SOCOcc(nSOC) = OC(i)
      i = i+1
    end if

  end do

end subroutine Decode_OC

end module SGUGA_Dets
