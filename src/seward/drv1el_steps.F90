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
! Copyright (C) 1991,2026, Roland Lindh                                *
!***********************************************************************

module Drv1El_Steps
! The steps of Drv1El that are not one-electron operators: they
! assemble or export integrals already on ONEINT, or call other
! drivers. The operators themselves are in OneEl_Operators.

use Definitions, only: wp, iwp

implicit none
private

public :: Make_AMFI, Make_FckInt, Make_NEMO, Make_OneHam

contains

!***********************************************************************
!                                                                      *
! One-electron Hamiltonian (labels 'OneHam' and 'OneHam 0'): the sum   *
! of the kinetic energy, the nuclear attraction and, if present, the   *
! embedding potential, the ECP and PP terms, the external field and    *
! the spherical wells, read from ONEINT.                               *
!                                                                      *
!***********************************************************************
subroutine Make_OneHam(lECPnp,lPP)

  use External_Centers, only: nWel, Wel_Info, XF
# ifdef _FDE_
  use Embedding_Global, only: embPot, embPotInBasis, embPotPath
# endif
  use stdalloc, only: mma_allocate, mma_deallocate

  logical(kind=iwp), intent(in) :: lECPnp, lPP
  integer(kind=iwp) :: iCmp, iOpt, iRC, iWel, lOper
  real(kind=wp) :: Fact
  character(len=8) :: Label
  real(kind=wp), allocatable :: KnE_Int(:), NA_Int(:)
  integer(kind=iwp), external :: n2Tri
# ifdef _FDE_
  integer(kind=iwp) :: iEmb, iunit
  real(kind=wp), allocatable :: Emb_Int(:)
  integer(kind=iwp), external :: isFreeUnit
# endif

# include "warnings.h"

  call mma_allocate(KnE_Int,n2Tri(1)+4,label='KnE_Int')
  call mma_allocate(NA_Int,n2Tri(1)+4,label='NA_Int')
# ifdef _FDE_
  ! Embedding
  if (embpot) call mma_allocate(Emb_Int,n2Tri(1)+4,label='Emb_Int')
# endif
  iOpt = 0
  lOper = 0
  iRC = -1
  iCmp = 1
  Label = 'Kinetic'
  call RdOne(iRC,iOpt,Label,iCmp,KnE_Int,lOper)
  if (iRC /= 0) then
    call WarningMessage(2,'Drv1El: Error reading ONEINT;Label='//Label)
    call Quit(_RC_IO_ERROR_READ_)
  end if
  Label = 'Attract'
  lOper = 0
  iRC = -1
  call RdOne(iRC,iOpt,Label,iCmp,NA_Int,lOper)
  if (iRC /= 0) then
    call WarningMessage(2,'Drv1El: Error reading ONEINT;Label='//Label)
    call Quit(_RC_IO_ERROR_READ_)
  end if
  NA_Int(:) = NA_Int(:)+KnE_Int(:)
# ifdef _FDE_
  ! Embedding
  if (embpot) then
    if (embPotInBasis) then
      !write(u6,*) 'ENTER'
      ! If the potential is given in basis set representation it
      ! has not been calculated with a OneEl call and is just read
      ! from file here.
      iunit = isFreeUnit(1)
      call molcas_open(iunit,embPotPath)
      do iEmb=1,n2Tri(1)
        read(iunit,*) Emb_Int(iEmb)
        !write(u6,*) iEmb-1,': ',Emb_Int(iEmb)
      end do
      close(iunit)
    else
      Label = 'embpot'
      lOper = 0
      iRC = -1
      call RdOne(iRC,iOpt,Label,iCmp,Emb_Int,lOper)
      if (iRC /= 0) then
        call WarningMessage(2,'Drv1El: Error reading ONEINT;Label='//Label)
        call Quit(_RC_IO_ERROR_READ_)
      end if
    end if
    NA_Int(:) = NA_Int(:)+Emb_Int(:)
  end if
# endif

  !--------Add contribution from ECP

  if (lECPnp) then
    Label = 'PrjInt'
    lOper = 0
    iRC = -1
    call RdOne(iRC,iOpt,Label,iCmp,KnE_Int,lOper)
    if (iRC /= 0) then
      call WarningMessage(2,'Drv1El: Error reading ONEINT;Label='//Label)
      call Quit(_RC_IO_ERROR_READ_)
    end if
    NA_Int(:) = NA_Int(:)+KnE_Int(:)
    Label = 'M1Int'
    lOper = 0
    iRC = -1
    call RdOne(iRC,iOpt,Label,iCmp,KnE_Int,lOper)
    if (iRC /= 0) then
      call WarningMessage(2,'Drv1El: Error reading ONEINT;Label='//Label)
      call Quit(_RC_IO_ERROR_READ_)
    end if
    NA_Int(:) = NA_Int(:)+KnE_Int(:)
    Label = 'M2Int'
    lOper = 0
    iRC = -1
    call RdOne(iRC,iOpt,Label,iCmp,KnE_Int,lOper)
    if (iRC /= 0) then
      call WarningMessage(2,'Drv1El: Error reading ONEINT;Label='//Label)
      call Quit(_RC_IO_ERROR_READ_)
    end if
    NA_Int(:) = NA_Int(:)+KnE_Int(:)
    Label = 'SROInt'
    lOper = 0
    iRC = -1
    call RdOne(iRC,iOpt,Label,iCmp,KnE_Int,lOper)
    if (iRC /= 0) then
      call WarningMessage(2,'Drv1El: Error reading ONEINT;Label='//Label)
      call Quit(_RC_IO_ERROR_READ_)
    end if
    NA_Int(:) = NA_Int(:)+KnE_Int(:)
  end if   ! lECPnp

  !--------Add contributions from the Pseudo Potential

  if (lPP) then
    Label = 'PPInt'
    lOper = 0
    iRC = -1
    call RdOne(iRC,iOpt,Label,iCmp,KnE_Int,lOper)
    if (iRC /= 0) then
      call WarningMessage(2,'Drv1El: Error reading ONEINT;Label='//Label)
      call Quit(_RC_IO_ERROR_READ_)
    end if
    NA_Int(:) = NA_Int(:)+KnE_Int(:)
  end if

  !--------Add contributions from the external field

  if (allocated(XF)) then
    Label = 'XFdInt'
    lOper = 0
    iRC = -1
    call RdOne(iRC,iOpt,Label,iCmp,KnE_Int,lOper)
    if (iRC /= 0) then
      call WarningMessage(2,'Drv1El: Error reading ONEINT;Label='//Label)
      call Quit(_RC_IO_ERROR_READ_)
    end if
    NA_Int(:) = NA_Int(:)+KnE_Int(:)
  end if ! XF

  !--------Add contributions from Spherical wells

  if (nWel /= 0) then
    do iWel=1,nWel
      Fact = Wel_Info(3,iWel)
      write(Label,'(A,I4)') 'Well',iWel
      lOper = 0
      iRC = -1
      call RdOne(iRC,iOpt,Label,iCmp,KnE_Int,lOper)
      if (iRC /= 0) then
        call WarningMessage(2,'Drv1El: Error reading ONEINT;Label='//Label)
        call Quit(_RC_IO_ERROR_READ_)
      end if
      NA_Int(:) = NA_Int(:)+Fact*KnE_Int(:)
    end do
  end if  ! nWel /= 0

  Label = 'OneHam'
# ifdef _DEBUGPRINT_
  call PrMtrx(Label,[lOper],1,[1],NA_Int)
# endif
  iRC = -1
  call WrOne(iRC,iOpt,Label,1,NA_Int,lOper)
  if (iRC /= 0) then
    call WarningMessage(2,'Drv1El: Error writing ONEINT;Label='//Label)
    call Quit(_RC_IO_ERROR_WRITE_)
  end if

# ifdef _FDE_
  ! Embedding
  if (embpot) then
    Label = 'embpot'
    iRC = -1
    call WrOne(iRC,iOpt,Label,1,Emb_Int,lOper)
    if (iRC /= 0) then
      call WarningMessage(2,'Drv1El: Error writing ONEINT;Label='//Label)
      call Quit(_RC_IO_ERROR_WRITE_)
    end if
  end if
# endif

  Label = 'OneHam 0'
  iRC = -1
  call WrOne(iRC,iOpt,Label,1,NA_Int,lOper)
  if (iRC /= 0) then
    call WarningMessage(2,'Drv1El: Error writing ONEINT;Label='//Label)
    call Quit(_RC_IO_ERROR_WRITE_)
  end if
  call mma_deallocate(NA_Int)
  call mma_deallocate(KnE_Int)

# ifdef _FDE_
  ! Embedding
  if (embPot) call mma_deallocate(Emb_Int)
# endif

end subroutine Make_OneHam

!***********************************************************************
!                                                                      *
! Atomic mean field integrals for spin-orbit calculations (label       *
! 'AMFI'). The spin-orbit operator transforms as the rotations R_k,    *
! i.e. as the angular momentum about the nuclei; Drv_AMFI takes no     *
! characters. Atom types listed with the PAMF keyword are skipped.     *
!                                                                      *
!***********************************************************************
subroutine Make_AMFI()

  use AMFI_Info, only: No_AMFI
  use Basis_Info, only: dbsc, nCnttp
  use Oper_Symmetry, only: iSymAng
  use Property_Label, only: PLabel
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: Zero
  use Definitions, only: u6

  integer(kind=iwp) :: i, iAtom_Number, k, nComp, OperI(3)
  character(len=8) :: Label
  integer(kind=iwp), allocatable :: iAtmNr2(:)
  real(kind=wp), allocatable :: Charge2(:)

  nComp = 3
  PLabel = ''
  Label = 'AMFI'
  ! The spin-orbit operator transforms as the rotations R_k, i.e. as
  ! the angular momentum about the nuclei. Drv_AMFI takes no
  ! characters.
  do k=1,3
    OperI(k) = iSymAng(k,[Zero,Zero,Zero])
  end do

  ! BP - Turn off AMFI integrals for certain atom types
  !      as requested by the PAMF keyword
  !
  !      Note that Drv_AMFI will only process dbsc of valence type.
  !      Hence the restriction on the loop.

  call mma_allocate(iAtmNr2,nCnttp,Label='iAtmNr2')
  call mma_allocate(Charge2,nCnttp,Label='Charge2')
  do i=1,nCnttp
    iAtmNr2(i) = dbsc(i)%AtmNr
    Charge2(i) = dbsc(i)%Charge

    iAtom_Number = dbsc(i)%AtmNr
    if ((iAtom_Number < 0) .or. (iAtom_Number > size(No_AMFI))) then
      write(u6,*) 'Illegal atom number.'
      write(u6,*) 'Atom number=',iAtom_Number
      call Abend()
    end if
    if (No_AMFI(iAtom_Number)) then
      write(u6,*) 'Disabling AMFI for atom type ',dbsc(i)%AtmNr
      iAtmNr2(i) = 0
      Charge2(i) = Zero
    end if
  end do

  call Drv_AMFI(Label,OperI,nComp,iAtmNr2,Charge2)

  call mma_deallocate(iAtmNr2)
  call mma_deallocate(Charge2)

end subroutine Make_AMFI

!***********************************************************************
!                                                                      *
! Atomic Fock matrix (label 'FckInt').                                 *
!                                                                      *
!***********************************************************************
subroutine Make_FckInt()

  use Property_Label, only: PLabel
  use Constants, only: Zero, One

  integer(kind=iwp) :: idum(1), ipList(1)
  real(kind=wp) :: CoorO(3), dum(1)
  character(len=8) :: Label
  integer(kind=iwp), parameter :: OperC(1) = [0], & ! scalar: even in x, y and z
                                  OperI(1) = [1]    ! totally symmetric

  PLabel = ''
  CoorO(:) = Zero
  Label = 'FckInt'
  call Drv_Fck(Label,ipList,OperI,1,CoorO,0,[Zero],One,OperC,dum,1,dum,idum,0,0,dum,1,0)

end subroutine Make_FckInt

!***********************************************************************
!                                                                      *
! Information for the NEMO interface: the p-matrix in the primitive    *
! pass (stored temporarily on ONEREL), and the transformation between  *
! the contracted and the primitive basis in the contracted pass.       *
!                                                                      *
!***********************************************************************
subroutine Make_NEMO()

  use OneEl_Operators, only: OneEl_PMatrix
  use Gateway_global, only: Primitive_Pass
  use Property_Label, only: PLabel

  if (Primitive_Pass) then
    PLabel = ''
    call OneEl_PMatrix()
  else
    call NEMO_Opt1()
  end if

end subroutine Make_NEMO

end module Drv1El_Steps
