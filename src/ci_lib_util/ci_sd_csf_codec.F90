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
! Copyright (C) 2026, Roland Lindh                                     *
!***********************************************************************

module CI_SD_CSF_Codec

use sguga, only: SG_Mk_SDREO, SGS
use BLAS_wrappers, only: dgemm_
use CI_Verify_Options, only: CI_Verify
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
private

integer(kind=iwp), parameter :: CSF_TO_SD = 1, SD_TO_CSF = 2

public :: CSF_TO_SD, SD_CSF_Codec, SD_TO_CSF

contains

!> The CSFs of symmetry IRefSm of the CAS graph of state iState_In
!> (default 1), in the configuration order of the codec, and their
!> determinant expansion SD (Lucia's determinant order and phases, at the
!> M_S of the tables, see SG_Mk_SDREO): Direction CSF_TO_SD or SD_TO_CSF.
subroutine SD_CSF_Codec(SD,CSF,Direction,IRefSm,iState_In)
  real(kind=wp), intent(inout) :: SD(:), CSF(:)
  integer(kind=iwp), intent(in) :: Direction, IRefSm
  integer(kind=iwp), intent(in), optional :: iState_In
  integer(kind=iwp) :: i, iCSF, iOpen, iSD, iSD_REO, iState, MaxOpen, MinOpen, Mult, nCSF, nMap, nOC, nSD
  real(kind=wp) :: Phase
  real(kind=wp), pointer :: T(:,:)
  real(kind=wp), allocatable :: SD_Work(:)

  iState = 1
  if (present(iState_In)) iState = iState_In

  Mult = SGS(iState)%iSpin
  MinOpen = mult-1
  MaxOpen = min(SGS(iState)%nActEl,2*SGS(iState)%nLev-SGS(iState)%nActel)
  if (mod(MaxOpen-MinOpen,2) /= 0) MaxOpen = MaxOpen-1

  ! The CDC and SDREO tables are built on first use (not in SG_Init).
  call SG_Mk_SDREO(iState)

  if (CI_Verify('ANY')) then  ! sanity check, only when verifying CI developments
    if (.not. allocated(SGS(iState)%SDREO)) then
      write(u6,*) 'SD_CSF_Codec: SDREO not allocated'
      call Abend()
    end if
    if (.not. allocated(SGS(iState)%SDREO(IRefSm)%A)) then
      write(u6,*) 'SD_CSF_Codec: SDREO List not allocated for IRefSm=',IRefSm
      call Abend()
    end if
    ! SDREO covers the determinants with CSFs, for M_S = S all of them
    nMap = size(SGS(iState)%SDREO(IRefSm)%A,kind=iwp)
    if ((nMap > size(SD,kind=iwp)) .or. ((SGS(iState)%Det_MS2 == Mult-1) .and. (nMap /= size(SD,kind=iwp)))) then
      write(u6,*) 'SD_CSF_Codec: inconsistent SDREO/SD sizes',size(SGS(iState)%SDREO(IRefSm)%A,kind=iwp),size(SD,kind=iwp)
      call Abend()
    end if
    if (any(abs(SGS(iState)%SDREO(IRefSm)%A) < 1) .or. any(abs(SGS(iState)%SDREO(IRefSm)%A) > size(SD,kind=iwp))) then
      write(u6,*) 'SD_CSF_Codec: SDREO List contains an invalid address'
      call Abend()
    end if
  end if

  call mma_allocate(SD_Work,size(SGS(iState)%SDREO(IRefSm)%A,kind=iwp),Label='SD_Work')

  ! SDREO(iRefSm)%A maps a determinant in the CDC/LUCIA ordering used by
  ! the codec to its position in the externally stored, resorted SD vector:
  !
  !     SDREO(iRefSm)%A(iCDC) = iResorted
  !
  ! DGEMM therefore always operates on SD_Work in CDC/LUCIA order.  The
  ! permutation is applied after CSF_TO_SD and undone before SD_TO_CSF.

  select case (Direction)
    case (CSF_TO_SD)
      SD_Work(:) = Zero
    case (SD_TO_CSF)
      do i=1,size(SD_Work,kind=iwp)
        iSD_REO = abs(SGS(iState)%SDREO(IRefSm)%A(i))
        Phase = merge(One,-One,SGS(iState)%SDREO(IRefSm)%A(i) > 0)
        SD_Work(i) = Phase*SD(iSD_REO)
      end do
    case default
      write(u6,*) 'SD_CSF_Codec: invalid Direction=',Direction
      call Abend()
  end select

  ! For each sector of open-shells the data is stored as
  !
  ! CDC (nSD x nCSF)
  ! SD (nSD x nOC)
  ! CSF (nCSF x nOC)
  iCSF = 1
  iSD = 1
  do iOpen=MinOpen,MaxOpen,2
    if (CI_Verify('ANY')) then  ! sanity check, only when verifying CI developments
      if (.not. allocated(SGS(iState)%CDCInfo(iOpen,Mult)%CDC)) then
        write(u6,*) 'SD_CSF_Codec: CDC not allocated'
        call Abend()
      end if
      if ((.not. allocated(SGS(iState)%CDCInfo(iOpen,Mult)%DTOC)) .and. (Mult == 1)) then
        write(u6,*) 'SD_CSF_Codec: DTOC not allocated'
        call Abend()
      end if
    end if
    ! This code is only intended for conversion between the CASVB format and
    ! the format of FAROALD and SGUGA.
    !if (Mult == 1) then
    !  T => SGS(iState)%CDCInfo(iOpen,Mult)%DTOC
    !else
    T => SGS(iState)%CDCInfo(iOpen,Mult)%CDC
    !endif
    nSD = size(T,1,kind=iwp)
    nCSF = size(T,2,kind=iwp)
    nOC = SGS(iState)%CDCInfo(iOpen,Mult)%nOCSym(IRefSm)

    select case (Direction)
      case (CSF_TO_SD)
        call DGEMM_('N','N', &
                    nSD,nOC,nCSF, &
                    One,T,nSD, &
                    CSF(iCSF:iCSF+nCSF*nOC-1),nCSF, &
                    Zero,SD_Work(iSD:iSD+nSD*nOC-1),nSD)
      case (SD_TO_CSF)
        call DGEMM_('T','N', &
                    nCSF,nOC,nSD, &
                    One,T,nSD, &
                    SD_Work(iSD:iSD+nSD*nOC-1),nSD, &
                    Zero,CSF(iCSF:iCSF+nCSF*nOC-1),nCSF)
    end select

    iCSF = iCSF+nCSF*nOC
    iSD = iSD+nSD*nOC
  end do

  if (CI_Verify('ANY')) then  ! sanity check, only when verifying CI developments
    if (iSD-1 /= size(SD_Work,kind=iwp)) then
      write(u6,*) 'SD_CSF_Codec: codec SD size mismatch',iSD-1,size(SD_Work,kind=iwp)
      call Abend()
    end if
  end if

  if (Direction == CSF_TO_SD) then
    ! (determinants without CSFs, M_S < S, stay zero)
    SD(:) = Zero
    do i=1,size(SD_Work,kind=iwp)
      iSD_REO = abs(SGS(iState)%SDREO(IRefSm)%A(i))
      Phase = merge(One,-One,SGS(iState)%SDREO(IRefSm)%A(i) > 0)

      SD(iSD_REO) = Phase*SD_Work(i)
    end do
  end if

  call mma_deallocate(SD_Work)
end subroutine SD_CSF_Codec

end module CI_SD_CSF_Codec
