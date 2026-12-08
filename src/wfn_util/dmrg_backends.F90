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
!
! Which external DMRG/SHCI back-ends were enabled when OpenMolcas was
! configured (cmake -DBLOCK=ON -DCHEMPS2=ON -DDMRG=ON -DDICE=ON).
! Any combination may be enabled at the same time. Code that needs a
! back-end tests the corresponding flag instead of using the
! preprocessor; a back-end that is not enabled is replaced by stub
! routines that stop with Backend_Not_Available.

module DMRG_Backends

use Definitions, only: iwp, u6

implicit none
private

#ifdef _ENABLE_BLOCK_DMRG_
logical(kind=iwp), parameter :: Block_Available = .true.
#else
logical(kind=iwp), parameter :: Block_Available = .false.
#endif
#ifdef _ENABLE_CHEMPS2_DMRG_
logical(kind=iwp), parameter :: CheMPS2_Available = .true.
#else
logical(kind=iwp), parameter :: CheMPS2_Available = .false.
#endif
#ifdef _ENABLE_DICE_SHCI_
logical(kind=iwp), parameter :: Dice_Available = .true.
#else
logical(kind=iwp), parameter :: Dice_Available = .false.
#endif
#ifdef _DMRG_
logical(kind=iwp), parameter :: QCMaquis_Available = .true.
#else
logical(kind=iwp), parameter :: QCMaquis_Available = .false.
#endif

public :: Backend_Not_Available, Block_Available, CheMPS2_Available, Dice_Available, Number_Of_DMRG_Backends, QCMaquis_Available

contains

!> Number of DMRG back-ends (QCMaquis, Block, CheMPS2) compiled in.
pure function Number_Of_DMRG_Backends() result(n)
  integer(kind=iwp) :: n
  n = count([QCMaquis_Available,Block_Available,CheMPS2_Available],kind=iwp)
end function Number_Of_DMRG_Backends

!> Stop with a clear message: a routine of a back-end that was not
!> enabled at configuration time has been called.
subroutine Backend_Not_Available(Backend,Routine)
  character(len=*), intent(in) :: Backend, Routine
  write(u6,'(/,1X,A)') repeat('*',72)
  write(u6,'(1X,A)') 'Routine '//Routine//' belongs to the '//Backend//' interface,'
  write(u6,'(1X,A)') 'which was not enabled when OpenMolcas was configured.'
  write(u6,'(1X,A)') 'Reconfigure OpenMolcas with the corresponding CMake option'
  write(u6,'(1X,A)') '(BLOCK, CHEMPS2, DMRG for QCMaquis, or DICE) set to ON.'
  write(u6,'(1X,A,/)') repeat('*',72)
  call Abend()
end subroutine Backend_Not_Available

end module DMRG_Backends
