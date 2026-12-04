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

module F12_Hooks_Mod

use F12_Kernel_Data, only: iKernel, Kernel_None, Mem_Rys_F12
use Definitions, only: iwp, u6

implicit none
private

public :: F12_Hooks, F12_MemRys

contains

! Switch Seward's two-electron integral machinery (Eval_IJKL -> TwoEl ->
! DrvRys) between the standard Coulomb kernel (On = .false.) and the
! F12 kernel currently defined in F12_Kernel_Data (On = .true.), via the
! Rys_Hook and MemRys_Hook procedure pointers of Rys_interfaces.
!
! Set (On) by the F12 integral passes F12_Eval_All and Eval_DF after
! Setup_Ints and nullified (Off) at the end of every pass (F12_Int_Close), so
! the standard integral codes never see the F12 kernel.
!
! Note: Seward's integral screening (Schwarz bounds in k2 data, CutInt,
! ThrInt) is Coulomb based and is not a valid bound for the F12 kernels;
! callers must disable or replace it.
subroutine F12_Hooks(On)

  use Rys_interfaces, only: MemRys_Hook, rys_driver, Rys_Hook

  logical(kind=iwp), intent(in) :: On
  procedure(rys_driver) :: Rys_F12

  if (On) then
    if (iKernel == Kernel_None) then
      write(u6,*) 'F12_Hooks: no F12 kernel defined.'
      call Abend()
    end if
    Rys_Hook => Rys_F12
    MemRys_Hook => F12_MemRys
  else
    nullify(Rys_Hook)
    nullify(MemRys_Hook)
  end if

end subroutine F12_Hooks

! Memory per primitive quartet for Rys_F12 (MemRys replacement)
subroutine F12_MemRys(iAnga,MemPrm)

  integer(kind=iwp), intent(in) :: iAnga(4)
  integer(kind=iwp), intent(out) :: MemPrm

  MemPrm = Mem_Rys_F12(iAnga,1)

end subroutine F12_MemRys

end module F12_Hooks_Mod
