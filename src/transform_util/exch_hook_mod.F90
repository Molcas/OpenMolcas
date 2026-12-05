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
!
! Optional replacements of EXCH (exchange-type MO integral blocks
! (p i|q j)) and COUL (Coulomb-type blocks (p q|i j)), used e.g. to dress
! the CASPT2 right-hand sides with F12 coupling terms (CASPT2-F12). Null by
! default: EXCH and COUL are unchanged. CASPT2-F12 sets both
! (F12_Exch_Dress, F12_Coul_Dress) in CASPT2_F12_Dress_RHS only around its
! MKRHSA-H calls and nullifies them right after, before returning.

module Exch_Hook_Mod

use Definitions, only: wp, iwp

implicit none
private

! Signature of EXCH/COUL (transform_util). ERI and SCR stay assumed size
! because the hooks must match the existing routines: ERI(NORB(ISYP),NORB(ISYQ))
! receives (p i|q j) (EXCH) or (p q|i j) (COUL), SCR is scratch of the size
! the caller allocated for EXCH/COUL (the F12 replacements only touch SCR(1)).
abstract interface
  subroutine exch_driver(ISYP,ISYI,ISYQ,ISYJ,II,IJ,ERI,SCR)
    import :: wp, iwp
    integer(kind=iwp), intent(in) :: II, IJ, ISYI, ISYJ, ISYP, ISYQ
    real(kind=wp), intent(inout) :: ERI(*), SCR(*)
  end subroutine exch_driver
end interface

procedure(exch_driver), public, pointer :: Exch_Hook => null()
procedure(exch_driver), public, pointer :: Coul_Hook => null()

public :: exch_driver

end module Exch_Hook_Mod
