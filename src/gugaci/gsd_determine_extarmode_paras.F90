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
! Copyright (C) 2009, Bingbing Suo                                     *
!***********************************************************************

subroutine gsd_determine_extarmode_paras(ismnodes,ismnoded,logic_sd)

use gugaci_global, only: ibsm_ext, ivaluesta_g26, iweista_g25, iweista_g26, iweista_g28, iwt_orb_ext, iwt_sm_s_ext, logic_g25a, &
                         logic_g25b, logic_g26, logic_g28a, nint_g25, nint_g28, nlsm_ext, nwei_g25, nwei_g26, nwei_g28
use Symmetry_Info, only: Mul
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: ismnodes, ismnoded
logical(kind=iwp), intent(in) :: logic_sd
integer(kind=iwp) :: iorbid, iorbisd, ismnodesd, numsmd, numsmsd

ismnodesd = Mul(ismnodes,ismnoded)
numsmd = nlsm_ext(ismnoded)
numsmsd = nlsm_ext(ismnodesd)
iorbid = ibsm_ext(ismnoded)
iorbisd = ibsm_ext(ismnodesd)

logic_g25a = .false.
logic_g25b = .false.
logic_g28a = .false.
logic_g26 = .false.
if (ismnoded > ismnodesd) then
  logic_g28a = .true.
  iweista_g28 = iwt_orb_ext(iorbisd,iorbid)
  nwei_g28 = numsmd
  nint_g28 = numsmsd
else if (ismnoded == ismnodesd) then
  logic_g25b = .true.
  iweista_g25 = iwt_orb_ext(iorbisd,iorbisd+1)
  nwei_g25 = numsmd
  nint_g25 = numsmsd
  iweista_g28 = iwt_orb_ext(iorbisd,iorbisd+1)
  nwei_g28 = numsmd
  nint_g28 = numsmsd
else
  logic_g25a = .true.
  iweista_g25 = iwt_orb_ext(iorbid,iorbisd)
  nwei_g25 = numsmd
  nint_g25 = numsmsd
end if
if ((ismnodes == 1) .and. logic_sd) then
  logic_g26 = .true.
  iweista_g26 = iwt_sm_s_ext+iorbid
  nwei_g26 = numsmd
  ivaluesta_g26 = 0
end if

end subroutine gsd_determine_extarmode_paras
