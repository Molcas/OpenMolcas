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
! Copyright (C) 1996-2006, Thorstein Thorsteinsson                     *
!               1996-2006, David L. Cooper                             *
!***********************************************************************

!> The CSF vector vec (nCSF CSFs, symmetry isym_loc; in the order of the
!> files for In_File, else in the basis of the selected CI library, as
!> RASSCF keeps it during its iterations) and its expansion detvec in the
!> determinant format of CASVB (nDet determinants), through the CI
!> interface (CI_Lib_CSF_To_Dets, CI_Lib_Dets_To_CSF; any library):
!> iWay = 1 vec -> detvec, iWay = 2 detvec -> vec (the projection on the
!> CSFs, exact for a pure spin state).
subroutine csf2det_cvb(nCSF,vec,nDet,detvec,isym_loc,iWay,In_File)

use CI_Lib, only: CI_Lib_CSF_To_Dets, CI_Lib_Dets_To_CSF
use rasscf_global, only: NAC
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nCSF, nDet, isym_loc, iWay
real(kind=wp), intent(inout) :: vec(nCSF), detvec(nDet)
logical(kind=iwp), intent(in) :: In_File
integer(kind=iwp), parameter :: iState = 1

if (iWay == 1) then
  if (nac == 0) then
    detvec(1) = vec(1)
  else
    call CI_Lib_CSF_To_Dets(iState,isym_loc,In_File,nCSF,vec,nDet,detvec)
  end if
else if (iWay == 2) then
  if (nac == 0) then
    vec(1) = detvec(1)
  else
    call CI_Lib_Dets_To_CSF(iState,isym_loc,In_File,nDet,detvec,nCSF,vec)
  end if
end if

end subroutine csf2det_cvb
