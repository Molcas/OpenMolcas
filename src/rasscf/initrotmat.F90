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
! Copyright (C) 2022, Jie J. Bao                                       *
!***********************************************************************
!*****************************************************************
! history:                                                       *
! Jie J. Bao, on Apr. 07, 2022, created this file.               *
!*****************************************************************

!> Starting rotation matrix of the CMS intermediate states.
!>
!> Read from the file CMSSFile (CMSStart), or from ROT_VEC (the XMS
!> intermediate states) if CMSSFile is 'XMS'. In a parallel run only
!> rank 0 reads, and its matrix is broadcast: the file need not exist in
!> the other processes' work directories, and all processes start from
!> the same rotation (ROT_VEC is written by each process).
!>
!> RotMat (out): lRoots x lRoots rotation matrix.
!> Trans (in): 'N' as stored, otherwise transposed (see ReadMat).
subroutine InitRotMat(RotMat,lRoots,CMSSFile,LenCMSS,Trans)

use Para_Info, only: King
use Rank0_Sync, only: Rank0_Bcast
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lRoots, LenCMSS
real(kind=wp), intent(out) :: RotMat(lRoots,lRoots)
character(len=LenCMSS), intent(in) :: CMSSFile
character, intent(in) :: Trans
character(len=16) :: ScrChar

if (King()) then
  if (CMSSFile == 'XMS') then
    call ReadMat('ROT_VEC',ScrChar,RotMat,lroots,lroots,7,16,Trans)
  else
    call ReadMat(CMSSFile,ScrChar,RotMat,lroots,lroots,LenCMSS,16,Trans)
  end if
end if
call Rank0_Bcast(RotMat)

end subroutine InitRotMat
