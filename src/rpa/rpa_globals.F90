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

module RPA_globals

use Definitions, only: wp, iwp

implicit none
private

integer(kind=iwp), parameter :: mTitle = 10
integer(kind=iwp) :: iPrint, l_CMO, l_EMO, l_OccEn(2), l_VirEn(2), nBas(8), nDel(8,2), nFreeze(2), nFro(8,2), nOcc(8,2), nOrb(8), &
                     nSym, nTitle, nVir(8,2)
real(kind=wp) :: NuclearRepulsionEnergy(1)
logical(kind=iwp) :: doCD, doDF, dRPA, LumOrb, SOSEX
character(len=80) :: DFTFunctional, Title(mTitle)
character(len=8) :: RPAModel
character(len=3) :: Reference
real(kind=wp), allocatable :: CMO(:,:), EMO(:,:), OccEn(:,:), VirEn(:,:)

public :: CMO, DFTFunctional, doCD, doDF, dRPA, EMO, iPrint, l_CMO, l_EMO, l_OccEn, l_VirEn, LumOrb, mTitle, nBas, nDel, nFreeze, &
          nFro, nOcc, nORb, nSym, nTitle, NuclearRepulsionEnergy, nVir, OccEn, Reference, RPAModel, SOSEX, Title, VirEn

end module RPA_globals
