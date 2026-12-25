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
! Copyright (C) 1996, Anders Bernhardsson                              *
!               2002, Roland Lindh                                     *
!***********************************************************************

subroutine GrdTr_Alaska(GradIn,MxAto,GradOut,nGrad)
!***********************************************************************
!                                                                      *
!  The inverse of                                                      *
!  Transforms a symmetry adapted gradient to unsymmetric  form         *
!                                                                      *
!   Written by Anders Bernhardsson                                     *
!   960427                                                             *
!   Modified by Roland Lindh                                           *
!   020115                                                             *
!                                                                      *
!***********************************************************************

use Basis_Info, only: dbsc, nCnttp
use Center_Info, only: dc
use Symmetry_Info, only: nIrrep
use Disp, only: IndDsp
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: MxAto, nGrad
real(kind=wp), intent(in) :: GradIn(3,MxAto)
real(kind=wp), intent(out) :: GradOut(nGrad)
integer(kind=iwp) :: iCar, iCen, iCnt, iCnttp, iCo, iComp, iIrrep, mdc, nCo, nDispS
real(kind=wp), parameter :: tol = 1.0e-8_wp
integer(kind=iwp), external :: iPrmt, NrOpr
logical(kind=iwp), external :: TF

iIrrep = 0

mdc = 0
iCen = 1
do iCnttp=1,nCnttp
  if (dbsc(iCnttp)%Aux) return
  do iCnt=1,dbsc(iCnttp)%nCntr
    mdc = mdc+1
    nDispS = IndDsp(mdc,iIrrep)
    nCo = nIrrep/dc(mdc)%nStab

    ! The cavity is not exactly symmetric, so average over the symmetry-equivalent centers
    do iCar=0,2
      iComp = 2**iCar
      if (TF(mdc,iIrrep,iComp)) then
        nDispS = nDispS+1
        GradOut(nDispS) = Zero
        do iCo=0,nCo-1
          GradOut(nDispS) = GradOut(nDispS)+real(iPrmt(NrOpr(dc(mdc)%iCoSet(iCo,0)),iComp),kind=wp)*GradIn(iCar+1,iCen+iCo)
        end do
        GradOut(nDispS) = GradOut(nDispS)/real(nCo,kind=wp)
      end if
    end do
    iCen = iCen+nCo
  end do
end do

end subroutine GrdTr_Alaska
