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
! Copyright (C) 1990,1991,2026, Roland Lindh                           *
!***********************************************************************

#ifndef _IN_MODULE_
#error "This file must be compiled inside a module"
#endif

!#define _DEBUGPRINT_
subroutine OneEl_Put(Label,ip,lOper,nComp,CoorO,Array)
!***********************************************************************
!                                                                      *
! Object: process the integrals of all components of an operator, as   *
!         computed in one pass by OneEl_Integrals (Array, component    *
!         iComp at ip(iComp)), one component at a time: write them to  *
!         ONEINT or, in the property mode, compute the properties.     *
!                                                                      *
!***********************************************************************

use Basis_Info, only: nBas
use PrpPnt, only: nDen, nOcc, nVec, Occ, Vec
use Gateway_global, only: IfAllOrb, PrPrt, Short
use Sizes_of_Seward, only: S
use Gateway_Info, only: Thrs
use Symmetry_Info, only: nIrrep
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
character(len=8), intent(in) :: Label
integer(kind=iwp), intent(in) :: nComp, ip(nComp), lOper(nComp)
real(kind=wp), intent(in) :: CoorO(3,nComp)
real(kind=wp), intent(inout) :: Array(*)
integer(kind=iwp) :: iComp, iComp_, iDisk, iEF, iInd1, iInd2, iOpt, ipC2, ipEl, ipNuc, ipOut, iRC, iSmLbl, jComp, lPole, LuTmp, &
                     mDim, n_Int
character(len=8) :: L_Temp
character(len=4) :: LBL
real(kind=wp), allocatable :: El(:), Nuc(:), Out_(:)
integer(kind=iwp), external :: n2Tri

!                                                                      *
!***********************************************************************
!                                                                      *
!                    P O S T P R O C E S S I N G                       *
!                                                                      *
!***********************************************************************
!                                                                      *
#ifdef _DEBUGPRINT_
call PrMtrx(Label,lOper,nComp,ip,Array)
#endif
!                                                                      *
!***********************************************************************
!                                                                      *
! Make a square sum on all the integrals for verification
!call VrfMtrx(Label,lOper,nComp,ip,Array)
!                                                                      *
!***********************************************************************
!                                                                      *
! Compute properties or write integrals to disc.

do iComp=1,nComp
  iSmLbl = lOper(iComp)
  if (Prprt) then
    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! Compute properties directly from integrals

    ! Allocate some memory

    if (iComp == 1) then
      if (short) then
        mDim = 1
      else
        mDim = S%nDim
      end if
      call mma_allocate(Out_,mDim*nComp,label='Out_')
      Out_(:) = Zero
      ipOut = 1
      call mma_allocate(Nuc,nComp,label='Nuc')
      Nuc(:) = Zero
      ipNuc = 1
    end if
    n_Int = n2Tri(iSmLbl)
    if (n_Int /= 0) call CmpInt(Array(ip(iComp)),n_Int,nBas,nIrrep,iSmLbl)
    Nuc(ipNuc+(iComp-1)) = Array(ip(iComp)+n_Int+3)
    if (n_Int /= 0) call XProp(Short,ifallorb,nIrrep,nBas,nVec,Vec,nOcc,Occ,nDen,Array(ip(iComp)),Out_(ipOut+(iComp-1)*mDim))

    ! Once all components have been computed print them.

    if (iComp == nComp) then
      LBL = Label(1:4)
      call UpCase(LBL)
      lpole = 0
      if (LBL == 'MLTP') then
        read(Label,'(5X,I3)') lpole
      else if (LBL == 'L_MP') then
        read(Label,'(5X,I1)') lpole
      else if (LBL(1:2) == 'EF') then
        read(Label,'(2X,I1)') lpole
      else if (LBL == 'DMS') then
        lpole = 3
      else if (LBL == 'VELO') then
        lpole = 1
      end if
      if (nComp == 1) then
        ipC2 = 1 ! dummy
      else
        ipC2 = 2 ! Used only for diamagnetic shielding.
      end if
      call Prop(Short,Label,CoorO(1,1),CoorO(1,ipC2),nIrrep,nBas,mDim,Occ,Thrs,Out_,Nuc,nComp,lpole,ifallorb)

      ! For a properties calculation, save the values of EF or CNT operators,
      ! they will be used to write the sum through Add_Info in Drv1El

      if (PrPrt .and. ((LBL(1:2) == 'EF') .or. (LBL(1:3) == 'CNT'))) then
        call mma_allocate(El,nComp,label='El')
        El(:) = Zero
        ipEl = 1
        ! Compute the sum of all orbital components
        do jComp=0,nComp-1
          iInd1 = ipEl+jComp
          iInd2 = ipOut+jComp*mDim
          El(iInd1) = El(iInd1)+sum(Out_(iInd2:iInd2+mDim-1))
        end do
        ! Write electronic and nuclear components in temp file
        LuTmp = 10
        call DaName(LuTmp,'TMPPRP')
        read(Label(4:8),*) iEF
        iDisk = (iEF-1)*2
        call dDaFile(LuTmp,1,El,nComp,iDisk)
        call dDaFile(LuTmp,1,Nuc,nComp,iDisk)
        call DaClos(LuTmp)
        call mma_deallocate(El)
      end if

      call mma_deallocate(Nuc)
      call mma_deallocate(Out_)
    end if
  else
    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! Write integrals to disc

    iOpt = 0
    iRC = -1
    if (Label(1:5) == 'EMFR0') then
      iComp_ = 1
      if (iComp == 1) then
        L_Temp = 'EMFR0  R'
      else
        L_Temp = 'EMFR0  I'
      end if
    else if (Label(1:5) == 'EMFR') then
      iComp_ = mod(iComp+2,3)+1
      if ((iComp+2)/3 == 1) then
        L_Temp = 'EMFR  RS'
      else if ((iComp+2)/3 == 2) then
        L_Temp = 'EMFR  RA'
      else if ((iComp+2)/3 == 3) then
        L_Temp = 'EMFR  IS'
      else if ((iComp+2)/3 == 4) then
        L_Temp = 'EMFR  IA'
      end if
    else if (Label(1:5) == 'TMOM0') then
      if (iComp == 1) then
        L_Temp = 'TMOM0  R'
        iComp_ = 1
      else
        L_Temp = 'TMOM0  I'
        iComp_ = 1
      end if
    else if (Label(1:5) == 'TMOM2') then
      if (iComp == 1) then
        L_Temp = 'TMOM2  R'
        iComp_ = 1
      else
        L_Temp = 'TMOM2  I'
        iComp_ = 1
      end if
    else if (Label(1:5) == 'TMOM') then
      iComp_ = mod(iComp+2,3)+1
      if ((iComp+2)/3 == 1) then
        L_Temp = 'TMOM  RS'
      else if ((iComp+2)/3 == 2) then
        L_Temp = 'TMOM  RA'
      else if ((iComp+2)/3 == 3) then
        L_Temp = 'TMOM  IS'
      else if ((iComp+2)/3 == 4) then
        L_Temp = 'TMOM  IA'
      end if
    else
      L_Temp = Label
      iComp_ = iComp
    end if
    call WrOne(iRC,iOpt,L_Temp,iComp_,Array(ip(iComp)),iSmLbl)

    if (iRC /= 0) then
      call WarningMessage(2,' *** Error in subroutine ONEEL ***,     Abend in subroutine WrOne')
      call Abend()
    end if
  end if
end do  ! iComp

if (Label == 'Attract') call Add_info('SEWARD_ATTRACT',Array(ip(1)),1,5)
if (Label == 'Kinetic') call Add_info('SEWARD_KINETIC',Array(ip(1)),1,5)
if (Label == 'Mltpl  1') call Add_info('SEWARD_MLTPL1X',Array(ip(1)),1,5)

end subroutine OneEl_Put
