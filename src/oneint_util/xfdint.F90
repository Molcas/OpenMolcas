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
! Copyright (C) 1995, Roland Lindh                                     *
!***********************************************************************

subroutine XFdInt( &
#                 define _CALLING_
#                 include "int_interface.fh"
                 )
!***********************************************************************
!                                                                      *
! Object: kernel routine for the computation of the integrals of the   *
!         external field (point charges and multipoles).               *
!                                                                      *
!     Author: Roland Lindh, Dept. of Theoretical Chemistry, University *
!             of Lund, Sweden, April '95                               *
!***********************************************************************

use external_centers, only: nXF, XF
use Phase_Info, only: iPhase
use Symmetry_Info, only: nIrrep
use Index_Functions, only: nTri3_Elem1, nTri_Elem1
use Rys_interfaces, only: cff2d_kernel, modu2_kernel, rys2d_kernel, tval_kernel
use BLAS_wrappers, only: dgemv_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Half
use Definitions, only: wp, iwp
#ifdef _DEBUGPRINT_
use Symmetry_Info, only: ChOper
use Definitions, only: u6
#endif

implicit none
#include "int_interface.fh"
integer(kind=iwp) :: iAnga(4), iChxyz, iDCRT(0:7), iDum, iFd, iOrdOp, ipIn, iStb(0:7), ix, iy, iz, jCoSet(8,8), jElem, lab, lcd, &
                     lDCRT, LmbdT, mabMax, mabMin, mArr, mcdMax, mcdMin, nDCRT, nFLOP, nMem, nOp, nStb
real(kind=wp) :: C(3), CoorAC(3,2), Coori(3,4), Fact, Factx, Facty, Factz, TC(3)
logical(kind=iwp) :: NoLoop, NoSpecial, Used(0:7)
real(kind=wp), allocatable :: Acc(:,:), ZFd(:), ZRFd(:)
procedure(cff2d_kernel) :: XCff2D
procedure(modu2_kernel) :: Fake
procedure(rys2d_kernel) :: XRys2D
procedure(tval_kernel) :: TNAI
integer(kind=iwp), external :: iChAtm, NrOpr
logical(kind=iwp), external :: EQ
#ifdef _DEBUGPRINT_
integer(kind=iwp) :: ii
#endif

#include "macros.fh"
unused_var(Alpha)
unused_var(Beta)
unused_var(nHer)
unused_var(CoorO)
unused_var(PtChrg)
unused_var(iAddPot)

rFinal(:,:,:,:) = Zero

! All multipole orders 0..nOrdOp are computed in a single call to Rys,
! i.e. the f index runs over the cartesian components of all orders.

iAnga(1) = la
iAnga(2) = lb
iAnga(3) = nOrdOp
iAnga(4) = 0
Coori(:,1) = A(:)
Coori(:,2) = RB(:)
mabMin = nTri3_Elem1(max(la,lb)-1)
mabMax = nTri3_Elem1(la+lb)-1
if (EQ(A,RB)) mabMin = nTri3_Elem1(la+lb-1)
mcdMin = 0
mcdMax = nTri3_Elem1(nOrdOp)-1
lab = mabMax-mabMin+1
lcd = mcdMax-mcdMin+1

! Find center to accumulate angular momentum on. (HRR)

if (la >= lb) then
  CoorAC(:,1) = A(:)
else
  CoorAC(:,1) = RB(:)
end if

mArr = nArr
NoSpecial = .true.

call mma_allocate(ZFd,lcd,label='ZFd')
call mma_allocate(ZRFd,lcd,label='ZRFd')

! The [e0|f0] integrals of all centers are contracted with the
! multipole moments and accumulated, separately for each symmetry
! operator of the DCR, before the HRR and the symmetry adaptation.

call mma_allocate(Acc,[1,nZeta*lab],[0,nIrrep-1],label='Acc')
Acc(:,:) = Zero
Used(:) = .false.

! Loop over centers of the external field.

iDum = 0
do iFd=1,nXF

  ! Pick up the multipole moments, all orders
  ZFd(:) = XF(4:3+lcd,iFd)
  ! Divide quadrupole diagonal by 2 due to different normalisation
  if (nOrdOp >= 2) ZFd([5,8,10]) = ZFd([5,8,10])*Half
  NoLoop = all(ZFd(:) == Zero)
  if (NoLoop) cycle

  ! Pick up the center coordinates
  C(1:3) = XF(1:3,iFd)

# ifdef _DEBUGPRINT_
  call RecPrt('C',' ',C,1,3)
# endif

  ! Generate stabilizer of C

  iChxyz = iChAtm(C)
  call Stblz(iChxyz,nStb,iStb,iDum,jCoSet)

  !-Find the DCR for M and S

  call DCR(LmbdT,iStabM,nStabM,iStb,nStb,iDCRT,nDCRT)
  Fact = real(nStabM,kind=wp)/real(LmbdT,kind=wp)

# ifdef _DEBUGPRINT_
  write(u6,*) ' m      =',nStabM
  write(u6,'(9A)') '(M)=',(ChOper(iStabM(ii)),ii=0,nStabM-1)
  write(u6,*) ' s      =',nStb
  write(u6,'(9A)') '(S)=',(ChOper(iStb(ii)),ii=0,nStb-1)
  write(u6,*) ' LambdaT=',LmbdT
  write(u6,*) ' t      =',nDCRT
  write(u6,'(9A)') '(T)=',(ChOper(iDCRT(ii)),ii=0,nDCRT-1)
# endif

  do lDCRT=0,nDCRT-1
    call OA(iDCRT(lDCRT),C,TC)

    jElem = 0
    do iOrdOp=0,nOrdOp
      do ix=iOrdOp,0,-1
        if (mod(ix,2) == 0) then
          Factx = One
        else
          Factx = real(iPhase(1,iDCRT(lDCRT)),kind=wp)
        end if
        do iy=iOrdOp-ix,0,-1
          if (mod(iy,2) == 0) then
            Facty = One
          else
            Facty = real(iPhase(2,iDCRT(lDCRT)),kind=wp)
          end if
          iz = iOrdOp-ix-iy
          if (mod(iz,2) == 0) then
            Factz = One
          else
            Factz = real(iPhase(3,iDCRT(lDCRT)),kind=wp)
          end if

          jElem = jElem+1
          ZRFd(jElem) = -Fact*Factx*Facty*Factz*ZFd(jElem)
        end do
      end do
    end do

    CoorAC(:,2) = TC(:)
    Coori(:,3) = TC(:)
    Coori(:,4) = TC(:)

    ! Compute integrals with the Rys quadrature, ordered as ijkl,e,f

    call Rys(iAnga,nZeta,Zeta,ZInv,nZeta,[One],[One],1,P,nZeta,TC,1,rKappa,[One],Coori,Coori,CoorAC,mabMin,mabMax,mcdMin, &
             mcdMax,Array,mArr*nZeta,TNAI,Fake,XCff2D,XRys2D,NoSpecial)

    ! Contract f with the multipole moments: ijkl,e

    nOp = NrOpr(iDCRT(lDCRT))
    call dgemv_('N',nZeta*lab,lcd,One,Array,nZeta*lab,ZRFd,1,One,Acc(:,nOp),1)
    Used(nOp) = .true.

  end do ! End loop over DCRs
end do   ! iFd

! Use the HRR to unfold e to ab and accumulate contributions to the
! symmetry adapted operator

call mHrr(la,lb,nFLOP,nMem)
do nOp=0,nIrrep-1
  if (.not. Used(nOp)) cycle
  Array(1:nZeta*lab) = Acc(:,nOp)
  call HRR(la,lb,A,RB,Array,nZeta,nMem,ipIn)
  call SymAdO(Array(ipIn),nZeta,la,lb,nComp,rFinal,nIC,nOp,lOper,iChO,One)
end do

#ifdef _DEBUGPRINT_
call RecPrt('rFinal',' ',rFinal,nZeta,nTri_Elem1(la)*nTri_Elem1(lb)*nIC)
#endif

call mma_deallocate(Acc)
call mma_deallocate(ZFd)
call mma_deallocate(ZRFd)

end subroutine XFdInt
