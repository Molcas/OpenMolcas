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
! Copyright (C) 1991, Roland Lindh                                     *
!***********************************************************************

subroutine QpVInt( &
#                 define _CALLING_
#                 include "int_interface.fh"
                 )
!***********************************************************************
!                                                                      *
! Object: kernel routine for the computation of velocity quadrupole    *
!         integrals.                                                   *
!                                                                      *
!         With V the velocity integrals (VELOCITY), component ij is    *
!         -[(r-C)_i V_j + V_j (r-C)_i], symmetrized in i and j, so     *
!         the integrals are anti-Hermitian and translate as            *
!         Q_ij(C) = Q_ij(0) + C_i V_j + C_j V_i.                       *
!                                                                      *
!     Author: Roland Lindh, Dept. of Theoretical Chemistry, University *
!             of Lund, Sweden, February '91                            *
!***********************************************************************

use Index_Functions, only: nTri_Elem1
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
#include "int_interface.fh"
integer(kind=iwp) :: i, iBeta, iComp, iDCRT(0:7), ipArr, ipB, ipOff, ipRes, ipS0, ipS1, ipS2, iStabO(0:7), lDCRT, llOper, LmbdT, &
                     mArr, nDCRT, nip, nOp, nStabO, nTab
real(kind=wp) :: TC(3)
integer(kind=iwp), parameter :: iDiag(3) = [1,4,6] ! xx, yy, zz
integer(kind=iwp), external :: NrOpr

#include "macros.fh"
unused_var(PtChrg)
unused_var(iAddPot)

nip = 1
ipB = nip
nip = nip+nZeta
ipS1 = nip
nip = nip+nZeta*nTri_Elem1(la)*nTri_Elem1(lb+1)*3
ipS2 = 1
if (lb > 0) then
  ipS2 = nip
  nip = nip+nZeta*nTri_Elem1(la)*nTri_Elem1(lb-1)*3
end if
ipS0 = nip
nip = nip+nZeta*nTri_Elem1(la)*nTri_Elem1(lb)
ipRes = nip
nip = nip+nZeta*nTri_Elem1(la)*nTri_Elem1(lb)*nComp
if (nip-1 > nZeta*nArr) then
  call WarningMessage(2,' QpVInt: nip-1 > nZeta*nArr')
  call Abend()
end if
ipArr = nip
mArr = (nArr*nZeta-(nip-1))/nZeta

rFinal(:,:,:,:) = Zero

iComp = 3
llOper = lOper(1)
do iComp=2,nComp
  llOper = ior(llOper,lOper(iComp))
end do
call SOS(iStabO,nStabO,llOper)
call DCR(LmbdT,iStabM,nStabM,iStabO,nStabO,iDCRT,nDCRT)

ipOff = ipB-1
do iBeta=1,nBeta
  Array(ipOff+1:ipOff+nAlpha) = Beta(iBeta)
  ipOff = ipOff+nAlpha
end do

do lDCRT=0,nDCRT-1
  call OA(iDCRT(lDCRT),CoorO,TC)

  nHer = (la+(lb+1)+(nOrdOp-1)+2)/2
  call MltPrm(Alpha,nAlpha,Beta,nBeta,Zeta,ZInv,rKappa,P,Array(ipS1),nZeta,iComp,la,lb+1,A,RB,nHer,Array(ipArr),mArr,TC,nOrdOp-1,0)

  if (lb > 0) then
    nHer = (la+(lb-1)+(nOrdOp-1)+2)/2
    call MltPrm(Alpha,nAlpha,Beta,nBeta,Zeta,ZInv,rKappa,P,Array(ipS2),nZeta,iComp,la,lb-1,A,RB,nHer,Array(ipArr),mArr,TC, &
                nOrdOp-1,0)
  end if

  ! Overlap integrals

  nHer = (la+lb+2)/2
  call MltPrm(Alpha,nAlpha,Beta,nBeta,Zeta,ZInv,rKappa,P,Array(ipS0),nZeta,1,la,lb,A,RB,nHer,Array(ipArr),mArr,TC,0,0)

  ! Combine derivatives and dipole integrals to generate the
  ! velocity quadrupole integrals. The components are ordered
  ! xx, xy, xz, yy, yz, zz. Util5 assembles -2 (r-C)_i d/dr_i for the
  ! diagonal components, but the symmetrized operator is
  ! -[(r-C)_i d/dr_i + d/dr_i (r-C)_i] = -2 (r-C)_i d/dr_i - 1. The
  ! overlap is therefore subtracted from xx, yy and zz; without it
  ! the integrals are not anti-Hermitian.

  call Util5(Array(ipB),nZeta,Array(ipRes),la,lb,Array(ipS1),Array(ipS2))
  nTab = nZeta*nTri_Elem1(la)*nTri_Elem1(lb)
  do i=1,3
    iComp = iDiag(i)
    Array(ipRes+(iComp-1)*nTab:ipRes+iComp*nTab-1) = Array(ipRes+(iComp-1)*nTab:ipRes+iComp*nTab-1)-Array(ipS0:ipS0+nTab-1)
  end do

  ! Accumulate contributions

  nOp = NrOpr(iDCRT(lDCRT))
  call SymAdO(Array(ipRes),nZeta,la,lb,nComp,rFinal,nIC,nOp,lOper,iChO,One)

end do

end subroutine QpVInt
