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
! Copyright (C) 1994, Per Ake Malmqvist                                *
!***********************************************************************
!--------------------------------------------*
! 1994  PER-AAKE MALMQUIST                   *
! DEPARTMENT OF THEORETICAL CHEMISTRY        *
! UNIVERSITY OF LUND                         *
! SWEDEN                                     *
!--------------------------------------------*

subroutine CnstTrf(nTrf,Trf0,Trf)

use Molcas, only: MxGAS
use caspt2_global, only: TraFro
use caspt2_module, only: IfChol, nAPart, nAPOrb, NBAS, NFRO, NISH, NSSH, NSYM
use Constants, only: One
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nTrf
real(kind=wp), intent(in) :: Trf0(nTrf)
real(kind=wp), intent(inout) :: Trf(nTrf)
integer(kind=iwp) :: I, iBlk, iOff, iSQ, iSym, iTOrb, nB, nBasI, nBlk(MxGAS+2), nFroI

iSQ = 0
iTOrb = 1
do iSym=1,nSym
  nBasI = nBas(iSym)
  nFroI = nFro(iSym)
  !! frozen
  if (IfChol) then
    if (nFroI > 0) call dgeAcc(One,TraFro,nFroI,'N',Trf(iSQ+1),nBasI,nFroI,nFroI)
  else
    do I=1,nFroI
      Trf(iSQ+I+nBasI*(I-1)) = One
    end do
  end if
  !! inactive, the active partitions (RAS1, RAS2, RAS3 or the GAS spaces), and secondary, in the same order in Trf0 and
  !! along the diagonal of Trf
  nB = nAPart+2
  nBlk(1) = nIsh(iSym)
  nBlk(2:nAPart+1) = nAPOrb(1:nAPart,iSym)
  nBlk(nB) = nSsh(iSym)
  iOff = nFroI
  do iBlk=1,nB
    if (nBlk(iBlk) > 0) call dgeAcc(One,Trf0(iTOrb),nBlk(iBlk),'N',Trf(iSQ+iOff+1+nBasI*iOff),nBasI,nBlk(iBlk),nBlk(iBlk))
    iOff = iOff+nBlk(iBlk)
    iTOrb = iTOrb+nBlk(iBlk)**2
  end do
  !! deleted
  do I=iOff+1,nBasI
    Trf(iSQ+I+nBasI*(I-1)) = One
  end do
  iSQ = iSQ+nBasI*nBasI
end do

end subroutine CnstTrf
