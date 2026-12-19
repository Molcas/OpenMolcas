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

subroutine DPT2_TrfStore(Scal,NBSQT,DPT2q,DPT2n,Trf,WRK)

use caspt2_module, only: NBAS, NSYM
use BLAS_wrappers, only: dgemm_
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: NBSQT
real(kind=wp), intent(in) :: Scal, DPT2q(NBSQT), Trf(NBSQT)
real(kind=wp), intent(inout) :: DPT2n(NBSQT)
real(kind=wp), intent(out) :: WRK(NBSQT)
integer(kind=iwp) :: iMO, iSym, nBasI

iMO = 1
do iSym=1,nSym
  nBasI = nBas(iSym)
  if (nBasI > 0) then
    !! Quasi-canonical -> natural transformation of DPT2
    call DGemm_('N','N',nBasI,nBasI,nBasI,One,Trf(iMO),nBasI,DPT2q(iMO),nBasI,Zero,WRK,nBasI)
    call DGemm_('N','T',nBasI,nBasI,nBasI,Scal,WRK,nBasI,Trf(iMO),nBasI,One,DPT2n(iMO),nBasI)
  end if
  iMO = iMO+nBasI*nBasI
end do

end subroutine DPT2_TrfStore
