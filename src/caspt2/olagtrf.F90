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
! Copyright (C) 2021, Yoshio Nishimoto                                 *
!***********************************************************************

! MO->AO or AO->MO transformation of 1-RDM
subroutine OLagTrf(mode,iSym,NBSQT,CMO,DPT2,DPT2AO,WRK)

use caspt2_module, only: NBAS
use BLAS_wrappers, only: dgemm_
use Constants, only: Zero, One, Half
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: mode, iSym, NBSQT
real(kind=wp), intent(in) :: CMO(NBSQT)
real(kind=wp), intent(inout) :: DPT2(NBSQT), DPT2AO(NBSQT)
real(kind=wp), intent(out) :: WRK(NBSQT)
integer(kind=iwp) :: iCMO, iOrb, jOrb, nBasI
real(kind=wp) :: Val

!! Mode = 1: MO -> AO transformation
!! Mode = 2: AO -> MO transformation
iCMO = 1+sum(nBas(1:iSym-1)**2)

if (nBas(iSym) > 0) then
  nBasI = nBas(iSym)
  if (Mode == 1) then
    !! MO -> AO
    call DGEMM_('N','N',nBasI,nBasI,nBasI,One,CMO(iCMO),nBasI,DPT2(iCMO),nBasI,Zero,WRK,nBasI)
    call DGEMM_('N','T',nBasI,nBasI,nBasI,One,WRK,nBasI,CMO(iCMO),nBasI,Zero,DPT2AO(iCMO),nBasI)
    !! Symmetrize, just in case
    do iOrb=1,nBasI
      do jOrb=1,iOrb-1
        Val = (DPT2AO(iCMO+iOrb-1+nBasI*(jOrb-1))+DPT2AO(iCMO+jOrb-1+nBasI*(iOrb-1)))*Half
        DPT2AO(iCMO+iOrb-1+nBasI*(jOrb-1)) = Val
        DPT2AO(iCMO+jOrb-1+nBasI*(iOrb-1)) = Val
      end do
    end do
  else if (Mode == 2) then
    !! AO -> MO
    call DGEMM_('T','N',nBasI,nBasI,nBasI,One,CMO(iCMO),nBasI,DPT2AO(iCMO),nBasI,Zero,WRK,nBasI)
    call DGEMM_('N','N',nBasI,nBasI,nBasI,One,WRK,nBasI,CMO(iCMO),nBasI,Zero,DPT2(iCMO),nBasI)
  end if
end if

end subroutine OLagTrf
