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

subroutine OLagFro3(NBSQT,FIFA,FIMO,WRK1,WRK2)

use Index_Functions, only: nTri_Elem
use caspt2_global, only: CMOPT2
use caspt2_module, only: NBAS, NBTRI, NSYM, RFpert
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: NBSQT
real(kind=wp), intent(inout) :: FIFA(NBSQT), FIMO(NBSQT)
real(kind=wp), intent(out) :: WRK1(NBSQT), WRK2(NBSQT)
integer(kind=iwp) :: iAOtr, ICOMP, IOPT, IRC, iSQ, ISYLBL, iSym, nBasI
logical(kind=iwp) :: Found
character(len=8) :: Label
real(kind=wp), allocatable :: Temp(:), WFLT(:)

!! Read H_{\mu \nu}
call mma_allocate(WFLT,NBTRI,Label='WFLT')
IRC = -1
IOPT = 6
ICOMP = 1
ISYLBL = 1
Label = 'OneHam'
call RDONE(IRC,IOPT,Label,ICOMP,WFLT,ISYLBL)

! The one-electron Hamiltonian of CASPT2 contains the reaction field of a perturbative RF calculation (see TraOne)
if (RFpert) then
  call mma_allocate(Temp,NBTRI,Label='Temp')
  call f_Inquire('RUNOLD',Found)
  if (Found) call NameRun('RUNOLD')
  call Get_dArray('Reaction field',Temp,NBTRI)
  if (Found) call NameRun('#Pop')
  WFLT(:) = WFLT(:)+Temp(:)
  call mma_deallocate(Temp)
end if

!! AO -> MO transformation
iAOtr = 1
iSQ = 1
do iSym=1,nSym
  nBasI = nBas(iSym)

  !! FIFA
  !! WRK1 = G(D)
  WRK1(1:nBasI*nBasI) = FIFA(iSQ:iSQ+nBasI*nBasI-1)
  !! WRK1 = H+G(D)
  call Square(WFLT(iAOtr),WRK2,1,nBasI,nBasI)
  WRK1(1:nBasI*nBasI) = WRK1(1:nBasI*nBasI)+WRK2(1:nBasI*nBasI)
  !! AO -> MO transformation of H+G(D)
  call OLagTrf(2,iSym,NBSQT,CMOPT2(iSQ),FIFA(iSQ),WRK1,WRK2)

  !! FIMO
  !! WRK1 = G(D)
  WRK1(1:nBasI*nBasI) = FIMO(iSQ:iSQ+nBasI*nBasI-1)
  !! WRK1 = H+G(D)
  call Square(WFLT(iAOtr),WRK2,1,nBasI,nBasI)
  WRK1(1:nBasI*nBasI) = WRK1(1:nBasI*nBasI)+WRK2(1:nBasI*nBasI)
  !! AO -> MO transformation of H+G(D)
  call OLagTrf(2,iSym,NBSQT,CMOPT2(iSQ),FIMO(iSQ),WRK1,WRK2)

  iAOtr = iAOtr+nTri_Elem(nBasI)
  iSQ = iSQ+nBasI*nBasI
end do
!write(u6,*) 'FIFA'
!call sqprt(fifa,nbast)
!write(u6,*) 'FIMO'
!call sqprt(fimo,nbast)

call mma_deallocate(WFLT)

end subroutine OLagFro3
