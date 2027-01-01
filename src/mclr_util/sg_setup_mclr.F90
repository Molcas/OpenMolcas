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

#ifndef _IN_MODULE_
#error "This file must be compiled inside a module"
#endif

!> The CI state of MCLR (CI_Lib_Space(iState), CI_Lib_Info) for the whole run: set up
!> once after the reference wave function has been read (RdJobIph,
!> RdJobIph_td; Mode 'GRAPH': graph and walks, for the reorderings of
!> SG2SymG), freed at the end of MCLR. Space: the CI space of a GAS
!> reference (its record on JobIph); without it CAS or RAS from CI_Input.
!> For GAS always the full setup, with the relaxed space in which the CI
!> interface evaluates sigma vectors and densities.
subroutine SG_Setup_MCLR(Mode,Space)

use molcas, only: MxLev
use CI_Lib_Core, only: CI_Lib_Setup_Space
use CI_Lib_States, only: CI_Setup_RAS
use CI_Space_Def, only: CI_Space
use Orbital_Spaces, only: nAsh, nSym
use CI_Input, only: iSpin, nActEl, nElec3, nHole1, nRS1, nRS2, nRS3, STSym
use Definitions, only: iwp

implicit none
character(len=*), intent(in) :: Mode
type(CI_Space), intent(in), optional :: Space
integer(kind=iwp) :: iBas, iLev, iOrb, iq, ISM(MxLev), iSym, L2Act(MxLev), Level(MxLev), nLev, nUsed(nSym)
integer(kind=iwp), parameter :: iState = 1

Level(:) = [(iq,iq=1,MxLev)]

if (present(Space)) then
  ! GAS: the levels run over the partitions, the active orbitals over the
  ! symmetries and within each over the partitions
  L2Act(:) = Level(:)
  ISM(:) = 0
  nUsed(:) = 0
  do iLev=1,Space%nLev
    iSym = Space%LevSym(iLev)
    nUsed(iSym) = nUsed(iSym)+1
    iOrb = sum(nAsh(1:iSym-1))+nUsed(iSym)
    ISM(iLev) = iSym
    L2Act(iLev) = iOrb
    Level(iOrb) = iLev
  end do
  call CI_Lib_Setup_Space(iState,Space,STSym,Level,L2Act,ISM,1)
  return
end if

nLev = 0
do iSym=1,nSym
  do iBas=1,nRs1(iSym)
    nLev = nLev+1
    ISM(nLev) = iSym
  end do
end do
do iSym=1,nSym
  do iBas=1,nRs2(iSym)
    nLev = nLev+1
    ISM(nLev) = iSym
  end do
end do
do iSym=1,nSym
  do iBas=1,nRs3(iSym)
    nLev = nLev+1
    ISM(nLev) = iSym
  end do
end do

call CI_Setup_RAS(istate,nSym,nActEl,iSpin,STSym,nRs1(1:nSym),nRs2(1:nSym),nRs3(1:nSym),nHole1,nElec3,.false.,nLev,Level(1:nLev), &
                  Level(1:nLev),ISM(1:nLev),Mode)

end subroutine SG_Setup_MCLR
