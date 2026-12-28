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
! Copyright (C) Thomas Bondo Pedersen                                  *
!***********************************************************************

!#define _DEBUGPRINT_
!#define _SCR_
subroutine Localise_Iterative(irc,Model,Functional)
! Author: T.B. Pedersen
!
! Purpose: Iterative localisation of orbitals.
!          Models implemented:
!            Pipek-Mezey         [MODEL='PIPE']
!            Boys                [MODEL='BOYS']
!            Edmiston-Ruedenberg [MODEL='EDMI']

use Localisation_globals, only: ChargeType, ChoStart, CMO, LocVVHV, LocVVO, nBas, nFro, nOrb2Loc, nSym, OptMeth, ScrFac, ThrGrad, &
                                ThrRot, Thrs
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(out) :: irc
character(len=4), intent(in) :: Model
real(kind=wp), intent(out) :: Functional
integer(kind=iwp) :: iSym
real(kind=wp) :: Thrs_Save, xNrm
logical(kind=iwp) :: Converged
character(len=80) :: Txt
character(len=4) :: myModel
character(len=*), parameter :: SecNam = 'Localise_Iterative'

#ifdef _SCR_
ScrFac = 0.3_wp
#endif

irc = 0
Functional = -huge(Functional)
Converged = .false.

! Generate Cholesky start guess, if requested.
! --------------------------------------------

if (ChoStart) then
  Thrs_Save = Thrs
  ! Decomposition threshold for the start guess only. A tighter threshold can request more Cholesky vectors than
  ! there are orbitals to localise (rc 102 for near-dependent virtual spaces).
  Thrs = 1.0e-8_wp
  call Localise_Noniterative(irc,'Chol',xNrm)
  if (irc /= 0) then
    write(Txt,'(A,I4)') 'Return code:',irc
    call SysAbendMsg(SecNam,'Localise_Noniterative failed!',Txt)
  end if
  Thrs = Thrs_Save
  ! The iterative procedures only rotate the orbitals, so the start guess must be orthonormal. Cholesky orbitals can
  ! deviate by much more than round-off (7.8e-7 for a virtual space of 567 orbitals in cc-pVTZ, 2.4e-11 after this call).
  call OrthoPAO_Localisation(CMO,nBas,nFro,nOrb2Loc,nSym,2,.false.)
end if

! Localise.
! ---------
#ifdef _DEBUGPRINT_
call recprt('CMO before localisation',' ',CMO,nBas,nOrb2Loc)
#endif

myModel = Model
call UpCase(myModel)
select case (myModel)
  case ('PIPE')
    !if (.not. Silent) then
    write(u6,'(//,1X,A)') 'Pipek-Mezey localisation'
    write(u6,'(1X,A,1X,ES12.4,A)') 'Convergence threshold:',Thrs,' (functional)'
    write(u6,'(1X,A,1X,ES12.4,A)') 'Convergence threshold:',ThrGrad,' (gradient)'
    if (ScrFac /= Zero) write(u6,'(1X,A,1X,ES12.4)') 'Scrambling factor    :',ScrFac
    write(u6,'(1X,A,1X,ES12.4,A)') 'Screening threshold  :',ThrRot,' (orbital rotations)'
    write(u6,'(1X,A,8(1X,I6))') 'Frozen orbitals      :',(nFro(iSym),iSym=1,nSym)
    write(u6,'(1X,A,8(1X,I6))') 'Orbitals to localise :',(nOrb2Loc(iSym),iSym=1,nSym)
    select case (OptMeth)
      case (1)
        write(u6,'(1X,A)') 'Optimization Method  : Jacobi Sweeps'
      case (2)
        write(u6,'(1X,A)') 'Optimization Method  : Newton Raphson'
      case (3)
        write(u6,'(1X,A)') 'Optimization Method  : Gradient Ascent'
      case (4)
        write(u6,'(1X,A)') 'Optimization Method  : GEK (fullspace)'
      case (5)
        write(u6,'(1X,A)') 'Optimization Method  : S-GEK'
      case (6)
        write(u6,'(1X,A)') 'Optimization Method  : S-GEK with Jacobi Sweep start'
    end select
    select case (ChargeType)
      case (1)
        write(u6,'(1X,A)') 'Framework for PMLoc  : Mulliken charges'
      case (2)
        write(u6,'(1X,A)') 'Framework for PMLoc  : Lowdin charges'
      case (3)
        if (LocVVHV) then
          write(u6,'(1X,A)') 'Framework for PMLoc  : IAO charges (valence virtuals of VV-HV)'
        else if (LocVVO) then
          write(u6,'(1X,A)') 'Framework for PMLoc  : IAO charges (localized intrinsic valence virtual orbitals)'
        else
          write(u6,'(1X,A)') 'Framework for PMLoc  : IAO charges (intrinsic bond orbitals)'
        end if
    end select
    !end if
    call PipekMezey(Functional,CMO,nBas,nOrb2Loc,nFro,nSym,Converged)
  case ('BOYS')
    !if (.not. Silent) then
    write(u6,'(/,1X,A)') 'Boys localisation'
    write(u6,'(1X,A,1X,ES12.4,A)') 'Convergence threshold:',Thrs,' (functional)'
    write(u6,'(1X,A,1X,ES12.4,A)') 'Convergence threshold:',ThrGrad,' (gradient)'
    if (ScrFac /= Zero) write(u6,'(1X,A,1X,ES12.4)') 'Scrambling factor     ',ScrFac
    write(u6,'(1X,A,1X,ES12.4,A)') 'Screening threshold  :',ThrRot,' (orbital rotations)'
    write(u6,'(1X,A,8(1X,I6))') 'Frozen orbitals      :',(nFro(iSym),iSym=1,nSym)
    write(u6,'(1X,A,8(1X,I6))') 'Orbitals to localise :',(nOrb2Loc(iSym),iSym=1,nSym)
    !end if
    call Boys(Functional,CMO,nBas,nOrb2Loc,nFro,nSym,Converged)
  case ('EDMI')
    !if (.not. Silent) then
    write(u6,'(/,1X,A)') 'Edmiston-Ruedenberg localisation'
    write(u6,'(1X,A,1X,ES12.4,A)') 'Convergence threshold:',Thrs,' (functional)'
    write(u6,'(1X,A,1X,ES12.4,A)') 'Convergence threshold:',ThrGrad,' (gradient)'
    if (ScrFac /= Zero) write(u6,'(1X,A,1X,ES12.4)') 'Scrambling factor     ',ScrFac
    !write(u6,'(1X,A,1X,ES12.4,A)') 'Screening threshold  :',ThrRot,' (orbital rotations)'
    write(u6,'(1X,A,8(1X,I6))') 'Frozen orbitals      :',(nFro(iSym),iSym=1,nSym)
    write(u6,'(1X,A,8(1X,I6))') 'Orbitals to localise :',(nOrb2Loc(iSym),iSym=1,nSym)
    !end if
    call EdmistonRuedenberg(Functional,CMO,nBas,nOrb2Loc,nFro,nSym,Converged)
  case default
    write(Txt,'(A,A4)') 'Model = ',Model
    call SysAbendMsg(SecNam,'Unknown model',Txt)
end select

#ifdef _DEBUGPRINT_
call recprt('CMO after localisation',' ',CMO,nBas,nOrb2Loc)
#endif

if (.not. Converged) then
  irc = 1
  return
end if

end subroutine Localise_Iterative
