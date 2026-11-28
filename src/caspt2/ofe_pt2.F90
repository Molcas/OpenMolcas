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
! Copyright (C) 2026, Roland Lindh                                     *
!***********************************************************************

module OFE_PT2
! Orbital-free embedding (FDET) helpers for CASPT2.

use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
private

public :: OFE_PT2_Print

contains

  subroutine OFE_PT2_Print(nState,MState,RefEne,Energy,Rotated)
  ! ----------------------------------------------------------------
  ! Summary of an orbital-free embedding (FDET) CASPT2 calculation.
  !
  ! CASPT2 adds the fixed embedding potential v' of the reference
  ! (RASSCF) to the Hamiltonian of subsystem A, so E2 is the correlation
  ! energy in the potential v' (E_c^v' in T. A. Wesolowski, J. Chem.
  ! Theory Comput. 16 (2020) 6880, eq 38). The CASPT2 total energy is
  ! the reference energy (which includes the linearised interaction with
  ! B) plus E2; differences between states are meaningful.
  ! If the reference was a single root solved self-consistently with the
  ! embedding potential, the total FDET energy with the kernel term of
  ! eq 38 neglected is E_FDET(reference) + E2 (benchmarked for embedded
  ! MP2 with LDA approximants in Sen et al., J. Chem. Theory Comput. 17
  ! (2021) 4049).
  ! ----------------------------------------------------------------

  integer(kind=iwp), intent(in) :: nState, MState(nState)
  real(kind=wp), intent(in) :: RefEne(nState), Energy(nState)
  logical(kind=iwp), intent(in) :: Rotated
  integer(kind=iwp) :: iFlag
  real(kind=wp) :: E_FDET
  logical(kind=iwp) :: Found

  call Qpg_iScalar('FDET SC flag',Found)
  iFlag = -1
  E_FDET = Zero
  if (Found) then
    call Get_iScalar('FDET SC flag',iFlag)
    call Get_dScalar('FDET energy',E_FDET)
  end if

  write(u6,*) '     -----------------------------------------------'
  write(u6,*) '      Orbital-Free Embedding (FDET) CASPT2 summary  '
  write(u6,*) '     -----------------------------------------------'
  write(u6,*) '      E2 is the correlation energy in the fixed'
  write(u6,*) '      embedding potential v'' of the reference,'
  write(u6,*) '      E_c(v'') of eq 38 in JCTC 16 (2020) 6880.'
  write(u6,*)
  if ((nState == 1) .and. (.not. Rotated)) then
    write(u6,'(6X,A,I3,5X,A,F16.10)') 'Root',MState(1),'E2 = E_c(v''):',Energy(1)-RefEne(1)
  end if

  select case (iFlag)
    case (1)
      if ((nState == 1) .and. (.not. Rotated)) then
        write(u6,'(6X,A,F19.10)') 'Energy (A+B), reference : ',E_FDET
        write(u6,'(6X,A,F19.10)') 'FDET total energy       : ',E_FDET+Energy(1)-RefEne(1)
        write(u6,*) '      (= Energy (A+B) of the reference + E2;'
        write(u6,*) '       kernel term of eq 38 neglected)'
      else
        write(u6,*) '      Multi-state CASPT2: the total FDET energy is'
        write(u6,*) '      not defined; use energy differences.'
      end if
    case (2)
      write(u6,*) '      State-averaged reference: the embedding potential'
      write(u6,*) '      is that of the average density, the total FDET'
      write(u6,*) '      energy is not defined; use energy differences.'
    case (0)
      call WarningMessage(1,'Orbital-free embedding: the embedding potential is not self-consistent with the reference '// &
                          'wave function (CIONLY, or fixed potential from PRERFIL). The total FDET energy is not defined; '// &
                          'use energy differences only.')
    case default
      call WarningMessage(1,'Orbital-free embedding: no FDET information from RASSCF found on the RunFile.')
  end select
  write(u6,*) '     -----------------------------------------------'
  write(u6,*)

  end subroutine OFE_PT2_Print

end module OFE_PT2
