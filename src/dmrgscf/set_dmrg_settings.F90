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
! Copyright (C) 2017, Stefan Knecht                                    *
!***********************************************************************

subroutine set_dmrg_settings()

! module dependencies
use AS_Solver, only: AS_Input_Lines, AS_Input_Name, AS_Read_Block
use spool, only: Close_LuSpool, Spoolinp
use Definitions, only: iwp, u6

implicit none
! ----------------------------------------------------------------------
integer(kind=iwp)  :: luspool, irc, nr_lines
character(len=180) :: line

character(len=180), external :: get_ln
integer(kind=iwp), external  :: isfreeunit
! ----------------------------------------------------------------------

nr_lines = 0
luspool = isfreeunit(18)
call spoolinp(luspool)

rewind(luspool)
call rdnlst(luspool,'DMRGSCF')

call setpos(luspool,'DMRG',line,irc)

if (irc /= 0) then
  call warningmessage(2,'Error in input processing.')
  write(u6,*) ' SET_DMRG_SETTUNGS: active space solver settings are missing but'
  write(u6,*) ' are required for DMRG calculations in OpenMOLCAS to set compulsory'
  write(u6,*) ' DMRG internal parameters, for example:'
  write(u6,*) ' max_bond_dimension (aka m), nsweeps, ...'
  write(u6,*) ' Please consult the manual for the active space solver ',trim(AS_Input_Name),' for further details.'
  iRc = 112
  call abend()
end if

!> the solver's own input, up to EndDMRGSettings, for any solver
call AS_Read_Block(luspool,['ENDDM','ENDRG'],AS_Input_Lines,irc)
if (irc /= 0) then
  call warningmessage(2,'Error in input processing.')
  write(u6,*) ' SET_DMRG_SETTINGS: the DMRGSettings section must end with EndDMRGSettings.'
  call abend()
end if
nr_lines = size(AS_Input_Lines)

call close_luspool(luspool)

end subroutine set_dmrg_settings
! ----------------------------------------------------------------------
