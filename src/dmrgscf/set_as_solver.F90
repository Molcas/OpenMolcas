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

subroutine set_as_solver()

! module dependencies
use AS_Solver, only: AS_Input_Name
use qcmaquis_interface_cfg, only: dmrg_warmup
use spool, only: Close_LuSpool, Spoolinp
use Definitions, only: iwp, u6

implicit none
! ----------------------------------------------------------------------
character(len=8)   :: is_solver
character(len=2)   :: onoff
integer(kind=iwp)  :: luspool
character(len=180) :: line, line2

character(len=180), external :: get_ln
integer(kind=iwp), external  :: isfreeunit
! ----------------------------------------------------------------------

luspool = isfreeunit(18)
call spoolinp(luspool)

rewind(luspool)
call rdnlst(luspool,'DMRGSCF')

!> find line as_solver; next unblank line should be the active space solver
do
  line = get_ln(luspool)
  call upcase(line)
  line = adjustl(line)

  if (line == '') cycle

  if (line(1:4) == 'ACTI') then
    do
      line2 = get_ln(luspool)
      call upcase(line2)
      line2 = adjustl(line2)
      if (line2 /= '') then
        is_solver(1:8) = line2(1:8)
        exit
      end if
    end do
    !exit
  end if
  if (line(1:4) == 'CIDE') then
    do
      line2 = get_ln(luspool)
      call upcase(line2)
      line2 = adjustl(line2)
      if (line2 /= '') then
        onoff(1:2) = line2(1:2)
        if (onoff(1:2) == 'ON') dmrg_warmup%doCIDEAS = .true.
        exit
      end if
    end do
    !exit
  end if
  if (line(1:4) == 'FIED') then
    do
      line2 = get_ln(luspool)
      call upcase(line2)
      line2 = adjustl(line2)
      if (line2 /= '') then
        onoff(1:2) = line2(1:2)
        if (onoff(1:2) == 'ON') dmrg_warmup%doFIEDLER = .true.
        exit
      end if
    end do
    !exit
  end if
  if ((line(1:6) == 'END OF') .or. (line(1:6) == 'DMRGSE') .or. (line(1:6) == 'OOPTIM')) exit

end do

!> set user-selected DMRG driver as active space solver (the CI solver of RASSCF)
call upcase(is_solver)
select case (is_solver)
  case ('QCMAQUIS')
    AS_Input_Name = 'qcmaquis'
  case ('BLOCK')
    AS_Input_Name = 'block'
  case ('CHEMPS2')
    AS_Input_Name = 'chemps2'
  case ('DICE')
    AS_Input_Name = 'dice'
  case default
    write(u6,*) 'unknown DMRG active space solver'
    call abend()
end select
write(u6,'(/5x,a,a )') ' DMRGSCF: active space solver is set to ',AS_Input_Name(1:8)
write(u6,'( 5x,a,a/)') ' -------                                ','--------'
call Close_LuSpool(luspool)

end subroutine set_as_solver
! ----------------------------------------------------------------------
