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

! Save the orbitals of one point of an MEP, rMEP or IRC path.
!
! The RASSCF orbital file (and the HDF5 file of RASSCF, if it exists) found in the work directory are copied to the folder given by
! the environment variable MOLCAS_OUTPUT, as <project>.<tag>.RasOrb and <project>.<tag>.rasscf.h5, where <tag> is
!   mep.NNN   a point of an MEP,
!   rmep.NNN  a point of a reverse MEP,
!   irc.+NNN  a point of the forward leg of an IRC,
!   irc.-NNN  a point of the backward leg of an IRC,
!   irc.000   the transition state of an IRC,
! and NNN is the point number with at least three digits. Files of the same name are replaced.
!
! Nothing is saved unless the RunFile label 'Relax Method' says that the energy and gradient come from one of the methods below,
! that is, only for RASSCF (and its CAS, GAS and DMRG variants, with or without state average or a DFT functional), for CASPT2 and
! for MC-PDFT. Never for SCF, KS-DFT, MS-PDFT or L-PDFT. The files are those of RASSCF, also when the method is CASPT2 or MC-PDFT.
! With state average the RasOrb and HDF5 files of RASSCF hold the average orbitals; the files of single roots are not saved.
!
! In a parallel run only the master copies the files, since all the processes would write to the same names.
!
! A failure to copy gives a warning and never stops the calculation.
!
! PathType:   'mep', 'rmep' or 'irc'
! iPoint: number of the point (for 'irc' the sign is the leg, 0 is the transition state)
! iPrint: print level of the caller

subroutine Save_MEP_Orb(PathType,iPoint,iPrint)

use Para_Info, only: King
use Definitions, only: iwp, u6

implicit none
character(len=*), intent(in) :: PathType
integer(kind=iwp), intent(in) :: iPoint, iPrint
integer(kind=iwp) :: iErr, iStat, lOut
logical(kind=iwp) :: Found
logical(kind=iwp), external :: Save_Orb_Method
character(len=1) :: Sgn
character(len=16) :: Num, Txt
character(len=64) :: Pnt
character(len=256) :: OutDir, Project, Stem
character(len=512) :: Files, Msg

if (.not. King()) return

if (.not. Save_Orb_Method()) return

! The folder is MOLCAS_OUTPUT, as set by the driver (it is in the environment of every module)

OutDir = ''
call get_environment_variable('MOLCAS_OUTPUT',OutDir,length=lOut,status=iStat)
if ((iStat /= 0) .or. (len_trim(OutDir) == 0)) then
  call WarningMessage(1,'Orbitals of the MEP/IRC point not saved: MOLCAS_OUTPUT is not defined')
  return
end if
if (OutDir(len_trim(OutDir):len_trim(OutDir)) == '/') OutDir(len_trim(OutDir):len_trim(OutDir)) = ' '

Project = ''
call get_environment_variable('Project',Project)
if (len_trim(Project) == 0) Project = 'Noname'

! The point number with at least three digits

write(Txt,'(I0)') abs(iPoint)
Num = Txt
if (abs(iPoint) < 10) then
  Num = '00'//trim(Txt)
else if (abs(iPoint) < 100) then
  Num = '0'//trim(Txt)
end if
Sgn = ''
if (trim(PathType) == 'irc') then
  if (iPoint > 0) Sgn = '+'
  if (iPoint < 0) Sgn = '-'
end if
Stem = trim(Project)//'.'//trim(PathType)//'.'//trim(Sgn)//trim(Num)

! The names RASORB and RASWFN are those of the program tables, that is, the files of the work directory

Files = ''
call Fcopy('RASORB',trim(OutDir)//'/'//trim(Stem)//'.RasOrb',iErr)
if (iErr /= 0) then
  call WarningMessage(1,'Orbitals of the MEP/IRC point not saved: cannot copy the RasOrb file')
  return
end if
Files = trim(Stem)//'.RasOrb'

! The HDF5 file is saved only if it exists (not all builds have HDF5, and RASSCF writes the file only if it can)

call f_Inquire('RASWFN',Found)
if (Found) then
  call Fcopy('RASWFN',trim(OutDir)//'/'//trim(Stem)//'.rasscf.h5',iErr)
  if (iErr /= 0) then
    call WarningMessage(1,'The HDF5 file of the MEP/IRC point is not saved: cannot copy the rasscf.h5 file')
  else
    Files = trim(Files)//', '//trim(Stem)//'.rasscf.h5'
  end if
end if

if (iPrint >= 2) then
  write(Pnt,'(I0)') iPoint
  select case (trim(PathType))
    case ('irc')
      Msg = 'IRC'
      if (iPoint > 0) write(Pnt,'(SP,I0)') iPoint
    case ('rmep')
      Msg = 'rMEP'
    case default
      Msg = 'MEP'
  end select
  Msg = 'Orbitals of '//trim(Msg)//' point '//trim(Pnt)//' saved: '//trim(Files)
  write(u6,*)
  write(u6,'(1X,A)') trim(Msg)
end if

return

end subroutine Save_MEP_Orb

! Whether the energy and gradient come from a method whose RASSCF orbitals are saved for the points of a path

function Save_Orb_Method()

use Definitions, only: iwp

implicit none
logical(kind=iwp) :: Save_Orb_Method
integer(kind=iwp) :: nTmp
logical(kind=iwp) :: Found
character(len=8) :: Method

! LDV: the labels are those written by RASSCF (export1.F90: CASSCF, CASDFT, CASSCFSA, with the first letter R or G for RAS and
! GAS, DMRGSCF, DMRGSCFS), by CASPT2 (pt2ini.F90: CASPT2) and by MC-PDFT (mcpdft.F90: MCPDFT, MCPDFT-R). MSPDFT and LPDFT are
! not saved.

Save_Orb_Method = .false.
Found = .false.
call Qpg_cArray('Relax Method',Found,nTmp)
if (.not. Found) return
call Get_cArray('Relax Method',Method,8)
select case (Method)
  case ('CASSCF','CASDFT','CASSCFSA','RASSCF','RASDFT','RASSCFSA','GASSCF','GASDFT','GASSCFSA','DMRGSCF','DMRGSCFS','CASPT2', &
        'MCPDFT','MCPDFT-R')
    Save_Orb_Method = .true.
end select

end function Save_Orb_Method
