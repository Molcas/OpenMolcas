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

subroutine OpnFls_McKinley()

use McKinley_global, only: lHss, nMethod, RASSCF, SCF
use Basis_Info, only: nBas
use Symmetry_Info, only: lIrrep, nIrrep
use Disp, only: ChDisp, lDisp
use Definitions, only: iwp, u6

implicit none
integer(kind=iwp) :: i, idum(1), iDummer, iGo, iOpt, iRC, ngrad
character(len=288) :: Header
character(len=8) :: MckLbl, Method

iDummer = 0
iOpt = 0
iRC = -1
MckLbl = 'Title'
Header = ''
call cWrMck(iRC,iOpt,MckLbl,1,Header,iDummer)
if (iRC /= 0) then
  write(u6,*) 'OpnFls: Error writing to MCKINT'
  write(u6,'(A,A)') 'MckLbl=',MckLbl
  call Abend()
end if
iOpt = 0
iRC = -1
MckLbl = 'nSym'
idum(1) = nIrrep
call WrMck(iRC,iOpt,MckLbl,1,idum,iDummer)
if (iRC /= 0) then
  write(u6,*) 'OpnFls: Error writing to MCKINT'
  write(u6,'(A,A)') 'MckLbl=',MckLbl
  call Abend()
end if
iOpt = 0
iRC = -1
MckLbl = 'nBas'
call WrMck(iRC,iOpt,MckLbl,1,nBas,iDummer)
if (iRC /= 0) then
  write(u6,*) 'OpnFls: Error writing to MCKINT'
  write(u6,'(A,A)') 'MckLbl=',MckLbl
  call Abend()
end if
iOpt = 0
iRC = -1
MckLbl = 'SymOp'
call cWrMck(iRC,iOpt,MckLbl,1,lirrep(0),iDummer)
if (iRC /= 0) then
  write(u6,*) 'OpnFls: Error writing to MCKINT'
  write(u6,'(A,A)') 'MckLbl=',MckLbl
  call Abend()
end if
iOpt = 0
iRC = -1
MckLbl = 'ldisp'
call WrMck(iRC,iOpt,MckLbl,1,ldisp,iDummer)
if (iRC /= 0) then
  write(u6,*) 'OpnFls: Error writing to MCKINT'
  write(u6,'(A,A)') 'MckLbl=',MckLbl
  call Abend()
end if
ngrad = 0
do i=0,nIrrep-1
  nGrad = nGrad+ldisp(i)
end do
iOpt = 0
iRC = -1
MckLbl = 'chdisp'
call cWrMck(iRC,iOpt,MckLbl,1,chdisp(1),iDummer)
if (iRC /= 0) then
  write(u6,*) 'OpnFls: Error writing to MCKINT'
  write(u6,'(A,A)') 'MckLbl=',MckLbl
  call Abend()
end if
!                                                                      *
!***********************************************************************
!                                                                      *
! Get the method label

call Get_cArray('Relax Method',Method,8)
select case (Method)
  case ('RHF-SCF')
    nMethod = SCF
  case ('CASSCF')
    nMethod = RASSCF
  case ('CASSCFSA')
    nMethod = RASSCF
    call Get_iScalar('SA ready',iGo)
    if (lHss .and. (iGo /= 2)) then
      write(u6,*)
      write(u6,*) ' Wavefunction type: RASSCF-SA'
      write(u6,*)
      write(u6,*) ' This option is not allowed when computing the Hessian. Use the RHS option!'
      call Quit_OnUserError()
    end if
  case default
    write(u6,*) ' OpnFls: Wavefunction type:',Method
    write(u6,*) '         Illegal type of wave function!'
    write(u6,*) '         McKinley cannot continue'
    write(u6,*)
    call Quit_OnUserError()
end select

end subroutine OpnFls_McKinley
