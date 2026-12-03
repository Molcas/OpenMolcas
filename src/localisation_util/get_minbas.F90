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
! Copyright (C) 2026, Arta Safari                                      *
!***********************************************************************

subroutine Get_MinBas(nBas,nAtoms,nBas_per_Atom,nBas_Start,BName,iMin,nMin,nMin_per_Atom)
! Purpose: find the basis functions of the main basis that make up the
!          ANO-RCC-MB minimal basis, i.e. the leading nMB(l) contracted
!          functions of each shell l of each atom (ANO-type basis sets).
!          iMin(1:nMin) are their indices (in increasing order) and
!          nMin_per_Atom the number of them on each atom.

use Molcas, only: LenIn
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: nBas, nAtoms, nBas_per_Atom(nAtoms), nBas_Start(nAtoms)
character(len=LenIn+8), intent(in) :: BName(nBas)
integer(kind=iwp), intent(out) :: iMin(nBas), nMin, nMin_per_Atom(nAtoms)
integer(kind=iwp) :: iAt, iBas, iCntrc, iNuc, iStat, l, m, nMB(0:3), nNuc
logical(kind=iwp) :: Found
character(len=LenIn) :: Lbl
real(kind=wp), allocatable :: ZNuc(:)
character(len=LenIn), allocatable :: AtLbl(:)
character(len=*), parameter :: SecNam = 'Get_MinBas'

! Nuclear charges (atomic numbers) and labels of the atoms.
! ---------------------------------------------------------

call Get_iScalar('Unique atoms',nNuc)
call mma_allocate(ZNuc,nNuc,label='ZNuc')
call mma_allocate(AtLbl,nNuc,label='AtLbl')
call Get_dArray('Nuclear charge',ZNuc,nNuc)
call Get_cArray('Unique Atom Names',AtLbl,LenIn*nNuc)

! Select the minimal-basis functions.
! -----------------------------------

nMin = 0
do iAt=1,nAtoms
  nMin_per_Atom(iAt) = 0
  if (nBas_per_Atom(iAt) < 1) cycle
  Lbl = BName(nBas_Start(iAt))(1:LenIn)
  Found = .false.
  do iNuc=1,nNuc
    if (AtLbl(iNuc) == Lbl) then
      Found = .true.
      exit
    end if
  end do
  if (.not. Found) call SysAbendMsg(SecNam,'Atom label not found on runfile:',Lbl)
  call MinBas_ANO(nint(ZNuc(iNuc),kind=iwp),nMB)
  do iBas=nBas_Start(iAt),nBas_Start(iAt)+nBas_per_Atom(iAt)-1
    call Name_to_lm(BName(iBas)(LenIn+1:),l,m)
    if ((l < 0) .or. (l > 3)) cycle ! Cartesian or higher angular momentum
    if (nMB(l) == 0) cycle
    read(BName(iBas)(LenIn+1:LenIn+2),*,iostat=iStat) iCntrc
    if (iStat /= 0) then
      write(u6,*) SecNam,': cannot identify the shell of basis function ',BName(iBas)
      call SysAbendMsg(SecNam,'IAOs require a contracted all-electron ANO-type basis set','(e.g. ANO-RCC)')
    end if
    iCntrc = iCntrc-l
    if (iCntrc <= nMB(l)) then
      nMin = nMin+1
      iMin(nMin) = iBas
      nMin_per_Atom(iAt) = nMin_per_Atom(iAt)+1
    end if
  end do
  if (nMin_per_Atom(iAt) /= nMB(0)+3*nMB(1)+5*nMB(2)+7*nMB(3)) then
    write(u6,*) SecNam,': atom ',Lbl,' Z = ',nint(ZNuc(iNuc),kind=iwp)
    write(u6,*) '  minimal basis (s,p,d,f): ',nMB(:)
    write(u6,*) '  functions found        : ',nMin_per_Atom(iAt)
    call SysAbendMsg(SecNam,'Main basis does not contain the minimal basis','(use a spherical ANO-type basis, e.g. ANO-RCC)')
  end if
end do
call mma_deallocate(ZNuc)
call mma_deallocate(AtLbl)

end subroutine Get_MinBas
