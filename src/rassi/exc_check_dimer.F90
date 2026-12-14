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
! Copyright (C) 2026, Andy Kaiser                                      *
!***********************************************************************

subroutine Exc_Check_Dimer(DimerRun)
! Monomer RASSI with MONA/MONB: check that the dimer runfile DimerRun
! (the dimer run just before this monomer) fits to the monomer.
!
! 1. The dimer run must have this monomer as ghost: MONA after bsse=1,
!    MONB after bsse=2 (A is the first xyz file of the dimer runs).
!    Which monomer is calculated first is free.
! 2. The atoms of the monomer, in the order used by SEWARD (with
!    symmetry: unique atoms and their images), must be the first (A) or
!    the last (B) atoms of the dimer, with the same coordinates up to a
!    common translation (a monomer with symmetry has to be placed at the
!    origin). The monomer basis functions are mapped onto the dimer basis
!    by their position only, so a different atom order (e.g. reordered by
!    SEWARD in a run with symmetry) or a rotated monomer gives wrong
!    results; a translation does not change the AO coefficients.
!
! Called with the monomer runfile active; the dimer runfile is without
! symmetry.

use frenkel_global_vars, only: iTyp
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Angstrom, Zero
use Definitions, only: wp, iwp, u6

implicit none
character(len=*), intent(in) :: DimerRun
integer(kind=iwp) :: i, iBsse, iOff, nAtD, nAtM
real(kind=wp) :: Dev, Shift(3)
logical(kind=iwp) :: Found
real(kind=wp), allocatable :: CD(:,:), CM(:,:)
real(kind=wp), parameter :: Thr = 1.0e-6_wp

! monomer: all atoms in the SEWARD order
call Get_nAtoms_All(nAtM)
call mma_allocate(CM,3,nAtM,Label='CoordMon')
call Get_Coord_All(CM,nAtM)

! dimer (no symmetry: the unique atoms are all atoms)
call NameRun(DimerRun)
iBsse = 0
call Qpg_iScalar('nBsse',Found)
if (Found) call Get_iScalar('nBsse',iBsse)
call Get_iScalar('Unique atoms',nAtD)
call mma_allocate(CD,3,nAtD,Label='CoordDim')
call Get_dArray('Unique Coordinates',CD,3*nAtD)
call NameRun('#Pop')

if (iBsse /= iTyp) then
  write(u6,*) ' RASSI: the dimer runfile '//trim(DimerRun)//' has bsse =',iBsse
  if (iTyp == 1) then
    write(u6,*) ' MONA needs the dimer run with bsse=1 (monomer A as ghost) just before it.'
  else
    write(u6,*) ' MONB needs the dimer run with bsse=2 (monomer B as ghost) just before it.'
  end if
  call Quit_OnUserError()
end if

if (nAtD < nAtM) then
  write(u6,*) ' RASSI: the monomer has more atoms than the dimer in '//trim(DimerRun)//':',nAtM,nAtD
  call Quit_OnUserError()
end if
if (iTyp == 1) then
  iOff = 0
else
  iOff = nAtD-nAtM
end if
! common translation monomer -> dimer (difference of the centroids)
do i=1,3
  Shift(i) = sum(CD(i,iOff+1:iOff+nAtM)-CM(i,:))/real(nAtM,kind=wp)
end do
Dev = Zero
do i=1,nAtM
  Dev = max(Dev,maxval(abs(CM(:,i)+Shift(:)-CD(:,iOff+i))))
end do

if (Dev > Thr) then
  write(u6,*)
  write(u6,*) ' RASSI: the atoms of the monomer do not match the dimer run '//trim(DimerRun)//'.'
  write(u6,*) ' The xyz files of the monomer and of the dimer runs must contain the atoms'
  write(u6,*) ' in the order used by SEWARD in the monomer run (with symmetry SEWARD may'
  write(u6,*) ' reorder them, see its list of Cartesian coordinates), with the same'
  write(u6,*) ' coordinates up to a translation (no rotation, keyword NoMove).'
  write(u6,*) ' Monomer A: first atoms, B: last atoms of the dimer.'
  write(u6,'(1X,A,3F12.6,A)') ' Translation monomer -> dimer: ',Shift(:)*Angstrom,' angstrom'
  write(u6,'(1X,A,ES10.3,A)') ' Largest deviation after the translation: ',Dev,' bohr'
  write(u6,*)
  write(u6,'(1X,A)') ' Atom      monomer (SEWARD order) / angstrom            dimer / angstrom'
  do i=1,nAtM
    write(u6,'(1X,I5,2(3X,3F12.6))') i,CM(:,i)*Angstrom,CD(:,iOff+i)*Angstrom
  end do
  call Quit_OnUserError()
end if

call mma_deallocate(CM)
call mma_deallocate(CD)

end subroutine Exc_Check_Dimer
