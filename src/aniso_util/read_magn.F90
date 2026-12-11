!************************************************************************
!* This file is part of OpenMolcas.                                     *
!*                                                                      *
!* OpenMolcas is free software; you can redistribute it and/or modify   *
!* it under the terms of the GNU Lesser General Public License, v. 2.1. *
!* OpenMolcas is distributed in the hope that it will be useful, but it *
!* is provided "as is" and without any express or implied warranties.   *
!* For more details see the full text of the license in the file        *
!* LICENSE or in <http://www.gnu.org/licenses/>.                        *
!************************************************************************

!----------------------------------------------------------------------!
!           HIGH LEVEL READING SUBROUTINE
!----------------------------------------------------------------------!

subroutine read_magn(DATA_FILE,nt,nh,nd,nss,zj,t,h,x,y,z,w,m,mav,energy,dbg)
! nt        :  number of temperature points
! nh        :  number of field points
! nd        :  number of directions of aplied field
! nss       :  number of spin-orbit states
! zj        :  inter-molecular parameter zJ
! t         :  temperature points
! h         :  field points
! x, y, z, w:  Lebedev grid directions and weight
! m         :  magnetisation vector
! mav       :  average magnetisation vector
! energy    :  Zeeman energy states

use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: DATA_FILE, nt, nh, nd, nss
real(kind=wp), intent(out) :: zj, t(nt), h(nh), x(nd), y(nd), z(nd), w(nd), m(nd,3,nt,nh), mav(nt,nh), energy(nd,nh,nss)
logical(kind=iwp), intent(in) :: dbg
integer(kind=iwp) :: i, id, ierr, ih, iss, it, l
character(len=500) :: line

ierr = 0
if ((nt <= 0) .or. (nh <= 0) .or. (nd <= 0) .or. (nss <= 0)) then
  call WarningMessage(1,'read_magn :: nothing to read. Array size = 0.')
  return
end if

rewind(DATA_FILE)
call file_advance_to_string(DATA_FILE,'$magnetisation',line,ierr,dbg)

read(DATA_FILE,*,iostat=ierr) it,ih,id,iss
if (it /= nt) call WarningMessage(1,'read_magn :: nt read from DATA_FILE is not the same as the parameter used to CALL '// &
                                  'this function.')
if (ih /= nh) call WarningMessage(1,'read_magn :: nh read from DATA_FILE is not the same as the parameter used to CALL '// &
                                  'this function.')
if (id /= nd) call WarningMessage(1,'read_magn :: nd read from DATA_FILE is not the same as the parameter used to CALL '// &
                                  'this function.')
if (iss /= nss) call WarningMessage(1,'read_magn :: nss read from DATA_FILE is not the same as the parameter used to CALL '// &
                                    'this function.')
zJ = Zero
T(:) = Zero
H(:) = Zero
X(:) = Zero
Y(:) = Zero
Z(:) = Zero
W(:) = Zero
energy(:,:,:) = Zero
m(:,:,:,:) = Zero
mav(:,:) = Zero
read(DATA_FILE,*,iostat=ierr) zJ
read(DATA_FILE,*,iostat=ierr) (T(i),i=1,nt)
if (ierr /= 0) call WarningMessage(2,'read_magn :: Something went wrong reading the T array.')
! Magnetic field points
read(DATA_FILE,*,iostat=ierr) (H(i),i=1,nh)
if (ierr /= 0) call WarningMessage(2,'read_magn :: Something went wrong reading the H array.')
! Lebedev grid data (X, Y, Z, W)
read(DATA_FILE,*,iostat=ierr) (X(i),i=1,nd)
if (ierr /= 0) call WarningMessage(2,'read_magn :: Something went wrong reading the Lebedev grid X rray.')
read(DATA_FILE,*,iostat=ierr) (Y(i),i=1,nd)
if (ierr /= 0) call WarningMessage(2,'read_magn :: Something went wrong reading the Lebedev grid Y array.')
read(DATA_FILE,*,iostat=ierr) (Z(i),i=1,nd)
if (ierr /= 0) call WarningMessage(2,'read_magn :: Something went wrong reading the Lebedev grid Z array.')
read(DATA_FILE,*,iostat=ierr) (W(i),i=1,nd)
if (ierr /= 0) call WarningMessage(2,'read_magn :: Something went wrong reading the Lebedev grid W array.')
! Zeeman energy
do id=1,nd
  do ih=1,nh
    read(DATA_FILE,*,iostat=ierr) (energy(ih,id,iss),iss=1,nss)
    if (ierr /= 0) call WarningMessage(2,'read_magn :: Something went wrong reading the Zeeman energy data.')
  end do
end do
! magnetisation vector data
do id=1,nd
  do l=1,3
    do ih=1,nh
      read(DATA_FILE,*,iostat=ierr) (m(id,l,ih,it),it=1,nt)
      if (ierr /= 0) call WarningMessage(2,'read_magn :: Something went wrong reading the M data.')
    end do
  end do
end do
do ih=1,nh
  read(DATA_FILE,*,iostat=ierr) (mav(ih,it),it=1,nt)
  if (ierr /= 0) call WarningMessage(2,'read_magn :: Something went wrong reading the average M data.')
end do
if (dbg) call xFlush(u6)

end subroutine read_magn
