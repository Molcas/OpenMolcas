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
!           HIGH LEVEL WRITING SUBROUTINE
!----------------------------------------------------------------------!

subroutine write_magn(ANISO_FILE,nt,nh,nd,nss,zj,t,h,x,y,z,w,m,mav,energy,dbg)
! nt        :  number of temperature points
! nh        :  number of field points
! nd        :  number of directions of aplied field
! nss       :  number of spin-orbit states included in the Zeeman interaction
! zj        :  inter-molecular parameter zJ
! t         :  temperature points
! h         :  field points
! x, y, z, w:  Lebedev grid directions and weight
! m         :  magnetisation vector
! mav       :  average magnetisation vector
! energy    :  Zeeman energy states

use Constants, only: Ten
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: ANISO_FILE, nt, nh, nd, nss
real(kind=wp), intent(in) :: zj, t(nt), h(nh), x(nd), y(nd), z(nd), w(nd), m(nd,3,nh,nt), mav(nh,nt), energy(nd,nh,nss)
logical(kind=iwp), intent(in) :: dbg
integer(kind=iwp) :: i, id, ierr, ih, iss, it, l
character(len=500) :: line
real(kind=wp), parameter :: MINIMAL_REAL = tiny(MINIMAL_REAL)*Ten
character(len=*), parameter :: FMTI = '(20(I0,1x))', FMTR = '(5ES22.14)'
real(kind=wp), external :: dnrm2_

ierr = 0
if ((nt <= 0) .or. (nh <= 0) .or. (nd <= 0)) then
  call WarningMessage(1,'write_magn :: nothing to write. Array size = 0.')
  return
end if
if (dnrm2_(nt,t,1) <= MINIMAL_REAL) call WarningMessage(1,'write_magn :: all array T elements are zero = 0.')
if (dnrm2_(nh,h,1) <= MINIMAL_REAL) call WarningMessage(1,'write_magn :: all array H elements are zero = 0.')
if (dnrm2_(nd*3*nt*nh,m,1) <= MINIMAL_REAL) call WarningMessage(1,'write_magn :: all array M elements are zero = 0.')
if (dnrm2_(nt*nh,mav,1) <= MINIMAL_REAL) call WarningMessage(1,'write_magn :: all array MAV elements are zero = 0.')
if (dnrm2_(nd*nh*nss,energy,1) <= MINIMAL_REAL) call WarningMessage(1,'write_magn :: all array energy elements are zero = 0.')
if ((dnrm2_(nd,x,1) <= MINIMAL_REAL) .or. (dnrm2_(nd,y,1) <= MINIMAL_REAL) .or. &
    (dnrm2_(nd,z,1) <= MINIMAL_REAL) .or. (dnrm2_(nd,w,1) <= MINIMAL_REAL)) &
  call WarningMessage(1,'write_magn :: all array of X,Y,X,W elements are zero = 0.')

rewind(ANISO_FILE)
call file_advance_to_string(ANISO_FILE,'$magnetisation',line,ierr,dbg)

! if key is found, THEN rewrite the data
if (ierr /= 0) then
  write(ANISO_FILE,'(A)',iostat=ierr)
  write(ANISO_FILE,'(A)',iostat=ierr) '$magnetisation'
end if

write(ANISO_FILE,FMTI,iostat=ierr) nt,nh,nd,nss
write(ANISO_FILE,FMTR,iostat=ierr) zJ
write(ANISO_FILE,FMTR,iostat=ierr) (T(i),i=1,nt)
if (ierr /= 0) call WarningMessage(2,'write_magn :: Something went wrong writing the T array.')
! Magnetic field points
write(ANISO_FILE,FMTR,iostat=ierr) (H(i),i=1,nh)
if (ierr /= 0) call WarningMessage(2,'write_magn :: Something went wrong writing the H array.')
! Lebedev grid data (X, Y, Z, W)
write(ANISO_FILE,FMTR,iostat=ierr) (X(i),i=1,nd)
if (ierr /= 0) call WarningMessage(2,'write_magn :: Something went wrong writing the Lebedev grid X rray.')
write(ANISO_FILE,FMTR,iostat=ierr) (Y(i),i=1,nd)
if (ierr /= 0) call WarningMessage(2,'write_magn :: Something went wrong writing the Lebedev grid Y array.')
write(ANISO_FILE,FMTR,iostat=ierr) (Z(i),i=1,nd)
if (ierr /= 0) call WarningMessage(2,'write_magn :: Something went wrong writing the Lebedev grid Z array.')
write(ANISO_FILE,FMTR,iostat=ierr) (W(i),i=1,nd)
if (ierr /= 0) call WarningMessage(2,'write_magn :: Something went wrong writing the Lebedev grid W array.')
call xFlush(ANISO_FILE)
! Zeeman energy
do id=1,nd
  do ih=1,nh
    write(ANISO_FILE,FMTR,iostat=ierr) (energy(id,ih,iss),iss=1,nss)
    if (ierr /= 0) call WarningMessage(2,'write_magn :: Something went wrong writing the Zeeman energy data.')
  end do
end do
call xFlush(ANISO_FILE)
! magnetisation vector data
do id=1,nd
  do l=1,3
    do ih=1,nh
      write(ANISO_FILE,FMTR,iostat=ierr) (m(id,l,ih,it),it=1,nt)
      if (ierr /= 0) call WarningMessage(2,'write_magn :: Something went wrong writing the M data.')
    end do
  end do
end do
call xFlush(ANISO_FILE)
do ih=1,nh
  write(ANISO_FILE,FMTR,iostat=ierr) (mav(ih,it),it=1,nt)
  if (ierr /= 0) call WarningMessage(2,'write_magn :: Something went wrong writing the average M data.')
end do
write(ANISO_FILE,*,iostat=ierr)
call xFlush(ANISO_FILE)
if (dbg) call xFlush(u6)

end subroutine write_magn
