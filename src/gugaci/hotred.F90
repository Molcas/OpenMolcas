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

subroutine hotred(nx,n,a,d,e,z)

use Index_Functions, only: nTri_Elem
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nx, n
real(kind=wp), intent(in) :: a(nTri_Elem(nx))
real(kind=wp), intent(out) :: d(nx), e(nx), z(nx,nx)
integer(kind=iwp) :: i, ij, ip, j, jn, k, l
real(kind=wp) :: f, g, h, hh

if (n <= 2) then
  select case (n)
    case default ! (1)
      d(1) = a(1)
      e(1) = Zero
      z(1,1) = One
    case (2)
      d(1) = a(1)
      d(2) = a(3)
      e(1) = Zero
      e(2) = a(2)
      z(1,1) = One
      z(2,2) = One
      z(1,2) = Zero
      z(2,1) = Zero
  end select
  return
end if

ij = 0
do i=1,n
  do j=1,i
    ij = ij+1
    z(i,j) = a(ij)
  end do
end do
do ip=2,n
  i = n-ip+2
  l = i-2
  f = z(i,i-1)
  g = Zero
  if (l /= 0) then
    do k=1,l
      g = g+z(i,k)*z(i,k)
    end do
  end if
  h = g+f*f
  if (g <= 1.0e-12_wp) then
    e(i) = f
    h = Zero
  else
    l = l+1
    g = sqrt(h)
    if (f >= Zero) g = -g
    e(i) = g
    h = h-f*g
    z(i,i-1) = f-g
    f = Zero
    do j=1,l
      z(j,i) = z(i,j)/h
      g = Zero
      do k=1,j
        g = g+z(j,k)*z(i,k)
      end do
      jn = j+1
      if (l >= jn) then
        do k=jn,l
          g = g+z(k,j)*z(i,k)
        end do
      end if
      e(j) = g/h
      f = f+g*z(j,i)
    end do
    hh = f/(h+h)
    do j=1,l
      f = z(i,j)
      g = e(j)-hh*f
      e(j) = g
      do k=1,j
        z(j,k) = z(j,k)-f*e(k)-g*z(i,k)
      end do
    end do
  end if
  d(i) = h
end do
d(1) = z(1,1)
z(1,1) = One
e(1) = Zero
do i=2,n
  l = i-1
  if (d(i) /= Zero) then
    do j=1,l
      g = Zero
      do k=1,l
        g = g+z(i,k)*z(k,j)
      end do
      do k=1,l
        z(k,j) = z(k,j)-g*z(k,i)
      end do
    end do
  end if
  d(i) = z(i,i)
  z(i,i) = One
  do j=1,l
    z(i,j) = Zero
    z(j,i) = Zero
  end do
end do

end subroutine hotred
