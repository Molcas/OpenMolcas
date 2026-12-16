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

subroutine qlcm(nx,n,d,e,z)

use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: nx, n
real(kind=wp), intent(inout) :: d(nx), e(nx), z(nx,nx)
integer(kind=iwp) :: i, j, k, kk, l, ll, m, mm
real(kind=wp) :: b, c, f, g, h, p, pp, r, s

do i=2,n
  e(i-1) = e(i)
end do
e(n) = Zero
b = Zero
f = Zero
do l=1,n
  j = 0
  h = 1.0e-12_wp*(abs(d(l))+abs(e(l)))
  if (b < h) b = h
  do m=l,n
    if (abs(e(m)) <= b) exit
  end do
  if (m /= l) then
    do
      if (j == nx+1) then
        write(u6,250)
#       ifndef MOLPRO
        call abend()
#       endif
        !call abend()
      end if
      j = j+1
      g = d(l)
      p = (d(l+1)-g)/(2*e(l))
      r = sqrt(p*p+One)
      if (p < Zero) then
        pp = p-r
      else
        pp = p+r
      end if
      d(l) = e(l)/pp
      h = g-d(l)
      if (l /= n) then
        ll = l+1
        do i=ll,n
          d(i) = d(i)-h
        end do
      end if
      f = f+h
      p = d(m)
      c = One
      s = Zero
      mm = m-1
      do kk=l,mm
        i = mm+l-kk
        g = c*e(i)
        h = c*p
        if (abs(p) < abs(e(i))) then
          c = p/e(i)
          r = sqrt(c*c+One)
          e(i+1) = s*e(i)*r
          s = One/r
          c = c/r
        else
          c = e(i)/p
          r = sqrt(c*c+One)
          e(i+1) = s*p*r
          s = c/r
          c = One/r
        end if
        p = c*d(i)-s*g
        d(i+1) = h+s*(c*g+s*d(i))
        do k=1,n
          h = z(k,i+1)
          z(k,i+1) = s*z(k,i)+c*h
          z(k,i) = c*z(k,i)-s*h
        end do
      end do
      e(l) = s*p
      d(l) = c*p
      if (abs(e(l)) <= b) exit
    end do
  end if
  d(l) = d(l)+f
end do
do i=1,n
  k = i
  p = d(i)
  l = i+1
  if (l <= n) then
    do j=l,n
      if (d(j) >= p) cycle
      k = j
      p = d(j)
    end do
  end if
  if (k == i) cycle
  d(k) = d(i)
  d(i) = p
  do j=1,n
    p = z(j,i)
    z(j,i) = z(j,k)
    z(j,k) = p
  end do
end do

250 format(1x///5x,'***the subroutine qlcm is fail, so this computation must stop***')

end subroutine qlcm
