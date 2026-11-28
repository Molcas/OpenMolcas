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
! Copyright (C) 2013,2014, Ignacio Fdez. Galvan                        *
!***********************************************************************
!  find_lambda
!
!> @brief
!>   Find one root of a 4th degree polynomial.
!> @author Ignacio Fdez. Galv&aacute;n
!>
!> @details
!> Find one real root of a 4th degree polynomial using the Newton--Raphson method.
!> On input, the variable \p r contains the initial guess for the root.
!>
!> @param[in]     P The polynomial coefficients
!> @param[in,out] r The found root (initial guess on input)
!***********************************************************************

subroutine find_lambda(P,r)

use Constants, only: Zero, Two, Ten
use Definitions, only: wp, iwp

implicit none
real(kind=wp), intent(in) :: P(5)
real(kind=wp), intent(inout) :: r
integer(kind=iwp) :: j, loop
real(kind=wp) :: df, f, r_old, thrr
integer(kind=iwp), parameter :: mxloop = 100
real(kind=wp), parameter :: thr = 1.0e-11_wp

r_old = max(Two*r,Ten)
! Find the root with the Newton-Raphson method, starting from the initial value
loop = 0
thrr = thr*r
do while ((abs(r-r_old) > thrr) .and. (loop < mxloop))
  r_old = r
  ! Compute the values of the polynomial (f) and its derivative (df)
  ! at the current value of r
  f = P(5)
  df = Zero
  do j=4,1,-1
    df = df*r+f
    f = f*r+P(j)
  end do
  ! Update the value of r from the values of f and df
  ! (special case if the derivative is zero)
  if (abs(df) < thrr) then
    if (abs(f) < thr) then
      r_old = r
    else
      ! If the df is zero and r is not a root, we are in trouble,
      ! just move the point a tad
      r = r-sign(Two*thrr,f)
    end if
  else
    r = r-f/df
  end if
  thrr = thr*r
  ! Increase count to avoid neverending loop
  loop = loop+1
end do

end subroutine find_lambda
