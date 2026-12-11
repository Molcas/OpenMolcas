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
! Copyright (C) 2019, Oskar Weser                                      *
!***********************************************************************

module fortran_strings

use, intrinsic :: iso_c_binding, only: c_f_pointer, c_ptr
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp, MOLCAS_C_INT

implicit none
private

public :: char_array, count_char, Cptr_to_str, Destroy_StringWrapper_Array, operator(.in.), split, str, StringWrapper_t, to_lower, &
          to_upper

! This type exists to have an array of string pointers
! and to allow unequally sized strings.
! NOTE: Due to old compilers this had to be
! character, dimension(:), allocatable
! if possible change it to
! character(len=:), allocatable
type :: StringWrapper_t
  character, allocatable :: str(:)
end type

!>  @brief
!>    Convert to Fortran string
!>
!>  @author Oskar Weser
!>
!>  @details
!>  It is a generic procedure that accepts Fortran integer,
!>  Fortran real, and Fortran arrays with single character elements.
!>
!>  @param[in] A Fortran integer or real, or character array.
interface str
  module procedure :: I_to_str, R_to_str, character_array_to_str
end interface

interface
  pure function strlen_c(c_string) bind(C,name='strlen_wrapper')
    import :: c_ptr, MOLCAS_C_INT
    integer(kind=MOLCAS_C_INT) :: strlen_c
    type(c_ptr), intent(in) :: c_string
  end function strlen_c
end interface

interface operator(.in.)
  module procedure :: substr_in_str
end interface

character(len=*), parameter :: lowercase_chars = 'abcdefghijklmnopqrstuvwxyz', &
                               UPPERCASE_chars = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ'

! Private extensions to mma interfaces

interface mma_allocate
  module procedure :: sw_mma_allo_1D, sw_mma_allo_1D_lim
end interface
interface mma_deallocate
  module procedure :: sw_mma_free_1D
end interface

contains

pure function I_to_str(i) result(str)
  character(len=:), allocatable :: str
  integer(kind=iwp), intent(in) :: i
  character(len=range(i)+2) :: tmp
  write(tmp,'(I0)') I
  str = trim(tmp)
end function I_to_str

pure function R_to_str(x) result(str)
  character(len=:), allocatable :: str
  real(kind=wp), intent(in) :: x
  character(len=range(x)+2) :: tmp
  write(tmp,'(I0)') x
  str = trim(tmp)
end function R_to_str

pure function character_array_to_str(array) result(res)
  character(len=:), allocatable :: res
  character, intent(in) :: array(:)
  integer(kind=iwp) :: i, L

  L = size(array,kind=iwp)
  allocate(character(len=L) :: res)
  do i=1,L
    res(i:i) = array(i)
  end do
end function character_array_to_str

!> Convert C string pointer to Fortran string.
function Cptr_to_str(c_string) result(res)
  character(len=:), allocatable :: res
  type(c_ptr), intent(in) :: c_string
  integer(kind=iwp) :: i, L
  character, pointer :: string(:)
  L = int(strlen_c(c_string),kind=iwp)
  allocate(character(len=L) :: res)
  call c_f_pointer(c_string,string,[L])
  do i=1,L
    res(i:i) = string(i)
  end do
end function Cptr_to_str

!> Changes a string to upper case
pure function to_upper(in_str) result(string)
  character(len=*), intent(in) :: in_str
  character(len=len(in_str)) :: string
  integer(kind=iwp) :: i, ic, L

  L = len_trim(in_str,kind=iwp)
  do i=1,L
    ic = index(lowercase_chars,in_str(i:i),kind=iwp)
    if (ic > 0) then
      string(i:i) = UPPERCASE_chars(ic:ic)
    else
      string(i:i) = in_str(i:i)
    end if
  end do
  string(L+1:) = ' '
end function to_upper

!> Changes a string to lower case
pure function to_lower(in_str) result(string)
  character(len=*), intent(in) :: in_str
  character(len=len(in_str)) :: string
  integer(kind=iwp) :: i, ic, L

  L = len_trim(in_str,kind=iwp)
  do i=1,L
    ic = index(UPPERCASE_chars,in_str(i:i),kind=iwp)
    if (ic > 0) then
      string(i:i) = lowercase_chars(ic:ic)
    else
      string(i:i) = in_str(i:i)
    end if
  end do
  string(L+1:) = ' '
end function to_lower

pure function substr_in_str(substring,string)
  logical(kind=iwp) :: substr_in_str
  character(len=*), intent(in) :: substring, string
  substr_in_str = index(string,substring,kind=iwp) /= 0
end function substr_in_str

!> @brief
!> Split a string at delimiter.
subroutine split(string,delimiter,res)
  character(len=*), intent(in) :: string
  character, intent(in) :: delimiter
  type(StringWrapper_t), allocatable, intent(out) :: res(:)
  integer(kind=iwp) :: i, low, n

  call mma_allocate(res,count_char(string,delimiter)+1,Label='res')
# include "macros.fh"
  unused_proc(mma_allocate(res,[0,0]))

  ! NOTE: this function is unnecessarily complicated,
  ! because StringWrapper_t cannot have character(len=:), allocatable
  ! components. (Old compilers)

  low = 1
  n = 1
  do i=1,len(string,kind=iwp)
    if (string(i:i) == delimiter) then
      call mma_allocate(res(n)%str,i-low,Label='res%str')
      res(n)%str(:) = char_array(string(low:i-1))
      n = n+1
      low = i+1
    end if
  end do

  if (n == size(res,kind=iwp)) then
    call mma_allocate(res(n)%str,len(string(low:),kind=iwp),Label='res%str')
    res(n)%str(:) = char_array(string(low:))
  end if
end subroutine split

pure function char_array(string) result(res)
  character(len=*), intent(in) :: string
  character :: res(len(string))
  integer(kind=iwp) :: i
  do i=1,len(string,kind=iwp)
    res(i) = string(i:i)
  end do
end function char_array

!> @brief
!> Count the occurence of a character in a string.
pure function count_char(str,char) result(c)
  integer(kind=iwp) :: c
  character(len=*), intent(in) :: str
  character, intent(in) :: char
  integer(kind=iwp) :: i
  c = 0
  do i=1,len(str,kind=iwp)
    if (str(i:i) == char) c = c+1
  end do
end function count_char

subroutine Destroy_StringWrapper_Array(strwrp)
  type(StringWrapper_t), allocatable, intent(inout) :: strwrp(:)
  integer(kind=iwp) :: i
  do i=lbound(strwrp,1,kind=iwp),ubound(strwrp,1,kind=iwp)
    call mma_deallocate(strwrp(i)%str,safe='*')
  end do
  call mma_deallocate(strwrp)
end subroutine Destroy_StringWrapper_Array

! Define sw_mma_allo_1D, sw_mma_allo_1D_lim, sw_mma_free_1D

! (using _NO_GARBLE_ because all members are allocatable)
#define _TYPE_ type(StringWrapper_t)
#  define _NO_GARBLE_
#  define _SUBR_NAME_ sw_mma
#  define _DIMENSIONS_ 1
#  define _DEF_LABEL_ 'sw_mma'
#  include "mma_allo_template.fh"
#  undef _SUBR_NAME_
#  undef _DIMENSIONS_
#  undef _DEF_LABEL_
#undef _TYPE_

end module fortran_strings
