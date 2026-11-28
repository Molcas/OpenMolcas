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

module fake_ga

use Data_Structures, only: Alloc1DArray_Type
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
private

! Size of the handle table, i.e. the largest number of arrays alive at the same time (one slot costs one array
! descriptor, no data memory). The bound comes from CASPT2: the in-core case-H arrays of the Schur-complement
! solver (Sigma_Passes, Schur_Solver), all alive during a sigma sweep, are at most 2 copies x 2 cases (BJAI+, BJAI-)
! x 8 irreps; Max_Work_Handles is the headroom for the work arrays alive at the same time (sigma passes, RHS).
integer(kind=iwp), parameter :: Max_H_Handles = 2*2*8, Max_Work_Handles = 8, max_ga_arrays = Max_H_Handles+Max_Work_Handles

integer(kind=iwp) :: iga_arrays = 0
real(kind=wp) :: DBL_MB(2)
type(Alloc1DArray_Type) :: GA_arrays(max_ga_arrays)

public :: GA_arrays, Allocate_GA_Array, Deallocate_GA_Array, DBL_MB

contains

function Allocate_GA_Array(nSize,Label) result(lg_A)

  integer(kind=iwp) :: lg_A
  integer(kind=iwp), intent(in) :: nSize
  character(len=*), intent(in) :: Label
  integer(kind=iwp) :: i
  character(len=160) :: Line

  lg_A = 0
  do i=1,max_ga_arrays
    if (.not. allocated(GA_arrays(i)%A)) exit
  end do
  if (i <= max_ga_arrays) then
    iga_arrays = iga_arrays+1
    call mma_allocate(GA_arrays(i)%A,nSize,Label=Label)
    lg_A = i
    GA_Arrays(lg_A)%A(:) = Zero
  else
    write(Line,'(a,i0,a,a)') 'all ',max_ga_arrays,' array handles are in use (fake_GA), cannot allocate ',trim(Label)
    call SysAbendMsg('Allocate_GA_Array',trim(Line),' ')
  end if

end function Allocate_GA_Array

subroutine Deallocate_GA_Array(lg_A)

  integer(kind=iwp), intent(inout) :: lg_A

  call mma_deallocate(GA_Arrays(lg_A)%A)
  iga_arrays = iga_arrays-1
  lg_A = 0

end subroutine Deallocate_GA_Array

end module fake_ga
