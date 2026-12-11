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

module fmm_boundary

use fmm_global_paras, only: fmm_planes, raw_mm_paras, scheme_paras
use fmm_utils, only: fmm_quit
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
private

public :: fmm_opt_near_field

contains

!-------------------------------------------------------------------------------

subroutine verify_planes(grid,planes)

  type(raw_mm_paras), intent(in) :: grid(:)
  type(fmm_planes), intent(inout) :: planes
  integer(kind=iwp) :: i
  real(kind=wp), parameter :: THR = 1.0e-15_wp

  do i=1,size(grid,kind=iwp)
    if ((abs(grid(i)%cntr(1)-planes%xmin) > THR) .and. (abs(grid(i)%cntr(1)-planes%xmax) > THR) .and. &
        (abs(grid(i)%cntr(2)-planes%ymin) > THR) .and. (abs(grid(i)%cntr(2)-planes%ymax) > THR) .and. &
        (abs(grid(i)%cntr(3)-planes%zmin) > THR) .and. (abs(grid(i)%cntr(3)-planes%zmax) > THR)) &
      call fmm_quit('boundary planes not // to coordinate axes!')
  end do

end subroutine verify_planes

!-------------------------------------------------------------------------------

subroutine get_boundary_planes(grid,planes)

  type(raw_mm_paras), intent(in) :: grid(:)
  type(fmm_planes), intent(inout) :: planes
  integer(kind=iwp) :: i

  planes%xmin = Zero
  planes%xmax = Zero
  planes%ymin = Zero
  planes%ymax = Zero
  planes%zmin = Zero
  planes%zmax = Zero
  do i=1,size(grid,kind=iwp)
    planes%xmin = min(planes%xmin,grid(i)%cntr(1))
    planes%xmax = max(planes%xmax,grid(i)%cntr(1))
    planes%ymin = min(planes%ymin,grid(i)%cntr(2))
    planes%ymax = max(planes%ymax,grid(i)%cntr(2))
    planes%zmin = min(planes%zmin,grid(i)%cntr(3))
    planes%zmax = max(planes%zmax,grid(i)%cntr(3))
  end do

end subroutine get_boundary_planes

!-------------------------------------------------------------------------------

subroutine get_closest_approach(RHS,planes,gap)

  type(raw_mm_paras), intent(in) :: RHS(:)
  type(fmm_planes), intent(in) :: planes
  real(kind=wp), intent(out) :: gap
  integer(kind=iwp) :: i

  gap = 1.0e10_wp
  do i=1,size(RHS,kind=iwp)
    gap = min(gap,abs(RHS(i)%cntr(1)-planes%xmin))
    gap = min(gap,abs(RHS(i)%cntr(1)-planes%xmax))
    gap = min(gap,abs(RHS(i)%cntr(2)-planes%ymin))
    gap = min(gap,abs(RHS(i)%cntr(2)-planes%ymax))
    gap = min(gap,abs(RHS(i)%cntr(3)-planes%zmin))
    gap = min(gap,abs(RHS(i)%cntr(3)-planes%zmax))
  end do

end subroutine get_closest_approach

!-------------------------------------------------------------------------------

subroutine fmm_opt_near_field(scheme,LHS,RHS)

  use fmm_box_utils, only: fmm_branch, fmm_deepest_level, fmm_grain

  type(scheme_paras), intent(inout) :: scheme
  type(raw_mm_paras), intent(in) :: LHS(:), RHS(:)
  integer(kind=iwp) :: branch
  real(kind=wp) :: dummy, gap, grain
  type(fmm_planes) :: planes

  ! We have only considered branch-free algorithm
  if (.not. scheme%branch_free) return

  call get_boundary_planes(LHS,planes)
  call verify_planes(LHS,planes)
  call get_closest_approach(RHS,planes,gap)
  write(u6,'(a,es15.7)') ' Minimum distance to boundary =',gap

  if (gap < scheme%extent_min) call fmm_quit('conflict between branch-free radius and boundary gap!')

  grain = fmm_grain(scheme,fmm_deepest_level(scheme))
  branch = fmm_branch(dummy,One/grain)

  ! we choose this condition to skip the NF conservatively
  if (gap > (branch+2)*grain) then
    write(u6,*) 'There are no near-field interactions!'
    scheme%include_near_field = .false.
  end if

end subroutine fmm_opt_near_field

!-------------------------------------------------------------------------------

end module fmm_boundary
