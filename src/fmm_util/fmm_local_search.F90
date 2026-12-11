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

module fmm_local_search

use fmm_global_paras, only: box_mm_data, box_mm_paras, DO_FMM, gen_mm_paras, id_list, id_node, LHS_box_RHS_box, LHS_raw_RHS_raw, &
                            mma_allocate, mma_deallocate, scheme_paras, TOP_LEVEL
use fmm_box_utils, only: fmm_deepest_level, fmm_parent_box, fmm_RFF_boxes, fmm_same_box
use fmm_utils, only: fmm_quit
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: iwp

implicit none
private

type fmm_local_map
  type(id_list), pointer :: box_list(:) => null()
end type fmm_local_map

type(fmm_local_map), allocatable :: map_at_level(:)
integer(kind=iwp) :: deepest_level

public :: fmm_free_local_search, fmm_get_local_paras, fmm_init_local_search

! Private extensions to mma interfaces

interface mma_allocate
  module procedure :: lm_mma_allo_1D, lm_mma_allo_1D_lim
end interface
interface mma_deallocate
  module procedure :: lm_mma_free_1D
end interface

contains

!-------------------------------------------------------------------------------

subroutine fmm_init_local_search(scheme)

  use fmm_box_builder, only: fmm_get_box_paras_at_level

  type(scheme_paras), intent(in) :: scheme
  integer(kind=iwp) :: j, level
  type(box_mm_paras), pointer :: ptr(:)
  type(fmm_local_map), allocatable :: RHS_map(:)
  type(box_mm_data), allocatable :: mm_paras(:)

  if (.not. scheme%branch_free) call fmm_quit('local search module may not work with CFMM!')
  if (.not. (scheme%algorithm == DO_FMM)) call fmm_quit('local search module is only for FMM algorithm')

  deepest_level = fmm_deepest_level(scheme)
  nullify(ptr)
  call mma_allocate(mm_paras,deepest_level,Label='mm_paras')
  call mma_allocate(RHS_map,deepest_level,Label='RHS_map')

  ! Get multipole moment box information over whole hierarchy
  do level=TOP_LEVEL,deepest_level
    nullify(RHS_map(level)%box_list)
    nullify(mm_paras(level)%LHS_paras)
    nullify(mm_paras(level)%RHS_paras)
    nullify(mm_paras(level)%qlm_T)
    nullify(mm_paras(level)%qlm_W)
    call fmm_get_box_paras_at_level(level,scheme,ptr,'LHS')
    mm_paras(level)%LHS_paras => ptr
    call fmm_get_box_paras_at_level(level,scheme,ptr,'RHS')
    mm_paras(level)%RHS_paras => ptr
  end do

  ! Build parent:child map of RHS parameters and use it to make
  ! local interaction map of LHS-RHS pairs
  call fmm_init_local_map(mm_paras)
  call fmm_build_RHS_map(mm_paras,RHS_map)
  call fmm_build_local_map(mm_paras,RHS_map)

  ! Deallocations
  do level=TOP_LEVEL,deepest_level
    if (associated(RHS_map(level)%box_list)) then
      do j=1,size(RHS_map(level)%box_list,kind=iwp)
        call free_linked_list(RHS_map(level)%box_list(j)%head)
      end do
      deallocate(RHS_map(level)%box_list)
    end if
    nullify(RHS_map(level)%box_list)
    nullify(mm_paras(level)%LHS_paras)
    nullify(mm_paras(level)%RHS_paras)
  end do
  call mma_deallocate(mm_paras)
  call mma_deallocate(RHS_map)

end subroutine fmm_init_local_search

!-------------------------------------------------------------------------------

subroutine fmm_init_local_map(mm_paras)

  type(box_mm_data), intent(in) :: mm_paras(:)
  integer(kind=iwp) :: i, j, ndim

  call mma_allocate(map_at_level,deepest_level,Label='map_at_level')

  do i=TOP_LEVEL,deepest_level
    ndim = size(mm_paras(i)%LHS_paras,kind=iwp)
    nullify(map_at_level(i)%box_list)
    allocate(map_at_level(i)%box_list(ndim))
    do j=1,ndim
      nullify(map_at_level(i)%box_list(j)%head)
      map_at_level(i)%box_list(j)%occ = 0
    end do
  end do

# include "macros.fh"
  unused_proc(mma_allocate(map_at_level,[0,0]))

end subroutine fmm_init_local_map

!-------------------------------------------------------------------------------

subroutine fmm_free_local_search()

  integer(kind=iwp) :: i, j, ndim

  if (deepest_level == TOP_LEVEL) return

  do i=TOP_LEVEL,deepest_level
    if (associated(map_at_level(i)%box_list)) then
      ndim = size(map_at_level(i)%box_list,kind=iwp)
      do j=1,ndim
        call free_linked_list(map_at_level(i)%box_list(j)%head)
      end do
      deallocate(map_at_level(i)%box_list)
    end if
    nullify(map_at_level(i)%box_list)
  end do

  call mma_deallocate(map_at_level,safe='*')

end subroutine fmm_free_local_search

!-------------------------------------------------------------------------------

recursive subroutine free_linked_list(occ_node)

  type(id_node), pointer, intent(inout) :: occ_node

  if (.not. associated(occ_node)) return

  ! traverse linked-list freeing from bottom up recursively
  if (associated(occ_node%next)) then
    call free_linked_list(occ_node%next)
    if (associated(occ_node)) deallocate(occ_node)
    nullify(occ_node)
  end if
  if (associated(occ_node)) deallocate(occ_node)
  nullify(occ_node)

end subroutine free_linked_list

!-------------------------------------------------------------------------------
! For each box, a list of the children boxes is generated.
! Box occupancy is only computed for levels _above_ the deepest
! level since deepest level occupancy corresponds to raw moments,
! not boxed moments, which is done separately.

subroutine fmm_build_RHS_map(mm_paras,RHS_map)

  type(box_mm_data), intent(in) :: mm_paras(:)
  type(fmm_local_map), intent(out) :: RHS_map(:)
  integer(kind=iwp) :: i, id, level, ndim
  type(box_mm_paras) :: box

  do level=deepest_level-1,TOP_LEVEL,-1

    ndim = size(mm_paras(level)%RHS_paras,kind=iwp)
    allocate(RHS_map(level)%box_list(ndim))

    ! Initialise
    do i=1,ndim
      nullify(RHS_map(level)%box_list(i)%head)
      RHS_map(level)%box_list(i)%occ = 0
    end do

    ! We drive the loop over the child box level
    do i=1,size(mm_paras(level+1)%RHS_paras,kind=iwp)
      ! 'map_up' indexes moments but, if in sync, then also the para set
      id = mm_paras(level+1)%RHS_paras(i)%map_up
      box%box(:) = fmm_parent_box(mm_paras(level+1)%RHS_paras(i)%box)
      box%level = level
      ! 'id' should point to RHS parent box parameters
      if (.not. fmm_same_box(mm_paras(level)%RHS_paras(id),box)) call fmm_quit('RHS paras map-up to parent broken')
      ! Append item to linked list
      call fmm_add_item(RHS_map(level)%box_list(id),i)
    end do

  end do

end subroutine fmm_build_RHS_map

!-------------------------------------------------------------------------------

subroutine fmm_add_item(box_map,raw_id)

  type(id_list), intent(inout) :: box_map
  integer(kind=iwp), intent(in) :: raw_id
  type(id_node), pointer :: new_node

  if (box_map%occ == 0) then
    ! Start new linked list for these boxes
    box_map%occ = 1
    allocate(box_map%head)
    box_map%head%id = raw_id
    nullify(box_map%head%next)
    return
  end if

  box_map%occ = box_map%occ+1

  allocate(new_node)
  new_node%id = raw_id
  if (associated(box_map%head%next)) then
    ! More than one entry in list (including head)
    ! so point new_node to old second entry
    new_node%next => box_map%head%next
    ! Point head to new_node
    nullify(box_map%head%next)
    box_map%head%next => new_node
  else
    ! Only head so far; make new_node our second entry
    box_map%head%next => new_node
    nullify(new_node%next)   ! end of list
  end if

end subroutine fmm_add_item

!-------------------------------------------------------------------------------
! Here we generate a list for each LHS box of all
! the RHS boxes spatially local to the LHS box.
! For now 'local' includes all the parent's near-field boxes.

subroutine fmm_build_local_map(mm_paras,RHS_map)

  type(box_mm_data), intent(in) :: mm_paras(:)
  type(fmm_local_map), intent(in) :: RHS_map(:)
  integer(kind=iwp) :: i, id, j, lev
  type(box_mm_paras) :: LHS_box, RHS_box
  type(id_node), pointer :: LHS_ptr, RHS_ptr

  lev = TOP_LEVEL
  do i=1,size(mm_paras(lev)%LHS_paras,kind=iwp)
    do j=1,size(mm_paras(lev)%RHS_paras,kind=iwp)
      LHS_box = mm_paras(lev)%LHS_paras(i)
      RHS_box = mm_paras(lev)%RHS_paras(j)
      if (.not. fmm_RFF_boxes(LHS_box,RHS_box)) call fmm_add_item(map_at_level(lev)%box_list(i),j)
    end do
  end do

  do lev=TOP_LEVEL+1,deepest_level
    do i=1,size(mm_paras(lev)%LHS_paras,kind=iwp)

      ! 'map_up' indexes moments but, if in sync, then also the para set
      id = mm_paras(lev)%LHS_paras(i)%map_up
      LHS_box%box(:) = fmm_parent_box(mm_paras(lev)%LHS_paras(i)%box)
      LHS_box%level = lev-1
      ! 'id' should point to LHS parent box parameters
      if (.not. fmm_same_box(mm_paras(lev-1)%LHS_paras(id),LHS_box)) call fmm_quit('LHS paras map-up to parent broken')

      if (map_at_level(lev-1)%box_list(id)%occ == 0) cycle
      LHS_ptr => map_at_level(lev-1)%box_list(id)%head
      ! Loop over parent's near-field boxes
      parent: do
        if (RHS_map(lev-1)%box_list(LHS_ptr%id)%occ == 0) then
          if (.not. associated(LHS_ptr%next)) exit parent
          LHS_ptr => LHS_ptr%next
          cycle parent
        end if
        RHS_ptr => RHS_map(lev-1)%box_list(LHS_ptr%id)%head
        ! Get children and add to list of local boxes
        LHS_box = mm_paras(lev)%LHS_paras(i)
        child: do
          RHS_box = mm_paras(lev)%RHS_paras(RHS_ptr%id)
          if (.not. fmm_RFF_boxes(LHS_box,RHS_box)) call fmm_add_item(map_at_level(lev)%box_list(i),RHS_ptr%id)
          if (.not. associated(RHS_ptr%next)) exit child
          RHS_ptr => RHS_ptr%next
        end do child

        if (.not. associated(LHS_ptr%next)) exit parent
        LHS_ptr => LHS_ptr%next
      end do parent

    end do
  end do

end subroutine fmm_build_local_map

!-------------------------------------------------------------------------------

subroutine fmm_get_local_paras(id,RHS_all,pair_type,RHS_local,ndim)

  integer(kind=iwp), intent(in) :: id, pair_type
  type(gen_mm_paras), intent(in) :: RHS_all
  type(gen_mm_paras), intent(out) :: RHS_local
  integer(kind=iwp), intent(out) :: ndim
  integer(kind=iwp) :: i, level
  type(id_node), pointer :: ptr

  select case (pair_type)
    case (LHS_raw_RHS_raw)
      call fmm_quit('local_paras: raw_raw NYI')

    case (LHS_box_RHS_box)

      if (associated(RHS_local%box_paras)) call fmm_quit('RHS_local')
      level = RHS_all%box_paras(1)%level
      ndim = map_at_level(level)%box_list(id)%occ
      if (ndim == 0) return
      allocate(RHS_local%box_paras(ndim))

      ptr => map_at_level(level)%box_list(id)%head
      i = 0
      do ! over linked-list of local boxes
        i = i+1
        RHS_local%box_paras(i) = RHS_all%box_paras(ptr%id)
        if (.not. associated(ptr%next)) exit
        ptr => ptr%next
      end do

    case default
      call fmm_quit('local_paras: requested T_pair type!')
  end select

end subroutine fmm_get_local_paras

!-------------------------------------------------------------------------------

! Private extensions to mma_interfaces, using preprocessor templates
! (see mma_util/stdalloc.F90)

! Define lm_mma_allo_1D, lm_mma_allo_1D_lim, lm_mma_free_1D
! (using _NO_GARBLE_ because all members are initialized)
#define _TYPE_ type(fmm_local_map)
#  define _NO_GARBLE_
#  define _SUBR_NAME_ lm_mma
#  define _DIMENSIONS_ 1
#  define _DEF_LABEL_ 'lm_mma'
#  include "mma_allo_template.fh"
#  undef _SUBR_NAME_
#  undef _DIMENSIONS_
#  undef _DEF_LABEL_
#undef _TYPE_

end module fmm_local_search
