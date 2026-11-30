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
! Module containing routines to generate contributions to a
! multipole potential on the fly.
! Note that another module allows contraction of T-pairs.

!FIXME:  ************************************************************
!FIXME:  *                                                          *
!FIXME:  *  Array bounds when W-vector is ZERO !!!!!!!!!!           *
!FIXME:  *                                                          *
!FIXME:  ************************************************************

module fmm_W_contractors

use fmm_global_paras, only: DISTINCT_T_TOL, T_pair_list, T_pair_single, W_CONTRACTOR_BOUNDARY, W_CONTRACTOR_DIRECT, &
                            W_CONTRACTOR_FAST, W_CONTRACTOR_X, ZERO_VECT_TOL
use fmm_stats, only: stat_W_mat_builds
use fmm_utils, only: fmm_quit
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
private

! old_ptr, new_ptr: Pointers to actual moments and potentials described elsewhere
! W_con_stat, fmm_lock_W_con: Diagnostic variables
integer(kind=iwp) :: WLDA
logical(kind=iwp) :: fmm_lock_W_con
character(len=11) :: W_con_stat
real(kind=wp), pointer :: new_ptr(:,:), old_ptr(:,:)
real(kind=wp), allocatable :: W_matrix(:,:)

public :: fmm_free_W_contractors, fmm_init_W_contractors, fmm_lock_W_con, fmm_select_W_con, fmm_set_W_con_ptrs

contains

!-------------------------------------------------------------------------------

subroutine fmm_init_W_contractors(LMAX)

  integer(kind=iwp), intent(in) :: LMAX

  if (allocated(W_matrix)) call fmm_quit('W_matrix not deallocated!')
  call mma_allocate(W_matrix,(1+LMAX)**2,(1+LMAX)**2,Label='W_matrix')
  WLDA = (1+LMAX)**2
  W_matrix(:,:) = Zero

end subroutine fmm_init_W_contractors

!-------------------------------------------------------------------------------

subroutine fmm_free_W_contractors()

  call mma_deallocate(W_matrix)

end subroutine fmm_free_W_contractors

!-------------------------------------------------------------------------------

subroutine fmm_set_W_con_ptrs(old,new)

  real(kind=wp), target, intent(in) :: old(:,:), new(:,:)

  if (W_con_stat /= 'initialised') call fmm_quit('no W_contractor preselected!')
  if (fmm_lock_W_con) call fmm_quit('W_buffer not empty! Cannot reset W_con!')
  nullify(old_ptr,new_ptr)
  old_ptr => old(:,:)
  new_ptr => new(:,:)

end subroutine fmm_set_W_con_ptrs

!-------------------------------------------------------------------------------

subroutine fmm_check_W_status()

  if ((.not. associated(old_ptr)) .or. (.not. associated(new_ptr))) call fmm_quit('W_contractor pointers not associated as reqd.')

end subroutine fmm_check_W_status

!-------------------------------------------------------------------------------
! Built for DIRECT scheme.  Can only take one W_pair at a time.

subroutine fmm_W_con_direct(W_pair)

  use fmm_W_worker, only: fmm_contract_Wq, fmm_get_ltsqr_W_matrix

  type(T_pair_single), intent(in) :: W_pair
  integer(kind=iwp) :: hi, JMAX, lm_dim, LMAX, m, n, p, q
  real(kind=wp) :: arr_tmp(W_pair%lm_max), r_mod2
  character :: NT

  call fmm_check_W_status()

  NT = W_pair%N_or_T
  p = W_pair%paras%LHS_id
  q = W_pair%paras%RHS_id
  lm_dim = W_pair%lm_max

  r_mod2 = dot_product(W_pair%r_ab,W_pair%r_ab)
  if (r_mod2 > ZERO_VECT_TOL*ZERO_VECT_TOL) then
    LMAX = W_pair%paras%LHS_LMAX
    JMAX = W_pair%paras%RHS_LMAX
    stat_W_mat_builds = stat_W_mat_builds+One
    call fmm_get_ltsqr_W_matrix(LMAX,JMAX,W_pair%r_ab,W_matrix)
    if (LMAX /= JMAX) then
      n = (1+JMAX)**2
      m = (1+LMAX)**2
      call fmm_contract_Wq(NT,W_matrix,WLDA,old_ptr(:,q),n,new_ptr(:,p),m)
    else
      arr_tmp(:lm_dim) = old_ptr(:lm_dim,q)
      call DTRMV('L',NT,'U',lm_dim,W_matrix,WLDA,arr_tmp,1)
      new_ptr(:lm_dim,p) = new_ptr(:lm_dim,p)+arr_tmp(:lm_dim)
    end if
  else
    hi = (1+W_pair%paras%LHS_LMAX)**2
    new_ptr(:hi,p) = new_ptr(:hi,p)+old_ptr(:hi,q)
  end if

end subroutine fmm_W_con_direct

!-------------------------------------------------------------------------------

subroutine fmm_W_con_X(W_pairs)

  use fmm_W_worker, only: fmm_get_ltsqr_W_matrix

  type(T_pair_list), intent(in) :: W_pairs
  integer(kind=iwp) :: hi, i, lm_dim, LMAX, p, q
  real(kind=wp) :: arr_tmp(W_pairs%lm_max), lastlen, r_pq(3), r_pq_mod(3)
  character :: NT

  call fmm_check_W_status()

  LMAX = W_pairs%LMAX
  NT = W_pairs%N_or_T
  r_pq_mod(:) = W_pairs%r_ab(:)
  lm_dim = W_pairs%lm_max
  lastlen = Zero

  do i=1,size(W_pairs%paras)

    p = W_pairs%paras(i)%LHS_id
    q = W_pairs%paras(i)%RHS_id

    hi = (1+W_pairs%paras(i)%RHS_LMAX)**2
    if (hi < size(arr_tmp)) arr_tmp(:) = Zero
    arr_tmp(:hi) = old_ptr(:hi,q)

    if (abs(W_pairs%paras(i)%ratio) < ZERO_VECT_TOL) then
      ! zero translation, so just copy over old to new
      hi = (1+W_pairs%paras(i)%LHS_LMAX)**2
      new_ptr(:hi,p) = new_ptr(:hi,p)+arr_tmp(:hi)
      lastlen = W_pairs%paras(i)%ratio
      cycle
    end if
    ! get matrix if different
    if (abs(W_pairs%paras(i)%ratio-lastlen) > DISTINCT_T_TOL) then
      r_pq(:) = r_pq_mod(:)*W_pairs%paras(i)%ratio
      lastlen = W_pairs%paras(i)%ratio
      stat_W_mat_builds = stat_W_mat_builds+One
      call fmm_get_ltsqr_W_matrix(LMAX,LMAX,r_pq,W_matrix)
    end if
    ! now translate
    hi = (1+W_pairs%paras(i)%RHS_LMAX)**2
    if (hi < lm_dim) arr_tmp(:) = Zero
    arr_tmp(:hi) = old_ptr(:hi,q)
    call DTRMV('L',NT,'U',lm_dim,W_matrix,WLDA,arr_tmp,1)
    hi = (1+W_pairs%paras(i)%LHS_LMAX)**2
    new_ptr(:hi,p) = new_ptr(:hi,p)+arr_tmp(:hi)

  end do

end subroutine fmm_W_con_X

!-------------------------------------------------------------------------------

subroutine fmm_W_con_FAST(W_pairs)

  use fmm_W_worker, only: fmm_contract_Wq, fmm_get_ltsqr_W_matrix

  type(T_pair_list), intent(in) :: W_pairs
  integer(kind=iwp) :: hi, i, JMAX, lm_dim, LMAX, m, n, p, q
  real(kind=wp) :: arr_tmp(W_pairs%lm_max), lastlen, r_pq(3), r_pq_mod(3)
  character :: NT

  call fmm_check_W_status()

  NT = W_pairs%N_or_T
  r_pq_mod(:) = W_pairs%r_ab(:)
  lastlen = Zero
  LMAX = W_pairs%LHS_LMAX
  JMAX = W_pairs%RHS_LMAX
  n = (1+JMAX)**2
  m = (1+LMAX)**2
  lm_dim = W_pairs%lm_max

  do i=1,size(W_pairs%paras)

    p = W_pairs%paras(i)%LHS_id
    q = W_pairs%paras(i)%RHS_id
    if (abs(W_pairs%paras(i)%ratio) < ZERO_VECT_TOL) then
      ! zero translation, so just copy over old to new
      hi = (1+W_pairs%paras(i)%LHS_LMAX)**2
      new_ptr(:hi,p) = new_ptr(:hi,p)+old_ptr(:hi,q)
      lastlen = W_pairs%paras(i)%ratio
      cycle
    end if
    if (abs(W_pairs%paras(i)%ratio-lastlen) > DISTINCT_T_TOL) then
      r_pq(:) = r_pq_mod(:)*W_pairs%paras(i)%ratio
      lastlen = W_pairs%paras(i)%ratio
      stat_W_mat_builds = stat_W_mat_builds+One
      call fmm_get_ltsqr_W_matrix(LMAX,JMAX,r_pq,W_matrix)
    end if
    if (LMAX /= JMAX) then
      call fmm_contract_Wq(NT,W_matrix,WLDA,old_ptr(:,q),n,new_ptr(:,p),m)
    else
      hi = (1+W_pairs%paras(i)%RHS_LMAX)**2
      if (hi < lm_dim) arr_tmp(:) = Zero
      arr_tmp(:hi) = old_ptr(:hi,q)
      call DTRMV('L',NT,'U',lm_dim,W_matrix,WLDA,arr_tmp,1)
      hi = (1+W_pairs%paras(i)%LHS_LMAX)**2
      new_ptr(:hi,p) = new_ptr(:hi,p)+arr_tmp(:hi)
    end if

  end do

end subroutine fmm_W_con_FAST

!-------------------------------------------------------------------------------

subroutine fmm_W_con_BOUNDARY(W_pairs)

  use fmm_W_worker, only: fmm_get_boundary_W_matrix

  type(T_pair_list), intent(in) :: W_pairs
  integer(kind=iwp) :: i, LMAX, n, p, q
  real(kind=wp) :: lastlen, r_pq(3), r_pq_mod(3)

  call fmm_check_W_status()

  r_pq_mod(:) = W_pairs%r_ab(:)
  lastlen = Zero
  LMAX = W_pairs%RHS_LMAX
  n = (1+LMAX)**2

  do i=1,size(W_pairs%paras)

    p = W_pairs%paras(i)%LHS_id
    q = W_pairs%paras(i)%RHS_id
    if (abs(W_pairs%paras(i)%ratio) < ZERO_VECT_TOL) then
      ! zero translation, so just copy over old to new
      new_ptr(1,p) = new_ptr(1,p)+old_ptr(1,q)
      lastlen = W_pairs%paras(i)%ratio
      cycle
    end if
    if (abs(W_pairs%paras(i)%ratio-lastlen) > DISTINCT_T_TOL) then
      r_pq(:) = r_pq_mod(:)*W_pairs%paras(i)%ratio
      lastlen = W_pairs%paras(i)%ratio
      stat_W_mat_builds = stat_W_mat_builds+One
      call fmm_get_boundary_W_matrix(LMAX,r_pq,W_matrix)
    end if

    ! Always perform transpose contraction to get boundary potential
    new_ptr(1,p) = new_ptr(1,p)+dot_product(W_matrix(1:n,1),old_ptr(:,q))

  end do

end subroutine fmm_W_con_BOUNDARY

!-------------------------------------------------------------------------------

subroutine fmm_select_W_con(W_con_ID)

  integer(kind=iwp), intent(in) :: W_con_ID

  if (.not. allocated(W_matrix)) call fmm_quit('W_matrix not allocated!')

  select case (W_con_ID)
    case (W_CONTRACTOR_DIRECT)
      call fmm_store_w_contractor(fmm_W_con_DIRECT)
    case (W_CONTRACTOR_X)
      call fmm_store_w_contractor(fmm_W_con_X)
    case (W_CONTRACTOR_FAST)
      call fmm_store_w_contractor(fmm_W_con_FAST)
    case (W_CONTRACTOR_BOUNDARY)
      call fmm_store_w_contractor(fmm_W_con_BOUNDARY)
    case default
      call fmm_quit('invalid W_contractor requested!')
  end select
  ! initialise diagnostics
  W_con_stat = 'initialised'
  W_con_stat = 'initialised'
  fmm_lock_W_con = .false.

end subroutine fmm_select_W_con

!-------------------------------------------------------------------------------

end module fmm_W_contractors
