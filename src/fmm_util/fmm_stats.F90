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

module fmm_stats

use fmm_global_paras, only: fmm_stats_printed, MAX_LEVEL, TOP_LEVEL
use fmm_utils, only: fmm_quit
use Definitions, only: wp, iwp, u6

implicit none
private

integer(kind=iwp) :: stat_deepest_level = 0, &
                     stat_iteration = 0, &
                     stat_level_saturation = 0, &
                     stat_LHS_boxes(MAX_LEVEL) = 0, &
                     stat_max_branch = 0, &
                     stat_min_branch = 10000, &
                     stat_n_basis = 0, &
                     stat_pkd_moms_LHS = 0, &
                     stat_pkd_moms_RHS = 0, &
                     stat_points = 0, &
                     stat_raw_moms_LHS = 0, &
                     stat_raw_moms_RHS = 0, &
                     stat_RHS_boxes(MAX_LEVEL) = 0, &
                     stat_screened_moms_RHS = 0

real(kind=wp), target :: stat_T_chunks_FF = 0, &
                         stat_T_chunks_NF = 0, &
                         stat_T_direction_FF = 0, &
                         stat_T_direction_NF = 0, &
                         stat_T_matrix_FF = 0, &
                         stat_T_matrix_NF = 0, &
                         stat_T_total_FF = 0, &
                         stat_T_total_NF = 0, &
                         stat_W_chunks_BB = 0, &
                         stat_W_chunks_BR = 0, &
                         stat_W_chunks_RB = 0, &
                         stat_W_direction_BB = 0, &
                         stat_W_direction_BR = 0, &
                         stat_W_direction_RB = 0, &
                         stat_W_matrix_BB = 0, &
                         stat_W_matrix_BR = 0, &
                         stat_W_matrix_RB = 0, &
                         stat_W_total_BB = 0, &
                         stat_W_total_BR = 0, &
                         stat_W_total_RB = 0

logical(kind=iwp) :: stat_NF_not_FF = .false.

real(kind=wp), pointer :: stat_T_mat_builds, stat_tpack_chunks, stat_tpack_total, stat_tpack_unique, stat_W_mat_builds

public :: fmm_init_buffer_stats, fmm_init_matrix_stats, fmm_print_stats, stat_deepest_level, stat_iteration, &
          stat_level_saturation, stat_LHS_boxes, stat_max_branch, stat_min_branch, stat_n_basis, stat_NF_not_FF, &
          stat_pkd_moms_LHS, stat_pkd_moms_RHS, stat_points, stat_raw_moms_LHS, stat_raw_moms_RHS, stat_RHS_boxes, &
          stat_screened_moms_RHS, stat_T_mat_builds, stat_tpack_chunks, stat_tpack_total, stat_tpack_unique, stat_W_mat_builds

contains

!-------------------------------------------------------------------------------

subroutine fmm_init_buffer_stats(mode,W_mode)

  character, intent(in) :: mode
  character(len=7), intent(in), optional :: W_mode

  select case (mode)
    case ('T')
      if (stat_NF_not_FF) then
        stat_tpack_chunks => stat_T_chunks_NF
        stat_tpack_unique => stat_T_direction_NF
        stat_tpack_total => stat_T_total_NF
      else
        stat_tpack_chunks => stat_T_chunks_FF
        stat_tpack_unique => stat_T_direction_FF
        stat_tpack_total => stat_T_total_FF
      end if
    case ('W')
      select case (W_mode)
        case ('RAW_BOX')
          stat_tpack_chunks => stat_W_chunks_RB
          stat_tpack_unique => stat_W_direction_RB
          stat_tpack_total => stat_W_total_RB
        case ('BOX_BOX')
          stat_tpack_chunks => stat_W_chunks_BB
          stat_tpack_unique => stat_W_direction_BB
          stat_tpack_total => stat_W_total_BB
        case ('BOX_RAW')
          stat_tpack_chunks => stat_W_chunks_BR
          stat_tpack_unique => stat_W_direction_BR
          stat_tpack_total => stat_W_total_BR
        case default
          call fmm_quit('cannot reconcile W runtype!')
      end select
    case default
      call fmm_quit('cannot reconcile buffer statistics requested')
  end select

end subroutine fmm_init_buffer_stats

!-------------------------------------------------------------------------------

subroutine fmm_init_matrix_stats(mode,W_mode)

  character, intent(in) :: mode
  character(len=7), intent(in), optional :: W_mode

  select case (mode)
    case ('T')
      if (stat_NF_not_FF) then
        stat_T_mat_builds => stat_T_matrix_NF
      else
        stat_T_mat_builds => stat_T_matrix_FF
      end if
    case ('W')
      select case (W_mode)
        case ('RAW_BOX')
          stat_W_mat_builds => stat_W_matrix_RB
        case ('BOX_BOX')
          stat_W_mat_builds => stat_W_matrix_BB
        case ('BOX_RAW')
          stat_W_mat_builds => stat_W_matrix_BR
        case default
          call fmm_quit('cannot reconcile W runtype!')
      end select
    case default
      call fmm_quit('cannot reconcile buffer statistics requested')
  end select

end subroutine fmm_init_matrix_stats

!-------------------------------------------------------------------------------

subroutine fmm_print_stats()

  integer(kind=iwp) :: i, LHS_tot, RHS_tot

  if (.not. fmm_stats_printed) return

  write(u6,'(/,A)') ' Multipole method statistics'
  write(u6,'(A,/)') ' ---------------------------'

  write(u6,'(A,I8)') ' Number of AOs   =',stat_n_basis
  write(u6,'(A,I6)') ' Deepest level   =',stat_deepest_level
  if (stat_level_saturation > 0) write(u6,*) 'deepest level saturated!',stat_level_saturation

  write(u6,'(A,I6)') ' Max branch      =',stat_max_branch
  write(u6,'(A,I6)') ' Min branch      =',stat_min_branch
  write(u6,'(/,A)') ' Unboxed moments:'
  write(u6,'(A,7X,A,I9)') ' RHS raw','=',stat_raw_moms_RHS
  write(u6,'(A,4X,A,I9)') ' RHS packed','=',stat_pkd_moms_RHS
  write(u6,'(A,2X,A,I9)') ' RHS screened','=',stat_screened_moms_RHS
  write(u6,'(A,7X,A,I9)') ' LHS raw','=',stat_raw_moms_LHS
  write(u6,'(A,4X,A,I9)') ' LHS packed','=',stat_pkd_moms_LHS

  LHS_tot = 0
  RHS_tot = 0
  do i=stat_deepest_level,TOP_LEVEL,-1
    if (stat_RHS_boxes(i) /= -1) then
      write(u6,'(A,I2)') ' Boxes at level: ',i
      write(u6,'(A,5X,A,I9)') ' RHS boxes','=',stat_RHS_boxes(i)
      RHS_tot = RHS_tot+stat_RHS_boxes(i)
    end if
    if (stat_LHS_boxes(i) /= -1) then
      write(u6,'(A,5X,A,I9)') ' LHS boxes','=',stat_LHS_boxes(i)
      LHS_tot = LHS_tot+stat_LHS_boxes(i)
    end if
  end do
  write(u6,'(/,A,2X,A,I9)') ' Total RHS boxes','=',RHS_tot
  write(u6,'(A,2X,A,I9)') ' Total LHS boxes','=',LHS_tot

  if (stat_T_total_NF > 0) then
    write(u6,'(/,A)') ' NF contraction pairs'
    write(u6,'(A,ES17.9)') ' total interactions     =',stat_T_total_NF
    write(u6,'(A,ES17.9)') ' total directions       =',stat_T_direction_NF
    write(u6,'(A,ES17.9)') ' total buffer chunks    =',stat_T_chunks_NF
    write(u6,'(A,ES17.9)') ' T matrices built       =',stat_T_matrix_NF
  end if
  write(u6,'(/,A)') ' FF contraction pairs'
  write(u6,'(A,ES17.9)') ' total interactions     =',stat_T_total_FF
  write(u6,'(A,ES17.9)') ' total directions       =',stat_T_direction_FF
  write(u6,'(A,ES17.9)') ' total buffer chunks    =',stat_T_chunks_FF
  write(u6,'(A,ES17.9)') ' T matrices built       =',stat_T_matrix_FF

  write(u6,'(/,A)') ' raw-box translations'
  write(u6,'(A,ES17.9)') ' total number         =',stat_W_total_RB
  write(u6,'(A,ES17.9)') ' total directions     =',stat_W_direction_RB
  write(u6,'(A,ES17.9)') ' total buffer chunks  =',stat_W_chunks_RB
  write(u6,'(A,ES17.9)') ' W matrices built     =',stat_W_matrix_RB

  write(u6,'(/,A)') ' box-box translations'
  write(u6,'(A,ES17.9)') ' total number         =',stat_W_total_BB
  write(u6,'(A,ES17.9)') ' total directions     =',stat_W_direction_BB
  write(u6,'(A,ES17.9)') ' total buffer chunks  =',stat_W_chunks_BB
  write(u6,'(A,ES17.9)') ' W matrices built     =',stat_W_matrix_BB

  write(u6,'(/,A)') ' box-raw translations'
  write(u6,'(A,ES17.9)') ' total number         =',stat_W_total_BR
  write(u6,'(A,ES17.9)') ' total directions     =',stat_W_direction_BR
  write(u6,'(A,ES17.9)') ' total buffer chunks  =',stat_W_chunks_BR
  write(u6,'(A,ES17.9)') ' W matrices built     =',stat_W_matrix_BR

  write(u6,'(/,A,/)') ' ------------------------------------------'

end subroutine fmm_print_stats

!-------------------------------------------------------------------------------

end module fmm_stats
