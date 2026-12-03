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

module fmm_scheme_builder

use fmm_global_paras, only: BRFREE_DF, DO_BQ, DO_FMM, DO_FQ, DO_NlogN, DO_NULL, EXTENT_MIN_DF, FE_FMM, GFC_FMM, MD4_FMM, &
                            MULTI_T_BUFFER, NULL_T_BUFFER, NULL_W_BUFFER, PACK_LHS_DF, PACK_RHS_DF, SCALE_T_BUFFER, scheme_paras, &
                            SKIP_T_BUFFER, SKIP_W_BUFFER, SORT_BY_SCALE, T_CONTRACTOR_BOUNDARY, T_CONTRACTOR_DIRECT, &
                            T_CONTRACTOR_FULL, T_CONTRACTOR_SCALE, TREE_T_BUFFER, TREE_W_BUFFER, USE_RAW_QLM, USE_T_SYM_QLM, &
                            W_CONTRACTOR_BOUNDARY, W_CONTRACTOR_FAST, WS_MIN
use fmm_stats, only: stat_iteration
use fmm_utils, only: fmm_quit
use Constants, only: One, Half
use Definitions, only: wp, iwp, u5, u6

implicit none
private

! "scheme" contains all the input (and default) parameter data to
! completely define a unique MM run-type
type(scheme_paras), target :: scheme

! Safety check for initialisation
logical(kind=iwp) :: scheme_initialised = .false.

public :: fmm_get_scheme, fmm_init_scheme

contains

!-------------------------------------------------------------------------------

subroutine fmm_get_scheme(scheme_ptr)

  type(scheme_paras), pointer, intent(inout) :: scheme_ptr
  integer(kind=iwp) :: iteration = 0

  if (.not. scheme_initialised) call fmm_quit('fmm scheme uninitialised!')

  nullify(scheme_ptr)
  scheme_ptr => scheme

  iteration = iteration+1
  stat_iteration = iteration

end subroutine fmm_get_scheme

!-------------------------------------------------------------------------------

subroutine fmm_init_scheme(job_type)

  !use fmm_md4_globals, only: fmm_grain_inv, fmm_extent_min

  integer(kind=iwp), intent(in) :: job_type
  integer(kind=iwp) :: ALGORITHM, ERROR, FEdim, flag, LIPN, LMAX, TLMAX
  real(kind=wp) :: DENS_SCREEN, EXTENT_MIN, GRAIN

  namelist /FMM/ LMAX,TLMAX,ALGORITHM,GRAIN,DENS_SCREEN,EXTENT_MIN,FEdim,LIPN

  ! Set default scheme

  scheme%job_type = job_type
  scheme%branch_free = BRFREE_DF
  scheme%pack_LHS = PACK_LHS_DF
  scheme%pack_RHS = PACK_RHS_DF
  ! We assume a symmetric T-matrix in all cases so
  ! use auxiliary (prefactor-adapted) moment types for RHS.
  scheme%T_con%LHS_mm_type = USE_RAW_QLM
  scheme%T_con%RHS_mm_type = USE_T_SYM_QLM

  ! Change defaults with user input

  !fixme Put defaults in parameter module
  ALGORITHM = DO_FMM
  LMAX = 4
  TLMAX = 12
  GRAIN = One
  DENS_SCREEN = 1.0e-15_wp
  EXTENT_MIN = EXTENT_MIN_DF
  FEdim = 10
  LIPN = 2
  rewind(u5)
  read(u5,FMM,iostat=ERROR)
  if (ERROR > 0) then
    write(u6,*) 'o Check NAMELIST FMM'
    call Abend()
  end if
  scheme%algorithm = ALGORITHM
  scheme%raw_LMAX = LMAX
  scheme%trans_LMAX = TLMAX
  scheme%grain = GRAIN
  !fmm_grain_inv = One/scheme%grain
  scheme%dens_screen_thr = DENS_SCREEN
  scheme%extent_min = EXTENT_MIN
  scheme%FEdim = FEdim
  scheme%lipn = LIPN

  ! Set up (W) translator and (T) contractor options

  select case (scheme%job_type)
    case (GFC_FMM)
      scheme%include_near_field = .true.
      scheme%W_con%W_buffer = TREE_W_BUFFER
      scheme%W_con%ID = W_CONTRACTOR_FAST
      scheme%W_con%BR_ID = W_CONTRACTOR_BOUNDARY
      scheme%W_con%sort_para = SORT_BY_SCALE
      scheme%T_con%NF_ID = T_CONTRACTOR_BOUNDARY
      scheme%T_con%NF_T_buffer = NULL_T_BUFFER
      if (scheme%algorithm == DO_FQ) then
        scheme%T_con%FF_ID = T_CONTRACTOR_BOUNDARY
        scheme%T_con%FF_T_buffer = NULL_T_BUFFER
      else
        scheme%T_con%FF_T_buffer = SCALE_T_BUFFER
        scheme%T_con%FF_ID = T_CONTRACTOR_SCALE
      end if
    case (MD4_FMM,FE_FMM)
      scheme%include_near_field = .false.
      scheme%W_con%W_buffer = TREE_W_BUFFER
      scheme%W_con%ID = W_CONTRACTOR_FAST
      scheme%W_con%BR_ID = W_CONTRACTOR_FAST
      scheme%W_con%sort_para = SORT_BY_SCALE
      scheme%T_con%NF_T_buffer = NULL_T_BUFFER
      scheme%T_con%NF_ID = T_CONTRACTOR_FULL
      flag = 2
      if (scheme%algorithm == DO_FQ) flag = 1
      select case (flag)
        case (0)
          ! we do no contractions (for diagnostics)
          scheme%T_con%FF_T_buffer = SKIP_T_BUFFER
          scheme%T_con%FF_ID = T_CONTRACTOR_DIRECT
        case (1)
          scheme%T_con%FF_T_buffer = NULL_T_BUFFER
          scheme%T_con%FF_ID = T_CONTRACTOR_FULL
        case (2)
          scheme%T_con%FF_T_buffer = SCALE_T_BUFFER
          scheme%T_con%FF_ID = T_CONTRACTOR_SCALE
          !scheme%T_con%sort_para = SORT_BY_SCALE
        !case (3)
        !  scheme%T_con%T_buffer = TREE_T_BUFFER
        !  scheme%T_con%sort_para = SORT_BY_SCALE
        !  scheme%T_con%ID = T_CONTRACTOR_TREE
        !case (4)
        !  scheme%T_con%T_buffer = TREE_T_BUFFER
        !  scheme%T_con%ID = T_CONTRACTOR_SCALE_TREE
        case default
          call fmm_quit('invalid T-contractor specified!')
      end select
    case default
      call fmm_quit('invalid FMM run-type requested!')
  end select

  call fmm_verify_scheme()
  call fmm_print_scheme()
  scheme_initialised = .true.

end subroutine fmm_init_scheme

!-------------------------------------------------------------------------------

subroutine fmm_verify_scheme()

  select case (scheme%algorithm)
    case (MD4_FMM)
      if (WS_MIN < 2*ceiling(scheme%extent_min/scheme%grain*Half,kind=iwp)) then
        write(u6,*) 'WS_MIN = ',WS_MIN
        write(u6,*) 'Extent_min = ',scheme%extent_min
        write(u6,*) 'Grain  = ',scheme%grain
        call fmm_quit('RPQ cut off too large or boxes too small!')
      end if
    case default
      !continue
  end select

  if (scheme%trans_LMAX < scheme%raw_LMAX) call fmm_quit('increase TLMAX!')

end subroutine fmm_verify_scheme

!-------------------------------------------------------------------------------

subroutine fmm_print_scheme()

  !use fmm_md4_globals

  write(u6,'(/,A)') ' -----------------------------------------'
  write(u6,'(A)') ' |  Multipole module runtime parameters  |'
  write(u6,'(A,/)') ' -----------------------------------------'

  select case (scheme%job_type)
    case (GFC_FMM)
      write(u6,*) 'Computing classical boundary potential.'
    case (MD4_FMM)
      write(u6,*) 'Computing multipole contribution to J-matrix.'
    case (FE_FMM)
      write(u6,*) 'Computing full J-matrix via FE-FMM.'
    case default
      call fmm_quit('MM job type not recognised!')
  end select

  select case (scheme%algorithm)
    case (DO_NULL)
      write(u6,*) 'Skipping all FF interactions.'
    case (DO_FQ)
      write(u6,*) 'Running simple O(N^2) algorithm.'
    case (DO_BQ)
      write(u6,*) 'Running fast O(N^2) algorithm with boxes.'
    case (DO_NLOGN)
      write(u6,*) 'Running hierarchical O(NlogN) algorithm.'
    case (DO_FMM)
      write(u6,*) 'Running hierarchical O(N) FMM algorithm.'
    case default
      call fmm_quit('far-field algorithm type not recognised!')
  end select

  if (scheme%include_near_field) write(u6,*) 'Including all classical NF interactions.'

  write(u6,'(A,I4)') ' LMAX   =',scheme%raw_LMAX
  if (scheme%algorithm /= DO_FQ) write(u6,'(A,I4)') ' TLMAX  =',scheme%trans_LMAX
  if (scheme%branch_free) then
    write(u6,*) 'Running in branch-free mode.'
    write(u6,'(A,F8.4)') ' Minimum extent =',scheme%extent_min
  end if
  write(u6,'(A,F8.4)') ' Smallest box dimension =',scheme%grain

  !if (scheme%job_type == MD4_FMM) then
  !   write(u6,'(A,ES12.4)') 'Short-range threshold =',exp(-fmm_ThrInt)
  !   write(u6,'(A,F9.4)') 'Extent X0 parameter   =',fmm_X0
  !end if
  !if (scheme%job_type == FE_FMM) then
  !   write(u6,'(A,F8.4)') 'Width of finite element =',scheme%grain/(scheme%FEdim-1)
  !end if

  if (scheme%include_near_field) then
    select case (scheme%T_con%NF_T_buffer)
      case (TREE_T_BUFFER)
        write(u6,*) 'Using Tree Buffer for NF T matrices.'
      case (NULL_T_BUFFER)
        write(u6,*) 'Building all NF T matrices on the fly.'
      case (SKIP_T_BUFFER)
        write(u6,*) 'Skipping all NF T matrix contractions.'
      case (MULTI_T_BUFFER)
        write(u6,*) 'Using buffer for multiple NF T matrix build.'
      case (SCALE_T_BUFFER)
        write(u6,*) 'Using buffer for scaled NF T matrix build.'
      case default
        call fmm_quit('invalid T-vector buffer in fmm_print_scheme!')
    end select
  end if

  select case (scheme%T_con%FF_T_buffer)
    case (TREE_T_BUFFER)
      write(u6,*) 'Using Tree Buffer for FF T matrices.'
    case (NULL_T_BUFFER)
      write(u6,*) 'Building all FF T matrices on the fly.'
    case (SKIP_T_BUFFER)
      write(u6,*) 'Skipping all FF T matrix contractions.'
    case (MULTI_T_BUFFER)
      write(u6,*) 'Using buffer for multiple FF T matrix build.'
    case (SCALE_T_BUFFER)
      write(u6,*) 'Using buffer for scaled FF T matrix build.'
    case default
      call fmm_quit('invalid T-vector buffer in fmm_print_scheme!')
  end select

  select case (scheme%W_con%W_buffer)
    case (TREE_W_BUFFER)
      write(u6,*) 'Using Tree Buffer for W matrices.'
    case (NULL_W_BUFFER)
      write(u6,*) 'Building all W matrices on the fly.'
    case (SKIP_W_BUFFER)
      write(u6,*) 'Skipping all W matrix contractions.'
    case default
      call fmm_quit('invalid W-vector buffer in fmm_print_scheme!')
  end select

  write(u6,'(/,A,/)') ' -----------------------------------------'

end subroutine fmm_print_scheme

!-------------------------------------------------------------------------------

end module fmm_scheme_builder
