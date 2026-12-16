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

module fmm_global_paras

use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp

implicit none
private

! We select here the REAL and INTEGER precisions
!integer(kind=iwp), parameter :: INTK = selected_int_kind(9), &
!                                REALK = selected_real_kind(XXX)
!
!==============================================================================
! Program-wide global variables |
!===============================!
! Unit numbers for IO
!   LUINTM
! Flag for verbose printing of run-time statistics
!   fmm_stats_printed
!
!==============================================================================
! Global parameters |
!===================!
! Branch-free algorithm
!   BRFREE_DF
! minimum charge separation for qTq evaluation
!   EXTENT_MIN_DF
! Same centre/extent packing flags
!   PACK_RHS_DF, PACK_LHS_DF
! Parameters for branch and box structure
!   WS_MIN
! Parameters for T-list tree sorting
!   START_LEN, TREE_LENGTH
! MAX_AVG_PER_NODE limits the maximal packing ratio.
! there will be never more interactions in the tree than
! tree size times MAX_AVG_PER_NODE.
! Noise buffer when testing for classical interactions
!FIXME: have this passed from clsfmm.h ... used for nothing else!!
!   ZERO_DIST_TOL
! Parameters for contractions and translations
! Number of simultaneous T-matrices when using T_CONTRACTOR_MULTI
!   TMATM_DF
!FIXME: clarify the use of these tolerance parameters!!
!   DISTINCT_T_TOL
!   ZERO_VEC_TOL
! Parameters to define level depth used in box hierarchy
!   TOP_LEVEL, MAX_LEVEL
!
! Named parameters for coding use (avoidance of "magic" numbers etc.)
!
! Named parameters for potential or J-matrix request
!   GFC_FMM, MD4_FMM, FE_FMM
! Named parameters for (classical) near-field or far-field phase
!   NEAR_FIELD, FAR_FIELD
! Named parameters for different MM methods implemented
!   DO_NULL, DO_FQ, DO_BQ, DO_NlogN, DO_FMM
! Named parameters for T-pair interaction types
!   LHS_raw_RHS_raw, LHS_box_RHS_box
! Named parameters for different contractors implemented
!  T_CONTRACTOR_DIRECT, T_CONTRACTOR_BOUNDARY, T_CONTRACTOR_TREE, T_CONTRACTOR_SCALE, T_CONTRACTOR_SCALE_TREE, T_CONTRACTOR_MULTI,
!  T_CONTRACTOR_FULL
!  W_CONTRACTOR_DIRECT, W_CONTRACTOR_X, W_CONTRACTOR_FAST, W_CONTRACTOR_BOUNDARY
! Named parameters for moments used in contraction
!   ELECTRONIC_ONLY, NUCLEAR_ONLY, ALL_MOMENTS
! Named parameters for auxiliary moments
!   USE_RAW_QLM, USE_T_SYM_QLM
! Named parameters for lists available
!   NULL_T_BUFFER, NULL_W_BUFFER, TREE_T_BUFFER, TREE_W_BUFFER, SKIP_T_BUFFER, SKIP_W_BUFFER, MULTI_T_BUFFER, SCALE_T_BUFFER
! Sort orders expected by interaction evaluators.
!   SORT_BY_SCALE, SORT_BY_RHS_MMS
! Named parameters for memory management
!   NSPACE

integer(kind=iwp) :: LUINTM = 77

logical(kind=iwp) :: fmm_stats_printed = .true.

integer(kind=iwp), parameter :: MAX_AVG_PER_NODE = 15, &
                                MAX_LEVEL = 15, &
                                START_LEN = 8, &
                                TMATM_DF = 25, &
                                TOP_LEVEL = 2, &
                                TREE_LENGTH = 50000, &
                                !WS_MIN = 2
                                WS_MIN = 1

integer(kind=iwp), parameter :: GFC_FMM = 1, &
                                MD4_FMM = 2, &
                                FE_FMM = 3

integer(kind=iwp), parameter :: NEAR_FIELD = 1, &
                                FAR_FIELD = 2

integer(kind=iwp), parameter :: DO_NULL = 0, &
                                DO_FQ = 1, &
                                DO_BQ = 3, &
                                DO_NlogN = 4, &
                                DO_FMM = 5

integer(kind=iwp), parameter :: LHS_raw_RHS_raw = 1, &
                                !LHS_raw_RHS_box = 2, &
                                !LHS_box_RHS_raw = 3, &
                                LHS_box_RHS_box = 4

integer(kind=iwp), parameter :: T_CONTRACTOR_DIRECT = 100, &
                                T_CONTRACTOR_BOUNDARY = 101, &
                                T_CONTRACTOR_TREE = 102, &
                                T_CONTRACTOR_SCALE = 104, &
                                T_CONTRACTOR_SCALE_TREE = 1041, &
                                T_CONTRACTOR_MULTI = 105, &
                                T_CONTRACTOR_FULL = 106, &
                                W_CONTRACTOR_DIRECT = 206, &
                                W_CONTRACTOR_X = 207, &
                                W_CONTRACTOR_FAST = 208, &
                                W_CONTRACTOR_BOUNDARY = 209

integer(kind=iwp), parameter :: ELECTRONIC_ONLY = 1, &
                                NUCLEAR_ONLY = 2, &
                                ALL_MOMENTS = 3

integer(kind=iwp), parameter :: USE_RAW_QLM = 0, &
                                USE_T_SYM_QLM = 1

integer(kind=iwp), parameter :: NULL_T_BUFFER = 1, &
                                NULL_W_BUFFER = 2, &
                                TREE_T_BUFFER = 3, &
                                TREE_W_BUFFER = 4, &
                                SKIP_T_BUFFER = 5, &
                                SKIP_W_BUFFER = 6, &
                                MULTI_T_BUFFER = 7, &
                                SCALE_T_BUFFER = 8

integer(kind=iwp), parameter :: SORT_BY_SCALE = 1, &
                                SORT_BY_RHS_MMS = 2

real(kind=wp), parameter :: DISTINCT_T_TOL = 1.0e-15_wp, &
                            EXTENT_MIN_DF = 0.001_wp, &
                            ZERO_DIST_TOL = 1.0e-14_wp, &
                            ZERO_VECT_TOL = 1.0e-10_wp

logical(kind=iwp), parameter :: BRFREE_DF = .true., &
                                PACK_LHS_DF = .false., &
                                PACK_RHS_DF = .true.

character(len=*), parameter :: NSPACE(5) = ['raw_qlm','raw_Vff','box_Vff','Vff_tmp','box_qlm']

!===============================================================================
! Derived types |
!================

! Structure for counting raw multipole moments by type
type fmm_counters
  integer(kind=iwp) :: tot, nuc, elec
end type fmm_counters

!-------------------------------------------------------------------------------

! Structure for defining boundary planes (assuming // to axes)
type fmm_planes
  real(kind=wp) :: xmin, xmax, ymin, ymax, zmin, zmax
end type fmm_planes

!-------------------------------------------------------------------------------

type LHS_RHS_type
  integer(kind=iwp) :: LHS, RHS
end type LHS_RHS_type

!-------------------------------------------------------------------------------

! Complete prescription of MM execution held in "scheme"
type T_contract_schm
  integer(kind=iwp) :: NF_ID, FF_ID
  integer(kind=iwp) :: NF_T_buffer, FF_T_buffer
  integer(kind=iwp) :: NF_sort_para, FF_sort_para
  integer(kind=iwp) :: LHS_mm_type, RHS_mm_type
end type T_contract_schm

type W_contract_schm
  integer(kind=iwp) :: ID         ! general translator
  integer(kind=iwp) :: BR_ID      ! box-to-raw translator
  integer(kind=iwp) :: W_buffer
  integer(kind=iwp) :: sort_para
end type W_contract_schm

type scheme_paras
  integer(kind=iwp) :: job_type
  logical(kind=iwp) :: include_near_field
  integer(kind=iwp) :: algorithm, phase
  integer(kind=iwp) :: NF_T_searcher, FF_T_searcher
  type(T_contract_schm) :: T_con
  type(W_contract_schm) :: W_con
  logical(kind=iwp) :: branch_free
  integer(kind=iwp) :: raw_lmax, trans_lmax
  integer(kind=iwp) :: LHS_mm_range, RHS_mm_range
  logical(kind=iwp) :: pack_LHS, pack_RHS
  logical(kind=iwp) :: LHS_dens, RHS_dens
  real(kind=wp) :: extent_min
  real(kind=wp) :: grain
  real(kind=wp) :: dens_screen_thr
  integer(kind=iwp) :: FEdim
  ! Order of Lagrange interpolating polynomials for finite elements
  integer(kind=iwp) :: lipn

end type scheme_paras

!-------------------------------------------------------------------------------

! Raw (not boxed) multipole moment data structure
type raw_mm_paras
  real(kind=wp) :: cntr(3), ext
  integer(kind=iwp) :: batch            ! batch id of unique centres/extents
  integer(kind=iwp) :: id               ! map to raw moments array
  integer(kind=iwp) :: map_up           ! map to boxed multipole moment
  integer(kind=iwp) :: box(3), bra
  real(kind=wp) :: box_cntr(3)
end type raw_mm_paras

type J_index_type
  integer(kind=iwp) :: i_indx, j_indx   ! map to J_matrix elements
end type J_index_type

type raw_mm_data
  type(raw_mm_paras), pointer :: paras(:)
  real(kind=wp), pointer :: dens(:)
  real(kind=wp), pointer :: qlm(:,:)
  real(kind=wp), pointer :: qlm_T(:,:)
  real(kind=wp), pointer :: qlm_W(:,:)
  type(J_index_type), pointer :: J_indices(:)
  type(id_list), pointer :: batch_map(:) ! maps raw paras in one batch
end type raw_mm_data

!------------------------------------------------------------------------------

! Boxed multipole moment data structure
type box_mm_paras
  integer(kind=iwp) :: box(3)
  real(kind=wp) :: cntr(3)
  integer(kind=iwp) :: bra, level
  integer(kind=iwp) :: map_up        ! map to moment at next level
  real(kind=wp) :: cntr_up(3)        ! centre of parent box
  integer(kind=iwp) :: id            ! map to moment at this level
end type box_mm_paras
type box_mm_data
  type(box_mm_paras), pointer :: LHS_paras(:) => null()
  type(box_mm_paras), pointer :: RHS_paras(:) => null()
  ! Just RHS moments (only RHS is built up in box hierarchy)
  real(kind=wp), pointer :: qlm_T(:,:) => null()
  real(kind=wp), pointer :: qlm_W(:,:) => null()
end type box_mm_data

!-------------------------------------------------------------------------------

! Map structure to link packed parameters with all raw moment members
type id_node
  integer(kind=iwp) :: id
  integer(kind=iwp) :: i_indx, j_indx
  type(id_node), pointer :: next
end type id_node

type id_list
  integer(kind=iwp) :: occ
  type(id_node), pointer :: head
end type id_list

!-------------------------------------------------------------------------------

! Generalised multipole moment parameter structure
type gen_mm_paras
  type(raw_mm_paras), pointer :: raw_paras(:)
  type(box_mm_paras), pointer :: box_paras(:)
end type gen_mm_paras

!-------------------------------------------------------------------------------

type T_paras
  integer(kind=iwp) :: LHS_lmax, LHS_id
  integer(kind=iwp) :: RHS_lmax, RHS_id
  integer(kind=iwp) :: weight
  real(kind=wp) :: ratio
end type T_paras

type T_pair_single
  type(T_paras) :: paras
  real(kind=wp) :: r_ab(3)
  integer(kind=iwp) :: lmax, lm_max
  ! Used only for W_pairs when translating to distinguish qlm and Vff modes
  character :: N_or_T
end type T_pair_single

type T_pair_list
  type(T_paras), pointer :: paras(:)
  real(kind=wp) :: r_ab(3)
  integer(kind=iwp) :: lmax, lm_max
  integer(kind=iwp) :: LHS_lmax, RHS_lmax
  ! Used only for W_pairs when translating to distinguish qlm and Vff modes
  character :: N_or_T
end type T_pair_list

type T_pair_batch
  type(T_pair_single), pointer :: items(:)
  integer(kind=iwp) :: ndim
end type T_pair_batch

! Index type for OLD and NEW W_translations
type old_new
  integer(kind=iwp) :: old, new
end type old_new

!-------------------------------------------------------------------------------

! Linked-list shell-pair data structure
!type fmm_shell_pair_node
!  integer(kind=iwp) :: I, J
!  integer(kind=iwp) :: box(3)
!  real(kind=wp) :: extent
!  real(kind=wp) :: centre(3)
!  type(fmm_shell_pair_node), pointer :: next
!end type fmm_shell_pair_node

!------------------------------------------------------------------------------

! O(N) array of non-vanishing shell paris
type fmm_sh_pairs
  integer(kind=iwp) :: I, J
  real(kind=wp) :: extent
  real(kind=wp) :: centre(3)
end type fmm_sh_pairs

!-------------------------------------------------------------------------------

! Basis set information from host program
type fmm_basis
  integer(kind=iwp) :: nbas
  integer(kind=iwp) :: nshells
  integer(kind=iwp) :: maxsgm2
  integer(kind=iwp) :: maxangl
  integer(kind=iwp), pointer :: KAtom(:)
  integer(kind=iwp), pointer :: KType(:)
  integer(kind=iwp), pointer :: KStart(:)
  integer(kind=iwp), pointer :: KontG(:)
  integer(kind=iwp), pointer :: KLoc_Car(:)
  integer(kind=iwp), pointer :: LtuvMin_Car(:)
  integer(kind=iwp), pointer :: LtuvMax_Car(:)
  integer(kind=iwp), pointer :: Lt(:)
  integer(kind=iwp), pointer :: Lu(:)
  integer(kind=iwp), pointer :: Lv(:)
  real(kind=wp), pointer :: Centr(:,:)
  real(kind=wp), pointer :: Expnt(:)
  real(kind=wp), pointer :: CCoef(:)
end type fmm_basis

!-------------------------------------------------------------------------------

! Batch of primitive data for one shell-pair
type fmm_prim_batch
  real(kind=wp) :: P(3), PA(3), PB(3), PC(3)
  real(kind=wp) :: lo(3), hi(3)
  real(kind=wp) :: ExpntP
  real(kind=wp) :: ExpPHalf
  real(kind=wp) :: PreFactAB
  real(kind=wp) :: CCoefAB
end type fmm_prim_batch

!-------------------------------------------------------------------------------

public :: ALL_MOMENTS, box_mm_data, box_mm_paras, BRFREE_DF, DISTINCT_T_TOL, DO_BQ, DO_FMM, DO_FQ, DO_NlogN, DO_NULL, &
          ELECTRONIC_ONLY, EXTENT_MIN_DF, FAR_FIELD, FE_FMM, fmm_basis, fmm_counters, fmm_planes, fmm_prim_batch, fmm_sh_pairs, &
          fmm_stats_printed, gen_mm_paras, GFC_FMM, id_list, id_node, LHS_box_RHS_box, LHS_raw_RHS_raw, LHS_RHS_type, LUINTM, &
          MAX_AVG_PER_NODE, MAX_LEVEL, MD4_FMM, MULTI_T_BUFFER, NEAR_FIELD, NSPACE, NUCLEAR_ONLY, NULL_T_BUFFER, NULL_W_BUFFER, &
          old_new, PACK_LHS_DF, PACK_RHS_DF, raw_mm_data, raw_mm_paras, SCALE_T_BUFFER, scheme_paras, SKIP_T_BUFFER, &
          SKIP_W_BUFFER, SORT_BY_RHS_MMS, SORT_BY_SCALE, START_LEN, T_CONTRACTOR_BOUNDARY, T_CONTRACTOR_DIRECT, T_CONTRACTOR_FULL, &
          T_CONTRACTOR_MULTI, T_CONTRACTOR_SCALE, T_CONTRACTOR_SCALE_TREE, T_CONTRACTOR_TREE, T_pair_batch, T_pair_list, &
          T_pair_single, T_paras, TMATM_DF, TOP_LEVEL, TREE_LENGTH, TREE_T_BUFFER, TREE_W_BUFFER, USE_RAW_QLM, USE_T_SYM_QLM, &
          W_CONTRACTOR_BOUNDARY, W_CONTRACTOR_DIRECT, W_CONTRACTOR_FAST, W_CONTRACTOR_X, WS_MIN, ZERO_DIST_TOL, ZERO_VECT_TOL

! Extensions to mma interfaces

interface mma_allocate
  module procedure :: bmd_mma_allo_1D, bmd_mma_allo_1D_lim
  module procedure :: rmp_mma_allo_1D, rmp_mma_allo_1D_lim
  module procedure :: sp_mma_allo_1D, sp_mma_allo_1D_lim
end interface
interface mma_deallocate
  module procedure :: bmd_mma_free_1D
  module procedure :: rmp_mma_free_1D
  module procedure :: sp_mma_free_1D
end interface

public :: mma_allocate, mma_deallocate

contains

! Extensions to mma_interfaces, using preprocessor templates
! (see mma_util/stdalloc.F90)

! Define bmd_mma_allo_1D, bmd_mma_allo_1D_lim, bmd_mma_free_1D
! (using _NO_GARBLE_ because all members are initialized)
#define _TYPE_ type(box_mm_data)
#  define _NO_GARBLE_
#  define _SUBR_NAME_ bmd_mma
#  define _DIMENSIONS_ 1
#  define _DEF_LABEL_ 'bmd_mma'
#  include "mma_allo_template.fh"
#  undef _SUBR_NAME_
#  undef _DIMENSIONS_
#  undef _DEF_LABEL_
#undef _TYPE_

! Define rmp_mma_allo_1D, rmp_mma_allo_1D_lim, rmp_mma_free_1D
#define _TYPE_ type(raw_mm_paras)
#  define _SUBR_NAME_ rmp_mma
#  define _DIMENSIONS_ 1
#  define _DEF_LABEL_ 'rmp_mma'
#  include "mma_allo_template.fh"
#  undef _SUBR_NAME_
#  undef _DIMENSIONS_
#  undef _DEF_LABEL_
#undef _TYPE_

! Define sp_mma_allo_1D, sp_mma_allo_1D_lim, sp_mma_free_1D
#define _TYPE_ type(fmm_sh_pairs)
#  define _SUBR_NAME_ sp_mma
#  define _DIMENSIONS_ 1
#  define _DEF_LABEL_ 'sp_mma'
#  include "mma_allo_template.fh"
#  undef _SUBR_NAME_
#  undef _DIMENSIONS_
#  undef _DEF_LABEL_
#undef _TYPE_

end module fmm_global_paras
