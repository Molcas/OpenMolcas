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
! Copyright (C) 2026, Roland Lindh                                     *
!***********************************************************************

!> Generic CI operations of the CI interface, for any program, and the
!> choice of the CI library that performs them.
!>
!> Operations (all for the CI state iState, CI_Lib_Space(iState)):
!>  - CI_Lib_Initialize, CI_Lib_Close: set up and free the selected
!>    library for the CI state (CI_Lib_Close is safe to call in any case).
!>    The library publishes its dimensions in CI_Lib_Space(iState) (nCSF; nDet: the
!>    dimension of its determinant space per symmetry).
!>  - CI_Lib_Sigma: sigma = H C for one CI vector, H an active-space
!>    operator of any symmetry, Hermitian or not (layout of the integrals
!>    in the comment of the routine).
!>  - CI_Lib_Dens: the 1- and 2-particle (transition) densities between
!>    two CI vectors, the same one allowed, spin-free or spin (layout in the
!>    comment of the routine).
!>  - CI_Lib_Diag: the diagonal of H + ECore, configuration average or
!>    exact.
!>  - CI_Lib_nCnf, CI_Lib_Cnf_Layout: the configurations of a symmetry in
!>    the library's own order and their CSFs.
!>  - CI_Lib_Block: the explicit block of H + ECore for configurations
!>    chosen by the caller; CI_Lib_PSpace: the P space of the
!>    preconditioner (the configurations chosen from the diagonal by one
!>    rule for every library), then its block.
!>    (Integrals of all of them: those of CI_Lib_Sigma.)
!>  - CI_Lib_File_To_Basis, CI_Lib_Basis_To_File: a CI vector of symmetry
!>    iSym between the stored basis (JobIph) and the CSF basis of the
!>    selected library, in place.
!> All vectors passed to the gateway are in the CSF basis of the selected
!> library, with their natural length (nCSF of their symmetry); each
!> library keeps its own internal basis, ordering and work space.
!>
!> Libraries, all with every operation except the triplet operator
!> (iOpSpin = 1, the MCLR copy of Lucia only):
!> - the MCLR copy of Lucia (mclr_lucia_util, MCLR_Lucia_CI; its own data
!>   in MCLR_Lucia_Data and Str_Info);
!> - SGUGA (CAS/RAS; the split graph has to be set up with the coupling
!>   tables, CI_Lib_Graph_Mode() = 'FULL'). It takes the integrals in
!>   symmetry order and maps them to the levels of its graph itself; its
!>   densities come in level order and are mapped back here
!>   (SG_Level_Map);
!> - Faroald (CAS/RAS; the string-driven RAS CI in the symmetry of the CI
!>   state, the full determinant space for other symmetries and
!>   non-Hermitian operators).
!> The orbital spaces are taken from Orbital_Spaces (nSym, nOrb, nIsh,
!> nAsh) and CI_Input, the active orbitals in symmetry order; the
!> integrals come with each operation.
module CI_Lib_Core

use BLAS_wrappers, only: ddot_, dgemm_
use cands, only: ICSM, ISSM
use CI_Input, only: DoSGEx, Faro_Timed, HEXS_DEXS_Inp, iDoGAS, IGSOCCX, iSpin, nActEl, nElec3, NGAS, NGSSH, nHole1, nRs1, nRs2, &
                    nRs3, STSym
use CI_Lib_Defs, only: CI_Diag_Cnf_Avg, CI_Diag_Exact, CI_Lib_Faroald, CI_Lib_GPU, CI_Lib_Lucia, CI_Lib_MCLR_Lucia, CI_Lib_None, &
                       CI_Lib_Select, CI_Lib_Selected, CI_Lib_SGUGA, CI_To_Basis, CI_To_File
use CI_Lib_Info, only: CI_Lib_Space, CI_SG_Dys_Bra, CI_SG_Dys_Ket, CI_SG_Rel_Space, CI_SG_Spn_Mid, CI_SG_VB_Space
use CI_Lib_States, only: CI_Epq_Psi, CI_Free_State, CI_New_Tag, CI_No_Reuse, CI_Setup_Group, CI_Setup_RAS, CI_Setup_SG, &
                         CI_Space_Free, CI_Space_From_RAS, RAS_Bounds, RAS_Partitions
use CI_SG_Lucia_Bridge, only: CI_SG_Lucia_Walk, CI_SG_ReOrd
use CI_Space_Def, only: CI_Space, Space_Allowed, Space_Free, Space_From_GAS, Space_Max_Occ, Space_Pack, Space_Print, &
                        Space_Rec_Len, Space_Removals, Space_Remove, Space_Unpack
use CI_Verify_Options, only: CI_Verify
use Faroald, only: Faro_Binom, Faro_Check_Spintabs, Faro_CITrans_Free, Faro_CITrans_Init, Faro_conf_dets, Faro_conf_occ, &
                   Faro_csf2ras, Faro_csf2sd, Faro_Diag_Cnf_Avg, Faro_Free, Faro_Full, Faro_HDet, Faro_Init, Faro_n_ras, &
                   Faro_ncsf, Faro_ndeta, Faro_ndetb, Faro_nela, Faro_nelb, Faro_nOrb, Faro_ras2csf, Faro_RAS_active, &
                   Faro_RAS_det_occ, Faro_RAS_Free, Faro_RAS_Init, Faro_RAS_ndet, Faro_RAS_sigma, Faro_RAS_traci, &
                   Faro_RAS_trans_one_pdm, Faro_RAS_trans_two_pdm, Faro_sd2csf, Faro_sigma_update, Faro_sort, Faro_sym_init
use Index_Functions, only: iTri, nTri_Elem
use lucia_data, only: Conf_Occ, DFTP, DStmp, Dtmp, DTOC, IREFSM, IREOTS, MINOP, NCNFTP, NCSFTP, NDTFTP, NTYP, PAtmp, Ptmp, SDREO, &
                      Sigma_on_disk
use Lucia_Interface, only: Lucia_Util
use MCLR_Lucia_CI, only: MCLR_Lucia_Block, MCLR_Lucia_Close, MCLR_Lucia_Cnf_Layout, MCLR_Lucia_Conv, MCLR_Lucia_Diag_Act, &
                         MCLR_Lucia_Init, MCLR_Lucia_nCnf, MCLR_Lucia_Sigma_Act, MCLR_Lucia_TDens
use Molcas, only: MxAct, MxGAS, MxLev, MxSym
use Orbital_Spaces, only: nAsh, nIsh, nOrb, nSym
use sguga, only: CIS, CSF_Det_Expand, EXS, SG_ap_Psi, SG_Block_H, SG_Box_Free, SG_Box_Gather, SG_Box_Setup, SG_Box_Type, &
                 SG_Cnf_Avg_Diag, SG_Cnf_List, SG_Cnf_Occ, SG_CSF_StepVec, SG_Explicit_Block, SG_Free, SG_Level_Map, SG_Map_CSFs, &
                 SG_MatEl_Init, SG_NUM, SG_Test_EpqErs_Ref, SG_Tpq_Pair_Psi, SG_TRACI, SGCnfList, SGS
use SGUGA_Densities, only: SG_Check_Trans_Two_PDM, SG_Densities_Free, sg_one_pdm, sg_spin_pdm, sg_trans_pdm, sg_trans_two_pdm, &
                           sg_two_pdm
use SGUGA_Sigma_GPU, only: SG_Check_Rec_Replay, SG_GPU_Config, SG_GPU_Work_Begin, SG_GPU_Work_DMul, SG_GPU_Work_Dot, &
                           SG_GPU_Work_End, SG_GPU_Work_Epq, SG_GPU_Work_Epq_Acc, SG_GPU_Work_Gemm, SG_GPU_Work_Get, SG_GPU_Work_Put
use SGUGA_Sigma, only: SG_Check_HPsi_Op, sg_h_psi, sg_h_psi_op, sg_h_psi_ras, sg_h_psi_rel, sg_h_psi_sq, sg_hdiag_fast, &
                       SG_Sigma_Free
use Symmetry_Info, only: Mul
use wigner_util, only: dclebs
use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
use Constants, only: Zero, One, Two, Half
use Definitions, only: wp, iwp, u6

implicit none
private

!> The selected library is CI_Lib_Selected of CI_Lib_Defs (set by CI_Lib_Select, one
!> selection for every program; re-exported here)

! the CI state set up by CI_Lib_Initialize from the CI input (0: none); only
! that state is torn down by CI_Lib_Close (a program that sets up its state
! itself, as MCLR, frees it itself). It is reset only by CI_Lib_Close: a
! program that sets up its own state after CI_Lib_Initialize from the CI
! input in the same process must close that one first, or the input-state
! checks and HEXS projections would apply to the wrong state.
integer(kind=iwp) :: iState_Input = 0
! the CI state of the HEXS/DEXS masks (CI_HEXS_Setup)
integer(kind=iwp) :: iState_HEXS = 0

! Faroald: its orbitals are the levels of the split graph (by RAS
! partition, within each by symmetry); CI_Faro_Lev(iLev) is the
! symmetry-ordered active orbital of level iLev. CI_Faro_Sym is the symmetry
! of the CI state (that of Faro_RAS_Init; the RAS vectors of the other
! symmetries share its strings, Faro_RAS_ndet);
! Faroald_CITrans holds the CSF space of one symmetry at a time, CI_Faro_Cur, set up
! again from the stored description (CI_Faro_OrbSym, ...) when another one
! is needed (CI_Faro_Set_Sym).
! CI_Faro_nEl: the active electrons of the setup (CI_Faro_Init)
! The Dyson amplitudes (CI_Lib_Dyson_*): the states of the two sides k = 1,
! 2 of a pair of CI states with N and N-1 electrons (CI_Dys(k)): the CI
! state iState, its symmetry LSym and M_S (MS2 = 2 M_S), nSt states; the
! CSF vectors CI(:,i) (SGUGA) or the determinant lists DA/DB/DC of state i
! at Off(i)+1..Off(i+1) (Faroald); the amplitudes of all pairs (SGUGA:
! CI_Dys_AmpA/B(level, state of the N-1 side, state of the N side)).
type CI_Dys_Side_Type
  integer(kind=iwp) :: iState = 0, LSym = 0, MS2 = 0, nSt = 0, nTot = 0
  integer(kind=iwp), allocatable :: Off(:), DA(:), DB(:)
  real(kind=wp), allocatable :: CI(:,:), DC(:)
end type CI_Dys_Side_Type
type(CI_Dys_Side_Type) :: CI_Dys(2)
real(kind=wp), allocatable :: CI_Dys_AmpA(:,:,:), CI_Dys_AmpB(:,:,:)
! SGUGA, the pair amplitudes (CI_Lib_DCHS) of all pairs of states with N-2
! and N electrons: CI_Dys_P(level, state of the N-2 side, state of the N side)
real(kind=wp), allocatable :: CI_Dys_P(:,:,:)
! SGUGA and Faroald, the 2h1p amplitudes (CI_Lib_Dyson_R2) of the states of
! the N side with all states of the N-1 side: CI_Dys_R2(i,j,l,state of the
! N-1 side,slot), the slot k holding the ket state CI_Dys_R2_Ket(k) (0:
! empty); one slot per state of the N side if they fit, else one slot
! (R2_Slots). CI_Dys_R2_Alpha: the annihilated spin of l (alpha for
! S' = S-1/2)
integer(kind=iwp), allocatable :: CI_Dys_R2_Ket(:)
logical(kind=iwp) :: CI_Dys_R2_Alpha = .false.
real(kind=wp), allocatable :: CI_Dys_R2(:,:,:,:,:)
! the widened universal group of CI_Dys_R2, kept for all ket states of the
! pair (allocated while it exists): the states of the N-1 side and the map
! of the N side into the group
integer(kind=iwp), allocatable :: CI_Dys_R2_MapK(:)
real(kind=wp), allocatable :: CI_Dys_R2_VB(:,:)
! the group (SG_Init_Group) of the universal graph of the Dyson amplitudes
integer(kind=iwp), parameter :: CI_SG_Dys_Group = 1
! SGUGA, CI_Lib_Spin_TDens: the three-headed group of the spin pair (bra
! CI_Spn_iB, ket CI_Spn_iK, symmetries CI_Spn_LSymB/K, numbers of vectors
! CI_Spn_nStB/K; 0: none; states CI_SG_Dys_Bra, CI_SG_Dys_Ket, which a spin
! pair and a Dyson pair never use at the same time, and CI_SG_Spn_Mid), the
! maps of their CSFs into the group, the factor c(S,S'), the intermediates
! of the bras (CI_Spn_AB, offsets CI_Spn_OffB) and kets (CI_Spn_AK,
! CI_Spn_OffK): of all vectors (CI_Spn_Batched) or of the bra CI_Spn_jB
! and the ket CI_Spn_jK
integer(kind=iwp) :: CI_Faro_Cur = 0, CI_Faro_nAct = 0, CI_Faro_nEl = 0, CI_Faro_nPrt = 0, CI_Faro_Sym = 0, CI_Spn_iB = 0, &
                     CI_Spn_iK = 0, CI_Spn_jB = 0, CI_Spn_jK = 0, CI_Spn_LSymB = 0, CI_Spn_LSymK = 0, CI_Spn_nStB = 0, &
                     CI_Spn_nStK = 0
real(kind=wp) :: CI_Spn_Fac = Zero
logical(kind=iwp) :: CI_Spn_Batched = .false.
integer(kind=iwp), allocatable :: CI_Faro_MaxEl(:), CI_Faro_MinEl(:), CI_Faro_OrbRas(:), CI_Faro_OrbSym(:), CI_Spn_MapB(:), &
                                  CI_Spn_MapK(:), CI_Spn_OffB(:), CI_Spn_OffK(:)
real(kind=wp), allocatable :: CI_Spn_AB(:,:), CI_Spn_AK(:,:)
! 2 M_S of the determinant space of the Faroald setup made by
! CI_Lib_Det_Init (-1: no such setup)
integer(kind=iwp) :: CI_Faro_MS2 = -1
!> (public, read-only: the level map for the programs' Faroald paths)
integer(kind=iwp), allocatable, protected :: CI_Faro_Lev(:)
! Faroald: the integrals h(t,u), g(t,u,v,x) over its orbitals (the levels),
! passed to every Faroald routine that needs them (CI_Faro_Ints_Act)
real(kind=wp), allocatable :: CI_Faro_G(:,:,:,:), CI_Faro_H(:,:)
! the input of the last CI_Faro_Ints_Act (operator symmetry, with or
! without the two-electron part, TU and TUVX): the same integrals again
! (every sigma of a CI run) are not converted again. CI_Faro_Ints_Op = 0:
! CI_Faro_H/G hold something else (none yet, or CI_Faro_Ints_Sq_RAS).
integer(kind=iwp) :: CI_Faro_Ints_Op = 0
real(kind=wp), allocatable :: CI_Faro_Ints_TU(:), CI_Faro_Ints_TUVX(:)
logical(kind=iwp) :: CI_Faro_Ints_2el = .false.

! GAS: SGUGA evaluates products of excitation operators (H, 2-RDM, spin and
! transition densities, diagonal, explicit block) in the relaxed space of
! the state (CI_Lib_Space(iState)%iRel, see CI_SG_Rel_Space), which holds all their
! intermediate states; CI_Rel_Map(LSM)%M(I) is the index there of the CSF I of
! symmetry LSM (CI_SG_Rel_Map).
! Lucia (RASSCF's) has been initialized (not for SGCI and FARO, except as the
! reference of MOLCAS_CI_VERIFY=SIGMA)
logical(kind=iwp) :: Lucia_Active = .true.
! SGEX given where it does not apply: warned once
logical(kind=iwp) :: SGEx_Warned = .false.
! HEXS/DEXS (RASSCF keywords, CI_Lib_Info HEXS_DEXS_Inp): the configurations with
! the maximum occupation (HEXS) or at least the maximum - 1 (DEXS) in the
! listed RAS partitions are removed as in Lucia: their CSFs stay in the
! vectors, the CI works with P H P (zero sigma, zero diagonal there). The
! maximum occupation of partition g is maxa(g) + maxb(g) (Space_Max_Occ), the
! largest numbers of alpha and beta electrons in g in the determinants of the
! space (Lucia's rule for the determinant blocks, I_AM_SO_EXCITED).
! CI_HEXS_Keep: the kept CSFs in the CI basis (SGCI, FARO; Lucia does it
! itself); CI_HEXS_Keep_SG: in the split-graph basis (the SGUGA references).
logical(kind=iwp), allocatable :: CI_HEXS_Keep(:), CI_HEXS_Keep_SG(:)

type CI_Rel_Map_Type
  integer(kind=iwp), allocatable :: M(:)
end type CI_Rel_Map_Type
type(CI_Rel_Map_Type) :: CI_Rel_Map(8)

! Faroald: its string-driven sigma checked once against the full space
logical(kind=iwp) :: CI_Chk_Faro_RAS = .false.

public :: CI_Chk_Report_Dev, CI_Chk_Tra_Thr, CI_Cnf_Exc, CI_Diag_Cnf_Avg, CI_Diag_Exact, CI_Faro_Det_Ready, CI_Faro_G, CI_Faro_H, &
          CI_Faro_Ints_Act, CI_Faro_Lev, CI_HEXS_Keep, CI_HEXS_Keep_SG, CI_HEXS_Proj, CI_HEXS_Setup, CI_Lib_Basis_To_File, &
          CI_Lib_Block, CI_Lib_Close, CI_Lib_Cnf_Layout, CI_Lib_DCHS, CI_Lib_Dens, CI_Lib_Det_Ann, CI_Lib_Det_Close, &
          CI_Lib_Det_Dens, CI_Lib_Det_Expand, CI_Lib_Det_Find, CI_Lib_Det_Init, CI_Lib_Det_List, CI_Lib_Det_nDet, &
          CI_Lib_Det_Phase, CI_Lib_Diag, CI_Lib_Dyson, CI_Lib_Dyson_Add, CI_Lib_Dyson_Close, CI_Lib_Dyson_R2, CI_Lib_Dyson_Side, &
          CI_Lib_Epq_Psi, CI_Lib_Faroald, CI_Lib_File_To_Basis, CI_Lib_Graph_Mode, CI_Lib_Initialize, CI_Lib_Input_State, &
          CI_Lib_Level_Map, CI_Lib_Lucia, CI_Lib_MCLR_Lucia, CI_Lib_nCnf, CI_Lib_None, CI_Lib_Prod_Allowed, CI_Lib_Prod_Boxes, &
          CI_Lib_Prod_Boxes_Free, CI_Lib_Prod_Embed, CI_Lib_Prod_Shifts, CI_Lib_Prod_State, CI_Lib_PSel, CI_Lib_PSpace, &
          CI_Lib_Select, CI_Lib_Selected, CI_Lib_Set_Space, CI_Lib_Setup_Space, CI_Lib_SGEX, CI_Lib_SGUGA, CI_Lib_Sigma, &
          CI_Lib_Space_Free, CI_Lib_Spin_Batched, CI_Lib_Spin_Close, CI_Lib_Spin_TDens, CI_Lib_Spin_TDens_Ref, CI_Lib_Transform, &
          CI_Lib_Work_Begin, CI_Lib_Work_DMul, CI_Lib_Work_Dot, CI_Lib_Work_End, CI_Lib_Work_Epq, CI_Lib_Work_Epq_Acc, &
          CI_Lib_Work_Gemm, CI_Lib_Work_Get, CI_Lib_Work_Put, CI_Lucia_Active, CI_Lucia_Block, CI_Lucia_Block_SG, CI_New_Tag, &
          CI_No_Reuse, CI_Rel_Map, CI_SG_Rel_Embed, CI_SG_Rel_Free, CI_SG_Rel_Map, CI_SG_Rel_Project, CI_To_Basis, CI_To_File, &
          SG_Box_Gather, SG_Box_Type

! Private extensions to mma interfaces

interface mma_allocate
  module procedure :: box_mma_allo_2D, box_mma_allo_2D_lim
end interface
interface mma_deallocate
  module procedure :: box_mma_free_2D
end interface

contains

!> Set up the selected library for the CI state. If the program has set up
!> the state itself (CI_Setup_SG/CI_Setup_RAS before the call, CI_Lib_Space%Active:
!> MCLR), only the library; otherwise (RASSCF) the whole state from the CI
!> input (CI_Lib_Setup_Input: space, graph, Lucia, self-tests, library,
!> HEXS/DEXS masks).
subroutine CI_Lib_Initialize(iState)
  use Faroald_RAS, only: Faro_RAS_GPU_Config
  integer(kind=iwp), intent(in) :: iState
  integer(kind=iwp) :: nDet(MxSym)
  ! the GPU for SGUGA and Faroald (builds with CUDA): allowed by the program;
  ! the smallest CI spaces for it, development settings MOLCAS_SGUGA_GPU_MIN
  ! and MOLCAS_FARO_GPU_MIN (default 20000 CSFs / determinants)
  call SG_GPU_Config(CI_Lib_GPU,GPU_Min('MOLCAS_SGUGA_GPU_MIN'))
  call Faro_RAS_GPU_Config(CI_Lib_GPU,GPU_Min('MOLCAS_FARO_GPU_MIN'))
  if (.not. CI_Lib_Space(iState)%Active) then
    ! no state set up by the program: the state from the CI input
    call CI_Lib_Setup_Input(iState)
  else if (CI_Lib_Selected == CI_Lib_SGUGA) then
    ! the split graph is the state of the CI interface (set up by the
    ! program with CI_Lib_Graph_Mode()); no determinants
    CI_Lib_Space(iState)%nDet(:) = CI_Lib_Space(iState)%nCSF(:)
  else if (CI_Lib_Selected == CI_Lib_Faroald) then
    call CI_Faro_Init(iState)
  else
    call Check_Lib('CI_Lib_Initialize')
    ! the CI space as arguments: the library keeps its own copies
    call MCLR_Lucia_Init(nSym,nOrb(1:nSym),nIsh(1:nSym),nAsh(1:nSym),nRs1(1:nSym),nRs2(1:nSym),nRs3(1:nSym),nHole1,nElec3, &
                         nActEl,iSpin,CI_Lib_Space(iState)%STSym,CI_Lib_Space(iState)%nCSF(1:nSym),nDet(1:nSym))
    CI_Lib_Space(iState)%nDet(:) = 0
    CI_Lib_Space(iState)%nDet(1:nSym) = nDet(1:nSym)
  end if
  call CI_Lib_Report()
end subroutine CI_Lib_Initialize

!> The integer value of the environment variable Name, or 20000 (the
!> smallest CI space for the GPU paths; a development setting).
function GPU_Min(Name) result(n)
  character(len=*), intent(in) :: Name
  integer(kind=iwp) :: n
  integer(kind=iwp) :: iErr
  character(len=32) :: Val
  n = 20000
  call get_environment_variable(Name,Val)
  if (Val == '') return
  read(Val,*,iostat=iErr) n
  if (iErr /= 0) n = 20000
end function GPU_Min

!> One line, once the CI library is initialized: which library does the CI.
subroutine CI_Lib_Report()
  write(u6,'(1X,A,A)') 'CI library initialized: ',trim(Lib_Name(CI_Lib_Selected))
end subroutine CI_Lib_Report

!> The name of the CI library iLib (CI_Lib_*) for messages.
function Lib_Name(iLib) result(Name)
  integer(kind=iwp), intent(in) :: iLib
  character(len=24) :: Name
  select case (iLib)
    case (CI_Lib_Lucia)
      Name = 'LUCIA'
    case (CI_Lib_SGUGA)
      Name = 'Split-Graph UGA'
    case (CI_Lib_Faroald)
      Name = 'FAROALD'
    case (CI_Lib_MCLR_Lucia)
      Name = 'LUCIA (copy in MCLR)'
    case default
      Name = 'none'
  end select
end function Lib_Name

!> Free the library of the CI state (safe to call in any case); the
!> selection is kept (CI_Lib_Defs: other code of the program may still read it)
subroutine CI_Lib_Close(iState)
  integer(kind=iwp), intent(in) :: iState
  if (CI_Lib_Selected == CI_Lib_MCLR_Lucia) call MCLR_Lucia_Close(iState)
  if (CI_Lib_Selected == CI_Lib_Faroald) call CI_Faro_Close()
  ! the work space of SGUGA (safe to call in any case; also used as the
  ! reference of MOLCAS_CI_VERIFY=SIGMA with the other libraries)
  if ((CI_Lib_Selected == CI_Lib_SGUGA) .or. (iState == iState_Input)) then
    call SG_Sigma_Free()
    call SG_Densities_Free()
  end if
  if (iState /= iState_Input) return
  ! the state from the CI input (CI_Lib_Setup_Input): Lucia, the graphs, the
  ! CI space and the HEXS/DEXS masks; the higher spin of CASVB (CI_Lib_Dets)
  if (CI_Lib_Space(CI_SG_VB_Space)%Active) call CI_Free_State(CI_SG_VB_Space)
  if (Lucia_Active) call Lucia_Util('Close')
  if (CI_Lib_Space(iState)%iRel > 0) then
    call CI_Free_State(CI_Lib_Space(iState)%iRel)
    CI_Lib_Space(iState)%iRel = 0
  end if
  call CI_SG_Rel_Free()
  call SG_Free(iState)
  CI_Lib_Space(iState)%Active = .false.
  call CI_HEXS_Free()
  call Space_Free(CI_Lib_Space(iState)%Space)
  iState_Input = 0
end subroutine CI_Lib_Close

!> The CI state iState was set up by CI_Lib_Initialize from the CI input
!> (not by the program itself): the checks of MOLCAS_CI_VERIFY apply to it.
function CI_Lib_Input_State(iState) result(Is)
  integer(kind=iwp), intent(in) :: iState
  logical(kind=iwp) :: Is
  Is = (iState == iState_Input)
end function CI_Lib_Input_State

!> Lucia (RASSCF's) is initialized (CI_Lib_Initialize): its tables
!> (determinant counts, configuration types) may be used.
function CI_Lucia_Active() result(Active)
  logical(kind=iwp) :: Active
  Active = Lucia_Active
end function CI_Lucia_Active

!> The CI state iState from the CI input (CI_Input, Orbital_Spaces), when the
!> program has not set it up itself: the CI space (CI_Lib_Space(iState)%Space, with the HEXS/DEXS
!> removals), the split graph (for GAS also the relaxed space), Lucia (as the
!> library or as the reference of MOLCAS_CI_VERIFY=SIGMA), the self-tests of
!> SGUGA on request, the selected library and the HEXS/DEXS masks.
subroutine CI_Lib_Setup_Input(iState)
  integer(kind=iwp), intent(in) :: iState
  integer(kind=iwp) :: nCSF_Lucia, nFail_TT, nPlan
  real(kind=wp) :: dMax

  iState_Input = iState
  nCSF_Lucia = 0
  ! SGCI and FARO do not need Lucia; it is set up only as the reference of
  ! MOLCAS_CI_VERIFY=SIGMA.
  Lucia_Active = .not. (((CI_Lib_Selected == CI_Lib_SGUGA) .or. (CI_Lib_Selected == CI_Lib_Faroald)) .and. &
                        (.not. CI_Verify('SIGMA')))

  ! the CI space in the common description of the libraries
  call CI_Space_Setup(iState)

  if (Lucia_Active) then
    ! the determinant tables (CI_Lib_Space%nCSF, %nDet set by lucia2molcas; Lucia's
    ! CSF count of the CI symmetry kept for the check against the split
    ! graph, which redefines CI_Lib_Space%nCSF below)
    call Lucia_Util('Ini')
    nCSF_Lucia = CI_Lib_Space(iState)%nCSF(STSym)
  end if

  if (CI_Verify('SIGMA')) write(u6,'(1X,A)') 'CI back end cross-checked against SGUGA (MOLCAS_CI_VERIFY=SIGMA).'
  call CI_Lib_Graph_Setup(iState)
  ! GAS: the split graph against Lucia's CSF count of the CI symmetry (with
  ! GAS Lucia counts the CI symmetry only)
  if (iDoGAS .and. Lucia_Active) then
    if (CIS(iState)%nCSF(STSym) /= nCSF_Lucia) then
      write(u6,'(1X,A,2I10)') 'CI_Lib_Initialize: GAS split graph and Lucia, CSFs of the CI symmetry',CIS(iState)%nCSF(STSym), &
                              nCSF_Lucia
      call Abend()
    end if
    if (CI_Verify('ANY')) write(u6,'(1X,A,I0,A)') 'CI_Lib_Initialize: GAS split graph verified against Lucia, ', &
                                                  CIS(iState)%nCSF(STSym),' CSFs of the CI symmetry'
  end if
  if (.not. Lucia_Active) then
    ! the CSF counts from SGUGA; no determinants (the Davidson scratch for
    ! the determinant expansion of the other libraries is not needed)
    CI_Lib_Space(iState)%nCSF(:) = 0
    CI_Lib_Space(iState)%nCSF(1:nSym) = CIS(iState)%nCSF(1:nSym)
    CI_Lib_Space(iState)%nDet(:) = CI_Lib_Space(iState)%nCSF(:)
  end if
  ! Exhaustive verification of the SGUGA coupling-coefficient codes, only on
  ! request (used by the test/csf_sd groups), see CI_Verify. With GAS only
  ! the single operators (E_pq, T_pq), which are exact in any restricted
  ! graph: the products of the self-test sum over the intermediate CSFs of
  ! the graph itself, which is exact for CAS/RAS only (the CI interface
  ! evaluates them for GAS in the relaxed space, checked under SIGMA against
  ! Lucia and Faroald).
  if (CI_Verify('YES') .and. (.not. iDoGAS)) then
    call SG_Test_EpqErs_Ref(iState,STSym,sg_h_psi,sg_h_psi_ras)
    ! the 2-body transition densities (bra /= ket, any symmetries)
    call SG_Check_Trans_Two_PDM(SGS(iState),CIS(iState),EXS(iState),nFail_TT)
    if (nFail_TT > 0) then
      write(u6,'(1X,A,I0)') 'CI_Lib_Initialize: sg_trans_two_pdm check failed: ',nFail_TT
      call Abend()
    end if
    ! sigma for operators of any symmetry
    call SG_Check_HPsi_Op(SGS(iState),CIS(iState),EXS(iState),nFail_TT)
    if (nFail_TT > 0) then
      write(u6,'(1X,A,I0)') 'CI_Lib_Initialize: sg_h_psi_op check failed: ',nFail_TT
      call Abend()
    end if
  else if (CI_Verify('YES') .or. CI_Verify('EPQ')) then
    call SG_Test_EpqErs_Ref(iState,STSym,sg_h_psi,sg_h_psi_ras,Epq_Only=.true.)
  end if
  ! The plans of the SGUGA GPU paths (the recorded operations of SG_Epq_Psi),
  ! executed on the CPU against SG_Epq_Psi; also in builds without CUDA.
  if (CI_Verify('SIGMA') .and. (.not. iDoGAS)) then
    call SG_Check_Rec_Replay(SGS(iState),CIS(iState),EXS(iState),dMax,nPlan)
    if (nPlan > 0) then
      write(u6,'(1X,A,I0,A,ES10.3)') 'CI_Lib_Initialize: SGUGA GPU plans replayed on the CPU vs SG_Epq_Psi, ',nPlan, &
                                     ' plans, max. abs. difference ',dMax
      if (dMax > 1.0e-10_wp) call SysAbendMsg('CI_Lib_Initialize','the SGUGA GPU plans differ from SG_Epq_Psi:', &
                                              ' the recording of SG_Epq_Psi (SGUGA_GPU_Rec) is wrong')
    else
      write(u6,'(1X,A)') 'CI_Lib_Initialize: SGUGA GPU plans replay check skipped (CI space too large)'
    end if
  end if

  if (CI_Lib_Selected == CI_Lib_Faroald) then
    ! the one Faroald setup, from CI_Lib_Space(iState)%Space
    call CI_Faro_Init(iState)
    if ((Faro_ncsf() /= CI_Lib_Space(iState)%nCSF(STSym)) .and. (CI_Lib_Space(iState)%nActEl > 0)) then
      write(u6,*) 'CI_Lib_Initialize: number of CSFs, Faroald and the split graph:',Faro_ncsf(),CI_Lib_Space(iState)%nCSF(STSym)
      call Abend()
    end if
  end if

  ! HEXS/DEXS: the kept CSFs
  call CI_HEXS_Setup(iState)
end subroutine CI_Lib_Setup_Input

!> The CI space (CI_Lib_Space(iState)%Space) from the GAS description of the input (NGAS,
!> NGSSH, IGSOCCX; CAS and RAS are converted to it by the input readers) and
!> the HEXS/DEXS lists. With MOLCAS_CI_VERIFY (any level) printed and checked
!> against the RAS description (nRsPrt, nRas, nRasEl, NSM) and the HEXS/DEXS
!> thresholds used by the CI interface.
subroutine CI_Space_Setup(iState)
  integer(kind=iwp), intent(in) :: iState
  integer(kind=iwp) :: g, i, iLev, iPart(MxGAS), iSym, k, MaxR, MinEO(MxGAS), MinR, nAbove, nBelow, nRas(MxSym,3), nRasEl(3), nRsPrt
  logical(kind=iwp) :: OK
  integer(kind=iwp), allocatable :: NMx(:)

  call Space_From_GAS(CI_Lib_Space(iState)%Space,nSym,NACTEL,ISPIN,NGAS,NGSSH(1:NGAS,1:nSym),IGSOCCX(1:NGAS,1:2))
  ! partition of each input space (0: no orbitals, dropped)
  k = 0
  do g=1,NGAS
    iPart(g) = 0
    if (sum(NGSSH(g,1:nSym)) == 0) cycle
    k = k+1
    iPart(g) = k
  end do
  ! HEXS (maximum occupation) and DEXS (maximum - 1) removals
  if (Space_Removals(HEXS_DEXS_Inp)) then
    call mma_allocate(NMx,max(1,CI_Lib_Space(iState)%Space%nPart),Label='NMx')
    call Space_Max_Occ(CI_Lib_Space(iState)%Space,NMx)
    do i=1,HEXS_DEXS_Inp%nHEXS
      g = HEXS_DEXS_Inp%iHEXS(i)
      if (iPart(g) > 0) call Space_Remove(CI_Lib_Space(iState)%Space,iPart(g),NMx(iPart(g)))
    end do
    do i=1,HEXS_DEXS_Inp%nDEXS
      g = HEXS_DEXS_Inp%iDEXS(i)
      if (iPart(g) > 0) call Space_Remove(CI_Lib_Space(iState)%Space,iPart(g),NMx(iPart(g))-1)
    end do
    call mma_deallocate(NMx)
  end if
  if (.not. CI_Verify('ANY')) return

  call Space_Print(CI_Lib_Space(iState)%Space)
  ! GAS: no RAS description to compare with
  if (iDoGAS) return
  ! the RAS description (as CI_Setup_RAS builds it), with its empty
  ! partitions dropped (their lower bound merged into the previous one): the
  ! same partitions, the same lower bounds (after tightening to the physical
  ! ones), no upper bounds, the same levels
  call RAS_Partitions(nSym,NACTEL,nRs1(1:nSym),nRs2(1:nSym),nRs3(1:nSym),nHole1,nElec3,.false.,nRsPrt,nRas,nRasEl)
  OK = (CI_Lib_Space(iState)%Space%nLev == sum(nAsh(1:nSym)))
  k = 0
  nBelow = 0
  do i=1,nRsPrt
    if (sum(nRas(1:nSym,i)) == 0) then
      if (k > 0) MinEO(k) = max(MinEO(k),nRasEl(i))
      cycle
    end if
    k = k+1
    if (k > CI_Lib_Space(iState)%Space%nPart) then
      OK = .false.
      exit
    end if
    OK = OK .and. all(CI_Lib_Space(iState)%Space%nOrb(1:nSym,k) == nRas(1:nSym,i))
    MinEO(k) = nRasEl(i)
  end do
  OK = OK .and. (k == CI_Lib_Space(iState)%Space%nPart)
  if (OK) then
    do k=1,CI_Lib_Space(iState)%Space%nPart
      nBelow = nBelow+sum(CI_Lib_Space(iState)%Space%nOrb(1:nSym,k))
      nAbove = sum(CI_Lib_Space(iState)%Space%nOrb(1:nSym,k+1:CI_Lib_Space(iState)%Space%nPart))
      MinR = max(MinEO(k),0,NACTEL-2*nAbove)
      MaxR = min(NACTEL,2*nBelow)
      if (k == CI_Lib_Space(iState)%Space%nPart) then
        MinR = NACTEL
        MaxR = NACTEL
      end if
      OK = OK .and. (CI_Lib_Space(iState)%Space%MinEl(k) == MinR) .and. (CI_Lib_Space(iState)%Space%MaxEl(k) == MaxR)
    end do
    ! the levels: partition by partition, within each by symmetry
    iLev = 0
    do i=1,nRsPrt
      do iSym=1,nSym
        OK = OK .and. all(CI_Lib_Space(iState)%Space%LevSym(iLev+1:iLev+nRas(iSym,i)) == iSym)
        iLev = iLev+nRas(iSym,i)
      end do
    end do
  end if
  if (.not. OK) then
    write(u6,'(1X,A)') 'CI_Space_Setup: the CI space differs from the RAS description (nRsPrt, nRas, nRasEl)'
    call Abend()
  end if
  write(u6,'(1X,A)') 'CI_Space_Setup: CI space verified against the RAS description'
end subroutine CI_Space_Setup

!> The split graph of the CI state iState from CI_Lib_Space(iState)%Space (levels partition by
!> partition and within each by symmetry, the identity as orbital -> level
!> map): CAS/RAS as RAS graph (CI_Setup_RAS); GAS with the upper bounds, plus
!> the relaxed space (CI_SG_Rel_Space: the bounds widened by one electron at
!> every boundary), in which the CI interface evaluates the products.
subroutine CI_Lib_Graph_Setup(iState)
  integer(kind=iwp), intent(in) :: iState
  integer(kind=iwp) :: iq, Level(MxLev), nLev, NSM(MxLev)

  nLev = CI_Lib_Space(iState)%Space%nLev
  do iq=1,MxLev
    Level(iq) = iq
  end do
  NSM(:) = 0
  NSM(1:nLev) = CI_Lib_Space(iState)%Space%LevSym(1:nLev)
  if (iDoGAS) then
    call CI_SG_Setup_Space(iState,CI_Lib_Space(iState)%Space,nSym,nActEl,iSpin,STSym,Level,Level,NSM,1)
  else
    call CI_Setup_RAS(iState,nSym,nActEl,iSpin,STSym,nRs1(1:nSym),nRs2(1:nSym),nRs3(1:nSym),nHole1,nElec3,.false.,nLev, &
                      Level(1:nLev),Level(1:nLev),NSM(1:nLev),'FULL')
  end if
end subroutine CI_Lib_Graph_Setup

!> GAS: the graph of the state iState from the CI space Space (upper bounds
!> included), and the relaxed space CI_SG_Rel_Space (CI_Lib_Space(iState)%iRel):
!> the cumulative bounds of every inner boundary widened by nWiden electrons.
!> A product of excitation operators evaluated in the relaxed space, as
!> (E_1..E_k |Bra>)^T (E_1..E_m |Ket>) with Bra, Ket in the GAS space P, is
!> exact if nWiden >= max(k, max_{j=1..m} min(j,k+m-j)): one E_pq moves one
!> electron, so it changes every cumulative count by at most 1; the distance
!> of a vector from P (the largest violation of a bound) grows by at most 1
!> per operator. The bra vector lies within distance k; the ket vector after
!> j operators lies within distance j and is needed only within distance
!> k+m-j (the remaining m-j operators cannot bring anything farther back to
!> the bra), and P_d E_pq P_(d+1) = P_d E_pq. So: nWiden = 1 for the 2-RDM,
!> G3/F3 (k = 1, m = 2) and the transition 3-RDM, 2 for products of four.
subroutine CI_SG_Setup_Space(iState,Space,nS,nEl,iSp,LSym,Level,L2Act,NSM,nWiden)
  integer(kind=iwp), intent(in) :: iState, nS, nEl, iSp, LSym, Level(MxLev), L2Act(MxLev), NSM(MxLev), nWiden
  type(CI_Space), intent(in) :: Space
  integer(kind=iwp) :: k, nP
  integer(kind=iwp), allocatable :: MaxR(:), MinR(:), nRasG(:,:)

  nP = Space%nPart
  call mma_allocate(nRasG,MxSym,nP,Label='nRasG')
  nRasG(:,:) = 0
  nRasG(1:nS,:) = Space%nOrb(1:nS,1:nP)
  call CI_Setup_SG(iState,nS,nEl,iSp,LSym,nRasG,Space%MinEl,nP,Level,L2Act,Space%nLev,NSM,'FULL',nRasMx=Space%MaxEl)
  call mma_allocate(MinR,nP,Label='MinR')
  call mma_allocate(MaxR,nP,Label='MaxR')
  do k=1,nP
    if (k < nP) then
      MinR(k) = max(0,Space%MinEl(k)-nWiden)
      MaxR(k) = min(nEl,Space%MaxEl(k)+nWiden)
    else
      MinR(k) = Space%MinEl(k)
      MaxR(k) = Space%MaxEl(k)
    end if
  end do
  call CI_Setup_SG(CI_SG_Rel_Space,nS,nEl,iSp,LSym,nRasG,MinR,nP,Level,L2Act,Space%nLev,NSM,'FULL',nRasMx=MaxR)
  CI_Lib_Space(iState)%iRel = CI_SG_Rel_Space
  call mma_deallocate(MaxR)
  call mma_deallocate(MinR)
  call mma_deallocate(nRasG)
end subroutine CI_SG_Setup_Space

!> A program's own GAS state (CASPT2): the graph of state iState from the CI
!> space of its reference (the CI-space record), with the level maps of the
!> program (Level: orbital -> level, L2Act: level -> orbital, NSM: symmetry
!> of each level; both must follow Space%LevSym and Space%LevPart), and the relaxed space of
!> width nWiden (see CI_SG_Setup_Space), in which the program applies its
!> products (CI_Lib_Prod_State, CI_Lib_Prod_Embed). Only one such state per
!> process (the relaxed space is a single slot). Freed by CI_Lib_Space_Free.
subroutine CI_Lib_Setup_Space(iState,Space,LSym,Level,L2Act,NSM,nWiden)
  integer(kind=iwp), intent(in) :: iState, LSym, Level(MxLev), L2Act(MxLev), NSM(MxLev), nWiden
  type(CI_Space), intent(in) :: Space
  integer(kind=iwp) :: iLev, iOrb, iSym, k
  if (CI_Lib_Space(CI_SG_Rel_Space)%Active) &
    call SysAbendMsg('CI_Lib_Setup_Space','the relaxed space is already in use','(one GAS state per process)')
  if (any(NSM(1:Space%nLev) /= Space%LevSym(1:Space%nLev))) &
    call SysAbendMsg('CI_Lib_Setup_Space','the level symmetries differ from those of the CI space','')
  ! the orbital of every level (L2Act: active orbitals numbered symmetry by
  ! symmetry, within a symmetry partition by partition) is in the partition
  ! of the level
  do iLev=1,Space%nLev
    iOrb = L2Act(iLev)
    iSym = 1
    do while (iOrb > sum(Space%nOrb(iSym,1:Space%nPart)))
      iOrb = iOrb-sum(Space%nOrb(iSym,1:Space%nPart))
      iSym = iSym+1
    end do
    k = 1
    do while (iOrb > sum(Space%nOrb(iSym,1:k)))
      k = k+1
    end do
    if ((iSym /= Space%LevSym(iLev)) .or. (k /= Space%LevPart(iLev))) &
      call SysAbendMsg('CI_Lib_Setup_Space','the level order differs from the partitions of the CI space','')
  end do
  call CI_Lib_Set_Space(iState,Space)
  call CI_SG_Setup_Space(iState,Space,Space%nSym,Space%nActEl,Space%iSpin,LSym,Level,L2Act,NSM,nWiden)
end subroutine CI_Lib_Setup_Space

!> CI_Lib_Space(iState)%Space := a copy of Space with mma allocations (freed
!> by CI_Lib_Space_Free). Called directly for a CAS or RAS state that the
!> program has set up itself, if it has HEXS/DEXS removals (CI_HEXS_Setup).
subroutine CI_Lib_Set_Space(iState,Space)
  integer(kind=iwp), intent(in) :: iState
  type(CI_Space), intent(in) :: Space
  integer(kind=iwp) :: Rec(Space_Rec_Len)
  logical(kind=iwp) :: GAS
  call Space_Pack(Space,.true.,Space_Rec_Len,Rec)
  call Space_Unpack(Space_Rec_Len,Rec,CI_Lib_Space(iState)%Space,GAS)
end subroutine CI_Lib_Set_Space

!> Free a state of CI_Lib_Setup_Space (or any state of the program: then the
!> same as CI_Free_State): the relaxed space, its maps, the copy of the CI
!> space and the state.
subroutine CI_Lib_Space_Free(iState)
  integer(kind=iwp), intent(in) :: iState
  if (CI_Lib_Space(iState)%iRel > 0) then
    call CI_Free_State(CI_Lib_Space(iState)%iRel)
    CI_Lib_Space(iState)%iRel = 0
    call CI_SG_Rel_Free()
  end if
  if (iState == iState_HEXS) call CI_HEXS_Free()
  call Space_Free(CI_Lib_Space(iState)%Space)
  call CI_Free_State(iState)
end subroutine CI_Lib_Space_Free

!> The state in which products of excitation operators of state iState are
!> evaluated: its relaxed space for GAS, else the state itself.
function CI_Lib_Prod_State(iState) result(iP)
  integer(kind=iwp), intent(in) :: iState
  integer(kind=iwp) :: iP
  iP = iState
  if (CI_Lib_Space(iState)%iRel > 0) iP = CI_Lib_Space(iState)%iRel
end function CI_Lib_Prod_State

!> XP = the vector X (symmetry LSM, length n) of state iState in the space of
!> CI_Lib_Prod_State(iState) (length nP; zero outside the GAS space).
subroutine CI_Lib_Prod_Embed(iState,LSM,n,X,nP,XP)
  integer(kind=iwp), intent(in) :: iState, LSM, n, nP
  real(kind=wp), intent(in) :: X(n)
  real(kind=wp), intent(out) :: XP(nP)
  if (CI_Lib_Space(iState)%iRel > 0) then
    call CI_SG_Rel_Embed(iState,LSM,n,X,XP)
  else
    if (nP /= n) call SysAbendMsg('CI_Lib_Prod_Embed','vector lengths differ','')
    XP(:) = X(:)
  end if
end subroutine CI_Lib_Prod_Embed

!> GAS state iState: how E_pq changes the electron counts N(1..k) of its
!> partitions (the inner boundaries k = 1..nPart-1). It moves one electron
!> from the partition of level q to that of level p, so E_pq|Psi> lies in the
!> box P + Shift(:,iShift(p,q)): the bounds of the GAS space P shifted by -1,
!> 0 or 1 at each boundary. Shift(:,1) = 0: p and q in the same partition.
!> nOver: the largest number of boxes P + s that one box P + s' + s" overlaps
!> (1 if the electron numbers of the partitions are fixed).
subroutine CI_Lib_Prod_Shifts(iState,iShift,Shift,nOver)
  integer(kind=iwp), intent(in) :: iState
  integer(kind=iwp), allocatable, intent(out) :: iShift(:,:), Shift(:,:)
  integer(kind=iwp), intent(out) :: nOver
  integer(kind=iwp) :: i, iP, iQ, j, k, kP, kQ, n, nLev, nP, nS
  integer(kind=iwp), allocatable :: iPair(:,:)
  nLev = CI_Lib_Space(iState)%Space%nLev
  nP = CI_Lib_Space(iState)%Space%nPart
  call mma_allocate(iPair,nP,nP,Label='iPair')
  call mma_allocate(iShift,nLev,nLev,Label='iShift')
  call mma_allocate(Shift,max(1,nP-1),1+nP*(nP-1),Label='Shift')
  Shift(:,:) = 0
  iPair(:,:) = 1
  nS = 1
  do kQ=1,nP
    do kP=1,nP
      if (kP == kQ) cycle
      nS = nS+1
      iPair(kP,kQ) = nS
      if (kP < kQ) then
        Shift(kP:kQ-1,nS) = 1
      else
        Shift(kQ:kP-1,nS) = -1
      end if
    end do
  end do
  do iQ=1,nLev
    do iP=1,nLev
      iShift(iP,iQ) = iPair(CI_Lib_Space(iState)%Space%LevPart(iP),CI_Lib_Space(iState)%Space%LevPart(iQ))
    end do
  end do
  call mma_deallocate(iPair)
  nOver = 1
  do j=1,nS
    do i=1,j
      n = 0
      do k=1,nS
        if (CI_Lib_Prod_Allowed(iState,Shift(:,i)+Shift(:,j)-Shift(:,k))) n = n+1
      end do
      nOver = max(nOver,n)
    end do
  end do
end subroutine CI_Lib_Prod_Shifts

!> Can operators that change the electron counts of the partitions by Net
!> (in total) connect two states of the GAS space P of state iState? If not,
!> any product of them, in any order, has a zero matrix element there.
!> P and P + Net share a value of every count.
function CI_Lib_Prod_Allowed(iState,Net) result(OK)
  integer(kind=iwp), intent(in) :: iState, Net(:)
  logical(kind=iwp) :: OK
  integer(kind=iwp) :: k
  OK = .true.
  do k=1,CI_Lib_Space(iState)%Space%nPart-1
    if (abs(Net(k)) > CI_Lib_Space(iState)%Space%MaxEl(k)-CI_Lib_Space(iState)%Space%MinEl(k)) OK = .false.
  end do
end function CI_Lib_Prod_Allowed

!> Box(s,iSym): the CSFs of symmetry iSym of CI_Lib_Prod_State(iState) in the
!> box P + Shift(:,s) (CI_Lib_Prod_Shifts); %nCSF = 0 if there are none.
!> SG_Box_Gather picks them from a CI vector. Free: CI_Lib_Prod_Boxes_Free.
subroutine CI_Lib_Prod_Boxes(iState,Shift,Box)
  integer(kind=iwp), intent(in) :: iState, Shift(:,:)
  type(SG_Box_Type), allocatable, intent(out) :: Box(:,:)
  integer(kind=iwp) :: iPrd, iSym, k, nB, nS, s
  integer(kind=iwp), allocatable :: LevB(:)
  nB = CI_Lib_Space(iState)%Space%nPart-1
  nS = CI_Lib_Space(iState)%Space%nSym
  iPrd = CI_Lib_Prod_State(iState)
  call mma_allocate(LevB,max(1,nB),Label='LevB')
  do k=1,nB
    LevB(k) = count(CI_Lib_Space(iState)%Space%LevPart(1:CI_Lib_Space(iState)%Space%nLev) <= k,kind=iwp)
  end do
  call mma_allocate(Box,size(Shift,2,kind=iwp),nS,Label='Box')
  do iSym=1,nS
    do s=1,size(Shift,2,kind=iwp)
      call SG_Box_Setup(iPrd,iSym,nB,LevB,CI_Lib_Space(iState)%Space%MinEl(1:nB)+Shift(1:nB,s), &
                        CI_Lib_Space(iState)%Space%MaxEl(1:nB)+Shift(1:nB,s),Box(s,iSym))
    end do
  end do
  call mma_deallocate(LevB)

# include "macros.fh"
  unused_proc(mma_allocate(Box,[0,0],[0,0]))
end subroutine CI_Lib_Prod_Boxes

subroutine CI_Lib_Prod_Boxes_Free(Box)
  type(SG_Box_Type), allocatable, intent(inout) :: Box(:,:)
  integer(kind=iwp) :: i, j
  do j=1,size(Box,2,kind=iwp)
    do i=1,size(Box,1,kind=iwp)
      call SG_Box_Free(Box(i,j))
    end do
  end do
  call mma_deallocate(Box)
end subroutine CI_Lib_Prod_Boxes_Free

!> HEXS/DEXS: is a configuration with nOcc(k) electrons in partition k of
!> CI_Lib_Space(iState)%Space removed (the removal rules of the CI space)?
function CI_HEXS_Removed(iState,nOcc) result(Rem)
  integer(kind=iwp), intent(in) :: iState, nOcc(:)
  logical(kind=iwp) :: Rem
  Rem = .not. Space_Allowed(CI_Lib_Space(iState)%Space,nOcc(1:CI_Lib_Space(iState)%Space%nPart))
end function CI_HEXS_Removed

!> HEXS/DEXS: the kept CSFs of symmetry STSym in the split-graph basis, from
!> the SGUGA configurations.
subroutine CI_HEXS_Mask_SG(iState,Keep)
  integer(kind=iwp), intent(in) :: iState
  logical(kind=iwp), intent(out) :: Keep(:)
  integer(kind=iwp) :: iLev, k, nOcc(MxGAS)
  integer(kind=iwp), allocatable :: Occ(:)
  type(SGCnfList), pointer :: Cnf
  Cnf => SG_Cnf_List(iState,CI_Lib_Space(iState)%STSym)
  call mma_allocate(Occ,max(1,Cnf%nLev),Label='CI_HEXS_Occ')
  Keep(:) = .true.
  do k=1,Cnf%nCnf
    call SG_Cnf_Occ(Cnf,k,Occ)
    nOcc(:) = 0
    do iLev=1,Cnf%nLev
      nOcc(CI_Lib_Space(iState)%Space%LevPart(iLev)) = nOcc(CI_Lib_Space(iState)%Space%LevPart(iLev))+Occ(iLev)
    end do
    if (CI_HEXS_Removed(iState,nOcc)) Keep(Cnf%iCSF(Cnf%iOff(k)+1:Cnf%iOff(k+1))) = .false.
  end do
  call mma_deallocate(Occ)
end subroutine CI_HEXS_Mask_SG

!> HEXS/DEXS: the kept CSFs in the basis of Faroald (Faroald_CITrans), from its
!> configurations (the orbitals of Faroald are the levels).
subroutine CI_HEXS_Mask_Faro(iState,nLev,Keep)
  integer(kind=iwp), intent(in) :: iState, nLev
  logical(kind=iwp), intent(out) :: Keep(:)
  integer(kind=iwp) :: iLev, k, k1, nc, nd, nOcc(MxGAS)
  integer(kind=iwp), allocatable :: da(:), db(:)
  real(kind=wp), allocatable :: cf(:,:)
  Keep(:) = .true.
  k = 1
  do while (k <= size(Keep,kind=iwp))
    call Faro_conf_dets(k,k1,nc,nd,da,db,cf)
    nOcc(:) = 0
    do iLev=1,nLev
      if (btest(da(1),iLev-1)) nOcc(CI_Lib_Space(iState)%Space%LevPart(iLev)) = nOcc(CI_Lib_Space(iState)%Space%LevPart(iLev))+1
      if (btest(db(1),iLev-1)) nOcc(CI_Lib_Space(iState)%Space%LevPart(iLev)) = nOcc(CI_Lib_Space(iState)%Space%LevPart(iLev))+1
    end do
    if (CI_HEXS_Removed(iState,nOcc)) Keep(k1:k1+nc-1) = .false.
    k = k1+nc
    call mma_deallocate(da)
    call mma_deallocate(db)
    call mma_deallocate(cf)
  end do
end subroutine CI_HEXS_Mask_Faro

!> HEXS/DEXS: the masks of the kept CSFs (end of CI_Lib_Setup_Input; by the
!> program after CI_Lib_Initialize if it has set up the state itself). Without
!> Lucia the number of kept CSFs (CI_Lib_Space%nCSF_Kept) comes from here (the
!> program caps its explicit subspace with it); with Lucia they are compared.
subroutine CI_HEXS_Setup(iState)
  integer(kind=iwp), intent(in) :: iState
  integer(kind=iwp) :: nCSF, nKeep
  call CI_HEXS_Free()
  ! the removals are part of the CI space (CI_Space_Setup)
  if (CI_Lib_Space(iState)%Space%nRem <= 0) return
  iState_HEXS = iState
  nCSF = CI_Lib_Space(iState)%nCSF(CI_Lib_Space(iState)%STSym)
  ! (SGUGA covers CAS and RAS directly, GAS through the relaxed space; a
  ! state of the program has its tables only if SGUGA is the library)
  if (((iState == iState_Input) .or. (CI_Lib_Selected == CI_Lib_SGUGA)) .and. &
      ((.not. iDoGAS) .or. (CI_Lib_Space(iState)%iRel > 0))) then
    call mma_allocate(CI_HEXS_Keep_SG,nCSF,Label='CI_HEXS_Keep_SG')
    call CI_HEXS_Mask_SG(iState,CI_HEXS_Keep_SG)
  end if
  if (CI_Lib_Selected == CI_Lib_SGUGA) then
    call mma_allocate(CI_HEXS_Keep,nCSF,Label='CI_HEXS_Keep')
    CI_HEXS_Keep(:) = CI_HEXS_Keep_SG(:)
  else if (CI_Lib_Selected == CI_Lib_Faroald) then
    call mma_allocate(CI_HEXS_Keep,nCSF,Label='CI_HEXS_Keep')
    call CI_HEXS_Mask_Faro(iState,CI_Lib_Space(iState)%Space%nLev,CI_HEXS_Keep)
  end if
  if (allocated(CI_HEXS_Keep)) then
    nKeep = count(CI_HEXS_Keep,kind=iwp)
  else if (allocated(CI_HEXS_Keep_SG)) then
    nKeep = count(CI_HEXS_Keep_SG,kind=iwp)
  else
    return
  end if
  write(u6,'(1X,A,I0,A,I0,A)') 'HEXS/DEXS: ',nKeep,' of ',nCSF,' CSFs kept'
  if ((iState /= iState_Input) .or. (.not. Lucia_Active)) then
    CI_Lib_Space(iState)%nCSF_Kept = nKeep
  else if (nKeep /= CI_Lib_Space(iState)%nCSF_Kept) then
    write(u6,'(1X,A,I0)') 'HEXS/DEXS: Lucia keeps (nCSF_HEXS) ',CI_Lib_Space(iState)%nCSF_Kept
  end if
end subroutine CI_HEXS_Setup

!> Free the HEXS/DEXS masks (safe to call in any case).
subroutine CI_HEXS_Free()
  call mma_deallocate(CI_HEXS_Keep,safe='*')
  call mma_deallocate(CI_HEXS_Keep_SG,safe='*')
  iState_HEXS = 0
end subroutine CI_HEXS_Free

!> HEXS/DEXS: v := P v (zero on the removed CSFs), if the mask is set and
!> matches v.
subroutine CI_HEXS_Proj(Keep,v)
  logical(kind=iwp), allocatable, intent(in) :: Keep(:)
  real(kind=wp), intent(inout) :: v(:)
  if (.not. allocated(Keep)) return
  if (size(Keep,kind=iwp) /= size(v,kind=iwp)) return
  where (.not. Keep) v = Zero
end subroutine CI_HEXS_Proj

!> SGM = SGM + CPQ E_pq CI for the CI state iState: CI of symmetry ISYCI,
!> SGM of symmetry Mul(ISYCI,Sym(p,q)), both in the order of the files
!> (the split-graph order of CI_Lib_Space(iState)); IP, IQ are levels of
!> the state's graph. CI_Tag (optional): the same tag for every call on an
!> unchanged CI, so that the library may reuse intermediates; a new tag
!> (CI_New_Tag) whenever CI changes, CI_No_Reuse for a vector used
!> once; without it the vector is recognized by its contents. Only the
!> split-graph library (SGUGA) has it; any other selection stops.
subroutine CI_Lib_Epq_Psi(iState,IP,IQ,CPQ,ISYCI,CI,SGM,CI_Tag)
  integer(kind=iwp), intent(in) :: iState, IP, IQ, ISYCI
  real(kind=wp), intent(in) :: CPQ, CI(*)
  real(kind=wp), intent(inout) :: SGM(*)
  integer(kind=iwp), intent(in), optional :: CI_Tag
  if (CI_Lib_Selected == CI_Lib_SGUGA) then
    call CI_Epq_Psi(iState,IP,IQ,CPQ,ISYCI,CI,SGM,CI_Tag)
  else
    call SysAbendMsg('CI_Lib_Epq_Psi','E_pq|Psi> is not available in the CI library',trim(Lib_Name(CI_Lib_Selected)))
  end if
end subroutine CI_Lib_Epq_Psi

!> E_pq products on the GPU (split-graph library, builds with CUDA): a work
!> matrix V of nCol columns of length nRow (>= the largest nCSF of the state;
!> set to zero) on the device, for the vectors of the CI state iState in the
!> order of the files. OK if the GPU takes the work: the library is SGUGA,
!> the program allowed the GPU (CI_Lib_Set_GPU, applied here as in
!> CI_Lib_Initialize), the space is not small. The other CI_Lib_Work calls
!> return OK = .false. if the GPU could not do their part; the caller then
!> does the work on the CPU. End with CI_Lib_Work_End (also after a failure).
subroutine CI_Lib_Work_Begin(iState,nRow,nCol,OK)
  integer(kind=iwp), intent(in) :: iState, nRow, nCol
  logical(kind=iwp), intent(out) :: OK
  OK = .false.
  if (CI_Lib_Selected /= CI_Lib_SGUGA) return
  call SG_GPU_Config(CI_Lib_GPU,GPU_Min('MOLCAS_SGUGA_GPU_MIN'))
  call SG_GPU_Work_Begin(EXS(iState),nRow,nCol,OK)
end subroutine CI_Lib_Work_Begin

!> V(1:n,iCol) = X (CI_Lib_Work_Begin).
subroutine CI_Lib_Work_Put(iCol,n,X,OK)
  integer(kind=iwp), intent(in) :: iCol, n
  real(kind=wp), intent(in) :: X(n)
  logical(kind=iwp), intent(out) :: OK
  call SG_GPU_Work_Put(iCol,n,X,OK)
end subroutine CI_Lib_Work_Put

!> V(:,iDst+k-k1) = E_{IP(k),IQ(k)} V(:,iSrc), k = k1..k2 (CI_Lib_Work_Begin),
!> V(:,iSrc) of symmetry ISYCI; IP, IQ: nE pairs of levels of the state's
!> graph, all of symmetry ijSym, kept on the device under the label iList (>=
!> 1): every call with the same iList, ISYCI and ijSym must give the same
!> list. The columns written are set to zero first; iSrc is not one of them.
subroutine CI_Lib_Work_Epq(iState,iList,ISYCI,ijSym,nE,IP,IQ,k1,k2,iSrc,iDst,OK)
  integer(kind=iwp), intent(in) :: iState, iList, ISYCI, ijSym, nE, IP(nE), IQ(nE), k1, k2, iSrc, iDst
  logical(kind=iwp), intent(out) :: OK
  call SG_GPU_Work_Epq(SGS(iState),CIS(iState),EXS(iState),iList,ISYCI,ijSym,nE,IP,IQ,k1,k2,iSrc,iDst,OK)
end subroutine CI_Lib_Work_Epq

!> V(:,iDst) += sum_{k=k1..k2} E_{IP(k),IQ(k)} V(:,iSrc+k-k1)
!> (CI_Lib_Work_Begin), the operator list as in CI_Lib_Work_Epq (the same
!> list under the same iList, ISYCI and ijSym), V(:,iSrc..) of symmetry
!> ISYCI; iDst is not one of the source columns.
subroutine CI_Lib_Work_Epq_Acc(iState,iList,ISYCI,ijSym,nE,IP,IQ,k1,k2,iSrc,iDst,OK)
  integer(kind=iwp), intent(in) :: iState, iList, ISYCI, ijSym, nE, IP(nE), IQ(nE), k1, k2, iSrc, iDst
  logical(kind=iwp), intent(out) :: OK
  call SG_GPU_Work_Epq_Acc(SGS(iState),CIS(iState),EXS(iState),iList,ISYCI,ijSym,nE,IP,IQ,k1,k2,iSrc,iDst,OK)
end subroutine CI_Lib_Work_Epq_Acc

!> V(1:n,iC:iC+nC-1) = Beta V(1:n,iC:iC+nC-1) + V(1:n,iA:iA+k-1) op(M)
!> (CI_Lib_Work_Begin): op(M) = M (k x nC), or with TransM M^T (M of nC x
!> k), M on the host; k = 0: only the scaling by Beta (Beta = 0: zero; pass
!> TransM = .true. there, M of size zero). The columns iC.. do not overlap the
!> columns iA.. .
subroutine CI_Lib_Work_Gemm(n,iA,k,TransM,M,ldM,nC,Beta,iC,OK)
  integer(kind=iwp), intent(in) :: n, iA, k, ldM, nC, iC
  logical(kind=iwp), intent(in) :: TransM
  real(kind=wp), intent(in) :: M(ldM,merge(k,nC,TransM)), Beta
  logical(kind=iwp), intent(out) :: OK
  call SG_GPU_Work_Gemm(n,iA,k,TransM,M,ldM,nC,Beta,iC,OK)
end subroutine CI_Lib_Work_Gemm

!> X = V(1:n,iCol) (CI_Lib_Work_Begin).
subroutine CI_Lib_Work_Get(iCol,n,X,OK)
  integer(kind=iwp), intent(in) :: iCol, n
  real(kind=wp), intent(inout) :: X(n)
  logical(kind=iwp), intent(out) :: OK
  call SG_GPU_Work_Get(iCol,n,X,OK)
end subroutine CI_Lib_Work_Get

!> V(1:n,iDst+j) = (V(1:n,iDiag)-Shift(j+1)) V(1:n,iSrc+j), j = 0..nCol-1
!> (CI_Lib_Work_Begin; iSrc = iDst or the columns apart).
subroutine CI_Lib_Work_DMul(iDiag,n,nCol,iSrc,iDst,Shift,OK)
  integer(kind=iwp), intent(in) :: iDiag, n, nCol, iSrc, iDst
  real(kind=wp), intent(in) :: Shift(nCol)
  logical(kind=iwp), intent(out) :: OK
  call SG_GPU_Work_DMul(iDiag,n,nCol,iSrc,iDst,Shift,OK)
end subroutine CI_Lib_Work_DMul

!> R(1:nA,1:nB) = V(1:n,iA:iA+nA-1)^T V(1:n,iB:iB+nB-1) (CI_Lib_Work_Begin).
subroutine CI_Lib_Work_Dot(n,iA,nA,iB,nB,R,ldR,OK)
  integer(kind=iwp), intent(in) :: n, iA, nA, iB, nB, ldR
  real(kind=wp), intent(inout) :: R(ldR,nB)
  logical(kind=iwp), intent(out) :: OK
  call SG_GPU_Work_Dot(n,iA,nA,iB,nB,R,ldR,OK)
end subroutine CI_Lib_Work_Dot

!> Free the work matrix (CI_Lib_Work_Begin).
subroutine CI_Lib_Work_End()
  call SG_GPU_Work_End()
end subroutine CI_Lib_Work_End

!> S = H C (S is overwritten, never accumulated) for the CI state iState
!> (its CI space, CI_Lib_Space(iState)), C of symmetry iCSym (nC = nCSF(iCSym)),
!> S of symmetry iSSym (nS = nCSF(iSSym)), both in the CSF basis of the
!> selected library (CI_Lib_Selected). That basis is the library's own and differs
!> between the libraries; only CI_Lib_File_To_Basis and
!> CI_Lib_Basis_To_File map it to the order of the files. H is an
!> active-space operator of symmetry iOp = Mul(iCSym,iSSym), with no core
!> energy:
!>   H = sum_tu h_tu E_tu + 1/2 sum_tuvx g_tuvx (E_tu E_vx - delta_uv E_tx)
!> h_tu are the one-body integrals of H as written (for RASSCF the active
!> block of the inactive Fock matrix); the libraries form
!> k_tu = h_tu - 1/2 sum_v g_tvvu themselves.
!> iOpSpin = 0: singlet E_tu; iOpSpin = 1: a+_ta a_ua - a+_tb a_ub
!> (one-body only, Have_2_el = .false., not with Square).
!> Active orbitals: nAct = sum(nAsh), in symmetry order (all active
!> orbitals of irrep 1, then irrep 2, ...; RAS1, RAS2, RAS3 inside each
!> irrep).
!> Square = .false. (H Hermitian):
!>   TU(iTri(t,u)) = h_tu, the full triangle, nTU = nTri(nAct), not
!>   symmetry-compressed; elements outside the operator symmetry
!>   (Mul(Sym(t),Sym(u)) /= iOp) are set to zero by the caller.
!>   TUVX(iTri(iTri(t,u),iTri(v,x))) = g_tuvx = (tu|vx), the full
!>   triangle, nTUVX = nTri(nTri(nAct)), not symmetry-compressed; zero
!>   outside the operator symmetry likewise.
!> Square = .true. (H not Hermitian; time-dependent response):
!>   TU((u-1)*nAct+t) = h_tu, the full square matrix, nTU = nAct**2;
!>   TUVX(iTri(tu,vx)) = g_tuvx with the square pair index
!>   tu = (u-1)*nAct+t, nTUVX = nTri(nAct**2); g(tu,vx) = g(vx,tu) is
!>   assumed (the iTri packing).
!> Have_2_el = .false.: one-body operator only, TUVX not referenced (a
!> dummy of size 1 may be passed).
!> HEXS/DEXS: projected (P H P) for the state from the CI input with
!> HEXS/DEXS, in its symmetry; otherwise no projection.
!> Scratch: the libraries keep their own work space (freed by
!> CI_Lib_Close).
subroutine CI_Lib_Sigma(iState,iOpSpin,iCSym,iSSym,Square,Have_2_el,nTU,TU,nTUVX,TUVX,nC,C,nS,S)
  integer(kind=iwp), intent(in) :: iState, iOpSpin, iCSym, iSSym, nTU, nTUVX, nC, nS
  logical(kind=iwp), intent(in) :: Square, Have_2_el
  real(kind=wp), intent(in) :: TU(nTU), TUVX(nTUVX), C(nC)
  real(kind=wp), intent(out) :: S(nS)
  real(kind=wp), allocatable :: CM(:)
  call Check_Op('CI_Lib_Sigma',iOpSpin,Have_2_el,Square)
  ! HEXS/DEXS (the state from the CI input, its symmetry): P H P, the vector
  ! and the result projected on the kept CSFs (CI_HEXS_Keep; Lucia does it
  ! itself, its mask is not allocated)
  if ((iState == iState_HEXS) .and. allocated(CI_HEXS_Keep) .and. (iCSym == CI_Lib_Space(iState)%STSym) .and. &
      (iSSym == CI_Lib_Space(iState)%STSym)) then
    call mma_allocate(CM,nC,Label='CI_HEXS_CM')
    CM(:) = C(:)
    call CI_HEXS_Proj(CI_HEXS_Keep,CM)
    call Lib_Sigma_Run(iState,iOpSpin,iCSym,iSSym,Square,Have_2_el,nTU,TU,nTUVX,TUVX,nC,CM,nS,S)
    call CI_HEXS_Proj(CI_HEXS_Keep,S)
    call mma_deallocate(CM)
  else
    call Lib_Sigma_Run(iState,iOpSpin,iCSym,iSSym,Square,Have_2_el,nTU,TU,nTUVX,TUVX,nC,C,nS,S)
  end if
end subroutine CI_Lib_Sigma

!> CI_Lib_Sigma for the selected library
subroutine Lib_Sigma_Run(iState,iOpSpin,iCSym,iSSym,Square,Have_2_el,nTU,TU,nTUVX,TUVX,nC,C,nS,S)
  integer(kind=iwp), intent(in) :: iState, iOpSpin, iCSym, iSSym, nTU, nTUVX, nC, nS
  logical(kind=iwp), intent(in) :: Square, Have_2_el
  real(kind=wp), intent(in) :: TU(nTU), TUVX(nTUVX), C(nC)
  real(kind=wp), intent(out) :: S(nS)
  select case (CI_Lib_Selected)
    case (CI_Lib_SGUGA)
      if (iOpSpin /= 0) call Not_Yet('CI_Lib_Sigma','triplet operators')
      call CI_SG_Sigma_Act(iState,iCSym,iSSym,Square,Have_2_el,nTU,TU,nTUVX,TUVX,nC,C,nS,S)
    case (CI_Lib_Faroald)
      if (iOpSpin /= 0) call Not_Yet('CI_Lib_Sigma','triplet operators')
      call CI_Faro_Sigma_Act(iState,iCSym,iSSym,Square,Have_2_el,nTU,TU,nTUVX,TUVX,nC,C,nS,S)
    case (CI_Lib_MCLR_Lucia)
      call MCLR_Lucia_Sigma_Act(iState,iOpSpin,iCSym,iSSym,Square,Have_2_el,nTU,TU,nTUVX,TUVX,nC,C,nS,S)
    case (CI_Lib_Lucia)
      if ((iOpSpin /= 0) .or. Square .or. (.not. Have_2_el) .or. (iCSym /= iSSym) .or. (iCSym /= CI_Lib_Space(iState)%STSym)) &
        call Not_Yet('CI_Lib_Sigma','RASSCF''s Lucia for other operators than H in the symmetry of the state')
      call CI_Lucia_Sigma(iState,iCSym,nTU,TU,nTUVX,TUVX,nC,C,S)
    case default
      call Check_Lib('CI_Lib_Sigma')
  end select
end subroutine Lib_Sigma_Run

!> RASSCF's Lucia (CI_Lib_Lucia): S = H C in the symmetry of the state, via
!> its determinant basis (csdtvc), with determinant scratch of this call
subroutine CI_Lucia_Sigma(iState,iSym,nTU,TU,nTUVX,TUVX,n,C,S)
  integer(kind=iwp), intent(in) :: iState, iSym, nTU, nTUVX, n
  real(kind=wp), intent(in) :: TU(nTU), TUVX(nTUVX), C(n)
  real(kind=wp), intent(out) :: S(n)
  integer(kind=iwp) :: IREFSM_Keep, nD, nW
  real(kind=wp), allocatable :: CI_Lucia_C(:), CI_Lucia_S(:)
  ! the determinant scratch, only for this call (peak memory as before)
  nD = CI_Lib_Space(iState)%nDet(iSym)
  nW = max(n,nD)
  call mma_allocate(CI_Lucia_C,nW,Label='CI_Lucia_C')
  call mma_allocate(CI_Lucia_S,nW,Label='CI_Lucia_S')
  IREFSM_Keep = IREFSM
  IREFSM = iSym
  ICSM = iSym
  ISSM = iSym
  ! CSFs -> determinants (CI_Lucia_S is the scratch of the conversion)
  CI_Lucia_C(1:n) = C(1:n)
  CI_Lucia_S(:) = Zero
  call csdtvc(CI_Lucia_C,CI_Lucia_S,1,iSym,0)
  CI_Lucia_C(1:nD) = CI_Lucia_S(1:nD)
  call Lucia_Util('Sigma',CI_Vector=CI_Lucia_C,Sigma_Vector=CI_Lucia_S,nTU=nTU,TU=TU,nTUVX=nTUVX,TUVX=TUVX)
  ! the sigma vector exists on disk (densi_master)
  Sigma_on_disk = .true.
  ! determinants -> CSFs (csdtvc uses its CSF vector as work of nD
  ! elements: through the scratch)
  call csdtvc(CI_Lucia_C,CI_Lucia_S,2,iSym,0)
  S(1:n) = CI_Lucia_C(1:n)
  call mma_deallocate(CI_Lucia_C)
  call mma_deallocate(CI_Lucia_S)
  IREFSM = IREFSM_Keep
  ICSM = IREFSM
  ISSM = IREFSM
end subroutine CI_Lucia_Sigma

!> RASSCF's Lucia (CI_Lib_Lucia): the densities of one state (L = R, the
!> symmetry of the state) from Lucia's DENSI (packed, in level order),
!> brought to the layout of CI_Lib_Dens. The spin density is Lucia's as it
!> is (for singlets Lucia's spin-combination value).
subroutine CI_Lucia_Dens(iState,I12,iOpSpin,iLSym,iRSym,nL,L,nR,R,n1,Rho1,n2,Rho2,Pk)
  integer(kind=iwp), intent(in) :: iState, I12, iOpSpin, iLSym, iRSym, nL, nR, n1, n2
  real(kind=wp), intent(in) :: L(nL), R(nR)
  real(kind=wp), intent(out) :: Rho1(n1), Rho2(n2)
  logical(kind=iwp), intent(in) :: Pk
  integer(kind=iwp) :: N, nP
  logical(kind=iwp) :: Own
  integer(kind=iwp), allocatable :: L2O(:)
  real(kind=wp), allocatable :: CL(:)
  if ((iLSym /= iRSym) .or. (iLSym /= CI_Lib_Space(iState)%STSym) .or. (nL /= nR)) &
    call Not_Yet('CI_Lib_Dens','RASSCF''s Lucia for densities between symmetries')
  if (.not. all(L(:) == R(:))) then
    ! transition densities (one-body): Lucia's DENSI with two vectors gives
    ! DTMP(p+(q-1)*N) = <L|E_qp|R> over the levels
    if ((I12 /= 1) .or. Pk) call Not_Yet('CI_Lib_Dens','RASSCF''s Lucia for two-body or packed transition densities')
    call CI_Lucia_TDens(iState,iOpSpin,nL,L,nR,R,n1,Rho1)
    return
  end if
  N = sum(nAsh(1:nSym))
  nP = nTri_Elem(nTri_Elem(N))
  call CI_Lucia_Work(N,Own)
  call mma_allocate(CL,nL,Label='CL')
  CL(:) = L(:)
  call Lucia_Util('Densi',CI_Vector=CL)
  call mma_deallocate(CL)
  if (Pk) then
    ! Lucia's own layout (only the triangles of DTMP/DSTMP are defined)
    if (iOpSpin == 1) then
      Rho1(1:nTri_Elem(N)) = DSTMP(1:nTri_Elem(N))
    else
      Rho1(1:nTri_Elem(N)) = DTMP(1:nTri_Elem(N))
      if (I12 == 2) then
        Rho2(1:nP) = PTMP(1:nP)
        Rho2(nP+1:2*nP) = PATMP(1:nP)
      end if
    end if
  else
    if (n1 < N**2) call Abend()
    if ((I12 == 2) .and. (n2 < nTri_Elem(N**2))) call Abend()
    call mma_allocate(L2O,N,Label='L2O')
    call CI_Lib_Level_Map(iState,N,L2O)
    if (iOpSpin == 1) then
      call Packed_To_Rho(N,L2O,DSTMP,1,PTMP,PATMP,Rho1,Rho2)
    else
      call Packed_To_Rho(N,L2O,DTMP,I12,PTMP,PATMP,Rho1,Rho2)
    end if
    call mma_deallocate(L2O)
  end if
  if (Own) call CI_Lucia_Work_Free()
end subroutine CI_Lucia_Dens

!> RASSCF's Lucia: the one-body transition density (or its spin part)
!> <L|E_ij|R> in the layout of CI_Lib_Dens, from Lucia's DENSI with two
!> vectors (DTMP(p+(q-1)*N) = <L|E_qp|R> over the levels; a permutation)
subroutine CI_Lucia_TDens(iState,iOpSpin,nL,L,nR,R,n1,Rho1)
  integer(kind=iwp), intent(in) :: iState, iOpSpin, nL, nR, n1
  real(kind=wp), intent(in) :: L(nL), R(nR)
  real(kind=wp), intent(out) :: Rho1(n1)
  integer(kind=iwp) :: N, p, q
  logical(kind=iwp) :: Own
  integer(kind=iwp), allocatable :: L2O(:)
  real(kind=wp), allocatable :: CL(:), CR(:)
  N = sum(nAsh(1:nSym))
  if (n1 < N**2) call Abend()
  call CI_Lucia_Work(N,Own)
  call mma_allocate(CL,nL,Label='CL')
  call mma_allocate(CR,nR,Label='CR')
  CL(:) = L(:)
  CR(:) = R(:)
  call Lucia_Util('Densi',CI_Vector=CR,RVec=CL)
  call mma_deallocate(CR)
  call mma_deallocate(CL)
  call mma_allocate(L2O,N,Label='L2O')
  call CI_Lib_Level_Map(iState,N,L2O)
  do q=1,N
    do p=1,N
      if (iOpSpin == 1) then
        Rho1(L2O(q)+(L2O(p)-1)*N) = DSTMP(p+(q-1)*N)
      else
        Rho1(L2O(q)+(L2O(p)-1)*N) = DTMP(p+(q-1)*N)
      end if
    end do
  end do
  call mma_deallocate(L2O)
  if (Own) call CI_Lucia_Work_Free()
end subroutine CI_Lucia_TDens

!> RASSCF's Lucia: the result arrays of DENSI (lucia_data), allocated here
!> unless the program has them already (Own: allocated here)
subroutine CI_Lucia_Work(N,Own)
  integer(kind=iwp), intent(in) :: N
  logical(kind=iwp), intent(out) :: Own
  integer(kind=iwp) :: nP
  Own = .not. allocated(DTMP)
  if (.not. Own) then
    if (size(DTMP,kind=iwp) < N**2) call Abend()
    return
  end if
  nP = nTri_Elem(nTri_Elem(N))
  call mma_allocate(DTMP,N**2,Label='DTMP')
  call mma_allocate(DSTMP,N**2,Label='DSTMP')
  call mma_allocate(PTMP,max(1,nP),Label='PTMP')
  call mma_allocate(PATMP,max(1,nP),Label='PATMP')
end subroutine CI_Lucia_Work

!> RASSCF's Lucia: free the arrays of CI_Lucia_Work
subroutine CI_Lucia_Work_Free()
  call mma_deallocate(DTMP,safe='*')
  call mma_deallocate(DSTMP,safe='*')
  call mma_deallocate(PTMP,safe='*')
  call mma_deallocate(PATMP,safe='*')
end subroutine CI_Lucia_Work_Free

!> RASSCF's Lucia: the configuration-average diagonal (Lucia's CSDIAG of
!> its determinant diagonal) in the symmetry of the state, plus ECore
subroutine CI_Lucia_Diag(iState,iSym,nTU,TU,nTUVX,TUVX,ECore,n,Diag)
  integer(kind=iwp), intent(in) :: iState, iSym, nTU, nTUVX, n
  real(kind=wp), intent(in) :: TU(nTU), TUVX(nTUVX), ECore
  real(kind=wp), intent(out) :: Diag(n)
  integer(kind=iwp) :: nD
  real(kind=wp), allocatable :: DD(:)
  if (iSym /= CI_Lib_Space(iState)%STSym) call Not_Yet('CI_Lib_Diag','RASSCF''s Lucia in other symmetries')
  nD = CI_Lib_Space(iState)%nDet(iSym)
  call Lucia_Util('Diag',nTU=nTU,TU=TU,nTUVX=nTUVX,TUVX=TUVX)
  call mma_allocate(DD,max(1,nD),Label='DETDIA')
  call get_diag(DD,nD)
  call CSDIAG(n,nD,Diag,DD,NCNFTP(1,iSym),NTYP,SDREO,NDTFTP,NCSFTP,0)
  call mma_deallocate(DD)
  Diag(:) = Diag(:)+ECore
end subroutine CI_Lucia_Diag

!> The checks of the operator arguments of CI_Lib_Sigma
subroutine Check_Op(Caller,iOpSpin,Have_2_el,Square)
  character(len=*), intent(in) :: Caller
  integer(kind=iwp), intent(in) :: iOpSpin
  logical(kind=iwp), intent(in) :: Have_2_el, Square
  if ((iOpSpin /= 0) .and. (iOpSpin /= 1)) then
    write(u6,'(1X,A,A,I4)') Caller,': invalid operator spin iOpSpin =',iOpSpin
    call Abend()
  end if
  if ((iOpSpin == 1) .and. (Have_2_el .or. Square)) then
    write(u6,'(1X,A,A)') Caller,': the operator with iOpSpin = 1 is one-body and Hermitian only'
    call Abend()
  end if
end subroutine Check_Op

!> The (transition) densities between the bra L (symmetry iLSym, nL =
!> nCSF(iLSym)) and the ket R (symmetry iRSym, nR = nCSF(iRSym)) of the CI
!> state iState, both in the CSF basis of the selected library (as in
!> CI_Lib_Sigma). L and R may be the same state (the same array may be
!> passed twice): then they are the densities of that state.
!> iOpSpin = 0: spin-free, Rho1(i+(j-1)*nAct) = <L|E_ij|R>, the full
!>   square nAct x nAct (n1 >= nAct**2), sum_i Rho1(i,i) = N_act <L|R>;
!>   I12 = 2 also Rho2(iTri(ij,kl)) = <L|E_ij E_kl - delta_jk E_il|R>
!>   with the square pair index ij = (j-1)*nAct+i, packed over ij >= kl
!>   (n2 >= nTri(nAct**2)); for I12 = 1, Rho2 is not referenced (a dummy of
!>   size 1 may be passed).
!> iOpSpin = 1: spin density, Rho1(i,j) = <L|a+_ia a_ja - a+_ib a_jb|R>,
!>   one-body only (I12 = 1), for M_S = S (the CI vectors are the high-spin
!>   components; the spin-adapted libraries use that convention).
!> Active orbitals in symmetry order, as in CI_Lib_Sigma. The densities
!> are the elements of the operators as written: not symmetrized, not
!> folded (the callers symmetrize where they need it).
!> Packed = .true. (optional, default .false.): the densities of one state
!> (L = R, iLSym = iRSym) in the packed layout instead, in the level order
!> of the CI space (CI_Lib_Level_Map): Rho1(iTri(a,b)) = D_ba (or the spin
!> density) for a >= b (n1 >= nTri(nAct)); for I12 = 2 Rho2(1:nP) = P and
!> Rho2(nP+1:2*nP) = PA, nP = nTri(nTri(nAct)), P(tuvx) =
!> 1/2 (p(tuvx)+p(tuxv)) (1/2 p(tuvv) for v = x), PA(tuvx) =
!> 1/2 (p(tuvx)-p(tuxv)) (zero for t = u or v = x), t >= u, v >= x,
!> tu >= vx (n2 >= 2*nP). Libraries that produce it directly (RASSCF's
!> Lucia, SGUGA) fill it without a conversion; the others fold once.
subroutine CI_Lib_Dens(iState,I12,iOpSpin,iLSym,iRSym,nL,L,nR,R,n1,Rho1,n2,Rho2,Packed)
  integer(kind=iwp), intent(in) :: iState, I12, iOpSpin, iLSym, iRSym, nL, nR, n1, n2
  real(kind=wp), intent(in) :: L(nL), R(nR)
  real(kind=wp), intent(out) :: Rho1(n1), Rho2(n2)
  logical(kind=iwp), intent(in), optional :: Packed
  integer(kind=iwp) :: N, nP
  logical(kind=iwp) :: Pk
  integer(kind=iwp), allocatable :: L2O(:)
  real(kind=wp), allocatable :: R1(:), R2(:)
  Pk = .false.
  if (present(Packed)) Pk = Packed
  if ((iOpSpin /= 0) .and. (iOpSpin /= 1)) then
    write(u6,'(A,I4)') ' CI_Lib_Dens: invalid operator spin iOpSpin =',iOpSpin
    call Abend()
  end if
  if ((iOpSpin == 1) .and. (I12 /= 1)) then
    write(u6,'(A)') ' CI_Lib_Dens: the spin density is one-body only (I12 = 1)'
    call Abend()
  end if
  if (Pk) then
    if ((iLSym /= iRSym) .or. (nL /= nR)) then
      write(u6,'(A)') ' CI_Lib_Dens: the packed layout is for the densities of one state'
      call Abend()
    end if
    N = sum(nAsh(1:nSym))
    nP = nTri_Elem(nTri_Elem(N))
    if ((n1 < nTri_Elem(N)) .or. ((I12 == 2) .and. (n2 < 2*nP))) call Abend()
    ! the libraries with the state densities in this layout
    if (CI_Lib_Selected == CI_Lib_Lucia) then
      call CI_Lucia_Dens(iState,I12,iOpSpin,iLSym,iRSym,nL,L,nR,R,n1,Rho1,n2,Rho2,.true.)
      return
    end if
    if (CI_Lib_Selected == CI_Lib_SGUGA) then
      if (all(L(:) == R(:))) then
        call CI_SG_Trans_Dens(iState,I12,iOpSpin,iLSym,iRSym,nL,L,nR,R,n1,Rho1,n2,Rho2,.true.)
        return
      end if
    end if
    ! the others: the layout of CI_Lib_Dens, folded once
    call mma_allocate(R1,N**2,Label='R1')
    call mma_allocate(R2,max(1,nTri_Elem(N**2)),Label='R2')
    call Lib_Dens_Rho(iState,I12,iOpSpin,iLSym,iRSym,nL,L,nR,R,size(R1,kind=iwp),R1,size(R2,kind=iwp),R2)
    call mma_allocate(L2O,max(1,N),Label='L2O')
    call CI_Lib_Level_Map(iState,N,L2O)
    if (I12 == 2) then
      call Rho_To_Packed(N,L2O,R1,I12,R2,Rho1,Rho2(1:nP),Rho2(nP+1:2*nP))
    else
      call Rho_To_Packed(N,L2O,R1,I12,R2,Rho1,R2,R2)
    end if
    call mma_deallocate(L2O)
    call mma_deallocate(R2)
    call mma_deallocate(R1)
    return
  end if
  call Lib_Dens_Rho(iState,I12,iOpSpin,iLSym,iRSym,nL,L,nR,R,n1,Rho1,n2,Rho2)
end subroutine CI_Lib_Dens

!> CI_Lib_Dens in its own layout, for the selected library
subroutine Lib_Dens_Rho(iState,I12,iOpSpin,iLSym,iRSym,nL,L,nR,R,n1,Rho1,n2,Rho2)
  integer(kind=iwp), intent(in) :: iState, I12, iOpSpin, iLSym, iRSym, nL, nR, n1, n2
  real(kind=wp), intent(in) :: L(nL), R(nR)
  real(kind=wp), intent(out) :: Rho1(n1), Rho2(n2)
  if (CI_Lib_Selected == CI_Lib_SGUGA) then
    call CI_SG_Trans_Dens(iState,I12,iOpSpin,iLSym,iRSym,nL,L,nR,R,n1,Rho1,n2,Rho2,.false.)
    return
  end if
  if (CI_Lib_Selected == CI_Lib_Faroald) then
    call CI_Faro_Trans_Dens(iState,I12,iOpSpin,iLSym,iRSym,nL,L,nR,R,n1,Rho1,n2,Rho2)
    return
  end if
  if (CI_Lib_Selected == CI_Lib_Lucia) then
    call CI_Lucia_Dens(iState,I12,iOpSpin,iLSym,iRSym,nL,L,nR,R,n1,Rho1,n2,Rho2,.false.)
    return
  end if
  call Check_Lib('CI_Lib_Dens')
  call MCLR_Lucia_TDens(iState,I12,iOpSpin,iLSym,iRSym,nL,L,nR,R,n1,Rho1,n2,Rho2)
end subroutine Lib_Dens_Rho

!> The level order of the CI state iState (the order of the split graph
!> and of the RASSCF densities: partition by partition, within each by
!> symmetry, CI_Lib_Space(iState)%Space): L2O(iLev) is the symmetry-ordered active orbital of
!> level iLev (n = nAct; the identity without a CI space)
subroutine CI_Lib_Level_Map(iState,n,L2O)
  integer(kind=iwp), intent(in) :: iState, n
  integer(kind=iwp), intent(out) :: L2O(n)
  integer(kind=iwp) :: iLev, iSym, nOff(MxSym)
  if (CI_Lib_Space(iState)%Space%nLev /= n) then
    do iLev=1,n
      L2O(iLev) = iLev
    end do
    return
  end if
  nOff(1) = 0
  do iSym=2,nSym
    nOff(iSym) = nOff(iSym-1)+nAsh(iSym-1)
  end do
  do iLev=1,n
    nOff(CI_Lib_Space(iState)%Space%LevSym(iLev)) = nOff(CI_Lib_Space(iState)%Space%LevSym(iLev))+1
    L2O(iLev) = nOff(CI_Lib_Space(iState)%Space%LevSym(iLev))
  end do
end subroutine CI_Lib_Level_Map

!> The densities of a real state from the packed layout of its library
!> (levels, D(iTri(a,b)), P and PA as in fold_two_pdm: P(tuvx) =
!> 1/2 (p(tuvx)+p(tuxv)), 1/2 p(tuvv) for v = x, PA(tuvx) = 1/2
!> (p(tuvx)-p(tuxv)), t >= u, v >= x, tu >= vx) to the layout of
!> CI_Lib_Dens (symmetry-ordered orbitals, L2O(level)). For a real state
!> p(tuvx) = p(vxtu) = p(utxv), which gives every element.
subroutine Packed_To_Rho(n,L2O,D,I12,P,PA,Rho1,Rho2)
  integer(kind=iwp), intent(in) :: n, L2O(n), I12
  real(kind=wp), intent(in) :: D(*), P(*), PA(*)
  real(kind=wp), intent(out) :: Rho1(n,n), Rho2(*)
  integer(kind=iwp) :: ij, kl, t, u, v, x
  do u=1,n
    do t=1,n
      Rho1(L2O(t),L2O(u)) = D(iTri(t,u))
    end do
  end do
  if (I12 /= 2) return
  do x=1,n
    do v=1,n
      kl = L2O(v)+(L2O(x)-1)*n
      do u=1,n
        do t=1,n
          ij = L2O(t)+(L2O(u)-1)*n
          if (kl > ij) cycle
          Rho2(iTri(ij,kl)) = P2_Val(P,PA,t,u,v,x)
        end do
      end do
    end do
  end do
end subroutine Packed_To_Rho

!> The densities of CI_Lib_Dens (symmetry-ordered orbitals: Rho1 square,
!> Rho2 at iTri(ij,kl), square pair index) in the layout of RASSCF, in
!> level order (L2O, CI_Lib_Level_Map): D(iTri(a,b)) = Rho1(b,a) for
!> a >= b; for I12 = 2 also P(tuvx) = 1/2 (p(tuvx)+p(tuxv)) (1/2 p(tuvv)
!> for v = x) and PA(tuvx) = 1/2 (p(tuvx)-p(tuxv)) (zero for t = u or
!> v = x), t >= u, v >= x, tu >= vx (the packing of fold_two_pdm).
subroutine Rho_To_Packed(N,L2O,Rho1,I12,Rho2,D,P,PA)
  integer(kind=iwp), intent(in) :: N, L2O(N), I12
  real(kind=wp), intent(in) :: Rho1(N,N), Rho2(*)
  real(kind=wp), intent(out) :: D(*)
  real(kind=wp), intent(inout) :: P(*), PA(*)
  integer(kind=iwp) :: t, tu, tuvx, u, v, vx, x, x_max
  real(kind=wp) :: A, B
  do t=1,N
    do u=1,t
      D(iTri(t,u)) = Rho1(L2O(u),L2O(t))
    end do
  end do
  if (I12 /= 2) return
  do t=1,N
    do u=1,t
      tu = iTri(t,u)
      do v=1,t
        x_max = v
        if (v == t) x_max = u
        do x=1,x_max
          vx = iTri(v,x)
          tuvx = iTri(tu,vx)
          A = Rho2(iTri(L2O(t)+(L2O(u)-1)*N,L2O(v)+(L2O(x)-1)*N))
          if (v == x) then
            P(tuvx) = Half*A
            PA(tuvx) = Zero
          else
            B = Rho2(iTri(L2O(t)+(L2O(u)-1)*N,L2O(x)+(L2O(v)-1)*N))
            P(tuvx) = Half*(A+B)
            PA(tuvx) = Zero
            if (t /= u) PA(tuvx) = Half*(A-B)
          end if
        end do
      end do
    end do
  end do

end subroutine Rho_To_Packed

!> Packed_To_Rho: p(abcd) of a real state from the stored element of
!> (t,u,v,x) = (a,b,max(c,d),min(c,d)) with t >= u and tu >= vx, using
!> p(abcd) = p(badc) = p(cdab)
function P2_Val(P,PA,t0,u0,v0,x0) result(Val)
  real(kind=wp), intent(in) :: P(*), PA(*)
  integer(kind=iwp), intent(in) :: t0, u0, v0, x0
  real(kind=wp) :: Val
  integer(kind=iwp) :: a, b, c, d, tuvx
  a = t0
  b = u0
  c = v0
  d = x0
  call First_Pair(a,b,c,d)
  if (iTri(a,b) < iTri(max(c,d),min(c,d))) then
    call Swap_Int(a,c)
    call Swap_Int(b,d)
    call First_Pair(a,b,c,d)
  end if
  tuvx = iTri(iTri(a,b),iTri(max(c,d),min(c,d)))
  if (c == d) then
    Val = Two*P(tuvx)
  else if (c > d) then
    Val = P(tuvx)+PA(tuvx)
  else
    Val = P(tuvx)-PA(tuvx)
  end if
end function P2_Val

!> p(abcd) = p(badc): the first pair with a >= b
subroutine First_Pair(a,b,c,d)
  integer(kind=iwp), intent(inout) :: a, b, c, d
  if (a < b) then
    call Swap_Int(a,b)
    call Swap_Int(c,d)
  end if
end subroutine First_Pair

subroutine Swap_Int(i,j)
  integer(kind=iwp), intent(inout) :: i, j
  integer(kind=iwp) :: k
  k = i
  i = j
  j = k
end subroutine Swap_Int

!> The diagonal of H + ECore (ECore added to every element) in the CSF
!> basis of symmetry iSym (n = nCSF(iSym)) of the selected library, for
!> the active Hamiltonian of total symmetry with the integrals of
!> CI_Lib_Sigma (Square = .false., iOp = 1: TU, TUVX full triangles over
!> the symmetry-ordered active orbitals).
!> Mode = CI_Diag_Cnf_Avg: the average over the CSFs of each configuration
!> (Lucia's CSDIAG; every CSF of a configuration gets the same value);
!> Mode = CI_Diag_Exact: the exact CSF diagonal.
subroutine CI_Lib_Diag(iState,Mode,iSym,nTU,TU,nTUVX,TUVX,ECore,n,Diag)
  integer(kind=iwp), intent(in) :: iState, Mode, iSym, nTU, nTUVX, n
  real(kind=wp), intent(in) :: TU(nTU), TUVX(nTUVX), ECore
  real(kind=wp), intent(out) :: Diag(n)
  call Check_Diag_Mode('CI_Lib_Diag',Mode)
  select case (CI_Lib_Selected)
    case (CI_Lib_SGUGA)
      call CI_SG_Diag(iState,Mode,iSym,nTU,TU,nTUVX,TUVX,ECore,n,Diag)
    case (CI_Lib_Faroald)
      call CI_Faro_Diag(iState,Mode,iSym,nTU,TU,nTUVX,TUVX,ECore,n,Diag)
    case (CI_Lib_Lucia)
      if (Mode /= CI_Diag_Cnf_Avg) call Not_Yet('CI_Lib_Diag','the exact diagonal with RASSCF''s Lucia')
      call CI_Lucia_Diag(iState,iSym,nTU,TU,nTUVX,TUVX,ECore,n,Diag)
    case (CI_Lib_MCLR_Lucia)
      call MCLR_Lucia_Diag_Act(iState,Mode,iSym,nTU,TU,nTUVX,TUVX,ECore,n,Diag)
    case default
      call Check_Lib('CI_Lib_Diag')
  end select
  ! HEXS/DEXS (the state from the CI input): zero for the removed CSFs, as
  ! Lucia's (which does it itself)
  if ((iState == iState_HEXS) .and. (iSym == CI_Lib_Space(iState)%STSym) .and. &
      ((CI_Lib_Selected == CI_Lib_SGUGA) .or. (CI_Lib_Selected == CI_Lib_Faroald))) call CI_HEXS_Proj(CI_HEXS_Keep,Diag)
end subroutine CI_Lib_Diag

!> The check of the Mode of CI_Lib_Diag
subroutine Check_Diag_Mode(Caller,Mode)
  character(len=*), intent(in) :: Caller
  integer(kind=iwp), intent(in) :: Mode
  if ((Mode /= CI_Diag_Cnf_Avg) .and. (Mode /= CI_Diag_Exact)) then
    write(u6,'(1X,A,A,I4)') Caller,': invalid Mode =',Mode
    call Abend()
  end if
end subroutine Check_Diag_Mode

!> The number of configurations of symmetry iSym of the CI state iState in
!> the library's own configuration order (CI_Lib_Cnf_Layout)
function CI_Lib_nCnf(iState,iSym) result(nCnf)
  integer(kind=iwp), intent(in) :: iState, iSym
  integer(kind=iwp) :: nCnf
  integer(kind=iwp), allocatable :: dco(:), kf(:), ncs(:), sco(:)
  type(SGCnfList), pointer :: Cnf
  nCnf = 0
  select case (CI_Lib_Selected)
    case (CI_Lib_SGUGA)
      Cnf => SG_Cnf_List(iState,iSym)
      nCnf = Cnf%nCnf
    case (CI_Lib_Faroald)
      call CI_Faro_Set_Sym(iState,iSym)
      call Faro_conf_occ(nCnf,kf,ncs,dco,sco)
      call mma_deallocate(kf)
      call mma_deallocate(ncs)
      call mma_deallocate(dco)
      call mma_deallocate(sco)
    case (CI_Lib_MCLR_Lucia)
      nCnf = MCLR_Lucia_nCnf(iState,iSym)
    case (CI_Lib_Lucia)
      ! RASSCF's Lucia: its configurations of all types (NCNFTP)
      nCnf = sum(NCNFTP(1:NTYP,iSym))
    case default
      call Check_Lib('CI_Lib_nCnf')
  end select
end function CI_Lib_nCnf

!> The configurations of symmetry iSym of the CI state iState in the
!> library's own configuration order: nCSFCnf(k) the number of CSFs of
!> configuration k (nCnf = CI_Lib_nCnf(iState,iSym)), iCSFCnf(1:n) their
!> indices in the CSF basis of the library (n = nCSF(iSym)), configuration
!> by configuration
subroutine CI_Lib_Cnf_Layout(iState,iSym,nCnf,nCSFCnf,n,iCSFCnf)
  integer(kind=iwp), intent(in) :: iState, iSym, nCnf, n
  integer(kind=iwp), intent(out) :: nCSFCnf(nCnf), iCSFCnf(n)
  integer(kind=iwp) :: i, iTyp, k, m, ncf
  integer(kind=iwp), allocatable :: dco(:), kf(:), ncs(:), sco(:)
  type(SGCnfList), pointer :: Cnf
  select case (CI_Lib_Selected)
    case (CI_Lib_SGUGA)
      Cnf => SG_Cnf_List(iState,iSym)
      if ((Cnf%nCnf /= nCnf) .or. (Cnf%iOff(nCnf+1) /= n)) call Abend()
      do k=1,nCnf
        nCSFCnf(k) = Cnf%iOff(k+1)-Cnf%iOff(k)
      end do
      iCSFCnf(1:n) = Cnf%iCSF(1:n)
    case (CI_Lib_Faroald)
      ! (the library basis is the configuration order of Faroald_CITrans)
      call CI_Faro_Set_Sym(iState,iSym)
      call Faro_conf_occ(ncf,kf,ncs,dco,sco)
      if (ncf /= nCnf) call Abend()
      m = 0
      do k=1,nCnf
        nCSFCnf(k) = ncs(k)
        do i=1,ncs(k)
          iCSFCnf(m+i) = kf(k)+i-1
        end do
        m = m+ncs(k)
      end do
      if (m /= n) call Abend()
      call mma_deallocate(kf)
      call mma_deallocate(ncs)
      call mma_deallocate(dco)
      call mma_deallocate(sco)
    case (CI_Lib_MCLR_Lucia)
      call MCLR_Lucia_Cnf_Layout(iState,iSym,nCnf,nCSFCnf,n,iCSFCnf)
    case (CI_Lib_Lucia)
      ! RASSCF's Lucia: type by type, the CSFs of a configuration contiguous
      m = 0
      k = 0
      do iTyp=1,NTYP
        do i=1,NCNFTP(iTyp,iSym)
          k = k+1
          nCSFCnf(k) = NCSFTP(iTyp)
        end do
      end do
      if (k /= nCnf) call Abend()
      do i=1,n
        iCSFCnf(i) = i
      end do
    case default
      call Check_Lib('CI_Lib_Cnf_Layout')
  end select
end subroutine CI_Lib_Cnf_Layout

!> The explicit block of H + ECore (total symmetry, the integrals of
!> CI_Lib_Diag) for the configurations IPC(1:nPC) of symmetry iSym, given
!> by their indices in the library's configuration order
!> (CI_Lib_Cnf_Layout): IdxP(1:nP) their CSFs (indices in the CSF basis of
!> the library) in the order of IPC, configuration by configuration
!> (nP <= nPMax), and HP(iTri(i,j)) = <IdxP(i)|H|IdxP(j)> + ECore delta_ij,
!> packed as a lower triangle (nHP >= nTri(nP)).
subroutine CI_Lib_Block(iState,iSym,nTU,TU,nTUVX,TUVX,ECore,nPC,IPC,nPMax,nP,IdxP,nHP,HP)
  integer(kind=iwp), intent(in) :: iState, iSym, nTU, nTUVX, nPC, IPC(nPC), nPMax, nHP
  real(kind=wp), intent(in) :: TU(nTU), TUVX(nTUVX), ECore
  integer(kind=iwp), intent(out) :: nP, IdxP(nPMax)
  real(kind=wp), intent(out) :: HP(nHP)
  integer(kind=iwp) :: k, m, n, nCnf
  integer(kind=iwp), allocatable :: iCSFCnf(:), kOff(:), nCSFCnf(:), nSelCnf(:)
  type(SGCnfList), pointer :: Cnf
  n = CI_Lib_Space(iState)%nCSF(iSym)
  nP = 0
  IdxP(:) = 0
  HP(:) = Zero
  if (CI_Lib_Selected == CI_Lib_SGUGA) then
    Cnf => SG_Cnf_List(iState,iSym)
    do k=1,nPC
      m = Cnf%iOff(IPC(k)+1)-Cnf%iOff(IPC(k))
      if (nP+m > nPMax) call Abend()
      IdxP(nP+1:nP+m) = Cnf%iCSF(Cnf%iOff(IPC(k))+1:Cnf%iOff(IPC(k)+1))
      nP = nP+m
    end do
    if (nHP < nTri_Elem(nP)) call Abend()
    if (CI_Lib_Space(iState)%iRel > 0) then
      ! GAS: the matrix elements in the relaxed space of the state
      call CI_SG_Rel_Map(iState,iSym)
      call SG_Explicit_Block(iState,Cnf,nPC,IPC,ECore,TU,nTU,TUVX,nTUVX,HP,iRel=CI_Lib_Space(iState)%iRel,RelMap=CI_Rel_Map(iSym)%M)
    else
      call SG_Explicit_Block(iState,Cnf,nPC,IPC,ECore,TU,nTU,TUVX,nTUVX,HP)
    end if
    return
  end if
  if (CI_Lib_Selected == CI_Lib_MCLR_Lucia) then
    call MCLR_Lucia_Block(iState,iSym,nTU,TU,nTUVX,TUVX,ECore,nPC,IPC,nPMax,nP,IdxP,nHP,HP)
    return
  end if
  ! Faroald and RASSCF's Lucia: the CSFs of the configurations from the
  ! layout
  nCnf = CI_Lib_nCnf(iState,iSym)
  call mma_allocate(nCSFCnf,max(1,nCnf),Label='nCSFCnf')
  call mma_allocate(kOff,nCnf+1,Label='kOff')
  call mma_allocate(iCSFCnf,max(1,n),Label='iCSFCnf')
  call CI_Lib_Cnf_Layout(iState,iSym,nCnf,nCSFCnf,n,iCSFCnf)
  kOff(1) = 0
  do k=1,nCnf
    kOff(k+1) = kOff(k)+nCSFCnf(k)
  end do
  call mma_allocate(nSelCnf,max(1,nPC),Label='nSelCnf')
  do k=1,nPC
    m = nCSFCnf(IPC(k))
    if (nP+m > nPMax) call Abend()
    IdxP(nP+1:nP+m) = iCSFCnf(kOff(IPC(k))+1:kOff(IPC(k)+1))
    nSelCnf(k) = m
    nP = nP+m
  end do
  if (nHP < nTri_Elem(nP)) call Abend()
  ! SGEX (RASSCF keyword, the state from the CI input): the block of SGUGA
  ! for RASSCF's Lucia; not with GAS without the relaxed space, nor Faroald
  if (DoSGEx .and. (iState == iState_Input) .and. (.not. SGEx_Warned)) then
    if (.not. CI_SG_Block_Avail(iState)) then
      write(u6,'(1X,A)') 'CI_Lib_Block: SGEX ignored, SGUGA is not available with GAS; using the CI back end'
      SGEx_Warned = .true.
    else if (CI_Lib_Selected == CI_Lib_Faroald) then
      write(u6,'(1X,A)') 'CI_Lib_Block: SGEX ignored with FARO; the explicit block is computed by Faroald'
      SGEx_Warned = .true.
    end if
  end if
  select case (CI_Lib_Selected)
    case (CI_Lib_Faroald)
      call CI_Faro_Block(iState,iSym,nTU,TU,nTUVX,TUVX,ECore,nPC,nSelCnf,nP,IdxP,HP)
    case (CI_Lib_Lucia)
      if (CI_Lib_SGEX(iState)) then
        call CI_Lucia_Block_SG(iState,iSym,nTU,TU,nTUVX,TUVX,ECore,nPC,nSelCnf,nP,IdxP,HP)
      else
        call CI_Lucia_Block(iSym,nTU,TU,nTUVX,TUVX,ECore,nPC,IPC,nP,HP)
      end if
    case default
      call Check_Lib('CI_Lib_Block')
  end select
  call mma_deallocate(nSelCnf)
  call mma_deallocate(iCSFCnf)
  call mma_deallocate(kOff)
  call mma_deallocate(nCSFCnf)
end subroutine CI_Lib_Block

!> Faroald: the explicit block for the configurations of the CSFs
!> IdxP(1:nP) (Faroald_CITrans order, nSelCnf(k) CSFs of configuration k): for each
!> pair of configurations L, R the determinant block <D_L|H|D_R>
!> (Faro_HDet, Slater-Condon) transformed to the CSFs, C_L^T H C_R;
!> pairs more than a double excitation apart are skipped (CI_Cnf_Exc)
subroutine CI_Faro_Block(iState,iSym,nTU,TU,nTUVX,TUVX,ECore,nPC,nSelCnf,nP,IdxP,H)
  integer(kind=iwp), intent(in) :: iState, iSym, nTU, nTUVX, nPC, nSelCnf(nPC), nP, IdxP(nP)
  real(kind=wp), intent(in) :: TU(nTU), TUVX(nTUVX), ECore
  real(kind=wp), intent(inout) :: H(*)
  integer(kind=iwp) :: I, ICNL, ICNR, IIL, IILB, IIR, IIRB, IIRMAX, J, k1, kCnf, nc, nCTot, nd, ndL, ndR, nDTot, nL, nR
  integer(kind=iwp), allocatable :: DA(:), da1(:), DB(:), db1(:), DOcc(:), iCOff(:), iDOff(:), nDCnf(:), SOcc(:)
  real(kind=wp), allocatable :: Blk(:,:), C(:), cf(:,:), HDet(:,:), T(:,:)
  call CI_Faro_Set_Sym(iState,iSym)
  call CI_Faro_Ints_Act(1,nTU,TU,nTUVX,TUVX,.true.)
  ! determinants and CSF coefficients of the configurations
  call mma_allocate(nDCnf,nPC,Label='nDCnf')
  call mma_allocate(iDOff,nPC,Label='iDOff')
  call mma_allocate(iCOff,nPC,Label='iCOff')
  call mma_allocate(DOcc,nPC,Label='DOcc')
  call mma_allocate(SOcc,nPC,Label='SOcc')
  nDTot = 0
  nCTot = 0
  IILB = 0
  do kCnf=1,nPC
    call Faro_conf_dets(IdxP(IILB+1),k1,nc,nd,da1,db1,cf)
    if (nc /= nSelCnf(kCnf)) call Abend()
    nDCnf(kCnf) = nd
    ! doubly and singly occupied orbitals of the configuration
    DOcc(kCnf) = iand(da1(1),db1(1))
    SOcc(kCnf) = ieor(da1(1),db1(1))
    iDOff(kCnf) = nDTot
    iCOff(kCnf) = nCTot
    nDTot = nDTot+nd
    nCTot = nCTot+nd*nc
    IILB = IILB+nc
    call mma_deallocate(da1)
    call mma_deallocate(db1)
    call mma_deallocate(cf)
  end do
  call mma_allocate(DA,nDTot,Label='DA')
  call mma_allocate(DB,nDTot,Label='DB')
  call mma_allocate(C,nCTot,Label='C')
  IILB = 0
  do kCnf=1,nPC
    call Faro_conf_dets(IdxP(IILB+1),k1,nc,nd,da1,db1,cf)
    DA(iDOff(kCnf)+1:iDOff(kCnf)+nd) = da1(:)
    DB(iDOff(kCnf)+1:iDOff(kCnf)+nd) = db1(:)
    do I=1,nc
      J = IdxP(IILB+I)-k1+1
      if ((J < 1) .or. (J > nc)) call Abend()
      C(iCOff(kCnf)+(I-1)*nd+1:iCOff(kCnf)+I*nd) = cf(:,J)
    end do
    IILB = IILB+nc
    call mma_deallocate(da1)
    call mma_deallocate(db1)
    call mma_deallocate(cf)
  end do
  ! blocks C_L^T <D_L|H|D_R> C_R
  nd = maxval(nDCnf)
  nc = maxval(nSelCnf)
  call mma_allocate(HDet,nd,nd,Label='HDet')
  call mma_allocate(T,nd,nc,Label='T')
  call mma_allocate(Blk,nc,nc,Label='Blk')
  IILB = 1
  do ICNL=1,nPC
    nL = nSelCnf(ICNL)
    ndL = nDCnf(ICNL)
    IIRB = 1
    do ICNR=1,ICNL
      nR = nSelCnf(ICNR)
      ndR = nDCnf(ICNR)
      if (CI_Cnf_Exc(DOcc(ICNL),SOcc(ICNL),DOcc(ICNR),SOcc(ICNR)) > 2) then
        Blk(1:nL,1:nR) = Zero
      else
        do J=1,ndR
          do I=1,ndL
            HDet(I,J) = Faro_HDet(Faro_nOrb,CI_Faro_H,CI_Faro_G,DA(iDOff(ICNL)+I),DB(iDOff(ICNL)+I),DA(iDOff(ICNR)+J), &
                                  DB(iDOff(ICNR)+J))
          end do
        end do
        call DGEMM_('N','N',ndL,nR,ndR,One,HDet,nd,C(iCOff(ICNR)+1:iCOff(ICNR)+ndR*nR),ndR,Zero,T,nd)
        call DGEMM_('T','N',nL,nR,ndL,One,C(iCOff(ICNL)+1:iCOff(ICNL)+ndL*nL),ndL,T,nd,Zero,Blk,nc)
      end if
      do IIL=1,nL
        IIRMAX = merge(IIL,nR,IILB == IIRB)
        do IIR=1,IIRMAX
          H(nTri_Elem(IILB-1+IIL-1)+IIRB-1+IIR) = Blk(IIL,IIR)
        end do
      end do
      IIRB = IIRB+nR
    end do
    IILB = IILB+nL
  end do
  do I=1,nP
    H(nTri_Elem(I)) = H(nTri_Elem(I))+ECore
  end do
  call mma_deallocate(Blk)
  call mma_deallocate(T)
  call mma_deallocate(HDet)
  call mma_deallocate(C)
  call mma_deallocate(DB)
  call mma_deallocate(DA)
  call mma_deallocate(SOcc)
  call mma_deallocate(DOcc)
  call mma_deallocate(iCOff)
  call mma_deallocate(iDOff)
  call mma_deallocate(nDCnf)
end subroutine CI_Faro_Block

!> RASSCF's Lucia: the explicit block for its configurations IPC(1:nPC)
!> (Lucia's configuration order of symmetry iSym), CNHCN for each pair
!> (pairs more than a double excitation apart skipped)
subroutine CI_Lucia_Block(iSym,nTU,TU,nTUVX,TUVX,ECore,nPC,IPC,nP,H)
  use csfbas, only: NAEL, NBEL
  integer(kind=iwp), intent(in) :: iSym, nTU, nTUVX, nPC, IPC(nPC), nP
  real(kind=wp), intent(in) :: TU(nTU), TUVX(nTUVX), ECore
  real(kind=wp), intent(inout) :: H(*)
  integer(kind=iwp) :: DL, DR, ICNL, ICNR, IIL, IILB, IIR, IIRB, IIRMAX, ILTYP, IRTYP, MXCS, MXDT, NAC, NCSFL, NCSFR, NEL, nScr, &
                       NTEST, SL, SR
  integer(kind=iwp), allocatable :: ICONFL(:), ICONFR(:)
  real(kind=wp), allocatable :: CNHCNM(:), HONE(:,:), Scr(:)
# include "macros.fh"
  unused_var(nP)
  NAC = sum(nAsh(1:nSym))
  NEL = NAEL+NBEL
  NTEST = 0
  MXDT = maxval(NDTFTP(1:NTYP))
  MXCS = maxval(NCSFTP(1:NTYP))
  ! one-body matrix in square storage, as CNHCN wants it
  call mma_allocate(HONE,NAC,NAC,Label='HONE')
  call SQUARE(TU,HONE,NAC,1,NAC)
  ! scratch of CNHCN
  nScr = 2*MXDT*(NEL+1)+NEL*(MXDT+1)+MXDT*MXDT+4*NAC+MXDT+MXCS*MXDT+64
  call mma_allocate(Scr,nScr,Label='IHJ_Scr')
  call mma_allocate(CNHCNM,MXCS*MXCS,Label='CNHCNM')
  call mma_allocate(ICONFL,NEL,Label='ICONFL')
  call mma_allocate(ICONFR,NEL,Label='ICONFR')
  IILB = 1
  do ICNL=1,nPC
    call GETCNF(ICONFL,ILTYP,IPC(ICNL),Conf_Occ(iSym)%A,iSym,NEL)
    NCSFL = NCSFTP(ILTYP)
    call Occ_Bits(ICONFL,ILTYP-1+MINOP,NEL,DL,SL)
    IIRB = 1
    do ICNR=1,ICNL
      call GETCNF(ICONFR,IRTYP,IPC(ICNR),Conf_Occ(iSym)%A,iSym,NEL)
      NCSFR = NCSFTP(IRTYP)
      call Occ_Bits(ICONFR,IRTYP-1+MINOP,NEL,DR,SR)
      if (CI_Cnf_Exc(DL,SL,DR,SR) > 2) then
        CNHCNM(1:NCSFL*NCSFR) = Zero
      else
        call CNHCN(ICONFL,ILTYP,ICONFR,IRTYP,CNHCNM,Scr,NAEL,NBEL,ECore,HONE,DFTP,DTOC,NAC,TUVX,NTEST,One,IREOTS)
      end if
      do IIL=1,NCSFL
        IIRMAX = merge(IIL,NCSFR,IILB == IIRB)
        do IIR=1,IIRMAX
          H(nTri_Elem(IILB-1+IIL-1)+IIRB-1+IIR) = CNHCNM((IIR-1)*NCSFL+IIL)
        end do
      end do
      IIRB = IIRB+NCSFR
    end do
    IILB = IILB+NCSFL
  end do
  call mma_deallocate(ICONFR)
  call mma_deallocate(ICONFL)
  call mma_deallocate(CNHCNM)
  call mma_deallocate(Scr)
  call mma_deallocate(HONE)
end subroutine CI_Lucia_Block

!> SGEX (RASSCF keyword): the explicit block of RASSCF's Lucia for the
!> state from the CI input comes from SGUGA (CI_Lucia_Block_SG)
function CI_Lib_SGEX(iState) result(Use_SG)
  integer(kind=iwp), intent(in) :: iState
  logical(kind=iwp) :: Use_SG
  Use_SG = DoSGEx .and. (CI_Lib_Selected == CI_Lib_Lucia) .and. (iState == iState_Input) .and. CI_SG_Block_Avail(iState)
end function CI_Lib_SGEX

!> SGUGA can evaluate matrix elements of the CI space of iState: CAS and RAS
!> directly, GAS through the relaxed space
function CI_SG_Block_Avail(iState) result(Avail)
  integer(kind=iwp), intent(in) :: iState
  logical(kind=iwp) :: Avail
  Avail = (.not. iDoGAS) .or. (CI_Lib_Space(iState)%iRel > 0)
end function CI_SG_Block_Avail

!> RASSCF's Lucia with SGEX: <I|H|J> = P_I P_J <I_G|H|J_G> + delta_IJ ECore
!> over the CSFs IdxP(1:nP) (Lucia order, nSelCnf(k) of configuration k),
!> with I_G the GUGA CSF of the Lucia CSF I and P_I the phase of CI_SG_ReOrd
!> (mode 0: c_G(I_G) = P_I c(I)); the block <I_G|H|J_G> from SG_Block_H
!> (pairs of configurations more than a double excitation apart skipped;
!> GAS: in the relaxed space, the CSFs by their walks)
subroutine CI_Lucia_Block_SG(iState,iSym,nTU,TU,nTUVX,TUVX,ECore,nPC,nSelCnf,nP,IdxP,H)
  integer(kind=iwp), intent(in) :: iState, iSym, nTU, nTUVX, nPC, nSelCnf(nPC), nP, IdxP(nP)
  real(kind=wp), intent(in) :: TU(nTU), TUVX(nTUVX), ECore
  real(kind=wp), intent(inout) :: H(*)
  integer(kind=iwp) :: I, iS, IWALK(MxAct), J
  integer(kind=iwp), allocatable :: iG(:), iPG(:)
  iS = iState
  if (CI_Lib_Space(iState)%iRel > 0) iS = CI_Lib_Space(iState)%iRel
  call SG_MatEl_Init(iS,iSym)
  call mma_allocate(iG,nP,Label='iG')
  call mma_allocate(iPG,nP,Label='iPG')
  do J=1,nP
    call CI_SG_Lucia_Walk(iState,iSym,IdxP(J),IWALK,iPG(J))
    iG(J) = SG_NUM(SGS(iS),EXS(iS),IWALK)
  end do
  call SG_Block_H(iSym,nPC,nSelCnf,nP,iG,TU,nTU,TUVX,nTUVX,H)
  do I=1,nP
    do J=1,I
      H(nTri_Elem(I-1)+J) = iPG(I)*iPG(J)*H(nTri_Elem(I-1)+J)
    end do
    H(nTri_Elem(I)) = H(nTri_Elem(I))+ECore
  end do
  call mma_deallocate(iPG)
  call mma_deallocate(iG)
end subroutine CI_Lucia_Block_SG

!> Doubly (D) and singly (S) occupied orbitals, as bit strings (orbital t
!> in bit t-1), of the configuration ICONF with nOp open shells (GETCNF
!> form: the closed orbitals first, then the open ones), nEl electrons
subroutine Occ_Bits(ICONF,nOp,nEl,D,S)
  integer(kind=iwp), intent(in) :: ICONF(*), nOp, nEl
  integer(kind=iwp), intent(out) :: D, S
  integer(kind=iwp) :: I, ICL
  ICL = (nEl-nOp)/2
  D = 0
  S = 0
  do I=1,ICL
    D = ibset(D,ICONF(I)-1)
  end do
  do I=ICL+1,ICL+nOp
    S = ibset(S,ICONF(I)-1)
  end do
end subroutine Occ_Bits

!> The configurations of the P space of the preconditioner: at most nPMax
!> CSFs of symmetry iSym, whole configurations, chosen from the diagonal
!> Diag(1:n) (n = nCSF(iSym), the CSF basis of the library) by one rule for
!> every library and program: the configurations by increasing key while
!> they fit, the key being the diagonal value of the configuration if its
!> CSFs share it (configuration average) and otherwise the mean over its
!> CSFs (ties within 1.0e-13 in the configuration order); when the next one
!> does not fit, the configurations already taken with the same key
!> (within 1.0e-10) are dropped again and the selection stops, so that a
!> degenerate group is taken whole or not at all; only if that would empty
!> the P space (the first group alone exceeds nPMax) the group is kept as
!> far as it fits, i.e. split, with a warning that names the size needed
!> to take it whole. nSel <= nPMax holds in every case (checked).
!> IPC(1:nPC) (intent(out), dimension nCnf = CI_Lib_nCnf) are the chosen
!> configurations in the library's configuration order
!> (CI_Lib_Cnf_Layout), nSel their number of CSFs.
subroutine CI_Lib_PSel(iState,iSym,n,Diag,nPMax,nCnf,nPC,IPC,nSel)
  integer(kind=iwp), intent(in) :: iState, iSym, n, nPMax, nCnf
  real(kind=wp), intent(in) :: Diag(n)
  integer(kind=iwp), intent(out) :: nPC, IPC(nCnf), nSel
  integer(kind=iwp) :: k, kMin, m, nKeep, nSelKeep
  real(kind=wp) :: KMinV, XMax, XMn, XMx
  integer(kind=iwp), allocatable :: iCSFCnf(:), nCSFCnf(:)
  real(kind=wp), allocatable :: Key(:)
  logical(kind=iwp), allocatable :: Used(:)
  real(kind=wp), parameter :: Acc = 1.0e-13_wp, Deg = 1.0e-10_wp
  call mma_allocate(nCSFCnf,max(1,nCnf),Label='nCSFCnf')
  call mma_allocate(iCSFCnf,max(1,n),Label='iCSFCnf')
  call CI_Lib_Cnf_Layout(iState,iSym,nCnf,nCSFCnf,n,iCSFCnf)
  call mma_allocate(Key,max(1,nCnf),Label='Key')
  call mma_allocate(Used,max(1,nCnf),Label='Used')
  m = 0
  do k=1,nCnf
    ! (all equal: that value exactly, so that ties are not decided by rounding)
    XMn = minval(Diag(iCSFCnf(m+1:m+nCSFCnf(k))))
    XMx = maxval(Diag(iCSFCnf(m+1:m+nCSFCnf(k))))
    if (XMn == XMx) then
      Key(k) = XMn
    else
      Key(k) = sum(Diag(iCSFCnf(m+1:m+nCSFCnf(k))))/real(nCSFCnf(k),kind=wp)
    end if
    m = m+nCSFCnf(k)
  end do
  XMax = Zero
  if (nCnf > 0) XMax = maxval(Key(1:nCnf))
  Used(:) = .false.
  nPC = 0
  nSel = 0
  do
    kMin = 0
    KMinV = XMax+One
    do k=1,nCnf
      if (Used(k)) cycle
      if (Key(k)+Acc < KMinV) then
        KMinV = Key(k)
        kMin = k
      end if
    end do
    if (kMin == 0) exit
    if (nSel+nCSFCnf(kMin) > nPMax) then
      ! the degenerate group of the configuration that does not fit
      nKeep = nPC
      nSelKeep = nSel
      do while (nPC > 0)
        if (abs(Key(IPC(nPC))-KMinV) > Deg) exit
        nSel = nSel-nCSFCnf(IPC(nPC))
        nPC = nPC-1
      end do
      if (nPC == 0) then
        nPC = nKeep
        nSel = nSelKeep
        ! the first degenerate group alone exceeds nPMax: it is split
        m = nSel
        do k=1,nCnf
          if ((.not. Used(k)) .and. (abs(Key(k)-KMinV) <= Deg)) m = m+nCSFCnf(k)
        end do
        call WarningMessage(1,'The P space of the CI preconditioner splits a degenerate group of configurations.')
        write(u6,'(1X,A,I0,A,I0,A)') 'The explicit subspace holds at most ',nPMax,' CSFs, the lowest degenerate group has ', &
                                     m,' CSFs;'
        write(u6,'(1X,A,I0,A)') 'increase the size of the explicit subspace (RASSCF: keyword SDAV) to at least ',m, &
                                ' to take it whole.'
      end if
      exit
    end if
    Used(kMin) = .true.
    nPC = nPC+1
    IPC(nPC) = kMin
    nSel = nSel+nCSFCnf(kMin)
  end do
  if (nSel > nPMax) then
    write(u6,'(A,2I10)') ' CI_Lib_PSel: P space larger than allowed',nSel,nPMax
    call Abend()
  end if
  call mma_deallocate(Used)
  call mma_deallocate(Key)
  call mma_deallocate(iCSFCnf)
  call mma_deallocate(nCSFCnf)
end subroutine CI_Lib_PSel

!> The P space of the preconditioner: the configurations of CI_Lib_PSel and
!> the block of H + ECore for them (CI_Lib_Block; IdxP, nP, HP as there).
subroutine CI_Lib_PSpace(iState,iSym,nTU,TU,nTUVX,TUVX,ECore,n,Diag,nPMax,nP,IdxP,nHP,HP)
  integer(kind=iwp), intent(in) :: iState, iSym, nTU, nTUVX, n, nPMax, nHP
  real(kind=wp), intent(in) :: TU(nTU), TUVX(nTUVX), ECore, Diag(n)
  integer(kind=iwp), intent(out) :: nP, IdxP(nPMax)
  real(kind=wp), intent(out) :: HP(nHP)
  integer(kind=iwp) :: nCnf, nPC, nSel
  integer(kind=iwp), allocatable :: IPC(:)
  nCnf = CI_Lib_nCnf(iState,iSym)
  call mma_allocate(IPC,max(1,nCnf),Label='IPC')
  call CI_Lib_PSel(iState,iSym,n,Diag,nPMax,nCnf,nPC,IPC,nSel)
  call CI_Lib_Block(iState,iSym,nTU,TU,nTUVX,TUVX,ECore,nPC,IPC(1:max(1,nPC)),nPMax,nP,IdxP,nHP,HP)
  call mma_deallocate(IPC)
end subroutine CI_Lib_PSpace

!> Faroald: a CI vector of symmetry iSym between the order of the files
!> and the configuration order of Faroald_CITrans, in place (Dir = 'C': to Faroald_CITrans,
!> 'O': back; Faro_sort)
subroutine CI_Faro_Sort(iState,iSym,Dir,n,CI)
  integer(kind=iwp), intent(in) :: iState, iSym, n
  character, intent(in) :: Dir
  real(kind=wp), intent(inout) :: CI(n)
  real(kind=wp), allocatable :: V(:)
  call CI_Faro_Set_Sym(iState,iSym)
  call mma_allocate(V,n,Label='V')
  call Faro_sort(Dir,CI,V)
  CI(:) = V(:)
  call mma_deallocate(V)
end subroutine CI_Faro_Sort

!> RASSCF's Lucia: a CI vector between the split-graph order of the files
!> and Lucia's CSF order (CI_SG_ReOrd: iWay = 1 file -> Lucia, 0 back)
subroutine CI_Lucia_Sort(iState,iSym,iWay,n,CI)
  integer(kind=iwp), intent(in) :: iState, iSym, iWay, n
  real(kind=wp), intent(inout) :: CI(n)
  real(kind=wp), allocatable :: V(:)
  call mma_allocate(V,n,Label='V')
  call CI_SG_ReOrd(iState,iSym,iWay,n,CI,V)
  CI(:) = V(:)
  call mma_deallocate(V)
end subroutine CI_Lucia_Sort

subroutine CI_Lib_File_To_Basis(iState,iSym,n,CI)
  integer(kind=iwp), intent(in) :: iState, iSym, n
  real(kind=wp), intent(inout) :: CI(n)
  ! SGUGA: the split-graph basis is the stored one; Faroald: the
  ! configuration order of Faroald_CITrans (a signed permutation)
  if (CI_Lib_Selected == CI_Lib_SGUGA) return
  if (CI_Lib_Selected == CI_Lib_Faroald) then
    call CI_Faro_Sort(iState,iSym,'C',n,CI)
    return
  end if
  if (CI_Lib_Selected == CI_Lib_Lucia) then
    call CI_Lucia_Sort(iState,iSym,1,n,CI)
    return
  end if
  call Check_Lib('CI_Lib_File_To_Basis')
  call MCLR_Lucia_Conv(iState,iSym,CI_To_Basis,n,CI)
end subroutine CI_Lib_File_To_Basis

subroutine CI_Lib_Basis_To_File(iState,iSym,n,CI)
  integer(kind=iwp), intent(in) :: iState, iSym, n
  real(kind=wp), intent(inout) :: CI(n)
  ! SGUGA: the split-graph basis is the stored one; Faroald: back from
  ! the configuration order of Faroald_CITrans
  if (CI_Lib_Selected == CI_Lib_SGUGA) return
  if (CI_Lib_Selected == CI_Lib_Faroald) then
    call CI_Faro_Sort(iState,iSym,'O',n,CI)
    return
  end if
  if (CI_Lib_Selected == CI_Lib_Lucia) then
    call CI_Lucia_Sort(iState,iSym,0,n,CI)
    return
  end if
  call Check_Lib('CI_Lib_Basis_To_File')
  call MCLR_Lucia_Conv(iState,iSym,CI_To_File,n,CI)
end subroutine CI_Lib_Basis_To_File

!> The setup of the split graph that the selected library needs ('FULL':
!> with the coupling tables, for SGUGA; 'GRAPH': graph and walks only)
function CI_Lib_Graph_Mode() result(Mode)
  character(len=5) :: Mode
  if (CI_Lib_Selected == CI_Lib_SGUGA) then
    Mode = 'FULL'
  else
    Mode = 'GRAPH'
  end if
end function CI_Lib_Graph_Mode

subroutine Not_Yet(Caller,What)
  character(len=*), intent(in) :: Caller, What
  write(u6,'(1X,A,A,A)') Caller,': not available with this CI library yet: ',What
  call Abend()
end subroutine Not_Yet

!> SGUGA: sigma for a singlet operator (CI_Lib_Sigma; TU, TUVX in its
!> layout)
subroutine CI_SG_Sigma_Act(iState,iCSym,iSSym,Square,Have_2_el,nTU,TU,nTUVX,TUVX,nC,C,nS,S)
  integer(kind=iwp), intent(in) :: iState, iCSym, iSSym, nTU, nTUVX, nC, nS
  logical(kind=iwp), intent(in) :: Square, Have_2_el
  real(kind=wp), intent(in) :: TU(nTU), TUVX(nTUVX), C(nC)
  real(kind=wp), intent(out) :: S(nS)
  integer(kind=iwp) :: iOp, n2, nA
  real(kind=wp), allocatable :: G0(:)
  iOp = Mul(iCSym,iSSym)
  nA = sum(nAsh(1:nSym))
  if (Square) then
    if (nTU /= nA**2) call Abend()
    n2 = nTri_Elem(nA**2)
  else
    if (nTU /= nTri_Elem(nA)) call Abend()
    n2 = nTri_Elem(nTU)
  end if
  if (Have_2_el) then
    if (nTUVX < n2) call Abend()
    call CI_SG_Sigma_Run(iState,iCSym,iOp,Square,nA,nTU,TU,n2,TUVX,nC,C,nS,S)
  else
    call mma_allocate(G0,n2,Label='G0')
    G0(:) = Zero
    call CI_SG_Sigma_Run(iState,iCSym,iOp,Square,nA,nTU,TU,n2,G0,nC,C,nS,S)
    call mma_deallocate(G0)
  end if

end subroutine CI_SG_Sigma_Act

!> SGUGA: the sigma routine for the operator of CI_SG_Sigma_Act (G: the
!> two-body integrals, n2 elements)
subroutine CI_SG_Sigma_Run(iState,iCSym,iOp,Square,nA,nTU,TU,n2,G,nC,C,nS,S)
  integer(kind=iwp), intent(in) :: iState, iCSym, iOp, nA, nTU, n2, nC, nS
  logical(kind=iwp), intent(in) :: Square
  real(kind=wp), intent(in) :: TU(nTU), G(n2), C(nC)
  real(kind=wp), intent(out) :: S(nS)
  integer(kind=iwp) :: iR, nR
  real(kind=wp), allocatable :: PR(:), SR(:)
  iR = CI_Lib_Space(iState)%iRel
  if ((iR > 0) .and. (Square .or. (iOp /= 1))) call Not_Yet('CI_Lib_Sigma','GAS with other operators than H')
  if (iR > 0) then
    ! GAS: in the relaxed space of the state (it holds all intermediate
    ! states of the products)
    nR = CIS(iR)%NCSF(iCSym)
    call mma_allocate(PR,nR,Label='PR')
    call mma_allocate(SR,nR,Label='SR')
    call CI_SG_Rel_Embed(iState,iCSym,nC,C,PR)
    call sg_h_psi_rel(SGS(iR),CIS(iR),EXS(iR),PR,nR,iCSym,SR,G,n2,TU,nTU)
    call CI_SG_Rel_Project(iState,iCSym,nS,SR,S)
    call mma_deallocate(SR)
    call mma_deallocate(PR)
  else if (Square) then
    call sg_h_psi_sq(SGS(iState),CIS(iState),EXS(iState),nC,C,iCSym,nS,S,iOp,nA,TU,n2,G)
  else if (iOp /= 1) then
    ! operator of non-total symmetry (perturbations)
    call sg_h_psi_op(SGS(iState),CIS(iState),EXS(iState),nC,C,iCSym,nS,S,iOp,G,n2,TU,nTU)
  else if (CI_Lib_Space(iState)%nRsPrt > 1) then
    if (nS /= nC) call Abend()
    call sg_h_psi_ras(SGS(iState),CIS(iState),EXS(iState),C,nC,iCSym,S,G,n2,TU,nTU)
  else
    if (nS /= nC) call Abend()
    call sg_h_psi(SGS(iState),CIS(iState),EXS(iState),C,nC,iCSym,S,G,n2,TU,nTU)
  end if
end subroutine CI_SG_Sigma_Run

!> SGUGA: spin-free transition densities, mapped from the level order to
!> the symmetry-ordered active orbitals
subroutine CI_SG_Trans_Dens(iState,I12,iOpSpin,iLSym,iRSym,nL,L,nR,R,n1,Rho1,n2,Rho2,Pk)
  integer(kind=iwp), intent(in) :: iState, I12, iOpSpin, iLSym, iRSym, nL, nR, n1, n2
  real(kind=wp), intent(in) :: L(nL), R(nR)
  real(kind=wp), intent(out) :: Rho1(n1), Rho2(n2)
  logical(kind=iwp), intent(in) :: Pk
  integer(kind=iwp) :: iR, nLR, nRR
  logical(kind=iwp) :: Same
  real(kind=wp), allocatable :: LR(:), RR(:)
  ! the densities of one state (L = R), packed or not: the state-density
  ! routines
  Same = (iLSym == iRSym) .and. (nL == nR)
  if (Same) Same = all(L(:) == R(:))
  iR = CI_Lib_Space(iState)%iRel
  if (iR > 0) then
    ! GAS: in the relaxed space of the state (it holds all intermediate
    ! states of the products)
    nLR = CIS(iR)%NCSF(iLSym)
    nRR = CIS(iR)%NCSF(iRSym)
    call mma_allocate(LR,nLR,Label='LR')
    call mma_allocate(RR,nRR,Label='RR')
    call CI_SG_Rel_Embed(iState,iLSym,nL,L,LR)
    call CI_SG_Rel_Embed(iState,iRSym,nR,R,RR)
    call CI_SG_Dens_Core(iR,Same,Pk,I12,iOpSpin,iLSym,iRSym,nLR,LR,nRR,RR,n1,Rho1,n2,Rho2)
    call mma_deallocate(RR)
    call mma_deallocate(LR)
  else
    call CI_SG_Dens_Core(iState,Same,Pk,I12,iOpSpin,iLSym,iRSym,nL,L,nR,R,n1,Rho1,n2,Rho2)
  end if
end subroutine CI_SG_Trans_Dens

!> SGUGA: the densities of CI_SG_Trans_Dens in the graph of the state jS (the
!> state or its relaxed space); Same: L and R are the same state
subroutine CI_SG_Dens_Core(iState,Same,Pk,I12,iOpSpin,iLSym,iRSym,nL,L,nR,R,n1,Rho1,n2,Rho2)
  integer(kind=iwp), intent(in) :: iState, I12, iOpSpin, iLSym, iRSym, nL, nR, n1, n2
  logical(kind=iwp), intent(in) :: Same, Pk
  real(kind=wp), intent(in) :: L(nL), R(nR)
  real(kind=wp), intent(out) :: Rho1(n1), Rho2(n2)
  integer(kind=iwp) :: a, b, c, d, i, ij, ijL, j, k, kl, klL, l_, N
  integer(kind=iwp), allocatable :: L2O(:)
  real(kind=wp), allocatable :: DT(:), PA(:), PT(:), R1(:,:), R2(:), RS(:,:), SDT(:)
  N = sum(nAsh(1:nSym))
  if (SGS(iState)%nLev /= N) call Abend()
  if ((.not. Pk) .and. (n1 < N**2)) call Abend()
  call mma_allocate(L2O,N,Label='L2O')
  call SG_Level_Map(SGS(iState),L2O)
  if (Same) then
    ! one state: the state densities (packed, levels) and their layout
    call mma_allocate(DT,nTri_Elem(N),Label='DT')
    call sg_one_pdm(SGS(iState),CIS(iState),EXS(iState),L,nL,iLSym,DT,size(DT,kind=iwp))
    if (iOpSpin == 1) then
      call mma_allocate(SDT,nTri_Elem(N),Label='SDT')
      call sg_spin_pdm(SGS(iState),CIS(iState),EXS(iState),L,nL,iLSym,DT,SDT,size(DT,kind=iwp))
      if (Pk) then
        Rho1(1:size(SDT,kind=iwp)) = SDT(:)
      else
        call Packed_To_Rho(N,L2O,SDT,1,SDT,SDT,Rho1,Rho2)
      end if
      call mma_deallocate(SDT)
    else if (I12 == 2) then
      call mma_allocate(PT,nTri_Elem(nTri_Elem(N)),Label='PT')
      call mma_allocate(PA,nTri_Elem(nTri_Elem(N)),Label='PA')
      call sg_two_pdm(SGS(iState),CIS(iState),EXS(iState),L,nL,iLSym,PT,PA,size(PT,kind=iwp))
      if (Pk) then
        Rho1(1:size(DT,kind=iwp)) = DT(:)
        Rho2(1:size(PT,kind=iwp)) = PT(:)
        Rho2(size(PT,kind=iwp)+1:2*size(PT,kind=iwp)) = PA(:)
      else
        if (n2 < nTri_Elem(N**2)) call Abend()
        call Packed_To_Rho(N,L2O,DT,2,PT,PA,Rho1,Rho2)
      end if
      call mma_deallocate(PA)
      call mma_deallocate(PT)
    else if (Pk) then
      Rho1(1:size(DT,kind=iwp)) = DT(:)
    else
      call Packed_To_Rho(N,L2O,DT,1,DT,DT,Rho1,Rho2)
    end if
    call mma_deallocate(DT)
    call mma_deallocate(L2O)
    return
  end if
  call mma_allocate(R1,N,N,Label='R1')
  if (iOpSpin == 1) then
    ! the spin density (M_S = S, Wigner-Eckart form, sg_trans_pdm), the
    ! states of any symmetries
    call mma_allocate(RS,N,N,Label='RS')
    call sg_trans_pdm(SGS(iState),CIS(iState),EXS(iState),nL,L,iLSym,nR,R,iRSym,N,RS,R1,.true.)
    call mma_deallocate(RS)
  else if (I12 == 1) then
    ! one-body: sg_trans_pdm (no two-body part)
    call mma_allocate(RS,N,N,Label='RS')
    call sg_trans_pdm(SGS(iState),CIS(iState),EXS(iState),nL,L,iLSym,nR,R,iRSym,N,R1,RS,.false.)
    call mma_deallocate(RS)
  else
    call mma_allocate(R2,nTri_Elem(N**2),Label='R2')
    call sg_trans_two_pdm(SGS(iState),CIS(iState),EXS(iState),nL,L,iLSym,nR,R,iRSym,N,R1,size(R2,kind=iwp),R2)
  end if
  Rho1(:) = Zero
  do b=1,N
    do a=1,N
      Rho1(L2O(a)+(L2O(b)-1)*N) = R1(a,b)
    end do
  end do
  if (I12 == 2) then
    if (n2 < nTri_Elem(N**2)) call Abend()
    Rho2(:) = Zero
    do b=1,N
      do a=1,N
        ijL = a+(b-1)*N
        i = L2O(a)
        j = L2O(b)
        ij = i+(j-1)*N
        do d=1,N
          do c=1,N
            klL = c+(d-1)*N
            if (klL > ijL) cycle
            k = L2O(c)
            l_ = L2O(d)
            kl = k+(l_-1)*N
            Rho2(iTri(ij,kl)) = R2(iTri(ijL,klL))
          end do
        end do
      end do
    end do
  end if
  call mma_deallocate(R2,safe='*')
  call mma_deallocate(R1)
  call mma_deallocate(L2O)
end subroutine CI_SG_Dens_Core

!> SGUGA: the CSF diagonal (exact or configuration average) + ECore
subroutine CI_SG_Diag(iState,Mode,iSym,nTU,TU,nTUVX,TUVX,ECore,n,Diag)
  integer(kind=iwp), intent(in) :: iState, Mode, iSym, nTU, nTUVX, n
  real(kind=wp), intent(in) :: TU(nTU), TUVX(nTUVX), ECore
  real(kind=wp), intent(out) :: Diag(n)
  integer(kind=iwp) :: iR, nR
  real(kind=wp), allocatable :: DR(:)
  type(SGCnfList), pointer :: Cnf
  if ((Mode == CI_Diag_Exact) .and. (CI_Lib_Space(iState)%iRel > 0)) then
    ! GAS: the exact diagonal in the relaxed space of the state
    iR = CI_Lib_Space(iState)%iRel
    nR = CIS(iR)%NCSF(iSym)
    call mma_allocate(DR,nR,Label='DR')
    call sg_hdiag_fast(SGS(iR),CIS(iR),EXS(iR),nR,iSym,TUVX,nTUVX,TU,nTU,DR)
    call CI_SG_Rel_Project(iState,iSym,n,DR,Diag)
    call mma_deallocate(DR)
  else if (Mode == CI_Diag_Exact) then
    call sg_hdiag_fast(SGS(iState),CIS(iState),EXS(iState),n,iSym,TUVX,nTUVX,TU,nTU,Diag)
  else
    Cnf => SG_Cnf_List(iState,iSym)
    call SG_Cnf_Avg_Diag(iState,Cnf,TU,nTU,TUVX,nTUVX,Diag)
  end if
  Diag(:) = Diag(:)+ECore
end subroutine CI_SG_Diag

!***********************************************************************
! Faroald (string-driven RAS CI, Faroald_RAS), in its CSF basis (Faroald_CITrans);
! the vectors of the program stay in the split-graph order of the files,
! sorted to and from Faroald_CITrans for each operation. One CSF space, of the
! symmetry of the CI state.
!***********************************************************************

!> Faroald: the setup for the CI state iState, for every program. The
!> partitions (CAS, RAS, GAS) and their cumulative electron bounds come
!> from the CI space CI_Lib_Space(iState)%Space when the program has it (RASSCF; MCLR from the
!> CI-space record of the JobIph), otherwise from the RAS input (CI_Input).
!> The orbitals of Faroald are the levels: partition by partition, within
!> each by symmetry; CI_Faro_Lev(iLev) is the symmetry-ordered active orbital
!> of level iLev. The full determinant space is set up only as the
!> reference of MOLCAS_CI_VERIFY=SIGMA; the vectors of every symmetry and
!> the non-Hermitian operators use the determinant blocks of Faroald_RAS.
subroutine CI_Faro_Init(iState,ms2)
  integer(kind=iwp), intent(in) :: iState
  integer(kind=iwp), intent(in), optional :: ms2
  integer(kind=iwp) :: i, iLev, iSpin_, iSym, k, nAct, nActEl_, nFail, nOff(MxSym), nPrt, nRas(MxSym,3), nRasEl(3)
  real(kind=wp) :: nDetC1
  logical(kind=iwp) :: Full
  logical(kind=iwp), save :: Full_Note = .false., Spin_Tabs_Checked = .false.
  integer(kind=iwp), allocatable :: MaxEl(:), MinEl(:), nOrbP(:), OrbRas(:), OrbSym(:)
  ! the electrons and spin: those of the CI input; with ms2 (a determinant
  ! space at M_S = ms2/2 for transition densities between spins, RASSI)
  ! those of the state iState, whose CI space the program described
  ! (CI_Lib_Space%Space; there is no CI input)
  if (present(ms2)) then
    nActEl_ = CI_Lib_Space(iState)%nActEl
    iSpin_ = CI_Lib_Space(iState)%iSpin
  else
    nActEl_ = nActEl
    iSpin_ = iSpin
  end if
  CI_Faro_nEl = nActEl_
  CI_Faro_Sym = CI_Lib_Space(iState)%STSym
  nAct = sum(nAsh(1:nSym))
  call mma_allocate(OrbSym,max(1,nAct),Label='OrbSym')
  call mma_allocate(OrbRas,max(1,nAct),Label='OrbRas')
  if ((CI_Lib_Space(iState)%Space%nLev == nAct) .and. (CI_Lib_Space(iState)%Space%nPart >= 1)) then
    ! the CI space of the program (also GAS)
    nPrt = CI_Lib_Space(iState)%Space%nPart
    OrbSym(1:nAct) = CI_Lib_Space(iState)%Space%LevSym(1:nAct)
    OrbRas(1:nAct) = CI_Lib_Space(iState)%Space%LevPart(1:nAct)
    call mma_allocate(MinEl,nPrt,Label='MinEl')
    call mma_allocate(MaxEl,nPrt,Label='MaxEl')
    MinEl(:) = CI_Lib_Space(iState)%Space%MinEl(1:nPrt)
    MaxEl(:) = CI_Lib_Space(iState)%Space%MaxEl(1:nPrt)
  else
    ! the RAS input
    if (present(ms2)) call SysAbendMsg('CI_Faro_Init','a determinant space at M_S needs the CI space of the state','')
    call RAS_Partitions(nSym,nActEl_,nRs1,nRs2,nRs3,nHole1,nElec3,.false.,nPrt,nRas,nRasEl)
    iLev = 0
    do k=1,nPrt
      do iSym=1,nSym
        do i=1,nRas(iSym,k)
          iLev = iLev+1
          OrbSym(iLev) = iSym
          OrbRas(iLev) = k
        end do
      end do
    end do
    if (iLev /= nAct) then
      write(u6,*) 'CI_Faro_Init: the RAS partitions do not hold the active orbitals',iLev,nAct
      call Abend()
    end if
    call mma_allocate(MinEl,nPrt,Label='MinEl')
    call mma_allocate(MaxEl,nPrt,Label='MaxEl')
    call RAS_Bounds(nSym,nActEl_,nPrt,nRas(:,1:nPrt),nRasEl(1:nPrt),MinEl,MaxEl)
  end if
  ! levels -> symmetry-ordered active orbitals
  call mma_deallocate(CI_Faro_Lev,safe='*')
  call mma_allocate(CI_Faro_Lev,max(1,nAct),Label='CI_Faro_Lev')
  nOff(1) = 0
  do iSym=2,nSym
    nOff(iSym) = nOff(iSym-1)+nAsh(iSym-1)
  end do
  do iLev=1,nAct
    nOff(OrbSym(iLev)) = nOff(OrbSym(iLev))+1
    CI_Faro_Lev(iLev) = nOff(OrbSym(iLev))
  end do
  ! the tables of the full (C1) determinant space up front only as the
  ! reference of MOLCAS_CI_VERIFY=SIGMA, and only for small spaces (their
  ! occupation patterns cost O(nDet*nPattern); RASSI sets up every pair)
  Full = .false.
  if (CI_Verify('SIGMA')) then
    nDetC1 = real(Faro_Binom((nActEl_+iSpin_-1)/2,nAct),kind=wp)*real(Faro_Binom((nActEl_-iSpin_+1)/2,nAct),kind=wp)
    Full = nDetC1 <= 1.0e6_wp
    if ((.not. Full) .and. (.not. Full_Note)) then
      write(u6,'(1X,A,ES10.3,A)') 'Faroald: ',nDetC1,' determinants in the full space (> 1e6): its sigma check is skipped'
      Full_Note = .true.
    end if
  end if
  if (present(ms2)) then
    call Faro_Init(nActEl_,nAct,iSpin_,Full,ms2=ms2)
  else
    call Faro_Init(nActEl_,nAct,iSpin_,Full)
  end if
  ! MOLCAS_CI_VERIFY=YES: the CSF -> determinant spin tables for all M_S
  ! (once per run)
  if (CI_Verify('YES') .and. (.not. Spin_Tabs_Checked)) then
    call Faro_Check_Spintabs(8,nFail)
    if (nFail > 0) call SysAbendMsg('CI_Faro_Init','the Faroald spin tables failed their self-check','')
    Spin_Tabs_Checked = .true.
  end if
  call mma_allocate(CI_Faro_H,nAct,nAct,Label='CI_Faro_H')
  call mma_allocate(CI_Faro_G,nAct,nAct,nAct,nAct,Label='CI_Faro_G')
  call CI_Faro_Ints_Forget()
  if (present(ms2)) then
    call Faro_CITrans_Init(nActEl_,nAct,iSpin_,nSym,OrbSym,CI_Faro_Sym,nPrt,OrbRas,MinEl,MaxEl,ms2=ms2)
  else
    call Faro_CITrans_Init(nActEl_,nAct,iSpin_,nSym,OrbSym,CI_Faro_Sym,nPrt,OrbRas,MinEl,MaxEl)
  end if
  ! the string-driven CI (Faroald_RAS): the determinant blocks of the CI
  ! symmetry, for singlets with the spin-flip symmetry
  if (nAct > 0) then
    call mma_allocate(nOrbP,nPrt,Label='nOrbP')
    do k=1,nPrt
      nOrbP(k) = count(OrbRas(1:nAct) == k,kind=iwp)
    end do
    ! (the spin-flip symmetry only for the singlet CI itself, not for a
    ! determinant space at M_S that also holds the M_S = 0 components of
    ! higher spins)
    call Faro_RAS_Init(Faro_nela,Faro_nelb,nAct,nPrt,nOrbP,MinEl,MaxEl,nSym,OrbSym(1:nAct),CI_Faro_Sym, &
                       (iSpin_ == 1) .and. (.not. present(ms2)),Faro_Timed)
    call mma_deallocate(nOrbP)
    write(u6,'(1X,A,I0,A,I0,A)') 'Faroald: string-driven CI, ',nPrt,' partition(s), ',Faro_n_ras,' determinants of the CI symmetry'
    if ((iSpin_ == 1) .and. (.not. present(ms2))) write(u6,'(1X,A)') 'Faroald: singlet, spin-flip symmetry C(Ib,Ia) = C(Ia,Ib) used'
  end if
  ! the description of the CSF spaces, for the other symmetries
  call mma_deallocate(CI_Faro_OrbSym,safe='*')
  call mma_deallocate(CI_Faro_OrbRas,safe='*')
  call mma_deallocate(CI_Faro_MinEl,safe='*')
  call mma_deallocate(CI_Faro_MaxEl,safe='*')
  call mma_allocate(CI_Faro_OrbSym,max(1,nAct),Label='CI_Faro_OrbSym')
  call mma_allocate(CI_Faro_OrbRas,max(1,nAct),Label='CI_Faro_OrbRas')
  call mma_allocate(CI_Faro_MinEl,nPrt,Label='CI_Faro_MinEl')
  call mma_allocate(CI_Faro_MaxEl,nPrt,Label='CI_Faro_MaxEl')
  CI_Faro_OrbSym(:) = OrbSym(:)
  CI_Faro_OrbRas(:) = OrbRas(:)
  CI_Faro_MinEl(:) = MinEl(:)
  CI_Faro_MaxEl(:) = MaxEl(:)
  CI_Faro_nAct = nAct
  CI_Faro_nPrt = nPrt
  CI_Faro_Cur = CI_Faro_Sym
  CI_Faro_MS2 = -1
  if (present(ms2)) CI_Faro_MS2 = ms2
  call mma_deallocate(MaxEl)
  call mma_deallocate(MinEl)
  call mma_deallocate(OrbSym)
  call mma_deallocate(OrbRas)
  if ((Faro_ncsf() /= CI_Lib_Space(iState)%nCSF(CI_Faro_Sym)) .and. (nActEl_ > 0)) then
    write(u6,*) 'CI_Faro_Init: CSFs of Faroald and of the split graph',Faro_ncsf(),CI_Lib_Space(iState)%nCSF(CI_Faro_Sym)
    call Abend()
  end if
  ! no determinant vectors outside the library (a larger dimension of
  ! another library initialized as a reference is kept)
  CI_Lib_Space(iState)%nDet(:) = max(CI_Lib_Space(iState)%nDet(:),CI_Lib_Space(iState)%nCSF(:))
end subroutine CI_Faro_Init

subroutine CI_Faro_Close()
  call Faro_RAS_Free()
  call Faro_CITrans_Free()
  call Faro_Free()
  call mma_deallocate(CI_Faro_H,safe='*')
  call mma_deallocate(CI_Faro_G,safe='*')
  call CI_Faro_Ints_Forget()
  call mma_deallocate(CI_Faro_Lev,safe='*')
  call mma_deallocate(CI_Faro_OrbSym,safe='*')
  call mma_deallocate(CI_Faro_OrbRas,safe='*')
  call mma_deallocate(CI_Faro_MinEl,safe='*')
  call mma_deallocate(CI_Faro_MaxEl,safe='*')
  CI_Faro_Sym = 0
  CI_Faro_MS2 = -1
  CI_Faro_Cur = 0
end subroutine CI_Faro_Close

!> Faroald: Faroald_CITrans for the CSF space of symmetry iSym (the configuration
!> lists; the graph of the file order is common to all symmetries)
subroutine CI_Faro_Set_Sym(iState,iSym)
  integer(kind=iwp), intent(in) :: iState, iSym
  if (iSym == CI_Faro_Cur) return
  call Faro_sym_init(CI_Faro_nEl,CI_Faro_nAct,nSym,CI_Faro_OrbSym,iSym,CI_Faro_nPrt,CI_Faro_OrbRas,CI_Faro_MinEl, &
                     CI_Faro_MaxEl)
  CI_Faro_Cur = iSym
  if (Faro_ncsf() /= CI_Lib_Space(iState)%nCSF(iSym)) then
    write(u6,*) 'CI_Faro_Set_Sym: CSFs of Faroald and of the split graph',iSym,Faro_ncsf(),CI_Lib_Space(iState)%nCSF(iSym)
    call Abend()
  end if
end subroutine CI_Faro_Set_Sym

!> Faroald: CI_Faro_H, CI_Faro_G over the levels from the integrals of CI_Lib_Sigma
!> (Hermitian, full triangles over the symmetry-ordered active orbitals);
!> only the elements allowed by the operator symmetry iOp are taken
subroutine CI_Faro_Ints_Act(iOp,nTU,TU,nTUVX,TUVX,Have_2_el)
  integer(kind=iwp), intent(in) :: iOp, nTU, nTUVX
  real(kind=wp), intent(in) :: TU(nTU), TUVX(nTUVX)
  logical(kind=iwp), intent(in) :: Have_2_el
  integer(kind=iwp) :: it, iu, iv, ix, otu, ovx
  if (nTU /= nTri_Elem(Faro_nOrb)) call Abend()
  if (Have_2_el .and. (nTUVX < nTri_Elem(nTU))) call Abend()
  if (CI_Faro_Ints_Same(iOp,nTU,TU,nTUVX,TUVX,Have_2_el)) return
  do iu=1,Faro_nOrb
    do it=1,Faro_nOrb
      otu = iTri(CI_Faro_Lev(it),CI_Faro_Lev(iu))
      CI_Faro_H(it,iu) = TU(otu)
      do ix=1,Faro_nOrb
        do iv=1,Faro_nOrb
          if (Have_2_el .and. (CI_Faro_Sym4(it,iu,iv,ix) == iOp)) then
            ovx = iTri(CI_Faro_Lev(iv),CI_Faro_Lev(ix))
            CI_Faro_G(it,iu,iv,ix) = TUVX(iTri(otu,ovx))
          else
            CI_Faro_G(it,iu,iv,ix) = Zero
          end if
        end do
      end do
    end do
  end do
end subroutine CI_Faro_Ints_Act

!> CI_Faro_Ints_Act: .true. if CI_Faro_H/G already hold these integrals;
!> else they are stored as the new key (the caller converts them).
function CI_Faro_Ints_Same(iOp,nTU,TU,nTUVX,TUVX,Have_2_el) result(Same)
  integer(kind=iwp), intent(in) :: iOp, nTU, nTUVX
  real(kind=wp), intent(in) :: TU(nTU), TUVX(nTUVX)
  logical(kind=iwp), intent(in) :: Have_2_el
  logical(kind=iwp) :: Same
  integer(kind=iwp) :: n2
  n2 = 0
  if (Have_2_el) n2 = nTri_Elem(nTU)
  Same = .false.
  if ((CI_Faro_Ints_Op == iOp) .and. (CI_Faro_Ints_2el .eqv. Have_2_el) .and. allocated(CI_Faro_Ints_TU)) then
    if ((size(CI_Faro_Ints_TU,kind=iwp) == nTU) .and. (size(CI_Faro_Ints_TUVX,kind=iwp) == max(1,n2))) then
      Same = all(CI_Faro_Ints_TU(:) == TU(:))
      if (Same .and. (n2 > 0)) Same = all(CI_Faro_Ints_TUVX(1:n2) == TUVX(1:n2))
    end if
  end if
  if (Same) return
  call CI_Faro_Ints_Forget()
  call mma_allocate(CI_Faro_Ints_TU,nTU,Label='CI_Faro_Ints_TU')
  call mma_allocate(CI_Faro_Ints_TUVX,max(1,n2),Label='CI_Faro_Ints_TUVX')
  CI_Faro_Ints_TU(:) = TU(:)
  CI_Faro_Ints_TUVX(:) = Zero
  if (n2 > 0) CI_Faro_Ints_TUVX(1:n2) = TUVX(1:n2)
  CI_Faro_Ints_Op = iOp
  CI_Faro_Ints_2el = Have_2_el
end function CI_Faro_Ints_Same

!> CI_Faro_H/G no longer hold the integrals of the last CI_Faro_Ints_Act.
subroutine CI_Faro_Ints_Forget()
  call mma_deallocate(CI_Faro_Ints_TU,safe='*')
  call mma_deallocate(CI_Faro_Ints_TUVX,safe='*')
  CI_Faro_Ints_Op = 0
  CI_Faro_Ints_2el = .false.
end subroutine CI_Faro_Ints_Forget

!> Faroald: CI_Faro_H, CI_Faro_G (over the levels) of a non-Hermitian operator
!> of symmetry iOp (Square) for Faro_RAS_sigma: H1 = h(t,u), the full
!> nA x nA matrix, G2 = g(tu,vx) at iTri(tu,vx), square pair index tu =
!> (u-1)*N+t, both over the symmetry-ordered active orbitals (the layout of
!> CI_Lib_Sigma); h and g are taken as they are (no effective one-electron
!> term)
subroutine CI_Faro_Ints_Sq_RAS(iOp,N,H1,nG2,G2,Have_2_el)
  integer(kind=iwp), intent(in) :: iOp, N, nG2
  real(kind=wp), intent(in) :: H1(N,N), G2(nG2)
  logical(kind=iwp), intent(in) :: Have_2_el
  integer(kind=iwp) :: it, iu, iv, ix, otu, ovx
  if (N /= Faro_nOrb) call Abend()
  if (Have_2_el .and. (nG2 < nTri_Elem(N**2))) call Abend()
  call CI_Faro_Ints_Forget()
  do iu=1,N
    do it=1,N
      otu = CI_Faro_Lev(it)+(CI_Faro_Lev(iu)-1)*N
      CI_Faro_H(it,iu) = H1(CI_Faro_Lev(it),CI_Faro_Lev(iu))
      do ix=1,N
        do iv=1,N
          ovx = CI_Faro_Lev(iv)+(CI_Faro_Lev(ix)-1)*N
          if (Have_2_el .and. (CI_Faro_Sym4(it,iu,iv,ix) == iOp)) then
            CI_Faro_G(it,iu,iv,ix) = G2(iTri(otu,ovx))
          else
            CI_Faro_G(it,iu,iv,ix) = Zero
          end if
        end do
      end do
    end do
  end do
end subroutine CI_Faro_Ints_Sq_RAS

!> Faroald: the symmetry of the product of the orbitals of levels t, u,
!> v, x
function CI_Faro_Sym4(it,iu,iv,ix) result(iS)
  integer(kind=iwp), intent(in) :: it, iu, iv, ix
  integer(kind=iwp) :: iS
  iS = Mul(Mul(CI_Faro_OrbSym(it),CI_Faro_OrbSym(iu)),Mul(CI_Faro_OrbSym(iv),CI_Faro_OrbSym(ix)))
end function CI_Faro_Sym4

!> Faroald: S = H C in the CSF space of the CI state (CI_Lib_Sigma; TU,
!> TUVX in its layout)
subroutine CI_Faro_Sigma_Act(iState,iCSym,iSSym,Square,Have_2_el,nTU,TU,nTUVX,TUVX,nC,C,nS,S)
  integer(kind=iwp), intent(in) :: iState, iCSym, iSSym, nTU, nTUVX, nC, nS
  logical(kind=iwp), intent(in) :: Square, Have_2_el
  real(kind=wp), intent(in) :: TU(nTU), TUVX(nTUVX), C(nC)
  real(kind=wp), intent(out) :: S(nS)
  real(kind=wp), allocatable :: PC(:,:), PS(:,:), VR(:), WR(:)
  ! the string-driven CI in the determinant blocks of the symmetries of C
  ! and S
  if (Square) then
    call CI_Faro_Ints_Sq_RAS(Mul(iCSym,iSSym),Faro_nOrb,TU,nTUVX,TUVX,Have_2_el)
  else
    call CI_Faro_Ints_Act(Mul(iCSym,iSSym),nTU,TU,nTUVX,TUVX,Have_2_el)
  end if
  call mma_allocate(VR,max(1,Faro_RAS_ndet(iCSym)),Label='VR')
  call mma_allocate(WR,max(1,Faro_RAS_ndet(iSSym)),Label='WR')
  call CI_Faro_Set_Sym(iState,iCSym)
  call Faro_csf2ras(C,VR)
  call Faro_RAS_sigma(CI_Faro_H,CI_Faro_G,VR,WR,iCSym,iSSym,Square)
  call CI_Faro_Set_Sym(iState,iSSym)
  call Faro_ras2csf(WR,S)
  call mma_deallocate(WR)
  call mma_deallocate(VR)
  ! CI development (MOLCAS_CI_VERIFY=SIGMA): once against the sigma of the
  ! full determinant space (P H P), if its tables are set up (Hermitian
  ! operators of the CI symmetry)
  if ((.not. CI_Chk_Faro_RAS) .and. CI_Verify('SIGMA') .and. Faro_Full .and. (iCSym == CI_Faro_Sym) .and. &
      (iSSym == CI_Faro_Sym) .and. (.not. Square)) then
    call mma_allocate(PC,Faro_ndeta,Faro_ndetb,Label='PC')
    call mma_allocate(PS,Faro_ndeta,Faro_ndetb,Label='PS')
    call mma_allocate(VR,nC,Label='SF')
    call Faro_csf2sd(C,PC)
    PS(:,:) = Zero
    call Faro_sigma_update(CI_Faro_H,CI_Faro_G,PS,PC)
    call Faro_sd2csf(PS,VR)
    call CI_Chk_Report_Dev('Faroald: string-driven sigma vs full determinant space',maxval(abs(VR(:)-S(:))), &
                           1.0e-10_wp*max(One,maxval(abs(VR(:)))),CI_Chk_Faro_RAS)
    call mma_deallocate(VR)
    call mma_deallocate(PS)
    call mma_deallocate(PC)
  end if
end subroutine CI_Faro_Sigma_Act

!> Faroald: the spin-free transition densities (as CI_SG_Trans_Dens), mapped
!> from the levels to the symmetry-ordered active orbitals
subroutine CI_Faro_Trans_Dens(iState,I12,iOpSpin,iLSym,iRSym,nL,L,nR,R,n1,Rho1,n2,Rho2)
  integer(kind=iwp), intent(in) :: iState, I12, iOpSpin, iLSym, iRSym, nL, nR, n1, n2
  real(kind=wp), intent(in) :: L(nL), R(nR)
  real(kind=wp), intent(out) :: Rho1(n1), Rho2(n2)
  integer(kind=iwp) :: ij, it, iu, iv, ix, kl, N
  real(kind=wp), allocatable :: BR(:), KR(:), P2(:,:,:,:), SD(:)
  N = Faro_nOrb
  if (n1 < N**2) call Abend()
  ! the determinant blocks of the symmetries of L and R
  call mma_allocate(BR,max(1,Faro_RAS_ndet(iLSym)),Label='BR')
  call mma_allocate(KR,max(1,Faro_RAS_ndet(iRSym)),Label='KR')
  call CI_Faro_Set_Sym(iState,iLSym)
  call Faro_csf2ras(L,BR)
  call CI_Faro_Set_Sym(iState,iRSym)
  call Faro_csf2ras(R,KR)
  ! spin-free D = da+db or the spin density SD = da-db (M_S = S)
  Rho1(:) = Zero
  call mma_allocate(SD,N*N,Label='SD')
  if (iOpSpin == 1) then
    call CI_Faro_Det_One(iLSym,size(BR,kind=iwp),BR,iRSym,size(KR,kind=iwp),KR,N,SD,Rho1)
  else
    call CI_Faro_Det_One(iLSym,size(BR,kind=iwp),BR,iRSym,size(KR,kind=iwp),KR,N,Rho1,SD)
  end if
  call mma_deallocate(SD)
  if (I12 == 2) then
    if (n2 < nTri_Elem(N**2)) call Abend()
    call mma_allocate(P2,N,N,N,N,Label='P2')
    call Faro_RAS_trans_two_pdm(BR,KR,P2,iLSym,iRSym)
    Rho2(:) = Zero
    do iu=1,N
      do it=1,N
        ij = CI_Faro_Lev(it)+(CI_Faro_Lev(iu)-1)*N
        do ix=1,N
          do iv=1,N
            kl = CI_Faro_Lev(iv)+(CI_Faro_Lev(ix)-1)*N
            if (kl > ij) cycle
            Rho2(iTri(ij,kl)) = P2(it,iu,iv,ix)
          end do
        end do
      end do
    end do
    call mma_deallocate(P2)
  end if
  call mma_deallocate(KR)
  call mma_deallocate(BR)
end subroutine CI_Faro_Trans_Dens

!> Faroald: the one-body transition densities of the RAS determinant vectors
!> Bra (symmetry iBSym) and Ket (iKSym) of the current determinant space,
!> square over the symmetry-ordered active orbitals (CI_Faro_Lev):
!> D(t,u) = <Bra|E_tu|Ket> and SD(t,u) = <Bra|a+_ta a_ua - a+_tb a_ub|Ket>
subroutine CI_Faro_Det_One(iBSym,nB,Bra,iKSym,nK,Ket,N,D,SD)
  integer(kind=iwp), intent(in) :: iBSym, nB, iKSym, nK, N
  real(kind=wp), intent(in) :: Bra(nB), Ket(nK)
  real(kind=wp), intent(out) :: D(N*N), SD(N*N)
  integer(kind=iwp) :: it, iu, k
  real(kind=wp), allocatable :: DL(:,:), SDL(:,:)
  call mma_allocate(DL,N,N,Label='DL')
  call mma_allocate(SDL,N,N,Label='SDL')
  call Faro_RAS_trans_one_pdm(Bra,Ket,DL,SDL,iBSym,iKSym)
  do iu=1,N
    do it=1,N
      k = CI_Faro_Lev(it)+(CI_Faro_Lev(iu)-1)*N
      D(k) = DL(it,iu)
      SD(k) = SDL(it,iu)
    end do
  end do
  call mma_deallocate(SDL)
  call mma_deallocate(DL)
end subroutine CI_Faro_Det_One

!> A determinant space for transition densities between CI states of
!> different spin (RASSI): the CSFs of the CI state iState (its electrons,
!> spin and CI_Lib_Space%Space, set up by the program) expanded in the
!> determinants of M_S = ms2/2, with the library Lib (only Faroald so far;
!> it is named here, not taken from CI_Lib_Selected, because a RASSI run
!> also uses SGUGA for the pairs of one spin). States of the same
!> electrons, orbitals and CI space share the determinant space, so the
!> vectors of two states expanded one after the other (each after its own
!> CI_Lib_Det_Init) can be combined in CI_Lib_Det_Dens. Freed by
!> CI_Lib_Det_Close.
subroutine CI_Lib_Det_Init(iState,ms2,Lib)
  integer(kind=iwp), intent(in) :: iState, ms2, Lib
  if (Lib /= CI_Lib_Faroald) call Not_Yet('CI_Lib_Det_Init','determinant spaces other than those of Faroald')
  call CI_Faro_Close()
  call CI_Faro_Init(iState,ms2=ms2)
end subroutine CI_Lib_Det_Init

!> The length of a determinant vector of symmetry iSym (CI_Lib_Det_Init)
function CI_Lib_Det_nDet(iSym) result(n)
  integer(kind=iwp) :: n
  integer(kind=iwp), intent(in) :: iSym
  n = max(1,Faro_RAS_ndet(iSym))
end function CI_Lib_Det_nDet

!> The CSF vector CI (symmetry iSym, in the order of the files) of the CI
!> state of CI_Lib_Det_Init expanded in its determinants: Det
subroutine CI_Lib_Det_Expand(iState,iSym,n,CI,nD,Det)
  integer(kind=iwp), intent(in) :: iState, iSym, n, nD
  real(kind=wp), intent(in) :: CI(n)
  real(kind=wp), intent(out) :: Det(nD)
  real(kind=wp), allocatable :: V(:)
  call mma_allocate(V,n,Label='V')
  V(:) = CI(:)
  call CI_Faro_Sort(iState,iSym,'C',n,V)
  call Faro_csf2ras(V,Det)
  call mma_deallocate(V)
end subroutine CI_Lib_Det_Expand

!> One-body transition densities of the determinant vectors Bra (symmetry
!> iBSym) and Ket (iKSym) of CI_Lib_Det_Expand, square over the
!> symmetry-ordered active orbitals: D(t,u) = <Bra|E_tu|Ket>, SD(t,u) =
!> <Bra|a+_ta a_ua - a+_tb a_ub|Ket> (at the M_S of CI_Lib_Det_Init)
subroutine CI_Lib_Det_Dens(iBSym,nB,Bra,iKSym,nK,Ket,nAct,D,SD)
  integer(kind=iwp), intent(in) :: iBSym, nB, iKSym, nK, nAct
  real(kind=wp), intent(in) :: Bra(nB), Ket(nK)
  real(kind=wp), intent(out) :: D(nAct*nAct), SD(nAct*nAct)
  if (nAct /= CI_Faro_nAct) call SysAbendMsg('CI_Lib_Det_Dens','the active orbitals differ from those of the setup','')
  call CI_Faro_Det_One(iBSym,nB,Bra,iKSym,nK,Ket,nAct,D,SD)
end subroutine CI_Lib_Det_Dens

!> The CSF vector CI (symmetry iSym, n CSFs, in the order of the files) of
!> the CI state iState expanded at M_S = ms2/2 (0 <= ms2 <= 2S, ms2 - 2S
!> even) in an explicit list of determinants: DA(k), DB(k) the alpha and
!> beta occupations (bit l-1: level l of the split graph of iState), DC(k)
!> the coefficient, sorted by (DA, DB) (for CI_Lib_Det_Ann), in the canonical
!> phase of the CI interface: the determinant is the product of the creation
!> operators from the top level down, the beta before the alpha one of a
!> level (that of CSF_Det_Expand). Determinants with a zero coefficient may
!> be missing. Faroald: its own determinants (CI_Lib_Det_Init, which the
!> caller has set up for iState and ms2), brought to the canonical phase.
!> SGUGA: the CSFs expanded at M_S = S and lowered (CI_SG_Det_List). The
!> list must fit into the memory (stop with the size otherwise); it is meant
!> for output and checks of small CI spaces.
subroutine CI_Lib_Det_List(iState,iSym,ms2,n,CI,nD,DA,DB,DC)
  integer(kind=iwp), intent(in) :: iState, iSym, ms2, n
  real(kind=wp), intent(in) :: CI(n)
  integer(kind=iwp), intent(out) :: nD
  integer(kind=iwp), allocatable, intent(out) :: DA(:), DB(:)
  real(kind=wp), allocatable, intent(out) :: DC(:)
  integer(kind=iwp) :: iS2, k, nLev
  real(kind=wp) :: Dev
  character(len=48) :: Txt
  real(kind=wp), allocatable :: V(:)
  nLev = SGS(iState)%nLev
  if (nLev > bit_size(0_iwp)-2) then
    write(Txt,'(A,I0,A,I0)') 'at most ',bit_size(0_iwp)-2,' active orbitals, here ',nLev
    call SysAbendMsg('CI_Lib_Det_List','too many active orbitals for the determinant bit strings',Txt)
  end if
  iS2 = CI_Lib_Space(iState)%iSpin-1
  if ((ms2 < 0) .or. (ms2 > iS2) .or. (mod(iS2-ms2,2) /= 0)) then
    write(Txt,'(A,I0,A,I0)') '2S = ',iS2,', 2M_S = ',ms2
    call SysAbendMsg('CI_Lib_Det_List','M_S out of range:',' '//trim(Txt))
  end if
  select case (CI_Lib_Selected)
    case (CI_Lib_Faroald)
      if (.not. CI_Faro_Det_Ready(iState,ms2)) then
        write(Txt,'(3(A,I0))') '2M_S ',CI_Faro_MS2,', electrons ',CI_Faro_nEl,', orbitals ',CI_Faro_nAct
        call SysAbendMsg('CI_Lib_Det_List','no determinant space of Faroald (CI_Lib_Det_Init) for this state:',' '//trim(Txt))
      end if
      nD = CI_Lib_Det_nDet(iSym)
      call CI_Det_Mem_Check(nD,'Faroald determinants')
      call mma_allocate(V,nD,Label='V')
      call CI_Lib_Det_Expand(iState,iSym,n,CI,nD,V)
      call mma_allocate(DA,nD,Label='DA')
      call mma_allocate(DB,nD,Label='DB')
      call mma_allocate(DC,nD,Label='DC')
      call Faro_RAS_det_occ(iSym,nD,DA,DB)
      do k=1,nD
        DC(k) = real(Det_Phase_Faro(nLev,DA(k),DB(k)),kind=wp)*V(k)
      end do
      call mma_deallocate(V)
      call Det_Sort_Merge(nD,DA,DB,DC)
      if (CI_Verify('SIGMA')) call CI_Chk_Det_List(iState,iSym,ms2,n,CI,nD,DA,DB,DC)
    case (CI_Lib_SGUGA)
      call CI_SG_Det_List(iState,iSym,ms2,n,CI,nD,DA,DB,DC)
    case default
      call Not_Yet('CI_Lib_Det_List','determinant lists of this library')
  end select
  ! the expansion is orthonormal: a determinant space that does not hold
  ! the CSF space (or a wrong lowering) changes the norm
  Dev = abs(sum(DC(1:nD)**2)-sum(CI(:)**2))
  if (Dev > 1.0e-10_wp*max(One,sum(CI(:)**2))) then
    write(Txt,'(A,ES10.3)') 'difference of the norms ',Dev
    call SysAbendMsg('CI_Lib_Det_List','the determinant list does not keep the norm of the CI vector:',' '//trim(Txt))
  end if
end subroutine CI_Lib_Det_List

!> SGUGA part of CI_Lib_Det_List: every CSF (step vector of the split graph
!> of iState) expanded at M_S = S (CSF_Det_Expand), times its coefficient,
!> the equal determinants merged, then S - M_S lowering steps (Det_Lower).
subroutine CI_SG_Det_List(iState,iSym,ms2,n,CI,nD,DA,DB,DC)
  integer(kind=iwp), intent(in) :: iState, iSym, ms2, n
  real(kind=wp), intent(in) :: CI(n)
  integer(kind=iwp), intent(out) :: nD
  integer(kind=iwp), allocatable, intent(out) :: DA(:), DB(:)
  real(kind=wp), allocatable, intent(out) :: DC(:)
  integer(kind=iwp) :: I, iS2, m2, nLev, nTot, nX
  character(len=48) :: Txt
  integer(kind=iwp), allocatable :: Step(:), XA(:), XB(:)
  real(kind=wp), allocatable :: XC(:)
  nLev = SGS(iState)%nLev
  iS2 = CI_Lib_Space(iState)%iSpin-1
  if (n /= CIS(iState)%NCSF(iSym)) then
    write(Txt,'(A,I0,A,I0)') 'n = ',n,', CSFs ',CIS(iState)%NCSF(iSym)
    call SysAbendMsg('CI_SG_Det_List','the CI vector does not fit the split graph:',' '//trim(Txt))
  end if
  call mma_allocate(Step,max(1,nLev),Label='Step')
  ! the length of the list before merging: 2**(open shells) per CSF
  nTot = 0
  do I=1,n
    call SG_CSF_StepVec(SGS(iState),CIS(iState),iSym,I,Step)
    nTot = nTot+2**count((Step(1:nLev) == 1) .or. (Step(1:nLev) == 2),kind=iwp)
  end do
  call CI_Det_Mem_Check(nTot,'SGUGA determinant expansion')
  call mma_allocate(DA,max(1,nTot),Label='DA')
  call mma_allocate(DB,max(1,nTot),Label='DB')
  call mma_allocate(DC,max(1,nTot),Label='DC')
  nD = 0
  do I=1,n
    call SG_CSF_StepVec(SGS(iState),CIS(iState),iSym,I,Step)
    call CSF_Det_Expand(nLev,Step(1:nLev),nX,XA,XB,XC)
    DA(nD+1:nD+nX) = XA(1:nX)
    DB(nD+1:nD+nX) = XB(1:nX)
    DC(nD+1:nD+nX) = CI(I)*XC(1:nX)
    nD = nD+nX
    call mma_deallocate(XA)
    call mma_deallocate(XB)
    call mma_deallocate(XC)
  end do
  call mma_deallocate(Step)
  call Det_Sort_Merge(nD,DA,DB,DC)
  m2 = iS2
  do while (m2 > ms2)
    call Det_Lower(nLev,iS2,m2,nD,DA,DB,DC)
    m2 = m2-2
  end do
end subroutine CI_SG_Det_List

!> MOLCAS_CI_VERIFY=SIGMA: the determinant list of Faroald (nD; DA, DB, DC)
!> compared, entry by entry, with that of SGUGA (CI_SG_Det_List: expansion
!> at M_S = S and lowering) for the split graph of iState; entries below
!> 1e-12 are ignored on both sides.
subroutine CI_Chk_Det_List(iState,iSym,ms2,n,CI,nD,DA,DB,DC)
  integer(kind=iwp), intent(in) :: iState, iSym, ms2, n, nD, DA(nD), DB(nD)
  real(kind=wp), intent(in) :: CI(n), DC(nD)
  integer(kind=iwp) :: i, j, nS
  real(kind=wp) :: Dev
  logical(kind=iwp), save :: Done = .false.
  integer(kind=iwp), allocatable :: SA(:), SB(:)
  real(kind=wp), allocatable :: SC(:)
  real(kind=wp), parameter :: Tiny = 1.0e-12_wp
  call CI_SG_Det_List(iState,iSym,ms2,n,CI,nS,SA,SB,SC)
  ! both lists are sorted by (DA, DB): walk them together
  Dev = Zero
  i = 1
  j = 1
  do while ((i <= nD) .or. (j <= nS))
    if (i > nD) then
      Dev = max(Dev,abs(SC(j)))
      j = j+1
    else if (j > nS) then
      Dev = max(Dev,abs(DC(i)))
      i = i+1
    else if ((DA(i) == SA(j)) .and. (DB(i) == SB(j))) then
      Dev = max(Dev,abs(DC(i)-SC(j)))
      i = i+1
      j = j+1
    else if ((DA(i) < SA(j)) .or. ((DA(i) == SA(j)) .and. (DB(i) < SB(j)))) then
      if (abs(DC(i)) > Tiny) Dev = max(Dev,abs(DC(i)))
      i = i+1
    else
      if (abs(SC(j)) > Tiny) Dev = max(Dev,abs(SC(j)))
      j = j+1
    end if
  end do
  call mma_deallocate(SA)
  call mma_deallocate(SB)
  call mma_deallocate(SC)
  call CI_Chk_Report_Dev('Determinant list: Faroald vs SGUGA (lowered from M_S = S)',Dev,1.0e-10_wp,Done)
end subroutine CI_Chk_Det_List

!> One spin lowering step S_- = Sum_k a+_(k,beta) a_(k,alpha) on the list
!> (DA, DB, DC; nD determinants, canonical phase) of a state of spin
!> S = iS2/2 at M_S = M = m2/2, normalized: S_-|S,M> =
!> sqrt((S+M)(S-M+1)) |S,M-1>, so each term is divided by
!> sqrt((S+M)(S-M+1)) = sqrt((iS2+m2)*(iS2-m2+2))/2. In the canonical order
!> (levels descending, beta before alpha in a level) a+_(k,beta) takes the
!> place of a_(k,alpha) with no operator in between: no sign. The result
!> (at M_S = M-1) replaces the list, sorted and merged.
subroutine Det_Lower(nLev,iS2,m2,nD,DA,DB,DC)
  integer(kind=iwp), intent(in) :: nLev, iS2, m2
  integer(kind=iwp), intent(inout) :: nD
  integer(kind=iwp), allocatable, intent(inout) :: DA(:), DB(:)
  real(kind=wp), allocatable, intent(inout) :: DC(:)
  integer(kind=iwp) :: k, l, m, nNew
  real(kind=wp) :: Fac
  integer(kind=iwp), allocatable :: TA(:), TB(:)
  real(kind=wp), allocatable :: TC(:)
  nNew = 0
  do k=1,nD
    nNew = nNew+popcnt(iand(DA(k),not(DB(k))))
  end do
  call CI_Det_Mem_Check(nNew,'SGUGA spin lowering')
  call mma_allocate(TA,max(1,nNew),Label='TA')
  call mma_allocate(TB,max(1,nNew),Label='TB')
  call mma_allocate(TC,max(1,nNew),Label='TC')
  Fac = Two/sqrt(real((iS2+m2)*(iS2-m2+2),kind=wp))
  m = 0
  do k=1,nD
    do l=1,nLev
      if (btest(DA(k),l-1) .and. (.not. btest(DB(k),l-1))) then
        m = m+1
        TA(m) = ibclr(DA(k),l-1)
        TB(m) = ibset(DB(k),l-1)
        TC(m) = Fac*DC(k)
      end if
    end do
  end do
  call Det_Sort_Merge(m,TA,TB,TC)
  call mma_deallocate(DA)
  call mma_deallocate(DB)
  call mma_deallocate(DC)
  call mma_allocate(DA,max(1,m),Label='DA')
  call mma_allocate(DB,max(1,m),Label='DB')
  call mma_allocate(DC,max(1,m),Label='DC')
  DA(1:m) = TA(1:m)
  DB(1:m) = TB(1:m)
  DC(1:m) = TC(1:m)
  nD = m
  call mma_deallocate(TA)
  call mma_deallocate(TB)
  call mma_deallocate(TC)
end subroutine Det_Lower

!> Does the determinant space of Faroald (CI_Lib_Det_Init) hold the CSF
!> space of the CI state iState at M_S = ms2/2: the same M_S, electrons and
!> CI space (orbital symmetries, partitions and their electron bounds, as
!> CI_Lib_Space(iState)%Space describes it)?
function CI_Faro_Det_Ready(iState,ms2) result(Ready)
  logical(kind=iwp) :: Ready
  integer(kind=iwp), intent(in) :: iState, ms2
  integer(kind=iwp) :: n, nP
  Ready = (CI_Faro_MS2 >= 0) .and. (CI_Faro_MS2 == ms2) .and. (CI_Faro_nEl == CI_Lib_Space(iState)%nActEl)
  if (.not. Ready) return
  n = CI_Lib_Space(iState)%Space%nLev
  nP = CI_Lib_Space(iState)%Space%nPart
  Ready = (n == CI_Faro_nAct) .and. (nP == CI_Faro_nPrt)
  if (.not. Ready) return
  if (n > 0) Ready = all(CI_Lib_Space(iState)%Space%LevSym(1:n) == CI_Faro_OrbSym(1:n)) .and. &
                     all(CI_Lib_Space(iState)%Space%LevPart(1:n) == CI_Faro_OrbRas(1:n))
  if (Ready .and. (nP > 0)) Ready = all(CI_Lib_Space(iState)%Space%MinEl(1:nP) == CI_Faro_MinEl(1:nP)) .and. &
                                    all(CI_Lib_Space(iState)%Space%MaxEl(1:nP) == CI_Faro_MaxEl(1:nP))
end function CI_Faro_Det_Ready

!> The position of the determinant (a, b) in the sorted list (DA, DB; nD
!> entries; CI_Lib_Det_List), 0 if it is not there
function CI_Lib_Det_Find(nD,DA,DB,a,b) result(k)
  integer(kind=iwp) :: k
  integer(kind=iwp), intent(in) :: nD, DA(nD), DB(nD), a, b
  integer(kind=iwp) :: Hi, Lo
  call Det_Alpha_Range(nD,DA,a,Lo,Hi)
  k = 0
  if (Lo <= Hi) k = Det_Find_B(Lo,Hi,DB,b)
end function CI_Lib_Det_Find

!> The sign between a determinant written in another orbital order and the
!> canonical phase of the CI interface: the determinant (a, b: alpha and
!> beta occupations, bit l-1 = level l) written as the product of the
!> creation operators of the orbitals i = nOrb, ..., 1, the beta before the
!> alpha one of an orbital, where orbital i is level Lev(i). The canonical
!> order is the same over the levels (from the top level down), so the sign
!> is the parity of the permutation between the two orders of the occupied
!> spin orbitals.
function CI_Lib_Det_Phase(nOrb,Lev,a,b) result(Phase)
  integer(kind=iwp) :: Phase
  integer(kind=iwp), intent(in) :: nOrb, Lev(nOrb), a, b
  integer(kind=iwp) :: i, j, m, nInv, R(2*nOrb)
  ! the occupied spin orbitals from the left: key 2l (beta) or 2l-1 (alpha)
  ! of level l; the canonical order has the keys descending
  m = 0
  do i=nOrb,1,-1
    if (btest(b,Lev(i)-1)) then
      m = m+1
      R(m) = 2*Lev(i)
    end if
    if (btest(a,Lev(i)-1)) then
      m = m+1
      R(m) = 2*Lev(i)-1
    end if
  end do
  nInv = 0
  do i=1,m-1
    do j=i+1,m
      if (R(i) < R(j)) nInv = nInv+1
    end do
  end do
  Phase = 1-2*mod(nInv,2)
end function CI_Lib_Det_Phase

!> Stop with the size if a determinant list of n entries does not fit: it
!> takes 3 words per entry, and Det_Sort_Merge 5 more.
subroutine CI_Det_Mem_Check(n,What)
  integer(kind=iwp), intent(in) :: n
  character(len=*), intent(in) :: What
  integer(kind=iwp) :: MaxMem
  character(len=80) :: Txt
  call mma_maxDBLE(MaxMem)
  if (8*n > MaxMem) then
    write(Txt,'(I0,A,I0,A,I0,A)') n,' determinants need ',8*n,' words, ',MaxMem,' available'
    call SysAbendMsg('CI_Lib_Det_List',What//': not enough memory:',' '//trim(Txt))
  end if
end subroutine CI_Det_Mem_Check

!> The Dyson amplitudes between the states of two CI states with N and N-1
!> electrons (RASSI), the same for every library. Side k (1, 2): nSt states
!> of the CI state iState (its split graph set up by the program; electrons
!> nActE, multiplicity MPlet, the RAS input nRs1..nEle3 for the libraries
!> that need a CI space) at M_S = MSProj/2 (= S). Faroald: the determinant
!> space of iState (CI_Lib_Det_Init, which also serves the CI transformation
!> of these states until the next side is set up). The vectors come with
!> CI_Lib_Dyson_Add, the amplitudes from CI_Lib_Dyson; freed by
!> CI_Lib_Dyson_Close.
subroutine CI_Lib_Dyson_Side(k,iState,nSt,nIrr,nActE,MPlet,MSProj,nRs1,nRs2,nRs3,nHole1,nEle3)
  integer(kind=iwp), intent(in) :: k, iState, nSt, nIrr, nActE, MPlet, MSProj, nRs1(nIrr), nRs2(nIrr), nRs3(nIrr), nHole1, nEle3
  if ((k < 1) .or. (k > 2)) call SysAbendMsg('CI_Lib_Dyson_Side','the side k must be 1 or 2','')
  select case (CI_Lib_Selected)
    case (CI_Lib_SGUGA)
    case (CI_Lib_Faroald)
      call CI_Space_From_RAS(iState,nIrr,nActE,MPlet,nRs1,nRs2,nRs3,nHole1,nEle3)
      call CI_Lib_Det_Init(iState,MSProj,CI_Lib_Faroald)
    case default
      call Not_Yet('CI_Lib_Dyson_Side','Dyson amplitudes with this CI library')
  end select
  CI_Dys(k)%iState = iState
  CI_Dys(k)%MS2 = MSProj
  CI_Dys(k)%nSt = nSt
  CI_Dys(k)%nTot = 0
  call mma_allocate(CI_Dys(k)%Off,nSt+1,Label='CI_Dys_Off')
  CI_Dys(k)%Off(:) = 0
end subroutine CI_Lib_Dyson_Side

!> The state iSt (CSF vector CI of symmetry LSym, nConf CSFs, in the order
!> of the files) of side k (CI_Lib_Dyson_Side); the states of a side come
!> in order. SGUGA keeps the vector, Faroald its determinant list.
subroutine CI_Lib_Dyson_Add(k,iSt,LSym,nConf,CI)
  integer(kind=iwp), intent(in) :: k, iSt, LSym, nConf
  real(kind=wp), intent(in) :: CI(nConf)
  integer(kind=iwp) :: n
  integer(kind=iwp), allocatable :: DA(:), DB(:)
  real(kind=wp), allocatable :: DC(:)
  if (CI_Dys(k)%Off(iSt) /= CI_Dys(k)%nTot) call SysAbendMsg('CI_Lib_Dyson_Add','the states of a side must come in order','')
  CI_Dys(k)%LSym = LSym
  if (CI_Lib_Selected == CI_Lib_SGUGA) then
    if (.not. allocated(CI_Dys(k)%CI)) call mma_allocate(CI_Dys(k)%CI,nConf,CI_Dys(k)%nSt,Label='CI_Dys_CI')
    CI_Dys(k)%CI(:,iSt) = CI(:)
    CI_Dys(k)%nTot = CI_Dys(k)%nTot+1
  else
    call CI_Lib_Det_List(CI_Dys(k)%iState,LSym,CI_Dys(k)%MS2,nConf,CI,n,DA,DB,DC)
    call Dys_Append(CI_Dys(k),n,DA,DB,DC)
    call mma_deallocate(DA)
    call mma_deallocate(DB)
    call mma_deallocate(DC)
  end if
  CI_Dys(k)%Off(iSt+1) = CI_Dys(k)%nTot
end subroutine CI_Lib_Dyson_Add

!> Append n determinants to the lists of side D (growing them as needed)
subroutine Dys_Append(D,n,DA,DB,DC)
  type(CI_Dys_Side_Type), intent(inout) :: D
  integer(kind=iwp), intent(in) :: n, DA(n), DB(n)
  real(kind=wp), intent(in) :: DC(n)
  integer(kind=iwp) :: m, nNew
  integer(kind=iwp), allocatable :: TA(:), TB(:)
  real(kind=wp), allocatable :: TC(:)
  m = D%nTot
  if (.not. allocated(D%DA)) then
    call mma_allocate(D%DA,max(1,n),Label='CI_Dys_DA')
    call mma_allocate(D%DB,max(1,n),Label='CI_Dys_DB')
    call mma_allocate(D%DC,max(1,n),Label='CI_Dys_DC')
  else if (m+n > size(D%DA,kind=iwp)) then
    nNew = max(m+n,2*size(D%DA,kind=iwp))
    call mma_allocate(TA,nNew,Label='CI_Dys_DA')
    call mma_allocate(TB,nNew,Label='CI_Dys_DB')
    call mma_allocate(TC,nNew,Label='CI_Dys_DC')
    TA(1:m) = D%DA(1:m)
    TB(1:m) = D%DB(1:m)
    TC(1:m) = D%DC(1:m)
    call mma_deallocate(D%DA)
    call mma_deallocate(D%DB)
    call mma_deallocate(D%DC)
    call move_alloc(TA,D%DA)
    call move_alloc(TB,D%DB)
    call move_alloc(TC,D%DC)
  end if
  D%DA(m+1:m+n) = DA(1:n)
  D%DB(m+1:m+n) = DB(1:n)
  D%DC(m+1:m+n) = DC(1:n)
  D%nTot = m+n
end subroutine Dys_Append

!> The Dyson amplitudes of the state iSt1 of side 1 and iSt2 of side 2
!> (CI_Lib_Dyson_Side/Add), with |N-1> the state of the side with fewer
!> electrons and |N> the other: AmpA(l) = <N-1|a_(l,alpha)|N>, AmpB(l) =
!> <N-1|a_(l,beta)|N> for the nLev levels, both at M_S = S, in the
!> canonical phase of the CI interface (the determinant is the product of
!> the creation operators from the top level down, the beta before the
!> alpha one of a level; CI_Lib_Det_List). SGUGA: through the universal
!> graph (Dys_Uni_Table, all pairs at the first call); Faroald: from the
!> determinant lists (CI_Lib_Det_Ann).
subroutine CI_Lib_Dyson(iSt1,iSt2,nLev,AmpA,AmpB)
  integer(kind=iwp), intent(in) :: iSt1, iSt2, nLev
  real(kind=wp), intent(out) :: AmpA(nLev), AmpB(nLev)
  integer(kind=iwp) :: i1, i2, iB, iK, j1, j2, kB, kK
  call Dys_Pair('CI_Lib_Dyson',1,iSt1,iSt2,kB,kK,iB,iK)
  if (CI_Lib_Selected == CI_Lib_SGUGA) then
    if (.not. allocated(CI_Dys_AmpA)) call Dys_Uni_Table(kB,kK,nLev)
    AmpA(:) = CI_Dys_AmpA(1:nLev,iB,iK)
    AmpB(:) = CI_Dys_AmpB(1:nLev,iB,iK)
  else
    call Dys_Det_Range(kB,kK,iB,iK,i1,i2,j1,j2)
    call CI_Lib_Det_Ann(i2-i1+1,CI_Dys(kB)%DA(i1:i2),CI_Dys(kB)%DB(i1:i2),CI_Dys(kB)%DC(i1:i2),j2-j1+1,CI_Dys(kK)%DA(j1:j2), &
                        CI_Dys(kK)%DB(j1:j2),CI_Dys(kK)%DC(j1:j2),nLev,AmpA,AmpB)
  end if
end subroutine CI_Lib_Dyson

!> The pair amplitudes of the state iSt1 of side 1 and iSt2 of side 2
!> (CI_Lib_Dyson_Side/Add), with |N-2> the state of the side with fewer
!> electrons and |N> the other, both at M_S = S (RASSI's double-core-hole
!> intensities, MKDCHS):
!>   P(l) = <N-2|a_(l,alpha) a_(l,beta)|N>
!> for the nLev levels, in the phase of CI_Lib_Dyson. a_(l,alpha) a_(l,beta)
!> is a singlet pair operator: P = 0 unless both states have the same spin
!> and symmetry (then no work). SGUGA: through the intermediate states with
!> N-1 electrons (DCH_Uni_Table, all pairs at the first call); Faroald: from
!> the determinant lists (DCH_Det_Amp).
subroutine CI_Lib_DCHS(iSt1,iSt2,nLev,P)
  integer(kind=iwp), intent(in) :: iSt1, iSt2, nLev
  real(kind=wp), intent(out) :: P(nLev)
  integer(kind=iwp) :: i1, i2, iB, iK, j1, j2, kB, kK
  call Dys_Pair('CI_Lib_DCHS',2,iSt1,iSt2,kB,kK,iB,iK)
  P(:) = Zero
  ! (RASSI gives both sides the same M_S: compare the spins)
  if ((CI_Lib_Space(CI_Dys(kB)%iState)%iSpin /= CI_Lib_Space(CI_Dys(kK)%iState)%iSpin) .or. &
      (CI_Dys(kB)%LSym /= CI_Dys(kK)%LSym)) return
  if (CI_Lib_Selected == CI_Lib_SGUGA) then
    if (.not. allocated(CI_Dys_P)) call DCH_Uni_Table(kB,kK,nLev)
    P(:) = CI_Dys_P(1:nLev,iB,iK)
  else
    call Dys_Det_Range(kB,kK,iB,iK,i1,i2,j1,j2)
    call DCH_Det_Amp(i2-i1+1,CI_Dys(kB)%DA(i1:i2),CI_Dys(kB)%DB(i1:i2),CI_Dys(kB)%DC(i1:i2),j2-j1+1,CI_Dys(kK)%DA(j1:j2), &
                     CI_Dys(kK)%DB(j1:j2),CI_Dys(kK)%DC(j1:j2),nLev,P)
  end if
end subroutine CI_Lib_DCHS

!> SGUGA: the pair amplitudes of CI_Lib_DCHS of all pairs of states of the
!> sides kB (N-2 electrons, spin S) and kK (N, S), into CI_Dys_P. At M_S = S,
!> a_(l,beta)|S S> has M_S = S+1/2, so only the intermediate spin S+1/2
!> contributes, and both factors are the highest-M_S doublet amplitudes of
!> SG_ap_Psi (as in Dys_Uni_Table: a_(l,beta) = a~_(l,+1/2) from S to S+1/2,
!> a_(l,alpha) = -a~_(l,-1/2) from S+1/2 to S):
!>   P(l) = -<N-2| a~_l X_l>,  X_l = a~_l|N>
!> in one group with the heads N (ket), N-1 with spin S+1/2 (intermediate)
!> and N-2 (bra) over the outer RAS bounds of bra and ket (Pair_Group_Setup).
subroutine DCH_Uni_Table(kB,kK,nLev)
  integer(kind=iwp), intent(in) :: kB, kK, nLev
  integer(kind=iwp) :: b, I, iB, iK, j, LSymB, LSymK, MaxX, nB, nGB, nGK, nK, q, SymX
  integer(kind=iwp), allocatable :: MapB(:), MapK(:)
  real(kind=wp), allocatable :: VB(:,:), VK(:), VS(:), X(:)
  iB = CI_Dys(kB)%iState
  iK = CI_Dys(kK)%iState
  LSymB = CI_Dys(kB)%LSym
  LSymK = CI_Dys(kK)%LSym
  ! the group states are shared with the 2h1p table (R2_Ket_Table)
  call R2_Group_Free()
  call Pair_Group_Setup(iB,iK,LSymB,LSymK,size(CI_Dys(kB)%CI,1,kind=iwp),size(CI_Dys(kK)%CI,1,kind=iwp),nLev,2,0,.false., &
                        SGS(iK)%iSpin+1,MapB,MapK)
  nB = CIS(iB)%NCSF(LSymB)
  nK = CIS(iK)%NCSF(LSymK)
  nGB = CIS(CI_SG_Dys_Bra)%NCSF(LSymB)
  nGK = CIS(CI_SG_Dys_Ket)%NCSF(LSymK)
  write(u6,'(1X,A,I0,A,I0,A,I0,A,I0,A)') 'Pair amplitudes in a universal graph: ',nGK,' + ',nGB,' CSFs (ket ',nK,', bra ',nB,')'
  call mma_allocate(CI_Dys_P,nLev,CI_Dys(kB)%nSt,CI_Dys(kK)%nSt,Label='CI_Dys_P')
  CI_Dys_P(:,:,:) = Zero
  MaxX = max(1,maxval(CIS(CI_SG_Spn_Mid)%NCSF(:)))
  call mma_allocate(VB,max(1,nGB),CI_Dys(kB)%nSt,Label='DCH_VB')
  call mma_allocate(VK,max(1,nGK),Label='DCH_VK')
  call mma_allocate(VS,max(1,nGB),Label='DCH_VS')
  call mma_allocate(X,MaxX,Label='DCH_X')
  VB(:,:) = Zero
  do b=1,CI_Dys(kB)%nSt
    do I=1,nB
      VB(MapB(I),b) = CI_Dys(kB)%CI(I,b)
    end do
  end do
  do j=1,CI_Dys(kK)%nSt
    VK(:) = Zero
    do I=1,nK
      VK(MapK(I)) = CI_Dys(kK)%CI(I,j)
    end do
    do q=1,nLev
      SymX = Mul(SGS(CI_SG_Spn_Mid)%ISm(q),LSymK)
      if (CIS(CI_SG_Spn_Mid)%NCSF(SymX) == 0) cycle
      X(:) = Zero
      call SG_ap_Psi(CI_SG_Dys_Ket,CI_SG_Spn_Mid,q,One,LSymK,VK,X,.false.)
      VS(:) = Zero
      call SG_ap_Psi(CI_SG_Spn_Mid,CI_SG_Dys_Bra,q,One,SymX,X,VS,.false.)
      do b=1,CI_Dys(kB)%nSt
        CI_Dys_P(q,b,j) = -dot_product(VB(1:nGB,b),VS(1:nGB))
      end do
    end do
  end do
  call mma_deallocate(X)
  call mma_deallocate(VS)
  call mma_deallocate(VK)
  call mma_deallocate(VB)
  call mma_deallocate(MapK)
  call mma_deallocate(MapB)
  call CI_Free_State(CI_SG_Spn_Mid)
  call CI_Free_State(CI_SG_Dys_Bra)
  call CI_Free_State(CI_SG_Dys_Ket)
end subroutine DCH_Uni_Table

!> Faroald: the pair amplitudes of CI_Lib_DCHS from two determinant lists of
!> CI_Lib_Det_List (Bra with two electrons less than Ket, both sorted, the
!> same levels): P(l) = <Bra|a_(l,alpha) a_(l,beta)|Ket>, each operator with
!> the sign of the operators left of it (Det_nLeft), the result located by
!> binary search (Det_Alpha_Range, Det_Find_B).
subroutine DCH_Det_Amp(nB,BA,BB,BC,nK,KA,KB,KC,nLev,P)
  integer(kind=iwp), intent(in) :: nB, BA(nB), BB(nB), nK, KA(nK), KB(nK), nLev
  real(kind=wp), intent(in) :: BC(nB), KC(nK)
  real(kind=wp), intent(out) :: P(nLev)
  integer(kind=iwp) :: a1, a2, b1, b2, Hi, k, l, Lo, m, n1, n2
  P(:) = Zero
  do k=1,nK
    if (KC(k) == Zero) cycle
    do l=1,nLev
      if (.not. (Det_Occ(KA(k),KB(k),l,1) .and. Det_Occ(KA(k),KB(k),l,2))) cycle
      n1 = Det_nLeft(KA(k),KB(k),l,2)
      call Det_Flip(KA(k),KB(k),l,2,a1,b1)
      n2 = Det_nLeft(a1,b1,l,1)
      call Det_Flip(a1,b1,l,1,a2,b2)
      call Det_Alpha_Range(nB,BA,a2,Lo,Hi)
      m = Det_Find_B(Lo,Hi,BB,b2)
      if (m > 0) P(l) = P(l)+real(1-2*mod(n1+n2,2),kind=wp)*BC(m)*KC(k)
    end do
  end do
end subroutine DCH_Det_Amp

!> The sides of a pair of states iSt1 (side 1) and iSt2 (side 2) of
!> CI_Lib_Dyson_Side: kK the side with N electrons, kB the one with N-dN
!> (dN = 1: Dyson and 2h1p amplitudes, 2: pair amplitudes), iK and iB the
!> states there (Caller for the message)
subroutine Dys_Pair(Caller,dN,iSt1,iSt2,kB,kK,iB,iK)
  character(len=*), intent(in) :: Caller
  integer(kind=iwp), intent(in) :: dN, iSt1, iSt2
  integer(kind=iwp), intent(out) :: kB, kK, iB, iK
  kK = 1
  if (CI_Lib_Space(CI_Dys(2)%iState)%nActEl > CI_Lib_Space(CI_Dys(1)%iState)%nActEl) kK = 2
  kB = 3-kK
  if (CI_Lib_Space(CI_Dys(kK)%iState)%nActEl /= CI_Lib_Space(CI_Dys(kB)%iState)%nActEl+dN) &
    call SysAbendMsg(Caller,'the two sides do not have N and N-dN electrons','')
  iK = iSt2
  iB = iSt1
  if (kK == 1) then
    iK = iSt1
    iB = iSt2
  end if
end subroutine Dys_Pair

!> Faroald: the determinant lists of state iB of side kB (i1..i2) and of
!> state iK of side kK (j1..j2)
subroutine Dys_Det_Range(kB,kK,iB,iK,i1,i2,j1,j2)
  integer(kind=iwp), intent(in) :: kB, kK, iB, iK
  integer(kind=iwp), intent(out) :: i1, i2, j1, j2
  i1 = CI_Dys(kB)%Off(iB)+1
  i2 = CI_Dys(kB)%Off(iB+1)
  j1 = CI_Dys(kK)%Off(iK)+1
  j2 = CI_Dys(kK)%Off(iK+1)
end subroutine Dys_Det_Range

!> The 2h1p amplitudes of the state iSt1 of side 1 and iSt2 of side 2
!> (CI_Lib_Dyson_Side/Add; |N-1> and |N> as for CI_Lib_Dyson, both at
!> M_S = S, in its phase), with the spin of the orbitals i and j summed:
!>   R2A(i,j,l) = Sum_s <N-1|a+_(i,s) a_(l,alpha) a_(j,s)|N>,
!>   R2B(i,j,l) = Sum_s <N-1|a+_(i,s) a_(l,beta) a_(j,s)|N>
!> over the levels (RASSI's Auger densities, MKRTDM2). Only one is nonzero:
!> R2A for S' = S-1/2, R2B for S' = S+1/2. SGUGA: R2_Ket_Table, Faroald:
!> R2_Det_Table (all states of the N-1 side at once for one state of the N
!> side), kept in the slots of R2_Slots, so that the pairs may come in any
!> order (RASSI loops over the states of JobIph 1 inside those of JobIph 2,
!> and either JobIph may hold the N side).
subroutine CI_Lib_Dyson_R2(iSt1,iSt2,nLev,R2A,R2B)
  integer(kind=iwp), intent(in) :: iSt1, iSt2, nLev
  real(kind=wp), intent(out) :: R2A(nLev,nLev,nLev), R2B(nLev,nLev,nLev)
  integer(kind=iwp) :: iB, iK, iSl, kB, kK
  call Dys_Pair('CI_Lib_Dyson_R2',1,iSt1,iSt2,kB,kK,iB,iK)
  if (.not. allocated(CI_Dys_R2)) call R2_Slots(kB,kK,nLev)
  iSl = 1
  if (size(CI_Dys_R2_Ket,kind=iwp) > 1) iSl = iK
  R2A(:,:,:) = Zero
  R2B(:,:,:) = Zero
  if (CI_Dys_R2_Ket(iSl) /= iK) then
    if (CI_Lib_Selected == CI_Lib_SGUGA) then
      call R2_Ket_Table(kB,kK,iK,iSl,nLev)
    else
      call R2_Det_Table(kB,kK,iK,iSl,nLev)
    end if
  end if
  if (CI_Dys_R2_Alpha) then
    R2A(:,:,:) = CI_Dys_R2(:,:,:,iB,iSl)
  else
    R2B(:,:,:) = CI_Dys_R2(:,:,:,iB,iSl)
  end if
end subroutine CI_Lib_Dyson_R2

!> The table of CI_Lib_Dyson_R2 (sides kB with N-1 electrons, kK with N):
!> one slot per state of the N side if all fit in a quarter of the free
!> memory, else one slot (then a table is made again whenever the state of
!> the N side changes, and a line is printed)
subroutine R2_Slots(kB,kK,nLev)
  integer(kind=iwp), intent(in) :: kB, kK, nLev
  integer(kind=iwp) :: MaxMem, nSl
  call mma_maxDBLE(MaxMem)
  nSl = CI_Dys(kK)%nSt
  if (nLev**3*CI_Dys(kB)%nSt*nSl > MaxMem/4) then
    nSl = 1
    write(u6,'(1X,A)') '2h1p amplitudes: the tables of all states with N electrons do not fit, one at a time'
  end if
  call mma_allocate(CI_Dys_R2,nLev,nLev,nLev,CI_Dys(kB)%nSt,nSl,Label='CI_Dys_R2')
  call mma_allocate(CI_Dys_R2_Ket,nSl,Label='CI_Dys_R2_Ket')
  CI_Dys_R2_Ket(:) = 0
end subroutine R2_Slots

!> SGUGA: the universal graph of two CI states, iB (the bra: N-dN
!> electrons, spin S') and iK (the ket: N, S), with dN = 1 (Dyson
!> amplitudes, S' = S+-1/2), 0 (spin pairs, S' = S+-1) or 2 (pair
!> amplitudes, S' = S, with the intermediate head): the two as two
!> heads of one group (CI_Setup_Group, states CI_SG_Dys_Ket and
!> CI_SG_Dys_Bra) over the outer bounds of their partitions (bra and ket may
!> have different RAS restrictions; the extra CSFs carry zero
!> coefficients). nW = 1: the bounds are widened by one electron at every
!> partition boundary (for intermediates outside the bounds of either
!> state); Full: the bra head gets the E_pq tables (R2_Ket_Table).
!> iSpMid > 0 (spin pairs, and pairs with dN = 2, DCH_Uni_Table): a third
!> head CI_SG_Spn_Mid with N-1 electrons and multiplicity iSpMid
!> (CI_Lib_Spin_Setup). LSymB, LSymK:
!> the symmetries of the CI vectors, nCB, nCK their lengths; MapB, MapK:
!> their CSFs in the group (all must be there).
subroutine Pair_Group_Setup(iB,iK,LSymB,LSymK,nCB,nCK,nLev,dN,nW,Full,iSpMid,MapB,MapK)
  integer(kind=iwp), intent(in) :: iB, iK, LSymB, LSymK, nCB, nCK, nLev, dN, nW, iSpMid
  logical(kind=iwp), intent(in) :: Full
  integer(kind=iwp), allocatable, intent(out) :: MapB(:), MapK(:)
  integer(kind=iwp) :: I, iP, iSpB, iSpK, L2ActG(MxLev), LevelG(MxLev), nB, nK, nN, nP, NSMG(MxLev), nWMin
  integer(kind=iwp), allocatable :: MaxG(:), MinG(:)
  nP = SGS(iK)%nRsPrt
  nN = SGS(iK)%nActEl
  iSpK = SGS(iK)%iSpin
  iSpB = SGS(iB)%iSpin
  if ((dN < 0) .or. (dN > 2)) call SysAbendMsg('Pair_Group_Setup','the electrons of bra and ket differ by 0, 1 or 2','')
  if ((dN == 2) .and. (iSpMid == 0)) call SysAbendMsg('Pair_Group_Setup','a pair with N-2 electrons needs the intermediate head','')
  if ((iSpMid > 0) .and. ((dN == 1) .or. (nN < dN) .or. (abs(iSpMid-iSpK) /= 1) .or. (abs(iSpMid-iSpB) /= 1))) &
    call SysAbendMsg('Pair_Group_Setup','the intermediate head needs a spin or N-2 pair and spin S+-1/2 to both','')
  if ((SGS(iB)%nLev /= nLev) .or. (SGS(iK)%nLev /= nLev) .or. (SGS(iB)%nRsPrt /= nP) .or. (SGS(iB)%nActEl /= nN-dN) .or. &
      (abs(iSpB-iSpK) /= 2-dN)) &
    call SysAbendMsg('Pair_Group_Setup','no pair of N and N-1 electrons, S and S+-1/2, N, S and S+-1, or N and N-2, S', &
                     'on the same levels')
  if (any(SGS(iB)%nRas(:,1:nP) /= SGS(iK)%nRas(:,1:nP)) .or. &
      any(SGS(iB)%ISm(1:nLev) /= SGS(iK)%ISm(1:nLev))) &
    call SysAbendMsg('Pair_Group_Setup','the bra and ket graphs have different partitions or levels','')
  ! the outer bounds of the two spaces (widened by nW); at the top those of
  ! the heads
  call mma_allocate(MinG,nP,Label='MinG')
  call mma_allocate(MaxG,nP,Label='MaxG')
  ! spin pairs: a_q|K> and a_p|B> may both leave the lower RAS bounds and
  ! still overlap: the intermediate head needs them one lower. Pairs with
  ! N-2 electrons (|B> = a a|K>) need no widening: the intermediate a|K>
  ! keeps at least the electrons of the bra in every set of partitions
  nWMin = nW
  if ((iSpMid > 0) .and. (dN == 0)) nWMin = nW+1
  do iP=1,nP-1
    MinG(iP) = max(0,min(SGS(iB)%nRasEl(iP),SGS(iK)%nRasEl(iP))-nWMin)
    MaxG(iP) = min(nN,max(Dys_Upper(iB,iP),Dys_Upper(iK,iP))+nW)
  end do
  MinG(nP) = nN-dN
  if (iSpMid > 0) MinG(nP) = min(nN-1,nN-dN)
  MaxG(nP) = nN
  LevelG(:) = [(I,I=1,MxLev)]
  L2ActG(:) = [(I,I=1,MxLev)]
  LevelG(1:nLev) = SGS(iK)%Level(1:nLev)
  L2ActG(1:nLev) = SGS(iK)%L2Act(1:nLev)
  NSMG(:) = 0
  NSMG(1:nLev) = SGS(iK)%ISm(1:nLev)
  ! the midlevel of the ket graph, so that the CSFs map by half walks
  call CI_Setup_Group(CI_SG_Dys_Ket,CI_SG_Dys_Group,SGS(iK)%nSym,nN,iSpK,LSymK,SGS(iK)%nRas(:,1:nP),MinG,nP,LevelG,L2ActG, &
                      nLev,NSMG,MaxG,SGS(iK)%MidLev)
  call CI_Setup_Group(CI_SG_Dys_Bra,CI_SG_Dys_Group,SGS(iK)%nSym,nN-dN,iSpB,LSymB,SGS(iK)%nRas(:,1:nP),MinG,nP,LevelG,L2ActG, &
                      nLev,NSMG,MaxG,SGS(iK)%MidLev,Full=Full)
  if (iSpMid > 0) call CI_Setup_Group(CI_SG_Spn_Mid,CI_SG_Dys_Group,SGS(iK)%nSym,nN-1,iSpMid,1,SGS(iK)%nRas(:,1:nP),MinG,nP, &
                                      LevelG,L2ActG,nLev,NSMG,MaxG,SGS(iK)%MidLev)
  call mma_deallocate(MaxG)
  call mma_deallocate(MinG)
  nB = CIS(iB)%NCSF(LSymB)
  nK = CIS(iK)%NCSF(LSymK)
  if ((nCB /= nB) .or. (nCK /= nK)) &
    call SysAbendMsg('Pair_Group_Setup','the CI vectors do not have the CSFs of their states','')
  call mma_allocate(MapB,max(1,nB),Label='Pair_MapB')
  call mma_allocate(MapK,max(1,nK),Label='Pair_MapK')
  call SG_Map_CSFs(iB,CI_SG_Dys_Bra,LSymB,nB,MapB)
  call SG_Map_CSFs(iK,CI_SG_Dys_Ket,LSymK,nK,MapK)
  if (any(MapB(1:nB) == 0) .or. any(MapK(1:nK) == 0)) &
    call SysAbendMsg('Pair_Group_Setup','a CSF of the bra or ket is missing in the universal graph','')
end subroutine Pair_Group_Setup

!> SGUGA: the Dyson amplitudes of all pairs of states of the sides kB (N-1
!> electrons, spin S') and kK (N, S) in their universal graph
!> (Pair_Group_Setup). For each ket state and level q of symmetry
!> Gamma(bra) x Gamma(ket) one SG_ap_Psi, contracted with all bras:
!>   <S' S'| a~_(q,+1/2) |S S> = <a_(q,beta)>, <S' S'| a~_(q,-1/2) |S S> =
!>   -<a_(q,alpha)>, S' = S +- 1/2.
subroutine Dys_Uni_Table(kB,kK,nLev)
  integer(kind=iwp), intent(in) :: kB, kK, nLev
  integer(kind=iwp) :: b, I, iB, iK, j, LSymB, LSymK, nB, nGB, nGK, nK, q, SymQ
  real(kind=wp) :: G
  logical(kind=iwp) :: Alpha
  integer(kind=iwp), allocatable :: MapB(:), MapK(:)
  real(kind=wp), allocatable :: VK(:), VS(:)
  iB = CI_Dys(kB)%iState
  iK = CI_Dys(kK)%iState
  LSymB = CI_Dys(kB)%LSym
  LSymK = CI_Dys(kK)%LSym
  ! the group states are shared with the 2h1p table (R2_Ket_Table)
  call R2_Group_Free()
  call Pair_Group_Setup(CI_Dys(kB)%iState,CI_Dys(kK)%iState,CI_Dys(kB)%LSym,CI_Dys(kK)%LSym,size(CI_Dys(kB)%CI,1,kind=iwp), &
                        size(CI_Dys(kK)%CI,1,kind=iwp),nLev,1,0,.false.,0,MapB,MapK)
  nB = CIS(iB)%NCSF(LSymB)
  nK = CIS(iK)%NCSF(LSymK)
  nGB = CIS(CI_SG_Dys_Bra)%NCSF(LSymB)
  nGK = CIS(CI_SG_Dys_Ket)%NCSF(LSymK)
  write(u6,'(1X,A,I0,A,I0,A,I0,A,I0,A)') 'Dyson amplitudes in a universal graph: ',nGK,' + ',nGB,' CSFs (ket ',nK,', bra ',nB,')'
  ! the amplitudes: a~_(q,-1/2) = -a_(q,alpha) for S' = S-1/2
  Alpha = SGS(iB)%iSpin < SGS(iK)%iSpin
  SymQ = Mul(LSymB,LSymK)
  call mma_allocate(CI_Dys_AmpA,nLev,CI_Dys(kB)%nSt,CI_Dys(kK)%nSt,Label='CI_Dys_AmpA')
  call mma_allocate(CI_Dys_AmpB,nLev,CI_Dys(kB)%nSt,CI_Dys(kK)%nSt,Label='CI_Dys_AmpB')
  CI_Dys_AmpA(:,:,:) = Zero
  CI_Dys_AmpB(:,:,:) = Zero
  call mma_allocate(VK,max(1,nGK),Label='Dys_VK')
  call mma_allocate(VS,max(1,nGB),Label='Dys_VS')
  do j=1,CI_Dys(kK)%nSt
    VK(:) = Zero
    do I=1,nK
      VK(MapK(I)) = CI_Dys(kK)%CI(I,j)
    end do
    do q=1,nLev
      if (SGS(CI_SG_Dys_Ket)%ISm(q) /= SymQ) cycle
      VS(:) = Zero
      call SG_ap_Psi(CI_SG_Dys_Ket,CI_SG_Dys_Bra,q,One,LSymK,VK,VS,.false.)
      do b=1,CI_Dys(kB)%nSt
        G = Zero
        do I=1,nB
          G = G+CI_Dys(kB)%CI(I,b)*VS(MapB(I))
        end do
        if (Alpha) then
          CI_Dys_AmpA(q,b,j) = -G
        else
          CI_Dys_AmpB(q,b,j) = G
        end if
      end do
    end do
  end do
  call mma_deallocate(VS)
  call mma_deallocate(VK)
  call mma_deallocate(MapK)
  call mma_deallocate(MapB)
  call CI_Free_State(CI_SG_Dys_Bra)
  call CI_Free_State(CI_SG_Dys_Ket)
end subroutine Dys_Uni_Table

!> SGUGA: the 2h1p amplitudes of the state iK of side kK (N electrons, spin
!> S) with all states b of side kB (N-1, S') (CI_Lib_Dyson_R2), into
!> CI_Dys_R2(i,j,l,b,iSl) = Sum_s <b|a+_(i,s) a_(l,t) a_(j,s)|iK>, t = alpha for
!> S' = S-1/2, beta for S' = S+1/2. Summed over s, the two annihilators
!> anticommute: Sum_s a+_(i,s) a_(l,t) a_(j,s) = -E_ij a_(l,t), and between
!> the M_S = S components a_(l,alpha) = -a~_(l,-1/2), a_(l,beta) =
!> a~_(l,+1/2) (as in Dys_Uni_Table; the signs were fixed by the
!> MOLCAS_CI_VERIFY=SIGMA check against RASSI's determinant code, MKRTDM2).
!> For each level l the intermediate X_l = a~_l|iK> (SG_ap_Psi, symmetry
!> Gamma(l) x Gamma(iK)) is an (N-1)-electron vector that E_ij may connect
!> with a bra from outside the bounds of either state (e.g. a core hole of
!> the bra filled by i): it is made in the universal graph widened by one
!> electron at every partition boundary (Pair_Group_Setup with Relax), and
!> E_ij X_l (CI_Epq_Psi on the bra head) is contracted with all bras.
subroutine R2_Ket_Table(kB,kK,iK,iSl,nLev)
  integer(kind=iwp), intent(in) :: kB, kK, iK, iSl, nLev
  integer(kind=iwp) :: b, I, iBS, iKS, iOp, iTag, j, l, LSymB, LSymK, MaxB, nB, nGB, nGK, nK, nX, SymX
  real(kind=wp) :: Sgn
  integer(kind=iwp), allocatable :: MapB(:)
  real(kind=wp), allocatable :: Sgm(:), VK(:), X(:)
  iBS = CI_Dys(kB)%iState
  iKS = CI_Dys(kK)%iState
  LSymB = CI_Dys(kB)%LSym
  LSymK = CI_Dys(kK)%LSym
  nB = CIS(iBS)%NCSF(LSymB)
  nK = CIS(iKS)%NCSF(LSymK)
  if (.not. allocated(CI_Dys_R2_VB)) then
    ! the group, the states of the N-1 side in it and the table, once per pair
    call Pair_Group_Setup(CI_Dys(kB)%iState,CI_Dys(kK)%iState,CI_Dys(kB)%LSym,CI_Dys(kK)%LSym,size(CI_Dys(kB)%CI,1,kind=iwp), &
                          size(CI_Dys(kK)%CI,1,kind=iwp),nLev,1,1,.true.,0,MapB,CI_Dys_R2_MapK)
    nGB = CIS(CI_SG_Dys_Bra)%NCSF(LSymB)
    nGK = CIS(CI_SG_Dys_Ket)%NCSF(LSymK)
    write(u6,'(1X,A,I0,A,I0,A,I0,A,I0,A)') '2h1p amplitudes in a widened universal graph: ',nGK,' + ',nGB,' CSFs (ket ',nK, &
                                           ', bra ',nB,')'
    call mma_allocate(CI_Dys_R2_VB,max(1,nGB),CI_Dys(kB)%nSt,Label='CI_Dys_R2_VB')
    CI_Dys_R2_VB(:,:) = Zero
    do b=1,CI_Dys(kB)%nSt
      do I=1,nB
        CI_Dys_R2_VB(MapB(I),b) = CI_Dys(kB)%CI(I,b)
      end do
    end do
    call mma_deallocate(MapB)
    CI_Dys_R2_Alpha = SGS(iBS)%iSpin < SGS(iKS)%iSpin
  end if
  nGB = CIS(CI_SG_Dys_Bra)%NCSF(LSymB)
  nGK = CIS(CI_SG_Dys_Ket)%NCSF(LSymK)
  MaxB = max(1,maxval(CIS(CI_SG_Dys_Bra)%NCSF(:)))
  CI_Dys_R2(:,:,:,:,iSl) = Zero
  ! -E_ij a_(l,alpha) = E_ij a~_l, -E_ij a_(l,beta) = -E_ij a~_l
  Sgn = -One
  if (CI_Dys_R2_Alpha) Sgn = One
  call mma_allocate(VK,max(1,nGK),Label='R2_VK')
  call mma_allocate(X,MaxB,Label='R2_X')
  call mma_allocate(Sgm,MaxB,Label='R2_Sgm')
  VK(:) = Zero
  do I=1,nK
    VK(CI_Dys_R2_MapK(I)) = CI_Dys(kK)%CI(I,iK)
  end do
  do l=1,nLev
    SymX = Mul(SGS(CI_SG_Dys_Bra)%ISm(l),LSymK)
    nX = CIS(CI_SG_Dys_Bra)%NCSF(SymX)
    if ((nX == 0) .or. (nGB == 0)) cycle
    X(:) = Zero
    call SG_ap_Psi(CI_SG_Dys_Ket,CI_SG_Dys_Bra,l,One,LSymK,VK,X,.false.)
    iOp = Mul(SymX,LSymB)
    iTag = CI_New_Tag()
    do j=1,nLev
      do I=1,nLev
        if (Mul(SGS(CI_SG_Dys_Bra)%ISm(I),SGS(CI_SG_Dys_Bra)%ISm(j)) /= iOp) cycle
        Sgm(1:nGB) = Zero
        call CI_Epq_Psi(CI_SG_Dys_Bra,I,j,One,SymX,X,Sgm,CI_Tag=iTag)
        do b=1,CI_Dys(kB)%nSt
          CI_Dys_R2(I,j,l,b,iSl) = Sgn*dot_product(CI_Dys_R2_VB(1:nGB,b),Sgm(1:nGB))
        end do
      end do
    end do
  end do
  CI_Dys_R2_Ket(iSl) = iK
  call mma_deallocate(Sgm)
  call mma_deallocate(X)
  call mma_deallocate(VK)
end subroutine R2_Ket_Table

!> Free the group of R2_Ket_Table and its table
subroutine R2_Group_Free()
  if (allocated(CI_Dys_R2_VB)) then
    call CI_Free_State(CI_SG_Dys_Bra)
    call CI_Free_State(CI_SG_Dys_Ket)
    call mma_deallocate(CI_Dys_R2_VB)
    call mma_deallocate(CI_Dys_R2_MapK)
  end if
  call mma_deallocate(CI_Dys_R2,safe='*')
  call mma_deallocate(CI_Dys_R2_Ket,safe='*')
end subroutine R2_Group_Free

!> Free the states of CI_Lib_Dyson_Side (and Faroald's determinant spaces)
subroutine CI_Lib_Dyson_Close()
  integer(kind=iwp) :: k
  if (CI_Lib_Selected == CI_Lib_Faroald) then
    call CI_Lib_Det_Close()
    do k=1,2
      if (CI_Dys(k)%iState > 0) call CI_Space_Free(CI_Lib_Space(CI_Dys(k)%iState)%Space)
    end do
  end if
  do k=1,2
    call mma_deallocate(CI_Dys(k)%Off,safe='*')
    call mma_deallocate(CI_Dys(k)%DA,safe='*')
    call mma_deallocate(CI_Dys(k)%DB,safe='*')
    call mma_deallocate(CI_Dys(k)%DC,safe='*')
    call mma_deallocate(CI_Dys(k)%CI,safe='*')
    CI_Dys(k)%iState = 0
    CI_Dys(k)%nTot = 0
    CI_Dys(k)%nSt = 0
  end do
  call mma_deallocate(CI_Dys_AmpA,safe='*')
  call mma_deallocate(CI_Dys_AmpB,safe='*')
  call mma_deallocate(CI_Dys_P,safe='*')
  call R2_Group_Free()
end subroutine CI_Lib_Dyson_Close

!> The transition spin densities between the CI states of the same electrons
!> and spins S' (iStateB, the bras Bra(:,1:nStB) of symmetry LSymB, nB CSFs)
!> and S = S'+-1 (iStateK, the kets Ket(:,1:nStK) of LSymK, nK), both in the
!> CSF basis of the library (their split graphs set up by the program), for
!> the bra jB and the ket jK:
!>   SD(t,u) = <S' M0|a+_ta a_ua - a+_tb a_ub|S M0>, M0 = min(S,S'),
!> square over the nAct active orbitals in symmetry order (the spin-free
!> 1-TDM is zero). SGUGA, through the intermediate states with N-1
!> electrons: a+_ts a_us = (a_ts)^+ a_us, and of the spins S+-1/2 of
!> a_u|S> only S'' = (S+S')/2 is common to a_t|S'>, so
!>   SD(t,u) = c(S,S') Sum_i A'(i,t) A(i,u),
!>   A(i,u) = <S'' S''|a~_(u,S''-S)|S S>,  A'(i,t) = <S'' S''|a~_(t,S''-S')|S' S'>
!> over the CSFs i of S'' (one graph with the heads S, S' and S'',
!> Spin_Setup), from the doublet tables of SG_ap_Psi
!> (a~_(u,+1/2) = a_(u,beta), a~_(u,-1/2) = -a_(u,alpha)). By the
!> Wigner-Eckart theorem
!>   <S'' M''|a~_(u,m)|S M> = <S M 1/2 m|S'' M''> <S''||a~_u||S>,
!> the alpha (m = -1/2, M'' = M0-1/2) and beta (m = +1/2, M'' = M0+1/2)
!> terms give (the two signs of a~_(-1/2) cancel)
!>   c = [CG(S,M0;-1/2) CG(S',M0;-1/2) - CG(S,M0;+1/2) CG(S',M0;+1/2)] /
!>       [<S S 1/2 S''-S|S'' S''> <S' S' 1/2 S''-S'|S'' S''>],
!>   CG(X,M0;m) = <X M0 1/2 m|S'' M0+m>
!> (Condon-Shortley phases, dclebs); with + between the two terms the
!> same expression is the spin-free 1-TDM and vanishes, which Spin_Setup
!> checks. The A of all states of both sides are made once (two doublet
!> table builds) and kept until the states change or CI_Lib_Spin_Close, so
!> Bra and Ket must not change in between; if they do not fit into a quarter
!> of the memory, only those of the current pair are made (CI_Lib_Spin_Batched
!> is false). CI_Lib_Spin_TDens_Ref is the reference. (Faroald has the
!> determinant route CI_Lib_Det_Init, CI_Lib_Det_Expand, CI_Lib_Det_Dens
!> instead.)
subroutine CI_Lib_Spin_TDens(iStateB,iStateK,LSymB,nB,nStB,Bra,jB,LSymK,nK,nStK,Ket,jK,nAct,SD)
  integer(kind=iwp), intent(in) :: iStateB, iStateK, LSymB, nB, nStB, jB, LSymK, nK, nStK, jK, nAct
  real(kind=wp), intent(in) :: Bra(nB,nStB), Ket(nK,nStK)
  real(kind=wp), intent(out) :: SD(nAct,nAct)
  integer(kind=iwp) :: cB, cK, j, n, p, q
  integer(kind=iwp), allocatable :: L2O(:)
  if (CI_Lib_Selected /= CI_Lib_SGUGA) call Not_Yet('CI_Lib_Spin_TDens','spin pairs with this CI library (Faroald: CI_Lib_Det_*)')
  if ((SGS(iStateB)%nLev /= nAct) .or. (SGS(iStateK)%nLev /= nAct)) &
    call SysAbendMsg('CI_Lib_Spin_TDens','the active orbitals differ from the levels of the states','')
  if ((jB < 1) .or. (jB > nStB) .or. (jK < 1) .or. (jK > nStK)) call SysAbendMsg('CI_Lib_Spin_TDens','no such bra or ket','')
  if ((iStateB /= CI_Spn_iB) .or. (iStateK /= CI_Spn_iK) .or. (LSymB /= CI_Spn_LSymB) .or. (LSymK /= CI_Spn_LSymK) .or. &
      (nStB /= CI_Spn_nStB) .or. (nStK /= CI_Spn_nStK)) then
    call Spin_Setup(iStateB,iStateK,LSymB,LSymK,nB,nK,nStB,nStK,nAct)
    if (CI_Spn_Batched) then
      do j=1,nStK
        call Spin_Side(CI_SG_Dys_Ket,LSymK,nK,Ket(:,j),CI_Spn_MapK,CI_Spn_OffK,nAct,CI_Spn_AK(:,j))
      end do
      do j=1,nStB
        call Spin_Side(CI_SG_Dys_Bra,LSymB,nB,Bra(:,j),CI_Spn_MapB,CI_Spn_OffB,nAct,CI_Spn_AB(:,j))
      end do
    end if
  end if
  if (CI_Spn_Batched) then
    cB = jB
    cK = jK
  else
    cB = 1
    cK = 1
    if (jK /= CI_Spn_jK) call Spin_Side(CI_SG_Dys_Ket,LSymK,nK,Ket(:,jK),CI_Spn_MapK,CI_Spn_OffK,nAct,CI_Spn_AK(:,1))
    if (jB /= CI_Spn_jB) call Spin_Side(CI_SG_Dys_Bra,LSymB,nB,Bra(:,jB),CI_Spn_MapB,CI_Spn_OffB,nAct,CI_Spn_AB(:,1))
    CI_Spn_jK = jK
    CI_Spn_jB = jB
  end if
  call mma_allocate(L2O,nAct,Label='L2O')
  call SG_Level_Map(SGS(iStateK),L2O)
  ! a_t|S'> and a_u|S> of the same symmetry of S''
  SD(:,:) = Zero
  do q=1,nAct
    n = CI_Spn_OffK(q+1)-CI_Spn_OffK(q)
    if (n == 0) cycle
    do p=1,nAct
      if (Mul(SGS(CI_SG_Dys_Ket)%ISm(p),LSymB) /= Mul(SGS(CI_SG_Dys_Ket)%ISm(q),LSymK)) cycle
      SD(L2O(p),L2O(q)) = CI_Spn_Fac*ddot_(n,CI_Spn_AB(CI_Spn_OffB(p)+1,cB),1,CI_Spn_AK(CI_Spn_OffK(q)+1,cK),1)
    end do
  end do
  call mma_deallocate(L2O)
end subroutine CI_Lib_Spin_TDens

!> The reference of CI_Lib_Spin_TDens (MOLCAS_CI_VERIFY=SIGMA) for the bra
!> Bra and the ket Ket of the states of its last call: one T_pq
!> (SG_Tpq_Pair_Psi, the ASTA walk generation between the heads S and S')
!> per orbital pair of symmetry Gamma(bra) x Gamma(ket)
subroutine CI_Lib_Spin_TDens_Ref(iStateB,iStateK,LSymB,nB,Bra,LSymK,nK,Ket,nAct,SD)
  integer(kind=iwp), intent(in) :: iStateB, iStateK, LSymB, nB, LSymK, nK, nAct
  real(kind=wp), intent(in) :: Bra(nB), Ket(nK)
  real(kind=wp), intent(out) :: SD(nAct,nAct)
  integer(kind=iwp) :: I, nGB, nGK, p, q, SymPQ
  integer(kind=iwp), allocatable :: L2O(:)
  real(kind=wp), allocatable :: VB(:), VK(:), VS(:)
  if ((iStateB /= CI_Spn_iB) .or. (iStateK /= CI_Spn_iK) .or. (LSymB /= CI_Spn_LSymB) .or. (LSymK /= CI_Spn_LSymK)) &
    call SysAbendMsg('CI_Lib_Spin_TDens_Ref','not the states of the last CI_Lib_Spin_TDens','')
  nGB = CIS(CI_SG_Dys_Bra)%NCSF(LSymB)
  nGK = CIS(CI_SG_Dys_Ket)%NCSF(LSymK)
  call mma_allocate(VB,max(1,nGB),Label='Spn_VB')
  call mma_allocate(VK,max(1,nGK),Label='Spn_VK')
  call mma_allocate(VS,max(1,nGB),Label='Spn_VS')
  VB(:) = Zero
  do I=1,nB
    VB(CI_Spn_MapB(I)) = Bra(I)
  end do
  VK(:) = Zero
  do I=1,nK
    VK(CI_Spn_MapK(I)) = Ket(I)
  end do
  call mma_allocate(L2O,nAct,Label='L2O')
  call SG_Level_Map(SGS(iStateK),L2O)
  SymPQ = Mul(LSymB,LSymK)
  SD(:,:) = Zero
  do q=1,nAct
    do p=1,nAct
      if (Mul(SGS(CI_SG_Dys_Ket)%ISm(p),SGS(CI_SG_Dys_Ket)%ISm(q)) /= SymPQ) cycle
      VS(:) = Zero
      call SG_Tpq_Pair_Psi(CI_SG_Dys_Ket,CI_SG_Dys_Bra,p,q,One,LSymK,VK,VS)
      SD(L2O(p),L2O(q)) = dot_product(VB(1:nGB),VS(1:nGB))
    end do
  end do
  call mma_deallocate(L2O)
  call mma_deallocate(VS)
  call mma_deallocate(VK)
  call mma_deallocate(VB)
end subroutine CI_Lib_Spin_TDens_Ref

!> Are the intermediates of all states of the last CI_Lib_Spin_TDens kept
!> (else: those of the current pair only, for lack of memory)?
function CI_Lib_Spin_Batched() result(Batched)
  logical(kind=iwp) :: Batched
  Batched = CI_Spn_Batched
end function CI_Lib_Spin_Batched

!> CI_Lib_Spin_TDens: the graph of the bra iStateB (spin S'), the ket
!> iStateK (S) and the intermediate (N-1 electrons, S'' = (S+S')/2), the
!> factor c(S,S'), the offsets of the intermediates a_u|S> (OffK, by level u)
!> and a_t|S'> (OffB) and the room for them
subroutine Spin_Setup(iStateB,iStateK,LSymB,LSymK,nB,nK,nStB,nStK,nAct)
  integer(kind=iwp), intent(in) :: iStateB, iStateK, LSymB, LSymK, nB, nK, nStB, nStK, nAct
  integer(kind=iwp) :: iSpMid, MaxMem, nSB, nSK
  real(kind=wp) :: CMB, CMK, CPB, CPK, M0, S, SB, SM
  real(kind=wp), parameter :: Thr = 1.0e-12_wp
  call CI_Lib_Spin_Close()
  iSpMid = (SGS(iStateB)%iSpin+SGS(iStateK)%iSpin)/2
  call Pair_Group_Setup(iStateB,iStateK,LSymB,LSymK,nB,nK,nAct,0,0,.false.,iSpMid,CI_Spn_MapB,CI_Spn_MapK)
  CI_Spn_iB = iStateB
  CI_Spn_iK = iStateK
  CI_Spn_LSymB = LSymB
  CI_Spn_LSymK = LSymK
  CI_Spn_nStB = nStB
  CI_Spn_nStK = nStK
  CI_Spn_jB = 0
  CI_Spn_jK = 0
  S = Half*real(SGS(iStateK)%iSpin-1,kind=wp)
  SB = Half*real(SGS(iStateB)%iSpin-1,kind=wp)
  SM = Half*real(iSpMid-1,kind=wp)
  M0 = min(S,SB)
  CMK = dclebs(S,Half,SM,M0,-Half,M0-Half)
  CMB = dclebs(SB,Half,SM,M0,-Half,M0-Half)
  CPK = dclebs(S,Half,SM,M0,Half,M0+Half)
  CPB = dclebs(SB,Half,SM,M0,Half,M0+Half)
  if (abs(CMK*CMB+CPK*CPB) > Thr) call SysAbendMsg('Spin_Setup','the spin-free 1-TDM of a spin pair is not zero','')
  CI_Spn_Fac = (CMK*CMB-CPK*CPB)/(dclebs(S,Half,SM,S,SM-S,SM)*dclebs(SB,Half,SM,SB,SM-SB,SM))
  call mma_allocate(CI_Spn_OffK,nAct+1,Label='Spn_OffK')
  call mma_allocate(CI_Spn_OffB,nAct+1,Label='Spn_OffB')
  call Spin_Offsets(LSymK,nAct,CI_Spn_OffK)
  call Spin_Offsets(LSymB,nAct,CI_Spn_OffB)
  nSK = max(1,CI_Spn_OffK(nAct+1))
  nSB = max(1,CI_Spn_OffB(nAct+1))
  call mma_maxDBLE(MaxMem)
  CI_Spn_Batched = (nSK*nStK+nSB*nStB <= MaxMem/4)
  if (CI_Spn_Batched) then
    call mma_allocate(CI_Spn_AK,nSK,nStK,Label='Spn_AK')
    call mma_allocate(CI_Spn_AB,nSB,nStB,Label='Spn_AB')
  else
    write(u6,'(A)') ' CI library, spin pairs: the intermediates of all states do not fit, made per pair'
    call mma_allocate(CI_Spn_AK,nSK,1,Label='Spn_AK')
    call mma_allocate(CI_Spn_AB,nSB,1,Label='Spn_AB')
  end if
end subroutine Spin_Setup

!> The offsets Off(u) of the intermediates a_u|X> of a state X of symmetry
!> LSym in the CSFs of CI_SG_Spn_Mid, by level u (Off(nAct+1): their total)
subroutine Spin_Offsets(LSym,nAct,Off)
  integer(kind=iwp), intent(in) :: LSym, nAct
  integer(kind=iwp), intent(out) :: Off(nAct+1)
  integer(kind=iwp) :: u
  Off(1) = 0
  do u=1,nAct
    Off(u+1) = Off(u)+CIS(CI_SG_Spn_Mid)%NCSF(Mul(SGS(CI_SG_Spn_Mid)%ISm(u),LSym))
  end do
end subroutine Spin_Offsets

!> The intermediates A(Off(u)+i) = <i S'' S''|a~_(u,S''-S)|S S> of the CI
!> vector CI (n CSFs of its state, symmetry LSym; Map: into the group state
!> iSide) for all levels u
subroutine Spin_Side(iSide,LSym,n,CI,Map,Off,nAct,A)
  integer(kind=iwp), intent(in) :: iSide, LSym, n, Map(n), nAct, Off(nAct+1)
  real(kind=wp), intent(in) :: CI(n)
  real(kind=wp), intent(out) :: A(*)
  integer(kind=iwp) :: I, u
  real(kind=wp), allocatable :: V(:)
  call mma_allocate(V,max(1,CIS(iSide)%NCSF(LSym)),Label='Spn_V')
  V(:) = Zero
  do I=1,n
    V(Map(I)) = CI(I)
  end do
  A(1:Off(nAct+1)) = Zero
  do u=1,nAct
    if (Off(u+1) > Off(u)) call SG_ap_Psi(iSide,CI_SG_Spn_Mid,u,One,LSym,V,A(Off(u)+1),.false.)
  end do
  call mma_deallocate(V)
end subroutine Spin_Side

!> Free the graph and the intermediates of CI_Lib_Spin_TDens
subroutine CI_Lib_Spin_Close()
  if (CI_Spn_iB == 0) return
  call CI_Free_State(CI_SG_Spn_Mid)
  call CI_Free_State(CI_SG_Dys_Bra)
  call CI_Free_State(CI_SG_Dys_Ket)
  call mma_deallocate(CI_Spn_MapB)
  call mma_deallocate(CI_Spn_MapK)
  call mma_deallocate(CI_Spn_OffB)
  call mma_deallocate(CI_Spn_OffK)
  call mma_deallocate(CI_Spn_AB)
  call mma_deallocate(CI_Spn_AK)
  CI_Spn_iB = 0
  CI_Spn_iK = 0
  CI_Spn_LSymB = 0
  CI_Spn_LSymK = 0
  CI_Spn_nStB = 0
  CI_Spn_nStK = 0
end subroutine CI_Lib_Spin_Close

!> The upper bound on the electrons in the partitions 1..k of the split
!> graph of state iState (Dys_Uni_Table): its GAS bound, or the number
!> of electrons
function Dys_Upper(iState,k) result(nMx)
  integer(kind=iwp) :: nMx
  integer(kind=iwp), intent(in) :: iState, k
  nMx = SGS(iState)%nActEl
  if (SGS(iState)%nRasMx(k) >= 0) nMx = min(nMx,SGS(iState)%nRasMx(k))
end function Dys_Upper

!> The phase that brings a determinant coefficient of Faroald (alpha orbitals
!> ascending, then the beta ones; bits a, b over nLev levels) to that of
!> CSF_Det_Expand (levels descending, beta before alpha in a level): the
!> parity of the permutation between the two operator orders, times
!> (-1)**(N(N-1)/2) for N electrons. The latter because Faroald's CSFs are
!> coupled in the reverse operator order (levels ascending, alpha before beta,
!> ds2ab in Faroald_CITrans), which reverses the N creation operators: it is
!> the same for all states of N electrons and matters only between states of
!> different N (Dyson orbitals).
function Det_Phase_Faro(nLev,a,b) result(Phase)
  integer(kind=iwp) :: Phase
  integer(kind=iwp), intent(in) :: nLev, a, b
  integer(kind=iwp) :: i, j, m, nInv, R(2*nLev)
  ! the ranks in the canonical order of the operators in Faroald's order
  m = 0
  do i=1,nLev
    if (btest(a,i-1)) then
      m = m+1
      R(m) = 2*(nLev-i)+1
    end if
  end do
  do i=1,nLev
    if (btest(b,i-1)) then
      m = m+1
      R(m) = 2*(nLev-i)
    end if
  end do
  nInv = 0
  do i=1,m-1
    do j=i+1,m
      if (R(i) > R(j)) nInv = nInv+1
    end do
  end do
  nInv = nInv+nTri_Elem(m-1)
  Phase = 1-2*mod(nInv,2)
end function Det_Phase_Faro

!> Sort the determinant list (DA, DB, DC; nD entries) by (DA, DB) and merge
!> equal determinants (their coefficients summed); nD becomes the number of
!> distinct determinants.
subroutine Det_Sort_Merge(nD,DA,DB,DC)
  integer(kind=iwp), intent(inout) :: nD, DA(:), DB(:)
  real(kind=wp), intent(inout) :: DC(:)
  integer(kind=iwp) :: k, m
  integer(kind=iwp), allocatable :: Ix(:), TA(:), TB(:), Tmp(:)
  real(kind=wp), allocatable :: TC(:)
  if (nD <= 1) return
  call mma_allocate(Ix,nD,Label='Ix')
  call mma_allocate(Tmp,nD,Label='Tmp')
  do k=1,nD
    Ix(k) = k
  end do
  call Det_Merge_Sort(1,nD,Ix,Tmp,DA,DB)
  call mma_deallocate(Tmp)
  call mma_allocate(TA,nD,Label='TA')
  call mma_allocate(TB,nD,Label='TB')
  call mma_allocate(TC,nD,Label='TC')
  m = 0
  do k=1,nD
    if (m > 0) then
      if ((TA(m) == DA(Ix(k))) .and. (TB(m) == DB(Ix(k)))) then
        TC(m) = TC(m)+DC(Ix(k))
        cycle
      end if
    end if
    m = m+1
    TA(m) = DA(Ix(k))
    TB(m) = DB(Ix(k))
    TC(m) = DC(Ix(k))
  end do
  nD = m
  DA(1:m) = TA(1:m)
  DB(1:m) = TB(1:m)
  DC(1:m) = TC(1:m)
  call mma_deallocate(TC)
  call mma_deallocate(TB)
  call mma_deallocate(TA)
  call mma_deallocate(Ix)
end subroutine Det_Sort_Merge

!> Stable merge sort of the indices Ix(lo:hi) by the keys (DA(Ix), DB(Ix))
recursive subroutine Det_Merge_Sort(lo,hi,Ix,Tmp,DA,DB)
  integer(kind=iwp), intent(in) :: lo, hi, DA(:), DB(:)
  integer(kind=iwp), intent(inout) :: Ix(:), Tmp(:)
  integer(kind=iwp) :: i, j, k, md
  if (hi <= lo) return
  md = (lo+hi)/2
  call Det_Merge_Sort(lo,md,Ix,Tmp,DA,DB)
  call Det_Merge_Sort(md+1,hi,Ix,Tmp,DA,DB)
  i = lo
  j = md+1
  k = lo
  do while ((i <= md) .and. (j <= hi))
    if (Det_Cmp(DA(Ix(j)),DB(Ix(j)),DA(Ix(i)),DB(Ix(i))) < 0) then
      Tmp(k) = Ix(j)
      j = j+1
    else
      Tmp(k) = Ix(i)
      i = i+1
    end if
    k = k+1
  end do
  do while (i <= md)
    Tmp(k) = Ix(i)
    i = i+1
    k = k+1
  end do
  do while (j <= hi)
    Tmp(k) = Ix(j)
    j = j+1
    k = k+1
  end do
  Ix(lo:hi) = Tmp(lo:hi)
end subroutine Det_Merge_Sort

!> -1, 0, 1 for (a1,b1) <, =, > (a2,b2)
function Det_Cmp(a1,b1,a2,b2) result(c)
  integer(kind=iwp) :: c
  integer(kind=iwp), intent(in) :: a1, b1, a2, b2
  c = 0
  if (a1 /= a2) then
    c = merge(-1,1,a1 < a2)
  else if (b1 /= b2) then
    c = merge(-1,1,b1 < b2)
  end if
end function Det_Cmp

!> The entries lo..hi of the sorted list (DA, DB; nD entries) with the alpha
!> string a (hi < lo if there are none)
subroutine Det_Alpha_Range(nD,DA,a,lo,hi)
  integer(kind=iwp), intent(in) :: nD, DA(nD), a
  integer(kind=iwp), intent(out) :: lo, hi
  integer(kind=iwp) :: h, l, md
  ! lo: the first entry with DA >= a
  l = 1
  h = nD
  do while (l <= h)
    md = (l+h)/2
    if (DA(md) < a) then
      l = md+1
    else
      h = md-1
    end if
  end do
  lo = l
  ! hi: the last entry with DA <= a
  h = nD
  do while (l <= h)
    md = (l+h)/2
    if (DA(md) > a) then
      h = md-1
    else
      l = md+1
    end if
  end do
  hi = h
end subroutine Det_Alpha_Range

!> The position of the beta string b in DB(lo:hi) (sorted), 0 if it is not
!> there
function Det_Find_B(lo,hi,DB,b) result(k)
  integer(kind=iwp) :: k
  integer(kind=iwp), intent(in) :: lo, hi, DB(:), b
  integer(kind=iwp) :: h, l, md
  k = 0
  l = lo
  h = hi
  do while (l <= h)
    md = (l+h)/2
    if (DB(md) == b) then
      k = md
      return
    else if (DB(md) > b) then
      h = md-1
    else
      l = md+1
    end if
  end do
end function Det_Find_B

!> The annihilation amplitudes of two determinant lists of CI_Lib_Det_List
!> (Bra with one electron less than Ket, both sorted, the same levels):
!> AmpA(l) = <Bra|a_(l,alpha)|Ket>, AmpB(l) = <Bra|a_(l,beta)|Ket> for the
!> nLev levels, in the phase of CSF_Det_Expand (the operators left of
!> a_(l,alpha) are those of the levels above l and the beta one of level l;
!> left of a_(l,beta) those of the levels above l). These are the
!> coefficients of a Dyson orbital over the levels.
subroutine CI_Lib_Det_Ann(nB,BA,BB,BC,nK,KA,KB,KC,nLev,AmpA,AmpB)
  integer(kind=iwp), intent(in) :: nB, BA(nB), BB(nB), nK, KA(nK), KB(nK), nLev
  real(kind=wp), intent(in) :: BC(nB), KC(nK)
  real(kind=wp), intent(out) :: AmpA(nLev), AmpB(nLev)
  integer(kind=iwp) :: a, aPrev, b, Hi0, HiA(nLev), j, k, l, Lo0, LoA(nLev), nAbove, nLeft
  AmpA(:) = Zero
  AmpB(:) = Zero
  ! the bra entries with the alpha string of the ket (Lo0..Hi0) and with
  ! that string less level l (LoA(l)..HiA(l)), found once per alpha string
  ! (the ket is sorted by it)
  aPrev = -1
  Lo0 = 1
  Hi0 = 0
  LoA(:) = 1
  HiA(:) = 0
  do k=1,nK
    a = KA(k)
    b = KB(k)
    if (a /= aPrev) then
      aPrev = a
      call Det_Alpha_Range(nB,BA,a,Lo0,Hi0)
      do l=1,nLev
        if (btest(a,l-1)) call Det_Alpha_Range(nB,BA,ibclr(a,l-1),LoA(l),HiA(l))
      end do
    end if
    ! nAbove: the electrons of the levels above l
    nAbove = popcnt(a)+popcnt(b)
    do l=1,nLev
      if (btest(a,l-1)) nAbove = nAbove-1
      if (btest(b,l-1)) nAbove = nAbove-1
      nLeft = nAbove
      if (btest(b,l-1)) then
        j = Det_Find_B(Lo0,Hi0,BB,ibclr(b,l-1))
        if (j > 0) AmpB(l) = AmpB(l)+real(1-2*mod(nLeft,2),kind=wp)*BC(j)*KC(k)
      end if
      if (btest(a,l-1)) then
        if (btest(b,l-1)) nLeft = nLeft+1
        j = Det_Find_B(LoA(l),HiA(l),BB,b)
        if (j > 0) AmpA(l) = AmpA(l)+real(1-2*mod(nLeft,2),kind=wp)*BC(j)*KC(k)
      end if
    end do
  end do
end subroutine CI_Lib_Det_Ann

!> Faroald: the 2h1p amplitudes of the state iK of side kK (N electrons, at
!> M_S = S) with all states b of side kB (N-1, M_S = S') from the
!> determinant lists of CI_Lib_Det_List (CI_Lib_Dyson_R2), into
!> CI_Dys_R2(i,j,l,b,iSl) = Sum_s <b|a+_(i,s) a_(l,t) a_(j,s)|iK>, with t the
!> only spin that connects the two M_S (alpha for S' = S-1/2). The three
!> operators act on each ket determinant in turn (a_(j,s) first), each with
!> the sign of the operators left of it (Det_nLeft); the result is located
!> in the bra list by a hash table (Det_Hash_*). All states of a side have
!> the same determinant list (the determinant space of its symmetry), so
!> one location serves all bras.
subroutine R2_Det_Table(kB,kK,iK,iSl,nLev)
  integer(kind=iwp), intent(in) :: kB, kK, iK, iSl, nLev
  integer(kind=iwp) :: a0, a1, a2, a3, b, b0, b1, b2, b3, i, i1, i2, j, j1, j2, k, l, m, Mask, n1, n2, n3, nB, nSt, s, t
  real(kind=wp) :: C
  integer(kind=iwp), allocatable :: BA(:), BB(:), HTab(:)
  real(kind=wp), allocatable :: BC(:,:), R(:,:,:,:)
  nSt = CI_Dys(kB)%nSt
  i1 = CI_Dys(kB)%Off(1)+1
  i2 = CI_Dys(kB)%Off(2)
  nB = i2-i1+1
  do b=2,nSt
    if (CI_Dys(kB)%Off(b+1)-CI_Dys(kB)%Off(b) /= nB) &
      call SysAbendMsg('R2_Det_Table','the states of a side differ','in their determinants')
    if (any(CI_Dys(kB)%DA(CI_Dys(kB)%Off(b)+1:CI_Dys(kB)%Off(b+1)) /= CI_Dys(kB)%DA(i1:i2)) .or. &
        any(CI_Dys(kB)%DB(CI_Dys(kB)%Off(b)+1:CI_Dys(kB)%Off(b+1)) /= CI_Dys(kB)%DB(i1:i2))) &
      call SysAbendMsg('R2_Det_Table','the states of a side differ','in their determinants')
  end do
  CI_Dys_R2(:,:,:,:,iSl) = Zero
  CI_Dys_R2_Alpha = CI_Dys(kB)%MS2 < CI_Dys(kK)%MS2
  t = 2
  if (CI_Dys_R2_Alpha) t = 1
  call Dys_Det_Range(kB,kK,1,iK,i1,i2,j1,j2)
  call mma_allocate(BA,max(1,nB),Label='R2_BA')
  call mma_allocate(BB,max(1,nB),Label='R2_BB')
  BA(1:nB) = CI_Dys(kB)%DA(i1:i2)
  BB(1:nB) = CI_Dys(kB)%DB(i1:i2)
  call mma_allocate(BC,nSt,max(1,nB),Label='R2_BC')
  do b=1,nSt
    BC(b,1:nB) = CI_Dys(kB)%DC(CI_Dys(kB)%Off(b)+1:CI_Dys(kB)%Off(b+1))
  end do
  call Det_Hash_Build(nB,BA,BB,Mask,HTab)
  call mma_allocate(R,nSt,nLev,nLev,nLev,Label='R2_R')
  R(:,:,:,:) = Zero
  do k=j1,j2
    if (CI_Dys(kK)%DC(k) == Zero) cycle
    a0 = CI_Dys(kK)%DA(k)
    b0 = CI_Dys(kK)%DB(k)
    do s=1,2
      do j=1,nLev
        if (.not. Det_Occ(a0,b0,j,s)) cycle
        n1 = Det_nLeft(a0,b0,j,s)
        call Det_Flip(a0,b0,j,s,a1,b1)
        do l=1,nLev
          if (.not. Det_Occ(a1,b1,l,t)) cycle
          n2 = Det_nLeft(a1,b1,l,t)
          call Det_Flip(a1,b1,l,t,a2,b2)
          do i=1,nLev
            if (Det_Occ(a2,b2,i,s)) cycle
            n3 = Det_nLeft(a2,b2,i,s)
            call Det_Flip(a2,b2,i,s,a3,b3)
            m = Det_Hash_Find(nB,BA,BB,Mask,HTab,a3,b3)
            if (m == 0) cycle
            C = real(1-2*mod(n1+n2+n3,2),kind=wp)*CI_Dys(kK)%DC(k)
            R(:,i,j,l) = R(:,i,j,l)+C*BC(:,m)
          end do
        end do
      end do
    end do
  end do
  do b=1,nSt
    CI_Dys_R2(:,:,:,b,iSl) = R(b,:,:,:)
  end do
  CI_Dys_R2_Ket(iSl) = iK
  call mma_deallocate(R)
  call mma_deallocate(HTab)
  call mma_deallocate(BC)
  call mma_deallocate(BB)
  call mma_deallocate(BA)
end subroutine R2_Det_Table

!> An open-addressing hash table HTab(0:Mask) of the nD determinants (DA,
!> DB): the position of each determinant, 0 for an empty slot; at least
!> twice as many slots as determinants
subroutine Det_Hash_Build(nD,DA,DB,Mask,HTab)
  integer(kind=iwp), intent(in) :: nD, DA(nD), DB(nD)
  integer(kind=iwp), intent(out) :: Mask
  integer(kind=iwp), allocatable, intent(out) :: HTab(:)
  integer(kind=iwp) :: h, m
  Mask = 1
  do while (Mask+1 < 2*nD)
    Mask = 2*Mask+1
  end do
  call mma_allocate(HTab,[0,Mask],Label='Det_HTab')
  HTab(:) = 0
  do m=1,nD
    h = Det_Hash(DA(m),DB(m),Mask)
    do while (HTab(h) /= 0)
      h = iand(h+1,Mask)
    end do
    HTab(h) = m
  end do
end subroutine Det_Hash_Build

!> The position of the determinant (a, b) in the lists DA, DB of the hash
!> table HTab (Det_Hash_Build), 0 if it is not there
function Det_Hash_Find(nD,DA,DB,Mask,HTab,a,b) result(m)
  integer(kind=iwp) :: m
  integer(kind=iwp), intent(in) :: nD, DA(nD), DB(nD), Mask, HTab(0:Mask), a, b
  integer(kind=iwp) :: h
  h = Det_Hash(a,b,Mask)
  do
    m = HTab(h)
    if (m == 0) return
    if ((DA(m) == a) .and. (DB(m) == b)) return
    h = iand(h+1,Mask)
  end do
end function Det_Hash_Find

!> The slot of the determinant (a, b) in a hash table with Mask+1 slots (a
!> power of two): xorshift mixing with bit operations only (no overflow),
!> which brings the bits of both strings into the low bits of the slot (1.2
!> to 1.6 probes on average for full determinant spaces of 8 to 20 levels)
function Det_Hash(a,b,Mask) result(h)
  integer(kind=iwp) :: h
  integer(kind=iwp), intent(in) :: a, b, Mask
  integer(kind=iwp) :: x
  x = ieor(a,ishftc(b,23))
  x = ieor(x,ishft(x,-17))
  x = ieor(x,ishft(x,31))
  x = ieor(x,ishft(x,-8))
  x = ieor(x,ishft(x,-29))
  x = ieor(x,ishft(x,11))
  x = ieor(x,ishft(x,-21))
  h = iand(x,Mask)
end function Det_Hash

!> Is the spin orbital (level l, spin s: 1 alpha, 2 beta) occupied in the
!> determinant with the alpha and beta strings a, b?
function Det_Occ(a,b,l,s) result(Occ)
  logical(kind=iwp) :: Occ
  integer(kind=iwp), intent(in) :: a, b, l, s
  if (s == 1) then
    Occ = btest(a,l-1)
  else
    Occ = btest(b,l-1)
  end if
end function Det_Occ

!> The number of occupied spin orbitals left of (l,s) in the determinant
!> (a, b), in the order of CI_Lib_Det_Ann: the levels above l, then the
!> beta and the alpha one of level l
function Det_nLeft(a,b,l,s) result(n)
  integer(kind=iwp) :: n
  integer(kind=iwp), intent(in) :: a, b, l, s
  n = popcnt(ishft(a,-l))+popcnt(ishft(b,-l))
  if ((s == 1) .and. btest(b,l-1)) n = n+1
end function Det_nLeft

!> (a1, b1) = (a, b) with the spin orbital (l,s) flipped (created or
!> annihilated)
subroutine Det_Flip(a,b,l,s,a1,b1)
  integer(kind=iwp), intent(in) :: a, b, l, s
  integer(kind=iwp), intent(out) :: a1, b1
  a1 = a
  b1 = b
  if (s == 1) then
    a1 = ieor(a,ibset(0_iwp,l-1))
  else
    b1 = ieor(b,ibset(0_iwp,l-1))
  end if
end subroutine Det_Flip

!> Free the determinant space of CI_Lib_Det_Init
subroutine CI_Lib_Det_Close()
  call CI_Faro_Close()
end subroutine CI_Lib_Det_Close

!> Faroald: the configuration average of the CSF diagonal (as for RASSCF
!> with Faroald: the average of the determinant energies of each
!> configuration, from its occupations) + ECore
subroutine CI_Faro_Diag(iState,Mode,iSym,nTU,TU,nTUVX,TUVX,ECore,n,Diag)
  integer(kind=iwp), intent(in) :: iState, Mode, iSym, nTU, nTUVX, n
  real(kind=wp), intent(in) :: TU(nTU), TUVX(nTUVX), ECore
  real(kind=wp), intent(out) :: Diag(n)
  real(kind=wp), allocatable :: DC(:)
  if (Mode /= CI_Diag_Cnf_Avg) call Not_Yet('CI_Lib_Diag','the exact CSF diagonal')
  call CI_Faro_Set_Sym(iState,iSym)
  call CI_Faro_Ints_Act(1,nTU,TU,nTUVX,TUVX,.true.)
  call mma_allocate(DC,n,Label='DC')
  call Faro_Diag_Cnf_Avg(Faro_nOrb,CI_Faro_H,CI_Faro_G,n,DC)
  ! to the file order (the sort carries the CSF phases: undo them)
  Diag(:) = DC(:)+ECore
  call mma_deallocate(DC)
end subroutine CI_Faro_Diag

!> GAS: the CSF map of symmetry LSM of state iState into its relaxed space.
subroutine CI_SG_Rel_Map(iState,LSM)
  integer(kind=iwp), intent(in) :: iState, LSM
  integer(kind=iwp) :: n
  if (allocated(CI_Rel_Map(LSM)%M)) return
  n = CIS(iState)%NCSF(LSM)
  call mma_allocate(CI_Rel_Map(LSM)%M,max(1,n),Label='CI_Rel_Map')
  CI_Rel_Map(LSM)%M(:) = 0
  call SG_Map_CSFs(iState,CI_Lib_Space(iState)%iRel,LSM,n,CI_Rel_Map(LSM)%M)
  if (any(CI_Rel_Map(LSM)%M(1:n) == 0)) then
    write(u6,*) 'CI_SG_Rel_Map: a CSF of the GAS space is missing in the relaxed space'
    call Abend()
  end if
end subroutine CI_SG_Rel_Map

subroutine CI_SG_Rel_Free()
  integer(kind=iwp) :: k
  do k=1,size(CI_Rel_Map,kind=iwp)
    call mma_deallocate(CI_Rel_Map(k)%M,safe='*')
  end do
end subroutine CI_SG_Rel_Free

!> GAS: X (n CSFs of symmetry LSM of iState) into the relaxed space (XR,
!> zero elsewhere), and back (the components of the GAS CSFs).
subroutine CI_SG_Rel_Embed(iState,LSM,n,X,XR)
  integer(kind=iwp), intent(in) :: iState, LSM, n
  real(kind=wp), intent(in) :: X(n)
  real(kind=wp), intent(out) :: XR(:)
  call CI_SG_Rel_Map(iState,LSM)
  XR(:) = Zero
  XR(CI_Rel_Map(LSM)%M(1:n)) = X(1:n)
end subroutine CI_SG_Rel_Embed

subroutine CI_SG_Rel_Project(iState,LSM,n,XR,X)
  integer(kind=iwp), intent(in) :: iState, LSM, n
  real(kind=wp), intent(in) :: XR(:)
  real(kind=wp), intent(out) :: X(n)
  call CI_SG_Rel_Map(iState,LSM)
  X(1:n) = XR(CI_Rel_Map(LSM)%M(1:n))
end subroutine CI_SG_Rel_Project

!> Report (once, Done) and check a maximal deviation of a verification.
subroutine CI_Chk_Report_Dev(Text,Dev,Thr,Done)
  character(len=*), intent(in) :: Text
  real(kind=wp), intent(in) :: Dev, Thr
  logical(kind=iwp), intent(inout) :: Done
  if (.not. Done) write(u6,'(1X,2A,ES10.3)') Text,', max. abs. difference',Dev
  Done = .true.
  if (Dev > Thr) then
    write(u6,'(1X,3A,ES10.3)') 'Verification failed: ',Text,', max. abs. difference',Dev
    call Abend()
  end if
end subroutine CI_Chk_Report_Dev

!> The threshold of a verification of a CI transformation (library against
!> library, maximum absolute difference): 1e-10, or 1e3 epsilon(1.0) Cancel
!> if larger (Cancel of CI_Lib_Transform: both results lose about epsilon
!> Cancel independently), times max(1,Scale) (Scale = max|CI|). Cancel <= 0
!> (not measured) counts as 1; a total loss (Cancel >= 1/epsilon) lets every
!> difference pass. A real defect below 1e3 epsilon Cancel cannot be seen on
!> strongly cancelling transformations.
function CI_Chk_Tra_Thr(Cancel,Scale) result(Thr)
  real(kind=wp) :: Thr
  real(kind=wp), intent(in) :: Cancel, Scale
  real(kind=wp) :: C
  C = min(max(Cancel,One),One/epsilon(One))
  Thr = max(1.0e-10_wp,1.0e3_wp*epsilon(One)*C)*max(One,Scale)
end function CI_Chk_Tra_Thr

!> Excitation level between two configurations given by their doubly (D)
!> and singly (S) occupied orbitals as bit strings: the number of electrons
!> to move, Sum_t max(0,n_t(L)-n_t(R)). H couples only configurations with
!> an excitation level of at most 2.
function CI_Cnf_Exc(DL,SL,DR,SR) result(nExc)
  integer(kind=iwp) :: nExc
  integer(kind=iwp), intent(in) :: DL, SL, DR, SR

  ! n_t(L)-n_t(R) = 2 (doubly -> empty), 1 (doubly -> singly, singly -> empty)
  nExc = 2*popcnt(iand(DL,not(ior(DR,SR))))+popcnt(iand(DL,SR))+popcnt(iand(SL,not(ior(DR,SR))))

end function CI_Cnf_Exc

!> The CI vector CI (n CSFs of symmetry iSym, in the library basis) for
!> orbitals transformed by T: the active orbital transformation of each
!> symmetry as a square block (nAsh(iSym) x nAsh(iSym), column-major), the
!> blocks in symmetry order (sum nAsh**2 <= nTU), as in the CI
!> transformation of Malmqvist (sequence of single-orbital steps).
!> Lib (optional): the library, instead of CI_Lib_Selected (RASSI uses
!> Faroald only for the states it has set up, SGUGA for the others; CI must
!> then be in the basis of Lib).
!> Cancel (optional, SGUGA, Faroald): the largest cancellation in the sum of
!> a single-orbital step, max_k (||v0|| + ||CI_k - v0||)/||CI_k|| (v0 =
!> t_kk^n_k times the input of step k, CI_k its result), at least 1;
!> epsilon(1.0) * Cancel estimates the relative error of the result,
!> log10(Cancel) the digits lost; Cancel >= 1/epsilon(1.0) means that all
!> digits are lost (the caller should stop; huge(1.0) for a step that
!> cancels exactly to a zero vector). It depends on the order
!> of the steps (SGUGA symmetry by symmetry, Faroald in level order), the
!> result does not. -1 (not measured) for the other libraries: a reader must
!> test Cancel > 0 first.
subroutine CI_Lib_Transform(iState,iSym,nTU,TU,n,CI,Lib,Cancel)
  integer(kind=iwp), intent(in) :: iState, iSym, nTU, n
  real(kind=wp), intent(in) :: TU(nTU)
  real(kind=wp), intent(inout) :: CI(n)
  integer(kind=iwp), intent(in), optional :: Lib
  real(kind=wp), intent(out), optional :: Cancel
  integer(kind=iwp) :: L
  L = CI_Lib_Selected
  if (present(Lib)) L = Lib
  if (present(Cancel)) Cancel = -One
  select case (L)
    case (CI_Lib_SGUGA)
      call SG_TRACI(iState,iSym,TU,nTU,CI,n,Cancel)
    case (CI_Lib_Faroald)
      call CI_Faro_Transform(iState,iSym,nTU,TU,n,CI,Cancel)
    case (CI_Lib_Lucia)
      ! (the vector goes through Lucia's determinant basis inside)
      call Lucia_Util('TRACI',CI_Vector=CI,TU=TU,nTU=nTU)
    case (CI_Lib_MCLR_Lucia)
      call Not_Yet('CI_Lib_Transform','the CI transformation with MCLR''s Lucia')
    case default
      call Check_Lib('CI_Lib_Transform')
  end select
end subroutine CI_Lib_Transform

!> Faroald: the CI transformation (CI_Lib_Transform) through the
!> determinants, with the transformation matrix over its orbitals (levels);
!> Cancel as there.
subroutine CI_Faro_Transform(iState,iSym,nTU,TU,n,CI,Cancel)
  integer(kind=iwp), intent(in) :: iState, iSym, nTU, n
  real(kind=wp), intent(in) :: TU(nTU)
  real(kind=wp), intent(inout) :: CI(n)
  real(kind=wp), intent(out), optional :: Cancel
  integer(kind=iwp) :: iLev, iO, iOffO(MxSym), iOffT(MxSym), iS, jLev, jO, nA, nAshS(MxSym)
  real(kind=wp), allocatable :: PsiR(:), TF(:)
  nA = CI_Faro_nAct
  ! the symmetry and the offsets of the orbitals and of the blocks of T
  nAshS(:) = 0
  do iLev=1,nA
    nAshS(CI_Faro_OrbSym(iLev)) = nAshS(CI_Faro_OrbSym(iLev))+1
  end do
  iOffO(1) = 0
  iOffT(1) = 0
  do iS=2,MxSym
    iOffO(iS) = iOffO(iS-1)+nAshS(iS-1)
    iOffT(iS) = iOffT(iS-1)+nAshS(iS-1)**2
  end do
  if (iOffT(MxSym)+nAshS(MxSym)**2 > nTU) then
    write(u6,*) 'CI_Faro_Transform: T too short',nTU
    call Abend()
  end if
  call mma_allocate(TF,max(1,nA*nA),Label='TF')
  TF(:) = Zero
  do jLev=1,nA
    jO = CI_Faro_Lev(jLev)
    iS = CI_Faro_OrbSym(jLev)
    do iLev=1,nA
      if (CI_Faro_OrbSym(iLev) /= iS) cycle
      iO = CI_Faro_Lev(iLev)
      TF(iLev+(jLev-1)*nA) = TU(iOffT(iS)+iO-iOffO(iS)+(jO-iOffO(iS)-1)*nAshS(iS))
    end do
  end do
  call CI_Faro_Set_Sym(iState,iSym)
  if (present(Cancel)) Cancel = One
  ! in the string classes of the symmetry iSym (Faroald_RAS; nothing to do
  ! without active orbitals)
  if (Faro_RAS_active) then
    call mma_allocate(PsiR,max(1,Faro_RAS_ndet(iSym)),Label='PsiR')
    call Faro_csf2ras(CI,PsiR)
    call Faro_RAS_traci(TF,nA*nA,PsiR,iSym,Cancel)
    call Faro_ras2csf(PsiR,CI)
    call mma_deallocate(PsiR)
  end if
  call mma_deallocate(TF)
end subroutine CI_Faro_Transform

!> The remaining case of the operations is the MCLR copy of Lucia (also the
!> stop for RASSCF's Lucia, CI_Lib_Lucia, not available for MCLR)
subroutine Check_Lib(Caller)
  character(len=*), intent(in) :: Caller
  if (CI_Lib_Selected /= CI_Lib_MCLR_Lucia) then
    write(u6,'(1X,A,A,I2)') Caller,': no CI library selected, or not available:',CI_Lib_Selected
    call Abend()
  end if
end subroutine Check_Lib

! Private extensions to mma_interfaces, using preprocessor templates
! (see mma_util/stdalloc.F90)

! Define box_mma_allo_2D, box_mma_allo_2D_lim, box_mma_free_2D
! (using _NO_GARBLE_ because all members are initialized)
#define _TYPE_ type(SG_Box_Type)
#  define _NO_GARBLE_
#  define _SUBR_NAME_ box_mma
#  define _DIMENSIONS_ 2
#  define _DEF_LABEL_ 'box_mma'
#  include "mma_allo_template.fh"
#  undef _SUBR_NAME_
#  undef _DIMENSIONS_
#  undef _DEF_LABEL_
#undef _TYPE_

end module CI_Lib_Core
