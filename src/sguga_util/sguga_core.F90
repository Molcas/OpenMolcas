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
! Copyright (C) 1994, Per Ake Malmqvist                                *
!               2026, Roland Lindh                                     *
!***********************************************************************

!#define _DEBUGPRINT_
! The core of SGUGA: types, states, shared utilities (coupling-block
! lookups, CSF encoding, level maps, ASTA segment values), SG_Free.
! The interface of the library is the module SGUGA (sguga.F90).
module SGUGA_Core

use Index_Functions, only: iTri
use Data_Structures, only: Alloc1DiArray_Type, Deallocate_DT
use Molcas, only: MxGAS, MxLev, MxSym
use Symmetry_Info, only: Mul
use CSF_Graph, only: CSFG_BTab, CSFG_Graph, CSFG_Make, CSFG_MkCOT, CSFG_nPack, CSFG_NTab, CSFG_Walks
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two
use Definitions, only: wp, iwp, u6

#include "intent.fh"

implicit none
private

integer(kind=iwp) :: iq, NCP_Max

! Configuration-to-Determinant transformation informtion

type CDCInfo
  integer(kind=iwp) :: nDet = 0
  integer(kind=iwp) :: nCSF = 0
  ! Lucia spin-combination dimension
  integer(kind=iwp) :: nDetSC = 0

  integer(kind=iwp) :: nClosed = 0
  integer(kind=iwp) :: nClosedOCP = 0

  integer(kind=iwp), allocatable :: DOC(:,:)
  integer(kind=iwp), allocatable :: SOC(:,:)
  integer(kind=iwp), allocatable :: SOCSym(:)
  integer(kind=iwp), allocatable :: nOCSym(:)
  integer(kind=iwp), allocatable :: OCDOC(:,:)
  integer(kind=iwp), allocatable :: OCSOC(:,:)
  integer(kind=iwp), allocatable :: OCReverse(:,:,:)

  integer(kind=iwp), allocatable :: nOpenOCP(:)
  integer(kind=iwp), allocatable :: nOCP(:)
  integer(kind=iwp), allocatable :: DetSpin(:,:)
  integer(kind=iwp), allocatable :: Twos(:,:)

  ! Full determinant representation
  real(kind=wp), allocatable :: CDC(:,:)

  ! Lucia spin-combination representation
  real(kind=wp), allocatable :: DTOC(:,:)

  ! Pairing information
  integer(kind=iwp), allocatable :: Pair(:)

end type CDCInfo

! Split-Graph descriptor, sizes, addresses...
!
! Ism(:): Symmetry label of each graph level.
! DRT: Final compact distinct-row table with columns CSFG_LTab,CSFG_NTab,CSFG_ATab,CSFG_BTab,CSFG_CTab.
! DRT0: Unrestricted DRT before pruning.
! Down: Final downchar arc table; child vetrex reached by each of the four step types
! Down0: unrestricted Down table
! Up: Reverse connectivity; for a lower vertex and a step typ, gives the matching upper vertex
! Ver: temporary mask and old->new renumbering map used during pruning
! MAW: modified split-graph are weights used in split-graph numbering. A hybrid of the DAW and the RAW tables.
! LTV: level-to-first-vertex pointer table
! DAW: Direct arc weights; cumulative numbering of downward continuation
! RAW: reverse direct arc weights; cumulative numbering of upward continuation
! L2ACT: map from graph level to active orbital index
! LEVEL: external ordering of graphs levels
! nRas: number of orbitals in each symmetry and RAS/GAS partionining
! nRasEl: Electron limit for each RAS/GAS partioning
! The graph (CSFG_Graph of CSF_Graph) and the parts of SGUGA (CSF/SD codec)
type, extends(CSFG_Graph) :: SGStruct
  type(CDCInfo), allocatable :: CDCInfo(:,:)
  ! 2M_S of the determinants of CDCInfo and SDREO (Mk_CDC; -1: not built).
  ! M_S = S unless the codec is asked for another projection (SG_Mk_SDREO)
  integer(kind=iwp) :: Det_MS2 = -1
  ! number of determinants of 2M_S = Det_MS2 per symmetry (Mk_SDREO_SGUGA)
  integer(kind=iwp), allocatable :: Det_nDet(:)
  integer(kind=iwp), allocatable :: OC(:)
  ! Slater Determinant reordering to fit the Lucia machinery
  ! This might actually get redundant once the Lucia codes have been removed!
  type(Alloc1DiArray_Type), allocatable :: SDREO(:)
end type SGStruct

! the DRT column indices CSFG_LTab, CSFG_NTab, CSFG_ATab, CSFG_BTab, CSFG_CTab come from CSF_Graph

! CI Structures, addresses,..
!
! nIpWlk: number of integer per walk to store the packed stepvector of a half walk
! NOW(:,:,:): number of upper (1) and lower (2) half-walks by symmetry and midvertex
! IOW(:,:,:): offsets of the NOW blocks in packed walk storage
! NCSF(:): Total number of CSFs per total symmetry
! NOCSF(:,:,:): number of CSFs for a given upper symmetry, midvertex, and total symmetry.
! IOCSF(:,:,:): Offsets corresponding to NOCSF blocks
! ICASE(:): packed step vectors for all upper and lower half-walks
! IVR(:,:): partner index one the same level for delta(b)=-1/+1 segments tops.
! ISGM(:,:): segment connectivity: lower-left destination vertex for each valid segment, zero otherwise.
! VSGM(:,): numerical value of each valid segment-
! The walks (CSFG_Walks of CSF_Graph) and the segment tables of SGUGA
type, extends(CSFG_Walks) :: CIStruct
  integer(kind=iwp), allocatable :: IVR(:,:), ISGM(:,:)
  real(kind=wp), allocatable :: VSGM(:,:)
end type CIStruct

! Configurations (orbital occupations) of the CSFs of one symmetry, built
! from the graph alone (SG_Cnf_List), in a canonical order: increasing
! packed occupation Key (2 bits per level, (bit_size-2)/2 levels per word,
! the first level in the lowest bits of word 1, compared from the last word
! down).
!   nCnf      : number of configurations
!   iOff(k)   : the CSFs of configuration k are iCSF(iOff(k)+1:iOff(k+1)),
!               split-graph CSF indices in increasing order
!   Key(:,k)  : packed occupation of configuration k (SG_Cnf_Occ unpacks it)
type SGCnfList
  integer(kind=iwp) :: LSM = 0, nCnf = 0, nWord = 0, nLev = 0
  integer(kind=iwp), allocatable :: iOff(:), iCSF(:), Key(:,:)
end type SGCnfList

! Box: the CSFs of one symmetry of a graph whose cumulative electron counts
! at given levels lie within given bounds (SG_Box_Setup). A count at or below
! the midlevel belongs to the lower half walk, one above it (with N of the
! midvertex) to the upper one, so in each block of the split graph the box is
! a set of upper walks times a set of lower walks.
!   nCSF          : number of CSFs in the box
!   nBlk          : number of blocks with CSFs in the box
!   Blk(1:2,iBlk) : offset of the block in the CI vector, its number of upper walks
!   Blk(3:4,iBlk) : number of the upper walks in the box, their offset in IUp
!   Blk(5:6,iBlk) : the same for the lower walks and IDn
!   IUp(:), IDn(:): the walks in the box
type SG_Box_Type
  integer(kind=iwp) :: nCSF = 0, nBlk = 0
  integer(kind=iwp), allocatable :: Blk(:,:), IUp(:), IDn(:)
end type SG_Box_Type

! Excitation operators, coupling coefficients,...
!
! NOCP(:,:,:): number of compressed coupling coefficients in each operator/symmetry/midvertex block
! IOCP(:,:,:): offset of each NOCP block in ICoup
! ICoup(:,:): Compressed coupling tuples: left half-walk label, righ half-walk label. value-pool index
! MVL(:,:) : Left partner midvertex for delta(b)=-1/+1
! MVR(:,:) : Right partner midvertex for delta(b)=-1/+1
! USGN(:,:): map from upper reverese-direct-arc-weight sums to upper walk numbers
! LSGN(:,:): map from lower direct-arc-weight sums to lower walk numbers
! VTAB(:): pool of distinct numerical coupling values.
! IOrd(k,:): index of the coupling tuples by walk (Mk_Coup_Index): within each
!            NOCP block (offset IOCP), IOrd(k,IOCP+i), i=1..NOCP, is the local
!            index of the tuple with the i-th smallest ICoup(k,:) (k=1,2).
! SGTMP(:): intermediates of SG_Epq_Psi for the operators crossing the
!           midlevel; with Reuse_SGTMP they are kept for the next call with
!           the same upper-half orbital (Save_U), the same symmetry of the
!           lower-half orbital (Save_LSym) and the same CI vector (Save_CISym,
!           Save_nCSF, and the tag Save_Tag the caller gave the vector, or for
!           untagged calls (Save_Tag = 0) the fingerprints Save_ID); Save_Valid
!           tells whether SGTMP holds the intermediates of that key,
!           Save_Owner which routine wrote them (1: SG_Epq_Psi,
!           2: SG_EpqEqp_Diag; different layouts).
! Cnf_Keep(LSM): the configuration list of symmetry LSM (SG_Cnf_List),
!           kept until the graph of the state is freed (SG_Free)
type EXStruct
  integer(kind=iwp) :: MxEO, nICoup
  integer(kind=iwp), allocatable :: NOCP(:,:,:), IOCP(:,:,:), ICoup(:,:), MVL(:,:), MVR(:,:), USGN(:,:), LSGN(:,:), IOrd(:,:)
  real(kind=wp), allocatable :: VTab(:), SGTMP(:)
  logical(kind=iwp) :: Reuse_SGTMP
  logical(kind=iwp) :: Save_Valid = .false., Save_Swap = .false.
  integer(kind=iwp) :: Save_Owner = 0, Save_U = 0, Save_LSym = 0, Save_CISym = 0, Save_nCSF = 0, Save_Tag = 0
  ! the symmetry for which USGN and LSGN (MkSgNum) were built (0: none)
  integer(kind=iwp) :: Num_Sym = 0
  ! label of the graph for the GPU plans (SGUGA_Sigma_GPU; 0: none)
  integer(kind=iwp) :: GPU_Id = 0
  real(kind=wp) :: Save_ID(2) = Zero
  integer(kind=iwp), allocatable :: I1list(:), I2list(:)
  real(kind=wp), allocatable :: XList(:)
  type(SGCnfList) :: Cnf_Keep(MxSym)
end type EXStruct

type TRStruct
  ! Metadata
  integer(kind=iwp) :: nClass = 0   ! number of topological classes
  integer(kind=iwp) :: nOpenBand = 0   ! number of open-family bands
  integer(kind=iwp) :: nTrans = 0   ! total number of transitions

  ! Bucket structure:
  !   NTR(IVLT,ICLASS) = number of transitions from source vertex IVLT
  !                      given input class ICLASS
  !   ITR0(IVLT,ICLASS) = offset into flat transition arrays
  integer(kind=iwp), allocatable :: NTR(:,:)   ! (nVert,0:nClass-1)
  integer(kind=iwp), allocatable :: ITR0(:,:)  ! (nVert,0:nClass-1)

  ! Flat transition arrays, indexed by ITR = 1..nTrans
  integer(kind=iwp), allocatable :: ISGT(:)    ! segment type
  integer(kind=iwp), allocatable :: IVLT(:)    ! source left-upper vertex
  integer(kind=iwp), allocatable :: IVLB(:)    ! destination left-lower vertex

  integer(kind=iwp), allocatable :: ITOP(:)    ! required input class
  integer(kind=iwp), allocatable :: IBOT(:)    ! resulting output class

  integer(kind=iwp), allocatable :: ICL(:)     ! left step code
  integer(kind=iwp), allocatable :: ICR(:)     ! right step code

  ! Right-partner handling:
  ! IPRT = compact partner-slot index, 0 if no distinct right partner needed
  integer(kind=iwp), allocatable :: IPRT(:)

  ! Symmetry handling:
  ! ISYM can store the local symmetry factor label (often 1 or SGS%ISm(LEV))
  integer(kind=iwp), allocatable :: ISYM(:)

  ! Open-band index for coupling-family numbering:
  ! 0 if not an open-family transition
  integer(kind=iwp), allocatable :: IOBAND(:)

  ! Optional flags for transition type
  integer(kind=iwp), allocatable :: IFLAG(:)

  ! Optional precomputed MAW increments
  integer(kind=iwp), allocatable :: MAWL(:)
  integer(kind=iwp), allocatable :: MAWR(:)

  ! Segment value
  real(kind=wp), allocatable :: VSEG(:)
end type TRStruct

!> A directory of the half walks of a state (SG_HW_Build): per half (1
!> upper, 2 lower), the packed step vectors (the top level most
!> significant) with their midvertex, sorted (K(1:3,:) = step key, MV,
!> half), with the symmetry SY and the index ID of each walk in its
!> (symmetry, MV) block of the CSF tables (SG_HW_Find).
type SG_HW_Dir
  integer(kind=iwp) :: n = 0
  integer(kind=iwp), allocatable :: K(:,:), SY(:), ID(:)
end type SG_HW_Dir

!> An integer array (e.g. one map per half and symmetry, Map_CSFs_HW)
type SG_Int_Arr
  integer(kind=iwp), allocatable :: A(:)
end type SG_Int_Arr

! This lists nSegTot different types of segments, i=1,...,nSegTot
!  For the operator E_ij
!  1- 4: segments of the head walk from the loop head to the graph head
!  5- 8: head segments
!  9-13: intermediate segments for the case delta(b)=-1
! 14-18: intermediate segments for the case delta(b)=+1
! 19-22: tails segments
! 23-26: segments of the tail walk from the loop tail to the graph tail
! For the operator E_ii
! 27-30: upper walk diagonal operator
! 31-34: lower walk diagonal operator

! Segment values according to ASTA.

! Vector descriptions:
! IC1(i) and IC2(i): each segment, i, is described by the pair of step vector (IC1(i),IC2(I)), where IC1(i) is the step vector of
! the bra CSF and iC2(i) is the step vector of the ket CSF.
!  ISVC(i): the index ISVC(i), tells which formula to use to compute the segment value of the associated segment
! ITVPT(i): denotes the class of the top two vertices, the upper boundary state.
! IBVPT(i): denotes the class of the bottom two vertices, the lower boundary state.
!           Classes: for the top vertices
!           0: a top walk segment, or a head segment
!           1: an intermediate segment or a tail segment with delta(b)=-1
!           2: an intermediate segment or a tail segment with delta(b)=+1
!           3: a tail walk segment
!           Classes: for the bottom vertices
!           0: a top walk segment
!           1: an intermediate segment or a head segment with delta(b)=-1
!           2: an intermediate segment or a head segment with delta(b)=+1
!           3: a tail segment or a tail walk segment
!
!           When segments are matched together there tail class, or an upper segments, must match the head class of the
!           lower segment. Matching upper and lower boundaries must be in the same state.
integer(kind=iwp), parameter :: nSegBase = 26, nSegWeight = 8, nSegTot = nSegBase+nSegWeight, nSeg = nSegBase

! Offsets for diagonal segments  (27:30) and (31:34)
integer(kind=iwp), parameter :: iSegWUpBeg = nSegBase+1
integer(kind=iwp), parameter :: iSegWUpEnd = nSegBase+4
integer(kind=iwp), parameter :: iSegWLoBeg = nSegBase+5
integer(kind=iwp), parameter :: iSegWLoEnd = nSegBase+8

! The segments of the triplet operator T_pq = a+_pa a_qa - a+_pb a_qb (ASTA,
! paper II), appended to the catalog (35:62). Three further classes of the
! vertex pairs above the loop head, where the two walks of T_pq may differ:
!           4: db = 0 (b /= 0), 5: db = -2, 6: db = +2 (db = b(right) -
!           b(left), the right/ket vertex of a class-5/6 pair is IVR(:,3/4))
! 35-38: head segments, db = 0 at the top (0u, 0d, u2, d2)
! 39-42: head segments, db = -2 (u2, 0d) and db = +2 (d2, 0u)
! 43-58: top segments, db = 0 (00, uu, dd, 22, ud, du), db = -2 (00, uu, dd,
!        22, ud), db = +2 (00, uu, dd, 22, du)
! 59-62: weight segments of T_pp (uu, dd; ud with db = -2, du with db = +2)
! Their values are those of ASTA_Head_T, ASTA_Top_T and ASTA_Weight_T (MKSEG;
! ISVC unused). The singlet code uses only the segments 1:nSeg.
integer(kind=iwp), parameter :: nSegTrip = 28, nSegCat = nSegTot+nSegTrip
integer(kind=iwp), parameter :: iSegTHeadBeg = nSegTot+1, iSegTHeadEnd = nSegTot+8, iSegTTopBeg = nSegTot+9, &
                                iSegTTopEnd = nSegTot+24, iSegTWBeg = nSegTot+25, iSegTWEnd = nSegCat

integer(kind=iwp), parameter :: IBVPT(nSegCat) = [0,0,0,0,1,1,2,2,1,1,2,1,1,2,2,1,2,2,3,3,3,3,3,3,3,3,0,0,0,0,3,3,3,3, &
                                                  1,2,2,1,1,1,2,2,4,4,4,4,6,5,5,5,5,5,4,6,6,6,6,4,3,3,3,3], &
                                IC1(nSegCat) = [0,1,2,3,0,2,0,1,0,1,1,2,3,0,1,2,2,3,1,3,2,3,0,1,2,3,0,1,2,3,0,1,2,3, &
                                                0,0,1,2,1,0,2,0,0,1,2,3,1,2,0,1,2,3,1,0,1,2,3,2,1,2,1,2], &
                                IC2(nSegCat) = [0,1,2,3,1,3,2,3,0,1,2,2,3,0,1,1,2,3,0,2,0,1,0,1,2,3,0,1,2,3,0,1,2,3, &
                                                1,2,3,3,3,2,3,1,0,1,2,3,2,1,0,1,2,3,2,0,1,2,3,1,1,2,2,1], &
                                ISVC(nSegCat) = [1,1,1,1,1,7,8,4,1,2,9,10,2,1,2,11,12,2,1,5,6,3,1,1,1,1,0,1,1,13,0,1,1,13, &
                                                 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0], &
                                ITVPT(nSegCat) = [0,0,0,0,0,0,0,0,1,1,1,1,1,2,2,2,2,2,1,1,2,2,3,3,3,3,0,0,0,0,3,3,3,3, &
                                                  4,4,4,4,5,5,6,6,4,4,4,4,4,4,5,5,5,5,5,6,6,6,6,6,4,4,5,6]

integer(kind=iwp), parameter :: TR_WALK = 2**0
integer(kind=iwp), parameter :: TR_OPEN = 2**1
integer(kind=iwp), parameter :: TR_MID = 2**2
integer(kind=iwp), parameter :: TR_CLOSE = 2**3
integer(kind=iwp), parameter :: TR_TAIL = 2**4
integer(kind=iwp), parameter :: TR_WEIGHT = 2**5

!#define _TEST_CSFDET_

! CSFG_nPack (cases per integer of the packed walks) comes from CSF_Graph

! SG_MxState: the number of states (SGS, CIS, EXS) and of groups
integer(kind=iwp), parameter :: SG_MxState = 6
type(SGStruct), target :: SGS(SG_MxState)
type(CIStruct) :: CIS(SG_MxState)
type(EXStruct), target :: EXS(SG_MxState)
logical(kind=iwp) :: State_is_used(SG_MxState) = .false.

! Groups of states in one graph (SG_Init_Group, SG_Free_Group): the heads
! (N, S) in use, the states of each head, the orbital space of the group,
! and its persistent midlevel and vertex order. A state of a group keeps
! its own copy of the graph (SGS) with its head IHead; when a head is added
! or freed, the graphs and walks of all states of the group are rebuilt, and
! the CSF order of a state does not change during its lifetime.
type SG_Group_T
  integer(kind=iwp) :: nHead = 0, nSym = 0, nLev = 0, nRsPrt = 0, MidLev = 0
  integer(kind=iwp) :: HeadEl(SG_MxState) = 0, HeadSpin(SG_MxState) = 0
  integer(kind=iwp) :: nRas(MxSym,MxGAS) = 0, nRasEl(MxGAS) = 0, nRasMx(MxGAS) = -1
  integer(kind=iwp) :: Level(MxLev) = 0, L2Act(MxLev) = 0, NSM(MxLev) = 0
  integer(kind=iwp), allocatable :: VOrd(:)
end type SG_Group_T
type(SG_Group_T) :: SGG(SG_MxState)
! SG_Grp: the group of each state (0: none); SG_Grp_El, SG_Grp_Spin: the
! electrons and multiplicity of each state of a group (its head)
integer(kind=iwp) :: SG_Grp(SG_MxState) = 0, SG_Grp_El(SG_MxState) = 0, SG_Grp_Spin(SG_MxState) = 0
! SG_Grp_Busy: SG_Free called by the group routines; SG_Grp_Full: the full
! tables (SG_Init) were built for the state
logical(kind=iwp) :: SG_Grp_Busy = .false., SG_Grp_Full(SG_MxState) = .false.

! Sanity checks of the SGUGA tables and coupling coefficients (CI
! development); set by the CI interface before the initialization.
logical(kind=iwp) :: SG_Checks = .false.
! Tags of CI vectors (SG_New_Tag): a caller that applies several E_pq to the
! same vector passes the same tag to SG_Epq_Psi, which may then reuse its
! intermediates; positive, a new one for every vector.
! SG_No_Reuse: the vector is used only once (no reuse, no fingerprints).
integer(kind=iwp) :: SG_Tag_Last = 0
integer(kind=iwp), parameter :: SG_No_Reuse = -1
! operator of the ASTA walk generation (ASTA_Gen): E_pq, the triplet T_pq,
! the doublet a~_p (annihilation; its adjoint with the bra walk fixed)
integer(kind=iwp), parameter :: ASTA_OpE = 0, ASTA_OpT = 1, ASTA_OpA = 2

! State and CSF symmetry of the single-CSF matrix elements (MatEl_Epq,
! MatEl_EpqErs, MatEl_H_Direct and their helpers), set by
! SG_Test_EpqErs_Ref and by SG_MatEl_Init.
integer(kind=iwp) :: ME_iState = 1, ME_LSM = 1
! Decode_ME: the last two decoded CSFs (symmetry, CSF, MV, ISYUP, IUP, IDWN)
! of CIS(ME_iState); reset by Reset_Decode_ME when ME_iState is (re)set.
integer(kind=iwp) :: ME_Dec(6,2) = 0, ME_DecNext = 1
! ME_Blk(:,k,ISYC): the nonempty (ISYUP,MV) CSF blocks of CIS(ME_iState)
! for CSF symmetry ISYC, (offset, ISYUP, MV), sorted by offset (ME_nBlk of
! them), for a binary search in Decode_ME.
integer(kind=iwp), allocatable :: ME_Blk(:,:,:), ME_nBlk(:)
! MatEl_H_Direct: occupation-only parts kept for the CSF pairs of one
! configuration pair, the diagonal part ME_HD (occupation ME_HD_Occ) and the
! single-excitation coefficient ME_HW (E_ab, ket occupation ME_HW_Occ);
! invalidated (Reset_MatEl_H) whenever the integrals may change.
integer(kind=iwp) :: ME_HW_ab(2) = 0
real(kind=wp) :: ME_HD = Zero, ME_HW = Zero
logical(kind=iwp) :: ME_HD_Valid = .false., ME_HW_Valid = .false.
integer(kind=iwp), allocatable :: ME_HD_Occ(:), ME_HW_Occ(:)
! Coup_Value, Path_Value: blocks up to this size are scanned, not searched
integer(kind=iwp), parameter :: nCoup_Lin = 16
! MatEl_EpqErs_OO: the partial sums over the upper and the lower half of the
! intermediate walks (OO_Half). They are coupling coefficients only (no
! integrals) and recur for many CSF pairs, so they are kept in a
! direct-mapped cache, valid as long as the graph of ME_iState: the key
! (bra walk, ket walk, packed levels/orientations/bands/symmetry/half/state,
! bra midvertex) in OO_Key, the sum in OO_Val; cleared by Reset_Decode_ME,
! freed by SG_Free. Empty slot: OO_Key(4,:) = 0. Only sums with a coupling
! block of more than OO_MinN transitions are kept (see OO_Half).
integer(kind=iwp), parameter :: nOO_Cache = 8192, OO_MaxLev = 127, OO_MaxState = 511, OO_MinN = 4
integer(kind=iwp), allocatable :: OO_Key(:,:)
real(kind=wp), allocatable :: OO_Val(:)

! The split-graph coupling tables of the triplet operator (TRP_Setup): the
! tuples (key, left/right half walk, their symmetries, right midvertex,
! value), the half-walk lookup and the work variables of TRP_Gen.
integer(kind=iwp) :: TRP_Cap = 0, TRP_Half = 0, TRP_iState = 0, TRP_MVL0 = 0, TRP_n = 0, TRP_Start = 0
integer(kind=iwp), allocatable :: TRP_IL(:), TRP_IR(:), TRP_Key(:), TRP_MVR(:), TRP_SL(:), TRP_SR(:), TRP_SYL(:), TRP_SYR(:)
real(kind=wp), allocatable :: TRP_V(:)
type(SG_HW_Dir) :: TRP_HW

! The split-graph tables of the doublet operator a~_p between the heads of
! the states DBL_iK (N electrons) and DBL_iB (N-1) of one group (DBL_Setup,
! SGUGA_Doublet): the half-walk directories of both states, and the tuples
! DBL_I(:,t) = (MVK, MVB, SYK, SYB, q, kind) with the half walks DBL_WK(t),
! DBL_WB(t) of ket and bra and the value DBL_V(t), sorted by DBL_I (the
! kind most significant). Kind 1: upper walks for q above the midlevel
! (identical lower walks, MVK = MVB); kind 2: lower walks for q at or below
! the midlevel; kind 3: upper walks from a pair of midvertices (all levels
! above q, q = 0). SYK, SYB: the symmetries of the half walks.
integer(kind=iwp) :: DBL_iB = 0, DBL_iK = 0, DBL_n = 0
integer(kind=iwp), allocatable :: DBL_I(:,:), DBL_WB(:), DBL_WK(:)
real(kind=wp), allocatable :: DBL_V(:)
type(SG_HW_Dir) :: DBL_HWB, DBL_HWK
! the work matrix of the products U C L^T (SG_ap_Psi)
real(kind=wp), allocatable :: DBL_T(:)

! ASTA (SG_Xpq_Psi): step vectors of all CSFs of state ASTA_iState
! (symmetry blocks at ASTA_Off), and per symmetry the packed step vectors
! sorted (ASTA_Key) with their CSF index (ASTA_Idx); see ASTA_Setup.
integer(kind=iwp) :: ASTA_iState = 0, ASTA_Off(8) = 0
integer(kind=iwp), allocatable :: ASTA_Idx(:), ASTA_Key(:), ASTA_Steps(:,:)

! A sigma routine H|Psi> of a split graph (module SGUGA_Sigma: sg_h_psi,
! sg_h_psi_ras), passed to SG_Test_EpqErs_Ref as the reference of its
! <I|H|J> check (SGUGA_Sigma uses this module, so SGUGA cannot use it).
abstract interface
  subroutine SG_HPsi_Proc(SGS,CIS,EXS,Psi,nCSFs,PsiSym,Sigma,TUVX_Tri,nTUVX_Tri,TU_Tri,nTU_Tri)
    import :: SGStruct, CIStruct, EXStruct, iwp, wp
    type(SGStruct), intent(in) :: SGS
    type(CIStruct), intent(in) :: CIS
    type(EXStruct), intent(inout) :: EXS
    integer(kind=iwp), intent(in) :: nCSFs, PsiSym, nTUVX_Tri, nTU_Tri
    real(kind=wp), intent(in) :: Psi(nCSFs), TUVX_Tri(nTUVX_Tri), TU_Tri(nTU_Tri)
    real(kind=wp), intent(out) :: Sigma(nCSFs)
  end subroutine SG_HPsi_Proc
end interface

public :: Allocate_CDCInfo, ASTA_Free, ASTA_Head, ASTA_Head_T, ASTA_Idx, ASTA_iState, ASTA_Key, ASTA_Mid, ASTA_Off, ASTA_OpA, &
          ASTA_OpE, ASTA_Open_D, ASTA_OpT, ASTA_Steps, ASTA_Tail, ASTA_Top_T, ASTA_Weight_T, Binomial, CIS, CIStruct, Coup_Value, &
          CSF_Occupation, DBL_Free, DBL_HWB, DBL_HWK, DBL_I, DBL_iB, DBL_iK, DBL_n, DBL_T, DBL_V, DBL_WB, DBL_WK, Decode_CSF, &
          Decode_ME, EXS, EXStruct, IBVPT, IC1, IC2, Index_Coup_Block, iSegTHeadBeg, iSegTHeadEnd, iSegTTopBeg, iSegTTopEnd, &
          iSegTWBeg, iSegTWEnd, ISVC, ITVPT, Keep_Occ, ME_HD, ME_HD_Occ, ME_HD_Valid, ME_HW, ME_HW_ab, ME_HW_Occ, ME_HW_Valid, &
          ME_iState, ME_LSM, Mk_Coup_Index, MK_FLAT_Epq, NCP_Max, nOO_Cache, nSeg, nSegCat, nSegTot, OO_Key, OO_MaxLev, &
          OO_MaxState, OO_MinN, OO_Val, Path_Value, Reset_Decode_ME, Reset_MatEl_H, SG_Box_Free, SG_Box_Gather, SG_Box_Setup, &
          SG_Box_Type, SG_Checks, SG_CSF_Occ, SG_CSF_StepVec, SG_Free, SG_Free_CDC, SG_Grp, SG_Grp_Busy, SG_Grp_El, SG_Grp_Full, &
          SG_Grp_Spin, SG_HPsi_Proc, SG_HW_Build, SG_HW_Dir, SG_HW_Find, SG_HW_Free, SG_HW_Key, SG_Init_Light, SG_Level_Ints, &
          SG_Level_Map, SG_Map_CSFs, SG_MxState, SG_New_Tag, SG_No_Reuse, SG_NUM, SG_PHASE, SGCnfList, SGG, Sgn, SGS, SGStruct, &
          Sort_Keys, State_is_used, StepVec, TR_CLOSE, TR_MID, TR_OPEN, TR_TAIL, TR_WALK, Tri_SG, TRP_Cap, TRP_Free, TRP_Half, &
          TRP_HW, TRP_IL, TRP_IR, TRP_iState, TRP_Key, TRP_MVL0, TRP_MVR, TRP_n, TRP_SL, TRP_SR, TRP_Start, TRP_SYL, TRP_SYR, &
          TRP_V, TRStruct, Walk_B

! Private extensions to mma interfaces

interface mma_allocate
  module procedure :: cdc_mma_allo_2D, cdc_mma_allo_2D_lim
end interface
interface mma_deallocate
  module procedure :: cdc_mma_free_2D
end interface

contains

!> Set up state iState: its graph and CSFs (nActEl electrons, multiplicity
!> iSpin). Several states in one graph: xHeadEl(h), xHeadSpin(h) (h =
!> 1..nHead) are the electrons and multiplicities of all heads of the graph,
!> xIHead the head of this state (nActEl = xHeadEl(xIHead), iSpin =
!> xHeadSpin(xIHead)). States set up with the same heads and orbitals share
!> the vertices, the midlevel and the lower walks (CSF_Graph). xMidLev > 0
!> fixes the midlevel, xVOrd gives the previous order of the vertices (both
!> for the graphs of a group, SG_Init_Group, rebuilt as heads come and go).
subroutine SG_Init_Light(iState,nSym,nActEl,iSpin,nRas,nRasEl,nRsPrt,xLevel,xL2Act,xNLEV,xNSM,Do_MkSGUGA,xnRasMx,xHeadEl, &
                         xHeadSpin,xIHead,xMidLev,xVOrd)

  integer(kind=iwp), intent(in) :: iState, nSym, nActEl, iSpin, nRsPrt, nRas(MxSym,nRsPrt), nRasEl(nRsPrt)
  integer(kind=iwp), optional, intent(in) :: xLevel(MxLev), xL2Act(MxLev), xNLEV, xNSM(MxLev), xnRasMx(nRsPrt), xHeadEl(:), &
                                             xHeadSpin(:), xIHead, xMidLev, xVOrd(:)
  logical(kind=iwp), optional, intent(in) :: Do_MkSGUGA
  integer(kind=iwp) :: iSym, nHead

  if (State_is_used(iState)) then
    write(u6,*) 'SG_Init_Light: State is already initiated'
    write(u6,*) 'iState: ',iState
    call abend()
  end if

  SGS(istate)%IFRAS = 0
  if (nRsPrt == 3) SGS(istate)%IFRAS = 1
  do iSym=1,nSym
    if (sum(nRas(iSym,1:nRsPrt)) /= 0) SGS(istate)%IFRAS = SGS(istate)%IFRAS+1
  end do
  SGS(istate)%nRasEL(1:nRsPrt) = nRasEl(1:nRsPrt)
  SGS(istate)%nRas(1:MxSym,1:nRsPrt) = nRas(1:MxSym,1:nRsPrt)
  SGS(istate)%nRsPrt = nRsPrt
  ! GAS: upper bounds on the electrons in the partitions 1..k
  SGS(istate)%nRasMx(:) = -1
  if (present(xnRasMx)) SGS(istate)%nRasMx(1:nRsPrt) = xnRasMx(1:nRsPrt)

  ! Make sure that we start from a clean slate.
  call SG_Free(istate)
  State_is_used(iState) = .true.

  if ((nSym < 1) .or. (nSym > 8)) then
    write(u6,*) ' SG_Init_Light: illegal nSym value:',nSym
    call Abend()
  end if
  if (iSpin < 1) then
    write(u6,*) ' SG_Init_Light: illegal iSpin value:',iSpin
    call Abend()
  end if
  if (nActEl < 0) then
    write(u6,*) ' SG_Init_Light: illegal nActEl value:',nActEl
    call Abend()
  end if

  SGS(istate)%nSym = nSym
  SGS(istate)%iSpin = iSpin
  SGS(istate)%nActEl = nActEl

  ! the heads of the graph
  if (present(xHeadEl) .neqv. (present(xHeadSpin) .and. present(xIHead))) then
    write(u6,*) ' SG_Init_Light: xHeadEl, xHeadSpin and xIHead go together'
    call Abend()
  end if
  if (present(xHeadEl)) then
    nHead = size(xHeadEl,kind=iwp)
    if ((size(xHeadSpin,kind=iwp) /= nHead) .or. (xIHead < 1) .or. (xIHead > nHead)) then
      write(u6,*) ' SG_Init_Light: illegal heads',nHead,size(xHeadSpin,kind=iwp),xIHead
      call Abend()
    end if
    if ((xHeadEl(xIHead) /= nActEl) .or. (xHeadSpin(xIHead) /= iSpin)) then
      write(u6,*) ' SG_Init_Light: the head of the state is not nActEl, iSpin'
      call Abend()
    end if
    SGS(istate)%nHead = nHead
    SGS(istate)%IHead = xIHead
    call mma_allocate(SGS(istate)%HeadEl,nHead,Label='SGS%HeadEl')
    call mma_allocate(SGS(istate)%HeadSpin,nHead,Label='SGS%HeadSpin')
    SGS(istate)%HeadEl(:) = xHeadEl(:)
    SGS(istate)%HeadSpin(:) = xHeadSpin(:)
  end if
  if (present(xMidLev)) SGS(istate)%MidLev_Fix = xMidLev
  if (present(xVOrd)) then
    call mma_allocate(SGS(istate)%VOrd,size(xVOrd,kind=iwp),Label='SGS%VOrd')
    SGS(istate)%VOrd(:) = xVOrd(:)
  end if

  if (present(xLevel)) SGS(istate)%Level(:) = xLevel(:)
  if (present(xL2Act)) SGS(istate)%L2Act(:) = xL2Act(:)
  ! Initiate if not already set externally.
  if (SGS(istate)%LEVEL(1) == 0) SGS(istate)%LEVEL(1:SGS(istate)%nLev) = [(iq,iq=1,SGS(istate)%nLev)]
  if (SGS(istate)%L2Act(1) == 0) SGS(istate)%L2Act(1:SGS(istate)%nLev) = [(iq,iq=1,SGS(istate)%nLev)]

  ! CREATE THE SYMMETRY INDEX VECTOR

  SGS(istate)%NLEV = xnLEV
  ! Allocate Level to Symmetry table ISm:
  call mma_allocate(SGS(istate)%ISM,SGS(istate)%nLev,Label='SGS%ISM')
  SGS(istate)%ISM(1:SGS(istate)%nLev) = xNSM(1:SGS(istate)%nLev)

  if (present(Do_MkSGUGA)) then
    if (Do_MkSGUGA) then
      call CSFG_Make(SGS(istate),CIS(istate))

    else
      SGS(istate)%iSpin = 0
      SGS(istate)%nActEl = 0

      ! INITIALIZE SPLIT-GRAPH GUGA DATA SETS:
      call mma_allocate(CIS(istate)%NCSF,SGS(istate)%nSym,Label='CIS%NCSF')
      CIS(istate)%NCSF(:) = 0
    end if
  else
    call CSFG_Make(SGS(istate),CIS(istate))
  end if

  if (NActEl == 0) CIS(istate)%NCSF(:) = 1

end subroutine SG_Init_Light

!> Free the CSF/determinant tables of a graph (CDCInfo, OC, SDREO; Mk_CDC,
!> Mk_SDREO_SGUGA), e.g. to build them again for another M_S
subroutine SG_Free_CDC(SGS)
  type(SGStruct), intent(inout) :: SGS
  integer(kind=iwp) :: iOpen, mult
  call mma_deallocate(SGS%OC,safe='*')
  if (allocated(SGS%CDCInfo)) then

    do iOpen=lbound(SGS%CDCInfo,1,kind=iwp),ubound(SGS%CDCInfo,1,kind=iwp)

      do mult=lbound(SGS%CDCInfo,2,kind=iwp),ubound(SGS%CDCInfo,2,kind=iwp)

        call mma_deallocate(SGS%CDCInfo(iOpen,mult)%nOpenOCP,safe='*')
        call mma_deallocate(SGS%CDCInfo(iOpen,mult)%nOCP,safe='*')
        call mma_deallocate(SGS%CDCInfo(iOpen,mult)%DOC,safe='*')
        call mma_deallocate(SGS%CDCInfo(iOpen,mult)%SOC,safe='*')
        call mma_deallocate(SGS%CDCInfo(iOpen,mult)%OCReverse,safe='*')
        call mma_deallocate(SGS%CDCInfo(iOpen,mult)%SOCSym,safe='*')
        call mma_deallocate(SGS%CDCInfo(iOpen,mult)%nOCSym,safe='*')
        call mma_deallocate(SGS%CDCInfo(iOpen,mult)%OCDOC,safe='*')
        call mma_deallocate(SGS%CDCInfo(iOpen,mult)%OCSOC,safe='*')

        call mma_deallocate(SGS%CDCInfo(iOpen,mult)%detspin,safe='*')
        call mma_deallocate(SGS%CDCInfo(iOpen,mult)%twos,safe='*')

        call mma_deallocate(SGS%CDCInfo(iOpen,mult)%cdc,safe='*')
        call mma_deallocate(SGS%CDCInfo(iOpen,mult)%dtoc,safe='*')
        call mma_deallocate(SGS%CDCInfo(iOpen,mult)%pair,safe='*')

      end do

    end do

    call mma_deallocate(SGS%CDCInfo)

  end if

  if (allocated(SGS%SDREO)) call Deallocate_DT(SGS%SDREO)
  call mma_deallocate(SGS%Det_nDet,safe='*')
  SGS%Det_MS2 = -1
end subroutine SG_Free_CDC

subroutine SG_Free(iState)
! PURPOSE: FREE THE SGUGA TABLES

# ifdef _CUDA_BLAS_
  use, intrinsic :: iso_c_binding, only: c_int64_t
  use SGUGA_CUDA_Interface, only: sguga_cuda_release
# endif

  integer(kind=iwp), intent(in) :: iState
  integer(kind=iwp) :: iSym

  if (.not. State_is_used(iState)) return
  if ((SG_Grp(iState) /= 0) .and. (.not. SG_Grp_Busy)) then
    write(u6,*) 'SG_Free: state',iState,' belongs to a group of states; use SG_Free_Group'
    call Abend()
  end if
  if (ASTA_iState == iState) call ASTA_Free()
  if (TRP_iState == iState) call TRP_Free()
  if ((DBL_iK == iState) .or. (DBL_iB == iState)) call DBL_Free()

  call mma_deallocate(SGS(iState)%ISM,safe='*')
  call mma_deallocate(SGS(iState)%DRT0,safe='*')
  call mma_deallocate(SGS(iState)%DOWN0,safe='*')
  call mma_deallocate(SGS(iState)%DRT,safe='*')
  call mma_deallocate(SGS(iState)%DOWN,safe='*')
  call mma_deallocate(SGS(iState)%UP,safe='*')
  call mma_deallocate(SGS(iState)%MAW,safe='*')
  call mma_deallocate(SGS(iState)%LTV,safe='*')
  call mma_deallocate(SGS(iState)%DAW,safe='*')
  call mma_deallocate(SGS(iState)%RAW,safe='*')
  call mma_deallocate(SGS(iState)%Ver,safe='*')
  call mma_deallocate(SGS(iState)%HeadEl,safe='*')
  call mma_deallocate(SGS(iState)%HeadSpin,safe='*')
  call mma_deallocate(SGS(iState)%VOrd,safe='*')
  call mma_deallocate(SGS(iState)%VKey,safe='*')
  SGS(iState)%nHead = 1
  SGS(iState)%IHead = 1
  SGS(iState)%MidLev_Fix = 0

  call SG_Free_CDC(SGS(iState))

  nullify(SGS(iState)%DRTP,SGS(iState)%DOWNP)

  call mma_deallocate(CIS(iState)%NOW,safe='*')
  call mma_deallocate(CIS(iState)%IOW,safe='*')
  call mma_deallocate(CIS(iState)%NCSF,safe='*')
  call mma_deallocate(CIS(iState)%NOCSF,safe='*')
  call mma_deallocate(CIS(iState)%IOCSF,safe='*')
  call mma_deallocate(ME_Blk,safe='*')
  call mma_deallocate(ME_nBlk,safe='*')
  call mma_deallocate(ME_HD_Occ,safe='*')
  call mma_deallocate(ME_HW_Occ,safe='*')
  call mma_deallocate(OO_Key,safe='*')
  call mma_deallocate(OO_Val,safe='*')
  call Reset_MatEl_H()
  call mma_deallocate(CIS(iState)%ICase,safe='*')
  call mma_deallocate(CIS(iState)%VSGM,safe='*')
  call mma_deallocate(CIS(iState)%IVR,safe='*')
  call mma_deallocate(CIS(iState)%ISGM,safe='*')

# ifdef _CUDA_BLAS_
  if (EXS(iState)%GPU_Id /= 0) call sguga_cuda_release(int(EXS(iState)%GPU_Id,kind=c_int64_t))
# endif
  EXS(iState)%GPU_Id = 0
  call mma_deallocate(EXS(iState)%NOCP,safe='*')
  call mma_deallocate(EXS(iState)%IOCP,safe='*')
  call mma_deallocate(EXS(iState)%ICoup,safe='*')
  call mma_deallocate(EXS(iState)%IOrd,safe='*')
  call mma_deallocate(EXS(iState)%VTab,safe='*')
  call mma_deallocate(EXS(iState)%SGTMP,safe='*')
  EXS(iState)%Save_Valid = .false.
  call mma_deallocate(EXS(iState)%MVL,safe='*')
  call mma_deallocate(EXS(iState)%MVR,safe='*')
  call mma_deallocate(EXS(iState)%USGN,safe='*')
  call mma_deallocate(EXS(iState)%LSGN,safe='*')
  EXS(iState)%Num_Sym = 0
  call mma_deallocate(EXS(iState)%I1list,safe='*')
  call mma_deallocate(EXS(iState)%I2list,safe='*')
  call mma_deallocate(EXS(iState)%Xlist,safe='*')
  do iSym=1,size(EXS(iState)%Cnf_Keep,kind=iwp)
    call SG_Free_Cnf_List(EXS(iState)%Cnf_Keep(iSym))
  end do

  State_is_used(iState) = .false.

end subroutine SG_Free

!> Frees a kept configuration list (SG_Cnf_List).
subroutine SG_Free_Cnf_List(Cnf)
  type(SGCnfList), intent(inout) :: Cnf
  call mma_deallocate(Cnf%iOff,safe='*')
  call mma_deallocate(Cnf%iCSF,safe='*')
  call mma_deallocate(Cnf%Key,safe='*')
  Cnf%nCnf = 0
end subroutine SG_Free_Cnf_List

!> A new tag for a CI vector (see SG_Epq_Psi, CI_Tag).
function SG_New_Tag() result(iTag)
  integer(kind=iwp) :: iTag
  SG_Tag_Last = SG_Tag_Last+1
  if (SG_Tag_Last >= huge(SG_Tag_Last)) SG_Tag_Last = 1
  iTag = SG_Tag_Last
end function SG_New_Tag

!> The binomial coefficient (n over k), the number of k-subsets of n
!> elements (as binom_coef of Faroald's second_quantization; SGUGA keeps its
!> own copy).
function binomial(k,n) result(b)
  integer(kind=iwp) :: b
  integer(kind=iwp), intent(in) :: k, n
  integer(kind=iwp) :: i
  ! exactly as binom_coef: 0 for k > n, 1 for k <= 0
  b = 0
  if (k > n) return
  b = 1
  if (k <= 0) return
  do i=1,min(k,n-k)
    b = (b*(n-min(k,n-k)+i))/i
  end do
end function binomial

function SG_NUM(SGS,EXS,IWALK)
! PURPOSE: FOR ANY GIVEN WALK (STEP VECTOR) COMPUTE THE
!          LEXICAL NUMBER IN THE SPLIT GUGA REPRESENTATION

  integer(kind=iwp) :: SG_NUM
  type(SGStruct), intent(in) :: SGS
  type(EXStruct), intent(in) :: EXS
  integer(kind=iwp), intent(in) :: IWALK(SGS%nLev)
  integer(kind=iwp) :: IC, ICASE, ICONF, IDAWSUM, IRAWSUM, IUW, LEV, LV, MIDV

  ! FIND THE MIDVERTEX AND THE COMBINED WALK SYMMETRY

  MIDV = SGS%IHead
  do LEV=SGS%nLev,(SGS%MidLev+1),-1
    ICASE = IWALK(LEV)
    MIDV = SGS%DOWN(MIDV,ICASE)
  end do
  MIDV = MIDV-SGS%MVSta+1

  ! FIND REVERSE ARC WEIGHT FOR THE UPPER WALK

  IRAWSUM = 1
  LV = SGS%IHead
  do LEV=SGS%nLev,(SGS%MidLev+1),-1
    IC = IWALK(LEV)
    LV = SGS%DOWN(LV,IC)
    IRAWSUM = IRAWSUM+SGS%RAW(LV,IC)
  end do
  IUW = EXS%USGN(IRAWSUM,MIDV)

  ! FIND DIRECT ARC WEIGHT FOR THE LOWER WALK

  IDAWSUM = 1
  LV = SGS%nVert
  do LEV=1,SGS%MidLev
    IC = IWALK(LEV)
    LV = SGS%UP(LV,IC)
    IDAWSUM = IDAWSUM+SGS%DAW(LV,IC)
  end do
  ICONF = EXS%LSGN(IDAWSUM,MIDV)

  ! COMPUTE LEXICAL ORDERING NUMBER

  SG_NUM = IUW+ICONF

end function SG_NUM

function SG_PHASE(SGS,IWALK)
! PURPOSE: THE SYMMETRIC GROUP APPROACH AND THE UNITARY GROUP
!          APPROACH DIFFER IN THE PHASE CONVENTION. FIND THE
!          PHASE FACTOR RELATING THE CSFS IN EITHER BASIS.

  integer(kind=iwp) :: SG_PHASE
  type(SGStruct), intent(in) :: SGS
  integer(kind=iwp), intent(in) :: IWALK(SGS%NLEV)
  integer(kind=iwp) :: ICASE, ISGN, IVERT, LEV

  ! FIND THE MIDVERTEX AND THE COMBINED WALK SYMMETRY

  SG_PHASE = 1
  IVERT = SGS%NVERT
  do LEV=1,SGS%NLEV
    ICASE = IWALK(LEV)
    IVERT = SGS%UP(IVERT,ICASE)
    select case (iCase)
      case (2,3)
        ISGN = (-1)**SGS%DRT(IVERT,4)
      case default
        ISGN = 1
    end select
    SG_PHASE = SG_PHASE*ISGN
  end do

end function SG_PHASE

!> Decode_CSF for CIS(ME_iState), remembering the last two CSFs (least
!> recently used slot replaced): the matrix-element routines decode the same
!> bra and ket for every operator string of a matrix element. A new CSF is
!> located by a binary search over the sorted block offsets ME_Blk.
subroutine Decode_ME(ISYCI,iCSF,MV,ISYUP,IUP,IDWN)

  integer(kind=iwp), intent(in) :: ISYCI, iCSF
  integer(kind=iwp), intent(out) :: MV, ISYUP, IUP, IDWN
  integer(kind=iwp) :: iHi, iLo, ILOC, iMid, k, NUP

  do k=1,2
    if ((ME_Dec(1,k) == ISYCI) .and. (ME_Dec(2,k) == iCSF)) then
      MV = ME_Dec(3,k)
      ISYUP = ME_Dec(4,k)
      IUP = ME_Dec(5,k)
      IDWN = ME_Dec(6,k)
      ME_DecNext = 3-k
      return
    end if
  end do
  if (.not. allocated(ME_Blk)) call Reset_Decode_ME()
  ! last block with offset < iCSF
  iLo = 1
  iHi = ME_nBlk(ISYCI)
  if (iHi < 1) call Abend()
  do while (iLo < iHi)
    iMid = (iLo+iHi+1)/2
    if (ME_Blk(1,iMid,ISYCI) < iCSF) then
      iLo = iMid
    else
      iHi = iMid-1
    end if
  end do
  ISYUP = ME_Blk(2,iLo,ISYCI)
  MV = ME_Blk(3,iLo,ISYCI)
  ILOC = iCSF-ME_Blk(1,iLo,ISYCI)
  if ((ILOC < 1) .or. (ILOC > CIS(ME_iState)%NOCSF(ISYUP,MV,ISYCI))) call Abend()
  NUP = CIS(ME_iState)%NOW(1,ISYUP,MV)
  IDWN = (ILOC-1)/NUP+1
  IUP = ILOC-(IDWN-1)*NUP
  k = ME_DecNext
  ME_Dec(:,k) = [ISYCI,iCSF,MV,ISYUP,IUP,IDWN]
  ME_DecNext = 3-k

end subroutine Decode_ME

!> Forget the decoded CSFs and rebuild ME_Blk for CIS(ME_iState).
subroutine Reset_Decode_ME()

  integer(kind=iwp) :: ISYC, ISYU, k, MV, n, nMV, nSy, Tmp(3)

  ME_Dec(:,:) = 0
  ME_DecNext = 1
  call Reset_MatEl_H()
  if (allocated(OO_Key)) OO_Key(4,:) = 0
  call mma_deallocate(ME_Blk,safe='*')
  call mma_deallocate(ME_nBlk,safe='*')
  if (.not. allocated(CIS(ME_iState)%NOCSF)) return
  nSy = size(CIS(ME_iState)%NOCSF,1,kind=iwp)
  nMV = CIS(ME_iState)%nMidV
  call mma_allocate(ME_Blk,3,max(1,nSy*nMV),size(CIS(ME_iState)%NOCSF,3,kind=iwp),Label='ME_Blk')
  call mma_allocate(ME_nBlk,size(CIS(ME_iState)%NOCSF,3,kind=iwp),Label='ME_nBlk')
  do ISYC=1,size(CIS(ME_iState)%NOCSF,3,kind=iwp)
    n = 0
    do MV=1,nMV
      do ISYU=1,nSy
        if (CIS(ME_iState)%NOCSF(ISYU,MV,ISYC) <= 0) cycle
        n = n+1
        ME_Blk(:,n,ISYC) = [CIS(ME_iState)%IOCSF(ISYU,MV,ISYC),ISYU,MV]
        ! insertion sort by offset
        k = n
        do while (k > 1)
          if (ME_Blk(1,k-1,ISYC) <= ME_Blk(1,k,ISYC)) exit
          Tmp(:) = ME_Blk(:,k,ISYC)
          ME_Blk(:,k,ISYC) = ME_Blk(:,k-1,ISYC)
          ME_Blk(:,k-1,ISYC) = Tmp(:)
          k = k-1
        end do
      end do
    end do
    ME_nBlk(ISYC) = n
  end do

end subroutine Reset_Decode_ME

!> Invalidate the occupation-only parts kept by MatEl_H_Direct.
subroutine Reset_MatEl_H()
  ME_HD_Valid = .false.
  ME_HW_Valid = .false.
end subroutine Reset_MatEl_H

subroutine Keep_Occ(Kept,Occ,nL)
  integer(kind=iwp), allocatable, intent(inout) :: Kept(:)
  integer(kind=iwp), intent(in) :: Occ(:), nL
  if (allocated(Kept)) then
    if (size(Kept,kind=iwp) < nL) call mma_deallocate(Kept)
  end if
  if (.not. allocated(Kept)) call mma_allocate(Kept,nL,Label='ME_H_Occ')
  Kept(1:nL) = Occ(1:nL)
end subroutine Keep_Occ

subroutine Decode_CSF(CIS,ISYCI,iCSF,MV,ISYUP,IUP,IDWN)

  type(CIStruct), intent(in) :: CIS
  integer(kind=iwp), intent(in) :: ISYCI, iCSF
  integer(kind=iwp), intent(out) :: MV, ISYUP, IUP, IDWN
  integer(kind=iwp) :: ILOC, IOFF, NCI, NUP

  do MV=1,CIS%nMidV

    do ISYUP=1,size(CIS%NOCSF,1,kind=iwp)

      IOFF = CIS%IOCSF(ISYUP,MV,ISYCI)
      NCI = CIS%NOCSF(ISYUP,MV,ISYCI)

      ! CSF iCSF lies in this (MV,ISYUP) block
      if ((NCI > 0) .and. (iCSF > IOFF) .and. (iCSF <= IOFF+NCI)) then

        ILOC = iCSF-IOFF

        NUP = CIS%NOW(1,ISYUP,MV)

        IDWN = (ILOC-1)/NUP+1
        IUP = ILOC-(IDWN-1)*NUP

        return

      end if

    end do

  end do

  write(u6,*) 'Decode_CSF failed'
  write(u6,*) 'iCSF=',iCSF
  call Abend()

end subroutine Decode_CSF

subroutine MK_FLAT_Epq(SGS)
  type(SGStruct), intent(inout) :: SGS
  integer(kind=iwp) :: iSym, p, q

  ! The purpose of this routine is to remove all the logic from sg_Epq_Psi.
  ! We note that there are two modes in which the routine is used:
  ! 1) it generates all entities, and
  ! 2) it reuse some of the sigma vectors.
  ! This results in two different sequences of calls, due to different logic.
  ! We have to set up flat tables corresponding to both of these cases.
  ! ToDo: Develop this further.
  return
  do iSym=1,SGS%nSym
    do p=1,SGS%nLev
      do q=1,SGS%nLev

      end do
    end do
  end do

end subroutine MK_FLAT_Epq

! PURPOSE: A SPIN-COUPLED CSF IS SPECIFIED BY NCL CLOSED SHELL
!          AND NOP OPEN SHELL AND OCCUPATION VECTORS ICL AND IOP,
!          RESPECTIVELY. THE SPIN COUPLING IS STORED IN THE
!          VECTOR ISPIN. TRANSLATE THESE DATA INTO THE
!          CORRESPONDING STEP VECTOR.
subroutine STEPVEC(ICL,IOP,NCL,NOP,ISPIN,NORB,IWALK)

  integer(kind=iwp), intent(in) :: NCL, ICL(NCL), NOP, IOP(NOP), ISPIN(NOP), NORB
  integer(kind=iwp), intent(out) :: IWALK(NORB)
  integer(kind=iwp) :: iClosed, iOpen

  !  Start from an empty occupation pattern

  IWALK(:) = 0

  !  Mark doubly occupied orbitals

  do iClosed=1,NCL
    IWALK(ICL(iClosed)) = 3
  end do

  !  Mark singly occupied orbitals

  do iOpen=1,NOP
    if (ISPIN(iOpen) == 1) then
      IWALK(IOP(iOpen)) = 1
    else
      IWALK(IOP(iOpen)) = 2
    end if
  end do

end subroutine STEPVEC

! iTri of Index_functions, here in the module so that the compiler can
! inline it in the integral lookups of MatEl_H_Direct.
pure function Tri_SG(i,j) result(ij)

  integer(kind=iwp) :: ij
  integer(kind=iwp), intent(in) :: i, j

  ij = iTri(i,j)

end function Tri_SG

! Orbital occupations of CSF I of symmetry ISY, unpacked from its step
! vector: the upper and lower walks are stored in CIS%ICase, 2 bits per
! level (step d = 0,1,2,3 gives occupation 0,1,1,2), CSFG_nPack levels per
! integer. Same layout as read in the diagonal case of MatEl_Epq.

subroutine CSF_Occupation(ISY,I,OccVec)
  integer(kind=iwp), intent(in) :: ISY, I
  integer(kind=iwp), intent(out) :: OccVec(:)
  integer(kind=iwp) :: IC, ICS, IDN, iLev, IOW0, IPSHFT, ISYD, ISYU, IUP, MV
  call Decode_ME(ISY,I,MV,ISYU,IUP,IDN)
  ISYD = Mul(ISY,ISYU)
  do iLev=1,SGS(ME_iState)%nLev
    if (iLev > SGS(ME_iState)%MidLev) then
      IOW0 = CIS(ME_iState)%IOW(1,ISYU,MV)
      IPSHFT = 2*(iLev-1-SGS(ME_iState)%MidLev)
      IC = CIS(ME_iState)%ICase(1+IOW0-CIS(ME_iState)%nIpWlk+IPSHFT/(2*CSFG_nPack)+IUP*CIS(ME_iState)%nIpWlk)
    else
      IOW0 = CIS(ME_iState)%IOW(2,ISYD,MV)
      IPSHFT = 2*(iLev-1)
      IC = CIS(ME_iState)%ICase(1+IOW0-CIS(ME_iState)%nIpWlk+IPSHFT/(2*CSFG_nPack)+IDN*CIS(ME_iState)%nIpWlk)
    end if
    IPSHFT = mod(IPSHFT,2*CSFG_nPack)
    ICS = mod(IC/2**IPSHFT,4)
    OccVec(iLev) = (1+ICS)/2
  end do
end subroutine CSF_Occupation

!***********************************************************************
! Matrix elements of the singlet E_pq and of the triplet operator
! T_pq = a+_pa a_qa - a+_pb a_qb (sqrt(2) T^{1,0}_pq, M = 0) between
! two CSFs of the same graph, as products of ASTA segment values (the
! algebraic spin-tensor approach: Fdez. Galvan, Rooein, Lindh, papers I
! and II). Steps 0,1,2,3 = 0,u,d,2, level 1 at the graph tail; b = 2S at
! the top of a level. As in the papers, U is the bra and T the ket of a
! raising operator (p < q: tail at p, head at q); every segment value
! refers to the b of the top vertex of the ket walk, and db = bT - bU is
! taken at the top of the segment. A lowering operator is the transpose,
! <I|X_pq|J> = <J|X_qp|I>. Above the loop head the walks of E_pq coincide;
! those of T_pq may differ by db = 0 (b /= 0), -2 or +2 (top segments).
!***********************************************************************

!> Step vector of CSF I of symmetry ISY (0,1,2,3 = 0,u,d,2 per level,
!> level 1 at the graph tail), from the packed upper and lower walks.
subroutine SG_CSF_StepVec(SGS,CIS,ISY,I,Step)
  type(SGStruct), intent(in) :: SGS
  type(CIStruct), intent(in) :: CIS
  integer(kind=iwp), intent(in) :: ISY, I
  integer(kind=iwp), intent(out) :: Step(SGS%nLev)
  integer(kind=iwp) :: IC, IDN, iLev, IOW0, IPSHFT, ISYD, ISYU, IUP, MV
  call Decode_CSF(CIS,ISY,I,MV,ISYU,IUP,IDN)
  ISYD = Mul(ISY,ISYU)
  do iLev=1,SGS%nLev
    if (iLev > SGS%MidLev) then
      IOW0 = CIS%IOW(1,ISYU,MV)
      IPSHFT = 2*(iLev-1-SGS%MidLev)
      IC = CIS%ICase(1+IOW0-CIS%nIpWlk+IPSHFT/(2*CSFG_nPack)+IUP*CIS%nIpWlk)
    else
      IOW0 = CIS%IOW(2,ISYD,MV)
      IPSHFT = 2*(iLev-1)
      IC = CIS%ICase(1+IOW0-CIS%nIpWlk+IPSHFT/(2*CSFG_nPack)+IDN*CIS%nIpWlk)
    end if
    IPSHFT = mod(IPSHFT,2*CSFG_nPack)
    Step(iLev) = mod(IC/2**IPSHFT,4)
  end do
end subroutine SG_CSF_StepVec

!> Map(I) = the index in state iB of the CSF I (symmetry ISY) of state iA,
!> identified by its step vector, or 0 if state iB does not hold it. The
!> two states must have the same levels (e.g. a GAS space and its relaxed
!> space, which contains it).
subroutine SG_Map_CSFs(iA,iB,ISY,nA,Map)
  integer(kind=iwp), intent(in) :: iA, iB, ISY, nA
  integer(kind=iwp), intent(out) :: Map(nA)
  integer(kind=iwp) :: c, hi, I, lo, md, nB, nL, nW
  integer(kind=iwp), allocatable :: KA(:), KB(:,:), Ord(:), Step(:)
  integer(kind=iwp), parameter :: nPerWord = (bit_size(1_iwp)-2)/2

  nL = SGS(iA)%nLev
  if (SGS(iB)%nLev /= nL) then
    write(u6,*) 'SG_Map_CSFs: the states have different levels',nL,SGS(iB)%nLev
    call Abend()
  end if
  if (.not. allocated(CIS(iA)%ICase)) call CSFG_MkCOT(SGS(iA),CIS(iA))
  if (.not. allocated(CIS(iB)%ICase)) call CSFG_MkCOT(SGS(iB),CIS(iB))
  ! the same levels: by half walks (the same midlevel block by block,
  ! another one CSF by CSF; the step vector must fit one word)
  if (SGS(iB)%MidLev == SGS(iA)%MidLev) then
    call Map_CSFs_HW(iA,iB,ISY,nA,Map)
    return
  else if (nL <= nPerWord) then
    call Map_CSFs_Split(iA,iB,ISY,nA,Map)
    return
  end if
  nW = max(1,(nL+nPerWord-1)/nPerWord)
  nB = CIS(iB)%NCSF(ISY)
  call mma_allocate(Step,max(1,nL),Label='Map_Step')
  call mma_allocate(KB,nW,max(1,nB),Label='Map_KB')
  call mma_allocate(KA,nW,Label='Map_KA')
  call mma_allocate(Ord,max(1,nB),Label='Map_Ord')
  do I=1,nB
    call SG_CSF_StepVec(SGS(iB),CIS(iB),ISY,I,Step)
    call Map_Pack_Step(nL,nPerWord,Step,nW,KB(:,I))
  end do
  call Sort_Keys(KB,nW,nB,Ord)
  do I=1,nA
    call SG_CSF_StepVec(SGS(iA),CIS(iA),ISY,I,Step)
    call Map_Pack_Step(nL,nPerWord,Step,nW,KA)
    Map(I) = 0
    lo = 1
    hi = nB
    do while (lo <= hi)
      md = (lo+hi)/2
      c = Map_Cmp_Key(nW,KA,KB(:,Ord(md)))
      if (c == 0) then
        Map(I) = Ord(md)
        exit
      else if (c < 0) then
        hi = md-1
      else
        lo = md+1
      end if
    end do
  end do
  call mma_deallocate(Ord)
  call mma_deallocate(KA)
  call mma_deallocate(KB)
  call mma_deallocate(Step)

end subroutine SG_Map_CSFs

!> The box (SG_Box_Type) of the CSFs of symmetry ISY of state iState with
!> MnB(k) <= N(LevB(k)) <= MxB(k), k = 1..nB, where N(L) is the number of
!> electrons in the levels 1..L.
subroutine SG_Box_Setup(iState,ISY,nB,LevB,MnB,MxB,Box)
  integer(kind=iwp), intent(in) :: iState, ISY, nB, LevB(nB), MnB(nB), MxB(nB)
  type(SG_Box_Type), intent(inout) :: Box
  integer(kind=iwp) :: iW, MV, nBMax, nD, nDn, nU, nUp, SD, SU
  call SG_Box_Free(Box)
  if (.not. allocated(CIS(iState)%ICase)) call CSFG_MkCOT(SGS(iState),CIS(iState))
  nBMax = CIS(iState)%nMidV*SGS(iState)%nSym
  call mma_allocate(Box%Blk,6,max(1,nBMax),Label='Box%Blk')
  call mma_allocate(Box%IUp,max(1,sum(CIS(iState)%NOW(1,:,:))),Label='Box%IUp')
  call mma_allocate(Box%IDn,max(1,sum(CIS(iState)%NOW(2,:,:))),Label='Box%IDn')
  nUp = 0
  nDn = 0
  do MV=1,CIS(iState)%nMidV
    do SU=1,SGS(iState)%nSym
      SD = Mul(SU,ISY)
      if (CIS(iState)%NOCSF(SU,MV,ISY) == 0) cycle
      nU = 0
      do iW=1,CIS(iState)%NOW(1,SU,MV)
        if (.not. In_Box(1,SU,iW)) cycle
        nU = nU+1
        Box%IUp(nUp+nU) = iW
      end do
      if (nU == 0) cycle
      nD = 0
      do iW=1,CIS(iState)%NOW(2,SD,MV)
        if (.not. In_Box(2,SD,iW)) cycle
        nD = nD+1
        Box%IDn(nDn+nD) = iW
      end do
      if (nD == 0) cycle
      Box%nBlk = Box%nBlk+1
      Box%Blk(:,Box%nBlk) = [CIS(iState)%IOCSF(SU,MV,ISY),CIS(iState)%NOW(1,SU,MV),nU,nUp,nD,nDn]
      Box%nCSF = Box%nCSF+nU*nD
      nUp = nUp+nU
      nDn = nDn+nD
    end do
  end do

  contains

  !> Are the counts of half walk iWlk (iHalf = 1: upper, 2: lower; symmetry
  !> iSW, midvertex MV) within the bounds?
  function In_Box(iHalf,iSW,iWlk)
    logical(kind=iwp) :: In_Box
    integer(kind=iwp), intent(in) :: iHalf, iSW, iWlk
    integer(kind=iwp) :: iLev, iPack, iPos, k, L1, L2, N
    In_Box = .false.
    ! the levels L1+1..L2 of the half walk, N electrons up to the level L1
    if (iHalf == 1) then
      L1 = SGS(iState)%MidLev
      L2 = SGS(iState)%nLev
      N = SGS(iState)%DRT(SGS(iState)%MVSta+MV-1,CSFG_NTab)
    else
      L1 = 0
      L2 = SGS(iState)%MidLev
      N = 0
      do k=1,nB
        if ((LevB(k) == 0) .and. ((MnB(k) > 0) .or. (MxB(k) < 0))) return
      end do
    end if
    iPos = CIS(iState)%IOW(iHalf,iSW,MV)+(iWlk-1)*CIS(iState)%nIpWlk
    do iLev=L1+1,L2
      iPack = CIS(iState)%ICase(iPos+1+(iLev-L1-1)/CSFG_nPack)
      N = N+(1+mod(iPack/4**mod(iLev-L1-1,CSFG_nPack),4))/2
      do k=1,nB
        if ((LevB(k) == iLev) .and. ((N < MnB(k)) .or. (N > MxB(k)))) return
      end do
    end do
    In_Box = .true.
  end function In_Box

end subroutine SG_Box_Setup

!> XB = the components of the CI vector X in the box.
subroutine SG_Box_Gather(Box,X,XB)
  type(SG_Box_Type), intent(in) :: Box
  real(kind=wp), intent(in) :: X(*)
  real(kind=wp), intent(_OUT_) :: XB(*)
  integer(kind=iwp) :: iBlk, iD, iOffD, iOffU, iU, iX, n, nU
  n = 0
  do iBlk=1,Box%nBlk
    nU = Box%Blk(3,iBlk)
    iOffU = Box%Blk(4,iBlk)
    iOffD = Box%Blk(6,iBlk)
    do iD=1,Box%Blk(5,iBlk)
      iX = Box%Blk(1,iBlk)+(Box%IDn(iOffD+iD)-1)*Box%Blk(2,iBlk)
      do iU=1,nU
        XB(n+iU) = X(iX+Box%IUp(iOffU+iU))
      end do
      n = n+nU
    end do
  end do
end subroutine SG_Box_Gather

!> Free a box (also one that was never set up).
subroutine SG_Box_Free(Box)
  type(SG_Box_Type), intent(inout) :: Box
  Box%nCSF = 0
  Box%nBlk = 0
  call mma_deallocate(Box%Blk,safe='*')
  call mma_deallocate(Box%IUp,safe='*')
  call mma_deallocate(Box%IDn,safe='*')
end subroutine SG_Box_Free

!> SG_Map_CSFs for two states with the same levels and midlevel: a CSF is a
!> pair of half walks at a midvertex, so the midvertices are mapped by
!> (N, b), the half walks of state iA by their packed steps in the half-walk
!> directory of state iB, and the CSFs block by block.
subroutine Map_CSFs_HW(iA,iB,ISY,nA,Map)
  integer(kind=iwp), intent(in) :: iA, iB, ISY, nA
  integer(kind=iwp), intent(out) :: Map(nA)
  integer(kind=iwp) :: iDB, IDw, iHalf, iOffD, iOffU, iUB, IUw, MV, MVB, nDA, nUA, nUB, offA, offB, SD, SU, SUB, v, vB
  type(SG_HW_Dir) :: DirB
  type(SG_Int_Arr) :: WMap(2,MxSym)
  integer(kind=iwp), allocatable :: MVMap(:)
  Map(:) = 0
  ! the midvertices of iA in iB, by (N, b)
  call mma_allocate(MVMap,CIS(iA)%nMidV,Label='Map_MV')
  MVMap(:) = 0
  do MV=1,CIS(iA)%nMidV
    v = SGS(iA)%MVSta+MV-1
    do vB=SGS(iB)%MVSta,SGS(iB)%MVEnd
      if ((SGS(iB)%DRT(vB,CSFG_NTab) == SGS(iA)%DRT(v,CSFG_NTab)) .and. (SGS(iB)%DRT(vB,CSFG_BTab) == SGS(iA)%DRT(v,CSFG_BTab))) &
        MVMap(MV) = vB-SGS(iB)%MVSta+1
    end do
  end do
  ! the half walks of iA in iB: WMap(iHalf,ISY)%A(IOW-like position) = index
  ! in iB (0: none; the symmetry of a half walk is that of its steps)
  call SG_HW_Build(iB,DirB)
  do iHalf=1,2
    do SU=1,SGS(iA)%nSym
      call mma_allocate(WMap(iHalf,SU)%A,max(1,sum(CIS(iA)%NOW(iHalf,SU,:))),Label='Map_W')
      WMap(iHalf,SU)%A(:) = 0
      v = 0
      do MV=1,CIS(iA)%nMidV
        do IUw=1,CIS(iA)%NOW(iHalf,SU,MV)
          v = v+1
          if (MVMap(MV) == 0) cycle
          call SG_HW_Find(DirB,iHalf,MVMap(MV),SG_HW_Key(iA,iHalf,SU,MV,IUw),SUB,iUB)
          if (SUB == SU) WMap(iHalf,SU)%A(v) = iUB
        end do
      end do
    end do
  end do
  call SG_HW_Free(DirB)
  ! the CSFs block by block: upper walk fastest
  do SU=1,SGS(iA)%nSym
    SD = Mul(SU,ISY)
    nUB = 0
    ! iOffU, iOffD: the half walks of the midvertices before MV (running
    ! sums; a sum() over NOW(:,:,1:MV-1) here crashes nvfortran -O2)
    iOffU = 0
    iOffD = 0
    do MV=1,CIS(iA)%nMidV
      MVB = MVMap(MV)
      nUA = CIS(iA)%NOW(1,SU,MV)
      nDA = CIS(iA)%NOW(2,SD,MV)
      if ((MVB /= 0) .and. (nUA /= 0) .and. (nDA /= 0)) then
        nUB = CIS(iB)%NOW(1,SU,MVB)
        offA = CIS(iA)%IOCSF(SU,MV,ISY)
        offB = CIS(iB)%IOCSF(SU,MVB,ISY)
        do IDw=1,nDA
          iDB = WMap(2,SD)%A(iOffD+IDw)
          if (iDB == 0) cycle
          do IUw=1,nUA
            iUB = WMap(1,SU)%A(iOffU+IUw)
            if (iUB == 0) cycle
            Map(offA+IUw+(IDw-1)*nUA) = offB+iUB+(iDB-1)*nUB
          end do
        end do
      end if
      iOffU = iOffU+nUA
      iOffD = iOffD+nDA
    end do
  end do
  do iHalf=1,2
    do SU=1,SGS(iA)%nSym
      call mma_deallocate(WMap(iHalf,SU)%A)
    end do
  end do
  call mma_deallocate(MVMap)
end subroutine Map_CSFs_HW

!> SG_Map_CSFs for two states with the same levels and different midlevels
!> (at most bit_size/2-1 levels): the step key of each CSF of iA (from its
!> two half walks) is cut at the midlevel of iB, its midvertex there found
!> by (N, b), and both halves are looked up in the half-walk directory of
!> iB.
subroutine Map_CSFs_Split(iA,iB,ISY,nA,Map)
  integer(kind=iwp), intent(in) :: iA, iB, ISY, nA
  integer(kind=iwp), intent(out) :: Map(nA)
  integer(kind=iwp) :: bB, iDB, IDw, iUB, IUw, k, KeyL, KeyU, lB, mA, mB, MV, MVB, nB_, nDA, nUA, offA, SD, SDB, Step, SU, SUB, v
  type(SG_HW_Dir) :: DirB
  integer(kind=iwp), allocatable :: KD(:), KU(:), MVTab(:,:)
  integer(kind=iwp), parameter :: dB(0:3) = [0,1,-1,0], Occ(0:3) = [0,1,1,2]
  Map(:) = 0
  mA = SGS(iA)%MidLev
  mB = SGS(iB)%MidLev
  ! the midvertices of iB by (N, b) at its midlevel
  call mma_allocate(MVTab,[0,2*mB],[0,2*mB],Label='Map_MVTab')
  MVTab(:,:) = 0
  do v=SGS(iB)%MVSta,SGS(iB)%MVEnd
    MVTab(SGS(iB)%DRT(v,CSFG_NTab),SGS(iB)%DRT(v,CSFG_BTab)) = v-SGS(iB)%MVSta+1
  end do
  call SG_HW_Build(iB,DirB)
  do SU=1,SGS(iA)%nSym
    SD = Mul(SU,ISY)
    do MV=1,CIS(iA)%nMidV
      nUA = CIS(iA)%NOW(1,SU,MV)
      nDA = CIS(iA)%NOW(2,SD,MV)
      if ((nUA == 0) .or. (nDA == 0)) cycle
      offA = CIS(iA)%IOCSF(SU,MV,ISY)
      call mma_allocate(KU,nUA,Label='Map_KU')
      call mma_allocate(KD,nDA,Label='Map_KD')
      do IUw=1,nUA
        KU(IUw) = SG_HW_Key(iA,1,SU,MV,IUw)
      end do
      do IDw=1,nDA
        KD(IDw) = SG_HW_Key(iA,2,SD,MV,IDw)
      end do
      do IDw=1,nDA
        do IUw=1,nUA
          ! the whole step vector (level k in bits 2k-2, 2k-1), cut at mB
          KeyL = KU(IUw)*4**mA+KD(IDw)
          KeyU = KeyL/4**mB
          KeyL = mod(KeyL,4**mB)
          ! N and b at the midlevel of iB
          nB_ = 0
          bB = 0
          lB = KeyL
          do k=1,mB
            Step = mod(lB,4)
            lB = lB/4
            nB_ = nB_+Occ(Step)
            bB = bB+dB(Step)
          end do
          if ((nB_ > 2*mB) .or. (bB < 0) .or. (bB > 2*mB)) cycle
          MVB = MVTab(nB_,bB)
          if (MVB == 0) cycle
          call SG_HW_Find(DirB,1,MVB,KeyU,SUB,iUB)
          if (SUB == 0) cycle
          call SG_HW_Find(DirB,2,MVB,KeyL,SDB,iDB)
          if (SDB == 0) cycle
          Map(offA+IUw+(IDw-1)*nUA) = CIS(iB)%IOCSF(SUB,MVB,ISY)+iUB+(iDB-1)*CIS(iB)%NOW(1,SUB,MVB)
        end do
      end do
      call mma_deallocate(KU)
      call mma_deallocate(KD)
    end do
  end do
  call SG_HW_Free(DirB)
  call mma_deallocate(MVTab)
end subroutine Map_CSFs_Split

!> The step vector St (nL levels) packed in K (nW words, nPerWord levels
!> per word; SG_Map_CSFs)
subroutine Map_Pack_Step(nL,nPerWord,St,nW,K)
  integer(kind=iwp), intent(in) :: nL, nPerWord, St(nL), nW
  integer(kind=iwp), intent(out) :: K(nW)
  integer(kind=iwp) :: iLev, iW
  K(:) = 0
  do iLev=1,nL
    iW = (iLev-1)/nPerWord+1
    K(iW) = K(iW)+St(iLev)*4**(iLev-1-(iW-1)*nPerWord)
  end do
end subroutine Map_Pack_Step

!> -1, 0, 1 for the packed step vectors X <, =, > Y (nW words; SG_Map_CSFs)
function Map_Cmp_Key(nW,X,Y) result(c)
  integer(kind=iwp) :: c
  integer(kind=iwp), intent(in) :: nW, X(nW), Y(nW)
  integer(kind=iwp) :: w
  c = 0
  do w=nW,1,-1
    if (X(w) /= Y(w)) then
      c = merge(-1,1,X(w) < Y(w))
      return
    end if
  end do
end function Map_Cmp_Key

!> b = 2S at the top of every level of a walk (B(0) = 0, the graph tail).
pure subroutine Walk_B(nLev,Step,B)
  integer(kind=iwp), intent(in) :: nLev, Step(nLev)
  integer(kind=iwp), intent(out) :: B(0:nLev)
  integer(kind=iwp) :: k
  B(0) = 0
  do k=1,nLev
    select case (Step(k))
      case (1)
        B(k) = B(k-1)+1
      case (2)
        B(k) = B(k-1)-1
      case default
        B(k) = B(k-1)
    end select
  end do
end subroutine Walk_B

pure function Sgn(n) result(s)
  real(kind=wp) :: s
  integer(kind=iwp), intent(in) :: n
  s = One
  if (mod(abs(n),2) == 1) s = -One
end function Sgn

pure function Rt(n,m) result(r)
  ! sqrt(n/m)
  real(kind=wp) :: r
  integer(kind=iwp), intent(in) :: n, m
  r = sqrt(real(n,kind=wp)/real(m,kind=wp))
end function Rt

!> Tail segment of a raising loop (paper I, Table 3, R_), bra u, ket t.
pure function ASTA_Tail(u,t,b) result(V)
  real(kind=wp) :: V
  integer(kind=iwp), intent(in) :: u, t, b
  V = Zero
  select case (4*u+t)
    case (4)   ! u0
      V = One
    case (8)   ! d0
      V = Sgn(b-1)*Rt(b,b+1)
    case (13)  ! 2u
      V = Sgn(b-1)
    case (14)  ! 2d
      V = Rt(b+1,b+2)
  end select
end function ASTA_Tail

!> Intermediate segment of a raising loop (paper I, Table 4, R), db = +-1.
pure function ASTA_Mid(u,t,db,b) result(V)
  real(kind=wp) :: V
  integer(kind=iwp), intent(in) :: u, t, db, b
  V = Zero
  if (abs(db) /= 1) return
  select case (4*u+t)
    case (0)   ! 00
      V = One
    case (5)   ! uu
      V = -One
    case (6)   ! ud
      if (db == -1) V = Sgn(b+1)/sqrt(real((b+2)*(b+1),kind=wp))
    case (9)   ! du
      if (db == 1) V = Sgn(b+1)/sqrt(real((b+1)*b,kind=wp))
    case (10)  ! dd
      if (db == -1) then
        V = sqrt(real((b+3)*(b+1),kind=wp))/real(b+2,kind=wp)
      else
        V = sqrt(real((b+2)*b,kind=wp))/real(b+1,kind=wp)
      end if
    case (15)  ! 22
      V = -One
  end select
end function ASTA_Mid

!> Opening segment of the doublet operator a~_{p,q} (annihilation, rank
!> 1/2) at level p: bra u (one electron less at level p) and ket t, b = b of
!> the ket at the top, the walks identical below p. Above p the segments are
!> those of a loop interior, ASTA_Mid (one electron in flight, db = +-1).
!> Derived with the level-by-level ASTA reduction; checked against the
!> determinant expansions by SG_Check_ap_Psi.
pure function ASTA_Open_D(u,t,b) result(V)
  integer(kind=iwp), intent(in) :: u, t, b
  real(kind=wp) :: V
  V = Zero
  select case (4*u+t)
    case (1)   ! 0u, db = +1
      V = -One
    case (2)   ! 0d, db = -1
      V = Sgn(b)*Rt(b+1,b+2)
    case (7)   ! u2, db = -1
      V = Sgn(b)
    case (11)  ! d2, db = +1
      V = -Rt(b,b+1)
  end select
end function ASTA_Open_D

!> Head segment of a raising loop of E_pq (paper I, Table 2, R^-), db = 0.
pure function ASTA_Head(u,t,b) result(V)
  real(kind=wp) :: V
  integer(kind=iwp), intent(in) :: u, t, b
  V = Zero
  select case (4*u+t)
    case (1)   ! 0u
      V = One
    case (2)   ! 0d
      V = Sgn(b)*Rt(b+2,b+1)
    case (7)   ! u2
      V = Sgn(b+1)
    case (11)  ! d2
      V = Rt(b+2,b+1)
  end select
end function ASTA_Head

!> Head segment of a raising loop of T_pq (paper II, Table 4), db = 0, +-2.
pure function ASTA_Head_T(u,t,db,b) result(V)
  real(kind=wp) :: V
  integer(kind=iwp), intent(in) :: u, t, db, b
  V = Zero
  if ((db == 0) .and. (b == 0)) return
  select case (4*u+t)
    case (7)   ! u2
      if (db == -2) V = Sgn(b)*Two/sqrt(real(b+2,kind=wp))
      if (db == 0) V = Sgn(b)
    case (2)   ! 0d
      if (db == -2) V = Sgn(b+1)*Two*sqrt(real(b+1,kind=wp))/real(b+2,kind=wp)
      if (db == 0) V = Sgn(b+1)*real(b,kind=wp)/sqrt(real((b+1)*(b+2),kind=wp))
    case (11)  ! d2
      if (db == 0) V = real(b,kind=wp)/sqrt(real((b+1)*(b+2),kind=wp))
      if (db == 2) V = -Two*sqrt(real(b-1,kind=wp))/real(b,kind=wp)
    case (1)   ! 0u
      if (db == 0) V = One
      if (db == 2) V = -Two/sqrt(real(b,kind=wp))
  end select
end function ASTA_Head_T

!> Top segment of T_pq above the loop head (paper II, Table 5), db = 0
!> (b /= 0), -2, +2; the same for raising and lowering operators.
pure function ASTA_Top_T(u,t,db,b) result(V)
  real(kind=wp) :: V
  integer(kind=iwp), intent(in) :: u, t, db, b
  V = Zero
  if ((db /= 0) .and. (abs(db) /= 2)) return
  if ((db == 0) .and. (b == 0)) return
  select case (4*u+t)
    case (0,15)  ! 00, 22
      V = One
    case (5)     ! uu
      if (db == -2) V = Rt(b+1,b+2)
      if (db == 0) V = One
      if (db == 2) V = Rt(b-1,b)
    case (10)    ! dd
      if (db == -2) V = sqrt(real((b+1)*(b+4),kind=wp))/real(b+2,kind=wp)
      if (db == 0) V = real(b*(b+3),kind=wp)/real((b+2)*(b+1),kind=wp)
      if (db == 2) V = sqrt(real((b-1)*(b+2),kind=wp))/real(b,kind=wp)
    case (6)     ! ud
      if (db == -2) V = Sgn(b)*Two/(real(b+2,kind=wp)*sqrt(real(b+1,kind=wp)))
      if (db == 0) V = Sgn(b+1)/sqrt(real(b+2,kind=wp))
    case (9)     ! du
      if (db == 0) V = Sgn(b+1)/sqrt(real(b+2,kind=wp))
      if (db == 2) V = Sgn(b)*Two/(real(b,kind=wp)*sqrt(real(b-1,kind=wp)))
  end select
end function ASTA_Top_T

!> Weight segment of T_pp (paper II, Table 2): the diagonal steps and the
!> off-diagonal ud (db = -2) and du (db = +2).
pure function ASTA_Weight_T(u,t,db,b) result(V)
  real(kind=wp) :: V
  integer(kind=iwp), intent(in) :: u, t, db, b
  V = Zero
  select case (4*u+t)
    case (5)   ! uu
      V = One
    case (10)  ! dd
      V = -real(b,kind=wp)/real(b+2,kind=wp)
    case (6)   ! ud
      if (db == -2) V = Sgn(b+1)*Two*sqrt(real(b+1,kind=wp))/real(b+2,kind=wp)
    case (9)   ! du
      if (db == 2) V = Sgn(b-1)*Two*sqrt(real(b-1,kind=wp))/real(b,kind=wp)
  end select
end function ASTA_Weight_T

subroutine ASTA_Free()
  call mma_deallocate(ASTA_Steps,safe='*')
  call mma_deallocate(ASTA_Key,safe='*')
  call mma_deallocate(ASTA_Idx,safe='*')
  ASTA_iState = 0
end subroutine ASTA_Free

subroutine TRP_Free()
  call mma_deallocate(TRP_Key,safe='*')
  call mma_deallocate(TRP_IL,safe='*')
  call mma_deallocate(TRP_IR,safe='*')
  call mma_deallocate(TRP_SYL,safe='*')
  call mma_deallocate(TRP_SYR,safe='*')
  call mma_deallocate(TRP_MVR,safe='*')
  call mma_deallocate(TRP_V,safe='*')
  call SG_HW_Free(TRP_HW)
  TRP_n = 0
  TRP_Cap = 0
  TRP_iState = 0
end subroutine TRP_Free

!> Free the tables of the doublet operator (DBL_Setup)
subroutine DBL_Free()
  call mma_deallocate(DBL_I,safe='*')
  call mma_deallocate(DBL_WK,safe='*')
  call mma_deallocate(DBL_WB,safe='*')
  call mma_deallocate(DBL_V,safe='*')
  call mma_deallocate(DBL_T,safe='*')
  call SG_HW_Free(DBL_HWK)
  call SG_HW_Free(DBL_HWB)
  DBL_n = 0
  DBL_iK = 0
  DBL_iB = 0
end subroutine DBL_Free

!> The half-walk directory Dir of state iState (see SG_HW_Dir)
subroutine SG_HW_Build(iState,Dir)
  integer(kind=iwp), intent(in) :: iState
  type(SG_HW_Dir), intent(inout) :: Dir
  integer(kind=iwp) :: iHalf, ISY, k, MV, n, w
  integer(kind=iwp), allocatable :: IT(:), KT(:,:), Ord(:), ST(:)
  call SG_HW_Free(Dir)
  n = 0
  do iHalf=1,2
    n = n+sum(CIS(iState)%NOW(iHalf,1:SGS(iState)%nSym,1:CIS(iState)%nMidV))
  end do
  call mma_allocate(Dir%K,3,max(1,n),Label='HW_K')
  call mma_allocate(Dir%SY,max(1,n),Label='HW_SY')
  call mma_allocate(Dir%ID,max(1,n),Label='HW_ID')
  k = 0
  do iHalf=1,2
    do MV=1,CIS(iState)%nMidV
      do ISY=1,SGS(iState)%nSym
        do w=1,CIS(iState)%NOW(iHalf,ISY,MV)
          k = k+1
          Dir%K(1,k) = SG_HW_Key(iState,iHalf,ISY,MV,w)
          Dir%K(2,k) = MV
          Dir%K(3,k) = iHalf
          Dir%SY(k) = ISY
          Dir%ID(k) = w
        end do
      end do
    end do
  end do
  call mma_allocate(Ord,max(1,n),Label='HW_Ord')
  call Sort_Keys(Dir%K,3,n,Ord)
  call mma_allocate(KT,3,max(1,n),Label='HW_KT')
  call mma_allocate(ST,max(1,n),Label='HW_ST')
  call mma_allocate(IT,max(1,n),Label='HW_IT')
  KT(:,1:n) = Dir%K(:,Ord(1:n))
  ST(1:n) = Dir%SY(Ord(1:n))
  IT(1:n) = Dir%ID(Ord(1:n))
  Dir%K(:,1:n) = KT(:,1:n)
  Dir%SY(1:n) = ST(1:n)
  Dir%ID(1:n) = IT(1:n)
  Dir%n = n
  call mma_deallocate(KT)
  call mma_deallocate(ST)
  call mma_deallocate(IT)
  call mma_deallocate(Ord)
end subroutine SG_HW_Build

!> The packed steps (the top level most significant) of the half walk w of
!> symmetry ISY at midvertex MV (iHalf 1 upper, 2 lower) of state iState
function SG_HW_Key(iState,iHalf,ISY,MV,w) result(Key)
  integer(kind=iwp), intent(in) :: iState, iHalf, ISY, MV, w
  integer(kind=iwp) :: Key
  integer(kind=iwp) :: IC, iLev, IOW0, IPSHFT, lev0, nL
  if (iHalf == 1) then
    lev0 = SGS(iState)%MidLev
    nL = SGS(iState)%nLev-SGS(iState)%MidLev
  else
    lev0 = 0
    nL = SGS(iState)%MidLev
  end if
  IOW0 = CIS(iState)%IOW(iHalf,ISY,MV)
  Key = 0
  do iLev=lev0+nL,lev0+1,-1
    IPSHFT = 2*(iLev-1-lev0)
    IC = CIS(iState)%ICase(1+IOW0-CIS(iState)%nIpWlk+IPSHFT/(2*CSFG_nPack)+w*CIS(iState)%nIpWlk)
    IPSHFT = mod(IPSHFT,2*CSFG_nPack)
    Key = 4*Key+mod(IC/2**IPSHFT,4)
  end do
end function SG_HW_Key

!> Symmetry and index of the half walk (iHalf) with packed steps Key ending
!> (upper) or starting (lower) at midvertex MV in the directory Dir; ISY = 0
!> if there is none.
subroutine SG_HW_Find(Dir,iHalf,MV,Key,ISY,ID)
  type(SG_HW_Dir), intent(in) :: Dir
  integer(kind=iwp), intent(in) :: iHalf, MV, Key
  integer(kind=iwp), intent(out) :: ISY, ID
  integer(kind=iwp) :: c, iHi, iLo, iMid
  ISY = 0
  ID = 0
  iLo = 1
  iHi = Dir%n
  do while (iLo <= iHi)
    iMid = (iLo+iHi)/2
    ! compare (iHalf, MV, Key), the most significant first
    c = Dir%K(3,iMid)-iHalf
    if (c == 0) c = Dir%K(2,iMid)-MV
    if (c == 0) c = Dir%K(1,iMid)-Key
    if (c == 0) then
      ISY = Dir%SY(iMid)
      ID = Dir%ID(iMid)
      return
    else if (c < 0) then
      iLo = iMid+1
    else
      iHi = iMid-1
    end if
  end do
end subroutine SG_HW_Find

!> Free a half-walk directory
subroutine SG_HW_Free(Dir)
  type(SG_HW_Dir), intent(inout) :: Dir
  call mma_deallocate(Dir%K,safe='*')
  call mma_deallocate(Dir%SY,safe='*')
  call mma_deallocate(Dir%ID,safe='*')
  Dir%n = 0
end subroutine SG_HW_Free

!> Index of the coupling tuples by walk, EXS%IOrd (see EXStruct): each NOCP
!> block sorted by ICoup(1,:) and by ICoup(2,:) (heapsort, O(N log N)).
subroutine Mk_Coup_Index(EXS)
  type(EXStruct), intent(inout) :: EXS
  integer(kind=iwp) :: INDEO, iSym, MV, N

  call mma_allocate(EXS%IOrd,2,max(1,size(EXS%ICoup,2,kind=iwp)),Label='EXS%IOrd')
  do MV=1,size(EXS%NOCP,3,kind=iwp)
    do iSym=1,size(EXS%NOCP,2,kind=iwp)
      do INDEO=1,size(EXS%NOCP,1,kind=iwp)
        N = EXS%NOCP(INDEO,iSym,MV)
        if (N > 0) call Index_Coup_Block(EXS,EXS%IOCP(INDEO,iSym,MV),N)
      end do
    end do
  end do

end subroutine Mk_Coup_Index

!> Walk index EXS%IOrd(:,Off+1:Off+N) of one coupling block. Also called by
!> SG_Epq_Psi, which reorders the tuples of a block in place.
subroutine Index_Coup_Block(EXS,Off,N)
  type(EXStruct), intent(inout) :: EXS
  integer(kind=iwp), intent(in) :: Off, N
  integer(kind=iwp) :: i, k
  integer(kind=iwp), allocatable :: Idx(:), Key(:)

  call mma_allocate(Key,N,Label='Key')
  call mma_allocate(Idx,N,Label='Idx')
  do k=1,2
    do i=1,N
      Idx(i) = i
      Key(i) = EXS%ICoup(k,Off+i)
    end do
    call Heap_Sort_Index(N,Key,Idx)
    EXS%IOrd(k,Off+1:Off+N) = Idx(:)
  end do
  call mma_deallocate(Key)
  call mma_deallocate(Idx)

end subroutine Index_Coup_Block

!> Sort Key(1:N) in increasing order (heapsort), permuting Idx(1:N) along.
subroutine Heap_Sort_Index(N,Key,Idx)
  integer(kind=iwp), intent(in) :: N
  integer(kind=iwp), intent(inout) :: Key(N), Idx(N)
  integer(kind=iwp) :: i, iEnd

  do i=N/2,1,-1
    call Sift_Down(i,N)
  end do
  do iEnd=N,2,-1
    call Swap_Entries(1,iEnd)
    call Sift_Down(1,iEnd-1)
  end do

  contains

  subroutine Sift_Down(iStart,iLast)
    integer(kind=iwp), intent(in) :: iStart, iLast
    integer(kind=iwp) :: iChild, iRoot
    iRoot = iStart
    do
      iChild = 2*iRoot
      if (iChild > iLast) exit
      if (iChild < iLast) then
        if (Key(iChild+1) > Key(iChild)) iChild = iChild+1
      end if
      if (Key(iRoot) >= Key(iChild)) exit
      call Swap_Entries(iRoot,iChild)
      iRoot = iChild
    end do
  end subroutine Sift_Down

  subroutine Swap_Entries(i1,i2)
    integer(kind=iwp), intent(in) :: i1, i2
    integer(kind=iwp) :: iTmp
    iTmp = Key(i1)
    Key(i1) = Key(i2)
    Key(i2) = iTmp
    iTmp = Idx(i1)
    Idx(i1) = Idx(i2)
    Idx(i2) = iTmp
  end subroutine Swap_Entries

end subroutine Heap_Sort_Index

!> Positions iFirst..iLast (within the NOCP block of N tuples at offset Off,
!> order X%IOrd(k,:)) of the tuples with ICoup(k,:) = iWalk (binary search);
!> iFirst > iLast if there are none.
subroutine Coup_Range(X,Off,N,k,iWalk,iFirst,iLast)
  type(EXStruct), intent(in) :: X
  integer(kind=iwp), intent(in) :: Off, N, k, iWalk
  integer(kind=iwp), intent(out) :: iFirst, iLast
  integer(kind=iwp) :: iHi, iLo, iMid

  ! first position with key >= iWalk
  iLo = 1
  iHi = N+1
  do while (iLo < iHi)
    iMid = (iLo+iHi)/2
    if (X%ICoup(k,Off+X%IOrd(k,Off+iMid)) < iWalk) then
      iLo = iMid+1
    else
      iHi = iMid
    end if
  end do
  iFirst = iLo
  ! first position with key > iWalk
  iHi = N+1
  do while (iLo < iHi)
    iMid = (iLo+iHi)/2
    if (X%ICoup(k,Off+X%IOrd(k,Off+iMid)) <= iWalk) then
      iLo = iMid+1
    else
      iHi = iMid
    end if
  end do
  iLast = iLo-1

end subroutine Coup_Range

!> Sum of the coupling coefficients of the tuples (block of N at offset Off)
!> with ICoup(c,:) = iFrom and ICoup(3-c,:) = iTo, i.e. the transition
!> iFrom -> iTo (c = 1 canonical, c = 2 transposed). Uses the walk index
!> X%IOrd when present, else scans the block.
function Coup_Value(X,Off,N,c,iFrom,iTo) result(V)
  real(kind=wp) :: V
  type(EXStruct), intent(in) :: X
  integer(kind=iwp), intent(in) :: Off, N, c, iFrom, iTo
  integer(kind=iwp) :: i, j, ja, jb

  V = Zero
  if (N <= 0) return
  if (allocated(X%IOrd) .and. (N > nCoup_Lin)) then
    call Coup_Range(X,Off,N,c,iFrom,ja,jb)
    do j=ja,jb
      i = X%IOrd(c,Off+j)
      if (X%ICoup(3-c,Off+i) == iTo) V = V+X%VTab(X%ICoup(3,Off+i))
    end do
  else
    do i=1,N
      if ((X%ICoup(c,Off+i) == iFrom) .and. (X%ICoup(3-c,Off+i) == iTo)) V = V+X%VTab(X%ICoup(3,Off+i))
    end do
  end if

end function Coup_Value

!> Sum_K A1(iTo <- K) A2(K <- iFrom) for two blocks (Off2,N2,c2: the first
!> operator, applied to iFrom; Off1,N1,c1: the second, ending at iTo); c as
!> in Coup_Value. Only the transitions starting at iFrom are followed.
function Path_Value(X,Off2,N2,c2,iFrom,Off1,N1,c1,iTo) result(V)
  real(kind=wp) :: V
  type(EXStruct), intent(in) :: X
  integer(kind=iwp), intent(in) :: Off2, N2, c2, iFrom, Off1, N1, c1, iTo
  integer(kind=iwp) :: i2, j2, j2a, j2b

  V = Zero
  if ((N2 <= 0) .or. (N1 <= 0)) return
  if (allocated(X%IOrd) .and. (N2 > nCoup_Lin)) then
    call Coup_Range(X,Off2,N2,c2,iFrom,j2a,j2b)
    do j2=j2a,j2b
      i2 = X%IOrd(c2,Off2+j2)
      V = V+X%VTab(X%ICoup(3,Off2+i2))*Coup_Value(X,Off1,N1,c1,X%ICoup(3-c2,Off2+i2),iTo)
    end do
  else
    do i2=1,N2
      if (X%ICoup(c2,Off2+i2) /= iFrom) cycle
      V = V+X%VTab(X%ICoup(3,Off2+i2))*Coup_Value(X,Off1,N1,c1,X%ICoup(3-c2,Off2+i2),iTo)
    end do
  end if

end function Path_Value

!> Orbital occupations (per level) of the GUGA CSF I (after SG_MatEl_Init).
subroutine SG_CSF_Occ(I,OccVec)
  integer(kind=iwp), intent(in) :: I
  integer(kind=iwp), intent(out) :: OccVec(:)
  call CSF_Occupation(ME_LSM,I,OccVec)
end subroutine SG_CSF_Occ

!> Map graph level -> active orbital in symmetry-blocked order, the order
!> of the RASSCF integrals TU/TUVX. The levels run over the RAS (GAS)
!> partitions and within each over the symmetries; the orbitals of one
!> symmetry keep the order of their levels. For CAS the map is the identity.
subroutine SG_Level_Map(SGS,L2Orb)
  type(SGStruct), intent(in) :: SGS
  integer(kind=iwp), intent(out) :: L2Orb(SGS%nLev)
  integer(kind=iwp) :: iLev, iOrb, iSym, n
  integer(kind=iwp), allocatable :: nOff(:)
  call mma_allocate(nOff,SGS%nSym,Label='nOff')
  nOff(:) = 0
  do iLev=1,SGS%nLev
    nOff(SGS%ISm(iLev)) = nOff(SGS%ISm(iLev))+1
  end do
  iOrb = 0
  do iSym=1,SGS%nSym
    n = nOff(iSym)
    nOff(iSym) = iOrb
    iOrb = iOrb+n
  end do
  do iLev=1,SGS%nLev
    nOff(SGS%ISm(iLev)) = nOff(SGS%ISm(iLev))+1
    L2Orb(iLev) = nOff(SGS%ISm(iLev))
  end do
  call mma_deallocate(nOff)
end subroutine SG_Level_Map

!> TU/TUVX (triangular, symmetry-blocked active orbitals) reordered to the
!> graph levels, for the codes that index the integrals by level
!> (MatEl_H_Direct, the diagonal codes). Identity for CAS.
subroutine SG_Level_Ints(SGS,TU,nTU,TUVX,nTUVX,TU_L,TUVX_L)
  type(SGStruct), intent(in) :: SGS
  integer(kind=iwp), intent(in) :: nTU, nTUVX
  real(kind=wp), intent(in) :: TU(nTU), TUVX(nTUVX)
  real(kind=wp), intent(out) :: TU_L(nTU), TUVX_L(nTUVX)
  integer(kind=iwp) :: p, pq, PQo, q, r, rs, RSo, s
  integer(kind=iwp), allocatable :: L2Orb(:)
  call mma_allocate(L2Orb,SGS%nLev,Label='L2Orb')
  call SG_Level_Map(SGS,L2Orb)
  TU_L(:) = Zero
  TUVX_L(:) = Zero
  do p=1,SGS%nLev
    do q=1,p
      pq = Tri_SG(p,q)
      PQo = Tri_SG(L2Orb(p),L2Orb(q))
      TU_L(pq) = TU(PQo)
      do r=1,SGS%nLev
        do s=1,r
          rs = Tri_SG(r,s)
          if (rs > pq) cycle
          RSo = Tri_SG(L2Orb(r),L2Orb(s))
          TUVX_L(Tri_SG(pq,rs)) = TUVX(Tri_SG(PQo,RSo))
        end do
      end do
    end do
  end do
  call mma_deallocate(L2Orb)
end subroutine SG_Level_Ints

! Index heapsort of the multi-word keys K(1:nW,1:n), increasing (word nW
! most significant), ties by index.
subroutine Sort_Keys(K,nW,n,Ord)
  integer(kind=iwp), intent(in) :: nW, K(nW,*), n
  integer(kind=iwp), intent(out) :: Ord(*)
  integer(kind=iwp) :: i, iEnd, t
  do i=1,n
    Ord(i) = i
  end do
  if (n < 2) return
  do i=n/2,1,-1
    call Sift(i,n)
  end do
  do iEnd=n,2,-1
    t = Ord(1)
    Ord(1) = Ord(iEnd)
    Ord(iEnd) = t
    call Sift(1,iEnd-1)
  end do
  contains
  subroutine Sift(iStart,iLast)
    integer(kind=iwp), intent(in) :: iStart, iLast
    integer(kind=iwp) :: c, r, s
    r = iStart
    do
      c = 2*r
      if (c > iLast) exit
      if (c < iLast) then
        if (Key_Less(Ord(c),Ord(c+1))) c = c+1
      end if
      if (.not. Key_Less(Ord(r),Ord(c))) exit
      s = Ord(r)
      Ord(r) = Ord(c)
      Ord(c) = s
      r = c
    end do
  end subroutine Sift
  function Key_Less(a,b) result(L)
    logical(kind=iwp) :: L
    integer(kind=iwp), intent(in) :: a, b
    integer(kind=iwp) :: w
    do w=nW,1,-1
      if (K(w,a) /= K(w,b)) then
        L = K(w,a) < K(w,b)
        return
      end if
    end do
    L = a < b
  end function Key_Less
end subroutine Sort_Keys

subroutine Allocate_CDCInfo(Array,N1,N2)

  type(CDCInfo), allocatable, intent(out) :: Array(:,:)
  integer(kind=iwp), intent(in) :: N1(2), N2(2)

  call mma_allocate(Array,N1,N2,Label='CDCInfo')

# include "macros.fh"
  unused_proc(mma_allocate(Array,0,0))

end subroutine Allocate_CDCInfo

! Extensions to mma_interfaces, using preprocessor templates
! (see mma_util/stdalloc.F90)

! Define cdc_mma_allo_2D, cdc_mma_allo_2D_lim, cdc_mma_free_2D
! (using _NO_GARBLE_ because all members are initialized)
#define _TYPE_ type(CDCInfo)
#  define _NO_GARBLE_
#  define _SUBR_NAME_ cdc_mma
#  define _DIMENSIONS_ 2
#  define _DEF_LABEL_ 'cdc_mma'
#  include "mma_allo_template.fh"
#  undef _NO_GARBLE_
#  undef _SUBR_NAME_
#  undef _DIMENSIONS_
#  undef _DEF_LABEL_
#undef _TYPE_

end module SGUGA_Core
