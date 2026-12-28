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
! Copyright (C) Steven Vancoillie                                      *
!***********************************************************************

module InputData
!SVC: this module contains a data structure to keep all input variables.

use Data_Structures, only: Alloc1DiArray_Type
use caspt2_qmc_interface, only: DoFCIQMC, NonDiagonal, TransformToNormalOrder
use fortran_strings, only: str
use DMRG_Backends, only: Block_Available, CheMPS2_Available, QCMaquis_Available
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
private

type InputTable
  ! TITL  one line with a descriptive name
  character(len=128) :: Title = ''
  ! FILE  file to read CAS/RAS reference from
  character(len=128) :: Filename = 'JOBIPH'
  ! MULT  the number of states, followed by the ID of each state
  logical(kind=iwp) :: MULT = .false.
  integer(kind=iwp) :: nMultState = 0
  type(Alloc1DiArray_Type) :: MultGroup
  logical(kind=iwp) :: AllMult = .false.
  ! XMUL  extended multi-state caspt2
  logical(kind=iwp) :: XMUL = .false.
  integer(kind=iwp) :: nXMulState = 0
  type(Alloc1DiArray_Type) :: XMulGroup
  logical(kind=iwp) :: AllXMult = .false.
  ! RMUL  rotated multi-state caspt2
  logical(kind=iwp) :: RMUL = .false.
  integer(kind=iwp) :: nRMulState = 0
  type(Alloc1DiArray_Type) :: RMulGroup
  logical(kind=iwp) :: AllRMult = .false.
  ! DWMS  use dynamical weighting to construct Fock
  logical(kind=iwp) :: DWMS = .false.
  integer(kind=iwp) :: DWType = -1
  real(kind=wp) :: ZETA = One
  ! LROO  compute only a single root, mutually exclusive with both MULT or XMUL
  logical(kind=iwp) :: LROO = .false.
  integer(kind=iwp) :: SingleRoot = 0
  ! RLXR  root for which the gradient is computed
  integer(kind=iwp) :: RlxRoot = -1

  ! IPEA  the IPEA shift
  logical(kind=iwp) :: IPEA = .false.
  real(kind=wp) :: ipea_shift = Zero
  ! F12Cumulant (published V/B), F12NOThreshold (NO truncation of the geminals)
  logical(kind=iwp) :: F12CumV = .false.
  real(kind=wp) :: F12NOThr = Zero
  ! IMAG  the imaginary level shift
  real(kind=wp) :: imag_shift = Zero
  ! SHIF  the real level shift
  real(kind=wp) :: real_shift = Zero
  ! SIG1  sigma-1 regularization
  real(kind=wp) :: sigma_1_epsilon = Zero
  ! SIG2  sigma-2 regularization
  real(kind=wp) :: sigma_2_epsilon = Zero

  ! several freeze-delete schemes, each of these should active
  ! the general flag below, to indicate additional conversion is
  ! needed on the input orbitals
  logical(kind=iwp) :: modify_correlating_MOs = .false.
  ! AFRE  freeze orbitals that do not have sufficient density on specified 'active' atoms
  logical(kind=iwp) :: aFreeze = .false.
  integer(kind=iwp) :: lnFro = 0
  real(kind=wp) :: ThrFr = Zero, ThrDe = Zero
  character(len=4), allocatable :: NamFro(:)
  ! LOVC  freeze orbitals that are not localized no the active site
  logical(kind=iwp) :: LovCASPT2 = .false.
  real(kind=wp) :: Thr_Atm = Zero
  ! FNOC  delete a fraction of virtual orbitals
  logical(kind=iwp) :: FnoCASPT2 = .false.
  real(kind=wp) :: VFrac = Zero
  ! RegFNO  FNO regularization parameter
  real(kind=wp) :: RegFNO = Zero
  ! DOMP
  logical(kind=iwp) :: doMP2 = .false.
  ! DOEN
  logical(kind=iwp) :: doEnv = .false.
  ! VIRA
  logical(kind=iwp) :: VIRA = .false.
  ! GHOS  excludes ghost orbitals from the PT2 treatment
  logical(kind=iwp) :: GhostDelete = .false.
  real(kind=wp) :: ThrGD = Zero

  ! FROZ  number of frozen orbitals in each irrep
  logical(kind=iwp) :: FROZ = .false.
  integer(kind=iwp), allocatable :: nFro(:)
  ! DELE  number of deleted orbitals in each irrep
  logical(kind=iwp) :: DELE = .false.
  integer(kind=iwp), allocatable :: nDel(:)
  ! DENS  computes full density matrix from the 1st-order wavefunction
  logical(kind=iwp) :: DENS = .false.
  ! TRDM  transition moments from the 1st-order wavefunctions
  logical(kind=iwp) :: TRDM = .false.
  ! RFPE  make a perturbative reaction field calculation
  logical(kind=iwp) :: RFPert = .false.
  ! THRE  thresholds for removal of:
  !   ThrsHN  zero-norm components in the first-order perturbed
  !           wave function
  !   ThrsHS  linear dependencies between components of the first-
  !           order perturbed wave function
  logical(kind=iwp) :: THRE = .false.
  real(kind=wp) :: ThrsHN = 1.0e-10_wp, ThrsHS = 1.0e-8_wp
  ! MAXI  maximum number of iterations for solving a system of
  !       linear equations, default 20. A 0 indicates: use of
  !       the diagonal zeroth order hamiltonian
  integer(kind=iwp) :: maxIter = 20
  ! Conv  convergence criteria for solving a system of linear equations
  real(kind=wp) :: ThrConv = 1.0e-6_wp
  ! (default) solve the CASPT2 equations with case H (BJAI) eliminated exactly (Schur complement); PCG is used for
  !       the remaining cases only. FULL (FULLpcg) switches it off: PCG over all cases. SCHU (SCHUr) is accepted and
  !       does nothing (the default); SCHUr together with FULLpcg is an input error.
  logical(kind=iwp) :: Schur = .true.
  ! SCHD  unless FULLpcg: keep the scratch H_HR*p on disk even if it fits in memory (to test that path)
  logical(kind=iwp) :: SchurDisk = .false.
  ! HDIR  unless FULLpcg: case H (BJAI) is never stored on disk; its right-hand side and amplitudes are kept in
  !       memory and its energy contributions are formed there (energy-only runs, see Schur_DirectH_Begin)
  logical(kind=iwp) :: SchurDirectH = .false.
  ! HDMA  with HDIRect: at most this many MB of memory for case H (per process); 0: no limit beyond the available memory
  integer(kind=iwp) :: SchurHMaxMB = 0
  ! HDCH  implies HDIRect: a serial analytic gradient (also MS, XMS, RMS, XDW, NAC) that cannot keep two copies of case H
  !       in memory keeps case H in chunks (formed again in every gradient pass, slower) instead of storing it on disk
  logical(kind=iwp) :: SchurHChunks = .false.
  ! SGSP  with the Schur solver: precondition its PCG by a symmetric Gauss-Seidel sweep over cases 1-11 in case order
  !       (Eisenstat's trick) instead of the diagonal; falls back to the diagonal if that is not positive
  logical(kind=iwp) :: SchurSGS = .false.
  ! VECM  the default: cases 1-11 (A-G) of the RHS vectors in memory instead of on disk, as many whole vectors as fit
  !       (per process, its own columns; VecStore_Mod); the keyword only adds the label CASPT2_VECSTORE
  logical(kind=iwp) :: VecMem = .false.
  ! VECD  keep all RHS vectors on disk (the vector store is not used); not together with VECMem
  logical(kind=iwp) :: VecDisk = .false.
  ! NOMI  do not create an PM-CAS wavefunction file (JobMix)
  logical(kind=iwp) :: NoMix = .false.
  ! NOMU  do not perform a multistate interaction
  logical(kind=iwp) :: noMult = .false.
  ! ONLY  in a MS calculation, compute a single root with couplings to the other roots
  integer(kind=iwp) :: OnlyRoot = 0
  ! EFFE  read Heff coupling terms from the input and perform only the multistate part
  logical(kind=iwp) :: JMS = .false.
  real(kind=wp), allocatable :: Heff(:,:)
  ! NOOR  do not print orbitals
  logical(kind=iwp) :: PrOrb = .true.
  ! PROP  compute properties
  ! NOPR  do not compute properties
  logical(kind=iwp) :: Properties = .false.
  ! transformation of reference (input) orbitals
  ! NOTR  do not transform to quasi-canonical orbitals,
  !       regardless of the state of the reference orbitals
  ! TRAN  transform to quasi-canonical orbitals, regardless
  !       of the state of the reference orbitals
  ! the default is to use transformation, unless the PT2 keyword
  ! was used in the rasscf program and the fock matrix is standard
  character(len=8) :: OrbIn = 'TRANSFOR'
  ! OFEM  add orbital-free embedding potential to hamiltonian
  logical(kind=iwp) :: OFEmbedding = .false.
  ! OUTP  control extent of orbital printing
  character(len=8) :: OutFormat = 'DEFAULT'
  ! PRWF  print the CI coefficients above this threshold
  real(kind=wp) :: PrWF = 0.05_wp
  ! PRSD  print the determinant expansion of CSFs
  logical(kind=iwp) :: PrSD = .false.
  ! PRHS  Parallel strategy for RHS construction
  !       '0' = 'DEFAULT', '1' = 'OLD', '2' = 'NEW', '3' = 'DIRECT', '4' = 'STRIPED'
  character(len=7) :: PRHS = 'DEFAULT'

  ! DMRG-related keywords
  ! CUMU
  logical(kind=iwp) :: doCumulant = .false.
  ! CHTR  transform external CheMPS2 RDMs to pseudocanonical orbitals
  logical(kind=iwp) :: DoTranRDM = .false.
  ! CHCU  approximate the CheMPS2 F.4-RDM by cumulant reconstruction
  logical(kind=iwp) :: DoApproRDM = .false.
  ! DMRG  DMRG-CASPT2 using QCMaquis
  logical(kind=iwp) :: DMRG = .false.
  ! The DMRG code of the reference: 'block' (CUMU), 'chemps2' (CHEM) or
  ! 'qcmaquis' (DMRG); blank for a CI reference
  character(len=8) :: DMRG_Code = ''

  ! Gradient-related keywords
  ! SADREF  use state-averaged density even for SS-CASPT2 with
  !         SA-CASSCF reference and MS-CASPT2 (not XMS)
  logical(kind=iwp) :: SADREF = .false.
  ! DORT  use the conventional (canonical) orthonormalization for generating
  !       internally contracted basis, rather than scaled (?)
  !       procedure by the diagonal element. This option is
  !       'sometimes' needed for analytic gradient.
  logical(kind=iwp) :: DORTHO = .false.
  ! GRDT  used for single-point gradient calculation
  logical(kind=iwp) :: GRDT = .false.
  ! NAC  compute NAC or interstate coupling vectors
  logical(kind=iwp) :: NAC = .false.
  integer(kind=iwp) :: iNACRoot1 = 0, iNACRoot2 = 0

  ! UNDOCUMENTED KEYWORDS
  ! CHOL
  logical(kind=iwp) :: Chol = .false.
  ! CHOI
  logical(kind=iwp) :: Choi = .false.
  ! WTHR  thresholds for writing large components in the
  !       first-order perturbed wave function, 3 values that
  !       are for denominator, coefficient, and energy
  real(kind=wp) :: DnmThr = 0.3_wp, CmpThr = 0.025_wp, CntThr = 0.005_wp
  ! FOCK  string representing the type of Fock matrix
  character(len=8) :: FockType = 'STANDARD'
  ! HZER  string representing the type of 0-order hamiltonian
  character(len=8) :: Hzero = 'STANDARD'
  ! G1SE  include secondary/inactive elements of the exchange
  !       matrix in the g1 modification to the fock matrix
  logical(kind=iwp) :: G1SecIn = .false.
  ! RHSD  use the RHS-ondemand algorithm for the calculation of the right-hand side
  logical(kind=iwp) :: RHSD = .false.
  ! CompressMPS  for (t)3-RDM computation to bond dimension given by CompressMPD
  integer(kind=iwp) :: CompressMPS = 0
  ! INVAR  specify the CASPT2 energy is invariant wrt active
  !        orbital rotations. This is automatically set for
  !        the case with IPEA shift. Otherwise, just for debug
  !        purpose
  logical(kind=iwp) :: INVAR = .true.
  ! CSF  compute CSF contributions in derivative coupling
  logical(kind=iwp) :: CSF = .true.
  ! IAINVAR  specify the CASPT2 energy is invariant wrt inactive
  !          and secondary orbital rotations. Development purpose
  logical(kind=iwp) :: IAINVAR = .true.
  ! SCNEVPT2  Do property at SC-NEVPT2
  logical(kind=iwp) :: SCPROP = .false.
  ! DOPC      Do PC-NEVPT2 energy
  logical(kind=iwp) :: DOPC = .true.
  ! DOSC      Do SC-NEVPT2 energy
  logical(kind=iwp) :: DOSC = .true.
  ! SC_thres  Threshold for avoiding vanishing denominators
  real(kind=wp) :: SC_thres = 1.0e-14_wp
  ! SCPF      Choose the SC-NEVPT2 perturber functions
  !           'SPLIT' = P and M kept apart, 'MERGE' = one per index set (consistent with QCMaquis etc.)
  character(len=5) :: SCPF = 'SPLIT'

end type ! end of type InputTable

! Define the Input as an InputTable structure
type(InputTable), allocatable :: Input

public :: CleanUp_Input, Input, readin_CASPT2

contains

subroutine readin_CASPT2(LuIn,nSym)
  !SVC read and store the input as independent as possible. Any sanity
  ! checks not required for reading in the input should be postponed till
  ! the proc_inp call (processing of input). The only variable needed here
  ! is nSym, as some input lines assume knowledge of the number of irreps.

  use text_file, only: extend_line, next_non_comment
  use F12_MP2F12, only: F12_Gamma

  integer(kind=iwp), intent(in) :: LuIn, nSym
  integer(kind=iwp) :: i, iError, iSplit, iSym, j, nStates
  logical(kind=iwp) :: dochemps2, F12Found, FullPCG, SchurKey
  character(len=4) :: Command, Word
  character(len=:), allocatable :: dLine, Line

  nStates = 0
  dochemps2 = .false.
  FullPCG = .false.
  SchurKey = .false.
  ! F12Gamma of GATEWAY (the CASPT2 keyword F12Gamma overrides it)
  call qpg_dScalar('F12 Gamma',F12Found)
  if (F12Found) call Get_dScalar('F12 Gamma',F12_Gamma)
  ! even if SCF was performed with FCIQMC, stochastic CASPT2 requires manual invocation.
  DoFCIQMC = .false.
  ! User needs to specify that they do not want to sample in pseudo-canonical orbitals.
  NonDiagonal = .false.
  ! for now, non-histogramming remains the default, hopefully that will change soon.
  TransformToNormalOrder = .false.

  rewind(LuIn)
  call RdNLst(LuIn,'CASPT2')

  ! beginning of reading loop
  do

    if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
    Command = Line(1:min(4,len(Line,kind=iwp)))
    call Upcase(Command)

    ! Note that when multiple values are required, extend_line may
    ! be called (0 or more times) until the READ statement gives no error.
    ! This allows the input to be split in lines more or less arbitrarily,
    ! as if the values were read directly from the file.
    select case (Command)

      case ('TITL')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,'(A128)') Input%Title

      case ('FILE')
        ! File with the reference CAS/RAS wavefunction
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        ! Not using list-directed input (*), because then the slash means end of input
        read(Line,'(A)',iostat=iError) Input%Filename
        if (iError /= 0) call IOError(Line)

      ! root selection

      case ('MULT')
        Input%MULT = .true.
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*) Word
        call Upcase(Word)
        if (Word == 'ALL') then
          nStates = 0
          Input%AllMult = .true.
        else
          read(Line,*,iostat=iError) nStates
          if (iError /= 0) call IOError(Line)
          if (nStates <= 0) call MultError(Line)
        end if
        call mma_allocate(Input%MultGroup%A,nStates,label='MultGroup')
        Input%nMultState = nStates
        iSplit = scan(Line,' ',kind=iwp)
        call mma_allocate(dLine,len(Line,kind=iwp),label='dLine')
        dLine(:) = Line(iSplit:)
        iError = -1
        do while (iError < 0)
          read(dLine,*,iostat=iError) (Input%MultGroup%A(i),i=1,nStates)
          if (iError > 0) call IOError(Line)
          if (iError < 0) then
            if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
            call extend_line(dLine,Line)
          end if
        end do
        call mma_deallocate(dLine)

      case ('XMUL')
        Input%XMUL = .true.
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*) Word
        call Upcase(Word)
        if (Word == 'ALL') then
          nStates = 0
          Input%AllXMult = .true.
        else
          read(Line,*,iostat=iError) nStates
          if (iError /= 0) call IOError(Line)
          if (nStates <= 1) call StatesError(Line)
        end if
        call mma_allocate(Input%XMulGroup%A,nStates,label='XMulGroup')
        Input%nXMulState = nStates
        iSplit = scan(Line,' ',kind=iwp)
        call mma_allocate(dLine,len(Line,kind=iwp),label='dLine')
        dLine(:) = Line(iSplit:)
        iError = -1
        do while (iError < 0)
          read(dLine,*,iostat=iError) (Input%XMulGroup%A(i),i=1,nStates)
          if (iError > 0) call IOError(Line)
          if (iError < 0) then
            if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
            call extend_line(dLine,Line)
          end if
        end do
        call mma_deallocate(dLine)

      case ('RMUL')
        Input%RMUL = .true.
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*) Word
        call Upcase(Word)
        if (Word == 'ALL') then
          nStates = 0
          Input%AllRMult = .true.
        else
          read(Line,*,iostat=iError) nStates
          if (iError /= 0) call IOError(Line)
          if (nStates <= 1) call StatesError(Line)
        end if
        call mma_allocate(Input%RMulGroup%A,nStates,label='RMulGroup')
        Input%nRMulState = nStates
        iSplit = scan(Line,' ',kind=iwp)
        call mma_allocate(dLine,len(Line,kind=iwp),label='dLine')
        dLine(:) = Line(iSplit:)
        iError = -1
        do while (iError < 0)
          read(dLine,*,iostat=iError) (Input%RMulGroup%A(i),i=1,nStates)
          if (iError > 0) call IOError(Line)
          if (iError < 0) then
            if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
            call extend_line(dLine,Line)
          end if
        end do
        call mma_deallocate(dLine)

      case ('DWMS')
        Input%DWMS = .true.
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) Input%ZETA
        if (iError /= 0) call IOError(Line)

      case ('DWTY')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) Input%DWType
        if (iError /= 0) call IOError(Line)

      case ('LROO')
        Input%LROO = .true.
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) Input%SingleRoot
        if (iError /= 0) call IOError(Line)

      case ('RLXR')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) Input%RlxRoot
        if (iError /= 0) call IOError(Line)

      ! freeze-deleted control

      case ('FROZ')
        Input%FROZ = .true.
        call mma_allocate(Input%nFro,nSYM,label='nFro')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        call mma_allocate(dLine,len(Line,kind=iwp),label='dLine')
        dLine(:) = Line
        iError = -1
        do while (iError < 0)
          read(dLine,*,iostat=iError) (Input%nFro(iSym),iSym=1,nSym)
          if (iError > 0) call IOError(Line)
          if (iError < 0) then
            if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
            call extend_line(dLine,Line)
          end if
        end do
        call mma_deallocate(dLine)

      case ('DELE')
        Input%DELE = .true.
        call mma_allocate(Input%nDel,nSYM,label='nDel')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        call mma_allocate(dLine,len(Line,kind=iwp),label='dLine')
        dLine(:) = Line
        iError = -1
        do while (iError < 0)
          read(dLine,*,iostat=iError) (Input%nDel(iSym),iSym=1,nSym)
          if (iError > 0) call IOError(Line)
          if (iError < 0) then
            if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
            call extend_line(dLine,Line)
          end if
        end do
        call mma_deallocate(dLine)

      ! equation solver control

      case ('MAXI')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) Input%maxIter
        if (iError /= 0) call IOError(Line)

      case ('CONV')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) Input%ThrConv
        if (iError /= 0) call IOError(Line)

      case ('SCHU')
        ! The Schur solver is the default; the keyword is kept for old inputs
        SchurKey = .true.

      case ('FULL')
        FullPCG = .true.

      case ('SCHD')
        Input%SchurDisk = .true.

      case ('HDIR')
        Input%SchurDirectH = .true.

      case ('HDCH')
        Input%SchurDirectH = .true.
        Input%SchurHChunks = .true.

      case ('SGSP')
        Input%SchurSGS = .true.

      case ('VECM')
        Input%VecMem = .true.

      case ('VECD')
        Input%VecDisk = .true.

      case ('HDMA')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) Input%SchurHMaxMB
        if (iError /= 0) call IOError(Line)
        if (Input%SchurHMaxMB <= 0) then
          call WarningMessage(2,'HDMAx: the memory limit for case H must be a positive number of MB')
          call Quit_OnUserError()
        end if

      case ('THRE')
        Input%THRE = .true.
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        call mma_allocate(dLine,len(Line,kind=iwp),label='dLine')
        dLine(:) = Line
        iError = -1
        do while (iError < 0)
          read(dLine,*,iostat=iError) Input%ThrsHN,Input%ThrsHS
          if (iError > 0) call IOError(Line)
          if (iError < 0) then
            if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
            call extend_line(dLine,Line)
          end if
        end do
        call mma_deallocate(dLine)

      case ('SHIF')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) Input%real_shift
        if (iError /= 0) call IOError(Line)

      case ('IMAG')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) Input%imag_shift
        if (iError /= 0) call IOError(Line)

      case ('SIG1')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) Input%sigma_1_epsilon
        if (iError /= 0) call IOError(Line)

      case ('SIG2')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) Input%sigma_2_epsilon
        if (iError /= 0) call IOError(Line)

      ! environment

      case ('RFPE')
        Input%RFpert = .true.

      case ('OFEM')
        Input%OFEmbedding = .true.

      ! print controls

      case ('PRWF')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) Input%PrWF
        if (iError /= 0) call IOError(Line)

      case ('OUTP')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        call StdFmt(Line,Input%OutFormat)

      case ('NOOR')
        Input%PrOrb = .false.

      case ('PRSD')
        Input%PRSD = .true.

      case ('WTHR')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        call mma_allocate(dLine,len(Line,kind=iwp),label='dLine')
        dLine(:) = Line
        iError = -1
        do while (iError < 0)
          read(dLine,*,iostat=iError) Input%DNMTHR,Input%CMPTHR,Input%CNTTHR
          if (iError > 0) call IOError(Line)
          if (iError < 0) then
            if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
            call extend_line(dLine,Line)
          end if
        end do
        call mma_deallocate(dLine)

      ! properties

      case ('DENS')
        Input%DENS = .true.

      case ('TRDM')
        Input%TRDM = .true.

      case ('PROP')
        Input%Properties = .true.

      case ('NOPR')
        Input%Properties = .false.

      ! fock matrix, 0-order hamiltonian

      case ('TRAN')
        Input%ORBIN = 'TRANSFOR'

      case ('FOCK')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        call StdFmt(Line,Input%FockType)

      case ('HZER')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        call StdFmt(Line,Input%HZero)

      case ('G1SE')
        Input%G1SECIN = .true.

      case ('F12G')
        ! F12Gamma: geminal exponent of the F12 correction (overrides the
        ! GATEWAY keyword F12Gamma)
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) F12_Gamma
        if (iError /= 0) call IOError(Line)

      case ('F12C')
        ! F12Cumulant: published SF-[2]_R12 V (cumulant-approximated 3-RDM)
        Input%F12CumV = .true.

      case ('F12N')
        ! F12NOThreshold: geminals only from the correlated natural orbitals
        ! with occupation > threshold (0: all orbitals, default)
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) Input%F12NOThr
        if (iError /= 0) call IOError(Line)

      case ('IPEA')
        Input%ipea = .true.
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) Input%ipea_shift
        if (iError /= 0) call IOError(Line)

      ! cholesky

      case ('CHOL')
        Input%Chol = .true.
        call Cho_caspt2_rdInp(.true.,LuIn)

      case ('CHOI')
        Input%ChoI = .true.
        call Cho_caspt2_rdInp(.false.,LuIn)

      ! freeze-delete approximation schemes

      case ('AFRE')
        Input%aFreeze = .true.
        Input%modify_correlating_MOs = .true.
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        call mma_allocate(dLine,len(Line,kind=iwp),label='dLine')
        dLine(:) = Line
        iError = -1
        do while (iError < 0)
          read(dLine,*,iostat=iError) Input%lnFro,Input%ThrFr,Input%ThrDe
          if (iError > 0) call IOError(Line)
          if (iError < 0) then
            if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
            call extend_line(dLine,Line)
          end if
        end do
        call mma_deallocate(dLine)
        call mma_allocate(Input%NamFro,Input%lnFro,label='NamFro')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        call Upcase(Line)
        call mma_allocate(dLine,len(Line,kind=iwp),label='dLine')
        dLine(:) = Line
        iError = -1
        do while (iError < 0)
          read(dLine,*,iostat=iError) (Input%NamFro(i),i=1,Input%lnFro)
          if (iError > 0) call IOError(Line)
          if (iError < 0) then
            if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
            call Upcase(Line)
            call extend_line(dLine,Line)
          end if
        end do
        call mma_deallocate(dLine)

      case ('LOVC')
        Input%LovCASPT2 = .true.
        Input%modify_correlating_MOs = .true.
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) Input%thr_atm
        if (iError /= 0) call IOError(Line)

      case ('FNOC')
        Input%FnoCASPT2 = .true.
        Input%modify_correlating_MOs = .true.
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) Input%vFrac
        if (iError /= 0) call IOError(Line)

      case ('REGF')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) Input%RegFNO
        if (iError /= 0) call IOError(Line)

      case ('DOMP')
        Input%doMP2 = .true.

      case ('DOEN')
        Input%doEnv = .true.

      case ('VIRA')
        Input%VIRA = .true.

      case ('GHOS')
        Input%GhostDelete = .true.
        Input%modify_correlating_MOs = .true.
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) Input%ThrGD
        if (iError /= 0) call IOError(Line)

      case ('NOMU')
        Input%NoMult = .true.

      case ('ONLY')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) Input%OnlyRoot
        if (iError /= 0) call IOError(Line)

      case ('NOMI')
        Input%NoMix = .true.

      case ('RHSD')
        Input%RHSD = .true.

      case ('CUMU')
        ! Block
        Input%doCumulant = .true.
        Input%DMRG_Code = 'block'

      case ('CHEM')
        !Quan: Using the same variable doCumulant in Block
        Input%doCumulant = .true.
        Input%DMRG_Code = 'chemps2'
        dochemps2 = .true.

      case ('CHTR')
        Input%DoTranRDM = .true.

      case ('CHCU')
        Input%DoApproRDM = .true.

      case ('DMRG')
        ! QCMaquis
        Input%DMRG = .true.
        Input%DMRG_Code = 'qcmaquis'

      case ('CMPS')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) Input%CompressMPS
        if (iError /= 0) call IOError(Line)

      case ('FCIQ')
        DoFciQMC = .true.

      case ('NDIA')
        NonDiagonal = .true.

      case ('NORD')
        TransformToNormalOrder = .true.

      case ('EFFE')
        Input%JMS = .true.
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) nStates
        if (iError /= 0) call IOError(Line)
        call mma_allocate(Input%Heff,nStates,nStates,label='Heff')
        Input%Heff(:,:) = Zero
        do i=1,nStates
          if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
          call mma_allocate(dLine,len(Line,kind=iwp),label='dLine')
          dLine(:) = Line
          iError = -1
          do while (iError < 0)
            read(dLine,*,iostat=iError) (Input%Heff(i,j),j=1,nStates)
            if (iError > 0) call IOError(Line)
            if (iError < 0) then
              if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
              call extend_line(dLine,Line)
            end if
          end do
          call mma_deallocate(dLine)
        end do

      case ('SADR')
        Input%SADREF = .true.

      case ('DORT')
        Input%DORTHO = .true.

      case ('CORT') !! it is actually the canonical orthonormalization
        Input%DORTHO = .true.

      case ('INVA')
        Input%INVAR = .false.

      case ('GRDT')
        Input%GRDT = .true.

      case ('NAC')
        Input%NAC = .true.
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        call mma_allocate(dLine,len(Line,kind=iwp),label='dLine')
        dLine(:) = Line
        iError = -1
        do while (iError < 0)
          read(dLine,*,iostat=iError) Input%iNACRoot1,Input%iNACRoot2
          if (iError > 0) call IOError(Line)
          if (iError < 0) then
            if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
            call extend_line(dLine,Line)
          end if
        end do
        call mma_deallocate(dLine)

      case ('NOCS')
        Input%CSF = .false.

      case ('IAIN')
        Input%IAINVAR = .false.

      case ('PRHS')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        call StdFmt(Line,Input%PRHS)

      ! NEVPT2-related keywords

      case ('NEV','NEVP','PCNE','PC-N','PC')
        Input%Hzero = 'DYALL'

      case ('SC','SCNE','SC-N')
        Input%Hzero = 'DYALL'
        Input%SCPROP = .true.

      case ('NOPC')
        Input%DOPC = .false.

      case ('NOSC')
        Input%DOSC = .false.

      case ('SCTH')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        read(Line,*,iostat=iError) Input%SC_thres
        if (iError /= 0) call IOError(Line)

      case ('SCPF')
        if (.not. next_non_comment(LuIn,Line)) call EOFError(Line)
        call StdFmt(Line,Input%SCPF)

      ! OBSOLETE KEYWORDS

      case ('GRAD')
        call WarningMessage(2,'Obsolete keyword: '//Command)
        call Quit_OnUserError()

      case ('NOTR')
        call WarningMessage(2,'Obsolete keyword: '//Command)
        call Quit_OnUserError()

      case ('JACO')
        call WarningMessage(2,'Obsolete keyword: '//Command)
        call Quit_OnUserError()

      case ('EXTR')
        call WarningMessage(2,'Obsolete keyword: '//Command)
        call Quit_OnUserError()

      case ('QLQR')
        call WarningMessage(2,'Obsolete keyword: '//Command)
        call Quit_OnUserError()

      case ('NATU')
        call WarningMessage(2,'Obsolete keyword: '//Command)
        call Quit_OnUserError()

      case ('MOLO')
        call WarningMessage(2,'Obsolete keyword: '//Command)
        call Quit_OnUserError()

      ! DONE WITH READING INPUT

      case ('END')
        exit

      ! NO MATCH FOUND, UNKOWN KEYWORD

      case default
        call WarningMessage(2,'Unrecognized keyword: '//Command)
        call Quit_OnUserError()

    end select

  end do ! end of reading loop

  ! FULLpcg: the standard PCG over all cases instead of the Schur solver (the default)
  if (FullPCG) then
    if (SchurKey) then
      call WarningMessage(2,'SCHUr and FULLpcg cannot be used together')
      call Quit_OnUserError()
    end if
    if (Input%SchurSGS) then
      call WarningMessage(2,'SGSPrec and FULLpcg cannot be used together')
      call Quit_OnUserError()
    end if
    Input%Schur = .false.
  end if

  ! The vector store: VECMem and VECDisk exclude each other
  if (Input%VecMem .and. Input%VecDisk) then
    call WarningMessage(2,'VECMem and VECDisk cannot be used together')
    call Quit_OnUserError()
  end if

  ! The DMRG code must be compiled in
  select case (Input%DMRG_Code)
    case ('block')
      if (.not. Block_Available) call Not_Compiled('CUMUlant (Block)','BLOCK')
    case ('chemps2')
      if (.not. CheMPS2_Available) call Not_Compiled('CHEMps2','CHEMPS2')
    case ('qcmaquis')
      if (.not. QCMaquis_Available) call Not_Compiled('DMRG (QCMaquis)','DMRG')
  end select
  ! Check if nState>1
  if (dochemps2 .and. (nStates > 1)) then
    write(u6,*) 'CHEMPS2> Only State Specific calculation supported'
    call Quit_OnUserError()
  end if
  if (Input%DoApproRDM .and. (.not. dochemps2)) then
    write(u6,*) 'CHEMPS2> CHCU requires the CHEM keyword'
    call Quit_OnUserError()
  end if

  if (DoFCIQMC .and. (nStates > 1)) then
    write(u6,*) 'FCIQMC supports only state-specific CASPT2.'
    write(u6,*) 'You requested '//str(nStates)//' states.'
    write(u6,*) 'Consult the manual for the keyword "Multistate".'
    call Quit_OnUserError()
  end if

  call mma_deallocate(Line)

end subroutine readin_CASPT2

subroutine CleanUp_Input()

  if (allocated(Input)) then
    call mma_deallocate(Input%MultGroup%A,safe='*')
    call mma_deallocate(Input%XMulGroup%A,safe='*')
    call mma_deallocate(Input%RMulGroup%A,safe='*')
    call mma_deallocate(Input%NamFro,safe='*')
    call mma_deallocate(Input%nFro,safe='*')
    call mma_deallocate(Input%nDel,safe='*')
    call mma_deallocate(Input%Heff,safe='*')
    ! The input structure itself is a scalar, allocated outside mma
    deallocate(Input)
  end if

end subroutine CleanUp_Input

subroutine IOError(line)

  character(len=*), intent(in) :: line

  call WarningMessage(2,'I/O error when reading line.')
  write(u6,*) 'Last line read from input: ',line
  call Quit_OnUserError()

end subroutine IOError

subroutine Not_Compiled(Keyword,Option)

  character(len=*), intent(in) :: Keyword, Option

  call WarningMessage(2,'Error in input processing.')
  write(u6,*) 'The keyword '//Keyword//' needs a DMRG code that was not compiled in ('//Option//'=OFF).'
  call Quit_OnUserError()

end subroutine Not_Compiled

subroutine EOFError(line)

  character(len=*), intent(in) :: line

  call WarningMessage(2,'Premature end of input file.')
  write(u6,*) 'Last line read from input: ',line
  call Quit_OnUserError()

end subroutine EOFError

subroutine StatesError(line)

  character(len=*), intent(in) :: line

  call WarningMessage(2,'Number of XMULT or RMULT states must be > 1.')
  write(u6,*) 'Last line read from input: ',line
  call Quit_OnUserError()

end subroutine StatesError

subroutine MultError(line)

  character(len=*), intent(in) :: line

  call WarningMessage(2,'Number of MULT states must be > 0.')
  write(u6,*) 'Last line read from input: ',line
  call Quit_OnUserError()

end subroutine MultError

end module InputData
