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

module espf_global

use Definitions, only: wp, iwp
use Constants, only: Zero, One, Angstrom

implicit none
private

integer(kind=iwp), parameter :: MxExtPotComp = 10

!----------------------------------------------------------------------!
! Run settings. ESPF.DATA remains the persistent copy across module     !
! invocations and restarts; the variables below are the in-process      !
! cache of them (set by ReadIn_ESPF, or read once from ESPF.DATA by     !
! h1_espf/espf_analysis thanks to lESPFDataRead).                      !
!----------------------------------------------------------------------!

integer(kind=iwp) :: nLebPt = 110      ! Lebedev rule (approx. points per sphere)
integer(kind=iwp) :: MltOrd = 1        ! internal multipole order: 1 = charges, 4 = charges+dipoles
integer(kind=iwp) :: nMult = 0         ! MltOrd*nAtQM
integer(kind=iwp) :: iGrdTyp = 3       ! grid type: 1 = PNT, 3 = LEBEDEV
integer(kind=iwp) :: iRMax = 3         ! number of grid spheres per QM atom
integer(kind=iwp) :: nGrdPt = 0        ! number of grid points
integer(kind=iwp) :: nAtMM = 0         ! number of MM atoms
integer(kind=iwp) :: nAtQM = 0         ! number of QM atoms
real(kind=wp)    :: DeltaR = One/Angstrom   ! radial grid spacing (bohr)

!----------------------------------------------------------------------!
! Flags                                                                 !
!----------------------------------------------------------------------!

logical(kind=iwp) :: Forces = .false.      ! gradient run
logical(kind=iwp) :: DoTinker = .false.    ! Tinker QM/MM interface
logical(kind=iwp) :: lMorok = .false.      ! Morokuma scheme
logical(kind=iwp) :: DoCEFld = .false.     ! constant electric field
logical(kind=iwp) :: DynExtPot = .false.   ! fully coupled QM/MM (microiterations)
logical(kind=iwp) :: Show_espf = .false.   ! print ESPF.DATA
logical(kind=iwp) :: DoQCon = .true.       ! total charge enforcement (on by default, NOQCON keyword to switch off)
logical(kind=iwp) :: lESPFDataRead = .false.   ! settings cached from ESPF.DATA in this process

!----------------------------------------------------------------------!
! Total molecular charge enforcement (charge-conserving ESPF operator,  !
! Huix-Rotllant & Ferre, J. Chem. Theory Comput. 17, 538 (2021),        !
! section II.C):                                                        !
! PhiAv = average external potential on the QM atoms, sum_A phi_A/N_QM !
!         (set by InitB, zero when DoQCon is off)                       !
! N_el  = number of electrons of the QM subsystem, Tr(P S)             !
! dQ    = per-atom charge correction (eq. 24), set by espf_mltp        !
!----------------------------------------------------------------------!

real(kind=wp) :: PhiAv = Zero
real(kind=wp) :: N_el = Zero
real(kind=wp) :: dQ = Zero

!----------------------------------------------------------------------!
! Smooth Lebedev grid weights. The hard vdW cutoff in LebGrid makes    !
! nGrdPt geometry-dependent and produces jumps in finite-difference    !
! energies. Instead, every candidate Lebedev point gets a weight      !
!   w_p = prod_A F((|r_p-r_A|-R_A)/sigma),  F(x)=0.5*(1+erf(x))      !
! so that points deep inside any QM vdW sphere have w_p=0 and points   !
! outside have w_p=1. Points with w_p <= GridWMin are still discarded,  !
! but the discarded contribution is below GridWMin and therefore      !
! negligible. LebW/LebDW are the weights and their Cartesian         !
! derivatives; they are allocated only for iGrdTyp == 3.                 !
!----------------------------------------------------------------------!

real(kind=wp), parameter :: GridSmoothSigma = 0.10_wp/Angstrom   ! 0.10 angstrom, in bohr
real(kind=wp), parameter :: GridWMin = 1.0e-12_wp
real(kind=wp), allocatable :: LebW(:)        ! (nGrdPt)
real(kind=wp), allocatable :: LebDW(:,:,:)  ! (nGrdPt,3,nAtQM)

public :: MxExtPotComp, nLebPt, MltOrd, nMult, iGrdTyp, iRMax, nGrdPt, nAtMM, nAtQM, DeltaR
public :: Forces, DoTinker, lMorok, DoCEFld, DynExtPot, Show_espf, DoQCon, lESPFDataRead
public :: PhiAv, N_el, dQ
public :: GridSmoothSigma, GridWMin, LebW, LebDW

end module espf_global
