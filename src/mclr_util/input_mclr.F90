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

module Input_MCLR

! nConf                 : Number of configurations in state sym
! nAtoms                : Guess
! lRoots                : State from CASSCF
! nRoots                : nr of states from CASSCF
! nBas                  : Number of basis functions
! nOrb                  : Number of basis functions
! nFro                  : Nr of frozen orb (not allowed)
! nDel                  : Nr of deleted orbitals (not allowed)
! nSkip                 : Not active
! iRoot                 : nonono
! iPt2                  : CASPT2 orbitals
! iMethod               : 1=SCF 2=RASSCF  RELAX
! niter                 : Max number of iterations
! nDisp                 : Total number of perturbations
! nCSF                  : Number of CSFs in diff symmetries
! kprint                : print level
! iBreak                : Break criteria
! LuAChoVec             : Unit for storage of half-transformed Cho vectors
! LuIChoVec             : Unit for storage of half-transformed Cho vectors
! LuChoInt              : Unit for storage of integrals (ii|ab)
! Perturbation          : The type of perturbation
! AtLbl                 : Label on Atom    ONEINT
! chirr                 : Irreps
! lCalc                 : True: the perturbation should be calculated
! CASINT                : CASPT2 type integrals
! fail                  : Calculation didnt converge
! Timedep               : Time-dependent calculation
! iMCPD                 : CAS-PDFT calculation
! iMSPD                 : MS-PDFT calculation
! McKinley              : Input read from McKinley True if MCKINT exists
! PT2                   : Read in RHS from CASPT2
! double                : Double isotope substitutions
! newCho                : Switch to the new Cholesky algorithm
! ChoNoCache            : ChoFock without the cache of the inactive half-transformed vectors (NOCAche)
! PotNuc, ERASSCF, ESCF : Energies
! Eps                   : The threshold for PCG
! rin_ene               : Inactive energy
! Omega                 : Frequency of the time-dependent perturbation
! UserP, UserT          : User-defined Temperatures and Pressure
!
! nTPert
! ======
!
! MCKINT or rdinp
!
! Bit 1 Triplet operator (spin-dependent perturbation; no longer supported, must be 0)
! Bit 2 One electron contribution to perturbation (1=true)
! Bit 3 Two electron contribution to perturbation (1=true)
! Bit 4 Connection contribution to perturbation (1=true)
! Bit 5 McKinley(1) Seward(0)

use Molcas, only: LenIn, MxAtom, MxRoot, MxSym
use RASDim, only: MxTit
use Definitions, only: wp, iwp

implicit none
private

integer(kind=iwp), parameter :: itociph = 64, mxPer = 255

integer(kind=iwp) :: iaddressQDAT, iBreak, iMethod, iPt2, iRoot(mxRoot), iToc(itociph), kprint, lRoots, LuAChoVec(8), LuChoInt(2), &
                     LuIChoVec(8), mTit, nAtoms, nBas(mxSym), nConf, nCSF(8), nDel(mxSym), nDisp, nFro(mxSym), NIRREP, niter, &
                     nOrb(mxSym), nRoots, nSkip(mxSym), nsRot, ntAsh, ntAsqr, ntAtri, ntBas, ntBsqr, ntBtri, ntIsh, ntIsqr, &
                     ntItri, nTPert(mxPer), nUserPT
real(kind=wp) :: Coor(3,MxAtom), Eps, ERASSCF(mxroot), ESCF, Omega, PotNuc, rin_ene, UserP, UserT(64), Weight(mxroot)
logical(kind=iwp) :: CASINT, ChoNoCache, ColdStart, debug, double, fail, iMCPD, iMSPD, lCalc(3*MxAtom+3), lSave, McKinley, newCho, &
                     page, PT2, RASSI, Timedep, TwoStep
character(len=LenIn) :: AtLbl(MxAtom)
character(len=72) :: Header1I(2), HeaderJP(2), TitleJp(mxTit)
character(len=16) :: Perturbation
character(len=8) :: TitleIN(180)
character(len=4) :: StepType
! the CI library (keyword CILIbrary): SGUGA (default), LUCIA (MCLR's copy of Lucia) or FAROALD
character(len=8) :: CILib = 'SGUGA'
character(len=3) :: chirr(8)

public :: AtLbl, CASINT, chirr, ChoNoCache, CILib, ColdStart, Coor, debug, double, Eps, ERASSCF, ESCF, fail, Header1I, HeaderJP, &
          iaddressQDAT, iBreak, iMCPD, iMethod, iMSPD, iPt2, iRoot, iToc, itociph, kprint, lCalc, lRoots, lSave, LuAChoVec, &
          LuChoInt, LuIChoVec, McKinley, mTit, nAtoms, nBas, nConf, nCSF, nDel, nDisp, newCho, nFro, NIRREP, niter, nOrb, nRoots, &
          nSkip, nsRot, ntAsh, ntAsqr, ntAtri, ntBas, ntBsqr, ntBtri, ntIsh, ntIsqr, ntItri, nTPert, nUserPT, Omega, page, &
          Perturbation, PotNuc, PT2, RASSI, rin_ene, StepType, Timedep, TitleIN, TitleJp, TwoStep, UserP, UserT, Weight

end module Input_MCLR
