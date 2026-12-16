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

module motra_global

use Molcas, only: LenIn, MxSym
use Definitions, only: wp, iwp

implicit none
private

!----------------------------------------------------------------------*
! Allocate space to store the system description                       *
!----------------------------------------------------------------------*
! nBas, nDel, nFro, nOrb, nSym, PotNuc, BsLbl
!----------------------------------------------------------------------*
! Allocate space to store the MO-coefficients and occupations          *
!----------------------------------------------------------------------*
! CMO, HOne, Kine, Occ, Ovlp
! Occ is never allocated?
!----------------------------------------------------------------------*
! Allocate space to store the one-electron inntegral file header and   *
! the header of the input source of MO coefficients                    *
!----------------------------------------------------------------------*
! VecTit, Header
!----------------------------------------------------------------------*
! Allocate space to store the title                                    *
!----------------------------------------------------------------------*
! nTit, Title
!----------------------------------------------------------------------*
! Allocate space to store logical switches for routing and printing    *
!----------------------------------------------------------------------*
! Debug, iAutoCut, ihdf5, iOneOnly, iPrint, iRFpert, iVecTyp
!----------------------------------------------------------------------*
! Save cutting threshold for AUTO cut option                           *
!----------------------------------------------------------------------*
! CutThrs
!----------------------------------------------------------------------*
! Store file names and unit numbers.                                   *
!----------------------------------------------------------------------*
! InpOrb, JobIph: Input files for MO coefficients
! TwoAO:          two-electron integrals in AO basis
! OneMO, TwoMO:   one- and two-electron integrals in MO basis
! Half:           half transformed two-electron integrals
!----------------------------------------------------------------------*
! Option to skip orthogonalization in motra, required for GronOR runs  *
!----------------------------------------------------------------------*
! iortho

integer(kind=iwp), parameter :: MxTit = 1
integer(kind=iwp) :: Debug, IAD13, iAutoCut, iCTonly, iDoInt, ihdf5, iOneOnly, iortho, iPrint, iRFpert, ISP, ISQ, ISR, ISS, &
                     iVecTyp, LMOP, LMOQ, LMOR, LMOS, LTUVX, LuHalf, LuInpOrb, LuJobIph, LuOneMO, LuTwoAO, LuTwoMO, n2max, &
                     nBas(mxSym), NBP, NBPQ, NBQ, NBR, NBRS, NBS, nDel(mxSym), nFro(mxSym), NOP, NOQ, NOR, nOrb(mxSym), nOrbt, &
                     nOrbtt, NOS, NOVX, nSym, nTit, nTot1, nTot2
real(kind=wp) :: CutThrs(mxSym), PotNuc
character(len=180) :: FnInpOrb, FnJobIph
character(len=144) :: Header
character(len=80) :: VecTit
character(len=72) :: Title(mxTit)
character(len=8) :: FnHalf, FnOneMO, FnTwoAO, FnTwoMO
real(kind=wp), allocatable :: CMO(:), HOne(:), Kine(:), Occ(:), Ovlp(:)
character(len=LenIn+8), allocatable :: BsLbl(:)

public :: BsLbl, CMO, CutThrs, Debug, FnHalf, FnInpOrb, FnJobIph, FnOneMO, FnTwoAO, FnTwoMO, Header, HOne, IAD13, iAutoCut, &
          iCTonly, iDoInt, ihdf5, iOneOnly, iortho, iPrint, iRFpert, ISP, ISQ, ISR, ISS, iVecTyp, Kine, LMOP, LMOQ, LMOR, LMOS, &
          LTUVX, LuHalf, LuInpOrb, LuJobIph, LuOneMO, LuTwoAO, LuTwoMO, MxTit, N2MAX, nBas, NBP, NBPQ, NBQ, NBR, NBRS, NBS, nDel, &
          nFro, NOP, NOQ, NOR, nOrb, nOrbt, nOrbtt, NOS, NOVX, nSym, nTit, nTot1, nTot2, Occ, Ovlp, PotNuc, Title, VecTit

end module motra_global
