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

module rasscf_global

use Molcas, only: LenIn, MxAct, MxOrb, MxRoot
use RASDim, only: MxIter, MxRef
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
private

integer(kind=iwp), parameter :: ITRIM = mxAct*(mxAct+1)/2, MAXALTER = 16

integer(kind=iwp) :: hfocc(mxact), hRoots, IADR15(30), iAlphaBeta, IBLB(8), IBLBM, ICI(mxRoot,mxRef), ICICH, ICICP, iCIonly, &
                     ICIRFROOT, ICIRST, ICMSIterMax, ICMSIterMin, ICMSP, IEXPAND, IFORDE, INOCALC, INVEC, iOrbOnly, iOrbTyp, &
                     IORDEM, iOverwr, IPCMROOT, IPR, IPT2, iRlxRoot, IROOT(mxRoot), IRotPsi, ISAVE_EXP, ISCF, ISPDEN, ISTORD(9), &
                     ISTORP(9), ISUPSM, ISYMBB, ITCORE, ITER, ITERCI, ITERSX, ITMAX, iToc(64), IXMSP, IXSYM(mxOrb), IZROT(ITRIM), &
                     JBLB(8), JBLBM, JCJ(mxRoot,mxRef), KTIGHT, LOWMS, LROOTS, MALTER(MAXALTER,3), MAXIT, MAXJT, MAXORBOUT, &
                     MxDMRG, n_Det, n_keep, NAC, NACPAR, NACPR2, NALTER, NCRVEC, NDIMSX, NewFock, NFINT, NFR, NIN, NO2M, NORBT, &
                     NQUNE, NROOT, NROOTS, NSEC, NTIT, NTOT3, NTOT4
integer(kind=iwp), allocatable :: CleanMask(:)
real(kind=wp) :: CBLB(8), CBLBM = Zero, CCI(mxRoot,mxRef), CMAX, CMSThreshold, CONV(6,mxIter+2), CoreShift, DE, E2act, &
                 ECAS = Zero, EMY, ENER(mxRoot,mxIter+2), ESX, ExFac, FDIAG(mxOrb) = Zero, HALFQ = Zero, HALFQ1 = Zero, LVSHFT, &
                 POTNUC, PRETHR, PROTHR, PRWTHR, RLXGRD, ROTMAX, S, SXDAMP, SXSHFT = Zero, THFACT, THRE, THREN, THRSX, THRTE, &
                 TMIN, Tot_Charge, Tot_El_Charge, Tot_Nuc_Charge, VIA = Zero, VIA_DFT = Zero, WEIGHT(mxRoot)
logical(kind=iwp) :: DoBlockDMRG, doDMRG, DOFCIDUMP, IfCRPR, kIvo, l_casdft, Lowdin_On, lSquare, NonEq, RFpert, &
                     Start_Vectors
! RASSCF's CI vector and Davidson dimensions (formerly in general_data):
! NCONF the length of the CI vector of the wave-function method in use (the
! CSFs of the CI symmetry, CI_Lib_Space(1)%nCSF(STSYM), for the CI libraries; 1 or 0
! for DMRG, NECI, CC-CI, FCIQMC), NDET the length of the Davidson scratch
! (the determinant dimension of the CI back end, CI_Lib_Space(1)%nDet), NSEL the
! size of the explicit subspace (keyword SDAV, capped by the CI interface)
integer(kind=iwp) :: NCONF, NDET, NSEL
public :: NCONF, NDET, NSEL
character(len=LenIn+8) :: BName(mxOrb)
character(len=256) :: CMSStartMat
character(len=80) :: KSDFT, KSDFT_TEMP, TITLE(18)
character(len=8) :: IPHNAME, OutFmt1, OutFmt2, PURIFY, SXSEL
character(len=4) :: DFTFOCK
character(len=3) :: QNUPDT
character(len=2) :: HEADER(72), QNSTEP
real(kind=wp), allocatable :: CRPROJ(:), CRVEC(:)

public :: BName, CBLB, CBLBM, CCI, CleanMask, CMAX, CMSStartMat, CMSThreshold, CONV, CoreShift, CRPROJ, CRVEC, DE, DFTFOCK, &
          DoBlockDMRG, doDMRG, DOFCIDUMP, E2act, ECAS, EMY, ENER, ESX, ExFac, FDIAG, HALFQ, HALFQ1, HEADER, hfocc, hRoots, &
          IADR15, iAlphaBeta, IBLB, IBLBM, ICI, ICICH, ICICP, iCIonly, ICIRFROOT, ICIRST, ICMSIterMax, ICMSIterMin, ICMSP, &
          IEXPAND, IfCRPR, IFORDE, INOCALC, INVEC, iOrbOnly, iOrbTyp, IORDEM, iOverwr, IPCMROOT, IPHNAME, IPR, IPT2, iRlxRoot, &
          IROOT, IRotPsi, ISAVE_EXP, ISCF, ISPDEN, ISTORD, ISTORP, ISUPSM, ISYMBB, ITCORE, ITER, ITERCI, ITERSX, ITMAX, iToc, &
          IXMSP, IXSYM, IZROT, JBLB, JBLBM, JCJ, kIvo, KSDFT, KSDFT_TEMP, KTIGHT, l_casdft, Lowdin_On, LOWMS, LROOTS, lSquare, &
          LVSHFT, MALTER, MAXALTER, MAXIT, MAXJT, MAXORBOUT, MxDMRG, n_Det, n_keep, NAC, NACPAR, NACPR2, NALTER, NCRVEC, NDIMSX, &
          NewFock, NFINT, NFR, NIN, NO2M, NonEq, NORBT, NQUNE, NROOT, NROOTS, NSEC, NTIT, NTOT3, NTOT4, OutFmt1, OutFmt2, &
          POTNUC, PRETHR, PROTHR, PRWTHR, PURIFY, QNSTEP, QNUPDT, RFpert, RLXGRD, ROTMAX, S, Start_Vectors, SXDAMP, SXSEL, SXSHFT, &
          THFACT, THRE, THREN, THRSX, THRTE, TITLE, TMIN, Tot_Charge, Tot_El_Charge, Tot_Nuc_Charge, VIA, VIA_DFT, WEIGHT

! DMRG/SHCI back-end settings. Declared in every build; they are only
! used when the corresponding back-end is selected (see DMRG_Backends).

! QCMaquis
integer(kind=iwp) :: MPSCompressM = 0
logical(kind=iwp) :: DoDelChk = .false., domcpdftDMRG = .false., DoNEVPT2Prep = .false., twordm_qcm = .false.
real(kind=wp), allocatable :: RF1(:), RF2(:)

! CheMPS2
integer(kind=iwp) :: chemps2_lrestart = 0, max_canonical = 0, max_sweep = 0
real(kind=wp) :: chemps2_blb = Zero, chemps2_noise = Zero, davidson_tol = Zero
logical(kind=iwp) :: chemps2_can = .false., chemps2_no4rdm = .false., chemps2_restart = .false.

! Block and CheMPS2
logical(kind=iwp) :: Do3RDM = .false.

! Dice
integer(kind=iwp) :: dice_iter = 0, dice_sampleN = 0, nref_dice = 0
real(kind=wp) :: dice_eps1 = Zero, dice_eps2 = Zero
logical(kind=iwp) :: dice_restart = .false., dice_stoc = .false.
character(len=500) :: diceocc(20) = ''

public :: chemps2_blb, chemps2_can, chemps2_lrestart, chemps2_no4rdm, chemps2_noise, chemps2_restart, davidson_tol, dice_eps1, &
          dice_eps2, dice_iter, dice_restart, dice_sampleN, dice_stoc, diceocc, Do3RDM, DoDelChk, domcpdftDMRG, DoNEVPT2Prep, &
          max_canonical, max_sweep, MPSCompressM, nref_dice, RF1, RF2, twordm_qcm

end module rasscf_global
