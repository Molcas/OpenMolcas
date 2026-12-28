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

module CASPT2_Module

use Molcas, only: LenIn, MxAct, MxBas, MxGAS, MxIna, MxLev, MxOrb, MxRoot
use RASDim, only: MxTit
use Definitions, only: wp, iwp

implicit none
private

integer(kind=iwp), parameter :: MXCASE = 13, MxExt = MxBas-MxAct, MxState = MxRoot

integer(kind=iwp) :: DWTYPE, IAD1M(64), IADR10(64,2), IASYM(MxAct), IEOF1M, IEXTIS(MXEXT), IFQCAN, IINAIS(MxIna), IISYM(MxIna), &
                     IOFFRHS(8,MXCASE), iRlxRoot, IROOT(MxRoot), ISCF, JSTATE, LROOTS, MAXIT, MSTATE(MXSTATE), MXCI, NAES(8), &
                     NAGEB(8), NAGEBES(8), NAGTB(8), NAGTBES(8), NAMX, NASHT, NASUP(8,MXCASE), NBAS(8), NBAST, NBMX, NBSQT, &
                     NBTCH(8), NBTCHES(8), NBTRI, NCASES, NCONF, NDEL(8), NDELT, NDET, NEXCES(8,MXCASE), NFRO(8), NFROT, NG1, NG2, &
                     NG3, NG3TOT, NGROUP, NGROUPSTATE(MXSTATE), NIAES(8), NIES(8), NIGEJ(8), NIGEJES(8), NIGTJ(8), NIGTJES(8), &
                     NIMX, NINABX, NINDEP(8,MXCASE), NISH(8), NISHT, NISUP(8,MXCASE), NLYGROUP, NLYROOT, NOMX, NORB(8), NORBT, &
                     NOSH(8), NOSQT, NOTRI, NRAS1(8), NRAS1T, NRAS2(8), NRAS2T, NRAS3(8), NRAS3T, NROOTS, NSECBX, NSES(8), NSMX, &
                     NSSH(8), NSSHT, NSTATE, NSYM, NTGEU(8), NTGEUES(8), NTGTU(8), NTGTUES(8), NTU(8), NTUES(8), NTUV(8), &
                     NTUVES(8), ROOT2STATE(MxRoot)
real(kind=wp) :: CITHR, CPUDIA, CPUEIG, CPUFG3, CPUFMB, CPUGIN, CPUGRD, CPUINT, CPULCS, CPUNAD, CPUOVL, CPUPCG, CPUPRP, CPUPT2, &
                 CPURHS, CPUSBM, CPUSCA, CPUSER, CPUSGM, CPUSIN, CPUVEC, DENORM, E2CORR, E2TOT, EASUM, ENERGY(MXSTATE), &
                 EPS(MXORB), EPSA(MxAct), EPSE(MXEXT), EPSI(MxIna), EREF, ERFSELF, ETA(MXLEV), POTNUC, REFENE(MXSTATE), RNORM, &
                 THRCONV, THRENE, THROCC, THRSHN, THRSHS, TIODIA, TIOEIG, TIOFG3, TIOFMB, TIOGIN, TIOGRD, TIOINT, TIOLCS, TIONAD, &
                 TIOOVL, TIOPCG, TIOPRP, TIOPT2, TIORHS, TIOSBM, TIOSCA, TIOSER, TIOSGM, TIOSIN, TIOVEC, ZETA
logical(kind=iwp) :: DMRG, DoCumulant, G1SECIN, IfChol, IFDENS, IFDORTHO, IFDW, IFMIX, IFMSCOUP, IFPROP, IFRMS, IFSADREF, IFXMS, &
                     JMS, PRORB, PRSD, RFPERT, RHSDIRECT
! Active partitions of the reference CI space, per symmetry: NAPART partitions with NAPORB(k,iSym)
! orbitals (RAS: RAS1, RAS2, RAS3; GAS reference, GASREF: the GAS spaces of the CI-space record).
! The pseudo-canonical orbitals and the CI transformation are blocked by them.
integer(kind=iwp) :: NAPART, NAPORB(MxGAS,8)
logical(kind=iwp) :: GASREF
character(len=LenIn+8) :: BNAME(2*MXORB)
character(len=32) :: HZERO
character(len=12) :: CPT2Method, PT2Method
character(len=8) :: BMATRIX, BSPECT, BTRANS, CLAB10(64), FOCKTYPE, ISNAM(MXEXT), ORBIN, ORBNAM(MXORB), OUTFMT, SDECOM, SMATRIX
character(len=4) :: TITLE(18,MxTit)
character(len=2) :: HEADER(72)
character(len=*), parameter :: CASES(MXCASE) = [character(len=8) :: 'VJTU','VJTIP','VJTIM','ATVX','AIVX','VJAIP','VJAIM', &
                                                                    'BVATP','BVATM','BJATP','BJATM','BJAIP','BJAIM']

public :: BMATRIX, BNAME, BSPECT, BTRANS, CASES, CITHR, CLAB10, CPT2Method, CPUDIA, CPUEIG, CPUFG3, CPUFMB, CPUGIN, CPUGRD, &
          CPUINT, CPULCS, CPUNAD, CPUOVL, CPUPCG, CPUPRP, CPUPT2, CPURHS, CPUSBM, CPUSCA, CPUSER, CPUSGM, CPUSIN, CPUVEC, DENORM, &
          DMRG, DoCumulant, DWTYPE, E2CORR, E2TOT, EASUM, ENERGY, EPS, EPSA, EPSE, EPSI, EREF, ERFSELF, ETA, FOCKTYPE, G1SECIN, &
          GASREF, HEADER, HZERO, IAD1M, IADR10, IASYM, IEOF1M, IEXTIS, IfChol, IFDENS, IFDORTHO, IFDW, IFMIX, IFMSCOUP, IFPROP, &
          IFQCAN, IFRMS, IFSADREF, IFXMS, IINAIS, IISYM, IOFFRHS, iRlxRoot, IROOT, ISCF, ISNAM, JMS, JSTATE, LROOTS, MAXIT, &
          MSTATE, MXCASE, MXCI, MXEXT, NAES, NAGEB, NAGEBES, NAGTB, NAGTBES, NAMX, NAPART, NAPORB, NASHT, NASUP, NBAS, NBAST, &
          NBMX, NBSQT, NBTCH, NBTCHES, NBTRI, NCASES, NCONF, NDEL, NDELT, NDET, NEXCES, NFRO, NFROT, NG1, NG2, NG3, NG3TOT, &
          NGROUP, NGROUPSTATE, NIAES, NIES, NIGEJ, NIGEJES, NIGTJ, NIGTJES, NIMX, NINABX, NINDEP, NISH, NISHT, NISUP, NLYGROUP, &
          NLYROOT, NOMX, NORB, NORBT, NOSH, NOSQT, NOTRI, NRAS1, NRAS1T, NRAS2, NRAS2T, NRAS3, NRAS3T, NROOTS, NSECBX, NSES, NSMX, &
          NSSH, NSSHT, NSTATE, NSYM, NTGEU, NTGEUES, NTGTU, NTGTUES, NTU, NTUES, NTUV, NTUVES, ORBIN, ORBNAM, OUTFMT, POTNUC, &
          PRORB, PRSD, PT2Method, REFENE, RFPERT, RHSDIRECT, RNORM, ROOT2STATE, SDECOM, SMATRIX, THRCONV, THRENE, THROCC, THRSHN, &
          THRSHS, TIODIA, TIOEIG, TIOFG3, TIOFMB, TIOGIN, TIOGRD, TIOINT, TIOLCS, TIONAD, TIOOVL, TIOPCG, TIOPRP, TIOPT2, TIORHS, &
          TIOSBM, TIOSCA, TIOSER, TIOSGM, TIOSIN, TIOVEC, TITLE, ZETA

end module CASPT2_Module
