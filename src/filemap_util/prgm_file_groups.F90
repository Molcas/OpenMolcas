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
! Copyright (C) 2026, Vladislav Kochetov                               *
!***********************************************************************

! Groups of file entries shared between several modules

module Prgm_File_Groups

use Prgm_File_Types, only: BASE_CURRDIR, BASE_GEODIR, BASE_MOLCAS, BASE_TEMPLATE, BASE_WORKDIR, FileEntry, MULTI_APPEND, &
                           MULTI_INSERT

implicit none
private

public :: Grp_Global
public :: Grp_AOInts
public :: Grp_ChoInts
public :: Grp_ChoFiles
public :: Grp_ChoTmpFiles
public :: Grp_DkhFiles
public :: Grp_GradFiles
public :: Grp_EspfFiles
public :: Grp_MoldenFiles
public :: Grp_FreqFiles
public :: Grp_ScfFiles
public :: Grp_RysFiles
public :: Grp_WfnFiles
public :: Grp_SlapafFiles
public :: Grp_McpdftFiles
public :: Grp_Mp2RiDens
public :: Grp_ChemPS2Files
public :: Grp_SewInts
#ifdef _HAVE_EXTRA_
public :: Grp_FindSym
#endif
public :: Grp_GeoCommon
public :: Grp_GeoData
public :: Grp_Orbitals
public :: Grp_RasscfFiles
public :: Grp_StateInteraction
public :: Grp_AnisoPlots

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.

! always applied, regardless of module
type(FileEntry), parameter :: Grp_Global(13) = &
                              [FileEntry('molcas_info','molcas_info',BASE_WORKDIR), &
                               FileEntry('molcas.env','molcas.env',BASE_WORKDIR), &
                               FileEntry('xmldump','xmldump',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('RUNFILE','$Project$SubProject.RunFile',BASE_WORKDIR), &
                               FileEntry('RUNTMP','$Project.RunFileTmp',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('GRIDFILE','$Project.GridFile',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('RUNOLD','$Project$SubProject.RunOld',BASE_WORKDIR), &
                               FileEntry('RUNBACK','$Project$SubProject.RunBack',BASE_WORKDIR), &
                               FileEntry('RUNBCK2','$Project$SubProject.RunBack2',BASE_WORKDIR), &
                               FileEntry('status','$Project.status',BASE_CURRDIR), &
                               FileEntry('ISODATA','data/isotope_data.txt',BASE_MOLCAS,Writable=.false.), &
                               FileEntry('FUNCDATA','data/functionals.txt',BASE_MOLCAS,Writable=.false.), &
                               FileEntry('SPINDATA','data/spin_data.txt',BASE_MOLCAS,Writable=.false.)]

type(FileEntry), parameter :: Grp_AOInts(2) = &
                              [FileEntry('ORDINT','$Project.OrdInt',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('ONEINT','$Project.OneInt',BASE_WORKDIR,Multi=MULTI_APPEND)]

type(FileEntry), parameter :: Grp_ChoInts(11) = &
                              [FileEntry('CHODIAG','$Project.ChDiag',BASE_WORKDIR), &
                               FileEntry('CHOMAP','$Project.ChMap',BASE_WORKDIR), &
                               FileEntry('CHORST','$Project.ChRst',BASE_WORKDIR), &
                               FileEntry('CHRED','$Project.ChRed',BASE_WORKDIR), &
                               FileEntry('CHOSEL','$Project.ChSel',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('CHVEC','$Project.ChVec',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('CHFV','$Project.ChFV',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('CHRSTL','$Project.ChRstL',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('CHRDL','$Project.ChRdL',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('CHVCL','$Project.ChVcL',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('VTMP','$Project.Vtmp',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.)]

type(FileEntry), parameter :: Grp_ChoFiles(3) = &
                              [FileEntry('AVEC','$Project.AVec',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('AMAT','$Project.AMat',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('QVEC','$Project.QVec',BASE_WORKDIR,Multi=MULTI_APPEND)]

type(FileEntry), parameter :: Grp_ChoTmpFiles(4) = &
                              [FileEntry('ABLOCKS','purge.A-Blocks',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('QMAT','purge.QMat',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('ZMAT','purge.ZMat',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('RVEC','purge.RVec',BASE_WORKDIR,Multi=MULTI_APPEND)]

type(FileEntry), parameter :: Grp_DkhFiles(3) = &
                              [FileEntry('dbgout.','$Project.DbgOut.',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('dkhops.','$Project.DKHOps.',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('DKHMX','$Project.DKHMX',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.)]

type(FileEntry), parameter :: Grp_GradFiles(1) = &
                              [FileEntry('GRADS','$Project.Grads',BASE_WORKDIR)]

type(FileEntry), parameter :: Grp_EspfFiles(8) = &
                              [FileEntry('ESPF.DATA','$Project.Espf.Data',BASE_WORKDIR), &
                               FileEntry('ESPF.EXTPOT','$Project.Espf.ExtPot',BASE_WORKDIR), &
                               FileEntry('QMMM','$Project.qmmm',BASE_WORKDIR), &
                               FileEntry('TINKER.XYZ','$Project.xyz',BASE_WORKDIR), &
                               FileEntry('TINKER.KEY','$Project.key',BASE_WORKDIR), &
                               FileEntry('TINKER.LOG','$Project.Tinker.log',BASE_WORKDIR), &
                               FileEntry('GMX.XYZ','$Project.gmx.xyz',BASE_WORKDIR), &
                               FileEntry('GMX.LOG','$Project.gmx.log',BASE_WORKDIR)]

type(FileEntry), parameter :: Grp_MoldenFiles(16) = &
                              [FileEntry('MD_GSS','$Project$SubProject.guessorb.molden',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('MD_LPR','$Project$SubProject.LoProp.molden',BASE_WORKDIR,Multi=MULTI_APPEND, &
                                         Copy=.true.), &
                               FileEntry('MD_LOC','$Project$SubProject.local.molden',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('MD_MP2','$Project$SubProject.mp2.molden',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('MD_SCF','$Project$SubProject.scf.molden',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('MD_CAS','$Project$SubProject.rasscf.molden',BASE_WORKDIR,Multi=MULTI_APPEND, &
                                         Copy=.true.), &
                               FileEntry('MD_DYS','$Project$SubProject.dys.molden',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('MD_PT2','$Project$SubProject.caspt2.molden',BASE_WORKDIR,Multi=MULTI_APPEND, &
                                         Copy=.true.), &
                               FileEntry('MD_VB','$Project$SubProject.casvb.molden',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('MD_NTO','$Project$SubProject.nto.molden',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('MD_GEO','$Project$SubProject.geo.molden',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('MD_MEP','$Project.mep.molden',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('MD_SADDLE','$Project.saddle.molden',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('MD_IRC','$Project.irc.molden',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('MD_FREQ','$Project$SubProject.freq.molden',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('MD_BP','$Project$SubProject.bp.molden',BASE_WORKDIR,Copy=.true.)]

type(FileEntry), parameter :: Grp_FreqFiles(1) = &
                              [FileEntry('FREQH5','$Project$SubProject.freq.h5',BASE_WORKDIR,Copy=.true.)]

type(FileEntry), parameter :: Grp_ScfFiles(11) = &
                              [FileEntry('DVXCDR','$Project.DVXCDR',BASE_WORKDIR), &
                               FileEntry('DNSMAT','$Project.DNSMAT',BASE_WORKDIR), &
                               FileEntry('TWOHAM','$Project.TWOHAM',BASE_WORKDIR), &
                               FileEntry('ONEHAM','$Project.ONEHAM',BASE_WORKDIR), &
                               FileEntry('GRADIENT','$Project.GRADIENT',BASE_WORKDIR), &
                               FileEntry('LOCGRAD','$Project.LOCGRAD',BASE_WORKDIR), &
                               FileEntry('SOXVEC','$Project.SOXVEC',BASE_WORKDIR), &
                               FileEntry('SOYVEC','$Project.SOYVEC',BASE_WORKDIR), &
                               FileEntry('SODELTA','$Project.SODELTA',BASE_WORKDIR), &
                               FileEntry('SODGRAD','$Project.SODGRAD',BASE_WORKDIR), &
                               FileEntry('SMDINT','purge.SmdInt',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.)]

type(FileEntry), parameter :: Grp_RysFiles(2) = &
                              [FileEntry('RYSRW','data/rysrw',BASE_MOLCAS,Writable=.false.), &
                               FileEntry('ABDATA','data/abdata',BASE_MOLCAS,Writable=.false.)]

type(FileEntry), parameter :: Grp_WfnFiles(9) = &
                              [FileEntry('GSSWFN','$Project$SubProject.guessorb.h5',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('POLYWFN','$Project$SubProject.poly.h5',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('RASWFN','$Project$SubProject.rasscf.h5',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('PT2WFN','$Project$SubProject.caspt2.h5',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('NEVPT2WFN','$Project$SubProject.nevpt2.h5',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('RASSIWFN','$Project$SubProject.rassi.h5',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('SCFWFN','$Project$SubProject.scf.h5',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('LOCWFN','$Project$SubProject.local.h5',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('EXPWFN','$Project$SubProject.expbas.h5',BASE_WORKDIR,Copy=.true.)]

type(FileEntry), parameter :: Grp_SlapafFiles(14) = &
                              [FileEntry('RUNFILE2','$Project.RunFile2',BASE_WORKDIR), &
                               FileEntry('INTCOR','$Project.IntCor',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('SPCIN1','$Project$SubProject.SpcIn1',BASE_WORKDIR), &
                               FileEntry('SPCINX','$Project$SubProject.SpcInx',BASE_WORKDIR), &
                               FileEntry('UDC','$Project$SubProject.Udc',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('UDC.Gateway','$Project.Udc.gateway',BASE_WORKDIR), &
                               FileEntry('UDC.Saddle','$Project.Udc.saddle',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('UDCTMP','$Project$SubProject.UdcTmp',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('TSC','$Project$SubProject.TSC',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('dRdX','$Project$SubProject.drdx',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('UDIC','$Project$SubProject.Udic',BASE_WORKDIR), &
                               FileEntry('XYZ','$Project$SubProject.Opt.xyz',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('QMMMITXYZ','$Project$SubProject.qmmm.xyz',BASE_WORKDIR,Multi=MULTI_INSERT,Copy=.true.), &
                               FileEntry('QMMMENDXYZ','$Project$SubProject.qmmm.xyz',BASE_WORKDIR,Copy=.true.)]

type(FileEntry), parameter :: Grp_McpdftFiles(2) = &
                              [FileEntry('MCPDFT','$Project$SubProject.McDens',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('MCTRUD','$Project$SubProject.McTrue',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.)]

type(FileEntry), parameter :: Grp_Mp2RiDens(28) = &
                              [FileEntry('AMP2V','$Project.AMP2V',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('BMP2V','$Project.BMP2V',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_AI','$Project._AI',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_CD','$Project._CD',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I1__','$Project._I1__',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I2__','$Project._I2__',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I3__','$Project._I3__',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I4__','$Project._I4__',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I5__','$Project._I5__',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I6__','$Project._I6__',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I7__','$Project._I7__',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I8__','$Project._I8__',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I1_','$Project._I1_',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I2_','$Project._I2_',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I3_','$Project._I3_',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I4_','$Project._I4_',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I5_','$Project._I5_',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I6_','$Project._I6_',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I7_','$Project._I7_',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I8_','$Project._I8_',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I1','$Project._I1',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I2','$Project._I2',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I3','$Project._I3',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I4','$Project._I4',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I5','$Project._I5',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I6','$Project._I6',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I7','$Project._I7',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('_I8','$Project._I8',BASE_WORKDIR,Multi=MULTI_APPEND)]

type(FileEntry), parameter :: Grp_ChemPS2Files(6) = &
                              [FileEntry('CHEMLOGT','chemps2.log.total',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('CHEMNATFIE','molcas_natorb_fiedler.txt',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('CHEMCANFIE','molcas_canorb_fiedler.txt',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('CHEMFIE','molcas_fiedler.txt',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('CHEMNATMPS0','CheMPS2_natorb_MPS0.h5',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('CHEMCANMPS0','CheMPS2_canorb_MPS0.h5',BASE_WORKDIR,Copy=.true.)]

type(FileEntry), parameter :: Grp_SewInts(6) = &
                              [FileEntry('ONEREL','$Project.OneRel',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('BASINT','$Project.BasInt',BASE_WORKDIR), &
                               FileEntry('SYMINFO','$Project.SymInfo',BASE_WORKDIR), &
                               FileEntry('TEMP01','purge.temp01',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('AMFI_INP','purge.AMFI_INP',BASE_WORKDIR), &
                               FileEntry('AMFI_INT','purge.AMFI_INT',BASE_WORKDIR)]

#ifdef _HAVE_EXTRA_
type(FileEntry), parameter :: Grp_FindSym(4) = &
                              [FileEntry('FS.tmp','findsym.tmp',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('FS.inp','findsym.inp',BASE_WORKDIR), &
                               FileEntry('FS.out','findsym.out',BASE_WORKDIR), &
                               FileEntry('FS.std','findsym.std',BASE_WORKDIR)]
#endif

type(FileEntry), parameter :: Grp_GeoCommon(9) = &
                              [FileEntry('disp.xyz','$Project.disp.xyz',BASE_GEODIR,Multi=MULTI_INSERT), &
                               FileEntry('hyp.zmt','$Project.zmt',BASE_GEODIR), &
                               FileEntry('hyp.con','$Project.connect',BASE_GEODIR), &
                               FileEntry('gwcopy','$Project.gwcopy.input',BASE_GEODIR), &
                               FileEntry('disp.info','disp.info',BASE_GEODIR,Multi=MULTI_INSERT), &
                               FileEntry('general.info','general.info',BASE_GEODIR), &
                               FileEntry('optim.info','optim.info',BASE_GEODIR), &
                               FileEntry('std.xyz','std.xyz',BASE_GEODIR), &
                               FileEntry('zmat.xyz','zmat.xyz',BASE_GEODIR)]

type(FileEntry), parameter :: Grp_GeoData(2) = &
                              [FileEntry('GEODATA','GEODATA',BASE_GEODIR,Multi=MULTI_INSERT), &
                               FileEntry('disp.energy','$Project.disp.energy',BASE_GEODIR,Multi=MULTI_INSERT)]

type(FileEntry), parameter :: Grp_Orbitals(30) = &
                              [FileEntry('GSSORB','$Project$SubProject.GssOrb',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('EXPORB','$Project$SubProject.ExpOrb',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('DESORB','$Project$SubProject.DeSymOrb',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('GVORB','$Project$SubProject.GvOrb',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('SCFORB','$Project$SubProject.ScfOrb',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('UHFORB','$Project$SubProject.UhfOrb',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('UNAORB','$Project$SubProject.UnaOrb',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('MP2ORB','$Project$SubProject.MP2Orb',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('RASORB','$Project$SubProject.RasOrb',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('ITERORB','$Project$SubProject.IterOrb',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('DYSORB','$Project$SubProject.DysOrb',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('PT2ORB','$Project$SubProject.Pt2Orb',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('CPFORB','$Project$SubProject.CpfOrb',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('IPAORB','$Project$SubProject.IPAOrb',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('DPAORB','$Project$SubProject.DPAOrb',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('LOCORB','$Project$SubProject.LocOrb',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('SHAORB','$Project$SubProject.ShaOrb',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('ORTHORB','$Project$SubProject.OrthOrb',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('CIORB01','$Project$SubProject.CiOrb',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('LPRORB','$Project$SubProject.LprOrb',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('SPDORB','$Project$SubProject.SpdOrb',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('SIORB','$Project$SubProject.SiOrb',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('SSORB','$Project$SubProject.SsOrb',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('BIORB','$Project$SubProject.BiOrb',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('NTORB','$Project$SubProject.NTOrb',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('TMPORB','$Project$SubProject.purge.TmpOrb',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('SONATTDENS','$Project$SubProject.SOOrb',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('SONATSDENS','$Project$SubProject.SOSOrb',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('SODISDENS','$Project$SubProject.SODSOrb',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('SODILDENS','$Project$SubProject.SODLOrb',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.)]

type(FileEntry), parameter :: Grp_RasscfFiles(11+size(Grp_McpdftFiles)) = &
                              [FileEntry('TRAINT','purge.traint',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('TEMP01','purge.tmp001',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('TEMP02','purge.tmp002',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('CIDIA','purge.cidia',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('LUCVECT','purge.lucvect',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('HCFILE','purge.hcfile',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('LUSC','purge.lusc',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('CIITER','CI_Iterations.txt',BASE_WORKDIR), &
                               FileEntry('LUMOUT','purge.lumout',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('TMP0','purge.temp00',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('ITERROOTSEN','IterationsRootsEnergy.txt',BASE_WORKDIR,Copy=.true.,Move=.true.), &
                               Grp_McpdftFiles]

type(FileEntry), parameter :: Grp_StateInteraction(19+size(Grp_AOInts)+size(Grp_ChoInts)+size(Grp_Orbitals) &
                                                   +size(Grp_WfnFiles)+size(Grp_MoldenFiles)) = &
                              [Grp_AOInts,Grp_ChoInts,Grp_Orbitals,Grp_WfnFiles,Grp_MoldenFiles, &
                               FileEntry('JOBIPH','$Project.JobIph',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('JOBIPH01','$Project.JobIph01',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('JOBIPH02','$Project.JobIph02',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('JOBIPH03','$Project.JobIph03',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('JOBIPH04','$Project.JobIph04',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('JOBIPH05','$Project.JobIph05',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('JOBIPH06','$Project.JobIph06',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('JOBIPH07','$Project.JobIph07',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('JOBIPH08','$Project.JobIph08',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('JOBIPH09','$Project.JobIph09',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('JOBIPH10','$Project.JobIph10',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('JOBMIX','$Project.JobMix',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('PT2TDM','$Project.PT2TDM',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('SCRATCH','purge.tmp001',BASE_WORKDIR), &
                               FileEntry('TDMFILE','purge.tmp002',BASE_WORKDIR), &
                               FileEntry('ANNI','purge.tmp003',BASE_WORKDIR), &
                               FileEntry('EXTRACT','$Project.Extract',BASE_WORKDIR), &
                               FileEntry('TOFILE','$Project.ToFile',BASE_WORKDIR), &
                               FileEntry('EIGV','$Project.EigV',BASE_WORKDIR)]

type(FileEntry), parameter :: Grp_AnisoPlots(101) = &
                              [FileEntry('BARRIER_TME.dat','$Project.BARRIER_TME.dat',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('BARRIER_ENE.dat','$Project.BARRIER_ENE.dat',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('BARRIER.plt','$Project.BARRIER.plt',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('BARRIER.png','$Project.BARRIER.png',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('BARRIER.eps','$Project.BARRIER.eps',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('XT_no_field.dat','$Project.XT_no_field.dat',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('XT_no_field.plt','$Project.XT_no_field.plt',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('XT_no_field.png','$Project.XT_no_field.png',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('XT_no_field.eps','$Project.XT_no_field.eps',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('XT_with_field_M_over_H.dat','$Project.XT_with_field_M_over_H.dat',BASE_WORKDIR, &
                                         Copy=.true.), &
                               FileEntry('XT_with_field_M_over_H.plt','$Project.XT_with_field_M_over_H.plt',BASE_WORKDIR, &
                                         Copy=.true.), &
                               FileEntry('XT_with_field_M_over_H.png','$Project.XT_with_field_M_over_H.png',BASE_WORKDIR, &
                                         Copy=.true.), &
                               FileEntry('XT_with_field_M_over_H.eps','$Project.XT_with_field_M_over_H.eps',BASE_WORKDIR, &
                                         Copy=.true.), &
                               FileEntry('XT_with_field_dM_over_dH.dat','$Project.XT_with_field_dM_over_dH.dat',BASE_WORKDIR, &
                                         Copy=.true.), &
                               FileEntry('XT_with_field_dM_over_dH.plt','$Project.XT_with_field_dM_over_dH.plt',BASE_WORKDIR, &
                                         Copy=.true.), &
                               FileEntry('XT_with_field_dM_over_dH.png','$Project.XT_with_field_dM_over_dH.png',BASE_WORKDIR, &
                                         Copy=.true.), &
                               FileEntry('XT_with_field_dM_over_dH.eps','$Project.XT_with_field_dM_over_dH.eps',BASE_WORKDIR, &
                                         Copy=.true.), &
                               FileEntry('MH.dat','$Project.MH.dat',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('MH.plt','$Project.MH.plt',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('MH.png','$Project.MH.png',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('MH.eps','$Project.MH.eps',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('MH_T_1.dat','$WorkDir/$Project.MH_T_1.dat',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_2.dat','$WorkDir/$Project.MH_T_2.dat',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_3.dat','$WorkDir/$Project.MH_T_3.dat',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_4.dat','$WorkDir/$Project.MH_T_4.dat',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_5.dat','$WorkDir/$Project.MH_T_5.dat',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_6.dat','$WorkDir/$Project.MH_T_6.dat',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_7.dat','$WorkDir/$Project.MH_T_7.dat',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_8.dat','$WorkDir/$Project.MH_T_8.dat',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_9.dat','$WorkDir/$Project.MH_T_9.dat',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_10.dat','$WorkDir/$Project.MH_T_10.dat',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_11.dat','$WorkDir/$Project.MH_T_11.dat',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_12.dat','$WorkDir/$Project.MH_T_12.dat',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_13.dat','$WorkDir/$Project.MH_T_13.dat',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_14.dat','$WorkDir/$Project.MH_T_14.dat',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_15.dat','$WorkDir/$Project.MH_T_15.dat',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_16.dat','$WorkDir/$Project.MH_T_16.dat',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_17.dat','$WorkDir/$Project.MH_T_17.dat',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_18.dat','$WorkDir/$Project.MH_T_18.dat',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_19.dat','$WorkDir/$Project.MH_T_19.dat',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_20.dat','$WorkDir/$Project.MH_T_20.dat',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_1.plt','$WorkDir/$Project.MH_T_1.plt',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_2.plt','$WorkDir/$Project.MH_T_2.plt',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_3.plt','$WorkDir/$Project.MH_T_3.plt',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_4.plt','$WorkDir/$Project.MH_T_4.plt',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_5.plt','$WorkDir/$Project.MH_T_5.plt',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_6.plt','$WorkDir/$Project.MH_T_6.plt',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_7.plt','$WorkDir/$Project.MH_T_7.plt',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_8.plt','$WorkDir/$Project.MH_T_8.plt',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_9.plt','$WorkDir/$Project.MH_T_9.plt',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_10.plt','$WorkDir/$Project.MH_T_10.plt',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_11.plt','$WorkDir/$Project.MH_T_11.plt',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_12.plt','$WorkDir/$Project.MH_T_12.plt',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_13.plt','$WorkDir/$Project.MH_T_13.plt',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_14.plt','$WorkDir/$Project.MH_T_14.plt',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_15.plt','$WorkDir/$Project.MH_T_15.plt',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_16.plt','$WorkDir/$Project.MH_T_16.plt',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_17.plt','$WorkDir/$Project.MH_T_17.plt',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_18.plt','$WorkDir/$Project.MH_T_18.plt',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_19.plt','$WorkDir/$Project.MH_T_19.plt',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_20.plt','$WorkDir/$Project.MH_T_20.plt',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_1.png','$WorkDir/$Project.MH_T_1.png',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_2.png','$WorkDir/$Project.MH_T_2.png',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_3.png','$WorkDir/$Project.MH_T_3.png',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_4.png','$WorkDir/$Project.MH_T_4.png',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_5.png','$WorkDir/$Project.MH_T_5.png',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_6.png','$WorkDir/$Project.MH_T_6.png',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_7.png','$WorkDir/$Project.MH_T_7.png',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_8.png','$WorkDir/$Project.MH_T_8.png',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_9.png','$WorkDir/$Project.MH_T_9.png',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_10.png','$WorkDir/$Project.MH_T_10.png',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_11.png','$WorkDir/$Project.MH_T_11.png',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_12.png','$WorkDir/$Project.MH_T_12.png',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_13.png','$WorkDir/$Project.MH_T_13.png',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_14.png','$WorkDir/$Project.MH_T_14.png',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_15.png','$WorkDir/$Project.MH_T_15.png',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_16.png','$WorkDir/$Project.MH_T_16.png',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_17.png','$WorkDir/$Project.MH_T_17.png',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_18.png','$WorkDir/$Project.MH_T_18.png',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_19.png','$WorkDir/$Project.MH_T_19.png',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_20.png','$WorkDir/$Project.MH_T_20.png',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_1.eps','$WorkDir/$Project.MH_T_1.eps',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_2.eps','$WorkDir/$Project.MH_T_2.eps',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_3.eps','$WorkDir/$Project.MH_T_3.eps',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_4.eps','$WorkDir/$Project.MH_T_4.eps',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_5.eps','$WorkDir/$Project.MH_T_5.eps',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_6.eps','$WorkDir/$Project.MH_T_6.eps',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_7.eps','$WorkDir/$Project.MH_T_7.eps',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_8.eps','$WorkDir/$Project.MH_T_8.eps',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_9.eps','$WorkDir/$Project.MH_T_9.eps',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_10.eps','$WorkDir/$Project.MH_T_10.eps',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_11.eps','$WorkDir/$Project.MH_T_11.eps',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_12.eps','$WorkDir/$Project.MH_T_12.eps',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_13.eps','$WorkDir/$Project.MH_T_13.eps',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_14.eps','$WorkDir/$Project.MH_T_14.eps',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_15.eps','$WorkDir/$Project.MH_T_15.eps',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_16.eps','$WorkDir/$Project.MH_T_16.eps',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_17.eps','$WorkDir/$Project.MH_T_17.eps',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_18.eps','$WorkDir/$Project.MH_T_18.eps',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_19.eps','$WorkDir/$Project.MH_T_19.eps',BASE_TEMPLATE,Copy=.true.), &
                               FileEntry('MH_T_20.eps','$WorkDir/$Project.MH_T_20.eps',BASE_TEMPLATE,Copy=.true.)]

end module Prgm_File_Groups
