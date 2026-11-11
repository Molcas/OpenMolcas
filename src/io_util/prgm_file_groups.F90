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

use Definitions, only: iwp
use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR, BASE_CURRDIR, BASE_MOLCAS, BASE_GEODIR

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
# ifdef _HAVE_EXTRA_
public :: Grp_FindSym
# endif
public :: Grp_GeoCommon
public :: Grp_GeoData
public :: Grp_Orbitals
public :: Grp_RasscfFiles
public :: Grp_StateInteraction
public :: Grp_AnisoPlots

contains

! always applied, regardless of module
function Grp_Global() result(A)
  type(FileEntry) :: A(13)
  A = [FE('molcas_info','molcas_info','rw',BASE_WORKDIR), &
       FE('molcas.env','molcas.env','rw',BASE_WORKDIR), &
       FE('xmldump','xmldump','rws',BASE_WORKDIR), &
       FE('RUNFILE','$Project$SubProject.RunFile','rw',BASE_WORKDIR), &
       FE('RUNTMP','$Project.RunFileTmp','rwp',BASE_WORKDIR), &
       FE('GRIDFILE','$Project.GridFile','rwst',BASE_WORKDIR), &
       FE('RUNOLD','$Project$SubProject.RunOld','rw',BASE_WORKDIR), &
       FE('RUNBACK','$Project$SubProject.RunBack','rw',BASE_WORKDIR), &
       FE('RUNBCK2','$Project$SubProject.RunBack2','rw',BASE_WORKDIR), &
       FE('status','$Project.status','rw',BASE_CURRDIR), &
       FE('ISODATA','data/isotope_data.txt','ro',BASE_MOLCAS), &
       FE('FUNCDATA','data/functionals.txt','ro',BASE_MOLCAS), &
       FE('SPINDATA','data/spin_data.txt','ro',BASE_MOLCAS)]
end function Grp_Global

function Grp_AOInts() result(A)
  type(FileEntry) :: A(2)
  A = [FE('ORDINT','$Project.OrdInt','rw*',BASE_WORKDIR), &
       FE('ONEINT','$Project.OneInt','rw*',BASE_WORKDIR)]
end function Grp_AOInts

function Grp_ChoInts() result(A)
  type(FileEntry) :: A(11)
  A = [FE('CHODIAG','$Project.ChDiag','rw',BASE_WORKDIR), &
       FE('CHOMAP','$Project.ChMap','rw',BASE_WORKDIR), &
       FE('CHORST','$Project.ChRst','rw',BASE_WORKDIR), &
       FE('CHRED','$Project.ChRed','rw',BASE_WORKDIR), &
       FE('CHOSEL','$Project.ChSel','rw*',BASE_WORKDIR), &
       FE('CHVEC','$Project.ChVec','rw*',BASE_WORKDIR), &
       FE('CHFV','$Project.ChFV','rw*',BASE_WORKDIR), &
       FE('CHRSTL','$Project.ChRstL','rwp',BASE_WORKDIR), &
       FE('CHRDL','$Project.ChRdL','rwp',BASE_WORKDIR), &
       FE('CHVCL','$Project.ChVcL','rw*p',BASE_WORKDIR), &
       FE('VTMP','$Project.Vtmp','rw*p',BASE_WORKDIR)]
end function Grp_ChoInts

function Grp_ChoFiles() result(A)
  type(FileEntry) :: A(3)
  A = [FE('AVEC','$Project.AVec','rw*p',BASE_WORKDIR), &
       FE('AMAT','$Project.AMat','rw*p',BASE_WORKDIR), &
       FE('QVEC','$Project.QVec','rw*',BASE_WORKDIR)]
end function Grp_ChoFiles

function Grp_ChoTmpFiles() result(A)
  type(FileEntry) :: A(4)
  A = [FE('ABLOCKS','purge.A-Blocks','rw*p',BASE_WORKDIR), &
       FE('QMAT','purge.QMat','rw*p',BASE_WORKDIR), &
       FE('ZMAT','purge.ZMat','rw*p',BASE_WORKDIR), &
       FE('RVEC','purge.RVec','rw*',BASE_WORKDIR)]
end function Grp_ChoTmpFiles

function Grp_DkhFiles() result(A)
  type(FileEntry) :: A(3)
  A = [FE('dbgout.','$Project.DbgOut.','rw*p',BASE_WORKDIR), &
       FE('dkhops.','$Project.DKHOps.','rw*p',BASE_WORKDIR), &
       FE('DKHMX','$Project.DKHMX','rw*p',BASE_WORKDIR)]
end function Grp_DkhFiles

function Grp_GradFiles() result(A)
  type(FileEntry) :: A(1)
  A = [FE('GRADS','$Project.Grads','rw',BASE_WORKDIR)]
end function Grp_GradFiles

function Grp_EspfFiles() result(A)
  type(FileEntry) :: A(8)
  A = [FE('ESPF.DATA','$Project.Espf.Data','rw',BASE_WORKDIR), &
       FE('ESPF.EXTPOT','$Project.Espf.ExtPot','rw',BASE_WORKDIR), &
       FE('QMMM','$Project.qmmm','rw',BASE_WORKDIR), &
       FE('TINKER.XYZ','$Project.xyz','rw',BASE_WORKDIR), &
       FE('TINKER.KEY','$Project.key','rw',BASE_WORKDIR), &
       FE('TINKER.LOG','$Project.Tinker.log','rw',BASE_WORKDIR), &
       FE('GMX.XYZ','$Project.gmx.xyz','rw',BASE_WORKDIR), &
       FE('GMX.LOG','$Project.gmx.log','rw',BASE_WORKDIR)]
end function Grp_EspfFiles

function Grp_MoldenFiles() result(A)
  type(FileEntry) :: A(16)
  A = [FE('MD_GSS','$Project$SubProject.guessorb.molden','rwstg',BASE_WORKDIR), &
       FE('MD_LPR','$Project$SubProject.LoProp.molden','rwstg*',BASE_WORKDIR), &
       FE('MD_LOC','$Project$SubProject.local.molden','rwstg*',BASE_WORKDIR), &
       FE('MD_MP2','$Project$SubProject.mp2.molden','rwstg*',BASE_WORKDIR), &
       FE('MD_SCF','$Project$SubProject.scf.molden','rwstg*',BASE_WORKDIR), &
       FE('MD_CAS','$Project$SubProject.rasscf.molden','rwstg*',BASE_WORKDIR), &
       FE('MD_DYS','$Project$SubProject.dys.molden','rwstg*',BASE_WORKDIR), &
       FE('MD_PT2','$Project$SubProject.caspt2.molden','rwstg*',BASE_WORKDIR), &
       FE('MD_VB','$Project$SubProject.casvb.molden','rwstg*',BASE_WORKDIR), &
       FE('MD_NTO','$Project$SubProject.nto.molden','rwstg*',BASE_WORKDIR), &
       FE('MD_GEO','$Project$SubProject.geo.molden','rwstg',BASE_WORKDIR), &
       FE('MD_MEP','$Project.mep.molden','rwstg',BASE_WORKDIR), &
       FE('MD_SADDLE','$Project.saddle.molden','rwstg',BASE_WORKDIR), &
       FE('MD_IRC','$Project.irc.molden','rwstg',BASE_WORKDIR), &
       FE('MD_FREQ','$Project$SubProject.freq.molden','rwstg',BASE_WORKDIR), &
       FE('MD_BP','$Project$SubProject.bp.molden','rwstg',BASE_WORKDIR)]
end function Grp_MoldenFiles

function Grp_FreqFiles() result(A)
  type(FileEntry) :: A(1)
  A = [FE('FREQH5','$Project$SubProject.freq.h5','rws',BASE_WORKDIR)]
end function Grp_FreqFiles

function Grp_ScfFiles() result(A)
  type(FileEntry) :: A(11)
  A = [FE('DVXCDR','$Project.DVXCDR','rw',BASE_WORKDIR), &
       FE('DNSMAT','$Project.DNSMAT','rw',BASE_WORKDIR), &
       FE('TWOHAM','$Project.TWOHAM','rw',BASE_WORKDIR), &
       FE('ONEHAM','$Project.ONEHAM','rw',BASE_WORKDIR), &
       FE('GRADIENT','$Project.GRADIENT','rw',BASE_WORKDIR), &
       FE('LOCGRAD','$Project.LOCGRAD','rw',BASE_WORKDIR), &
       FE('SOXVEC','$Project.SOXVEC','rw',BASE_WORKDIR), &
       FE('SOYVEC','$Project.SOYVEC','rw',BASE_WORKDIR), &
       FE('SODELTA','$Project.SODELTA','rw',BASE_WORKDIR), &
       FE('SODGRAD','$Project.SODGRAD','rw',BASE_WORKDIR), &
       FE('SMDINT','purge.SmdInt','rw*p',BASE_WORKDIR)]
end function Grp_ScfFiles

function Grp_RysFiles() result(A)
  type(FileEntry) :: A(2)
  A = [FE('RYSRW','data/rysrw','ro',BASE_MOLCAS), &
       FE('ABDATA','data/abdata','ro',BASE_MOLCAS)]
end function Grp_RysFiles

function Grp_WfnFiles() result(A)
  type(FileEntry) :: A(9)
  A = [FE('GSSWFN','$Project$SubProject.guessorb.h5','rws',BASE_WORKDIR), &
       FE('POLYWFN','$Project$SubProject.poly.h5','rws',BASE_WORKDIR), &
       FE('RASWFN','$Project$SubProject.rasscf.h5','rw*s',BASE_WORKDIR), &
       FE('PT2WFN','$Project$SubProject.caspt2.h5','rws',BASE_WORKDIR), &
       FE('NEVPT2WFN','$Project$SubProject.nevpt2.h5','rws',BASE_WORKDIR), &
       FE('RASSIWFN','$Project$SubProject.rassi.h5','rws',BASE_WORKDIR), &
       FE('SCFWFN','$Project$SubProject.scf.h5','rws',BASE_WORKDIR), &
       FE('LOCWFN','$Project$SubProject.local.h5','rws',BASE_WORKDIR), &
       FE('EXPWFN','$Project$SubProject.expbas.h5','rws',BASE_WORKDIR)]
end function Grp_WfnFiles

function Grp_SlapafFiles() result(A)
  type(FileEntry) :: A(14)
  A = [FE('RUNFILE2','$Project.RunFile2','rw',BASE_WORKDIR), &
       FE('INTCOR','$Project.IntCor','rwp',BASE_WORKDIR), &
       FE('SPCIN1','$Project$SubProject.SpcIn1','rw',BASE_WORKDIR), &
       FE('SPCINX','$Project$SubProject.SpcInx','rw',BASE_WORKDIR), &
       FE('UDC','$Project$SubProject.Udc','rwp',BASE_WORKDIR), &
       FE('UDC.Gateway','$Project.Udc.gateway','rw',BASE_WORKDIR), &
       FE('UDC.Saddle','$Project.Udc.saddle','r',BASE_WORKDIR), &
       FE('UDCTMP','$Project$SubProject.UdcTmp','rwp',BASE_WORKDIR), &
       FE('TSC','$Project$SubProject.TSC','rwp',BASE_WORKDIR), &
       FE('dRdX','$Project$SubProject.drdx','rwp',BASE_WORKDIR), &
       FE('UDIC','$Project$SubProject.Udic','rw',BASE_WORKDIR), &
       FE('XYZ','$Project$SubProject.Opt.xyz','rws',BASE_WORKDIR), &
       FE('QMMMITXYZ','$Project$SubProject.qmmm.xyz','rwst.',BASE_WORKDIR), &
       FE('QMMMENDXYZ','$Project$SubProject.qmmm.xyz','rwst',BASE_WORKDIR)]
end function Grp_SlapafFiles

function Grp_McpdftFiles() result(A)
  type(FileEntry) :: A(2)
  A = [FE('MCPDFT','$Project$SubProject.McDens','rw*st',BASE_WORKDIR), &
       FE('MCTRUD','$Project$SubProject.McTrue','rw*st',BASE_WORKDIR)]
end function Grp_McpdftFiles

function Grp_Mp2RiDens() result(A)
  type(FileEntry) :: A(28)
  A = [FE('AMP2V','$Project.AMP2V','rw*',BASE_WORKDIR), &
       FE('BMP2V','$Project.BMP2V','rw*',BASE_WORKDIR), &
       FE('_AI','$Project._AI','rw*',BASE_WORKDIR), &
       FE('_CD','$Project._CD','rw*',BASE_WORKDIR), &
       FE('_I1__','$Project._I1__','rw*',BASE_WORKDIR), &
       FE('_I2__','$Project._I2__','rw*',BASE_WORKDIR), &
       FE('_I3__','$Project._I3__','rw*',BASE_WORKDIR), &
       FE('_I4__','$Project._I4__','rw*',BASE_WORKDIR), &
       FE('_I5__','$Project._I5__','rw*',BASE_WORKDIR), &
       FE('_I6__','$Project._I6__','rw*',BASE_WORKDIR), &
       FE('_I7__','$Project._I7__','rw*',BASE_WORKDIR), &
       FE('_I8__','$Project._I8__','rw*',BASE_WORKDIR), &
       FE('_I1_','$Project._I1_','rw*',BASE_WORKDIR), &
       FE('_I2_','$Project._I2_','rw*',BASE_WORKDIR), &
       FE('_I3_','$Project._I3_','rw*',BASE_WORKDIR), &
       FE('_I4_','$Project._I4_','rw*',BASE_WORKDIR), &
       FE('_I5_','$Project._I5_','rw*',BASE_WORKDIR), &
       FE('_I6_','$Project._I6_','rw*',BASE_WORKDIR), &
       FE('_I7_','$Project._I7_','rw*',BASE_WORKDIR), &
       FE('_I8_','$Project._I8_','rw*',BASE_WORKDIR), &
       FE('_I1','$Project._I1','rw*',BASE_WORKDIR), &
       FE('_I2','$Project._I2','rw*',BASE_WORKDIR), &
       FE('_I3','$Project._I3','rw*',BASE_WORKDIR), &
       FE('_I4','$Project._I4','rw*',BASE_WORKDIR), &
       FE('_I5','$Project._I5','rw*',BASE_WORKDIR), &
       FE('_I6','$Project._I6','rw*',BASE_WORKDIR), &
       FE('_I7','$Project._I7','rw*',BASE_WORKDIR), &
       FE('_I8','$Project._I8','rw*',BASE_WORKDIR)]
end function Grp_Mp2RiDens

function Grp_ChemPS2Files() result(A)
  type(FileEntry) :: A(6)
  A = [FE('CHEMLOGT','chemps2.log.total','rwst',BASE_WORKDIR), &
       FE('CHEMNATFIE','molcas_natorb_fiedler.txt','rwst',BASE_WORKDIR), &
       FE('CHEMCANFIE','molcas_canorb_fiedler.txt','rwst',BASE_WORKDIR), &
       FE('CHEMFIE','molcas_fiedler.txt','rwpt',BASE_WORKDIR), &
       FE('CHEMNATMPS0','CheMPS2_natorb_MPS0.h5','rws',BASE_WORKDIR), &
       FE('CHEMCANMPS0','CheMPS2_canorb_MPS0.h5','rws',BASE_WORKDIR)]
end function Grp_ChemPS2Files

function Grp_SewInts() result(A)
  type(FileEntry) :: A(6)
  A = [FE('ONEREL','$Project.OneRel','rw*',BASE_WORKDIR), &
       FE('BASINT','$Project.BasInt','rw',BASE_WORKDIR), &
       FE('SYMINFO','$Project.SymInfo','rw',BASE_WORKDIR), &
       FE('TEMP01','purge.temp01','rw*p',BASE_WORKDIR), &
       FE('AMFI_INP','purge.AMFI_INP','rw',BASE_WORKDIR), &
       FE('AMFI_INT','purge.AMFI_INT','rw',BASE_WORKDIR)]
end function Grp_SewInts

# ifdef _HAVE_EXTRA_
function Grp_FindSym() result(A)
  type(FileEntry):: A(4)
  A = [FE('FS.tmp','findsym.tmp','rwp',BASE_WORKDIR), &
       FE('FS.inp','findsym.inp','rw',BASE_WORKDIR), &
       FE('FS.out','findsym.out','rw',BASE_WORKDIR), &
       FE('FS.std','findsym.std','rw',BASE_WORKDIR)]
end function Grp_FindSym
# endif

function Grp_GeoCommon() result(A)
  type(FileEntry) :: A(9)
  A = [FE('disp.xyz','$Project.disp.xyz','rw.',BASE_GEODIR), &
       FE('hyp.zmt','$Project.zmt','rw',BASE_GEODIR), &
       FE('hyp.con','$Project.connect','rw',BASE_GEODIR), &
       FE('gwcopy','$Project.gwcopy.input','rw',BASE_GEODIR), &
       FE('disp.info','disp.info','rw.',BASE_GEODIR), &
       FE('general.info','general.info','rw',BASE_GEODIR), &
       FE('optim.info','optim.info','rw',BASE_GEODIR), &
       FE('std.xyz','std.xyz','rw',BASE_GEODIR), &
       FE('zmat.xyz','zmat.xyz','rw',BASE_GEODIR)]
end function Grp_GeoCommon

function Grp_GeoData() result(A)
  type(FileEntry) :: A(2)
  A = [FE('GEODATA','GEODATA','rw.',BASE_GEODIR), &
       FE('disp.energy','$Project.disp.energy','rw.',BASE_GEODIR)]
end function Grp_GeoData

function Grp_Orbitals() result(A)
  type(FileEntry) :: A(29)
  A = [FE('GSSORB','$Project$SubProject.GssOrb','rwst',BASE_WORKDIR), &
       FE('EXPORB','$Project$SubProject.ExpOrb','rws',BASE_WORKDIR), &
       FE('DESORB','$Project$SubProject.DeSymOrb','rws',BASE_WORKDIR), &
       FE('GVORB','$Project$SubProject.GvOrb','rwst',BASE_WORKDIR), &
       FE('SCFORB','$Project$SubProject.ScfOrb','rwst',BASE_WORKDIR), &
       FE('UHFORB','$Project$SubProject.UhfOrb','rwst',BASE_WORKDIR), &
       FE('UNAORB','$Project$SubProject.UnaOrb','rwst',BASE_WORKDIR), &
       FE('MP2ORB','$Project$SubProject.MP2Orb','rwst',BASE_WORKDIR), &
       FE('RASORB','$Project$SubProject.RasOrb','rw*st',BASE_WORKDIR), &
       FE('ITERORB','$Project$SubProject.IterOrb','rw*st',BASE_WORKDIR), &
       FE('DYSORB','$Project$SubProject.DysOrb','rw*st',BASE_WORKDIR), &
       FE('PT2ORB','$Project$SubProject.Pt2Orb','rw*st',BASE_WORKDIR), &
       FE('CPFORB','$Project$SubProject.CpfOrb','rwst',BASE_WORKDIR), &
       FE('IPAORB','$Project$SubProject.IPAOrb','rwst',BASE_WORKDIR), &
       FE('DPAORB','$Project$SubProject.DPAOrb','rwst',BASE_WORKDIR), &
       FE('LOCORB','$Project$SubProject.LocOrb','rwst',BASE_WORKDIR), &
       FE('ORTHORB','$Project$SubProject.OrthOrb','rwst',BASE_WORKDIR), &
       FE('CIORB01','$Project$SubProject.CiOrb','rwst',BASE_WORKDIR), &
       FE('LPRORB','$Project$SubProject.LprOrb','rws',BASE_WORKDIR), &
       FE('SPDORB','$Project$SubProject.SpdOrb','rw*st',BASE_WORKDIR), &
       FE('SIORB','$Project$SubProject.SiOrb','rw*st',BASE_WORKDIR), &
       FE('SSORB','$Project$SubProject.SsOrb','rw*st',BASE_WORKDIR), &
       FE('BIORB','$Project$SubProject.BiOrb','rw*st',BASE_WORKDIR), &
       FE('NTORB','$Project$SubProject.NTOrb','rw*st',BASE_WORKDIR), &
       FE('TMPORB','$Project$SubProject.purge.TmpOrb','rwp',BASE_WORKDIR), &
       FE('SONATTDENS','$Project$SubProject.SOOrb','rw*st',BASE_WORKDIR), &
       FE('SONATSDENS','$Project$SubProject.SOSOrb','rw*st',BASE_WORKDIR), &
       FE('SODISDENS','$Project$SubProject.SODSOrb','rw*st',BASE_WORKDIR), &
       FE('SODILDENS','$Project$SubProject.SODLOrb','rw*st',BASE_WORKDIR)]
end function Grp_Orbitals

function Grp_RasscfFiles() result(A)
  type(FileEntry), allocatable :: A(:)
  A = [FE('TRAINT','purge.traint','rwp',BASE_WORKDIR), &
       FE('TEMP01','purge.tmp001','rwp',BASE_WORKDIR), &
       FE('TEMP02','purge.tmp002','rwp',BASE_WORKDIR), &
       FE('CIDIA','purge.cidia','rwpe',BASE_WORKDIR), &
       FE('LUCVECT','purge.lucvect','rwpe',BASE_WORKDIR), &
       FE('HCFILE','purge.hcfile','rwpe',BASE_WORKDIR), &
       FE('LUSC','purge.lusc','rw*pe',BASE_WORKDIR), &
       FE('CIITER','CI_Iterations.txt','rw',BASE_WORKDIR), &
       FE('LUMOUT','purge.lumout','rwp',BASE_WORKDIR), &
       FE('TMP0','purge.temp00','rw*p',BASE_WORKDIR), &
       Grp_McpdftFiles()]
end function Grp_RasscfFiles

function Grp_StateInteraction() result(A)
  type(FileEntry), allocatable :: A(:)
  A = [Grp_AOInts(),Grp_ChoInts(),Grp_Orbitals(),Grp_WfnFiles(),Grp_MoldenFiles(), &
       FE('JOBIPH','$Project.JobIph','ro',BASE_WORKDIR), &
       FE('JOBIPH01','$Project.JobIph01','ro',BASE_WORKDIR), &
       FE('JOBIPH02','$Project.JobIph02','ro',BASE_WORKDIR), &
       FE('JOBIPH03','$Project.JobIph03','ro',BASE_WORKDIR), &
       FE('JOBIPH04','$Project.JobIph04','ro',BASE_WORKDIR), &
       FE('JOBIPH05','$Project.JobIph05','ro',BASE_WORKDIR), &
       FE('JOBIPH06','$Project.JobIph06','ro',BASE_WORKDIR), &
       FE('JOBIPH07','$Project.JobIph07','ro',BASE_WORKDIR), &
       FE('JOBIPH08','$Project.JobIph08','ro',BASE_WORKDIR), &
       FE('JOBIPH09','$Project.JobIph09','ro',BASE_WORKDIR), &
       FE('JOBIPH10','$Project.JobIph10','ro',BASE_WORKDIR), &
       FE('JOBMIX','$Project.JobMix','ro',BASE_WORKDIR), &
       FE('SCRATCH','purge.tmp001','rw',BASE_WORKDIR), &
       FE('TDMFILE','purge.tmp002','rw',BASE_WORKDIR), &
       FE('ANNI','purge.tmp003','rw',BASE_WORKDIR), &
       FE('EXTRACT','$Project.Extract','rw',BASE_WORKDIR), &
       FE('TOFILE','$Project.ToFile','rw',BASE_WORKDIR), &
       FE('EIGV','$Project.EigV','rw',BASE_WORKDIR)]
end function Grp_StateInteraction

function Grp_AnisoPlots() result(A)
  type(FileEntry), allocatable :: A(:)
  type(FileEntry) :: Fixed(21), Loop(80)
  character(len=3), parameter :: Ext(4) = ['dat','plt','png','eps']
  character(len=24) :: Nm
  integer(kind=iwp) :: i, j, k
  Fixed = [FE('BARRIER_TME.dat','$Project.BARRIER_TME.dat','rws',BASE_WORKDIR), &
           FE('BARRIER_ENE.dat','$Project.BARRIER_ENE.dat','rws',BASE_WORKDIR), &
           FE('BARRIER.plt','$Project.BARRIER.plt','rws',BASE_WORKDIR), &
           FE('BARRIER.png','$Project.BARRIER.png','rws',BASE_WORKDIR), &
           FE('BARRIER.eps','$Project.BARRIER.eps','rws',BASE_WORKDIR), &
           FE('XT_no_field.dat','$Project.XT_no_field.dat','rws',BASE_WORKDIR), &
           FE('XT_no_field.plt','$Project.XT_no_field.plt','rws',BASE_WORKDIR), &
           FE('XT_no_field.png','$Project.XT_no_field.png','rws',BASE_WORKDIR), &
           FE('XT_no_field.eps','$Project.XT_no_field.eps','rws',BASE_WORKDIR), &
           FE('XT_with_field_M_over_H.dat','$Project.XT_with_field_M_over_H.dat','rws',BASE_WORKDIR), &
           FE('XT_with_field_M_over_H.plt','$Project.XT_with_field_M_over_H.plt','rws',BASE_WORKDIR), &
           FE('XT_with_field_M_over_H.png','$Project.XT_with_field_M_over_H.png','rws',BASE_WORKDIR), &
           FE('XT_with_field_M_over_H.eps','$Project.XT_with_field_M_over_H.eps','rws',BASE_WORKDIR), &
           FE('XT_with_field_dM_over_dH.dat','$Project.XT_with_field_dM_over_dH.dat','rws',BASE_WORKDIR), &
           FE('XT_with_field_dM_over_dH.plt','$Project.XT_with_field_dM_over_dH.plt','rws',BASE_WORKDIR), &
           FE('XT_with_field_dM_over_dH.png','$Project.XT_with_field_dM_over_dH.png','rws',BASE_WORKDIR), &
           FE('XT_with_field_dM_over_dH.eps','$Project.XT_with_field_dM_over_dH.eps','rws',BASE_WORKDIR), &
           FE('MH.dat','$Project.MH.dat','rws',BASE_WORKDIR), &
           FE('MH.plt','$Project.MH.plt','rws',BASE_WORKDIR), &
           FE('MH.png','$Project.MH.png','rws',BASE_WORKDIR), &
           FE('MH.eps','$Project.MH.eps','rws',BASE_WORKDIR)]
  k = 0
  do j=1,4
    do i=1,20
      k = k+1
      write(Nm,'(A,I0,A,A)') 'MH_T_',i,'.',trim(Ext(j))
      Loop(k) = FE(trim(Nm),'$WorkDir/$Project.'//trim(Nm),'rws')
    end do
  end do
  A = [Fixed,Loop]
end function Grp_AnisoPlots

end module Prgm_File_Groups
