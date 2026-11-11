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

module Qmstat_File_Map

use Prgm_File_Types, only: FileEntry, BASE_TEMPLATE, BASE_WORKDIR, MULTI_NONE, MULTI_APPEND

implicit none
private
public :: QmstatFileEntries

type(FileEntry), parameter :: QmstatFileEntries(21) = &
  [FileEntry('QMSTAINP','$Project.Qmstat.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('ONEINT','$Project.OneInt',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('WRUNFIL','$Molcas_SolvDir/$Molcas_Solvent.RunFile',BASE_TEMPLATE,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('AVEORB','$Project.AveOrb',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('SOLORB','$Molcas_SolvDir/$Molcas_Solvent.ScfOrb',BASE_TEMPLATE,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('TRAINT','$Project.TraInt',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('TRAONE','$Project.TraOne',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('MPPROP','$Project.MpProp',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('DIFFPR','$Project.DiffPr',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('RASSIM','$Project.ToFile',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('EIGV','$Project.EigV',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('TDMSCR','$Project.TdmScr',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('ADDON1','$Project.AddOn1',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('ADDON2','$Project.AddOn2',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('ADDON3','$Project.AddOn3',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('JOB','$Project.Job',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('GAMORB','$Project.GamO',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('STFIL','$Molcas_OldDir/startfil',BASE_TEMPLATE,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('SAFIL','$Molcas_OldDir/sampfil',BASE_TEMPLATE,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('EXTRA','$Project.SimEx',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.true.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('AVENUC','$Project.FieldNuc',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.)]

end module Qmstat_File_Map
