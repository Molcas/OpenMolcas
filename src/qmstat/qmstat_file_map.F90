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

use Prgm_File_Types, only: FileEntry, BASE_TEMPLATE, BASE_WORKDIR, MULTI_APPEND

implicit none
private
public :: QmstatFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: QmstatFileEntries(21) = &
                              [FileEntry('QMSTAINP','$Project.Qmstat.Input',BASE_WORKDIR), &
                               FileEntry('ONEINT','$Project.OneInt',BASE_WORKDIR,Multi=MULTI_APPEND,Writable=.false.), &
                               FileEntry('WRUNFIL','$Molcas_SolvDir/$Molcas_Solvent.RunFile',BASE_TEMPLATE,Writable=.false.), &
                               FileEntry('AVEORB','$Project.AveOrb',BASE_WORKDIR), &
                               FileEntry('SOLORB','$Molcas_SolvDir/$Molcas_Solvent.ScfOrb',BASE_TEMPLATE,Writable=.false.), &
                               FileEntry('TRAINT','$Project.TraInt',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('TRAONE','$Project.TraOne',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('MPPROP','$Project.MpProp',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('DIFFPR','$Project.DiffPr',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('RASSIM','$Project.ToFile',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('EIGV','$Project.EigV',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('TDMSCR','$Project.TdmScr',BASE_WORKDIR), &
                               FileEntry('ADDON1','$Project.AddOn1',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('ADDON2','$Project.AddOn2',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('ADDON3','$Project.AddOn3',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('JOB','$Project.Job',BASE_WORKDIR,Multi=MULTI_APPEND,Writable=.false.), &
                               FileEntry('GAMORB','$Project.GamO',BASE_WORKDIR), &
                               FileEntry('STFIL','$Molcas_OldDir/startfil',BASE_TEMPLATE,Multi=MULTI_APPEND), &
                               FileEntry('SAFIL','$Molcas_OldDir/sampfil',BASE_TEMPLATE,Multi=MULTI_APPEND), &
                               FileEntry('EXTRA','$Project.SimEx',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('AVENUC','$Project.FieldNuc',BASE_WORKDIR)]

end module Qmstat_File_Map
