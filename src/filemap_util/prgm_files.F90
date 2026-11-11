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

! This module provides the built-in file mappings for OpenMolcas programs.
! It replaces the mappings previously generated from the .prgm.src files
! and makes them directly available to the program file-handling routines.
! Program-specific mappings are collected here together with the common
! file groups, while GetFileEntry provides access to individual entries.

module Prgm_Files

use Prgm_File_Types, only: FileEntry, FoldEntries, BASE_TEMPLATE, BASE_WORKDIR, &
                           BASE_CURRDIR, BASE_MOLCAS, BASE_GEODIR, MULTI_NONE
use Prgm_File_Groups, only: Grp_Global, Grp_Orbitals
use Definitions, only: iwp
use Alaska_File_Map, only: AlaskaFileEntries
use Averd_File_Map, only: AverdFileEntries
use Caspt2_File_Map, only: Caspt2FileEntries
use Casvb_File_Map, only: CasvbFileEntries
use Ccsdt_File_Map, only: CcsdtFileEntries
use Chcc_File_Map, only: ChccFileEntries
use Cht3_File_Map, only: Cht3FileEntries
use Cpf_File_Map, only: CpfFileEntries
use Dmrgscf_File_Map, only: DmrgscfFileEntries
use Dynamix_File_Map, only: DynamixFileEntries
use Espf_File_Map, only: EspfFileEntries
use Expbas_File_Map, only: ExpbasFileEntries
use Extf_File_Map, only: ExtfFileEntries
use False_File_Map, only: FalseFileEntries
use Ffpt_File_Map, only: FfptFileEntries
use Gateway_File_Map, only: GatewayFileEntries
use GridIt_File_Map, only: GridItFileEntries
use Guessorb_File_Map, only: GuessorbFileEntries
use Guga_File_Map, only: GugaFileEntries
use Gugaci_File_Map, only: GugaciFileEntries
use Gugadrt_File_Map, only: GugadrtFileEntries
use LastEnergy_File_Map, only: LastEnergyFileEntries
use Localisation_File_Map, only: LocalisationFileEntries
use Loprop_File_Map, only: LopropFileEntries
use Mbpt2_File_Map, only: Mbpt2FileEntries
use Mckinley_File_Map, only: MckinleyFileEntries
use Mclr_File_Map, only: MclrFileEntries
use Mcpdft_File_Map, only: McpdftFileEntries
use Motra_File_Map, only: MotraFileEntries
use Mpprop_File_Map, only: MppropFileEntries
use Mpssi_File_Map, only: MpssiFileEntries
use Mrci_File_Map, only: MrciFileEntries
use Mula_File_Map, only: MulaFileEntries
use Nevpt2_File_Map, only: Nevpt2FileEntries
use NumericalGradient_File_Map, only: NumericalGradientFileEntries
use PolyAniso_File_Map, only: PolyAnisoFileEntries
use Qmstat_File_Map, only: QmstatFileEntries
use Quater_File_Map, only: QuaterFileEntries
use Rasscf_File_Map, only: RasscfFileEntries
use Rassi_File_Map, only: RassiFileEntries
use Rhodyn_File_Map, only: RhodynFileEntries
use Rpa_File_Map, only: RpaFileEntries
use Scf_File_Map, only: ScfFileEntries
use Seward_File_Map, only: SewardFileEntries
use SingleAniso_File_Map, only: SingleAnisoFileEntries
use Slapaf_File_Map, only: SlapafFileEntries
use Surfacehop_File_Map, only: SurfacehopFileEntries
use Symmetrize_File_Map, only: SymmetrizeFileEntries
use Vibrot_File_Map, only: VibrotFileEntries
use Wfa_File_Map, only: WfaFileEntries
use Genano_File_Map, only: GenanoFileEntries
use Level_File_Map, only: LevelFileEntries

implicit none
private

public :: FileEntry, InitDefaultFileTable
public :: BASE_TEMPLATE, BASE_WORKDIR, BASE_CURRDIR, BASE_MOLCAS, BASE_GEODIR

type(FileEntry), parameter :: CheckFileEntries(2) = &
  [FileEntry('CHECKINP','$Project.Check.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('CHECKFILE','checkfile',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.)]

contains

! Fill Table(1:nTable) with the file entries of module ModName.
! IsProgram is returned as .false. if ModName does not correspond to a
! program, in that case only the global entries are returned
subroutine InitDefaultFileTable(ModName,Table,nTable,IsProgram)
  character(len=*), intent(in) :: ModName
  type(FileEntry), intent(inout) :: Table(:)
  integer(kind=iwp), intent(out) :: nTable
  logical(kind=iwp), intent(out), optional :: IsProgram

  if (present(IsProgram)) IsProgram = .true.

  select case (trim(ModName))

    case ('MolGUI')
      call FoldEntries(Grp_Global,Table,nTable)

    case ('alaska')
      call FoldEntries([AlaskaFileEntries,Grp_Global],Table,nTable)

    case ('averd')
      call FoldEntries([AverdFileEntries,Grp_Global],Table,nTable)

    case ('caspt2')
      call FoldEntries([Caspt2FileEntries,Grp_Global],Table,nTable)

    case ('casvb')
      call FoldEntries([CasvbFileEntries,Grp_Global],Table,nTable)

    case ('ccsdt')
      call FoldEntries([CcsdtFileEntries,Grp_Global],Table,nTable)

    case ('chcc')
      call FoldEntries([ChccFileEntries,Grp_Global],Table,nTable)

    case ('check')
      call FoldEntries([CheckFileEntries,Grp_Global],Table,nTable)

    case ('cht3')
      call FoldEntries([Cht3FileEntries,Grp_Global],Table,nTable)

    case ('cpf')
      call FoldEntries([CpfFileEntries,Grp_Global],Table,nTable)

    case ('dmrgscf')
      call FoldEntries([DmrgscfFileEntries,Grp_Global],Table,nTable)

    case ('dynamix')
      call FoldEntries([DynamixFileEntries,Grp_Global],Table,nTable)

    case ('espf')
      call FoldEntries([EspfFileEntries,Grp_Global],Table,nTable)

    case ('expbas')
      call FoldEntries([ExpbasFileEntries,Grp_Global],Table,nTable)

    case ('extf')
      call FoldEntries([ExtfFileEntries,Grp_Global],Table,nTable)

    case ('false')
      call FoldEntries([FalseFileEntries,Grp_Global],Table,nTable)

    case ('ffpt')
      call FoldEntries([FfptFileEntries,Grp_Global],Table,nTable)

    case ('gateway')
      call FoldEntries([GatewayFileEntries,Grp_Global],Table,nTable)

    case ('grid_it')
      call FoldEntries([GridItFileEntries,Grp_Global],Table,nTable)

    case ('guessorb')
      call FoldEntries([GuessorbFileEntries,Grp_Global],Table,nTable)

    case ('guga')
      call FoldEntries([GugaFileEntries,Grp_Global],Table,nTable)

    case ('gugaci')
      call FoldEntries([GugaciFileEntries,Grp_Global],Table,nTable)

    case ('gugadrt')
      call FoldEntries([GugadrtFileEntries,Grp_Global],Table,nTable)

    case ('inporb_files')
      call FoldEntries([Grp_Orbitals,Grp_Global],Table,nTable)
      if (present(IsProgram)) IsProgram = .false.

    case ('last_energy')
      call FoldEntries([LastEnergyFileEntries,Grp_Global],Table,nTable)

    case ('localisation')
      call FoldEntries([LocalisationFileEntries,Grp_Global],Table,nTable)

    case ('loprop')
      call FoldEntries([LopropFileEntries,Grp_Global],Table,nTable)

    case ('mbpt2')
      call FoldEntries([Mbpt2FileEntries,Grp_Global],Table,nTable)

    case ('mckinley')
      call FoldEntries([MckinleyFileEntries,Grp_Global],Table,nTable)

    case ('mclr')
      call FoldEntries([MclrFileEntries,Grp_Global],Table,nTable)

    case ('mcpdft')
      call FoldEntries([McpdftFileEntries,Grp_Global],Table,nTable)

    case ('motra')
      call FoldEntries([MotraFileEntries,Grp_Global],Table,nTable)

    case ('mpprop')
      call FoldEntries([MppropFileEntries,Grp_Global],Table,nTable)

    case ('mpssi')
      call FoldEntries([MpssiFileEntries,Grp_Global],Table,nTable)

    case ('mrci')
      call FoldEntries([MrciFileEntries,Grp_Global],Table,nTable)

    case ('mula')
      call FoldEntries([MulaFileEntries,Grp_Global],Table,nTable)

    case ('nevpt2')
      call FoldEntries([Nevpt2FileEntries,Grp_Global],Table,nTable)

    case ('numerical_gradient')
      call FoldEntries([NumericalGradientFileEntries,Grp_Global],Table,nTable)

    case ('poly_aniso')
      call FoldEntries([PolyAnisoFileEntries,Grp_Global],Table,nTable)

    case ('qmstat')
      call FoldEntries([QmstatFileEntries,Grp_Global],Table,nTable)

    case ('quater')
      call FoldEntries([QuaterFileEntries,Grp_Global],Table,nTable)

    case ('rasscf')
      call FoldEntries([RasscfFileEntries,Grp_Global],Table,nTable)

    case ('rassi')
      call FoldEntries([RassiFileEntries,Grp_Global],Table,nTable)

    case ('rhodyn')
      call FoldEntries([RhodynFileEntries,Grp_Global],Table,nTable)

    case ('rpa')
      call FoldEntries([RpaFileEntries,Grp_Global],Table,nTable)

    case ('scf')
      call FoldEntries([ScfFileEntries,Grp_Global],Table,nTable)

    case ('seward')
      call FoldEntries([SewardFileEntries,Grp_Global],Table,nTable)

    case ('single_aniso')
      call FoldEntries([SingleAnisoFileEntries,Grp_Global],Table,nTable)

    case ('slapaf')
      call FoldEntries([SlapafFileEntries,Grp_Global],Table,nTable)

    case ('surfacehop')
      call FoldEntries([SurfacehopFileEntries,Grp_Global],Table,nTable)

    case ('symmetrize')
      call FoldEntries([SymmetrizeFileEntries,Grp_Global],Table,nTable)

    case ('vibrot')
      call FoldEntries([VibrotFileEntries,Grp_Global],Table,nTable)

    case ('wfa')
      call FoldEntries([WfaFileEntries,Grp_Global],Table,nTable)

    case ('genano')
      call FoldEntries([GenanoFileEntries,Grp_Global],Table,nTable)

    case ('level')
      call FoldEntries([LevelFileEntries,Grp_Global],Table,nTable)

    case default
      call FoldEntries(Grp_Global,Table,nTable)
      if (present(IsProgram)) IsProgram = .false.

  end select
end subroutine InitDefaultFileTable

end module Prgm_Files
