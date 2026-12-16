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
! Copyright (C) 2017, Ignacio Fdez. Galvan                             *
!***********************************************************************

! Module replacing the code in prgminit.c in molcas-extra

#include "compiler_features.h"
#include "macros.fh"

module prgm

use Prgm_File_Types, only: BASE_CURRDIR, BASE_GEODIR, BASE_MOLCAS, BASE_WORKDIR, FileEntry, LenFileName, MaxFileEntries, &
                           MULTI_APPEND, MULTI_INSERT, MULTI_NONE
use Definitions, only: iwp
#ifdef _DEBUGPRINT_
use Definitions, only: u6
#endif

implicit none
private

type(FileEntry) :: FileTable(MaxFileEntries)
integer(kind=iwp) :: nFileTable = 0
character(len=LenFileName) :: FastDir = '', Project = 'Noname', StatusFile = '', WorkDir = ''
character(len=16) :: SlaveDir = '', SubDir = ''

public :: PrgmFree, PrgmInitC, PrgmTranslate_Mod, SetSubDir
#ifndef _GA_
public :: IsInMem
#endif

contains

subroutine PrgmInitC(ModName,l)
  character(len=*), intent(in) :: ModName
  integer(kind=iwp), intent(in) :: l
  integer(kind=iwp) :: n
  logical(kind=iwp) :: IsProgram
  unused_var(l)
  call PrgmCache()
  ! Initialize FileTable from the compiled-in module and global definitions
  ! (Prgm_GetFileTable is provided by filemap_util)
  call Prgm_GetFileTable(ModName,FileTable,nFileTable,IsProgram)
  ! Save location of the "status" file, since it will be needed after deallocation
  call PrgmTranslate_Mod('status',5,StatusFile,n,0)
end subroutine PrgmInitC

subroutine PrgmFree()
  nFileTable = 0
end subroutine PrgmFree

subroutine PrgmTranslate_Mod(InStr,l1,OutStr,l2,Par)
  character(len=*), intent(in) :: InStr
  integer(kind=iwp), intent(in) :: l1, Par
  character(len=*), intent(out) :: OutStr
  integer(kind=iwp), intent(out) :: l2
  integer(kind=iwp) :: Loc, Num
  logical(kind=iwp) :: Found, Lustre
  character(len=len(InStr)) :: Input
  character(len=LenFileName) :: Ext, WD
  unused_var(l1)
  Lustre = .false.
  Input = InStr
  Loc = index(Input,char(0),kind=iwp)
  if (Loc > 0) Input(Loc:) = ''
# ifdef _DEBUGPRINT_
  write(u6,*) 'Translating ',trim(Input)
# endif
  inquire(file=Input,exist=Found)
  if (Found) then
#   ifdef _DEBUGPRINT_
    write(u6,*) 'File ',trim(Input),' exists'
#   endif
    OutStr = Input
  else
    WD = WorkDir
    if (trim(WD) == '') WD = '.'
    if (nFileTable > 0) then
      Num = FindFile(Input,FileTable(1:nFileTable))
    else
      Num = -1
    end if
    if (Num > 0) then
#     ifdef _DEBUGPRINT_
      write(u6,*) 'File ',trim(Input),' found in table: ',trim(FileTable(Num)%Filename)
#     endif
      ! the value of $WorkDir will depend on some attributes,
      ! pass it to the ExpandVars function
      if (FileTable(Num)%FastDir) WD = FastDir
#     ifdef MOLCAS_LUSTRE
      Lustre = FileTable(Num)%Lustre
#     endif
      if ((Par == 1) .and. (.not. Lustre)) WD = JoinPath(trim(WD),SlaveDir)
      select case (FileTable(Num)%Base)
        case (BASE_WORKDIR)
          OutStr = JoinPath(trim(WD)//SubDir,ExpandVars(FileTable(Num)%Filename,trim(WD)//SubDir))
        case (BASE_CURRDIR)
          OutStr = JoinPath(GetBaseDir('CurrDir'),ExpandVars(FileTable(Num)%Filename,trim(WD)//SubDir))
        case (BASE_MOLCAS)
          OutStr = JoinPath(GetBaseDir('MOLCAS'),ExpandVars(FileTable(Num)%Filename,trim(WD)//SubDir))
        case (BASE_GEODIR)
          OutStr = JoinPath(GetBaseDir('GeoDir'),ExpandVars(FileTable(Num)%Filename,trim(WD)//SubDir))
        case default
          OutStr = ExpandVars(FileTable(Num)%Filename,trim(WD)//SubDir)
      end select
      ! add "extension" to multi files
      if (FileTable(Num)%Multi == MULTI_APPEND) then
        Ext = Input(len_trim(FileTable(Num)%Shortname,kind=iwp)+1:)
        OutStr = trim(OutStr)//Ext
      else if (FileTable(Num)%Multi == MULTI_INSERT) then
        Ext = Input(len_trim(FileTable(Num)%Shortname,kind=iwp)+1:)
        Loc = index(OutStr,'.',back=.true.,kind=iwp)
        OutStr = ReplaceSubstr(OutStr,Loc,Loc,trim(Ext)//'.')
      end if
    else if ((Num < 0) .and. (Input == 'status')) then
#     ifdef _DEBUGPRINT_
      write(u6,*) 'Using cached "status" entry'
#     endif
      OutStr = trim(StatusFile)
    else
#     ifdef _DEBUGPRINT_
      write(u6,*) 'Assuming $WorkDir/'//trim(Input)
#     endif
      if ((Par == 1)) WD = JoinPath(trim(WD),SlaveDir)
      OutStr = JoinPath(trim(WD)//SubDir,Input)
    end if
  end if
  l2 = len_trim(OutStr,kind=iwp)
# ifdef _DEBUGPRINT_
  write(u6,*) 'Output: ',trim(OutStr)
# endif
end subroutine PrgmTranslate_Mod

subroutine SetSubDir(Dir)
  character(len=*), intent(in) :: Dir
  SubDir = trim(Dir)
end subroutine SetSubDir

#ifndef _GA_
function IsInMem(Filename)
  integer(kind=iwp) :: IsInMem
  character(len=*), intent(in) :: Filename
  unused_var(len(Filename,kind=iwp)) ! GCC 4.8 doesn't like just "unused_var(Filename)" here
  ! since FiM is not in OpenMolcas, always return 0
  IsInMem = 0
end function IsInMem
#endif

! Private procedures follow

! Function to find a file, given its Shortname, in a file table
! Returns the index in the table (or 0 if not found)
function FindFile(Short,Table,Exact)
  integer(kind=iwp) :: FindFile
  character(len=*), intent(in) :: Short
  type(FileEntry), intent(in) :: Table(:)
  logical(kind=iwp), intent(in), optional :: Exact
  integer(kind=iwp) :: i, L
  logical(kind=iwp) :: FindExact
  FindFile = 0
  if (present(Exact)) then
    FindExact = Exact
  else
    FindExact = .false.
  end if
  do i=1,size(Table,kind=iwp)
    ! an entry matches not only if it's equal, also if
    ! the beginning matches and it is a "multi" file
    if (FindExact) then
      if (trim(Short) == trim(Table(i)%Shortname)) then
        FindFile = i
        exit
      end if
    else
      ! prefix test (index() would search the whole of Short for every entry)
      L = len_trim(Table(i)%Shortname,kind=iwp)
      if (L > len(Short,kind=iwp)) cycle
      if (Short(1:L) == Table(i)%Shortname(1:L)) then
        if ((trim(Short) == trim(Table(i)%Shortname)) .or. (Table(i)%Multi /= MULTI_NONE)) then
          FindFile = i
          exit
        end if
      end if
    end if
  end do
end function FindFile

! Return an environment directory used as a structured file-table base.
function GetBaseDir(Name) result(Dir)
  character(len=*), intent(in) :: Name
  character(len=LenFileName) :: Dir
  call get_environment_variable(Name,Dir)
  if ((Name == 'CurrDir') .and. (trim(Dir) == '')) Dir = '.'
end function GetBaseDir

! Function to replace environment variables in a string
! A variable starts with '$' and ends with [ $/.] or the end of the string
function ExpandVars(String,WD)
# ifdef ALLOC_ASSIGN
  character(len=:), allocatable :: ExpandVars
# define LEV Len(ExpandVars)
# else
  character(len=LenFileName) :: ExpandVars
# define LEV Len_Trim(ExpandVars)
# endif
  character(len=*), intent(in) :: String, WD
  integer(kind=iwp) :: Fin, i, Ini, j
  character(len=LenFileName) :: Val, Var
  ! start with a copy of the string, this copy will be modified on the fly
  ExpandVars = String
  Ini = 0
  i = 0
  ! scan the string, not using a fixed loop because the length and index
  ! will change as replacements are done
  do
    i = i+1
    if (i > LEV) exit
    ! the $ marks the start of the variable, find the end
    ! (by default the end of the string)
    if (ExpandVars(i:i) == '$') then
      Ini = i
      Fin = LEV
      do j=i+1,LEV
        if (index(' $/.',ExpandVars(j:j),kind=iwp) /= 0) then
          Fin = j-1
          exit
        end if
      end do
      ! get the value of the variable and replace it in the string
      Var = ExpandVars(Ini+1:Fin)
      select case (Var)
        case ('Project')
          Val = Project
        case ('WorkDir')
          Val = WD
        case default
          call get_environment_variable(Var,Val)
          if (trim(Val) == '') then
            if (Var /= 'SubProject') Val = 'UNK_VAR'
          end if
      end select
      ExpandVars = ReplaceSubstr(ExpandVars,Ini,Fin,trim(Val))
      ! update the index to continue
      i = Ini+len_trim(Val,kind=iwp)-1
    end if
  end do
end function ExpandVars

! Function to replace a substring (between the Ini and Fin positions) with Repl
function ReplaceSubstr(String,Ini,Fin,Repl)
# ifdef ALLOC_ASSIGN
  character(len=:), allocatable :: ReplaceSubstr
# else
  character(len=LenFileName) :: ReplaceSubstr
# endif
  character(len=*), intent(in) :: String, Repl
  integer(kind=iwp), intent(in) :: Ini, Fin
  integer(kind=iwp) :: i, j
  ! make sure the indices are within limits
  i = min(max(1,Ini),len(String,kind=iwp))
  j = min(max(1,Fin),len(String,kind=iwp))
  j = max(i,j)
  ReplaceSubstr = trim(String(:i-1)//Repl//String(j+1:))
end function ReplaceSubstr

function JoinPath(A,B)
  ! Join two path components
# ifdef ALLOC_ASSIGN
  character(len=:), allocatable :: JoinPath
# else
  character(len=2*LenFileName) :: JoinPath
# endif
  character(len=*), intent(in) :: A, B
  character, parameter :: PathSep = '/'
  if (len_trim(A,kind=iwp) == 0) then
    JoinPath = trim(B)
  else if (len_trim(B,kind=iwp) == 0) then
    JoinPath = trim(A)
  else
    JoinPath = trim(A)//PathSep//trim(B)
  end if
end function JoinPath

! Save some often used variables as module variables, for faster access
subroutine PrgmCache()
  use Para_Info, only: mpp_id
  call get_environment_variable('WorkDir',WorkDir)
  call get_environment_variable('FastDir',FastDir)
  call get_environment_variable('Project',Project)
  if (trim(Project) == '') Project = 'Noname'
  if (mpp_id() > 0) write(SlaveDir,'(A,I0)') 'tmp_',mpp_id()
end subroutine PrgmCache

end module prgm
