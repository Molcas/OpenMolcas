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
! from getenvc.c
#define MAXSTR 256

module prgm

use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: iwp, u6

implicit none
private

type FileEntry
  character(len=MAXSTR) :: Filename, Shortname
  character(len=16) :: Attr
end type FileEntry
type(FileEntry), allocatable :: FileTable(:)
character(len=MAXSTR) :: FastDir = '', Project = 'Noname', StatusFile = '', WorkDir = ''
character(len=16) :: SlaveDir = '', SubDir = ''

public :: PrgmFree, PrgmInitC, PrgmTranslate_Mod, SetSubDir
#ifndef _GA_
public :: IsInMem
#endif

! Private extensions to mma interfaces

interface mma_allocate
  module procedure :: fe_mma_allo_1D, fe_mma_allo_1D_lim
end interface
interface mma_deallocate
  module procedure :: fe_mma_free_1D
end interface

contains

subroutine PrgmInitC(ModName,l)
  character(len=*), intent(in) :: ModName
  integer(kind=iwp), intent(in) :: l
  integer(kind=iwp) :: n
  unused_var(l)
  call PrgmCache()
  call ReadPrgmFile(ModName)
  call ReadPrgmFile('global')
  ! Save location of the "status" file, since it will be needed after deallocation
  call PrgmTranslate_Mod('status',5,StatusFile,n,0)
end subroutine PrgmInitC

subroutine PrgmFree()
  call mma_deallocate(FileTable,safe='*')
end subroutine PrgmFree

subroutine PrgmTranslate_Mod(InStr,l1,OutStr,l2,Par)
  character(len=*), intent(in) :: InStr
  integer(kind=iwp), intent(in) :: l1, Par
  character(len=*), intent(out) :: OutStr
  integer(kind=iwp), intent(out) :: l2
  integer(kind=iwp) :: Loc, Num
  logical(kind=iwp) :: Found, Lustre
  character(len=len(InStr)) :: Input
  character(len=MAXSTR) :: Ext, WD
  character(len=16) :: Attr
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
    if (allocated(FileTable)) then
      Num = FindFile(Input,FileTable)
    else
      Num = -1
    end if
    if (Num > 0) then
#     ifdef _DEBUGPRINT_
      write(u6,*) 'File ',trim(Input),' found in table: ',trim(FileTable(Num)%Filename)
#     endif
      ! the value of $WorkDir will depend on some attributes,
      ! pass it to the ExpandVars function
      Attr = FileTable(Num)%Attr
      if (index(Attr,'f',kind=iwp) > 0) WD = FastDir
#     ifdef MOLCAS_LUSTRE
      Lustre = (index(Attr,'l',kind=iwp) > 0)
#     endif
      if ((Par == 1) .and. (.not. Lustre)) WD = trim(WD)//SlaveDir
      OutStr = FileTable(Num)%Filename
      OutStr = ExpandVars(OutStr,trim(WD)//SubDir)
      ! add "extension" to multi files
      if (index(Attr,'*',kind=iwp) > 0) then
        Ext = Input(len_trim(FileTable(Num)%Shortname,kind=iwp)+1:)
        OutStr = trim(OutStr)//Ext
      else if (index(Attr,'.',kind=iwp) > 0) then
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
      if ((Par == 1)) WD = trim(WD)//SlaveDir
      OutStr = ExpandVars('$WorkDir/'//Input,trim(WD)//SubDir)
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

! Subroutine to read the contents of a .prgm file and append them to FileTable
subroutine ReadPrgmFile(ModName)
  character(len=*), intent(in) :: ModName
  integer(kind=iwp) :: Error, i, j, k, Lu, Num
  logical(kind=iwp) :: Found
  character(len=2*MAXSTR) :: FileName
  character(len=MAXSTR) :: Dir, Line
  type(FileEntry), allocatable :: NewTable(:), TempTable(:)
  integer(kind=iwp), external :: isFreeUnit

# include "macros.fh"
  unused_proc(mma_allocate(FileTable,[0,0]))
  call mma_allocate(FileTable,0,label='FileTable',safe='*')

# ifdef _DEBUGPRINT_
  write(u6,*) 'ModName: '//trim(ModName)
# endif

  ! If other locations are enabled, pymolcas should be changed too
  ! Or this should be revamped so that pymolcas writes a pre-parsed file
  call get_environment_variable('MOLCAS',Dir)
  Dir = trim(Dir)//'/data'
  FileName = trim(Dir)//'/'//trim(ModName)//'.prgm'
  inquire(file=FileName,exist=Found)
  if (Found) then
#   ifdef _DEBUGPRINT_
    write(u6,*) 'FileName: '//trim(FileName)
#   endif
    Lu = isFreeUnit(30)
    call molcas_open(Lu,trim(FileName))
    Num = 0
    do
      read(Lu,*,iostat=Error)
      if (Error /= 0) exit
      Num = Num+1
    end do
    call mma_allocate(TempTable,Num,label='TempTable')
    rewind(Lu)
    Num = 0
    do
      read(Lu,'(A)',iostat=Error) Line
      if (Error /= 0) exit
      Line = adjustl(Line)
      if (Line(1:1) == '#') cycle
      if (index(Line,'(prgm)',kind=iwp) /= 0) cycle
      if (index(Line,'(file)',kind=iwp) == 0) cycle
      Num = Num+1
      ! Strip quotes and tabs
      Line = Strip(Line,'"'//char(9))
      Line = adjustl(Line(index(Line,' ',kind=iwp):))
      TempTable(Num)%Shortname = Line(:index(Line,' ',kind=iwp))
      Line = adjustl(Line(index(Line,' ',kind=iwp):))
      TempTable(Num)%Filename = Line(:index(Line,' ',kind=iwp))
      Line = adjustl(Line(index(Line,' ',kind=iwp):))
      TempTable(Num)%Attr = Line(:index(Line,' ',kind=iwp))
    end do
    ! Make sure leftover entries are blanked
    do i=Num+1,size(TempTable,kind=iwp)
      TempTable(i)%Shortname = ''
    end do
    ! Count new unique entries
    j = 0
    do i=1,Num
      if (FindFile(TempTable(i)%Shortname,FileTable,Exact=.true.) > 0) cycle
      if (FindFile(TempTable(i)%Shortname,TempTable(1:i-1),Exact=.true.) > 0) cycle
      j = j+1
    end do
    Num = j
    ! Merge and update FileTable
    call mma_allocate(NewTable,size(FileTable,kind=iwp)+Num,label='FileTable')
    NewTable(1:size(FileTable,kind=iwp)) = FileTable(:)
    k = size(FileTable,kind=iwp)
    do i=1,size(TempTable,kind=iwp)
      if (TempTable(i)%Shortname == '') exit
      Num = k+1
      j = FindFile(TempTable(i)%Shortname,NewTable(1:k),Exact=.true.)
      if (j > 0) Num = j
      NewTable(Num) = TempTable(i)
      k = max(k,Num)
    end do
    call mma_deallocate(FileTable)
    call move_alloc(NewTable,FileTable)
    call mma_deallocate(TempTable)
    close(Lu)
  end if
# ifdef _DEBUGPRINT_
  call ReportPrgm()
# else
  unused_proc(ReportPrgm())
# endif
end subroutine ReadPrgmFile

! Subroutine to print the contents of FileTable
subroutine ReportPrgm()
  integer(kind=iwp) :: i, MaxLen(2)
  character(len=MAXSTR) :: FmtStr
  MaxLen(:) = 0
  do i=1,size(FileTable,kind=iwp)
    MaxLen(1) = max(MaxLen(1),len_trim(FileTable(i)%Shortname,kind=iwp))
    MaxLen(2) = max(MaxLen(2),len_trim(FileTable(i)%Filename,kind=iwp))
  end do
  write(FmtStr,*) '(A',MaxLen(1),',1X,A',MaxLen(2),',1X,"<",A,">")'
  write(u6,*) '===================================='
  write(u6,*) 'Number of entries: ',size(FileTable,kind=iwp)
  do i=1,size(FileTable,kind=iwp)
    write(u6,FmtStr) FileTable(i)%Shortname,FileTable(i)%Filename,trim(FileTable(i)%Attr)
  end do
  write(u6,*) '===================================='
end subroutine ReportPrgm

! Function to strip all the characters in Chars from String (in any position)
function Strip(String,Chars)
# ifdef ALLOC_ASSIGN
  character(len=:), allocatable :: Strip
# else
  character(len=len(String)) :: Strip
# endif
  character(len=*), intent(in) :: String, Chars
  integer(kind=iwp) :: i, j
  character(len=len(String)) :: Tmp
  j = 0
  do i=1,len_trim(String,kind=iwp)
    if (index(Chars,String(i:i),kind=iwp) /= 0) cycle
    j = j+1
    Tmp(j:j) = String(i:i)
  end do
  Strip = trim(Tmp(1:j))
end function Strip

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
        if ((trim(Short) == trim(Table(i)%Shortname)) .or. (index(Table(i)%Attr,'*',kind=iwp) > 0) .or. &
            (index(Table(i)%Attr,'.',kind=iwp) > 0)) then
          FindFile = i
          exit
        end if
      end if
    end if
  end do
end function FindFile

! Function to replace environment variables in a string
! A variable starts with '$' and ends with [ $/.] or the end of the string
function ExpandVars(String,WD)
# ifdef ALLOC_ASSIGN
  character(len=:), allocatable :: ExpandVars
# define LEV Len(ExpandVars)
# else
  character(len=MAXSTR) :: ExpandVars
# define LEV Len_Trim(ExpandVars)
# endif
  character(len=*), intent(in) :: String, WD
  integer(kind=iwp) :: Fin, i, Ini, j
  character(len=MAXSTR) :: Val, Var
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
  character(len=MAXSTR) :: ReplaceSubstr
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

! Save some often used variables as module variables, for faster access
subroutine PrgmCache()
  use Para_Info, only: mpp_id
  call get_environment_variable('WorkDir',WorkDir)
  call get_environment_variable('FastDir',FastDir)
  call get_environment_variable('Project',Project)
  if (trim(Project) == '') Project = 'Noname'
  if (mpp_id() > 0) write(SlaveDir,'(A,I0)') '/tmp_',mpp_id()
end subroutine PrgmCache

! Private extensions to mma_interfaces, using preprocessor templates
! (see mma_util/stdalloc.F90)

! Define fe_mma_allo_1D, fe_mma_allo_1D_lim, fe_mma_free_1D
#define _TYPE_ type(FileEntry)
#  define _SUBR_NAME_ fe_mma
#  define _DIMENSIONS_ 1
#  define _DEF_LABEL_ 'fe_mma'
#  include "mma_allo_template.fh"
#  undef _SUBR_NAME_
#  undef _DIMENSIONS_
#  undef _DEF_LABEL_
#undef _TYPE_

end module prgm
