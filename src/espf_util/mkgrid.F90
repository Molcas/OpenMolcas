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

subroutine MkGrid(natom,Cord,Grid,nGrdPt,iRMax,DeltaR,Forces,IsMM,iGrdTyp,DGrid,nAtQM)

use espf_global, only: nLebPt
use Data_Structures, only: Alloc2DArray_Type, Alloc4DArray_Type
use rctfld_module, only: DoDeriv
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Angstrom
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: natom, iRMax, IsMM(natom), iGrdTyp, nAtQM
real(kind=wp), intent(in) :: Cord(3,natom), DeltaR
type(Alloc2DArray_Type), intent(out) :: Grid
integer(kind=iwp), intent(inout) :: nGrdPt
logical(kind=iwp), intent(in) :: Forces
type(Alloc4DArray_Type), intent(out) :: DGrid
integer(kind=iwp) :: iPL, iPt, nGrdPt_old, nPts
real(kind=wp) :: Dum(1), DumDG(1,1,3,3)
logical(kind=iwp) :: Process
integer(kind=iwp), allocatable :: AN(:)
real(kind=wp), allocatable :: Chrg(:)
integer(kind=iwp), external :: iPL_espf

iPL = iPL_espf()

call mma_allocate(AN,natom,label='Atomic Numbers')
call mma_allocate(Chrg,natom,label='Get_Atoms')
call Get_dArray('Nuclear charge',Chrg,natom)
AN(:) = int(Chrg(:),kind=iwp)
call mma_deallocate(Chrg)
nGrdPt_old = nGrdPt

! PNT grid

if (abs(iGrdTyp) == 1) then
  Process = (iGrdTyp == 1)
  ! Count the points first: PNT with Process=.false. does not write to Grid,
  ! so the allocation below always matches the number of points written
  call PNT(u6,natom,Cord,iRMax,DeltaR,AN,nPts,Dum,IsMM,.false.)
  if (nPts <= 0) then
    write(u6,'(A)') ' Error in espf/mkgrid: nGrdPt < 0 !!!'
    call Quit_OnUserError()
  end if
  if (Process) then
    if ((nGrdPt /= 0) .and. (nPts /= nGrdPt)) then
      write(u6,'(A,2I10)') 'MkGrid: inconsistency in nGrdPt (PNT):',nGrdPt,nPts
      call Abend()
    end if
    nGrdPt = nPts
    call mma_allocate(Grid%A,3,nGrdPt,label='ESPF_Grid')
    call PNT(u6,natom,Cord,iRMax,DeltaR,AN,nGrdPt,Grid%A,IsMM,.true.)
  else
    nGrdPt = nPts
  end if

  ! Printing the PNT point coordinates

  if (Process .and. (.not. DoDeriv)) then
    if (iPL >= 4) then
      write(u6,'(A,I5,A)') ' PNT grid (in angstrom)'
      do iPt=1,nGrdPt
        write(u6,'(A4,3F15.6)') ' X  ',Grid%A(:,iPt)*Angstrom
      end do
    end if
  end if

else if (abs(iGrdTyp) == 3) then

  ! LEBEDEV grid (atom-centered Lebedev spheres, with analytic grid derivatives)

  Process = (iGrdTyp == 3)
  call LebGrid(natom,Cord,AN,iRMax,DeltaR,nLebPt,IsMM,nGrdPt,Dum,DumDG,nAtQM,.false.,.false.)
  if (nGrdPt <= 0) then
    write(u6,'(A)') ' Error in espf/mkgrid: nGrdPt < 0 !!!'
    call Quit_OnUserError()
  end if
  if (Process) then
    call mma_allocate(Grid%A,3,nGrdPt,label='ESPF_Grid')
    if (Forces) then
      call mma_allocate(DGrid%A,nGrdPt,nAtQM,3,3,label='ESPF_DGrid')
      call LebGrid(natom,Cord,AN,iRMax,DeltaR,nLebPt,IsMM,nGrdPt,Grid%A,DGrid%A,nAtQM,.true.,.true.)
    else
      call LebGrid(natom,Cord,AN,iRMax,DeltaR,nLebPt,IsMM,nGrdPt,Grid%A,DumDG,nAtQM,.false.,.true.)
    end if
  end if

else
  write(u6,'(A,I2)') ' Error in espf/mkgrid: unknown iGrdTyp = ',iGrdTyp
  call Quit_OnUserError()
end if
if ((nGrdPt_old /= 0) .and. (nGrdPt /= nGrdPt_old)) then
  write(u6,'(A,2i10)') 'MkGrid: inconsistency in nGrdPt:',nGrdPt_old,nGrdPt
  call Abend()
end if
call mma_deallocate(AN)

end subroutine MkGrid
