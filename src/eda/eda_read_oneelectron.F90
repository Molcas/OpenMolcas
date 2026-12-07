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
! Copyright (C) 2026, Okan Koeksal                                     *
!***********************************************************************

subroutine EDA_Read_OneElectron(nBas,H,S,Enuc,ierr,Message)

use Index_Functions, only: nTri_Elem
use Para_Info, only: Is_Real_Par, MyRank, nProcs
use OneDat, only: sNoNuc, sNoOri
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nBas
real(kind=wp), intent(out) :: H(nBas,nBas), S(nBas,nBas), Enuc
integer(kind=iwp), intent(out) :: ierr
character(len=*), intent(out) :: Message
integer(kind=iwp) :: AnyError, CloseRC, iComp, iOpt, iSym, LuOne, nPair, rc
logical(kind=iwp) :: Failed, IsParallel, Opnd
character(len=8) :: Label
real(kind=wp), allocatable :: Buf(:)

IsParallel = (nProcs > 1) .and. Is_Real_Par()

ierr = 0
Message = ''
H(:,:) = Zero
S(:,:) = Zero
Enuc = Zero
Opnd = .false.
rc = 0
CloseRC = 0
LuOne = 41
nPair = nTri_Elem(nBas)

! ONEINT access is local in the Molcas reader layer.  Read the complete
! one-electron data only on rank 0 and broadcast it by a global sum from
! zero-filled arrays on the remaining ranks.
if (.not. IsParallel .or. (MyRank == 0)) then
  call mma_allocate(Buf,nPair+4,Label='Buf')

  call OpnOne(rc,0,'ONEINT',LuOne)
  if (rc == 0) then
    Opnd = .true.
    iOpt = ibset(ibset(0,sNoOri),sNoNuc)
    iComp = 1
    iSym = 1

    Label = 'OneHam'
    call RdOne(rc,iOpt,Label,iComp,Buf,iSym)
    if (rc == 0) call Square(Buf,H,nBas,1,nBas)

    if (rc == 0) then
      Label = 'Mltpl  0'
      call RdOne(rc,iOpt,Label,iComp,Buf,iSym)
      if (rc == 0) call Square(Buf,S,nBas,1,nBas)
    end if

    if (rc == 0) call Get_dScalar('PotNuc',Enuc)
  end if

  if (Opnd) then
    call ClsOne(CloseRC,0)
    Opnd = .false.
    if ((rc == 0) .and. (CloseRC /= 0)) rc = CloseRC
  end if
  call mma_deallocate(Buf)
end if

Failed = (rc /= 0)
AnyError = 0
if (Failed) AnyError = 1
if (IsParallel) call gaIgOP_SCAL(AnyError,'max')
if (AnyError /= 0) then
  ierr = 1
  if (Failed) then
    Message = 'Unable to read ONEINT for EDA.'
  else
    Message = 'ONEINT reading failed on another MPI rank.'
  end if
  return
end if

if (IsParallel) then
  call GADGOp(H(1,1),nBas*nBas,'+')
  call GADGOp(S(1,1),nBas*nBas,'+')
  call GADGOp_SCAL(Enuc,'+')
end if

end subroutine EDA_Read_OneElectron
