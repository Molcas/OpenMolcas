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
!
! F12_Union: index map from Seward's SO numbering to the "union" basis
! OBS + ABS used by the F12 code. Per irrep j the union block is
!
!   [ OBS : nB(j) functions | ABS : nA(j) functions ]
!
! and the irrep blocks follow each other (offsets iOffU). Within an
! irrep Seward numbers the valence SOs first (1..nB); the positions of
! the ABS SOs among the RI auxiliary (and dummy) SOs depend on the shell
! processing order, so they are determined by scanning the ABS shells
! (basis mode 'ABS'): iRel2U(r,j) gives the union index of an ABS SO
! with irrep-relative index r. Requires Seward's basis information
! (IniSew) when UseABS is set.

module F12_Union

use Basis_Info, only: iCnttp_Dummy, nBas, nBas_ABS, nBas_Aux
use iSD_data, only: iSD
use SOAO_Info, only: iAOtSO
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: iwp, u6

implicit none
private

! per irrep j: nB(j) OBS, nA(j) ABS, nR(j) RI auxiliary SOs; union SOs
! nU(j) = nB(j)+nA(j) at offset iOffU(j) (OBS first), nUT in total; nIrr irreps
integer(kind=iwp) :: iOffU(0:7) = 0, nA(0:7) = 0, nB(0:7) = 0, nIrr = 1, nR(0:7) = 0, nU(0:7) = 0, nUT = 0
! iRel2U(r,j): union index of SO r of irrep j if it is an ABS SO (else 0);
! iRel2X(r,j): its RI auxiliary index (nUT+1..), 0 for the dummy, -1 other
integer(kind=iwp), allocatable :: iRel2U(:,:), iRel2X(:,:)
! RI auxiliary functions (density fitting), mapped to nUT+1..nUT+nXT; the
! RI dummy shell is mapped to 0 (see F12_Union_Aux)
integer(kind=iwp) :: iOffX(0:7) = 0, nX(0:7) = 0, nXT = 0
! the RI auxiliary map exists (F12_Union_Aux) / the union includes the ABS
logical(kind=iwp) :: WithAux = .false.
logical(kind=iwp) :: WithABS = .false.

public :: F12_Union_Aux, F12_Union_Free, F12_Union_Init, iOffU, iOffX, iUnion, nA, nB, nIrr, nU, nUT, nX, nXT, WithABS, WithAux

contains

! set up the union indexing from the Seward basis info; UseABS: include the
! ABS (else union = OBS); releases the previous maps
subroutine F12_Union_Init(UseABS)

  use Symmetry_Info, only: nIrrep

  logical(kind=iwp), intent(in) :: UseABS
  integer(kind=iwp) :: j

  WithABS = UseABS
  nIrr = nIrrep
  nUT = 0
  do j=0,nIrr-1
    nB(j) = nBas(j)
    nR(j) = nBas_Aux(j)
    if (WithABS) then
      nA(j) = nBas_ABS(j)
    else
      nA(j) = 0
    end if
    nU(j) = nB(j)+nA(j)
    iOffU(j) = nUT
    nUT = nUT+nU(j)
  end do
  call F12_Union_Free()
  WithAux = .false.
  nX(:) = 0
  nXT = 0
  if (WithABS) call Scan_ABS()

end subroutine F12_Union_Init

! irrep-relative indices of the ABS SOs -> union indices
subroutine Scan_ABS()

  integer(kind=iwp) :: i, iAO, iBas, iCmp, iS, j, k, mRel, n, nSkal, r0
  logical(kind=iwp), allocatable :: Mark(:,:)

  mRel = 0
  do j=0,nIrr-1
    mRel = max(mRel,nB(j)+nR(j)+nA(j)+2)
  end do
  call mma_allocate(Mark,[1,mRel],[0,nIrr-1],label='U_Mark')
  Mark(:,:) = .false.
  call Set_Basis_Mode('ABS    ')   ! Set_Basis_Mode reads 7 characters
  call Setup_iSD()
  call Nr_Shells(nSkal)
  do iS=1,nSkal
    iCmp = iSD(2,iS)
    iBas = iSD(3,iS)
    iAO = iSD(7,iS)
    do i=1,iCmp
      do j=0,nIrr-1
        r0 = iAOtSO(iAO+i,j)
        if (r0 <= 0) cycle
        if (r0+iBas-1 > mRel) then
          write(u6,*) 'F12_Union: ABS SO index out of range',r0,iBas,mRel
          call Abend()
        end if
        Mark(r0:r0+iBas-1,j) = .true.
      end do
    end do
  end do
  call Free_iSD()
  call Set_Basis_Mode('Valence')
  call mma_allocate(iRel2U,[1,mRel],[0,nIrr-1],label='iRel2U')
  iRel2U(:,:) = 0
  do j=0,nIrr-1
    n = 0
    do k=1,mRel
      if (Mark(k,j)) then
        if (k <= nB(j)) then
          write(u6,*) 'F12_Union: ABS SO overlaps the valence SOs, irrep, index',j,k
          call Abend()
        end if
        n = n+1
        iRel2U(k,j) = iOffU(j)+nB(j)+n
      end if
    end do
    if (n /= nA(j)) then
      write(u6,*) 'F12_Union: inconsistent number of ABS SOs, irrep',j,n,nA(j)
      call Abend()
    end if
  end do
  call mma_deallocate(Mark)

end subroutine Scan_ABS

! Map of the RI auxiliary functions (shells with Aux = .true. that are
! not the dummy shell): irrep j, k-th auxiliary function -> nUT+iOffX(j)+k;
! the dummy function -> 0. Requires F12_Union_Init(.true.) before.
subroutine F12_Union_Aux()

  integer(kind=iwp) :: i, iAO, iBas, iCmp, iCnttp, iS, j, k, mRel, n, nSkal, r0
  integer(kind=iwp), allocatable :: Kind_(:,:)    ! 0 none, 1 aux, 2 dummy

  mRel = 0
  do j=0,nIrr-1
    mRel = max(mRel,nB(j)+nBas_Aux(j)+nA(j)+2)
  end do
  call mma_allocate(Kind_,[1,mRel],[0,nIrr-1],label='U_Kind')
  Kind_(:,:) = 0
  call Set_Basis_Mode('Auxiliary')
  call Setup_iSD()
  call Nr_Shells(nSkal)
  do iS=1,nSkal
    iCmp = iSD(2,iS)
    iBas = iSD(3,iS)
    iAO = iSD(7,iS)
    iCnttp = iSD(13,iS)
    do i=1,iCmp
      do j=0,nIrr-1
        r0 = iAOtSO(iAO+i,j)
        if (r0 <= 0) cycle
        if (r0+iBas-1 > mRel) then
          write(u6,*) 'F12_Union_Aux: SO index out of range',r0,iBas,mRel
          call Abend()
        end if
        Kind_(r0:r0+iBas-1,j) = merge(2,1,iCnttp == iCnttp_Dummy)
      end do
    end do
  end do
  call Free_iSD()
  call Set_Basis_Mode('Valence')
  if (allocated(iRel2X)) call mma_deallocate(iRel2X)
  call mma_allocate(iRel2X,[1,mRel],[0,nIrr-1],label='iRel2X')
  iRel2X(:,:) = -1
  nXT = 0
  do j=0,nIrr-1
    iOffX(j) = nXT
    n = 0
    do k=1,mRel
      if (Kind_(k,j) == 1) then
        n = n+1
        iRel2X(k,j) = nUT+nXT+n
      else if (Kind_(k,j) == 2) then
        iRel2X(k,j) = 0
      end if
    end do
    nX(j) = n
    nXT = nXT+n
  end do
  call mma_deallocate(Kind_)
  WithAux = nXT > 0
  if (.not. WithAux) then
    write(u6,*) 'F12_Union_Aux: no RI auxiliary basis (RICD/RIJ/... in GATEWAY)'
    call Abend()
  end if

end subroutine F12_Union_Aux

! union index of the SO with irrep-relative index r in irrep j
function iUnion(j,r)

  integer(kind=iwp) :: iUnion
  integer(kind=iwp), intent(in) :: j, r

  ! valence (OBS)
  if ((r >= 1) .and. (r <= nB(j))) then
    iUnion = iOffU(j)+r
    return
  end if
  ! ABS
  if (WithABS .and. allocated(iRel2U)) then
    if ((r >= 1) .and. (r <= size(iRel2U,1,kind=iwp))) then
      if (iRel2U(r,j) > 0) then
        iUnion = iRel2U(r,j)
        return
      end if
    end if
  end if
  ! RI auxiliary function (> nUT) or the RI dummy function (0)
  if (WithAux .and. allocated(iRel2X)) then
    if ((r >= 1) .and. (r <= size(iRel2X,1,kind=iwp))) then
      if (iRel2X(r,j) >= 0) then
        iUnion = iRel2X(r,j)
        return
      end if
    end if
  end if
  write(u6,*) 'iUnion: SO is neither valence, ABS nor RI auxiliary, irrep, r =',j,r
  call Abend()
  iUnion = 0

end function iUnion

! release the union and RI-auxiliary index maps (end of an F12 calculation)
subroutine F12_Union_Free()
  if (allocated(iRel2U)) call mma_deallocate(iRel2U)
  if (allocated(iRel2X)) call mma_deallocate(iRel2X)
  WithAux = .false.
end subroutine F12_Union_Free

end module F12_Union
