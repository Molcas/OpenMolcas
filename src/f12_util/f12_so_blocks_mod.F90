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

module F12_SO_Blocks_Mod

use Definitions, only: wp, iwp

implicit none
private

! the action F12_SO_Blocks applies to each block (see there)
abstract interface
  subroutine F12_SO_Act(XInt,nRow,nCol,iCol,i0,j0,k0,l0,iBas,jBas,kBas,lBas)
    import :: wp, iwp
    integer(kind=iwp), intent(in) :: nRow, nCol, iCol, i0, j0, k0, l0, iBas, jBas, kBas, lBas
    real(kind=wp), intent(in) :: XInt(nRow,nCol)
  end subroutine F12_SO_Act
end interface

public :: F12_SO_Blocks

contains

! Enumerate the contiguous blocks of contracted integrals in one shell
! quartet as delivered by Eval_IJKL to Int_PostProcess, and call
! Act(XInt,nRow,nCol,iCol,i0,j0,k0,l0,iBas,jBas,kBas,lBas) for each:
! column iCol of XInt(nRow,nCol) holds the iBas*jBas*kBas*lBas integrals
! (i fastest) of the functions starting at union indices i0, j0, k0, l0
! (F12_Union). For mSym > 1 the SO blocks are enumerated exactly as in
! IndSft2. A given integral can occur more than once (e.g. in diagonal
! shell pairs); Act must handle that (overwrite, or skip duplicates).
subroutine F12_SO_Blocks(ijkl,AOInt,SOInt,nSOint,mSym,nSD,iSD4,Act)

  use F12_Union, only: iUnion
  use SOAO_Info, only: iAOtSO
  use Symmetry_Info, only: nIrrep
  use Index_Functions, only: nTri_Elem

  integer(kind=iwp), intent(in) :: ijkl, nSOint, mSym, nSD, iSD4(0:nSD,4)
  ! AOInt(ijkl,nCmp1*nCmp2*nCmp3*nCmp4) (C1), SOInt(ijkl,nSOint) (symmetry)
  real(kind=wp), intent(in) :: AOInt(ijkl,iSD4(2,1)*iSD4(2,2)*iSD4(2,3)*iSD4(2,4)), SOInt(ijkl,nSOint)
  procedure(F12_SO_Act) :: Act
  integer(kind=iwp) :: i1, i2, i3, i4, i12, i34, iAO(4), iAOst(4), iBas, ic, iCmp(4), iShell(4), iSym(0:7), j, j1, j2, j2max, j3, &
                       j4, j12, jBas, jCmpMx, jSym(0:7), k12, k34, kBas, kSym(0:7), lBas, lCmpMx, lSym(0:7), memSO2
  logical(kind=iwp) :: qij, qijij, qkl, Shij, Shijij, Shkl

  iCmp(:) = iSD4(2,:)
  iShell(:) = iSD4(11,:)
  iAO(:) = iSD4(7,:)
  iAOst(:) = iSD4(8,:)
  iBas = iSD4(19,1)
  jBas = iSD4(19,2)
  kBas = iSD4(19,3)
  lBas = iSD4(19,4)

  if (mSym == 1) then
    ic = 0
    do i4=1,iCmp(4)
      do i3=1,iCmp(3)
        do i2=1,iCmp(2)
          do i1=1,iCmp(1)
            ic = ic+1
            call Act(AOInt,ijkl,iCmp(1)*iCmp(2)*iCmp(3)*iCmp(4),ic,iUnion(0,iAOtSO(iAO(1)+i1,0)+iAOst(1)), &
                     iUnion(0,iAOtSO(iAO(2)+i2,0)+iAOst(2)),iUnion(0,iAOtSO(iAO(3)+i3,0)+iAOst(3)), &
                     iUnion(0,iAOtSO(iAO(4)+i4,0)+iAOst(4)),iBas,jBas,kBas,lBas)
          end do
        end do
      end do
    end do
    return
  end if

  ! symmetry case: the component/irrep loops and the SO pair indexing follow
  ! IndSft2 (integral_util/indsft2.F90) and SymAdp (symadp.F90), with the
  ! scatter into the union basis instead of TInt: carry upstream fixes over
  Shijij = (iSD4(0,1) == iSD4(0,3)) .and. (iSD4(10,1) == iSD4(10,3)) .and. (iSD4(0,2) == iSD4(0,4)) .and. (iSD4(10,2) == iSD4(10,4))
  Shij = (iShell(1) == iShell(2))
  Shkl = (iShell(3) == iShell(4))
  k12 = 0
  k34 = 0
  memSO2 = 0
  do i1=1,iCmp(1)
    do j=0,nIrrep-1
      iSym(j) = merge(1,0,iAOtSO(iAO(1)+i1,j) > 0)
    end do
    jCmpMx = iCmp(2)
    if (Shij) jCmpMx = i1
    do i2=1,jCmpMx
      do j=0,nIrrep-1
        jSym(j) = merge(1,0,iAOtSO(iAO(2)+i2,j) > 0)
      end do
      qij = i1 == i2
      if (iShell(2) > iShell(1)) then
        i12 = iCmp(2)*(i1-1)+i2
      else
        i12 = iCmp(1)*(i2-1)+i1
      end if
      do i3=1,iCmp(3)
        do j=0,nIrrep-1
          kSym(j) = merge(1,0,iAOtSO(iAO(3)+i3,j) > 0)
        end do
        lCmpMx = iCmp(4)
        if (Shkl) lCmpMx = i3
        do i4=1,lCmpMx
          do j=0,nIrrep-1
            lSym(j) = merge(1,0,iAOtSO(iAO(4)+i4,j) > 0)
          end do
          qkl = i3 == i4
          if (iShell(4) > iShell(3)) then
            i34 = iCmp(4)*(i3-1)+i4
          else
            i34 = iCmp(3)*(i4-1)+i3
          end if
          if (Shijij .and. (i34 > i12)) cycle
          qijij = (Shijij .and. (i12 == i34))
          do j1=0,nIrrep-1
            if (iSym(j1) == 0) cycle
            j2max = nIrrep-1
            if (Shij .and. qij) j2max = j1
            do j2=0,j2max
              if (jSym(j2) == 0) cycle
              j12 = ieor(j1,j2)
              if (qijij) then
                if (Shij .and. qij) then
                  k12 = nTri_Elem(j1)+j2+1
                else if (Shij) then
                  k12 = nIrrep*j1+j2+1
                else if (iShell(1) > iShell(2)) then
                  k12 = nIrrep*j1+j2+1
                else
                  k12 = nIrrep*j2+j1+1
                end if
              end if
              do j3=0,nIrrep-1
                if (kSym(j3) == 0) cycle
                j4 = ieor(j12,j3)
                if (lSym(j4) == 0) cycle
                if (Shkl .and. qkl .and. (j4 > j3)) cycle
                if (qijij) then
                  if (Shkl .and. qkl) then
                    k34 = nTri_Elem(j3)+j4+1
                  else if (Shkl) then
                    k34 = nIrrep*j3+j4+1
                  else if (iShell(3) > iShell(4)) then
                    k34 = nIrrep*j3+j4+1
                  else
                    k34 = nIrrep*j4+j3+1
                  end if
                  if (k34 > k12) cycle
                end if
                memSO2 = memSO2+1
                call Act(SOInt,ijkl,nSOint,memSO2,iUnion(j1,iAOtSO(iAO(1)+i1,j1)+iAOst(1)), &
                         iUnion(j2,iAOtSO(iAO(2)+i2,j2)+iAOst(2)),iUnion(j3,iAOtSO(iAO(3)+i3,j3)+iAOst(3)), &
                         iUnion(j4,iAOtSO(iAO(4)+i4,j4)+iAOst(4)),iBas,jBas,kBas,lBas)
              end do
            end do
          end do
        end do
      end do
    end do
  end do

end subroutine F12_SO_Blocks

end module F12_SO_Blocks_Mod
