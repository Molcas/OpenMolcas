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

subroutine CalcDT(nMult,nGrdPt,natom,nAtQM,IsMM,Coord,Grid,T,TT,TTT,Ext,DB,DTT,iGrdTyp,DGrid)
! Derivatives of the ESPF cartesian tensor T and of B = ExtPot[TtT^-1]Tt:
!  1) dT    = dT/dx + Sum_k dT/dq_k * dq_k/dx
!  2) dTT   = (dTt.T+Tt.dT)
!  3) dTTTT = (dTt.T+Tt.dT)((TtT)**-1)
!  4) dTT   = d((TtT)**-1) = -((TtT)**-1)(dTt.T+Tt.dT)((TtT)**-1)
!  5) dTTT = d((TtT)**-1)*Tt + ((TtT)**-1)*dTt
! The dependency of T with respect to the grid points is taken into
! account if the LEBEDEV grid is used (iGrdTyp == 3).
!
! The grid points are processed in blocks of at most MxBlk points, so the
! four-index arrays DT and DTTT never exist at full size: step 1 is
! recomputed per block in the second pass (it is cheap), and step 5 is
! combined with CalcDB block by block, filling DB block by block. Only DTT,
! of size (nMult,nMult,3,nAtQM), is kept at full size. Steps 2-5 are
! evaluated as dgemm matrix products on (iQM,xyz) slices instead of
! scalar loops.

use Data_Structures, only: Alloc4DArray_Type
use espf_global, only: MxExtPotComp, LebW, LebDW
use stdalloc, only: mma_allocate, mma_deallocate
use BLAS_wrappers, only: dgemm_
use Constants, only: Zero, One, Three
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: nMult, nGrdPt, natom, nAtQM, IsMM(natom), iGrdTyp
real(kind=wp), intent(in) :: Coord(3,natom), Grid(3,nGrdPt), T(nMult,nGrdPt), TT(nMult,nMult), &
                              TTT(nGrdPt,nMult), Ext(MxExtPotComp,natom)
real(kind=wp), intent(inout) :: DTT(nMult,nMult,3,nAtQM)
real(kind=wp), intent(out) :: DB(nGrdPt,3,nAtQM)
type(Alloc4DArray_Type), intent(in) :: DGrid
integer(kind=iwp) :: iBlk, iMlt, iP1, iP2, iPnt, iQM, iXYZ, jMlt, nB, nOrd
real(kind=wp) :: DG(3,3), DGall(3,3,nAtQM)
real(kind=wp), allocatable :: Buf(:,:), DBb(:,:,:), DTb(:,:,:,:), DTTTb(:,:,:,:), Scr(:,:), TTTb(:,:), WTb(:,:)
integer(kind=iwp), parameter :: MxBlk = 1024

nOrd = nMult/nAtQM

call mma_allocate(DTb,nMult,MxBlk,3,nAtQM,label='DTb')
call mma_allocate(WTb,nMult,MxBlk,label='WTb')
call mma_allocate(Buf,nMult,MxBlk,label='Buf')
call mma_allocate(Scr,nMult,nMult,label='Scr')

DTT(:,:,:,:) = Zero

! Pass 1: steps 1+2, block by block (accumulate DTT)

do iP1=1,nGrdPt,MxBlk
  iP2 = min(iP1+MxBlk-1,nGrdPt)
  nB = iP2-iP1+1
  call Step1(nB,iP1)
  WTb(:,1:nB) = T(:,iP1:iP2)
  if (allocated(LebW)) then
    do iBlk=1,nB
      iPnt = iP1+iBlk-1
      WTb(:,iBlk) = LebW(iPnt)*T(:,iPnt)
    end do
  end if
  ! Step 2: DTT(:,:,xyz,iQM) += sum_p [dw_p T_p T_p^t + w_p (dT_p T_p^t + T_p dT_p^t)]
  !                                = Buf*Tb^t + Scr + Scr^t  with Scr = WTb*dTb^t
  do iQM=1,nAtQM
    do iXYZ=1,3
      call dgemm_('N','T',nMult,nMult,nB,One,WTb,nMult,DTb(1,1,iXYZ,iQM),nMult,Zero,Scr,nMult)
      if (allocated(LebDW)) then
        do iBlk=1,nB
          iPnt = iP1+iBlk-1
          Buf(:,iBlk) = LebDW(iPnt,iXYZ,iQM)*T(:,iPnt)
        end do
      else
        Buf(:,1:nB) = Zero
      end if
      call dgemm_('N','T',nMult,nMult,nB,One,Buf,nMult,T(1,iP1),nMult,One,DTT(1,1,iXYZ,iQM),nMult)
      do jMlt=1,nMult
        do iMlt=1,nMult
          DTT(iMlt,jMlt,iXYZ,iQM) = DTT(iMlt,jMlt,iXYZ,iQM)+Scr(iMlt,jMlt)+Scr(jMlt,iMlt)
        end do
      end do
    end do
  end do
end do

! Steps 3+4: dTT = -TT*(DTT*TT), per (iQM,xyz) slice

do iQM=1,nAtQM
  do iXYZ=1,3
    call dgemm_('N','N',nMult,nMult,nMult,One,DTT(1,1,iXYZ,iQM),nMult,TT,nMult,Zero,Scr,nMult)
    call dgemm_('N','N',nMult,nMult,nMult,-One,TT,nMult,Scr,nMult,Zero,DTT(1,1,iXYZ,iQM),nMult)
  end do
end do

! Pass 2: steps 1+5 per block, then CalcDB for the block -> DB

do iP1=1,nGrdPt,MxBlk
  iP2 = min(iP1+MxBlk-1,nGrdPt)
  nB = iP2-iP1+1
  call Step1(nB,iP1)
  WTb(:,1:nB) = T(:,iP1:iP2)
  if (allocated(LebW)) then
    do iBlk=1,nB
      iPnt = iP1+iBlk-1
      WTb(:,iBlk) = LebW(iPnt)*T(:,iPnt)
    end do
  end if
  ! DTTTb is allocated per block with exact size nB, so that the whole array
  ! can be passed to CalcDB (explicit-shape dummies need sequence association).
  call mma_allocate(DTTTb,nMult,nB,3,nAtQM,label='DTTTb')
  ! Step 5: DTTT(:,:,xyz,iQM) = TT*(dw*Tb + w*dTb) + DTT*WTb, per (iQM,xyz)
  do iQM=1,nAtQM
    do iXYZ=1,3
      if (allocated(LebDW)) then
        do iBlk=1,nB
          iPnt = iP1+iBlk-1
          Buf(:,iBlk) = LebDW(iPnt,iXYZ,iQM)*T(:,iPnt)+LebW(iPnt)*DTb(:,iBlk,iXYZ,iQM)
        end do
      else
        Buf(:,1:nB) = DTb(:,1:nB,iXYZ,iQM)
      end if
      call dgemm_('N','N',nMult,nB,nMult,One,TT,nMult,Buf,nMult,Zero,DTTTb(1,1,iXYZ,iQM),nMult)
      call dgemm_('N','N',nMult,nB,nMult,One,DTT(1,1,iXYZ,iQM),nMult,WTb,nMult,One,DTTTb(1,1,iXYZ,iQM),nMult)
    end do
  end do
  ! CalcDB has explicit-shape dummies, so the TTT/DTTT/DB blocks are staged
  ! through small per-block buffers of exact size nB (whole-array arguments,
  ! i.e. plain sequence association).
  call mma_allocate(TTTb,nB,nMult,label='TTTb')
  call mma_allocate(DBb,nB,3,nAtQM,label='DBb')
  TTTb(1:nB,:) = TTT(iP1:iP2,:)
  call CalcDB(nMult,nB,natom,nAtQM,IsMM,TTTb,DTTTb,Ext,DBb)
  DB(iP1:iP2,:,:) = DBb(1:nB,:,:)
  call mma_deallocate(TTTb)
  call mma_deallocate(DBb)
  call mma_deallocate(DTTTb)
end do

call mma_deallocate(DTb)
call mma_deallocate(WTb)
call mma_deallocate(Buf)
call mma_deallocate(Scr)

contains

subroutine Step1(nB,iP1)
! Step 1 for the grid points iP1..iP1+nB-1, result in DTb(:,1:nB,:,:).
! The grid-point derivatives DG depend only on (iPnt,jQM), so they are
! loaded once per grid point instead of once per (iPnt,iAt,jQM).
integer(kind=iwp), intent(in) :: nB, iP1
integer(kind=iwp) :: iAt1, iBlk1, iQM1, jQM1
real(kind=wp) :: dIJ1, R1, R21, R31, R51, X1, Y1, Z1

do iBlk1=1,nB
  iPnt = iP1+iBlk1-1
  DGall(:,:,:) = Zero
  if ((iGrdTyp == 3) .and. allocated(DGrid%A)) then
    do jQM1=1,nAtQM
      DGall(:,:,jQM1) = DGrid%A(iPnt,jQM1,:,:)
    end do
  end if
  iQM1 = 0
  do iAt1=1,natom
    if (IsMM(iAt1) == 1) cycle
    iQM1 = iQM1+1
    X1 = Grid(1,iPnt)-Coord(1,iAt1)
    Y1 = Grid(2,iPnt)-Coord(2,iAt1)
    Z1 = Grid(3,iPnt)-Coord(3,iAt1)
    R1 = sqrt(X1*X1+Y1*Y1+Z1*Z1)
    R21 = R1*R1
    R31 = R21*R1
    R51 = R21*R31
    do jQM1=1,nAtQM
      DG(:,:) = DGall(:,:,jQM1)
      dIJ1 = Zero
      if (iQM1 == jQM1) dIJ1 = One
      if (nOrd == 1) then
        DTb(iQM1,iBlk1,1,jQM1) = X1/R31*(dIJ1-DG(1,1))+Y1/R31*(-DG(2,1))+Z1/R31*(-DG(3,1))
        DTb(iQM1,iBlk1,2,jQM1) = X1/R31*(-DG(1,2))+Y1/R31*(dIJ1-DG(2,2))+Z1/R31*(-DG(3,2))
        DTb(iQM1,iBlk1,3,jQM1) = X1/R31*(-DG(1,3))+Y1/R31*(-DG(2,3))+Z1/R31*(dIJ1-DG(3,3))
      else
        DTb(4*iQM1-3,iBlk1,1,jQM1) = X1/R31*(dIJ1-DG(1,1))+Y1/R31*(-DG(2,1))+Z1/R31*(-DG(3,1))
        DTb(4*iQM1-3,iBlk1,2,jQM1) = X1/R31*(-DG(1,2))+Y1/R31*(dIJ1-DG(2,2))+Z1/R31*(-DG(3,2))
        DTb(4*iQM1-3,iBlk1,3,jQM1) = X1/R31*(-DG(1,3))+Y1/R31*(-DG(2,3))+Z1/R31*(dIJ1-DG(3,3))
        DTb(4*iQM1-2,iBlk1,1,jQM1) = (three*X1*X1-R21)/R51*(dIJ1-DG(1,1))+(three*X1*Y1)/R51*(-DG(2,1))+(three*X1*Z1)/R51*(-DG(3,1))
        DTb(4*iQM1-2,iBlk1,2,jQM1) = (three*X1*X1-R21)/R51*(-DG(1,2))+(three*X1*Y1)/R51*(dIJ1-DG(2,2))+(three*X1*Z1)/R51*(-DG(3,2))
        DTb(4*iQM1-2,iBlk1,3,jQM1) = (three*X1*X1-R21)/R51*(-DG(1,3))+(three*X1*Y1)/R51*(-DG(2,3))+(three*X1*Z1)/R51*(dIJ1-DG(3,3))
        DTb(4*iQM1-1,iBlk1,1,jQM1) = (three*Y1*X1)/R51*(dIJ1-DG(1,1))+(three*Y1*Y1-R21)/R51*(-DG(2,1))+(three*Y1*Z1)/R51*(-DG(3,1))
        DTb(4*iQM1-1,iBlk1,2,jQM1) = (three*Y1*X1)/R51*(-DG(1,2))+(three*Y1*Y1-R21)/R51*(dIJ1-DG(2,2))+(three*Y1*Z1)/R51*(-DG(3,2))
        DTb(4*iQM1-1,iBlk1,3,jQM1) = (three*Y1*X1)/R51*(-DG(1,3))+(three*Y1*Y1-R21)/R51*(-DG(2,3))+(three*Y1*Z1)/R51*(dIJ1-DG(3,3))
        DTb(4*iQM1,iBlk1,1,jQM1) = (three*Z1*X1)/R51*(dIJ1-DG(1,1))+(three*Z1*Y1)/R51*(-DG(2,1))+(three*Z1*Z1-R21)/R51*(-DG(3,1))
        DTb(4*iQM1,iBlk1,2,jQM1) = (three*Z1*X1)/R51*(-DG(1,2))+(three*Z1*Y1)/R51*(dIJ1-DG(2,2))+(three*Z1*Z1-R21)/R51*(-DG(3,2))
        DTb(4*iQM1,iBlk1,3,jQM1) = (three*Z1*X1)/R51*(-DG(1,3))+(three*Z1*Y1)/R51*(-DG(2,3))+(three*Z1*Z1-R21)/R51*(dIJ1-DG(3,3))
      end if
    end do
  end do
  if (iQM1 /= nAtQM) then
    write(u6,'(A)') ' Error in espf/calcdt: iQM != nAtQM !!!'
    call Abend()
  end if
end do

end subroutine Step1

end subroutine CalcDT
