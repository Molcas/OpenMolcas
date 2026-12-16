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

subroutine ROMP2_Fock(FA,FB,ierr,Message)

use Index_Functions, only: nTri_Elem
use UMP2_Global, only: CAlpha, CBeta, DoCholesky, ESCF, nBas, nOccA, nOccB, OpenShell_Read_OneHam, OpenShell_SyncError
use Para_Info, only: Is_Real_Par, MyRank, nProcs
use ROMP2_Cholesky, only: ROMP2_Cho_Fock
use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
use Constants, only: Zero, One, Two, Twelve, Half
use Definitions, only: wp, iwp, u6

implicit none
real(kind=wp), intent(out) :: FA(nBas,nBas), FB(nBas,nBas)
integer(kind=iwp), intent(out) :: ierr
character(len=*), intent(out) :: Message
integer(kind=iwp) :: avail, fbasis(8), fs, keep(8), lBuf, lu, nBasArr(8), np, rc, rc2, skip(8)
real(kind=wp) :: echeck, enuc, grad, oa, ob, pa, pb, required
logical(kind=iwp) :: exists, opnd, SquareFlag
real(kind=wp), allocatable :: Buf(:), DA(:,:), DB(:,:), DLT(:), FLT(:), H(:,:), MA(:,:), MB(:,:), T(:,:)

ierr = 1
Message = 'ROMP2 Fock construction failed.'
opnd = .false.
np = nTri_Elem(nBas)
lBuf = max(np+4,65536)
required = Twelve*real(nBas,kind=wp)**2+real(lBuf,kind=wp)+131072.0_wp
call mma_maxDBLE(avail)
rc = 0
if (required > 0.8_wp*real(avail,kind=wp)) then
  rc = 1
  Message = 'Insufficient memory for ROMP2 reference Fock construction.'
end if
call OpenShell_SyncError(rc,Message)
if (rc /= 0) return
if (.not. DoCholesky) then
  call f_Inquire('ORDINT',exists)
  rc = 0
  if (.not. exists) then
    rc = 1
    Message = 'Conventional ROMP2 requires stored ORDINT: use SEWARD NoCholesky.'
  end if
  call OpenShell_SyncError(rc,Message)
  if (rc /= 0) return
  call mma_allocate(Buf,lBuf,Label='ROMP2 integral buffer')
  call mma_allocate(DLT,np,Label='ROMP2 folded density')
  call mma_allocate(FLT,np,Label='ROMP2 folded Fock')
end if
call mma_allocate(H,nBas,nBas,Label='ROMP2 core Hamiltonian')
call mma_allocate(DA,nBas,nBas,Label='ROMP2 density alpha')
call mma_allocate(DB,nBas,nBas,Label='ROMP2 density beta')
call mma_allocate(T,nBas,nBas,Label='ROMP2 work')
call mma_allocate(MA,nBas,nBas,Label='ROMP2 MO Fock alpha')
call mma_allocate(MB,nBas,nBas,Label='ROMP2 MO Fock beta')
call BuildFockMatrices()
if (opnd) call ClsOrd(rc2)
call mma_deallocate(Buf,safe='*')
call mma_deallocate(DLT,safe='*')
call mma_deallocate(FLT,safe='*')
call mma_deallocate(H)
call mma_deallocate(DA)
call mma_deallocate(DB)
call mma_deallocate(T)
call mma_deallocate(MA)
call mma_deallocate(MB)

contains

subroutine BuildFockMatrices()
  integer(kind=iwp) :: i, j
  call OpenShell_Read_OneHam(1,[nBas],H,rc,Message)
  if (rc /= 0) return
  call DGEMM_('N','T',nBas,nBas,nOccA,One,CAlpha,nBas,CAlpha,nBas,Zero,DA,nBas)
  call DGEMM_('N','T',nBas,nBas,nOccB,One,CBeta,nBas,CBeta,nBas,Zero,DB,nBas)
  FA(:,:) = H(:,:)
  FB(:,:) = H(:,:)
  if (DoCholesky) then
    call ROMP2_Cho_Fock(DA,DB,FA,FB,rc,Message)
    if (rc /= 0) return
  else
    rc = 0
    lu = 43
    call OpnOrd(rc,0,'ORDINT',lu)
    opnd = (rc == 0)
    if (rc == 0) then
      call GetOrd(rc,SquareFlag,fs,fbasis,skip)
      if (rc == 0) then
        if ((fs /= 1) .or. (fbasis(1) /= nBas) .or. (skip(1) /= 0)) rc = 1
      end if
    end if
    if (rc /= 0) Message = 'Failed to open or validate ORDINT for ROMP2 Fock construction.'
    call OpenShell_SyncError(rc,Message)
    if (rc /= 0) return
    nBasArr(:) = 0
    nBasArr(1) = nBas
    keep(:) = 0
    T(:,:) = DA(:,:)+DB(:,:)
    call Fold(1,[nBas],T,DLT)
    FLT(:) = Zero
    MA(:,:) = Zero
    call FOCKTWO(1,nBasArr,nBasArr,keep,DLT,DA,FLT,np,MA,lBuf,Buf,T,Two)
    call Square(FLT,MA,nBas,1,nBas)
    FA(:,:) = FA(:,:)+MA(:,:)
    FLT(:) = Zero
    MB(:,:) = Zero
    call FOCKTWO(1,nBasArr,nBasArr,keep,DLT,DB,FLT,np,MB,lBuf,Buf,T,Two)
    call Square(FLT,MB,nBas,1,nBas)
    FB(:,:) = FB(:,:)+MB(:,:)
    call ClsOrd(rc)
    opnd = .false.
    if (rc /= 0) Message = 'Failed to close ORDINT after ROMP2 Fock construction.'
    call OpenShell_SyncError(rc,Message)
    if (rc /= 0) return
  end if
  call Get_dScalar('PotNuc',enuc)
  echeck = enuc+Half*(sum(DA*(H+FA))+sum(DB*(H+FB)))
  if (abs(echeck-ESCF) > 1.0e-7_wp) then
    if ((nProcs <= 1) .or. (.not. Is_Real_Par()) .or. (MyRank == 0)) then
      write(u6,'(6X,A,T48,F20.10,A)') 'Stored ROHF reference energy',ESCF,' a.u.'
      write(u6,'(6X,A,T48,F20.10,A)') 'Reconstructed ROHF energy',echeck,' a.u.'
    end if
    Message = 'ROHF determinant energy does not match RASSCF: check reference and Hamiltonian.'
    return
  end if
  call DGEMM_('N','N',nBas,nBas,nBas,One,FA,nBas,CAlpha,nBas,Zero,T,nBas)
  call DGEMM_('T','N',nBas,nBas,nBas,One,CAlpha,nBas,T,nBas,Zero,MA,nBas)
  call DGEMM_('N','N',nBas,nBas,nBas,One,FB,nBas,CAlpha,nBas,Zero,T,nBas)
  call DGEMM_('T','N',nBas,nBas,nBas,One,CAlpha,nBas,T,nBas,Zero,MB,nBas)
  grad = Zero
  do i=1,nBas
    oa = Zero
    ob = Zero
    if (i <= nOccA) oa = One
    if (i <= nOccB) ob = One
    do j=1,nBas
      pa = Zero
      pb = Zero
      if (j <= nOccA) pa = One
      if (j <= nOccB) pb = One
      grad = max(grad,abs((oa-pa)*MA(i,j)+(ob-pb)*MB(i,j)))
    end do
  end do
  if (grad > 1.0e-5_wp) then
    if ((nProcs <= 1) .or. (.not. Is_Real_Par()) .or. (MyRank == 0)) &
      write(u6,'(6X,A,T48,ES14.6)') 'ROHF stationarity residual',grad
    Message = 'ROHF orbital stationarity check failed: tighten RASSCF convergence.'
    return
  end if
  ierr = 0
  Message = ''
end subroutine BuildFockMatrices

end subroutine ROMP2_Fock
