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
! Copyright (C) 2026, Yoshio Nishimoto                                 *
!***********************************************************************
!
! See gcr_mod.F90 for details

subroutine GCR_x(nDensC,nConf1,nRoots,niPre2,iter,ipCI,ipDia,ipS1,ipS2,ipST,ipCIT,ipCId,ipPre2,iPre,iSym,reco,Fancy,Kappa, &
                 dKappa,Sigma,Temp4,Sc1,delta,resk,resci,deltak,deltac)

#ifdef _MOLCAS_MPP_
use Para_Info, only: Is_Real_Par
#endif
use ipPage, only: ipIn, ipOut, opOut, W
use MCLR_Data, only: FANCY_PRECONDITIONER, nDens
use ISRotation, only: DMInvISR, InvSCF, ISR, ISR_projection
use gcr_mod, only: APold, iEnd, iSta, nGCR, Pold
use Rank0_Sync, only: Rank0_Bcast
use BLAS_wrappers, only: ddot_, dgemv_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nDensC, nConf1, nRoots, niPre2, iter, ipCI, ipDia, ipS1, ipS2, ipST, ipCIT, ipCId, ipPre2, &
                                 iPre(niPre2)
integer(kind=iwp), intent(inout) :: iSym
real(kind=wp), intent(in) :: reco, Fancy(nRoots**3)
real(kind=wp), intent(inout) :: Kappa(nDensC), dKappa(nDensC), Sigma(nDensC), Temp4(nDensC), Sc1(nDens)
real(kind=wp), intent(out) :: delta, resk, resci, deltak, deltac
integer(kind=iwp) :: i, m, nCI, nRow, nVec
real(kind=wp) :: APnorm, rAlpha, rBeta(nGCR)
real(kind=wp), allocatable :: APvec(:), Pvec(:)

! A*K-1*r
call TimesE2(dKappa,ipCId,1,reco,ipS2,Temp4,ipS1)

nCI = nConf1*nRoots
nVec = nDensC+nCI
if (.not. InvSCF) nVec = nVec+nRoots**2
nRow = iEnd-iSta+1
call mma_allocate(APvec,nVec,Label='APvec')
call mma_allocate(Pvec,nVec,Label='Pvec')

! p = K-1*r and q = A*K-1*r
call ipIn(ipS1)
call ipIn(ipCId)
Pvec(1:nDensC) = dKappa(:)
Pvec(nDensC+1:nDensC+nCI) = W(ipCId)%A(1:nCI)
APvec(1:nDensC) = Temp4(:)
APvec(nDensC+1:nDensC+nCI) = W(ipS1)%A(1:nCI)
if (.not. InvSCF) then
  Pvec(nDensC+nCI+1:nVec) = reshape(ISR%p,[nRoots**2])
  APvec(nDensC+nCI+1:nVec) = reshape(ISR%Ap,[nRoots**2])
end if

! compute beta, q = q + beta*q_j, and p = p + beta*p_j (twice for numerical stability)
m = mod(iter-1,nGCR+1)
if (m > 0) then
  do i=1,2
    rBeta(:) = Zero
    call dgemv_('T',nRow,m,-One,APold,max(1,nRow),APvec(iSta:iEnd),1,Zero,rBeta,1)
#   ifdef _MOLCAS_MPP_
    if (Is_Real_Par()) call GADGOP(rBeta,m,'+')
#   endif
    call dgemv_('N',nRow,m,One,APold,max(1,nRow),rBeta,1,One,APvec(iSta:iEnd),1)
    call dgemv_('N',nRow,m,One,Pold,max(1,nRow),rBeta,1,One,Pvec(iSta:iEnd),1)
  end do
end if

! normalize q
APnorm = ddot_(nRow,APvec(iSta:iEnd),1,APvec(iSta:iEnd),1)
#ifdef _MOLCAS_MPP_
if (Is_Real_Par()) call GADGOP_Scal(APnorm,'+')
#endif
APnorm = sqrt(APnorm)
APvec(iSta:iEnd) = APvec(iSta:iEnd)/APnorm
Pvec(iSta:iEnd) = Pvec(iSta:iEnd)/APnorm

! store p and q, unless the next iteration is a restart
if (m < nGCR) then
  Pold(:,m+1) = Pvec(iSta:iEnd)
  APold(:,m+1) = APvec(iSta:iEnd)
end if

#ifdef _MOLCAS_MPP_
! collect p and q
if (Is_Real_Par()) then
  Pvec(1:iSta-1) = Zero
  Pvec(iEnd+1:nVec) = Zero
  APvec(1:iSta-1) = Zero
  APvec(iEnd+1:nVec) = Zero
  call GADGOP(Pvec,nVec,'+')
  call GADGOP(APvec,nVec,'+')
end if
#endif

dKappa(:) = Pvec(1:nDensC)
W(ipCId)%A(1:nCI) = Pvec(nDensC+1:nDensC+nCI)
Temp4(:) = APvec(1:nDensC)
W(ipS1)%A(1:nCI) = APvec(nDensC+1:nDensC+nCI)
if (.not. InvSCF) then
  ISR%p(:,:) = reshape(Pvec(nDensC+nCI+1:nVec),[nRoots,nRoots])
  ISR%Ap(:,:) = reshape(APvec(nDensC+nCI+1:nVec),[nRoots,nRoots])
end if

call mma_deallocate(APvec)
call mma_deallocate(Pvec)

! compute alpha
call ipIn(ipST)
rAlpha = ddot_(nDensC,Temp4,1,Sigma,1)+ddot_(nCI,W(ipS1)%A,1,W(ipST)%A,1)
if (.not. InvSCF) rAlpha = rAlpha+ddot_(nRoots**2,ISR%Ap,1,ISR%Rvec,1)
! (step lengths and convergence test with the numbers of rank 0: the same steps on all processes)
call Rank0_Bcast(rAlpha)

! x_k+1 = x_k + alpha*p
Kappa(:) = Kappa(:)+rAlpha*dKappa(:)
call ipIn(ipCIT)
W(ipCIT)%A(1:nCI) = W(ipCIT)%A(1:nCI)+rAlpha*W(ipCId)%A(1:nCI)
call ipOut(ipCIT)
if (.not. InvSCF) ISR%Xvec(:,:) = ISR%Xvec(:,:)+rAlpha*ISR%p(:,:)

! r_k+1 = r_k - alpha*q
Sigma(:) = Sigma(:)-rAlpha*Temp4(:)
resk = sqrt(ddot_(nDensC,Sigma,1,Sigma,1))
W(ipST)%A(1:nCI) = W(ipST)%A(1:nCI)-rAlpha*W(ipS1)%A(1:nCI)
call opOut(ipS1)
resci = sqrt(ddot_(nCI,W(ipST)%A,1,W(ipST)%A,1))
if (.not. InvSCF) then
  ISR%Rvec(:,:) = ISR%Rvec(:,:)-rAlpha*ISR%Ap(:,:)
  resci = resci+sqrt(ddot_(nRoots**2,ISR%Rvec,1,ISR%Rvec,1))
end if

!! precondition r (K-1*r)
call opOut(ipCId)

call ipIn(ipS2)
call DMinvCI_SA(ipST,W(ipS2)%A,Fancy)
if (.not. FANCY_PRECONDITIONER) call ISR_Projection(W(ipCI)%A,W(ipS2)%A)
call opOut(ipCI)
call opOut(ipDia)

call ipIn(ipPre2)
call DMInvKap(W(ipPre2)%A,iPre,Sigma,dKappa,Sc1,iSym,iter)
call opOut(ipPre2)

if (.not. InvSCF) then
  call DMInvISR(ISR%Rvec,ISR%prec)
  ISR%p(:,:) = ISR%prec(:,:)
end if

! compute delta (only for printing and the convergence check)
deltaC = ddot_(nCI,W(ipST)%A,1,W(ipS2)%A,1)
call ipOut(ipST)
if (.not. InvSCF) deltaC = deltaC+ddot_(nRoots**2,ISR%Rvec,1,ISR%prec,1)
deltaK = ddot_(nDensC,Sigma,1,dKappa,1)
call Rank0_Bcast(deltaC)
call Rank0_Bcast(deltaK)
call Rank0_Bcast(resk)
call Rank0_Bcast(resci)
delta = deltaC+deltaK

call ipIn(ipCId)
W(ipCId)%A(1:nCI) = W(ipS2)%A(1:nCI)
call opOut(ipS2)
call ipOut(ipCId)

end subroutine GCR_x
