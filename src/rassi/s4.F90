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
! Copyright (C) 2024-2026, Andy Kaiser                                 *
!***********************************************************************

subroutine S4(dima,dimb,gamma2a,gamma2b,SMOc,S4val)
! Fourth-order overlap term
!
!   P^(2) = sum_{iktu in A, jlvx in B} S^BA_jt S^BA_lu S^AB_iv S^AB_kx gamma^ac_tuik gamma^bd_vxjl
!
! With the spin-resolved 2-TDMs SPD2(P,Q,R,S) = <a+_P a+_Q a_R a_S> (spin orbitals) this is
!
!   S4 = sum S(J,T) S(L,U) S(V,I) S(X,K) SPD2A(T,U,I,K) SPD2B(V,X,J,L)
!
! (This replaces the former spin-resolved version.)
! For singlet states all spin components follow from the spin-summed 2-TDM
! (same-spin part = opposite-spin part minus its exchange), and the spin sum
! gives with the spin-summed gamma2 in the order of the Cholesky integrals,
! gamma2(p,q,r,s) = sum_{sigma,tau} <a+_{p sigma} a+_{r tau} a_{s tau} a_{q sigma}>,
!
!   S4 = 1/3 sum S(j,t) S(l,u) S(v,i) S(x,k) gamma2a(t,k,u,i) [ 2 gamma2b(v,l,x,j) + gamma2b(v,j,x,l) ]
!
! (a pure reordering of the indices is not sufficient). S(b,a) = SMOc(b,a) = <b|a>,
! all indices in the compressed occupied space of calc_sapt_core.
! Cost: O(dimA^4*dimB + ... + dimB^4*dimA) via four quarter transformations.

use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two, Three
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: dima, dimb
real(kind=wp), intent(in) :: gamma2a(dima,dima,dima,dima), gamma2b(dimb,dimb,dimb,dimb), SMOc(dimb,dima)
real(kind=wp), intent(out) :: S4val
integer(kind=iwp) :: i, j, l, u, v, x
real(kind=wp), allocatable :: W1(:,:,:,:), W2(:,:,:,:), W3(:,:,:,:), G(:,:,:,:)

! G(j,x,l,v) = sum_{t,k,u,i} S(j,t) S(x,k) S(l,u) S(v,i) gamma2a(t,k,u,i)
! 1st index: W1(j,k,u,i) = sum_t S(j,t) gamma2a(t,k,u,i)
call mma_allocate(W1,dimb,dima,dima,dima,Label='S4W1')
call dgemm_('N','N',dimb,dima**3,dima,One,SMOc,dimb,gamma2a,dima,Zero,W1,dimb)
! 2nd index: W2(j,x,u,i) = sum_k W1(j,k,u,i) S(x,k)
call mma_allocate(W2,dimb,dimb,dima,dima,Label='S4W2')
do i=1,dima
  do u=1,dima
    call dgemm_('N','T',dimb,dimb,dima,One,W1(1,1,u,i),dimb,SMOc,dimb,Zero,W2(1,1,u,i),dimb)
  end do
end do
call mma_deallocate(W1)
! 3rd index: W3(j,x,l,i) = sum_u W2(j,x,u,i) S(l,u)
call mma_allocate(W3,dimb,dimb,dimb,dima,Label='S4W3')
do i=1,dima
  call dgemm_('N','T',dimb**2,dimb,dima,One,W2(1,1,1,i),dimb**2,SMOc,dimb,Zero,W3(1,1,1,i),dimb**2)
end do
call mma_deallocate(W2)
! 4th index: G(j,x,l,v) = sum_i W3(j,x,l,i) S(v,i)
call mma_allocate(G,dimb,dimb,dimb,dimb,Label='S4G')
call dgemm_('N','T',dimb**3,dimb,dima,One,W3,dimb**3,SMOc,dimb,Zero,G,dimb**3)
call mma_deallocate(W3)

! S4 = 1/3 sum_{j,x,l,v} G(j,x,l,v) [2 gamma2b(v,l,x,j) + gamma2b(v,j,x,l)]
S4val = Zero
do v=1,dimb
  do l=1,dimb
    do x=1,dimb
      do j=1,dimb
        S4val = S4val+G(j,x,l,v)*(Two*gamma2b(v,l,x,j)+gamma2b(v,j,x,l))
      end do
    end do
  end do
end do
S4val = S4val/Three
call mma_deallocate(G)

end subroutine S4
