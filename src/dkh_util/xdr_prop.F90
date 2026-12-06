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
! Copyright (C) 2021, Rulin Feng                                       *
!***********************************************************************

subroutine XDR_Prop(nbas,isize,jsize,imethod,paratyp,xorder,inS,inK,inV,inpVp,inX,inpXp,inUL,inUS,clight)
! Driver for relativistic transformation of property integrals
!
! also called the "picture change correction" since the physical operator
! X is defined in four-component picture, one need to transform them
! to two-/one-component picture as well as the Hamiltonian in the two-/one-
! component relativistic calculations

use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: One
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nbas, isize, jsize, imethod, paratyp, xorder
real(kind=wp), intent(in) :: inS(isize), inK(isize), inV(isize), inpVp(isize), inpXp(isize), inUL(jsize), inUS(jsize), clight
real(kind=wp), intent(inout) :: inX(isize)
integer(kind=iwp) :: i, j, k
real(kind=wp), allocatable :: sK(:,:), spVp(:,:), spXp(:,:), sS(:,:), sV(:,:), sX(:,:), tmp(:,:)

! Convert to square matrices

call mma_allocate(sK,nbas,nbas,label='skin')
call mma_allocate(sS,nbas,nbas,label='sSS')
call mma_allocate(sV,nbas,nbas,label='sV')
call mma_allocate(spVp,nbas,nbas,label='spVp')
call mma_allocate(sX,nbas,nbas,label='sX')
call mma_allocate(spXp,nbas,nbas,label='spXp')
#ifdef MOLPRO
call square(inK,sK,nbas,nbas)
call square(inS,sS,nbas,nbas)
call square(inV,sV,nbas,nbas)
call square(inpVp,spVp,nbas,nbas)
call square(inX,sX,nbas,nbas)
call square(inpXp,spXp,nbas,nbas)
#else
call square(inK,sK,nbas,1,nbas)
call square(inS,sS,nbas,1,nbas)
call square(inV,sV,nbas,1,nbas)
call square(inpVp,spVp,nbas,1,nbas)
call square(inX,sX,nbas,1,nbas)
call square(inpXp,spXp,nbas,1,nbas)
#endif

! Calculate the relativistic transformed property integrals

if ((imethod == 2) .or. (imethod == 3) .or. ((imethod == 1) .and. (xorder >= 15))) then

  ! X2C/BSS transformation
  !
  ! because the transformation matrix in non-orthogonal basis picture has
  ! obtained via the Hamiltonian drivers, here we just need to simply apply
  ! it to property integrals ( X, pXp in four-component picture )
  !
  ! high order DKH can also employ this formulation, only negligible
  ! contribution from higher orders is included

  call mma_allocate(tmp,nbas,nbas,label='TMP')
  ! eval U_L^{\dag} X U_L
  call dmxma(nbas,'C','N',inUL,sX,tmp,One)
  call dmxma(nbas,'N','N',tmp,inUL,sX,One)
  ! eval U_S^{\dag}pXp U_S
  call dmxma(nbas,'C','N',inUS,spXp,tmp,One)
  call dmxma(nbas,'N','N',tmp,inUS,spXp,One)
  ! sum
  sX(:,:) = sX(:,:)+spXp(:,:)
  call mma_deallocate(tmp)

else if (imethod == 1) then

  ! Arbitrary order DKH transformation

  call dkh_prop(nbas,sS,sK,sV,spVp,sX,spXp,clight,xorder,paratyp)
end if

! Copy transformed property integral back to inX

k = 1
do i=1,nbas
  do j=1,i
    inX(k) = sX(j,i)
    k = k+1
  end do
end do

! Free temp memories

call mma_deallocate(sK)
call mma_deallocate(sS)
call mma_deallocate(sV)
call mma_deallocate(spVp)
call mma_deallocate(sX)
call mma_deallocate(spXp)

end subroutine XDR_Prop
