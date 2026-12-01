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
! Copyright (C) 2007, Bingbing Suo                                     *
!***********************************************************************

subroutine readtraonehead(nft,ecor,idisk)

use Molcas, only: LenIn, MaxBfn
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nft
real(kind=wp), intent(out) :: ecor
integer(kind=iwp), intent(out) :: idisk
integer(kind=iwp) :: idum(1), lenrd, nbas(8), ncone(64), ndel(8), nfro(8), norb(8)
real(kind=wp) :: dum(1)
character(len=LenIn+8), allocatable :: bsbl(:)

idisk = 0
call idafile(nft,2,ncone,64,idisk)
call ddafile(nft,2,dum,1,idisk)
ecor = dum(1)
call idafile(nft,2,idum,1,idisk)
!nsym = idum(1)
call idafile(nft,2,nbas,8,idisk)
call idafile(nft,2,norb,8,idisk)
call idafile(nft,2,nfro,8,idisk)
call idafile(nft,2,ndel,8,idisk)
call mma_allocate(bsbl,maxbfn,label='bsbl')
lenrd = (LenIn+8)*maxbfn
call cdafile(nft,2,bsbl,lenrd,idisk)
call mma_deallocate(bsbl)

!#ifdef debug
!write(u6,'(a4,1x,8(2x,i8))') 'ncon',ncone(1:8)
!write(u6,*) 'idisk : ', idisk
!write(u6,'(a4,1x,f18.9)') 'ecor',ecor
!write(u6,'(a4,1x,i8)') 'nsym',nsym
!write(u6,'(a4,1x,8(2x,i8))') 'nbas',nbas(1:8)
!write(u6,'(a4,1x,8(2x,i8))') 'norb',norb(1:8)
!write(u6,'(a4,1x,8(2x,i8))') 'nfro',nfro(1:8)
!write(u6,'(a4,1x,8(2x,i8))') 'ndel',ndel(1:8)
!#endif

end subroutine readtraonehead
