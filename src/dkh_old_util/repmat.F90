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
! Copyright (C) 2019, Thomas J. Duignan                                *
!               2021, Rulin Feng                                       *
!               2026, Roland Lindh                                     *
!***********************************************************************

subroutine repmat(idbg,bInt,sInt)
! Contract the diagonal symmetry blocks of a symmetric one-electron
! operator from the primitive (bInt) to the contracted (sInt) basis.

use Index_Functions, only: iTri, nTri_Elem
use Prim2Cont, only: Get_Cont_Info
use Basis_Info, only: nBas, nrBas, rCof
use Symmetry_Info, only: nIrrep
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp

#include "intent.fh"

implicit none
integer(kind=iwp), intent(in) :: idbg
real(kind=wp), intent(in) :: bInt(*)
real(kind=wp), intent(_OUT_) :: sInt(*)
integer(kind=iwp) :: i, ibas, ibasL, ic, indb, indbL, ip, ipbasL, iPrim, iPrint, iSym, jbas, jbasL, jpbasL, jPrim, kc, kcL, kp, &
                     nrBasTot, nSym
real(kind=wp) :: sum_
integer(kind=iwp), allocatable :: icaddr(:), mcaddr(:), numb(:), numc(:)

nSym = nIrrep
iPrint = 0
if ((iprint >= 10) .or. (idbg > 0)) then
  write(idbg,*) ' in repmat',nsym
  write(idbg,*) nSym,(nBas(i),i=0,nsym-1)
  write(idbg,*) nSym,(nrBas(i),i=1,nsym)
end if

nrBasTot = 0
do iSym=1,nSym
  nrBasTot = nrBasTot+nrBas(iSym)
end do
call mma_allocate(icaddr,nrBasTot,label='icaddr')
call mma_allocate(mcaddr,nrBasTot,label='mcaddr')
call mma_allocate(numb,nrBasTot,label='numb')
call mma_allocate(numc,nrBasTot,label='numc')
call Get_Cont_Info(nrBasTot,icaddr,mcaddr,numb,numc)

if ((iPrint >= 10) .or. (idbg > 0)) then
  ic = 0
  ip = 0
  do iSym=1,nSym
    write(idbg,*) ' symmetry',iSym
    write(idbg,*) ' numb'
    write(idbg,'(20i4)') (numb(i+ic),i=1,nrBas(iSym))
    write(idbg,*) ' numc'
    write(idbg,'(20i4)') (numc(i+ic),i=1,nrBas(iSym))
    write(idbg,*) ' Pointer to contraction vector'
    write(idbg,'(20i4)') (icaddr(i+ic),i=1,nrBas(iSym))
    write(idbg,*) ' mcaddr'
    write(idbg,'(20i4)') (mcaddr(i+ic),i=1,nrBas(iSym))
    ic = ic+nrBas(iSym)
    ip = ip+nBas(iSym-1)
  end do
end if
! debugdebug
!write(u6,*) (rCof(i),i=1,4)
! debugdebug

! transform

kc = 0
kcL = 0
ibasL = 0
indbL = 0
kp = 0
do iSym=1,nSym
  ! loop over contracted
  do iBas=1,nrBas(iSym)
    ibasL = ibasL+1
    jbasL = kcL
    do jbas=1,ibas
      jbasL = jbasL+1
      kc = kc+1
      sum_ = Zero
      ipbasL = mcaddr(ibasL)-1
      ! loop over primitives in this contracted function
      do iPrim=1,numb(ibasL)
        ipbasL = ipbasL+1
        jpbasL = mcaddr(jbasL)-1
        do jPrim=1,numb(jbasL)
          jpbasL = jpbasL+1
          kp = kp+1
          indb = indbL+iTri(ipbasL,jpbasL)
          sum_ = sum_+bint(indb)*rCof(icaddr(ibasL)+iPrim)*rCof(icaddr(jbasL)+jPrim)
          if (idbg > 0) then
            write(idbg,*) indb,icaddr(ibasL)+iPrim,icaddr(jbasL)+jPrim
            write(idbg,*) bint(indb),rCof(icaddr(ibasL)+iPrim),rCof(icaddr(jbasL)+jPrim)
          end if
        end do  ! jprim
      end do    ! iprim
      sint(kc) = sum_
      !write(66,'(es25.14)') sum_
    end do
  end do
  kcL = kcL+nrBas(iSym)
  indbL = indbL+nTri_Elem(nBas(iSym-1))
  !if (idbg > 0) write(idbg,*) ipbasL,jpbasL,kp
end do

call mma_deallocate(icaddr)
call mma_deallocate(mcaddr)
call mma_deallocate(numb)
call mma_deallocate(numc)

end subroutine repmat
