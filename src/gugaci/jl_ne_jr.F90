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

subroutine jl_ne_jr(mp,jl,jr,jwl,jwr,lopu)

use gugaci_global, only: iy, iyl, jj_sub, jjl_sub, loputmp
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(out) :: mp, lopu(4,loputmp)
integer(kind=iwp), intent(in) :: jl, jr, jwl, jwr
integer(kind=iwp) :: i, idlr, jlp, jrp, jwlp, jwrp, lpi, lpj, ml, mr, nlp
integer(kind=iwp), allocatable :: lopi(:,:), lopj(:,:)

!-----------------------------------------------------------------------
! on entry:
!     jl  - left DRT node
!     jr  - right DRT node
!     jwl - left weight
!     jwr - right weight
! output
!     mp  - number of partial loop tails
!     lopu(1,i) - left weight of parital loop i
!     lopu(2,i) - right weight of partial loop i
!     lopu(3,i) - loop tail node
!-----------------------------------------------------------------------

! lopu(1,*)=jwl lopu(2,*)=jwr,lopu(3,*)=jl,lopu(4,*)=jr
!write(u6,*) 'in subroutine jl_ne_jr',jl,jr
call mma_allocate(lopi,4,loputmp,label='lopi')
call mma_allocate(lopj,4,loputmp,label='lopj')
mp = 0
lpi = 1
lopi(1,1) = jwl
lopi(2,1) = jwr
lopi(3,1) = jl
lopi(4,1) = jr
do
  lpj = 0
  do nlp=1,lpi
    if (lopi(3,nlp) == lopi(4,nlp)) then
      mp = mp+1
      lopu(1:4,mp) = lopi(1:4,nlp)
      cycle
    end if
    jlp = lopi(3,nlp)
    jrp = lopi(4,nlp)
    do idlr=1,4
      ml = jjl_sub(idlr,jlp)
      mr = jj_sub(idlr,jrp)
      !write(u6,*) 'ml,mr',ml,mr
      if ((ml == 0) .or. (mr == 0)) cycle
      jwlp = lopi(1,nlp)
      jwrp = lopi(2,nlp)
      if (idlr /= 1) jwlp = jwlp+iyl(idlr,jlp)
      if (idlr /= 1) jwrp = jwrp+iy(idlr,jrp)
      lpj = lpj+1
      lopj(1,lpj) = jwlp
      lopj(2,lpj) = jwrp
      lopj(3,lpj) = ml
      lopj(4,lpj) = mr
    end do
  end do
  if (lpj == 0) exit
  lpi = lpj
  do i=1,lpj
    lopi(1:4,i) = lopj(1:4,i)
  end do
end do
call mma_deallocate(lopi)
call mma_deallocate(lopj)

end subroutine jl_ne_jr
