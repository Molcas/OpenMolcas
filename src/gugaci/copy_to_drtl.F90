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

subroutine copy_to_drtl()

use gugaci_global, only: ihy, ihyl, ipae, ipael, iy, iyl, jj_sub, jjl_sub, jpad, jpadl, jpae, jpael, jphy, jphyl, no, nohy, norb_inn

use Definitions, only: iwp

implicit none
integer(kind=iwp) :: knode, nod

jpadl = jpad
jpael = jpae
ipael = ipae
ihyl(1:nohy) = ihy(1:nohy)

knode = no(norb_inn+1)
do nod=1,knode
  jjl_sub(1:4,0:knode) = jj_sub(1:4,0:knode)
  iyl(1:4,nod) = iy(1:4,nod)
  jphyl(nod) = jphy(nod)
end do

end subroutine copy_to_drtl
