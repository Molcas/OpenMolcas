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
! Copyright (C) 2009, Bingbing Suo                                     *
!***********************************************************************

subroutine g10_ext_G(ismc,ic,id)

use gugaci_global, only: ibsm_ext, ican_a, icnt_base, index_lpext, index_lpext1, index_lpext2, iwt_orb_ext, norb_number, &
                         value_lpext, value_lpext1, value_lpext2
use Constants, only: One
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: ismc, ic, id
integer(kind=iwp) :: ia, iasta, ilwei, lra, lrc, lrd, nac, nxo

!write(nf2,*) 'g10_ext'
lrc = norb_number(ic)
lrd = norb_number(id)
iasta = ibsm_ext(ismc)
ilwei = icnt_base+iwt_orb_ext(iasta,id)
do ia=iasta,ic-1
  lra = norb_number(ia)
  call TRANS_IJKL_INTPOS(lra,lrc,lrd,lrd,NXO)
  index_lpext(ilwei) = NXO
  value_lpext(ilwei) = One
  call TRANS_IJKL_INTPOS(lra,lrd,lrc,lrd,NXO)
  index_lpext1(ilwei) = NXO
  value_lpext1(ilwei) = One
  NAC = ICAN_A(LRA)+LRC
  index_lpext2(ilwei) = NAC
  value_lpext2(ilwei) = One
  ilwei = ilwei+1
end do

end subroutine g10_ext_G
