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

subroutine g11a11b_symaacc_G(isma,ismc,ic,id)

use gugaci_global, only: ibsm_ext, icnt_base, iesm_ext, index_lpext, index_lpext1, index_lpext2, iwt_orb_ext, norb_number, &
                         value_lpext, value_lpext1
use Constants, only: One
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: isma, ismc, ic, id
integer(kind=iwp) :: ia, iaend, iasta, ib, ibsta, ilwei, lra, lrb, lrc, lrd, nxo

!write(nf2,*) 'g11a11b_symaacc'
lrc = norb_number(ic)
lrd = norb_number(id)

ibsta = ibsm_ext(ismc)
iasta = ibsm_ext(isma)
iaend = iesm_ext(isma)

do ib=ibsta,id-1
  lrb = norb_number(ib)
  ilwei = icnt_base+iwt_orb_ext(iasta,ib)
  do ia=iasta,ic-1
    lra = norb_number(ia)
    call TRANS_IJKL_INTPOS(lra,lrc,lrb,lrd,NXO)
    index_lpext(ilwei) = NXO
    value_lpext(ilwei) = One
    call TRANS_IJKL_INTPOS(lra,lrd,lrb,lrc,NXO)
    index_lpext1(ilwei) = NXO
    value_lpext1(ilwei) = One
    index_lpext2(ilwei) = 0
    ilwei = ilwei+1
  end do
end do

do ib=ibsta,id-1
  lrb = norb_number(ib)
  ilwei = icnt_base+iwt_orb_ext(ic+1,ib)
  do ia=ic+1,iaend
    lra = norb_number(ia)
    call TRANS_IJKL_INTPOS(lrc,lra,lrb,lrd,NXO)
    index_lpext(ilwei) = NXO
    value_lpext(ilwei) = One
    call TRANS_IJKL_INTPOS(lrc,lrb,lra,lrd,NXO)
    index_lpext1(ilwei) = NXO
    value_lpext1(ilwei) = One
    index_lpext2(ilwei) = 0
    ilwei = ilwei+1
  end do
end do

end subroutine g11a11b_symaacc_G
