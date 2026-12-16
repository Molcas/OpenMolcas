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

subroutine g1112_symaaaa_G(isma,ic,id)

use gugaci_global, only: ibsm_ext, icnt_base, index_lpext, index_lpext1, index_lpext2, iwt_orb_ext, norb_number, value_lpext, &
                         value_lpext1
use Constants, only: One
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: isma, ic, id
integer(kind=iwp) :: ia, iasta, ib, ibsta, ilwei, lra, lrb, lrc, lrd, nxo

!write(nf2,*) 'g1112_symaaaa'
lrc = norb_number(ic)
lrd = norb_number(id)

iasta = ibsm_ext(isma)
ibsta = iasta+1
ilwei = icnt_base+iwt_orb_ext(iasta,ibsta)

do ib=ibsta,ic-1
  lrb = norb_number(ib)
  do ia=iasta,ib-1
    lra = norb_number(ia)
    call TRANS_IJKL_INTPOS(lra,lrc,lrb,lrd,NXO)
    index_lpext(ilwei) = NXO
    value_lpext(ilwei) = One
    call TRANS_IJKL_INTPOS(lra,lrd,lrc,lrb,NXO)
    index_lpext1(ilwei) = NXO
    value_lpext1(ilwei) = One
    index_lpext2(ilwei) = 0
    ilwei = ilwei+1
  end do
end do

do ib=ic+1,id-1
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

do ib=ic+2,id-1
  lrb = norb_number(ib)
  ilwei = icnt_base+iwt_orb_ext(ic+1,ib)
  do ia=ic+1,ib-1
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

end subroutine g1112_symaaaa_G
