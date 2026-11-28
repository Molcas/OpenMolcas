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

subroutine g12_diffsym_G(isma,ismb,ic,id)

use gugaci_global, only: ibsm_ext, icnt_base, iesm_ext, index_lpext, index_lpext1, index_lpext2, iwt_orb_ext, norb_number, &
                         value_lpext, value_lpext1
use Constants, only: One
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: isma, ismb, ic, id
integer(kind=iwp) :: ia, iaend, iasta, ib, ibend, ibsta, ilwei, lra, lrb, lrc, lrd, nxo

!write(nf2,*) 'g12_diff'
lrc = norb_number(ic)
lrd = norb_number(id)

if (isma < ismb) then
  ibsta = ibsm_ext(ismb)
  ibend = iesm_ext(ismb)
  iasta = ibsm_ext(isma)
  iaend = iesm_ext(isma)
  ilwei = icnt_base+iwt_orb_ext(iasta,ibsta)

  do ib=ibsta,ibend
    lrb = norb_number(ib)
    do ia=iasta,iaend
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
else

  ibsta = ibsm_ext(ismb)+1
  ibend = iesm_ext(ismb)
  iasta = ibsm_ext(isma)
  iaend = iesm_ext(isma)
  ilwei = icnt_base+iwt_orb_ext(iasta,ibsta)

  do ib=ibsta,ibend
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
end if

end subroutine g12_diffsym_G
