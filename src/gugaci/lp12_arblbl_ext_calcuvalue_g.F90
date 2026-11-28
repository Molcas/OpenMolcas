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

subroutine lp12_arblbl_ext_calcuvalue_G(intentry,isma,nlp_value)

use gugaci_global, only: ibsm_ext, index_lpext, index_lpext1, intind_ijka, lsm_inn, ngw2, ngw3, nlsm_ext, norb_frz, norb_inn, &
                         norb_number, value_lpext, value_lpext1, w0_sdplp, w0_sdplp25, w0g25, w1_sdplp, w1_sdplp25
use Symmetry_Info, only: Mul
use Constants, only: Two
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: intentry, isma
integer(kind=iwp), intent(out) :: nlp_value
integer(kind=iwp) :: ijk, ira, ivalue, lra, lri, lritmp, lrj, lrjtmp, lrk, lrktmp, lsmi, lsmij, lsmj, lsmk, m_ia, next_sta, nxo

w0_sdplp25 = (w0_sdplp-w1_sdplp)*w0g25
w1_sdplp25 = -Two*w0_sdplp*w0g25

outer: do LRITMP=NORB_FRZ+1,norb_inn-2
  lsmi = lsm_inn(LRITMP)
  do LRJTMP=LRITMP+1,norb_inn-1
    lsmj = lsm_inn(LRJTMP)
    lsmij = Mul(lsmi,lsmj)
    do LRKTMP=LRJTMP+1,norb_inn
      lsmk = lsm_inn(LRKTMP)
      if (Mul(lsmij,lsmk) /= isma) cycle
      IJK = LRITMP-NORB_FRZ+NGW2(LRJTMP-NORB_FRZ)+NGW3(LRKTMP-NORB_FRZ)
      if (INTIND_IJKA(IJK) == intentry) then
        LRI = LRITMP
        LRJ = LRJTMP
        LRK = LRKTMP
        exit outer
      end if
    end do
  end do
end do outer

next_sta = ibsm_ext(isma)-1

ivalue = 0
do m_ia=1,nlsm_ext(isma)
  ira = m_ia+next_sta
  LRA = norb_number(ira)
  ivalue = ivalue+1
  call TRANS_IJKL_INTPOS(LRA,LRI,LRK,LRJ,NXO)
  index_lpext(ivalue) = NXO
  value_lpext(ivalue) = w0_sdplp25
  call TRANS_IJKL_INTPOS(LRA,LRK,LRJ,LRI,NXO)
  index_lpext1(ivalue) = NXO
  value_lpext1(ivalue) = w1_sdplp25
end do
nlp_value = ivalue

end subroutine lp12_arblbl_ext_calcuvalue_G
