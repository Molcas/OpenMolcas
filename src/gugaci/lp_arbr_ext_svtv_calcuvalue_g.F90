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

subroutine lp_arbr_ext_svtv_calcuvalue_G(lri,lrj,nlp_value)

use gugaci_global, only: ibsm_ext, iesm_ext, index_lpext, index_lpext1, logic_g13, lsm_inn, ng_sm, norb_ext, norb_number, &
                         value_lpext, value_lpext1, w0_plp, w0g13a, w0g36a, w1_plp, w1g36a
use Symmetry_Info, only: Mul
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri, lrj
integer(kind=iwp), intent(out) :: nlp_value
integer(kind=iwp) :: ic, icend, icsta, id, idend, idsta, ivalue, jc, jd, lrc, lsmc, lsmd, lsmi, lsmij, lsmj, nxo
real(kind=wp) :: valuelptmp1, w0lp, w1lp

ivalue = 0
lsmi = lsm_inn(lri)
lsmj = lsm_inn(lrj)
lsmij = Mul(lsmi,lsmj)
! G36a
w0lp = w0_plp*w0g36a
w1lp = w1_plp*w1g36a
valuelptmp1 = w0lp
w0lp = w0lp-w1lp
w1lp = valuelptmp1+w1lp
! ArBr -- B^rA^r =10
do lsmc=1,ng_sm
  lsmd = Mul(lsmij,lsmc)
  if (lsmd > lsmc) cycle
  icsta = ibsm_ext(lsmc)
  icend = iesm_ext(lsmc)
  idsta = ibsm_ext(lsmd)
  idend = iesm_ext(lsmd)
  if (lsmc == lsmd) icsta = icsta+1
  do ic=icsta,icend
    jc = norb_number(ic)
    do id=idsta,min(idend,ic-1)
      jd = norb_number(id)
      ivalue = ivalue+1
      call TRANS_IJKL_INTPOS(jd,lri,lrj,jc,NXO)
      index_lpext(ivalue) = NXO
      value_lpext(ivalue) = w0lp
      call TRANS_IJKL_INTPOS(jd,lrj,jc,lri,NXO)
      index_lpext1(ivalue) = NXO
      value_lpext1(ivalue) = w1lp
    end do
  end do
end do
! G36b
! G1415
if (logic_g13) then

  w0lp = w0g13a*(w0_plp+w1_plp)
  do ic=1,norb_ext
    lrc = norb_number(ic)
    ivalue = ivalue+1
    call TRANS_IJKL_INTPOS(lrj,lrc,lri,lrc,NXO)
    index_lpext(ivalue) = NXO
    value_lpext(ivalue) = w0lp
    index_lpext1(ivalue) = 0
  end do
end if
nlp_value = ivalue

end subroutine lp_arbr_ext_svtv_calcuvalue_G
