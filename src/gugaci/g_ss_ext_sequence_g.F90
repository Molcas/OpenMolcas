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

subroutine g_ss_ext_sequence_G(ism,itype)

use gugaci_global, only: ibsm_ext, icano_nnend, icano_nnsta, icnt_base, iesm_ext, iwt_orb_ext, iwt_sm_s_ext, m_jc, m_jd, &
                         max_tmpvalue, ng_sm, norb_ext
use Symmetry_Info, only: Mul
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: ism, itype
integer(kind=iwp) :: ic, ic_sta, icano_nn, icend, id, id_sta, idend, idsta, isma, ismb, ismc, ismd

icano_nnsta = 2
icnt_base = 0
do ismd=1,ng_sm
  ismc = Mul(ism,ismd)
  if (ismc > ismd) cycle
  id_sta = ibsm_ext(ismd)
  idsta = id_sta
  idend = iesm_ext(ismd)
  ic_sta = ibsm_ext(ismc)
  icend = iesm_ext(ismc)
  if (ismd == ismc) idsta = idsta+1
  do id=idsta,idend
    m_jd = id-id_sta+1
    do ic=ic_sta,min(icend,id-1)
      m_jc = ic-ic_sta+1
      icano_nn = iwt_orb_ext(ic,id)
      if (icnt_base+icano_nn-1 > max_tmpvalue) then
        call complete_ext_loop_G()
        icnt_base = 0
        icano_nnsta = icano_nn
      end if
      icano_nnend = icano_nn
      do ismb=1,ismd-1
        isma = Mul(ism,ismb)
        if (isma > ismb) cycle
        if (ismc > ismb) then
          call g12_diffsym_G(isma,ismb,ic,id)
        else if (ismc > isma) then
          call g11a_diffsym_G(isma,ismb,ic,id)
        else
          call g11b_diffsym_G(isma,ismb,ic,id)
        end if
      end do
      if (ism == 1) then
        isma = ismd
        call g1112_symaaaa_G(isma,ic,id)
      else
        isma = Mul(ism,ismd)
        call g11a11b_symaacc_G(isma,ismd,ic,id)
      end if
      call g10_ext_G(ismc,ic,id)
      call g5_ext_G(ismd,ic,id)
      if (ism == 1) call g9_ext_G(ismd,ic,id)
      icnt_base = icnt_base+icano_nn-1
    end do
  end do
end do
if ((ism == 1) .and. (itype == 4)) then
  do id=1,norb_ext
    icano_nn = id+iwt_sm_s_ext
    if (icnt_base+icano_nn-1 > max_tmpvalue) then
      call complete_ext_loop_G()
      icnt_base = 0
      icano_nnsta = icano_nn
    end if
    icano_nnend = icano_nn
    call ext_lp_ab_s1_G(id)
    icnt_base = icnt_base+icano_nn-1
  end do
end if
call complete_ext_loop_G()

end subroutine g_ss_ext_sequence_G
