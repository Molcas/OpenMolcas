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

subroutine ar_td_ext_ar(idtu,lri,lrj,isma)

use gugaci_global, only: ihy, ihyl, ilsegdownwei, ipae, ipael, irsegdownwei, iseg_downwei, jpad, jpad_upwei, jpadl, jphy, &
                         logic_dh, logic_grad, lp_lwei, lp_rwei, lpnew_coe, lpnew_lwei, lpnew_rwei, mtype, ndim, norb_dz, &
                         norb_inn, nstaval, nvalue, vplp_w0, vplpnew_w0, w0_sdplp
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: idtu, lri, lrj, isma
integer(kind=iwp) :: ihypos, ilpend, ilpsta, ilw, in_, iplp, irw, iw0, iwal, iwal0, iwar, iwar0, iwd, iwuplwei, nlp_value, norb, &
                     nvalue1
integer(kind=iwp), allocatable :: lpcoe(:)
integer(kind=iwp), external :: iwalk_ad

iwuplwei = jpad_upwei(jpadl)
ilsegdownwei = iseg_downwei(ipael)
irsegdownwei = iseg_downwei(ipae)
call mma_allocate(lpcoe,[norb_dz+1,norb_inn],label='lpcoe')
do iw0=1,mtype
  w0_sdplp = vplpnew_w0(iw0)
  if (logic_dh) w0_sdplp = vplp_w0(iw0)
  ilpsta = nstaval(iw0)+1
  ilpend = nstaval(iw0)+nvalue(iw0)
  do iplp=ilpsta,ilpend
    do norb=norb_dz+1,norb_inn
      lpcoe(norb) = lpnew_coe(norb,iplp)
    end do

    if (logic_grad) then
      call lp_ar_coe_calcuvalue_g(idtu,isma,lri,lrj,nlp_value,lpcoe,nvalue1)
      if (logic_dh) then              !lp_head is in dbl_space
        ilw = lp_lwei(iplp)
        irw = lp_rwei(iplp)

        call gtd_sequence_extspace1_g(ilw,irw,nvalue1)
      else                            !lp_head is in act_space
        ihypos = jphy(iplp)
        ndim = ihy(ihypos)
        iwal0 = lpnew_lwei(iplp)
        iwar0 = lpnew_rwei(iplp)
        do in_=1,ndim
          iwal = iwal0+ihyl(ihypos+in_)
          iwar = iwar0+ihy(ihypos+in_)
          do iwd=0,iwuplwei-1
            ilw = iwalk_ad(jpadl,ipael,iwal,iwd)
            irw = iwalk_ad(jpad,ipae,iwar,iwd)
            call gtd_sequence_extspace1_g(ilw,irw,nvalue1)
          end do
        end do
      end if
    else
      call lp_ar_coe_calcuvalue_wyb(idtu,isma,lri,lrj,nlp_value,lpcoe)
      if (logic_dh) then             !lp_head is in dbl_space
        ilw = lp_lwei(iplp)
        irw = lp_rwei(iplp)
        call gtd_sequence_extspace(ilw,irw)
      else                           !lp_head is in act_space
        ihypos = jphy(iplp)
        ndim = ihy(ihypos)
        iwal0 = lpnew_lwei(iplp)
        iwar0 = lpnew_rwei(iplp)
        do in_=1,ndim
          iwal = iwal0+ihyl(ihypos+in_)
          iwar = iwar0+ihy(ihypos+in_)
          do iwd=0,iwuplwei-1
            ilw = iwalk_ad(jpadl,ipael,iwal,iwd)
            irw = iwalk_ad(jpad,ipae,iwar,iwd)
            call gtd_sequence_extspace(ilw,irw)
          end do
        end do
      end if
    end if
  end do
end do
call mma_deallocate(lpcoe)

end subroutine ar_td_ext_ar
