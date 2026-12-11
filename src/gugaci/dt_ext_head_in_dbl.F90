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

subroutine dt_ext_head_in_dbl()

use gugaci_global, only: ipae, ipael, jb_sys, jml, jmr, jpad, jpadl, jpadlr, linelp, logic_dh, lp_lwei, lp_rwei, lpnew_lwei, &
                         lpnew_rwei, mhlp, mtype, nlg1, nlg2, vplp_w0, vplp_w1, vplpnew_w0, w0_vv
use Constants, only: Zero
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: iwal, iwar, iwdl, iwdr, jk, lpok, lra, mpl
integer(kind=iwp), external :: iwalk_ad

logic_dh = .true.
!jmlr = Mul(jml,jmr)
lpok = jpadlr
select case (lpok)
  case default ! (1)
    !===================================================================
    ! ss(1) 16: act -b^r-
    if (linelp /= 16) return
    lra = nlg1
    if ((nlg2 == 1) .and. (jml == jmr)) then
      call ss_drl_act_br(14,lra)
      if (jb_sys > 0) call ss_drl_act_br_sgt0(14,lra)
    end if
    if (nlg2 == 2) then
      call ss_arbl_act_br(14,lra)
      if (jb_sys > 0) then
        call ss_s_drl_act_br_sgt0(14,lra)
        call ss_arbl_act_br_sgt0(14,lra)
      end if
    end if

  case (2)
    !===================================================================
    ! st(2)  16: act -b^r-
    if ((linelp /= 16) .or. (nlg2 /= 2)) return
    lra = nlg1
    call st_arbl_act_br(14,lra)
    if (jb_sys > 0) call st_arbl_act_br_sgt0(14,lra)
    if (jml == jmr) then
      call st_drl_act_br(14,lra)
      if (jb_sys > 0) call st_drl_act_br_sgt0(14,lra)
    end if

  case (3)
    !===================================================================
    ! ts(3) a&r-b^l-  act -b^r .........................................
    if ((linelp /= 16) .or. (nlg2 /= 2)) return
    lra = nlg1
    call ts_arbl_act_br(14,lra)
    if (jb_sys > 0) call ts_arbl_act_br_sgt0(14,lra)

  case (4)
    !===================================================================
    ! st1(4) a&r-b^l-  act -b^r ........................................
    if ((linelp /= 16) .or. (nlg2 /= 2)) return
    lra = nlg1
    call stt_arbl_act_br_sgt1(14,lra)

  case (5)
    !===================================================================
    ! tts(5) ar-bl- act-br;    drl- act -br
    if ((linelp /= 16) .or. (nlg2 /= 2)) return
    lra = nlg1
    call tts_drl_act_br_sgt1(14,lra)
    call tts_arbl_act_br_sgt1(14,lra)

  case (6)
    !===================================================================
    ! sd(6)  linelp=19  act -d&l^r-  linelp=21  act -b&l-b^r-
    if (linelp == 19) then
      lra = nlg1
      call sd_ar_act_dlr(14,lra)
      if (jb_sys > 0) call sd_ar_act_dlr_sgt0(14,lra)
    end if
    if (linelp == 21) then
      jk = nlg1
      call sd_ar_act_blbr(14,jk)
      if (jb_sys > 0) call sd_ar_act_blbr_sgt0(14,jk)
    end if

  case (7)
    !===================================================================
    ! ds(7) act -c'-
    if (linelp /= 13) return
    if (jmr == 1) call ds_ardlr_act_c1(14)
    call ds_arblbr_act_c1(14)
    if (jb_sys > 0) call ds_arblbr_act_c1_sgt0(14)

  case (8)
    !===================================================================
    ! sdd(8) ar- act -drl-
    if (linelp == 19) then
      lra = nlg1
      call sdd_ar_act_dlr_sgt0(14,lra)
    end if
    if (linelp == 21) then
      lra = nlg1
      call sdd_ar_act_blbr_sgt0(14,lra)
    end if

  case (9)
    !===================================================================
    ! dds(9) ar-bl-br ar-dlr act -c'-
    if (linelp /= 13) return
    if (jmr == 1) call dds_ardlr_act_c_sgt0(14)
    lra = nlg1
    call dds_drlbr_act_c_sgt0(14)
    call dds_arblbr_act_c_sgt0(14)

  case (11)
    !===================================================================
    ! tt(11) act -b^r
    if (linelp /= 16) return
    lra = nlg1
    if ((nlg2 == 1) .and. (jml == jmr)) call tt_drl_act_br(14,lra)
    if (nlg2 == 2) call tt_arbl_act_br(14,lra)

  case (12)
    !===================================================================
    ! tttt(12) act -b^r
    if (linelp /= 16) return
    lra = nlg1
    if ((nlg2 == 1) .and. (jml == jmr)) call tttt_drl_act_br_sgt1(14,lra)
    if (nlg2 == 2) call tttt_arbl_act_br_sgt1(14,lra)

  case (13)
    !===================================================================
    ! td(13) 19: act -d&l^r-  21: act -b&l-b^r-
    jk = nlg1
    lra = nlg1
    if (linelp == 19) call td_ar_act_dlr(14,lra)
    if (linelp == 21) call td_ar_act_blbr(14,jk)

  case (14)
    !===================================================================
    ! dt(14) 13: act -c'-
    if (linelp /= 13) return
    call dt_arblbr_act_c1(14)

  case (15)
    !===================================================================
    ! ttdd(15) 19: act -d&l^r-  21: act -b&l-b^r-
    lra = nlg1
    if (linelp == 19) call ttdd_ar_act_dlr_sgt1(14,lra)
    if (linelp == 21) call ttdd_ar_act_blbr_sgt1(14,lra)

  case (16)
    !===================================================================
    ! ddtt(16) 13: act -c'-
    if (linelp /= 13) return
    call ddtt_arblbr_act_c1_sgt1(14)

  case (19)
    !===================================================================
    ! dd(19) act -br- ..................................................
    if (linelp /= 16) return
    lra = nlg1
    if ((nlg2 == 1) .and. (jml == jmr)) call dd_drl_act_br(14,lra)
    if (nlg2 == 2) call dd_arbl_act_br(14,lra)

  case (20)
    !===================================================================
    ! dddd(20) act -br- ................................................
    if (linelp /= 16) return
    lra = nlg1
    if (nlg2 == 1) call dddd_drl_act_br_sgt0(14,lra)
    if (nlg2 == 2) call dddd_arbl_act_br_sgt0(14,lra)

  case (21)
    !===================================================================
    ! dd1(21) 16: ar-bl- act -br- ......................................
    if ((linelp /= 16) .or. (nlg2 /= 2)) return
    lra = nlg1
    call dd1_arbl_act_br_sgt0(14,lra)

  case (22)
    !===================================================================
    ! d1d(22) 16: ar-bl- drl act -br-  .................................
    if ((linelp /= 16) .or. (nlg2 /= 2)) return
    lra = nlg1
    if (jml == jmr) call d1d_drl_act_br_sgt0(14,lra)
    call d1d_arbl_act_br_sgt0(14,lra)

  case (23)
    !===================================================================
    ! dv(23)  19: act -d&l^r-  21: act -b&l-b^r-
    jk = nlg1
    lra = nlg1
    if (linelp == 19) call dv_ar_act_dlr(14,lra)
    if (linelp == 21) call dv_ar_act_blbr(14,jk)

  case (24)
    !===================================================================
    ! d1v(24)  19: act -d&l^r-  21: act -b&l-b^r-
    lra = nlg1
    if (linelp == 19) call ddv_ar_act_dlr_sgt0(14,lra)
    if (linelp == 21) call ddv_ar_act_blbr_sgt0(14,lra)

  case (25)
    !===================================================================
    ! vv(25)  d&r^l-  act -b^r
    if ((linelp == 16) .and. (nlg2 == 1)) then
      iwdl = 0
      iwdr = 0
      lra = nlg1
      !lra = nlg2
      do mpl=1,mtype
        vplp_w0(mpl) = vplpnew_w0(mpl)*w0_vv
        vplp_w1(mpl) = Zero
      end do
      do mpl=1,mhlp
        iwal = lpnew_lwei(mpl)
        iwar = lpnew_rwei(mpl)
        lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
        lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
      end do
      call drl_br_sum_al_new(14,0,0,lra)
      !do lrk=1,norb_dz
      !  call drl_br_ext_al_new(14,lrk,lra)
      !end do
    end if

  case (10,17:18,26)
end select

end subroutine dt_ext_head_in_dbl
