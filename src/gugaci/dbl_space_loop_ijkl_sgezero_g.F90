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

subroutine dbl_space_loop_ijkl_sgezero_g()

use gugaci_global, only: jb_sys, just, lsm_inn, norb_dz, norb_frz, ns_sm
use Symmetry_Info, only: Mul
use Constants, only: Zero, One, Half
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp) :: im, imi, imij, imik, imil, imj, imk, iml, iwls, iwls1, iwlt, iwrs, iwrs1, iwrt, jpds, jpdt, jpdt1, lri, lrj, &
                     lrk, lrl, ni, nxo, nxo_1, nxo_2
real(kind=wp) :: db, w0, w1, wls1, wls1_1, wls1_2, wls2_1, wls2_2, wls_1, wls_2, wlt_1, wlt_2

!==============================  g11,12  == (v-s)=======================
!==============================  g41,42  == (v-t)=======================
wls1 = Zero
!wls2 = Zero
wls1_1 = Zero
wls1_2 = Zero
wls2_1 = Zero
wls2_2 = Zero
db = jb_sys
do lrl=norb_frz+1,norb_dz-3
  iml = lsm_inn(lrl)
  do lrk=lrl+1,norb_dz-2
    imk = lsm_inn(lrk)
    do lrj=lrk+1,norb_dz-1
      imj = lsm_inn(lrj)
      do lri=norb_dz,lrj+1,-1
        imi = lsm_inn(lri)

        !list = list4(lrl,lrk,lrj,lri)
        ni = mod(lrk-lrl+lri-lrj,2)
        imik = Mul(imi,imk)
        if (imik == Mul(imj,iml)) then
          im = Mul(imik,ns_sm)
          jpds = 17+im
          jpdt = 9+im
          jpdt1 = jpdt+24
          iwls = just(lrl,lrj)
          iwrs = just(lrk,lri)
          iwlt = iwls
          iwrt = iwrs
          if (jb_sys == 0) then
            ! w0g11=-1/2, w1g11=-3/2                 === g11 ===
            !wls = vint_ci(list+1)+vint_ci(list+2)
            wls_1 = One
            wls_2 = One

            ! w0g42=-1/2, w1g42=1/2                  === g42 ===
            !wlt = vint_ci(list+1)-vint_ci(list+2)
            wlt_1 = One
            wlt_2 = -One
          end if
          if (jb_sys > 0) then
            ! wog11=-1/2, w1g11=-(db+3)/(2*db+2)
            ! ar(23)bl(32)bl(13)ar(31)
            w1 = -(db+3)/(2*db+2)
            !wls = vint_ci(list+1)+(-Half-w1)*vint_ci(list+2)
            wls_1 = One
            wls_2 = -Half-w1
            ! wog42=-1/2, w1g42=1/2     ar(23)bl(32)bl(23)ar(32)
            !wlt = vint_ci(list+1)-vint_ci(list+2)
            wlt_1 = One
            wlt_2 = -One
            ! w0=0, w1=-sqrt(db*(db+2)/(db+1))
            ! ar(13)bl(32)bl(23)ar(31)     ar(23)bl(31)bl(13)ar(32)
            w1 = -sqrt(db*(db+2))/(db+1)
            !wls1 = -w1*vint_ci(list+2)
            wls1 = -w1
            ! ar(13)bl(31)bl(23)ar(32)      w0=-1/2
            w1 = -(db-1)/(2*db+2)
            !wls2 = vint_ci(list+1)+(-Half-w1)*vint_ci(list+2)
            wls2_1 = One
            wls2_2 = -Half-w1
            ! ar(13)bl(31)bl(13)ar(31)
            ! w0=-1/2 w1=1/2
            !wlt1 = wlt
          end if
          ! if (ni == 1) wls = -wls
          if (ni == 1) then
            wls_1 = -wls_1
            wls_2 = -wls_2
            wlt_1 = -wlt_1
            wlt_2 = -wlt_2
            wls1 = -wls1
            wls2_1 = -wls2_1
            wls2_2 = -wls2_2
          end if
          call trans_ijkl_intpos(lri,lrj,lrk,lrl,nxo)
          nxo_1 = nxo
          call trans_ijkl_intpos(lri,lrl,lrk,lrj,nxo)
          nxo_2 = nxo
          call prodab_2(1,0,jpds,iwls,iwrs,0,wls_1,0,nxo_1)
          call prodab_2(1,0,jpds,iwls,iwrs,0,wls_2,0,nxo_2)
          call prodab_2(1,0,jpdt,iwlt,iwrt,0,wlt_1,0,nxo_1)
          call prodab_2(1,0,jpdt,iwlt,iwrt,0,wlt_2,0,nxo_2)
          if (jb_sys > 0) then
            iwrs1 = just(lrk,lri)
            iwls1 = just(lrj,lrl)
            call prodab_2(1,0,jpds,iwls1,iwrs1,0,wls1,0,nxo_2)
            iwrs1 = just(lri,lrk)
            iwls1 = just(lrl,lrj)
            call prodab_2(1,0,jpds,iwls1,iwrs1,0,wls1,0,nxo_2)
            iwrs1 = just(lri,lrk)
            iwls1 = just(lrj,lrl)
            call prodab_2(1,0,jpds,iwls1,iwrs1,0,wls2_1,0,nxo_1)
            call prodab_2(1,0,jpds,iwls1,iwrs1,0,wls2_2,0,nxo_2)
          end if
          if (jb_sys > 1) then
            call prodab_2(1,0,jpdt1,iwlt,iwrt,0,wlt_1,0,nxo_1)
            call prodab_2(1,0,jpdt1,iwlt,iwrt,0,wlt_2,0,nxo_2)
          end if
        end if

        imil = Mul(imi,iml)
        if (imil == Mul(imj,imk)) then
          im = Mul(imil,ns_sm)
          jpds = 17+im
          jpdt = 9+im
          jpdt1 = jpdt+24
          iwls = just(lrl,lri)
          iwrs = just(lrk,lrj)
          iwlt = iwls
          iwrt = iwrs
          if (jb_sys == 0) then
            ! w0g11=-1/2 w1g11=-3/2                  === g11 ===
            !wls = vint_ci(list)+vint_ci(list+1)
            wls_1 = One
            wls_2 = One
            ! w0g42=-1/2 w1g42=1/2                   === g42 ===
            !wlt = vint_ci(list+1)-vint_ci(list)
            wlt_1 = One
            wlt_2 = -One
          end if
          if (jb_sys > 0) then
            ! wog11=-1/2 w1g11=-(db+3)/(2*db+2)
            ! ar(23)bl(32)br(31)al(13)
            w1 = -(db+3)/(2*db+2)
            !wls = (-Half-w1)*vint_ci(list)+vint_ci(list+1)
            wls_1 = One
            wls_2 = -Half-w1
            ! wog42=-1/2 w1g42=1/2
            ! ar(23)bl(32)br(23)al(32)
            !wlt = vint_ci(list+1)-vint_ci(list)
            wlt_1 = One
            wlt_2 = -One
            ! w0=0 w1=-sqrt(db*(db+2)/(db+1))
            ! ar(23)bl(31)br(32)al(13)
            w1 = -sqrt(db*(db+2))/(db+1)
            !wls1 = -w1*vint_ci(list)
            wls1 = -w1
            ! ar(13)bl(31)br(32)al(23)
            ! w0=-1/2 w1=-(db-1)/(2*db+2)
            w1 = -(db-1)/(2*db+2)
            !wls2 = (-Half-w1)*vint_ci(list)+vint_ci(list+1)
            wls2_1 = One
            wls2_2 = -Half-w1
          end if
          if (ni == 1) then
            wls_1 = -wls_1
            wls_2 = -wls_2
            wlt_1 = -wlt_1
            wlt_2 = -wlt_2
            wls1 = -wls1
            wls2_1 = -wls2_1
            wls2_2 = -wls2_2
          end if
          call trans_ijkl_intpos(lri,lrj,lrk,lrl,nxo)
          nxo_1 = nxo
          call trans_ijkl_intpos(lri,lrk,lrj,lrl,nxo)
          nxo_2 = nxo
          call prodab_2(1,0,jpds,iwls,iwrs,0,wls_1,0,nxo_1)
          call prodab_2(1,0,jpds,iwls,iwrs,0,wls_2,0,nxo_2)
          call prodab_2(1,0,jpdt,iwlt,iwrt,0,wlt_1,0,nxo_1)
          call prodab_2(1,0,jpdt,iwlt,iwrt,0,wlt_2,0,nxo_2)
          if (jb_sys > 0) then
            iwls = just(lri,lrl)
            iwrs = just(lrk,lrj)
            call prodab_2(1,0,jpds,iwls,iwrs,0,wls1,0,nxo_2)
            iwls = just(lrl,lri)
            iwrs = just(lrj,lrk)
            call prodab_2(1,0,jpds,iwls,iwrs,0,wls1,0,nxo_2)
            iwls = just(lri,lrl)
            call prodab_2(1,0,jpds,iwls,iwrs,0,wls2_1,0,nxo_1)
            call prodab_2(1,0,jpds,iwls,iwrs,0,wls2_2,0,nxo_2)
          end if
          if (jb_sys > 1) then
            call prodab_2(1,0,jpdt1,iwlt,iwrt,0,wlt_1,0,nxo_1)
            call prodab_2(1,0,jpdt1,iwlt,iwrt,0,wlt_2,0,nxo_2)
          end if
        end if

        imij = Mul(imi,imj)
        if (imij == Mul(imk,iml)) then
          im = Mul(imij,ns_sm)
          jpds = 17+im
          jpdt = 9+im
          jpdt1 = 24+jpdt
          iwls = just(lrl,lrk)
          iwrs = just(lrj,lri)
          iwlt = iwls
          iwrt = iwrs
          if (jb_sys == 0) then
            ! w0g12=1, w1g12=0                                === g12 ===
            !wls = vint_ci(list)+vint_ci(list+2)
            wls_1 = One
            wls_2 = One
            ! w0g41=0, w1g41=1                                === g41 ===
            !wlt = vint_ci(list)-vint_ci(list+2)
            wlt_1 = One
            wlt_2 = -One
          end if
          if (jb_sys > 0) then
            w0 = (db+2)/(2*db+2)
            w1 = db/(2*db+2)
            !wls = (w0+w1)*vint_ci(list)+(w0-w1)*vint_ci(list+2)
            wls_1 = w0+w1
            wls_2 = w0-w1
            !wlt = vint_ci(list)-vint_ci(list+2)
            wlt_1 = One
            wlt_2 = -One
            w0 = sqrt(db*(db+2))/(2*db+2)
            w1 = -w0
            !wls1 = (w0+w1)*vint_ci(list)+(w0-w1)*vint_ci(list+2)
            wls1_1 = w0+w1
            wls1_2 = w0-w1

            w0 = db/(2*db+2)
            w1 = (db+2)/(2*db+2)
            !wls2 = (w0+w1)*vint_ci(list)+(w0-w1)*vint_ci(list+2)
            wls2_1 = w0+w1
            wls2_2 = w0-w1
          end if
          if (ni == 1) then
            wls_1 = -wls_1
            wls_2 = -wls_2
            wlt_1 = -wlt_1
            wlt_2 = -wlt_2
            wls1_1 = -wls1_1
            wls1_2 = -wls1_2
            wls2_1 = -wls2_1
            wls2_2 = -wls2_2
          end if
          call trans_ijkl_intpos(lri,lrk,lrj,lrl,nxo)
          nxo_1 = nxo
          call trans_ijkl_intpos(lri,lrl,lrk,lrj,nxo)
          nxo_2 = nxo
          call prodab_2(1,0,jpds,iwls,iwrs,0,wls_1,0,nxo_1)
          call prodab_2(1,0,jpds,iwls,iwrs,0,wls_2,0,nxo_2)
          call prodab_2(1,0,jpdt,iwlt,iwrt,0,wlt_1,0,nxo_1)
          call prodab_2(1,0,jpdt,iwlt,iwrt,0,wlt_2,0,nxo_2)
          if (jb_sys > 0) then
            iwls = just(lrl,lrk)
            iwrs = just(lri,lrj)
            call prodab_2(1,0,jpds,iwls,iwrs,0,wls1_1,0,nxo_1)
            call prodab_2(1,0,jpds,iwls,iwrs,0,wls1_2,0,nxo_2)
            iwls = just(lrk,lrl)
            iwrs = just(lrj,lri)
            call prodab_2(1,0,jpds,iwls,iwrs,0,wls1_1,0,nxo_1)
            call prodab_2(1,0,jpds,iwls,iwrs,0,wls1_2,0,nxo_2)
            iwrs = just(lri,lrj)
            call prodab_2(1,0,jpds,iwls,iwrs,0,wls2_1,0,nxo_1)
            call prodab_2(1,0,jpds,iwls,iwrs,0,wls2_2,0,nxo_2)
          end if
          if (jb_sys > 1) then
            call prodab_2(1,0,jpdt1,iwlt,iwrt,0,wlt_1,0,nxo_1)
            call prodab_2(1,0,jpdt1,iwlt,iwrt,0,wlt_2,0,nxo_2)
          end if
        end if
      end do
    end do
  end do
end do

end subroutine dbl_space_loop_ijkl_sgezero_g
