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

subroutine diagonal_link_ad_g(mpe,iwa,vlop0,vlop1)

use gugaci_global, only: fg, jb_sys, jpad, jud, just, kk, lsm_inn, norb_dz, norb_frz, ns_sm, pd, pdd, ps1, ps2, ps3, ps4, pt, ptt, &
                         v_onevsqtwo, v_sqtwo
use Symmetry_Info, only: Mul
use Constants, only: Zero, Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: mpe, iwa
real(kind=wp), intent(in) :: vlop0, vlop1
integer(kind=iwp) :: imad, imd, imi, imij, imj, ityad, iwd, iws, iwt, lr, lra, lri, lrj, lrjsta, nxo
real(kind=wp) :: fqi, vl0, vl1, wld, wls, wlt, wlv

if (norb_dz == 0) return
ityad = 1
if (jpad /= 1) ityad = (jpad-1)/8+2
imad = mod(jpad-1,8)
if (imad == 0) then
  ityad = ityad-1
  imad = 8
end if
lra = kk(mpe)-1
select case (ityad)
  case default ! (1)
    ! v: d&r&l(3)
    fqi = -fg
    vl0 = fqi*v_sqtwo*vlop0
    wlv = Zero
    do lr=1,norb_dz
      !wlv = wlv-vl0*vdint(lr,lra)
      wlv = -vl0
      call trans_ijkl_intpos(lra,lr,lra,lr,nxo)
      !write(nf2,'(4i4,i8)') lra,lr,lra,lr,nxo
      call prodel_2(4,wlv,mpe,0,iwa,nxo)
      wlv = Two*vl0
      call trans_ijkl_intpos(lra,lra,lr,lr,nxo)
      call prodel_2(4,wlv,mpe,0,iwa,nxo)
    end do
    !call prodel(4,wlv,mpe,0,iwa)

  case (2)
    !jpad = jd(im)
    fqi = -fg
    do lri=norb_frz+1,norb_dz
      imd = Mul(lsm_inn(lri),ns_sm)
      if (imd /= imad) cycle
      iwd = jud(lri)

      ! d: d&r&l(2)
      vl0 = fqi*v_onevsqtwo*vlop0
      vl1 = pd*vlop1
      !wld = -Two*vl0*vdint(lra,lri)+(vl0-vl1)*voint(lra,lri)
      wld = -Two*vl0
      call trans_ijkl_intpos(lra,lra,lri,lri,nxo)
      call prodel_2(4,wld,mpe,iwd,iwa,nxo)
      wld = vl0-vl1
      call trans_ijkl_intpos(lra,lri,lra,lri,nxo)
      call prodel_2(4,wld,mpe,iwd,iwa,nxo)

      ! d: d&r&l(3)+c"(2)
      vl0 = fqi*v_sqtwo*vlop0
      do lr=1,lri-1
        !wld = wld+vl0*(voint(lra,lr)-Two*vdint(lra,lr))
        wld = -Two*vl0
        call trans_ijkl_intpos(lra,lra,lr,lr,nxo)
        call prodel_2(4,wld,mpe,iwd,iwa,nxo)
        wld = vl0
        call trans_ijkl_intpos(lra,lr,lra,lr,nxo)
        call prodel_2(4,wld,mpe,iwd,iwa,nxo)
      end do
      ! d: d&r&l(3)
      do lr=lri+1,norb_dz
        !wld = wld+vl0*(voint(lra,lr)-Two*vdint(lra,lr))
        wld = -Two*vl0
        call trans_ijkl_intpos(lra,lra,lr,lr,nxo)
        call prodel_2(4,wld,mpe,iwd,iwa,nxo)
        wld = vl0
        call trans_ijkl_intpos(lra,lr,lra,lr,nxo)
        call prodel_2(4,wld,mpe,iwd,iwa,nxo)
      end do

      !call prodel(4,wld,mpe,iwd,iwa)
    end do

  case (3)
    !jpad = jt(im)
    fqi = fg
    iwt = 0
    do lri=norb_frz+1,norb_dz
      imi = Mul(lsm_inn(lri),ns_sm)
      do lrj=lri+1,norb_dz
        imj = lsm_inn(lrj)
        imij = Mul(imi,imj)
        if (imij /= imad) cycle
        iwt = just(lri,lrj)

        ! t: d&r&l(2)
        ! t: d&r&l(2)+c"(2)
        vl0 = fqi*v_onevsqtwo*vlop0
        vl1 = pt*vlop1
        !wlt = -Two*vl0*vdint(lra,lri)+(vl0-vl1)*voint(lra,lri)
        wlt = -Two*vl0
        call trans_ijkl_intpos(lra,lra,lri,lri,nxo)
        call prodel_2(4,wlt,mpe,iwt,iwa,nxo)
        wlt = vl0-vl1
        call trans_ijkl_intpos(lra,lri,lra,lri,nxo)
        call prodel_2(4,wlt,mpe,iwt,iwa,nxo)

        !wlt = wlt-Two*vl0*vdint(lra,lrj)+(vl0-vl1)*voint(lra,lrj)
        wlt = -Two*vl0
        call trans_ijkl_intpos(lra,lra,lrj,lrj,nxo)
        call prodel_2(4,wlt,mpe,iwt,iwa,nxo)
        wlt = vl0-vl1
        call trans_ijkl_intpos(lra,lrj,lra,lrj,nxo)
        call prodel_2(4,wlt,mpe,iwt,iwa,nxo)

        vl0 = fqi*v_sqtwo*vlop0
        ! t: d&r&l(3)+c"(2)+c"(2)
        do lr=1,lri-1
          !wlt = wlt+vl0*vdint(lr,lra)
          wlt = vl0
          call trans_ijkl_intpos(lra,lr,lra,lr,nxo)
          call prodel_2(4,wlt,mpe,iwt,iwa,nxo)
          wlt = -Two*vl0
          call trans_ijkl_intpos(lra,lra,lr,lr,nxo)
          call prodel_2(4,wlt,mpe,iwt,iwa,nxo)
        end do
        ! t: d&r&l(3)+c"(2)
        do lr=lri+1,lrj-1
          !wlt = wlt+vl0*vdint(lr,lra)
          wlt = vl0
          call trans_ijkl_intpos(lra,lr,lra,lr,nxo)
          call prodel_2(4,wlt,mpe,iwt,iwa,nxo)
          wlt = -Two*vl0
          call trans_ijkl_intpos(lra,lra,lr,lr,nxo)
          call prodel_2(4,wlt,mpe,iwt,iwa,nxo)
        end do
        ! t: d&r&l(3)
        do lr=lrj+1,norb_dz
          !wlt = wlt+vl0*vdint(lr,lra)
          wlt = vl0
          call trans_ijkl_intpos(lra,lr,lra,lr,nxo)
          call prodel_2(4,wlt,mpe,iwt,iwa,nxo)
          wlt = -Two*vl0
          call trans_ijkl_intpos(lra,lra,lr,lr,nxo)
          call prodel_2(4,wlt,mpe,iwt,iwa,nxo)
        end do
        !call prodel(4,wlt,mpe,iwt,iwa)
      end do
    end do

  case (4)
    fqi = fg
    iws = 0
    do lri=norb_frz+1,norb_dz
      if (imad == ns_sm) then
        lrj = lri
        iws = just(lri,lri)
        ! s: d&r&l(3)+c"(0)
        ! s: d&r&l(3)
        vl0 = fqi*v_sqtwo*vlop0
        !wls = Zero
        do lr=1,norb_dz
          if (lr == lri) cycle
          !wls = wls+vl0*(voint(lra,lr)-Two*vdint(lra,lr))
          wls = vl0
          call trans_ijkl_intpos(lra,lr,lra,lr,nxo)
          call prodel_2(4,wls,mpe,iws,iwa,nxo)
          wls = -Two*vl0
          call trans_ijkl_intpos(lra,lra,lr,lr,nxo)
          call prodel_2(4,wls,mpe,iws,iwa,nxo)
        end do
        !call prodel(4,wls,mpe,iws,iwa)
      end if

      imi = Mul(lsm_inn(lri),ns_sm)
      lrjsta = lri+1
      do lrj=lrjsta,norb_dz
        imj = lsm_inn(lrj)
        imij = Mul(imi,imj)
        if (imij /= imad) cycle
        iws = just(lri,lrj)
        ! s1: d&r&l(1)
        vl0 = fqi*v_onevsqtwo*vlop0
        vl1 = ps1*vlop1
        !wls = -Two*vl0*vdint(lra,lrj)+(vl0-vl1)*voint(lra,lrj)
        wls = -Two*vl0
        call trans_ijkl_intpos(lra,lra,lrj,lrj,nxo)
        call prodel_2(4,wls,mpe,iws,iwa,nxo)
        wls = vl0-vl1
        call trans_ijkl_intpos(lra,lrj,lra,lrj,nxo)
        call prodel_2(4,wls,mpe,iws,iwa,nxo)

        ! s4: d&r&l(2)+c"(1)
        vl0 = fqi*v_onevsqtwo*vlop0
        vl1 = ps4*vlop1
        !wls = wls-Two*vl0*vdint(lra,lri)+(vl0-vl1)*voint(lra,lri)
        wls = -Two*vl0
        call trans_ijkl_intpos(lra,lra,lri,lri,nxo)
        call prodel_2(4,wls,mpe,iws,iwa,nxo)
        wls = vl0-vl1
        call trans_ijkl_intpos(lra,lri,lra,lri,nxo)
        call prodel_2(4,wls,mpe,iws,iwa,nxo)

        vl0 = fqi*v_sqtwo*vlop0
        ! s: d&r&l(3)+c"(2)+c"(1)
        do lr=1,lri-1
          !wls = wls+vl0*vdint(lr,lra)
          wls = vl0
          call trans_ijkl_intpos(lra,lr,lra,lr,nxo)
          call prodel_2(4,wls,mpe,iws,iwa,nxo)
          wls = -Two*vl0
          call trans_ijkl_intpos(lra,lra,lr,lr,nxo)
          call prodel_2(4,wls,mpe,iws,iwa,nxo)
        end do
        ! s: d&r&l(3)+c"(1)
        do lr=lri+1,lrj-1
          !wls = wls+vl0*vdint(lr,lra)
          wls = vl0
          call trans_ijkl_intpos(lra,lr,lra,lr,nxo)
          call prodel_2(4,wls,mpe,iws,iwa,nxo)
          wls = -Two*vl0
          call trans_ijkl_intpos(lra,lra,lr,lr,nxo)
          call prodel_2(4,wls,mpe,iws,iwa,nxo)
        end do
        ! s: d&r&l(3)
        do lr=lrj+1,norb_dz
          !wls = wls+vl0*vdint(lr,lra)
          wls = vl0
          call trans_ijkl_intpos(lra,lr,lra,lr,nxo)
          call prodel_2(4,wls,mpe,iws,iwa,nxo)
          wls = -Two*vl0
          call trans_ijkl_intpos(lra,lra,lr,lr,nxo)
          call prodel_2(4,wls,mpe,iws,iwa,nxo)
        end do
        !call prodel(4,wls,mpe,iws,iwa)
      end do
    end do

    if (jb_sys == 0) return      !any diffrence when jb_sys=1 and jb_sy
    fqi = fg
    do lri=norb_frz+1,norb_dz
      imi = Mul(lsm_inn(lri),ns_sm)
      do lrj=lri+1,norb_dz
        imj = lsm_inn(lrj)
        imij = Mul(imi,imj)
        if (imij /= imad) cycle
        !iws = iws+1
        iws = just(lrj,lri)
        ! s1: d&r&l(1)-c"(2)
        vl0 = fqi*v_onevsqtwo*vlop0
        vl1 = ps3*vlop1
        !wls = -Two*vl0*vdint(lra,lri)+(vl0-vl1)*voint(lra,lri)
        wls = -Two*vl0
        call trans_ijkl_intpos(lra,lra,lri,lri,nxo)
        call prodel_2(4,wls,mpe,iws,iwa,nxo)
        wls = vl0-vl1
        call trans_ijkl_intpos(lra,lri,lra,lri,nxo)
        call prodel_2(4,wls,mpe,iws,iwa,nxo)

        ! s3: (11)d&r&l(2)
        vl0 = fqi*v_onevsqtwo*vlop0
        vl1 = ps2*vlop1
        !wls = wls-Two*vl0*vdint(lra,lrj)+(vl0-vl1)*voint(lra,lrj)
        wls = -Two*vl0
        call trans_ijkl_intpos(lra,lra,lrj,lrj,nxo)
        call prodel_2(4,wls,mpe,iws,iwa,nxo)
        wls = vl0-vl1
        call trans_ijkl_intpos(lra,lrj,lra,lrj,nxo)
        call prodel_2(4,wls,mpe,iws,iwa,nxo)

        vl0 = fqi*v_sqtwo*vlop0
        ! s: d&r&l(3)+c"(1)+c"(2)
        do lr=1,lri-1
          !wls = wls+vl0*vdint(lr,lra)
          wls = vl0
          call trans_ijkl_intpos(lra,lr,lra,lr,nxo)
          call prodel_2(4,wls,mpe,iws,iwa,nxo)
          wls = -Two*vl0
          call trans_ijkl_intpos(lra,lra,lr,lr,nxo)
          call prodel_2(4,wls,mpe,iws,iwa,nxo)
        end do
        ! s: d&r&l(3)+c"(2)
        do lr=lri+1,lrj-1
          !wls = wls+vl0*vdint(lr,lra)
          wls = vl0
          call trans_ijkl_intpos(lra,lr,lra,lr,nxo)
          call prodel_2(4,wls,mpe,iws,iwa,nxo)
          wls = -Two*vl0
          call trans_ijkl_intpos(lra,lra,lr,lr,nxo)
          call prodel_2(4,wls,mpe,iws,iwa,nxo)
        end do
        ! s: d&r&l(3)
        do lr=lrj+1,norb_dz
          !wls = wls+vl0*vdint(lr,lra)
          wls = vl0
          call trans_ijkl_intpos(lra,lr,lra,lr,nxo)
          call prodel_2(4,wls,mpe,iws,iwa,nxo)
          wls = -Two*vl0
          call trans_ijkl_intpos(lra,lra,lr,lr,nxo)
          call prodel_2(4,wls,mpe,iws,iwa,nxo)
        end do
        !call prodel(4,wls,mpe,iws,iwa)
      end do
    end do

  case (5)
    fqi = -fg
    iwd = 0
    do lri=norb_frz+1,norb_dz
      imd = Mul(lsm_inn(lri),ns_sm)
      if (imd /= imad) cycle
      iwd = jud(lri)

      ! dd1: d&r&l(1)
      vl0 = fqi*v_onevsqtwo*vlop0
      vl1 = pdd*vlop1
      !wld = -Two*vl0*vdint(lra,lri)+(vl0-vl1)*voint(lra,lri)
      wld = vl0-vl1
      call trans_ijkl_intpos(lra,lri,lra,lri,nxo)
      call prodel_2(4,wld,mpe,iwd,iwa,nxo)
      wld = -Two*vl0
      call trans_ijkl_intpos(lra,lra,lri,lri,nxo)
      call prodel_2(4,wld,mpe,iwd,iwa,nxo)

      vl0 = fqi*v_sqtwo*vlop0
      ! d: d&r&l(3)+c"(1)
      do lr=1,lri-1
        !wld = wld+vl0*vdint(lr,lra)
        wld = vl0
        call trans_ijkl_intpos(lra,lr,lra,lr,nxo)
        call prodel_2(4,wld,mpe,iwd,iwa,nxo)
        wld = -Two*vl0
        call trans_ijkl_intpos(lra,lra,lr,lr,nxo)
        call prodel_2(4,wld,mpe,iwd,iwa,nxo)
      end do
      ! d: d&r&l(3)
      do lr=lri+1,norb_dz
        !wld = wld+vl0*vdint(lr,lra)
        wld = vl0
        call trans_ijkl_intpos(lra,lr,lra,lr,nxo)
        call prodel_2(4,wld,mpe,iwd,iwa,nxo)
        wld = -Two*vl0
        call trans_ijkl_intpos(lra,lra,lr,lr,nxo)
        call prodel_2(4,wld,mpe,iwd,iwa,nxo)
      end do

      !call prodel(4,wld,mpe,iwd,iwa)
    end do

  case (6)
    fqi = fg
    iwt = 0
    do lri=norb_frz+1,norb_dz
      imi = Mul(lsm_inn(lri),ns_sm)
      do lrj=lri+1,norb_dz
        imj = lsm_inn(lrj)
        imij = Mul(imi,imj)
        if (imij /= imad) cycle
        iwt = just(lri,lrj)

        ! tt: d&r&l(1)
        ! tt: d&r&l(1)+c"(1)
        vl0 = fqi*v_onevsqtwo*vlop0
        vl1 = ptt*vlop1
        !wlt = -Two*vl0*vdint(lra,lri)+(vl0-vl1)*voint(lra,lri)
        wlt = -Two*vl0
        call trans_ijkl_intpos(lra,lra,lri,lri,nxo)
        call prodel_2(4,wlt,mpe,iwt,iwa,nxo)
        wlt = vl0-vl1
        call trans_ijkl_intpos(lra,lri,lra,lri,nxo)
        call prodel_2(4,wlt,mpe,iwt,iwa,nxo)

        !wlt = wlt-Two*vl0*vdint(lra,lrj)+(vl0-vl1)*voint(lra,lrj)
        wlt = -Two*vl0
        call trans_ijkl_intpos(lra,lra,lrj,lrj,nxo)
        call prodel_2(4,wlt,mpe,iwt,iwa,nxo)
        wlt = vl0-vl1
        call trans_ijkl_intpos(lra,lrj,lra,lrj,nxo)
        call prodel_2(4,wlt,mpe,iwt,iwa,nxo)

        vl0 = fqi*v_sqtwo*vlop0
        do lr=1,lri-1
          ! t: d&r&l(3)+c"(1)+c"(1)
          !wlt = wlt+vl0*vdint(lr,lra)
          wlt = vl0
          call trans_ijkl_intpos(lra,lr,lra,lr,nxo)
          call prodel_2(4,wlt,mpe,iwt,iwa,nxo)
          wlt = -Two*vl0
          call trans_ijkl_intpos(lra,lra,lr,lr,nxo)
          call prodel_2(4,wlt,mpe,iwt,iwa,nxo)
        end do
        ! t: d&r&l(3)+c"(1)
        do lr=lri+1,lrj-1
          !wlt = wlt+vl0*vdint(lr,lra)
          wlt = vl0
          call trans_ijkl_intpos(lra,lr,lra,lr,nxo)
          call prodel_2(4,wlt,mpe,iwt,iwa,nxo)
          wlt = -Two*vl0
          call trans_ijkl_intpos(lra,lra,lr,lr,nxo)
          call prodel_2(4,wlt,mpe,iwt,iwa,nxo)
        end do
        ! t: d&r&l(3)
        do lr=lrj+1,norb_dz
          !wlt = wlt+vl0*vdint(lr,lra)
          wlt = vl0
          call trans_ijkl_intpos(lra,lr,lra,lr,nxo)
          call prodel_2(4,wlt,mpe,iwt,iwa,nxo)
          wlt = -Two*vl0
          call trans_ijkl_intpos(lra,lra,lr,lr,nxo)
          call prodel_2(4,wlt,mpe,iwt,iwa,nxo)
        end do

        !call prodel(4,wlt,mpe,iwt,iwa)
      end do
    end do
end select

end subroutine diagonal_link_ad_g
