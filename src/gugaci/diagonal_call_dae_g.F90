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

subroutine diagonal_call_dae_g(lri,lrj,iwd,iwa,vij0,vij1,vij2,vl0)

use gugaci_global, only: ibsm_ext, iesm_ext, ipae, jpad, ng_sm, norb_all, norb_dz, norb_ext, v_onevsqtwo, v_sqthreevsqtwo, v_sqtwo
use Symmetry_Info, only: Mul
use Constants, only: Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri, lrj, iwd, iwa
real(kind=wp), intent(in) :: vij0, vij1, vij2, vl0
integer(kind=iwp) :: ima, imae, imb, ityae, iwe, la, lb, lbend, lbsta, lr, lra, lrb, nxo
real(kind=wp) :: vlop0, vlop1, wg13, wg14, wl

if (norb_dz == 0) return
if (ipae == 1) return   !could not link
ityae = (ipae-1)/8+1
imae = mod(ipae-1,8)
if (imae == 0) then
  ityae = ityae-1
  imae = 8
end if
iwe = 0
! 520 = <a,j,k,a>:13,14(ss=3),38(tt=2),50(dd=1)
!link arc_d
select case (ityae)
  case default ! (1)
    !zz = '  g50  '
    do la=ibsm_ext(imae),iesm_ext(imae)
      lra = norb_all-la+1
      iwe = iwe+1
      vlop0 = vl0*v_onevsqtwo
      !wl = Zero
      do lr=1,norb_dz
        if (lr == lri) cycle
        if (lr == lrj) cycle
        !wl = wl+vlop0*vdint(lr,lra)    !db space drl(33)- ext space
        wl = vlop0
        call trans_ijkl_intpos(lra,lr,lra,lr,nxo)
        call prodel_2(6,wl,iwd,iwa,iwe,nxo)
        wl = -Two*vlop0
        call trans_ijkl_intpos(lra,lra,lr,lr,nxo)
        call prodel_2(6,wl,iwd,iwa,iwe,nxo)
      end do
      if (lri >= lrj) then
        vlop0 = vij0*v_onevsqtwo
        vlop1 = -vij1*v_sqthreevsqtwo
        !wl = wl+(vlop0-vlop1)*voint(lra,lri)-Two*vlop0*vdint(lra,lri)
        if (lri /= 0) then
          wl = vlop0-vlop1
          call trans_ijkl_intpos(lra,lri,lra,lri,nxo)
          call prodel_2(6,wl,iwd,iwa,iwe,nxo)
          wl = -Two*vlop0
          call trans_ijkl_intpos(lra,lra,lri,lri,nxo)
          call prodel_2(6,wl,iwd,iwa,iwe,nxo)
        end if
        vlop1 = -vij2*v_sqthreevsqtwo
        !wl = wl+(vlop0-vlop1)*voint(lra,lrj)-Two*vlop0*vdint(lra,lrj)
        if (lrj /= 0) then
          wl = vlop0-vlop1
          call trans_ijkl_intpos(lra,lrj,lra,lrj,nxo)
          call prodel_2(6,wl,iwd,iwa,iwe,nxo)
          wl = -Two*vlop0
          call trans_ijkl_intpos(lra,lra,lrj,lrj,nxo)
          call prodel_2(6,wl,iwd,iwa,iwe,nxo)
        end if
        !write(u6,'(a11,2i3,i6,1x,5f10.4)') zz,lr0,la,jwl,vo(lr0,la),vmd(lr0,la),wg50,wwg50,wl
      else
        vlop0 = vij0*v_onevsqtwo
        vlop1 = -vij1*v_sqthreevsqtwo  !db space (22)drl(11)- ext space -g
        !wl = wl+(vlop0-vlop1)*voint(lra,lrj)-Two*vlop0*vdint(lra,lrj)
        if (lrj /= 0) then
          wl = vlop0-vlop1
          call trans_ijkl_intpos(lra,lrj,lra,lrj,nxo)
          call prodel_2(6,wl,iwd,iwa,iwe,nxo)
          wl = -Two*vlop0
          call trans_ijkl_intpos(lra,lra,lrj,lrj,nxo)
          call prodel_2(6,wl,iwd,iwa,iwe,nxo)
        end if
        vlop1 = -vij2*v_sqthreevsqtwo  !db space drl(22)c"(11)- ext space
        !wl = wl+(vlop0-vlop1)*voint(lra,lri)-Two*vlop0*vdint(lra,lri)
        if (lri /= 0) then
          wl = vlop0-vlop1
          call trans_ijkl_intpos(lra,lri,lra,lri,nxo)
          call prodel_2(6,wl,iwd,iwa,iwe,nxo)
          wl = -Two*vlop0
          call trans_ijkl_intpos(lra,lra,lri,lri,nxo)
          call prodel_2(6,wl,iwd,iwa,iwe,nxo)
        end if
      end if
      !call prodel(6,wl,iwd,iwa,iwe)
    end do

  case (2)
    !zz = '  g38,39  '
    do ima=1,ng_sm
      imb = Mul(ima,imae)
      if (imb > ima) cycle
      do la=ibsm_ext(ima),iesm_ext(ima)
        lra = norb_all-la+1
        lbsta = ibsm_ext(imb)
        lbend = iesm_ext(imb)
        if (ima == imb) lbend = la-1
        do lb=lbsta,lbend
          lrb = norb_all-lb+1
          iwe = iwe+1
          !volalb = Zero
          !vd2lalb = Zero
          vlop0 = -vl0*v_onevsqtwo

          do lr=1,norb_dz
            if (lr == lri) cycle
            if (lr == lrj) cycle
            !volalb = volalb+(voint(lra,lr)+voint(lrb,lr))
            !vd2lalb = vd2lalb-Two*(vdint(lra,lr)+vdint(lrb,lr))
            wl = vlop0
            call trans_ijkl_intpos(lra,lr,lra,lr,nxo)
            call prodel_2(6,wl,iwd,iwa,iwe,nxo)
            call trans_ijkl_intpos(lrb,lr,lrb,lr,nxo)
            call prodel_2(6,wl,iwd,iwa,iwe,nxo)
            wl = -Two*vlop0
            call trans_ijkl_intpos(lra,lra,lr,lr,nxo)
            call prodel_2(6,wl,iwd,iwa,iwe,nxo)
            call trans_ijkl_intpos(lrb,lrb,lr,lr,nxo)
            call prodel_2(6,wl,iwd,iwa,iwe,nxo)

          end do

          !wl = vlop0*(volalb+vd2lalb)
          if (lri >= lrj) then
            vlop0 = -vij0*v_onevsqtwo
            vlop1 = vij1
            !wl = wl+(vlop0-vlop1)*(voint(lra,lri)+voint(lrb,lri))-Two*vlop0*(vdint(lra,lri)+vdint(lrb,lri))
            if (lri /= 0) then
              wl = vlop0-vlop1
              call trans_ijkl_intpos(lra,lri,lra,lri,nxo)
              call prodel_2(6,wl,iwd,iwa,iwe,nxo)
              call trans_ijkl_intpos(lrb,lri,lrb,lri,nxo)
              call prodel_2(6,wl,iwd,iwa,iwe,nxo)
              wl = -Two*vlop0
              call trans_ijkl_intpos(lra,lra,lri,lri,nxo)
              call prodel_2(6,wl,iwd,iwa,iwe,nxo)
              call trans_ijkl_intpos(lrb,lrb,lri,lri,nxo)
              call prodel_2(6,wl,iwd,iwa,iwe,nxo)
            end if
            vlop1 = vij2
            !wl = wl+(vlop0-vlop1)*(voint(lra,lrj)+voint(lrb,lrj))-Two*vlop0*(vdint(lra,lrj)+vdint(lrb,lrj))
            if (lrj /= 0) then
              wl = vlop0-vlop1
              call trans_ijkl_intpos(lra,lrj,lra,lrj,nxo)
              call prodel_2(6,wl,iwd,iwa,iwe,nxo)
              call trans_ijkl_intpos(lrb,lrj,lrb,lrj,nxo)
              call prodel_2(6,wl,iwd,iwa,iwe,nxo)
              wl = -Two*vlop0
              call trans_ijkl_intpos(lra,lra,lrj,lrj,nxo)
              call prodel_2(6,wl,iwd,iwa,iwe,nxo)
              call trans_ijkl_intpos(lrb,lrb,lrj,lrj,nxo)
              call prodel_2(6,wl,iwd,iwa,iwe,nxo)
            end if
          else
            vlop0 = -vij0*v_onevsqtwo
            vlop1 = vij1
            !wl = wl+(vlop0-vlop1)*(voint(lra,lrj)+voint(lrb,lrj))-Two*vlop0*(vdint(lra,lrj)+vdint(lrb,lrj))
            if (lrj /= 0) then
              wl = vlop0-vlop1
              call trans_ijkl_intpos(lra,lrj,lra,lrj,nxo)
              call prodel_2(6,wl,iwd,iwa,iwe,nxo)
              call trans_ijkl_intpos(lrb,lrj,lrb,lrj,nxo)
              call prodel_2(6,wl,iwd,iwa,iwe,nxo)
              wl = -Two*vlop0
              call trans_ijkl_intpos(lra,lra,lrj,lrj,nxo)
              call prodel_2(6,wl,iwd,iwa,iwe,nxo)
              call trans_ijkl_intpos(lrb,lrb,lrj,lrj,nxo)
              call prodel_2(6,wl,iwd,iwa,iwe,nxo)
            end if
            vlop1 = vij2
            !wl = wl+(vlop0-vlop1)*(voint(lra,lri)+voint(lrb,lri))-Two*vlop0*(vdint(lra,lri)+vdint(lrb,lri))
            if (lri /= 0) then
              wl = vlop0-vlop1
              call trans_ijkl_intpos(lra,lri,lra,lri,nxo)
              call prodel_2(6,wl,iwd,iwa,iwe,nxo)
              call trans_ijkl_intpos(lrb,lri,lrb,lri,nxo)
              call prodel_2(6,wl,iwd,iwa,iwe,nxo)
              wl = -Two*vlop0
              call trans_ijkl_intpos(lra,lra,lri,lri,nxo)
              call prodel_2(6,wl,iwd,iwa,iwe,nxo)
              call trans_ijkl_intpos(lrb,lrb,lri,lri,nxo)
              call prodel_2(6,wl,iwd,iwa,iwe,nxo)
            end if
          end if
          !call prodel(6,wl,iwd,iwa,iwe)
        end do
      end do
    end do

  case (3)
    !===========================lyb=====================================
    !zz = '  g14,15  '
    !do ima=1,8
    ! the 8 should be changed to ng_sm
    do ima=1,ng_sm
      imb = Mul(ima,imae)
      if (imb > ima) cycle
      do la=ibsm_ext(ima),iesm_ext(ima)
        lra = norb_all-la+1
        lbsta = ibsm_ext(imb)
        lbend = iesm_ext(imb)
        if (ima == imb) lbend = la-1
        do lb=lbsta,lbend
          lrb = norb_all-lb+1
          iwe = iwe+1
          !volalb = Zero
          !vd2lalb = Zero

          wg14 = -vl0*v_onevsqtwo

          do lr=1,norb_dz
            if (lr == lri) cycle
            if (lr == lrj) cycle
            !volalb = volalb+(voint(lra,lr)+voint(lrb,lr))
            !vd2lalb = vd2lalb-Two*(vdint(lra,lr)+vdint(lrb,lr))
            wl = wg14
            call trans_ijkl_intpos(lra,lr,lra,lr,nxo)
            call prodel_2(6,wl,iwd,iwa,iwe,nxo)
            call trans_ijkl_intpos(lrb,lr,lrb,lr,nxo)
            call prodel_2(6,wl,iwd,iwa,iwe,nxo)
            wl = -Two*wg14
            call trans_ijkl_intpos(lra,lra,lr,lr,nxo)
            call prodel_2(6,wl,iwd,iwa,iwe,nxo)
            call trans_ijkl_intpos(lrb,lrb,lr,lr,nxo)
            call prodel_2(6,wl,iwd,iwa,iwe,nxo)
          end do

          !wl = wg14*(volalb+vd2lalb)

          if ((jpad == 18) .and. (lri == lrj)) cycle
          wg14 = -vij0*v_onevsqtwo
          !wl = wl+wg14*(voint(lra,lri)+voint(lrb,lri))-Two*wg14*(vdint(lra,lri)+vdint(lrb,lri))
          if (lri /= 0) then
            wl = wg14
            call trans_ijkl_intpos(lra,lri,lra,lri,nxo)
            call prodel_2(6,wl,iwd,iwa,iwe,nxo)
            call trans_ijkl_intpos(lrb,lri,lrb,lri,nxo)
            call prodel_2(6,wl,iwd,iwa,iwe,nxo)
            wl = -Two*wg14
            call trans_ijkl_intpos(lra,lra,lri,lri,nxo)
            call prodel_2(6,wl,iwd,iwa,iwe,nxo)
            call trans_ijkl_intpos(lrb,lrb,lri,lri,nxo)
            call prodel_2(6,wl,iwd,iwa,iwe,nxo)
          end if
          !wl = wl+wg14*(voint(lra,lrj)+voint(lrb,lrj))-Two*wg14*(vdint(lra,lrj)+vdint(lrb,lrj))
          if (lrj /= 0) then
            wl = wg14
            call trans_ijkl_intpos(lra,lrj,lra,lrj,nxo)
            call prodel_2(6,wl,iwd,iwa,iwe,nxo)
            call trans_ijkl_intpos(lrb,lrj,lrb,lrj,nxo)
            call prodel_2(6,wl,iwd,iwa,iwe,nxo)
            wl = -Two*wg14
            call trans_ijkl_intpos(lra,lra,lrj,lrj,nxo)
            call prodel_2(6,wl,iwd,iwa,iwe,nxo)
            call trans_ijkl_intpos(lrb,lrb,lrj,lrj,nxo)
            call prodel_2(6,wl,iwd,iwa,iwe,nxo)
          end if
          !call prodel(6,wl,iwd,iwa,iwe)
        end do
      end do
    end do

    if (ipae /= 18) return
    !zz = '  g13     '
    do la=1,norb_ext
      lra = norb_all-la+1

      iwe = iwe+1
      !vovdla = Zero

      wg13 = -vl0*v_sqtwo

      do lr=1,norb_dz
        if (lr == lri) cycle
        if (lr == lrj) cycle
        !vovdla = vovdla+vdint(lr,lra)
        wl = wg13
        call trans_ijkl_intpos(lra,lr,lra,lr,nxo)
        call prodel_2(6,wl,iwd,iwa,iwe,nxo)
        wl = -Two*wg13
        call trans_ijkl_intpos(lra,lra,lr,lr,nxo)
        call prodel_2(6,wl,iwd,iwa,iwe,nxo)
      end do

      !wl = wg13*vovdla

      wg13 = -vij0*v_sqtwo
      !wl = wl+wg13*(vdint(lri,lra)+vdint(lrj,lra))
      if (lri /= 0) then
        wl = wg13
        call trans_ijkl_intpos(lra,lri,lra,lri,nxo)
        call prodel_2(6,wl,iwd,iwa,iwe,nxo)
        wl = -Two*wg13
        call trans_ijkl_intpos(lra,lra,lri,lri,nxo)
        call prodel_2(6,wl,iwd,iwa,iwe,nxo)
      end if
      if (lrj /= 0) then
        wl = wg13
        call trans_ijkl_intpos(lra,lrj,lra,lrj,nxo)
        call prodel_2(6,wl,iwd,iwa,iwe,nxo)
        wl = -Two*wg13
        call trans_ijkl_intpos(lra,lra,lrj,lrj,nxo)
        call prodel_2(6,wl,iwd,iwa,iwe,nxo)
      end if
      !call prodel(6,wl,iwd,iwa,iwe)
    end do
end select

end subroutine diagonal_call_dae_g
