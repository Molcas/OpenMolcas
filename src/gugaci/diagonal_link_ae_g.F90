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

subroutine diagonal_link_ae_g(mh)

use gugaci_global, only: ibsm_ext, iesm_ext, ipae, jph, jwh, kk, lsm, ng_sm, nlsm_ext, norb_all, norb_ext, th, thh, v_onevsqtwo, &
                         v_sqthreevsqtwo, v_sqtwo
use Symmetry_Info, only: Mul
use Constants, only: Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(inout) :: mh
integer(kind=iwp) :: ima, imae, imb, ip, ityae, iwa, iwe, jp, la, lb, lbend, lbsta, lr0, lra, lrb, ma, nxo
real(kind=wp) :: vlop0, vlop1, wg13, wg14, wg38, wg50, wld, wls, wlt, wwg38, wwg50

if (ipae == 1) return   !could not link
ityae = (ipae-1)/8+1
imae = mod(ipae-1,8)
if (imae == 0) then
  ityae = ityae-1
  imae = 8
end if
do ip=1,mh
  iwe = 0
  jp = jph(ip)
  lr0 = kk(jp)
  !write(u6,*) 'ip,jpe,ind0',ip,jpe,ind0
  iwa = jwh(ip)
  vlop0 = th(ip)
  vlop1 = thh(ip)

  !wl5 = (vlop0-vlop1)*vo(lr0,lr)-Two*vlop0*vmd(lr0,lr)
  !wl8 = vlop0*(vo(lr0,lr0)+(vlop0-1)*Half*vmd(lr0,lr0))
  ! two-index,one-loop 520
  ! 520 = <a,j,k,a>:13,14(ss=3),38(tt=2),50(dd=1)
  !write(nf2,*) 'ityae',ityae

  !link arc_d
  select case (ityae)
    case default ! (1)
      !zz = '  g50  '
      wg50 = vlop0*v_onevsqtwo
      wwg50 = -vlop1*v_sqthreevsqtwo
      do la=1,norb_ext
        ma = lsm(la)
        if (ma /= imae) cycle
        lra = norb_all-la+1
        iwe = iwe+1
        !wld = (wg50-wwg50)*voint(lra,lr0)-Two*wg50*vdint(lra,lr0)
        wld = wg50-wwg50
        call trans_ijkl_intpos(lra,lr0,lra,lr0,nxo)
        call prodel_2(5,wld,jp,iwa,iwe,nxo)
        wld = -Two*wg50
        call trans_ijkl_intpos(lra,lra,lr0,lr0,nxo)
        call prodel_2(5,wld,jp,iwa,iwe,nxo)

        !write(u6,'(a11,2i3,i6,1x,5f10.4)') zz,lr0,la,jwl,vo(lr0,la),vmd(lr0,la),wg50,wwg50,wl
      end do

    case (2)
      !zz = '  g38,39  '
      wg38 = -vlop0*v_onevsqtwo
      wwg38 = vlop1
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
            !wlt = (wg38-wwg38)*(voint(lra,lr0)+voint(lrb,lr0))-Two*wg38*(vdint(lra,lr0)+vdint(lrb,lr0))
            wlt = wg38-wwg38
            call trans_ijkl_intpos(lra,lr0,lra,lr0,nxo)
            call prodel_2(5,wlt,jp,iwa,iwe,nxo)
            wlt = wg38-wwg38
            call trans_ijkl_intpos(lrb,lr0,lrb,lr0,nxo)
            call prodel_2(5,wlt,jp,iwa,iwe,nxo)
            wlt = -Two*wg38
            call trans_ijkl_intpos(lra,lra,lr0,lr0,nxo)
            call prodel_2(5,wlt,jp,iwa,iwe,nxo)
            wlt = -Two*wg38
            call trans_ijkl_intpos(lrb,lrb,lr0,lr0,nxo)
            call prodel_2(5,wlt,jp,iwa,iwe,nxo)
          end do
        end do
      end do

    case (3)
      !zz = '  g14,15  '
      wg14 = -vlop0*v_onevsqtwo
      do ima=1,ng_sm
        imb = Mul(ima,imae)
        if (imb > ima) cycle
        if (nlsm_ext(ima) == 0) cycle
        if (nlsm_ext(imb) == 0) cycle
        do la=ibsm_ext(ima),iesm_ext(ima)
          lra = norb_all-la+1
          lbsta = ibsm_ext(imb)
          lbend = iesm_ext(imb)
          if (ima == imb) lbend = la-1
          do lb=lbsta,lbend
            lrb = norb_all-lb+1
            iwe = iwe+1
            !wls = wg14*(voint(lra,lr0)+voint(lrb,lr0))-Two*wg14*(vdint(lra,lr0)+vdint(lrb,lr0))
            wls = wg14
            call trans_ijkl_intpos(lra,lr0,lra,lr0,nxo)
            call prodel_2(5,wls,jp,iwa,iwe,nxo)
            wls = wg14
            call trans_ijkl_intpos(lrb,lr0,lrb,lr0,nxo)
            call prodel_2(5,wls,jp,iwa,iwe,nxo)
            wls = -Two*wg14
            call trans_ijkl_intpos(lra,lra,lr0,lr0,nxo)
            call prodel_2(5,wls,jp,iwa,iwe,nxo)
            wls = -Two*wg14
            call trans_ijkl_intpos(lrb,lrb,lr0,lr0,nxo)
            call prodel_2(5,wls,jp,iwa,iwe,nxo)
          end do
        end do
      end do
      if (ipae /= 18) cycle
      !zz = '  g13     '
      wg13 = -vlop0*v_sqtwo
      do la=1,norb_ext
        lra = norb_all-la+1
        iwe = iwe+1
        !wls = wg13*(voint(lra,lr0)-Two*vdint(lra,lr0))
        wls = wg13
        call trans_ijkl_intpos(lra,lr0,lra,lr0,nxo)
        call prodel_2(5,wls,jp,iwa,iwe,nxo)
        wls = -Two*wg13
        call trans_ijkl_intpos(lra,lra,lr0,lr0,nxo)
        call prodel_2(5,wls,jp,iwa,iwe,nxo)

        !write(u6,*) ' g13 ',vo(lr0,la),vo(lr0,lb),vmd(lr0,la),vmd(lr0,lb)
      end do
  end select
end do
mh = 0

end subroutine diagonal_link_ae_g
