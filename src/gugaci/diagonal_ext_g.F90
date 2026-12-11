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

subroutine diagonal_ext_g()

use Index_Functions, only: nTri_Elem
use gugaci_global, only: ibsm_ext, iesm_ext, ipae, lsm, ng_sm, norb_all, norb_ext
use Symmetry_Info, only: Mul
use Constants, only: One, Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp) :: im, ima, imb, ipas, ipat, jw, jweis, jws, jws0, jwt, la, laend, lasta, lb, lra, lrb, lrzz, mr, mra, nxo
real(kind=wp) :: wld, wls, wlt

jws0 = 0
!do mra=1,8
do mra=1,ng_sm
  ipae = 1+mra
  lasta = ibsm_ext(mra)
  laend = iesm_ext(mra)
  lrzz = laend-lasta+1
  lrzz = nTri_Elem(lrzz-1)
  jws0 = jws0+lrzz
  jw = 0
  do la=lasta,laend
    !jpd = jd(mra)
    jw = jw+1
    lra = norb_all-la+1
    !wld = voint(lra,lra)
    wld = One
    call prodel_1(2,wld,0,ipae,jw,lra,lra)
    !call prodel(2,wld,0,ipae,jw)
  end do
end do

!zz = ' out_800_s'
!jps = js(1)

jweis = jws0
do la=1,norb_ext
  !jpd = jd(mra)
  lra = norb_all-la+1
  jweis = jweis+1
  !wls = Two*voint(lra,lra)+vdint(lra,lra)
  !call prodel(2,wls,0,18,jweis)
  wls = Two
  call prodel_1(2,wls,0,18,jweis,lra,lra)
  wls = One
  call trans_ijkl_intpos(lra,lra,lra,lra,nxo)
  call prodel_2(2,wls,0,18,jweis,nxo)
end do
!do im=1,8
do im=1,ng_sm
  jws = 0
  jwt = 0
  ipat = 9+im
  ipas = 17+im
  do la=2,norb_ext
    lra = norb_all-la+1
    ima = lsm(la)
    do lb=1,la-1
      lrb = norb_all-lb+1
      imb = lsm(lb)
      mr = Mul(ima,imb)
      if (mr /= im) cycle
      !jps = js(mr)
      !jpt = jt(mr)
      jws = jws+1
      jwt = jwt+1
      !wls = voint(lra,lra)+voint(lrb,lrb)
      wls = One
      wlt = wls
      call prodel_1(2,wls,0,ipas,jws,lra,lra)
      call prodel_1(2,wlt,0,ipat,jwt,lra,lra)
      call prodel_1(2,wls,0,ipas,jws,lrb,lrb)
      call prodel_1(2,wlt,0,ipat,jwt,lrb,lrb)

      !wls = wls+voint(lrb,lra)+vdint(lrb,lra)   ! w0=-1/2  w1=-3/2
      wls = One
      call trans_ijkl_intpos(lrb,lra,lrb,lra,nxo)
      call prodel_2(2,wls,0,ipas,jws,nxo)
      call trans_ijkl_intpos(lrb,lrb,lra,lra,nxo)
      call prodel_2(2,wls,0,ipas,jws,nxo)
      !wlt = wlt-voint(lrb,lra)+vdint(lrb,lra)   ! w0=-1/2  w1=1/2
      wlt = -One
      call trans_ijkl_intpos(lrb,lra,lrb,lra,nxo)
      call prodel_2(2,wlt,0,ipat,jwt,nxo)
      wlt = One
      call trans_ijkl_intpos(lrb,lrb,lra,lra,nxo)
      call prodel_2(2,wlt,0,ipat,jwt,nxo)

      !call prodel(2,wls,0,ipas,jws)
      !call prodel(2,wlt,0,ipat,jwt)
    end do
  end do
end do

end subroutine diagonal_ext_g
