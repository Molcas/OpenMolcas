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

subroutine config_dbl()

use gugaci_global, only: ipae, iw_downwei, jb_sys, jpad, jud, just, lsm_inn, norb_dbl, norb_dz, norb_frz, ns_sm, nu_ae
use Symmetry_Info, only: Mul
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: ipae_, iwa, iwad, iwd, iwdownv, iws, iws1, iwt, jpad1, jpas, jpat, jpat1, lr, lr0, mr, mr0
integer(kind=iwp), external :: iwalk_ad

if (norb_dbl == 0) return
do ipae_=1,25
  ipae = ipae_ ! ipae is in global module, is this necessary?
  if (nu_ae(ipae) == 0) cycle
  iwdownv = iw_downwei(1,ipae)
  do iwa=0,iwdownv-1
    !zz = ' doub_800_v'
    iwad = iwalk_ad(1,ipae,iwa,0)
    !call prodel(1,wt0,0,ipae,iwad)
    call prodel_conf(1,0,ipae,iwad,0,0,1)
  end do
end do
!jps = js(1)
do lr0=norb_frz+1,norb_dz
  mr0 = Mul(lsm_inn(lr0),ns_sm)
  iwd = jud(lr0)
  jpad = 1+mr0
  jpad1 = jpad+24
  !wld = wt0-voint(lr0,lr0)-vdint(lr0,lr0)
  !wls = wld-voint(lr0,lr0)
  do ipae_=1,25
    ipae = ipae_ ! ipae is in global module, is this necessary?
    if (nu_ae(ipae) == 0) cycle
    iwdownv = iw_downwei(jpad,ipae)
    do iwa=0,iwdownv-1
      iwad = iwalk_ad(jpad,ipae,iwa,iwd)
      !call prodel(1,wld,0,ipae,iwad)
      call prodel_conf(1,0,ipae,iwad,lr0,0,2)     !d
    end do
  end do

  if (jb_sys > 0) then
    do ipae_=1,25
      ipae = ipae_ ! ipae is in global module, is this necessary?
      if (nu_ae(ipae) == 0) cycle
      iwdownv = iw_downwei(jpad1,ipae)
      do iwa=0,iwdownv-1
        iwad = iwalk_ad(jpad1,ipae,iwa,iwd)
        !call prodel(1,wld,0,ipae,iwad)
        call prodel_conf(1,0,ipae,iwad,lr0,0,5)     !dd
      end do
    end do
  end if
  jpad = 17+ns_sm
  iwd = just(lr0,lr0)
  do ipae_=1,25
    ipae = ipae_ ! ipae is in global module, is this necessary?
    if (nu_ae(ipae) == 0) cycle
    iwdownv = iw_downwei(jpad,ipae)
    do iwa=0,iwdownv-1
      iwad = iwalk_ad(jpad,ipae,iwa,iwd)
      !call prodel(1,wls,0,ipae,iwad)
      call prodel_conf(1,0,ipae,iwad,lr0,0,4)     !s
    end do
  end do

  if (lr0 == norb_dz) cycle
  !wld0 = wld

  do lr=lr0+1,norb_dz
    mr = Mul(mr0,lsm_inn(lr))
    jpat = 9+mr
    jpas = 17+mr
    jpat1 = jpat+24
    iws = just(lr0,lr)
    iwt = iws
    !wld = wld0-voint(lr,lr)-vdint(lr,lr)
    do ipae_=1,25
      ipae = ipae_ ! ipae is in global module, is this necessary?
      if (nu_ae(ipae) == 0) cycle
      iwdownv = iw_downwei(jpat,ipae)
      do iwa=0,iwdownv-1
        iwad = iwalk_ad(jpat,ipae,iwa,iwt)
        !call prodel(1,wld,0,ipae,iwad)
        call prodel_conf(1,0,ipae,iwad,lr0,lr,3)   !t
      end do
      if (jb_sys > 1) then
        iwdownv = iw_downwei(jpat1,ipae)
        do iwa=0,iwdownv-1
          iwad = iwalk_ad(jpat1,ipae,iwa,iwt)         !tt
          !call prodel(1,wld,0,ipae,iwad)
          call prodel_conf(1,0,ipae,iwad,lr0,lr,6)
        end do
      end if
      iwdownv = iw_downwei(jpas,ipae)
      do iwa=0,iwdownv-1
        iwad = iwalk_ad(jpas,ipae,iwa,iws)
        !call prodel(1,wld,0,ipae,iwad)
        call prodel_conf(1,0,ipae,iwad,lr0,lr,4)   !s
      end do
      if (jb_sys > 0) then
        iws1 = just(lr,lr0)
        do iwa=0,iwdownv-1
          iwad = iwalk_ad(jpas,ipae,iwa,iws1)
          !call prodel(1,wld,0,ipae,iwad)
          call prodel_conf(1,0,ipae,iwad,lr0,lr,7)      !ss
        end do
      end if
    end do
  end do
end do

end subroutine config_dbl
