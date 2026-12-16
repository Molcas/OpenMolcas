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

subroutine diagonal_dbl_g()

use gugaci_global, only: ipae, iw_downwei, jb_sys, jpad, jud, just, lsm_inn, norb_dz, norb_frz, ns_sm, nu_ae
use Symmetry_Info, only: Mul
use Constants, only: Zero, One, Two, Four, Half
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp) :: ipae_, iwa, iwad, iwd, iwdownv, iws, iws1, iwt, jpad1, jpas, jpat, jpat1, lr, lr0, lrd, lrds, lrg, lrm, mr, &
                     mr0, mrm, nxo, nxo1_0, nxo2_0, nxo_1, nxo_2, nxod_1, nxod_2, nxos_1, nxos_2
real(kind=wp) :: db, w1, wld_1, wld_2, wls1_1, wls1_2, wls_1, wls_2, wlt_1, wlt_2, wt0_1, wt0_2
logical(kind=iwp) :: logic_lij
integer(kind=iwp), external :: iwalk_ad

if (norb_dz == 0) return
!wt0 = Zero
do lr=1,norb_dz             ! ........800...
  !wt0 = wt0+voint(lr,lr)+voint(lr,lr)+vdint(lr,lr)
  wt0_1 = Two
  wt0_2 = One
  call trans_ijkl_intpos(lr,lr,lr,lr,nxo)
  do ipae_=1,25
    ipae = ipae_ ! ipae is in global module, is this necessary?
    if (nu_ae(ipae) == 0) cycle
    iwdownv = iw_downwei(1,ipae)
    do iwa=0,iwdownv-1
      !zz = ' doub_800_v'
      iwad = iwalk_ad(1,ipae,iwa,0)
      call prodel_1(1,wt0_1,0,ipae,iwad,lr,lr)
      call prodel_2(1,wt0_2,0,ipae,iwad,nxo)
      !zz = ' doub_800_s'
    end do
  end do
end do

!jps = js(1)

mr0 = 1
do lr0=norb_frz+1,norb_dz
  do lrd=1,norb_dz
    mr0 = Mul(lsm_inn(lr0),ns_sm)
    iwd = jud(lr0)
    jpad = 1+mr0
    jpad1 = jpad+24

    call trans_ijkl_intpos(lrd,lrd,lrd,lrd,nxo)

    if (lr0 == lrd) then
      ! ......d_800.
      !wld = wt0-voint(lr0,lr0)-vdint(lr0,lr0)
      !wls = wld-voint(lr0,lr0)
      wld_1 = One
      do ipae_=1,25
        ipae = ipae_ ! ipae is in global module, is this necessary?
        if (nu_ae(ipae) == 0) cycle
        iwdownv = iw_downwei(jpad,ipae)
        do iwa=0,iwdownv-1
          iwad = iwalk_ad(jpad,ipae,iwa,iwd)
          call prodel_1(1,wld_1,0,ipae,iwad,lrd,lrd)
          !call prodel(1,wld,0,ipae,iwad)
        end do
      end do

      if (jb_sys > 0) then
        do ipae_=1,25
          ipae = ipae_ ! ipae is in global module, is this necessary?
          if (nu_ae(ipae) == 0) cycle
          iwdownv = iw_downwei(jpad1,ipae)
          do iwa=0,iwdownv-1
            iwad = iwalk_ad(jpad1,ipae,iwa,iwd)
            call prodel_1(1,wld_1,0,ipae,iwad,lrd,lrd)
            !call prodel(1,wld,0,ipae,iwad)
          end do
        end do
      end if

    else
      wld_1 = Two
      wld_2 = One
      wls_1 = Two
      wls_2 = One

      do ipae_=1,25
        ipae = ipae_ ! ipae is in global module, is this necessary?
        if (nu_ae(ipae) == 0) cycle
        iwdownv = iw_downwei(jpad,ipae)
        do iwa=0,iwdownv-1
          iwad = iwalk_ad(jpad,ipae,iwa,iwd)
          call prodel_1(1,wld_1,0,ipae,iwad,lrd,lrd)
          call prodel_2(1,wld_2,0,ipae,iwad,nxo)
          !call prodel(1,wld,0,ipae,iwad)
        end do
      end do

      if (jb_sys > 0) then
        do ipae_=1,25
          ipae = ipae_ ! ipae is in global module, is this necessary?
          if (nu_ae(ipae) == 0) cycle
          iwdownv = iw_downwei(jpad1,ipae)
          do iwa=0,iwdownv-1
            iwad = iwalk_ad(jpad1,ipae,iwa,iwd)
            call prodel_1(1,wld_1,0,ipae,iwad,lrd,lrd)
            call prodel_2(1,wld_2,0,ipae,iwad,nxo)
            !call prodel(1,wld,0,ipae,iwad)
          end do
        end do
      end if
      ! 0.....s_800.
      jpad = 17+ns_sm
      iwd = just(lr0,lr0)
      do ipae_=1,25
        ipae = ipae_ ! ipae is in global module, is this necessary?
        if (nu_ae(ipae) == 0) cycle
        iwdownv = iw_downwei(jpad,ipae)
        do iwa=0,iwdownv-1
          iwad = iwalk_ad(jpad,ipae,iwa,iwd)
          call prodel_1(1,wls_1,0,ipae,iwad,lrd,lrd)
          call prodel_2(1,wls_2,0,ipae,iwad,nxo)
          !call prodel(1,wls,0,ipae,iwad)
        end do
      end do
    end if
  end do
  if (lr0 == norb_dz) cycle
  !wld0 = wld
  ! ........800...
  do lr=lr0+1,norb_dz
    mr = Mul(mr0,lsm_inn(lr))
    jpat = 9+mr
    jpas = 17+mr
    jpat1 = jpat+24
    iws = just(lr0,lr)
    iwt = iws
    !wld = wld0-voint(lr,lr)-vdint(lr,lr)
    !=============
    ! lr0 and lr

    wld_1 = One
    wld_2 = Zero
    call trans_ijkl_intpos(lr0,lr0,lr0,lr0,nxo)
    nxo_1 = nxo
    call trans_ijkl_intpos(lr,lr,lr,lr,nxo)
    nxo_2 = nxo

    do ipae_=1,25
      ipae = ipae_ ! ipae is in global module, is this necessary?
      if (nu_ae(ipae) == 0) cycle
      iwdownv = iw_downwei(jpat,ipae)
      do iwa=0,iwdownv-1
        iwad = iwalk_ad(jpat,ipae,iwa,iwt)
        call prodel_1(1,wld_1,0,ipae,iwad,lr0,lr0)
        call prodel_2(1,wld_2,0,ipae,iwad,nxo_1)
        call prodel_1(1,wld_1,0,ipae,iwad,lr,lr)
        call prodel_2(1,wld_2,0,ipae,iwad,nxo_2)
        !call prodel(1,wld,0,ipae,iwad)
      end do
      if (jb_sys > 1) then
        iwdownv = iw_downwei(jpat1,ipae)
        do iwa=0,iwdownv-1
          iwad = iwalk_ad(jpat1,ipae,iwa,iwt)         !t1
          call prodel_1(1,wld_1,0,ipae,iwad,lr0,lr0)
          call prodel_2(1,wld_2,0,ipae,iwad,nxo_1)
          call prodel_1(1,wld_1,0,ipae,iwad,lr,lr)
          call prodel_2(1,wld_2,0,ipae,iwad,nxo_2)
          !call prodel(1,wld,0,ipae,iwad)
        end do
      end if
      iwdownv = iw_downwei(jpas,ipae)
      do iwa=0,iwdownv-1
        iwad = iwalk_ad(jpas,ipae,iwa,iws)
        call prodel_1(1,wld_1,0,ipae,iwad,lr0,lr0)
        call prodel_2(1,wld_2,0,ipae,iwad,nxo_1)
        call prodel_1(1,wld_1,0,ipae,iwad,lr,lr)
        call prodel_2(1,wld_2,0,ipae,iwad,nxo_2)
        !call prodel(1,wld,0,ipae,iwad)
      end do
      if (jb_sys > 0) then
        iws1 = just(lr,lr0)
        do iwa=0,iwdownv-1
          iwad = iwalk_ad(jpas,ipae,iwa,iws1)
          call prodel_1(1,wld_1,0,ipae,iwad,lr0,lr0)
          call prodel_2(1,wld_2,0,ipae,iwad,nxo_1)
          call prodel_1(1,wld_1,0,ipae,iwad,lr,lr)
          call prodel_2(1,wld_2,0,ipae,iwad,nxo_2)
          !call prodel(1,wld,0,ipae,iwad)
        end do
      end if
    end do

    !==============
    ! 1 <= lrd < norb_dz and lrd /= lr0 and lrd /= lr
    do lrd=1,norb_dz

      if ((lrd /= lr0) .and. (lrd /= lr)) then
        wld_1 = Two
        wld_2 = One
        call trans_ijkl_intpos(lrd,lrd,lrd,lrd,nxo)
        do ipae_=1,25
          ipae = ipae_ ! ipae is in global module, is this necessary?
          if (nu_ae(ipae) == 0) cycle
          iwdownv = iw_downwei(jpat,ipae)
          do iwa=0,iwdownv-1
            iwad = iwalk_ad(jpat,ipae,iwa,iwt)
            call prodel_1(1,wld_1,0,ipae,iwad,lrd,lrd)
            call prodel_2(1,wld_2,0,ipae,iwad,nxo)
            !call prodel(1,wld,0,ipae,iwad)
          end do
          if (jb_sys > 1) then
            iwdownv = iw_downwei(jpat1,ipae)
            do iwa=0,iwdownv-1
              iwad = iwalk_ad(jpat1,ipae,iwa,iwt)         !t1
              call prodel_1(1,wld_1,0,ipae,iwad,lrd,lrd)
              call prodel_2(1,wld_2,0,ipae,iwad,nxo)
              !call prodel(1,wld,0,ipae,iwad)
            end do
          end if
          iwdownv = iw_downwei(jpas,ipae)
          do iwa=0,iwdownv-1
            iwad = iwalk_ad(jpas,ipae,iwa,iws)
            call prodel_1(1,wld_1,0,ipae,iwad,lrd,lrd)
            call prodel_2(1,wld_2,0,ipae,iwad,nxo)
            !call prodel(1,wld,0,ipae,iwad)
          end do
          if (jb_sys > 0) then
            iws1 = just(lr,lr0)
            do iwa=0,iwdownv-1
              iwad = iwalk_ad(jpas,ipae,iwa,iws1)
              call prodel_1(1,wld_1,0,ipae,iwad,lrd,lrd)
              call prodel_2(1,wld_2,0,ipae,iwad,nxo)
              !call prodel(1,wld,0,ipae,iwad)
            end do
          end if
        end do
      end if
    end do
  end do
end do

!wl8 = 1/2*hnil*(hnil-1)*vmd(lr,lr)+hnil*voint(lr,lr)  ! 800
!wl5 = (vlop0-vlop1)*vo(lr0,lr)-2*vlop0*vmd(lr0,lr)
!wl5 = vlop0*vmd(lr,lr0)-vlop1*vo(lr0,lr)    ! 2000.11.26
!wt0 = Zero
do lr0=2,norb_dz
  do lr=1,lr0-1
    ! .........520...   vlop0=-2 vlop1=0
    !wt0 = wt0-Two*vdint(lr,lr0)
    wt0_1 = -Two
    wt0_2 = Four
    call trans_ijkl_intpos(lr0,lr,lr0,lr,nxo)
    nxo1_0 = nxo
    call trans_ijkl_intpos(lr0,lr0,lr,lr,nxo)
    nxo2_0 = nxo
    jpad = 1
    iwd = 0
    do ipae_=1,25
      ipae = ipae_ ! ipae is in global module, is this necessary?
      if (nu_ae(ipae) == 0) cycle
      iwdownv = iw_downwei(jpad,ipae)
      do iwa=0,iwdownv-1
        iwad = iwalk_ad(jpad,ipae,iwa,iwd)
        call prodel_2(1,wt0_1,0,ipae,iwad,nxo1_0)
        call prodel_2(1,wt0_2,0,ipae,iwad,nxo2_0)
        !call prodel(1,wt0,0,ipae,iwad)
      end do
    end do
  end do
end do
do lrm=norb_frz+1,norb_dz
  mrm = Mul(lsm_inn(lrm),ns_sm)
  iws = just(lrm,lrm)
  iwd = jud(lrm)
  jpad = 1+mrm
  jpad1 = jpad+24
  jpas = 17+ns_sm
  do lrd=2,norb_dz
    do lrds=1,lrd-1

      logic_lij = .false.
      call trans_ijkl_intpos(lrd,lrds,lrd,lrds,nxo)
      nxod_1 = nxo
      call trans_ijkl_intpos(lrd,lrd,lrds,lrds,nxo)
      nxod_2 = nxo

      do lr=1,lrm-1
        if ((lr == lrds) .and. (lrm == lrd)) then
          logic_lij = .true.
          !wld = wld+vdint(lr,lrm)
          wld_1 = -One
          wld_2 = Two
          do ipae_=1,25
            ipae = ipae_ ! ipae is in global module, is this necessary?
            if (nu_ae(ipae) == 0) cycle
            iwdownv = iw_downwei(jpad,ipae)
            do iwa=0,iwdownv-1
              iwad = iwalk_ad(jpad,ipae,iwa,iwd)
              call prodel_2(1,wld_1,0,ipae,iwad,nxod_1)
              call prodel_2(1,wld_2,0,ipae,iwad,nxod_2)

              !call prodel(1,wld,0,ipae,iwad)
            end do
            if (jb_sys > 0) then
              iwdownv = iw_downwei(jpad1,ipae)
              do iwa=0,iwdownv-1
                iwad = iwalk_ad(jpad1,ipae,iwa,iwd)
                call prodel_2(1,wld_1,0,ipae,iwad,nxod_1)
                call prodel_2(1,wld_2,0,ipae,iwad,nxod_2)

                !call prodel(1,wld,0,ipae,iwad)
              end do
            end if
          end do
          exit
        end if
      end do

      do lr0=lrm+1,norb_dz
        if ((lrm == lrds) .and. (lr0 == lrd)) then
          logic_lij = .true.
          !wld = wld+vdint(lrm,lr0)
          wld_1 = -One
          wld_2 = Two
          do ipae_=1,25
            ipae = ipae_ ! ipae is in global module, is this necessary?
            if (nu_ae(ipae) == 0) cycle
            iwdownv = iw_downwei(jpad,ipae)
            do iwa=0,iwdownv-1
              iwad = iwalk_ad(jpad,ipae,iwa,iwd)
              call prodel_2(1,wld_1,0,ipae,iwad,nxod_1)
              call prodel_2(1,wld_2,0,ipae,iwad,nxod_2)

              !call prodel(1,wld,0,ipae,iwad)
            end do
            if (jb_sys > 0) then
              iwdownv = iw_downwei(jpad1,ipae)
              do iwa=0,iwdownv-1
                iwad = iwalk_ad(jpad1,ipae,iwa,iwd)
                call prodel_2(1,wld_1,0,ipae,iwad,nxod_1)
                call prodel_2(1,wld_2,0,ipae,iwad,nxod_2)

                !call prodel(1,wld,0,ipae,iwad)
              end do
            end if
          end do
          exit
        end if
      end do

      !wls = wld
      !do lr=lrm+1,norb_dz
      !  wls = wls+vdint(lrm,lr)
      !end do
      !do lr0=1,lrm-1
      !  wls = wls+vdint(lr0,lrm)
      !end do

      if (.not. logic_lij) then
        wt0_1 = -Two
        wt0_2 = Four
        do ipae_=1,25
          ipae = ipae_ ! ipae is in global module, is this necessary?
          if (nu_ae(ipae) == 0) cycle
          iwdownv = iw_downwei(jpad,ipae)
          do iwa=0,iwdownv-1
            iwad = iwalk_ad(jpad,ipae,iwa,iwd)
            call prodel_2(1,wt0_1,0,ipae,iwad,nxod_1)
            call prodel_2(1,wt0_2,0,ipae,iwad,nxod_2)

            !call prodel(1,wld,0,ipae,iwad)
          end do
          if (jb_sys > 0) then
            iwdownv = iw_downwei(jpad1,ipae)
            do iwa=0,iwdownv-1
              iwad = iwalk_ad(jpad1,ipae,iwa,iwd)
              call prodel_2(1,wt0_1,0,ipae,iwad,nxod_1)
              call prodel_2(1,wt0_2,0,ipae,iwad,nxod_2)

              !call prodel(1,wld,0,ipae,iwad)
            end do
          end if
          ! ....s_520.
          iwdownv = iw_downwei(jpas,ipae)
          do iwa=0,iwdownv-1
            iwad = iwalk_ad(jpas,ipae,iwa,iws)
            call prodel_2(1,wt0_1,0,ipae,iwad,nxod_1)
            call prodel_2(1,wt0_2,0,ipae,iwad,nxod_2)

            !call prodel(1,wls,0,ipae,iwad)
          end do
        end do
      end if
    end do
  end do

end do

! ........520.
do lr0=norb_frz+1,norb_dz-1
  mr0 = Mul(lsm_inn(lr0),ns_sm)
  do lr=lr0+1,norb_dz
    mr = Mul(mr0,lsm_inn(lr))

    jpat = 9+mr
    jpas = 17+mr
    jpat1 = jpat+24
    iws = just(lr0,lr)
    iwt = iws
    iws1 = just(lr,lr0)

    do lrd=2,norb_dz
      do lrds=1,lrd-1

        logic_lij = .false.
        call trans_ijkl_intpos(lrd,lrds,lrd,lrds,nxo)
        nxos_1 = nxo
        call trans_ijkl_intpos(lrd,lrd,lrds,lrds,nxo)
        nxos_2 = nxo
        if ((lr0 == lrds) .and. (lr == lrd)) then
          logic_lij = .true.
          if (jb_sys == 0) then
            !wls = wt0+Three*(voint(lr,lr0)-vdint(lr,lr0))
            !wlt = wt0+voint(lr,lr0)-Three*vdint(lr,lr0)
            wls_1 = One
            wls_2 = One
            wlt_1 = -One
            wlt_2 = One
          end if
          ! ..3.3  2*vo(lr0,lr)-4*vmd(lr0,lr)  w0=-2  w1=0
          ! ..2.1    vo(lr0,lr)+  vmd(lr0,lr)  w0=-1/2  w1=-3/2
          ! ..3.3  2*vo(lr0,lr)-4*vmd(lr0,lr)  w0=-2  w1=0
          ! ..2.2  - vo(lr0,lr)+  vmd(lr0,lr)  w0=-1/2  w1=1/2
          if (jb_sys > 0) then
            db = jb_sys
            w1 = -(db+3)/(Two*db+2)
            !wls=wt0+(OneHalf-w1)*voint(lr,lr0)-Three*vdint(lr,lr0)
            wls_1 = -Half-w1
            wls_2 = One
            !wlt=wt0+voint(lr,lr0)-Three*vdint(lr,lr0)
            wlt_1 = -One
            wlt_2 = One
            w1 = -(db-1)/(Two*db+2)
            !wls1=wt0+(OneHalf-w1)*voint(lr,lr0)-Three*vdint(lr,lr0)
            wls1_1 = -Half-w1
            wls1_2 = One
            !   ..3.3  2*vo(lr0,lr)-4*vmd(lr0,lr)  w0=-2  w1=0
            !   ..1.2  (-1/2-w1)*vo(lr0,lr)+vmd(lr0,lr)
            ! w0=-1/2    w1=-(db-1)/(2*db+2)
          end if
          do ipae_=1,25
            ipae = ipae_ ! ipae is in global module, is this necessary?
            if (nu_ae(ipae) == 0) cycle
            iwdownv = iw_downwei(jpat,ipae)
            do iwa=0,iwdownv-1
              iwad = iwalk_ad(jpat,ipae,iwa,iwt)
              call prodel_2(1,wlt_1,0,ipae,iwad,nxos_1)
              call prodel_2(1,wlt_2,0,ipae,iwad,nxos_2)
              !call prodel(1,wlt,0,ipae,iwad)
            end do
            iwdownv = iw_downwei(jpas,ipae)
            do iwa=0,iwdownv-1
              iwad = iwalk_ad(jpas,ipae,iwa,iws)
              call prodel_2(1,wls_1,0,ipae,iwad,nxos_1)
              call prodel_2(1,wls_2,0,ipae,iwad,nxos_2)
              !call prodel(1,wls,0,ipae,iwad)
            end do
            if (jb_sys > 0) then
              iwdownv = iw_downwei(jpas,ipae)
              do iwa=0,iwdownv-1
                iwad = iwalk_ad(jpas,ipae,iwa,iws1)     ! s 1-2
                call prodel_2(1,wls1_1,0,ipae,iwad,nxos_1)
                call prodel_2(1,wls1_2,0,ipae,iwad,nxos_2)
                !call prodel(1,wls1,0,ipae,iwad)
              end do
            end if
            if (jb_sys > 1) then
              iwdownv = iw_downwei(jpat1,ipae)
              do iwa=0,iwdownv-1
                iwad = iwalk_ad(jpat1,ipae,iwa,iwt)     !t 1-1
                call prodel_2(1,wlt_1,0,ipae,iwad,nxos_1)
                call prodel_2(1,wlt_2,0,ipae,iwad,nxos_2)
                !call prodel(1,wlt,0,ipae,iwad)
              end do
            end if
          end do
          cycle
        end if

        do lrg=1,lr0-1
          if ((lrg == lrds) .and. (lr0 == lrd)) then
            logic_lij = .true.
            wls_1 = -One
            wls_2 = Two
            wlt_1 = -One
            wlt_2 = Two
            if (jb_sys > 0) then
              wls1_1 = -One
              wls1_2 = Two
            end if
            do ipae_=1,25
              ipae = ipae_ ! ipae is in global module, is this necessary?
              if (nu_ae(ipae) == 0) cycle
              iwdownv = iw_downwei(jpat,ipae)
              do iwa=0,iwdownv-1
                iwad = iwalk_ad(jpat,ipae,iwa,iwt)
                call prodel_2(1,wlt_1,0,ipae,iwad,nxos_1)
                call prodel_2(1,wlt_2,0,ipae,iwad,nxos_2)
                !call prodel(1,wlt,0,ipae,iwad)
              end do
              iwdownv = iw_downwei(jpas,ipae)
              do iwa=0,iwdownv-1
                iwad = iwalk_ad(jpas,ipae,iwa,iws)
                call prodel_2(1,wls_1,0,ipae,iwad,nxos_1)
                call prodel_2(1,wls_2,0,ipae,iwad,nxos_2)
                !call prodel(1,wls,0,ipae,iwad)
              end do
              if (jb_sys > 0) then
                iwdownv = iw_downwei(jpas,ipae)
                do iwa=0,iwdownv-1
                  iwad = iwalk_ad(jpas,ipae,iwa,iws1)     ! s 1-2
                  call prodel_2(1,wls1_1,0,ipae,iwad,nxos_1)
                  call prodel_2(1,wls1_2,0,ipae,iwad,nxos_2)
                  !call prodel(1,wls1,0,ipae,iwad)
                end do
              end if
              if (jb_sys > 1) then
                iwdownv = iw_downwei(jpat1,ipae)
                do iwa=0,iwdownv-1
                  iwad = iwalk_ad(jpat1,ipae,iwa,iwt)     !t 1-1
                  call prodel_2(1,wlt_1,0,ipae,iwad,nxos_1)
                  call prodel_2(1,wlt_2,0,ipae,iwad,nxos_2)
                  !call prodel(1,wlt,0,ipae,iwad)
                end do
              end if
            end do
            exit
          end if

          if ((lrg == lrds) .and. (lr == lrd)) then
            logic_lij = .true.
            wls_1 = -One
            wls_2 = Two
            wlt_1 = -One
            wlt_2 = Two
            if (jb_sys > 0) then
              wls1_1 = -One
              wls1_2 = Two
            end if
            do ipae_=1,25
              ipae = ipae_ ! ipae is in global module, is this necessary?
              if (nu_ae(ipae) == 0) cycle
              iwdownv = iw_downwei(jpat,ipae)
              do iwa=0,iwdownv-1
                iwad = iwalk_ad(jpat,ipae,iwa,iwt)
                call prodel_2(1,wlt_1,0,ipae,iwad,nxos_1)
                call prodel_2(1,wlt_2,0,ipae,iwad,nxos_2)
                !call prodel(1,wlt,0,ipae,iwad)
              end do
              iwdownv = iw_downwei(jpas,ipae)
              do iwa=0,iwdownv-1
                iwad = iwalk_ad(jpas,ipae,iwa,iws)
                call prodel_2(1,wls_1,0,ipae,iwad,nxos_1)
                call prodel_2(1,wls_2,0,ipae,iwad,nxos_2)
                !call prodel(1,wls,0,ipae,iwad)
              end do
              if (jb_sys > 0) then
                iwdownv = iw_downwei(jpas,ipae)
                do iwa=0,iwdownv-1
                  iwad = iwalk_ad(jpas,ipae,iwa,iws1)     ! s 1-2
                  call prodel_2(1,wls1_1,0,ipae,iwad,nxos_1)
                  call prodel_2(1,wls1_2,0,ipae,iwad,nxos_2)
                  !call prodel(1,wls1,0,ipae,iwad)
                end do
              end if
              if (jb_sys > 1) then
                iwdownv = iw_downwei(jpat1,ipae)
                do iwa=0,iwdownv-1
                  iwad = iwalk_ad(jpat1,ipae,iwa,iwt)     !t 1-1
                  call prodel_2(1,wlt_1,0,ipae,iwad,nxos_1)
                  call prodel_2(1,wlt_2,0,ipae,iwad,nxos_2)
                  !call prodel(1,wlt,0,ipae,iwad)
                end do
              end if
            end do
            exit
          end if
        end do

        do lrg=lr0+1,lr-1
          if ((lr0 == lrds) .and. (lrg == lrd)) then
            logic_lij = .true.
            wls_1 = -One
            wls_2 = Two
            wlt_1 = -One
            wlt_2 = Two
            if (jb_sys > 0) then
              wls1_1 = -One
              wls1_2 = Two
            end if
            do ipae_=1,25
              ipae = ipae_ ! ipae is in global module, is this necessary?
              if (nu_ae(ipae) == 0) cycle
              iwdownv = iw_downwei(jpat,ipae)
              do iwa=0,iwdownv-1
                iwad = iwalk_ad(jpat,ipae,iwa,iwt)
                call prodel_2(1,wlt_1,0,ipae,iwad,nxos_1)
                call prodel_2(1,wlt_2,0,ipae,iwad,nxos_2)
                !call prodel(1,wlt,0,ipae,iwad)
              end do
              iwdownv = iw_downwei(jpas,ipae)
              do iwa=0,iwdownv-1
                iwad = iwalk_ad(jpas,ipae,iwa,iws)
                call prodel_2(1,wls_1,0,ipae,iwad,nxos_1)
                call prodel_2(1,wls_2,0,ipae,iwad,nxos_2)
                !call prodel(1,wls,0,ipae,iwad)
              end do
              if (jb_sys > 0) then
                iwdownv = iw_downwei(jpas,ipae)
                do iwa=0,iwdownv-1
                  iwad = iwalk_ad(jpas,ipae,iwa,iws1)     ! s 1-2
                  call prodel_2(1,wls1_1,0,ipae,iwad,nxos_1)
                  call prodel_2(1,wls1_2,0,ipae,iwad,nxos_2)
                  !call prodel(1,wls1,0,ipae,iwad)
                end do
              end if
              if (jb_sys > 1) then
                iwdownv = iw_downwei(jpat1,ipae)
                do iwa=0,iwdownv-1
                  iwad = iwalk_ad(jpat1,ipae,iwa,iwt)     !t 1-1
                  call prodel_2(1,wlt_1,0,ipae,iwad,nxos_1)
                  call prodel_2(1,wlt_2,0,ipae,iwad,nxos_2)
                  !call prodel(1,wlt,0,ipae,iwad)
                end do
              end if
            end do
            exit
          end if

          if ((lrg == lrds) .and. (lr == lrd)) then
            logic_lij = .true.
            wls_1 = -One
            wls_2 = Two
            wlt_1 = -One
            wlt_2 = Two
            if (jb_sys > 0) then
              wls1_1 = -One
              wls1_2 = Two
            end if
            do ipae_=1,25
              ipae = ipae_ ! ipae is in global module, is this necessary?
              if (nu_ae(ipae) == 0) cycle
              iwdownv = iw_downwei(jpat,ipae)
              do iwa=0,iwdownv-1
                iwad = iwalk_ad(jpat,ipae,iwa,iwt)
                call prodel_2(1,wlt_1,0,ipae,iwad,nxos_1)
                call prodel_2(1,wlt_2,0,ipae,iwad,nxos_2)
                !call prodel(1,wlt,0,ipae,iwad)
              end do
              iwdownv = iw_downwei(jpas,ipae)
              do iwa=0,iwdownv-1
                iwad = iwalk_ad(jpas,ipae,iwa,iws)
                call prodel_2(1,wls_1,0,ipae,iwad,nxos_1)
                call prodel_2(1,wls_2,0,ipae,iwad,nxos_2)
                !call prodel(1,wls,0,ipae,iwad)
              end do
              if (jb_sys > 0) then
                iwdownv = iw_downwei(jpas,ipae)
                do iwa=0,iwdownv-1
                  iwad = iwalk_ad(jpas,ipae,iwa,iws1)     ! s 1-2
                  call prodel_2(1,wls1_1,0,ipae,iwad,nxos_1)
                  call prodel_2(1,wls1_2,0,ipae,iwad,nxos_2)
                  !call prodel(1,wls1,0,ipae,iwad)
                end do
              end if
              if (jb_sys > 1) then
                iwdownv = iw_downwei(jpat1,ipae)
                do iwa=0,iwdownv-1
                  iwad = iwalk_ad(jpat1,ipae,iwa,iwt)     !t 1-1
                  call prodel_2(1,wlt_1,0,ipae,iwad,nxos_1)
                  call prodel_2(1,wlt_2,0,ipae,iwad,nxos_2)
                  !call prodel(1,wlt,0,ipae,iwad)
                end do
              end if
            end do
            exit
          end if
        end do

        do lrg=lr+1,norb_dz
          if ((lr == lrds) .and. (lrg == lrd)) then
            logic_lij = .true.
            wls_1 = -One
            wls_2 = Two
            wlt_1 = -One
            wlt_2 = Two
            if (jb_sys > 0) then
              wls1_1 = -One
              wls1_2 = Two
            end if
            do ipae_=1,25
              ipae = ipae_ ! ipae is in global module, is this necessary?
              if (nu_ae(ipae) == 0) cycle
              iwdownv = iw_downwei(jpat,ipae)
              do iwa=0,iwdownv-1
                iwad = iwalk_ad(jpat,ipae,iwa,iwt)
                call prodel_2(1,wlt_1,0,ipae,iwad,nxos_1)
                call prodel_2(1,wlt_2,0,ipae,iwad,nxos_2)
                !call prodel(1,wlt,0,ipae,iwad)
              end do
              iwdownv = iw_downwei(jpas,ipae)
              do iwa=0,iwdownv-1
                iwad = iwalk_ad(jpas,ipae,iwa,iws)
                call prodel_2(1,wls_1,0,ipae,iwad,nxos_1)
                call prodel_2(1,wls_2,0,ipae,iwad,nxos_2)
                !call prodel(1,wls,0,ipae,iwad)
              end do
              if (jb_sys > 0) then
                iwdownv = iw_downwei(jpas,ipae)
                do iwa=0,iwdownv-1
                  iwad = iwalk_ad(jpas,ipae,iwa,iws1)     ! s 1-2
                  call prodel_2(1,wls1_1,0,ipae,iwad,nxos_1)
                  call prodel_2(1,wls1_2,0,ipae,iwad,nxos_2)
                  !call prodel(1,wls1,0,ipae,iwad)
                end do
              end if
              if (jb_sys > 1) then
                iwdownv = iw_downwei(jpat1,ipae)
                do iwa=0,iwdownv-1
                  iwad = iwalk_ad(jpat1,ipae,iwa,iwt)     !t 1-1
                  call prodel_2(1,wlt_1,0,ipae,iwad,nxos_1)
                  call prodel_2(1,wlt_2,0,ipae,iwad,nxos_2)
                  !call prodel(1,wlt,0,ipae,iwad)
                end do
              end if
            end do
            exit
          end if

          if ((lr0 == lrds) .and. (lrg == lrd)) then
            logic_lij = .true.
            wls_1 = -One
            wls_2 = Two
            wlt_1 = -One
            wlt_2 = Two
            if (jb_sys > 0) then
              wls1_1 = -One
              wls1_2 = Two
            end if
            do ipae_=1,25
              ipae = ipae_ ! ipae is in global module, is this necessary?
              if (nu_ae(ipae) == 0) cycle
              iwdownv = iw_downwei(jpat,ipae)
              do iwa=0,iwdownv-1
                iwad = iwalk_ad(jpat,ipae,iwa,iwt)
                call prodel_2(1,wlt_1,0,ipae,iwad,nxos_1)
                call prodel_2(1,wlt_2,0,ipae,iwad,nxos_2)
                !call prodel(1,wlt,0,ipae,iwad)
              end do
              iwdownv = iw_downwei(jpas,ipae)
              do iwa=0,iwdownv-1
                iwad = iwalk_ad(jpas,ipae,iwa,iws)
                call prodel_2(1,wls_1,0,ipae,iwad,nxos_1)
                call prodel_2(1,wls_2,0,ipae,iwad,nxos_2)
                !call prodel(1,wls,0,ipae,iwad)
              end do
              if (jb_sys > 0) then
                iwdownv = iw_downwei(jpas,ipae)
                do iwa=0,iwdownv-1
                  iwad = iwalk_ad(jpas,ipae,iwa,iws1)     ! s 1-2
                  call prodel_2(1,wls1_1,0,ipae,iwad,nxos_1)
                  call prodel_2(1,wls1_2,0,ipae,iwad,nxos_2)
                  !call prodel(1,wls1,0,ipae,iwad)
                end do
              end if
              if (jb_sys > 1) then
                iwdownv = iw_downwei(jpat1,ipae)
                do iwa=0,iwdownv-1
                  iwad = iwalk_ad(jpat1,ipae,iwa,iwt)     !t 1-1
                  call prodel_2(1,wlt_1,0,ipae,iwad,nxos_1)
                  call prodel_2(1,wlt_2,0,ipae,iwad,nxos_2)
                  !call prodel(1,wlt,0,ipae,iwad)
                end do
              end if
            end do
            exit
          end if
        end do

        if (.not. logic_lij) then
          if (jb_sys == 0) then
            wls_1 = -Two
            wls_2 = Four
            wlt_1 = -Two
            wlt_2 = Four
          end if

          if (jb_sys > 0) then
            wls_1 = -Two
            wls_2 = Four
            wlt_1 = -Two
            wlt_2 = Four
            wls1_1 = -Two
            wls1_2 = Four
          end if

          do ipae_=1,25
            ipae = ipae_ ! ipae is in global module, is this necessary?
            if (nu_ae(ipae) == 0) cycle
            iwdownv = iw_downwei(jpat,ipae)
            do iwa=0,iwdownv-1
              iwad = iwalk_ad(jpat,ipae,iwa,iwt)
              call prodel_2(1,wlt_1,0,ipae,iwad,nxos_1)
              call prodel_2(1,wlt_2,0,ipae,iwad,nxos_2)
              !call prodel(1,wlt,0,ipae,iwad)
            end do
            iwdownv = iw_downwei(jpas,ipae)
            do iwa=0,iwdownv-1
              iwad = iwalk_ad(jpas,ipae,iwa,iws)
              call prodel_2(1,wls_1,0,ipae,iwad,nxos_1)
              call prodel_2(1,wls_2,0,ipae,iwad,nxos_2)
              !call prodel(1,wls,0,ipae,iwad)
            end do
            if (jb_sys > 0) then
              iwdownv = iw_downwei(jpas,ipae)
              do iwa=0,iwdownv-1
                iwad = iwalk_ad(jpas,ipae,iwa,iws1)     ! s 1-2
                call prodel_2(1,wls1_1,0,ipae,iwad,nxos_1)
                call prodel_2(1,wls1_2,0,ipae,iwad,nxos_2)
                !call prodel(1,wls1,0,ipae,iwad)
              end do
            end if
            if (jb_sys > 1) then
              iwdownv = iw_downwei(jpat1,ipae)
              do iwa=0,iwdownv-1
                iwad = iwalk_ad(jpat1,ipae,iwa,iwt)     !t 1-1
                call prodel_2(1,wlt_1,0,ipae,iwad,nxos_1)
                call prodel_2(1,wlt_2,0,ipae,iwad,nxos_2)
                !call prodel(1,wlt,0,ipae,iwad)
              end do
            end if
          end do

        end if
      end do
    end do
  end do
end do
! ------------- end of .......h_delm --------------

end subroutine diagonal_dbl_g
