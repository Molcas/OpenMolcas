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
! Copyright (C) 2007, Bingbing Suo                                     *
!***********************************************************************

!  idb=1  in dbl_space          ity_up=0-5                 0,  jpad,iwdl,iwdr,
!  idb=2  in act_space          ity_up=0-5,itdown=0,3      jph,jpe, iwal,iwa
!  idb=3  between dbl and act   ity_up=0-5,itdown=0,3      jpe,iwdl,iwdr,

subroutine prodab_h0(idb,mg1,mg2,mg3,mg4,mg5,wl,jpr)
!***********************************************************************
! calculate h matrix elements which were contributed
! only by whole inner space loops and store them into
! vector2

use Index_Functions, only: iTri
use gugaci_global, only: ihy, ipae, ipael, iseg_downwei, iw_downwei, iy, jpad, jpad_upwei, jpadl, jphy, loputmp, vector2
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: idb, mg1, mg2, mg3, mg4, mg5, jpr
real(kind=wp), intent(in) :: wl
integer(kind=iwp) :: ii, in_, isegdownwei, iwa, iwadl, iwadr, iwal, iwar, iwd, iwdl, iwdown, iwdr, iwe, iwl, iwr, iwupwei, jpe, &
                     jph, jpl, jpy, jwd, jwnu, jwu, lp, lwnu, m, mm, mntmp, mp, nn
integer(kind=iwp), allocatable :: lopu(:,:)
integer(kind=iwp), external :: iwalk_ad

!write(u6,*) 'prodab_02 '

select case (idb)
  case default ! (1)
    ! in dbl_space
    !jpad = mg2
    iwdl = mg3
    iwdr = mg4
    ipae = 1
    jpad = 1
    mntmp = 0
    iwdown = iw_downwei(jpad,ipae)
    lwnu = iseg_downwei(ipae)
    do iwa=0,iwdown-1
      iwadl = iwalk_ad(jpad,ipae,iwa,iwdl)
      iwadr = iwalk_ad(jpad,ipae,iwa,iwdr)
      mm = iwadl
      nn = iwadr
      do m=1,lwnu
        mm = mm+1
        nn = nn+1
        mntmp = iTri(mm,nn)
        vector2(mntmp) = vector2(mntmp)+wl
        !if (mntmp == 2) write(u6,*) '  102',vector2(mntmp),wl
      end do
    end do
    !end do

  case (2)
    ! in act_space
    if (jpad /= jpadl) return
    jph = mg1
    jpl = mg2
    !iwal = mg3
    !iwar = mg4
    iwupwei = jpad_upwei(jpad)
    isegdownwei = iseg_downwei(ipae)
    jpy = jphy(jph)
    in_ = ihy(jpy)

    call mma_allocate(lopu,4,loputmp,label='lopu')
    call jl_ne_jr(mp,jpl,jpr,mg3,mg4,lopu)
    do lp=1,mp
      iwl = lopu(1,lp)-1
      iwr = lopu(2,lp)-1
      jpe = lopu(3,lp)
      lwnu = iy(1,jpe)
      do jwu=jpy+1,jpy+in_
        iwal = iwl+ihy(jwu)
        iwar = iwr+ihy(jwu)
        do jwd=1,lwnu
          iwal = iwal+1
          iwar = iwar+1
          do iwd=0,iwupwei-1
            iwadl = iwalk_ad(jpadl,ipael,iwal,iwd)
            iwadr = iwalk_ad(jpad,ipae,iwar,iwd)
            do iwe=1,isegdownwei
              mm = iwadl+iwe
              nn = iwadr+iwe
              mntmp = iTri(mm,nn)
              vector2(mntmp) = vector2(mntmp)+wl
              if (mntmp == 7) write(u6,*) '  202',vector2(mntmp),wl
            end do
          end do
        end do
      end do
    end do
    call mma_deallocate(lopu)

  case (3)
    ! between act and dbl
    jpl = mg1
    iwdl = mg2
    iwdr = mg3
    isegdownwei = iseg_downwei(ipae)

    call mma_allocate(lopu,4,loputmp,label='lopu')
    call jl_ne_jr(mp,jpl,jpr,mg4,mg5,lopu)
    do lp=1,mp
      iwal = lopu(1,lp)-1
      iwar = lopu(2,lp)-1
      jpe = lopu(3,lp)
      jwnu = iy(1,jpe)
      do ii=1,jwnu
        iwal = iwal+1
        iwar = iwar+1
        mm = iwalk_ad(jpadl,ipael,iwal,iwdl)
        nn = iwalk_ad(jpad,ipae,iwar,iwdr)
        do iwe=1,isegdownwei
          mm = mm+1             ! iwl=iwalk_ad
          nn = nn+1             ! iwl=iwalk_ad
          mntmp = iTri(mm,nn)
          vector2(mntmp) = vector2(mntmp)+wl
          !if (mntmp == 2) write(u6,*) '  302',vector2(mntmp),wl
        end do
      end do
    end do
    call mma_deallocate(lopu)
end select

end subroutine prodab_h0
