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

subroutine prodab_h(idb,mg1,mg2,mg3,mg4,mg5,wl,jpr)
!***********************************************************************
! whole inner space loops - h*c
! 26 feb 2007 - revised by suo bing for multi-root calculation

use gugaci_global, only: ihy, indx, ipae, ipael, iseg_downwei, iw_downwei, iy, jpad, jpad_upwei, jpadl, jphy, loputmp, mcroot, &
                         nu_ae, vector1, vector2
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: idb, mg1, mg2, mg3, mg4, mg5, jpr
real(kind=wp), intent(in) :: wl
integer(kind=iwp) :: ii, in_, ipae_, ipaeend, irot, irtidx, isegdownwei, iwa, iwadl, iwadr, iwal, iwar, iwd, iwdl, iwdown, iwdr, &
                     iwe, iwl, iwr, iwupwei, jpe, jph, jpl, jpy, jwd, jwnu, jwu, lp, lwnu, m, mm, mp, nn
integer(kind=iwp), allocatable :: lopu(:,:)
integer(kind=iwp), external :: iwalk_ad

!write(u6,*) 'prodab_02 ',mcroot,indx(1),iw_downwei(jpad,ipae)
select case (idb)
  case default ! (1)
    ! in dbl_space
    jpad = mg2
    iwdl = mg3
    iwdr = mg4
    ipaeend = 25
    do ipae_=1,ipaeend
      ipae = ipae_ ! ipae is in global module, is this necessary?
      if (nu_ae(ipae) == 0) cycle
      iwdown = iw_downwei(jpad,ipae)
      if (iwdown == 0) cycle
      lwnu = iseg_downwei(ipae)
      do iwa=0,iwdown-1
        iwadl = iwalk_ad(jpad,ipae,iwa,iwdl)
        iwadr = iwalk_ad(jpad,ipae,iwa,iwdr)
        do irot=1,mcroot
          irtidx = indx(irot)
          mm = iwadl+irtidx
          nn = iwadr+irtidx
          do m=1,lwnu
            mm = mm+1
            nn = nn+1
            !if ((mm > nci_dim) .or. (nn > nci_dim)) write(u6,*) jpad,ipae,iw_downwei(jpad,ipae),iseg_downwei(ipae), &
            !                                                    jpad_upwei(jpad),iw_sta(jpad,ipae),iwadl,iwadr
            vector2(mm) = vector2(mm)+vector1(nn)*wl
            vector2(nn) = vector2(nn)+vector1(mm)*wl
          end do
        end do
      end do
    end do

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
            do irot=1,mcroot
              irtidx = indx(irot)
              mm = iwadl+irtidx
              nn = iwadr+irtidx
              do iwe=1,isegdownwei
                mm = mm+1
                nn = nn+1
                vector2(mm) = vector2(mm)+vector1(nn)*wl
                vector2(nn) = vector2(nn)+vector1(mm)*wl
              end do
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
        iwadl = iwalk_ad(jpadl,ipael,iwal,iwdl)
        iwadr = iwalk_ad(jpad,ipae,iwar,iwdr)
        do irot=1,mcroot
          irtidx = indx(irot)
          mm = iwadl+irtidx
          nn = iwadr+irtidx
          do iwe=1,isegdownwei
            mm = mm+1             ! iwl=iwalk_ad
            nn = nn+1             ! iwl=iwalk_ad
            vector2(mm) = vector2(mm)+vector1(nn)*wl
            vector2(nn) = vector2(nn)+vector1(mm)*wl
          end do
        end do
      end do
    end do
    call mma_deallocate(lopu)
end select

end subroutine prodab_h
