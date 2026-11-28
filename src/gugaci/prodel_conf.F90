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

! idb=1  in dbl_space      ity_up=0-5             jd_type,jd_im,iwd
! idb=2  in ext_space      ity_down=0-3           je_type,je_im,iwe
! idb=3  in act_space      ity_up=0-5,itdown=0,3  jp,     mpe,  iwa

subroutine prodel_conf(idb,mg1,mg2,mg3,lr01,lr02,jpty)

use gugaci_global, only: ihy, ipae, iseg_downwei, iw_downwei, iy, jpad, jpad_upwei, jphy, mxnode, ndr, norb_all, nu_ad, nwalk
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: idb, mg1, mg2, mg3, lr01, lr02, jpty
integer(kind=iwp) :: in_, isegdownwei, iw, iwa, iwad, iwd, iwe, iwupwei, jdbl, jp, jph, jw, jwd, jwu, lr1, lr2, lwnu, mm, mpe
integer(kind=iwp), external :: iwalk_ad

select case (idb)
  case default ! (1)
    ! in dbl_space
    ! jpty=  1,  2,  3,  4,  5,  6,  7
    !        v   d   t   s  dd  tt  ss
    ipae = mg2
    iwad = mg3
    lr1 = norb_all-lr01+1
    lr2 = norb_all-lr02+1
    isegdownwei = iseg_downwei(ipae)
    do mm=iwad+1,iwad+isegdownwei
      if (mm == ndr) then
        select case (jpty)
          case default ! (1)
          case (2)
            nwalk(lr1) = 2
          case (3)
            nwalk(lr1) = 2
            nwalk(lr2) = 2
          case (4)
            nwalk(lr1) = 2
            nwalk(lr2) = 1
            if (lr02 == 0) nwalk(lr1) = 0
            if (lr01 == 0) nwalk(lr2) = 0
          case (5)
            nwalk(lr1) = 1
          case (6)
            nwalk(lr1) = 1
            nwalk(lr2) = 1
          case (7)
            nwalk(lr1) = 1
            nwalk(lr2) = 2
        end select
        exit
      end if
    end do

  case (2)
    ! in ext_space
    ! jpty=  1,  2,  3,  4
    !        v   d   t   s
    ipae = mg2
    iwe = mg3
    lr1 = lr01
    lr2 = lr02
    outer1: do jdbl=1,mxnode
      if (nu_ad(jdbl) == 0) cycle
      iw = iw_downwei(jdbl,ipae)
      iwupwei = jpad_upwei(jdbl)
      do iwa=0,iw-1
        do iwd=0,iwupwei-1
          mm = iwalk_ad(jdbl,ipae,iwa,iwd)+iwe
          if (mm == ndr) then
            select case (jpty)
              case default ! (1)
              case (2)
                nwalk(lr1) = 1
              case (3)
                nwalk(lr1) = 1
                nwalk(lr2) = 1
              case (4)
                nwalk(lr1) = 2
                nwalk(lr2) = 1
                if (lr02 == 0) nwalk(lr1) = 3
            end select
            exit outer1
          end if
        end do
      end do
    end do outer1

  case (3)
    ! in act_space
    jp = mg1
    mpe = mg2
    jw = mg3
    iwupwei = jpad_upwei(jpad)
    isegdownwei = iseg_downwei(ipae)
    jph = jphy(jp)
    in_ = ihy(jph)
    lwnu = iy(1,mpe)
    lr1 = norb_all-lr01+1
    outer2: do jwu=jph+1,jph+in_
      iwa = jw+ihy(jwu)-1
      do jwd=1,lwnu
        iwa = iwa+1
        do iwd=0,iwupwei-1
          iwad = iwalk_ad(jpad,ipae,iwa,iwd)
          do iwe=1,isegdownwei
            mm = iwe+iwad
            if (mm == ndr) then
              nwalk(lr1) = jpty
              exit outer2
            end if
          end do
        end do
      end do
    end do outer2
end select

end subroutine prodel_conf
