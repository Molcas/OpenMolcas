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

!this subroutine prodel_2 does the dm2 part, which corresponds to vint_c

subroutine prodel_2(idb,wl,mg1,mg2,mg3,mg6)

use gugaci_global, only: ihy, ipae, iseg_downwei, iw_downwei, iy, jpad, jpad_upwei, jphy, mxnode, nu_ad, vector1, vector2
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: idb, mg1, mg2, mg3, mg6
real(kind=wp), intent(in) :: wl
integer(kind=iwp) :: ii, in_, isegdownwei, iw, iwa, iwa0, iwad, iwd, iwe, iwupwei, jdbl, jp, jph, jw, jwd, jwnu, jwu, lwnu, mm, mpe
integer(kind=iwp), external :: iwalk_ad

!ndr = 88
!ndr = 6
select case (idb)
  case default ! (1)
    ! in dbl_space
    ipae = mg2
    iwad = mg3
    isegdownwei = iseg_downwei(ipae)
    do mm=iwad+1,iwad+isegdownwei
      !vector1(mm) = vector1(mm)+wl
      vector2(mg6) = vector2(mg6)+vector1(mm)*wl*vector1(mm)
      !if (mg6 == 45) write(nf2,'(i8,2i4,4f18.10)') mg6,mm,mm,vector2(mg6),vector1(mm),wl,vector1(mm)

      !if (mg6 == ndr) then
      !  write(nf2,'(a9,3i6,3f20.14)') ' in dbl_ ',mg6,mm,mm,wl,vector1(mm),vector2(mg6)
      !  write(u6,'(a8,3i6,2f20.14)') ' in dbl _',mg1,mg2,mg3,wl,vector1(mm)
      !end if
    end do

  case (2)
    ! in ext_space
    ipae = mg2
    iwe = mg3
    do jdbl=1,mxnode
      if (nu_ad(jdbl) == 0) cycle
      iw = iw_downwei(jdbl,ipae)
      iwupwei = jpad_upwei(jdbl)
      do iwa=0,iw-1
        do iwd=0,iwupwei-1
          mm = iwalk_ad(jdbl,ipae,iwa,iwd)+iwe
          !vector1(mm)=vector1(mm)+wl
          vector2(mg6) = vector2(mg6)+vector1(mm)*wl*vector1(mm)
          !write(nf2,'(i8,2i4,4f18.10)') mg6,mm,mm,vector2(mg6),vector1(mm),wl,vector1(mm)

          !if (mg6 == 2926) then
          !  write(nf2,'(a9,3i6,3f20.14)') ' in ext_ ',mg6,mm,mm,wl,vector1(mm),vector2(mg6)
          !  write(u6,'(a8,3i6,2f20.14)') ' in ext _',mg1,mg2,mg3,wl,vector1(mm)
          !end if
        end do
      end do
    end do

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
    do jwu=jph+1,jph+in_
      iwa = jw+ihy(jwu)-1
      do jwd=1,lwnu
        iwa = iwa+1
        do iwd=0,iwupwei-1
          iwad = iwalk_ad(jpad,ipae,iwa,iwd)
          do iwe=1,isegdownwei
            mm = iwe+iwad
            !vector1(mm) = vector1(mm)+wl
            vector2(mg6) = vector2(mg6)+vector1(mm)*wl*vector1(mm)
            !if (mg6 == 231)  write(nf2,'(i4,3f18.10)') mm,wl,vector1(mm),vector2(mg6)
            !write(nf2,'(a3,i4)') 'act',mm

            !write(nf2,'(i8,2i4,4f18.10)') mg6,mm,mm,vector2(mg6),vector1(mm),wl,vector1(mm)

            !if (mg6 == ndr) then
            !  write(nf2,'(a9,3i6,3f20.14)') ' in act_ ',mg6,mm,mm,wl,vector1(mm),vector2(mg6)
            !  write(u6,'(a8,3i6,2f20.14)') ' in act _',mg1,mg2,mg3,wl,vector1(mm)
            !end if
          end do
        end do
      end do
    end do

  case (4)
    ! between dbl and act
    mpe = mg1
    iwd = mg2
    iwa = mg3-1
    isegdownwei = iseg_downwei(ipae)   ! between dbl and act
    jwnu = iy(1,mpe)
    do ii=1,jwnu
      iwa = iwa+1
      iwad = iwalk_ad(jpad,ipae,iwa,iwd)
      do iwe=1,isegdownwei
        mm = iwe+iwad                  ! iwl=iwalk_ad
        !vector1(mm) = vector1(mm)+wl
        vector2(mg6) = vector2(mg6)+vector1(mm)*wl*vector1(mm)
        !if (mg6 == 91) write(nf2,'(i8,i4,3f18.10)') mg6,mm,vector2(mg6),wl,vector1(mm)
        !write(nf2,'(a7,i4)') 'dbl_act',mm

        !if (mg6 == 3) write(nf2,'(i4,2f18.10)') mm,wl,vector1(mm)
        !if (mg6 == ndr) then
        !  write(nf2,'(a9,3i6,3f20.14)') ' dbl_act ',mg6,mm,mm,wl,vector1(mm),vector2(mg6)
        !  write(u6,'(a8,3i6,2f20.14)') ' dbl_act ',mg1,mg2,mg3,wl,vector1(mm)
        !end if
      end do
    end do

  case (5)
    ! between act and ext
    jp = mg1
    iwa0 = mg2
    iwe = mg3
    iwupwei = jpad_upwei(jpad)
    jph = jphy(jp)
    in_ = ihy(jph)
    do jwu=jph+1,jph+in_
      iwa = iwa0+ihy(jwu)
      do iwd=0,iwupwei-1
        iwad = iwalk_ad(jpad,ipae,iwa,iwd)
        mm = iwe+iwad
        !vector1(mm) = vector1(mm)+wl
        vector2(mg6) = vector2(mg6)+vector1(mm)*wl*vector1(mm)
        !write(nf2,*) 'ae',mm,wl,vector1(mm)
        !write(nf2,'(i8,2i4,4f18.10)') mg6,mm,mm,vector2(mg6),vector1(mm),wl,vector1(mm)

        !if (mg6 == ndr) then
        !  write(nf2,'(a9,3i6,3f20.14)') ' act_ext ',mg6,mm,mm,wl,vector1(mm),vector2(mg6)
        !  write(u6,'(a8,3i6,2f20.14)') ' act_ext ',mg1,mg2,mg3,wl,vector1(mm)
        !end if
      end do
    end do

  case (6)
    ! between dbl and ext
    iwd = mg1
    iwa = mg2
    iwe = mg3
    iwad = iwalk_ad(jpad,ipae,iwa,iwd)   ! between dbl,act and ext
    mm = iwe+iwad
    !vector1(mm) = vector1(mm)+wl
    vector2(mg6) = vector2(mg6)+vector1(mm)*wl*vector1(mm)
    !write(nf2,'(i8,2i4,4f18.10)') mg6,mm,mm,vector2(mg6),vector1(mm),wl,vector1(mm)

    !if (mg6 == ndr) then
    !  write(nf2,'(a9,3i6,3f20.14)') ' dbl_ext ',mg6,mm,mm,wl,vector1(mm),vector2(mg6)
    !  write(u6,'(a8,3i6,2f20.14)') ' dbl_ext ',mg1,mg2,mg3,wl,vector1(mm)
    !end if
end select

end subroutine prodel_2
