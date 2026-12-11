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

subroutine ci_density_label_sm(iroot)

use Index_Functions, only: iTri
use gugaci_global, only: denm1, denm2, dm1tmp, LuCiDen, map_orb_order, max_root, ng_sm, nlsm_all, vector2
use Symmetry_Info, only: Mul
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, Two, Half
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: iroot
integer(kind=iwp) :: i, ic, idisk, ii, ij, ijm, im, j, jc, je, jj, jm, k, kk, kl, klm, km, l, lc, le, ll, lm, nc0, nc1
real(kind=wp) :: val
integer(kind=iwp), allocatable :: idisk_array(:), indx_m(:)

!=======================================================================
! transfer the ci density matrices (dm1 and dm2)
! based on the gamess save rule.
!vector1(1:ncount2) = Zero
!vector1(1:ncount2) = vector2(1:ncount2)
!vector2(1:ncount2) = Zero

denm1(:) = Zero
nc0 = 1
nc1 = 0
call mma_allocate(indx_m,ng_sm,label='indx_m')
do im=1,ng_sm
  if (nlsm_all(im) == 0) cycle
  do i=1,nlsm_all(im)
    do j=1,i
      ii = map_orb_order(i+nc1)
      jj = map_orb_order(j+nc1)
      ij = iTri(ii,jj)
      denm1(nc0) = dm1tmp(ij)
      nc0 = nc0+1
    end do
  end do
  indx_m(im) = nc1
  nc1 = nc1+nlsm_all(im)
end do
idisk = 0
call mma_allocate(idisk_array,max_root+1,label='idisk_array')
if (iroot == 1) then
  idisk_array(:) = 0
  call idafile(luciden,1,idisk_array,max_root+1,idisk)
  idisk_array(1) = idisk
else
  idisk = 0
  call idafile(luciden,2,idisk_array,max_root+1,idisk)
  idisk = idisk_array(iroot)
end if
call ddafile(luciden,1,denm1,nc0,idisk)

denm2(:) = Zero
! label 2-elc den matrix
! cycle on symmetry
do im=1,ng_sm
  if (nlsm_all(im) == 0) cycle
  do jm=1,im
    if (nlsm_all(jm) == 0) cycle
    ijm = Mul(im,jm)
    do km=1,im
      if (nlsm_all(km) == 0) cycle
      le = km
      if (km == im) le = jm
      do lm=1,le
        if (nlsm_all(lm) == 0) cycle
        klm = Mul(km,lm)
        if (ijm /= klm) cycle
        ! ityp 1 (ii|jj) 2 (ii|jj) 3 (ij|ij) 4 (ij|kl)

        ! cycle on mo index
        ! i>=j, k>=l, ij>=kl
        nc0 = 0
        do k=1,nlsm_all(km)
          kk = map_orb_order(k+indx_m(km))
          lc = nlsm_all(lm)
          if (km == lm) lc = k
          do l=1,lc
            ll = map_orb_order(l+indx_m(lm))
            kl = iTri(kk,ll)
            ic = 1
            if (im == km) ic = k
            do i=ic,nlsm_all(im)
              ii = map_orb_order(i+indx_m(im))
              jc = 1
              if ((im == km) .and. (i == k)) jc = l
              je = nlsm_all(jm)
              if (im == jm) je = i
              do j=jc,je
                jj = map_orb_order(j+indx_m(jm))
                nc0 = nc0+1
                ij = iTri(ii,jj)
                nc1 = iTri(ij,kl)

                val = vector2(nc1)*Half
                if ((ii /= jj) .and. (kk /= ll)) then
                  val = val*Half
                else if ((ii == jj) .and. (kk == ll) .and. (ii == kk)) then
                  val = val*Two
                end if
                denm2(nc0) = val
              end do
            end do
          end do
        end do
        call ddafile(luciden,1,denm2,nc0,idisk)
        ! end cycle on mo index
      end do
    end do
  end do
end do
call mma_deallocate(indx_m)

idisk_array(iroot+1) = idisk
idisk = 0
call idafile(luciden,1,idisk_array,max_root+1,idisk)
call mma_deallocate(idisk_array)

end subroutine ci_density_label_sm
