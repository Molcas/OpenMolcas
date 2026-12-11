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

subroutine lp9_drlbl_sum_calcuvalue_wyb(lri,lrp,lrq,isma,nv)

use gugaci_global, only: ibsm_ext, intind_iaqq, nlsm_ext, norb_ext, norb_inn, value_lpext, viasum_0, viasum_1, vint_ci, w0_sdplp, &
                         w0_sdplp25, w0g25, w1_sdplp25
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri, lrp, lrq, isma
integer(kind=iwp), intent(out) :: nv
integer(kind=iwp) :: ia, ia0, idorbint_p, idorbint_q, ilpvalue, intpos, intposbase, ira, m_ia, next_sta
real(kind=wp), allocatable :: vint_0(:,:), vint_1(:,:)

call mma_allocate(vint_0,norb_inn,norb_ext,label='vint_0')
call mma_allocate(vint_1,norb_inn,norb_ext,label='vint_1')
vint_0(1:norb_inn,1:norb_ext) = viasum_0(1:norb_inn,1:norb_ext)
vint_1(1:norb_inn,1:norb_ext) = viasum_1(1:norb_inn,1:norb_ext)

next_sta = ibsm_ext(isma)-1
ia0 = (lri-1)*norb_ext
idorbint_q = lrq*2-2
do m_ia=1,nlsm_ext(isma)
  ira = m_ia+next_sta
  ia = ia0+ira
  intposbase = intind_iaqq(ia)
  if (lrp /= 0) then
    idorbint_p = lrp*2-2
    intpos = intposbase+idorbint_p
    vint_0(lri,ira) = vint_0(lri,ira)-vint_ci(intpos)
    vint_1(lri,ira) = vint_1(lri,ira)-vint_ci(intpos+1)
  end if
  if (lrq /= 0) then
    idorbint_q = lrq*2-2
    intpos = intposbase+idorbint_q
    vint_0(lri,ira) = vint_0(lri,ira)-vint_ci(intpos)
    vint_1(lri,ira) = vint_1(lri,ira)-vint_ci(intpos+1)
  end if
end do

next_sta = ibsm_ext(isma)-1
w0_sdplp25 = w0_sdplp*w0g25
w1_sdplp25 = -Two*w0_sdplp*w0g25

ilpvalue = 0
do m_ia=1,nlsm_ext(isma)
  ilpvalue = ilpvalue+1
  ira = m_ia+next_sta
  value_lpext(ilpvalue) = w0_sdplp25*vint_0(lri,ira)+w1_sdplp25*vint_1(lri,ira)
end do
nv = ilpvalue
call mma_deallocate(vint_0)
call mma_deallocate(vint_1)

end subroutine lp9_drlbl_sum_calcuvalue_wyb
