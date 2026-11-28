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

subroutine value_sort_ploop(mh,logic_ar,logic_w0,logic_w1)

use gugaci_global, only: lp_coe, lp_head, lp_lwei, lp_rwei, lpnew_coe, lpnew_head, lpnew_lwei, lpnew_rwei, mtype, norb_dz, &
                         norb_inn, nstaval, nvaltype, nvalue, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: mh
logical(kind=iwp), intent(in) :: logic_ar, logic_w0, logic_w1
integer(kind=iwp) :: lr, m, mnew, mty, n, nty
real(kind=wp) :: s_w0, s_w1, w0, w1
integer(kind=iwp), allocatable :: ntype(:)

call mma_allocate(ntype,nvaltype,label='nvaltype')
nvalue(1:nvaltype) = 0
ntype(1:mh) = 0
mtype = 0
if (.not. logic_w0) then
  do n=1,mh
    vplp_w0(n) = Zero
  end do
end if
if (.not. logic_w1) then
  do n=1,mh
    vplp_w1(n) = Zero
  end do
end if
do n=1,mh
  if (ntype(n) /= 0) cycle
  s_w0 = vplp_w0(n)
  s_w1 = vplp_w1(n)
  mtype = mtype+1
  if (mtype > nvaltype) then
    write(u6,*) ' out of array boundary'
    write(u6,*) ' subroutine value_sort_ploop'
    write(u6,*) ' program stop'
#   ifndef MOLPRO
    call abend()
#   endif
  end if
  ntype(n) = mtype
  nvalue(mtype) = nvalue(mtype)+1
  vplpnew_w0(mtype) = vplp_w0(n)
  vplpnew_w1(mtype) = vplp_w1(n)
  do m=n+1,mh
    if (ntype(m) /= 0) cycle
    w0 = vplp_w0(m)
    w1 = vplp_w1(m)
    if ((w0 /= s_w0) .or. (w1 /= s_w1)) cycle
    ntype(m) = mtype
    nvalue(mtype) = nvalue(mtype)+1
  end do
end do

nstaval(1) = 0
do mty=1,mtype-1
  nstaval(mty+1) = nstaval(mty)+nvalue(mty)
end do

mnew = 0
do mty=1,mtype
  do n=1,mh
    nty = ntype(n)
    if (nty == mty) then
      mnew = mnew+1
      lpnew_head(mnew) = lp_head(n)
      lpnew_lwei(mnew) = lp_lwei(n)
      lpnew_rwei(mnew) = lp_rwei(n)
      if (logic_ar) then
        do lr=norb_dz+1,norb_inn
          lpnew_coe(lr,mnew) = lp_coe(lr,n)
        end do
      end if
    end if
  end do
end do
call mma_deallocate(ntype)

end subroutine value_sort_ploop
