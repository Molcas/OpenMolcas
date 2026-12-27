!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.  *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!***********************************************************************

!> Interfaces to the CUDA alpha-beta sigma of Faroald (faroald_cuda.cu),
!> only in builds with CUDA (_CUDA_BLAS_).
module Faroald_CUDA_Interface

#ifdef _CUDA_BLAS_
use, intrinsic :: iso_c_binding, only: c_double, c_int64_t

implicit none
private

public :: faro_cuda_ab_pdm2, faro_cuda_ab_sigma, faro_cuda_release, faro_cuda_setup, faro_cuda_ss_pdm2, faro_cuda_ss_sigma

interface

  function faro_cuda_setup(norb,nstr,ncls_a,cls_off,cls_nstr,str_cls,eoff,ne,esrc,eka,esgn,esym,ncls_b,nbat,bat_cj,bat_ci,bat_v, &
                           bat_x,bat_off,nbe,be_j,be_i,be_sgn) bind(C,name='faro_cuda_setup')
    import :: c_int64_t
    integer(kind=c_int64_t) :: faro_cuda_setup
    integer(kind=c_int64_t), value :: norb, nstr, ncls_a, ne, ncls_b, nbat, nbe
    integer(kind=c_int64_t), intent(in) :: cls_off(*), cls_nstr(*), str_cls(*), eoff(*), esrc(*), eka(*), esgn(*), esym(*), &
                                           bat_cj(*), bat_ci(*), bat_v(*), bat_x(*), bat_off(*), be_j(*), be_i(*), be_sgn(*)
  end function faro_cuda_setup

  function faro_cuda_ab_sigma(norb,g,nvec,vec,nsgm,sgm,blk_c,blk_s,ks,singlet) bind(C,name='faro_cuda_ab_sigma')
    import :: c_double, c_int64_t
    integer(kind=c_int64_t) :: faro_cuda_ab_sigma
    integer(kind=c_int64_t), value :: norb, nvec, nsgm, singlet
    real(kind=c_double), intent(in) :: g(*), vec(*)
    real(kind=c_double), intent(inout) :: sgm(*)
    integer(kind=c_int64_t), intent(in) :: blk_c(*), blk_s(*), ks(*)
  end function faro_cuda_ab_sigma

  function faro_cuda_ab_pdm2(norb,nbra,bra,nket,ket,p2,blk_b,blk_k,ks,singlet,kc) bind(C,name='faro_cuda_ab_pdm2')
    import :: c_double, c_int64_t
    integer(kind=c_int64_t) :: faro_cuda_ab_pdm2
    integer(kind=c_int64_t), value :: norb, nbra, nket, singlet, kc
    real(kind=c_double), intent(in) :: bra(*), ket(*)
    real(kind=c_double), intent(inout) :: p2(*)
    integer(kind=c_int64_t), intent(in) :: blk_b(*), blk_k(*), ks(*)
  end function faro_cuda_ab_pdm2

  function faro_cuda_ss_pdm2(nstr,off,cj,str_cls,str_idx,r_ncls,r_nstr,c_ncls,offB,offK,nbra,bra,nket,ket,val) &
           bind(C,name='faro_cuda_ss_pdm2')
    import :: c_double, c_int64_t
    integer(kind=c_int64_t) :: faro_cuda_ss_pdm2
    integer(kind=c_int64_t), value :: nstr, r_ncls, c_ncls, nbra, nket
    integer(kind=c_int64_t), intent(in) :: off(*), cj(*), str_cls(*), str_idx(*), r_nstr(*), offB(*), offK(*)
    real(kind=c_double), intent(in) :: bra(*), ket(*)
    real(kind=c_double), intent(inout) :: val(*)
  end function faro_cuda_ss_pdm2

  function faro_cuda_ss_sigma(nstr,ptr,ej,ev,str_cls,str_idx,r_ncls,r_nstr,c_ncls,offI,offJ,nvec,vec,nsgm,sgm) &
           bind(C,name='faro_cuda_ss_sigma')
    import :: c_double, c_int64_t
    integer(kind=c_int64_t) :: faro_cuda_ss_sigma
    integer(kind=c_int64_t), value :: nstr, r_ncls, c_ncls, nvec, nsgm
    integer(kind=c_int64_t), intent(in) :: ptr(*), ej(*), str_cls(*), str_idx(*), r_nstr(*), offI(*), offJ(*)
    real(kind=c_double), intent(in) :: ev(*), vec(*)
    real(kind=c_double), intent(inout) :: sgm(*)
  end function faro_cuda_ss_sigma

  subroutine faro_cuda_release() bind(C,name='faro_cuda_release')
  end subroutine faro_cuda_release

end interface
#endif

end module Faroald_CUDA_Interface
