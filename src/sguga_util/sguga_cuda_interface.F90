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
! Copyright (C) 2026, Roland Lindh                                     *
!***********************************************************************

!> Interfaces to the SGUGA CUDA executor (sguga_cuda.cu). Only in builds with
!> CUDA (CUBLAS); every function returns 1 on success and 0 if the work must
!> be done on the CPU.
module SGUGA_CUDA_Interface

#ifdef _CUDA_BLAS_
use, intrinsic :: iso_c_binding, only: c_double, c_int64_t

implicit none
private

public :: sguga_cuda_free_buffers, sguga_cuda_gram, sguga_cuda_hpsi_begin, sguga_cuda_hpsi_block, sguga_cuda_hpsi_end, &
          sguga_cuda_plan_find, sguga_cuda_plan_store, sguga_cuda_release, sguga_cuda_trans_begin, sguga_cuda_trans_block

interface

  function sguga_cuda_plan_find(id,sym,phase,fp) bind(C,name='sguga_cuda_plan_find')
    import :: c_int64_t
    integer(kind=c_int64_t) :: sguga_cuda_plan_find
    integer(kind=c_int64_t), value :: id, sym, phase, fp
  end function sguga_cuda_plan_find

  function sguga_cuda_plan_store(id,sym,phase,nrec,rec_i,rec_r,nfac,fac,icoup,nicoup,vtab,nvtab,nitems,fp) &
           bind(C,name='sguga_cuda_plan_store')
    import :: c_double, c_int64_t
    integer(kind=c_int64_t) :: sguga_cuda_plan_store
    integer(kind=c_int64_t), value :: id, sym, phase, nrec, nfac, nicoup, nvtab, nitems, fp
    integer(kind=c_int64_t), intent(in) :: rec_i(*), icoup(*)
    real(kind=c_double), intent(in) :: rec_r(*), fac(*), vtab(*)
  end function sguga_cuda_plan_store

  subroutine sguga_cuda_release(id) bind(C,name='sguga_cuda_release')
    import :: c_int64_t
    integer(kind=c_int64_t), value :: id
  end subroutine sguga_cuda_release

  function sguga_cuda_hpsi_begin(psi,n,nsig) bind(C,name='sguga_cuda_hpsi_begin')
    import :: c_double, c_int64_t
    integer(kind=c_int64_t) :: sguga_cuda_hpsi_begin
    real(kind=c_double), intent(in) :: psi(*)
    integer(kind=c_int64_t), value :: n, nsig
  end function sguga_cuda_hpsi_begin

  function sguga_cuda_hpsi_block(id,sym_d,sym_s,phase,mcsf,np,nq,G,h1,do1e) bind(C,name='sguga_cuda_hpsi_block')
    import :: c_double, c_int64_t
    integer(kind=c_int64_t) :: sguga_cuda_hpsi_block
    integer(kind=c_int64_t), value :: id, sym_d, sym_s, phase, mcsf, np, nq, do1e
    real(kind=c_double), intent(in) :: G(*), h1(*)
  end function sguga_cuda_hpsi_block

  function sguga_cuda_trans_begin(bra,nbra,ket,nket) bind(C,name='sguga_cuda_trans_begin')
    import :: c_double, c_int64_t
    integer(kind=c_int64_t) :: sguga_cuda_trans_begin
    real(kind=c_double), intent(in) :: bra(*), ket(*)
    integer(kind=c_int64_t), value :: nbra, nket
  end function sguga_cuda_trans_begin

  function sguga_cuda_trans_block(id,sym_x,sym_y,mcsf,nx,ny,M,do1,r1) bind(C,name='sguga_cuda_trans_block')
    import :: c_double, c_int64_t
    integer(kind=c_int64_t) :: sguga_cuda_trans_block
    integer(kind=c_int64_t), value :: id, sym_x, sym_y, mcsf, nx, ny, do1
    real(kind=c_double), intent(inout) :: M(*), r1(*)
  end function sguga_cuda_trans_block

  function sguga_cuda_hpsi_end(sigma,ok) bind(C,name='sguga_cuda_hpsi_end')
    import :: c_double, c_int64_t
    integer(kind=c_int64_t) :: sguga_cuda_hpsi_end
    real(kind=c_double), intent(inout) :: sigma(*)
    integer(kind=c_int64_t), value :: ok
  end function sguga_cuda_hpsi_end

  function sguga_cuda_gram(id,sym,mcsf,nbuild,want_s,S,nd,d) bind(C,name='sguga_cuda_gram')
    import :: c_double, c_int64_t
    integer(kind=c_int64_t) :: sguga_cuda_gram
    integer(kind=c_int64_t), value :: id, sym, mcsf, nbuild, want_s, nd
    real(kind=c_double), intent(inout) :: S(*), d(*)
  end function sguga_cuda_gram

  subroutine sguga_cuda_free_buffers() bind(C,name='sguga_cuda_free_buffers')
  end subroutine sguga_cuda_free_buffers

end interface
#endif

end module SGUGA_CUDA_Interface
