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
! Molcas BLAS wrappers
! These wrappers handle lp64/ilp64 interfaces and various other
! requirements related to e.g. matrix size on GPUs. Any BLAS call in
! Molcas should use these wrappers.

module blas_wrappers

! Specify if integer conversion will be needed.
! (real conversion is not implemented yet)
#ifdef _CUDA_BLAS_
use Definitions, only: CUDAInt
#endif
use Definitions, only: iwp, BLASInt, BLASR4, BLASR8

implicit none
private

public :: dasum_, daxpy_, dcopy_, ddot_, dgemm_, dgemm_cpu_, dgemv_, dger_, dnrm2_, drot_, dscal_, dspmv_, dspr_, dspr2_, dswap_, &
          dsymv_, dsyrk_, dtpmv_, dtrmv_, dznrm2_, idamax_, lsame_, scopy_, xerbla_, zcopy_, zdscal_, zgemm_

#include "intent.fh"

contains

function dasum_(n_,dx,incx_)
  real(kind=BLASR8) :: dasum_
  integer(kind=iwp), intent(in) :: n_, incx_
  real(kind=BLASR8), intent(in) :: dx(*)
  real(kind=BLASR8), external :: dasum
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: incx, n
  n = int(n_,kind=BLASInt)
  incx = int(incx_,kind=BLASInt)
  dasum_ = dasum(n,dx,incx)
# else
  dasum_ = dasum(n_,dx,incx_)
# endif
end function dasum_

subroutine daxpy_(n_,da,dx,incx_,dy,incy_)
  integer(kind=iwp), intent(in) :: n_, incx_, incy_
  real(kind=BLASR8), intent(in) :: da, dx(*)
  real(kind=BLASR8), intent(inout) :: dy(*)
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: incx, incy, n
  n = int(n_,kind=BLASInt)
  incx = int(incx_,kind=BLASInt)
  incy = int(incy_,kind=BLASInt)
  call daxpy(n,da,dx,incx,dy,incy)
# else
  call daxpy(n_,da,dx,incx_,dy,incy_)
# endif
end subroutine daxpy_

subroutine dcopy_(n_,dx,incx_,dy,incy_)
  integer(kind=iwp), intent(in) :: n_, incx_, incy_
  real(kind=BLASR8), intent(in) :: dx(*)
  real(kind=BLASR8), intent(_OUT_) :: dy(*)
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: incx, incy, n
  n = int(n_,kind=BLASInt)
  incx = int(incx_,kind=BLASInt)
  incy = int(incy_,kind=BLASInt)
  call dcopy(n,dx,incx,dy,incy)
# else
  call dcopy(n_,dx,incx_,dy,incy_)
# endif
end subroutine dcopy_

function ddot_(n_,dx,incx_,dy,incy_)
  real(kind=BLASR8) :: ddot_
  integer(kind=iwp), intent(in) :: n_, incx_, incy_
  real(kind=BLASR8), intent(in) :: dx(*), dy(*)
  real(kind=BLASR8), external :: ddot
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: incx, incy, n
  n = int(n_,kind=BLASInt)
  incx = int(incx_,kind=BLASInt)
  incy = int(incy_,kind=BLASInt)
  ddot_ = ddot(n,dx,incx,dy,incy)
# else
  ddot_ = ddot(n_,dx,incx_,dy,incy_)
# endif
end function ddot_

subroutine dgemm_(transa,transb,m_,n_,k_,alpha,a,lda_,b,ldb_,beta,c,ldc_)
  character, intent(in) :: transa, transb
  integer(kind=iwp), intent(in) :: m_, n_, k_, lda_, ldb_, ldc_
  real(kind=BLASR8), intent(in) :: alpha, a(lda_,*), b(ldb_,*), beta
  real(kind=BLASR8), intent(inout) :: c(ldc_,*)
  integer(kind=iwp) :: i, j, l
  real(kind=BLASR8) :: tmp
  logical(kind=iwp) :: NoTrA, NoTrB
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: k, lda, ldb, ldc, m, n
# endif
# ifdef _CUDA_BLAS_
  integer(kind=CUDAInt) :: k4, lda4, ldb4, ldc4, m4, n4
  integer(kind=iwp), parameter :: ncuda = 128*128
# endif
  integer(kind=iwp), parameter :: kSmall = 16, mnkSmall = 128
  real(kind=BLASR8), parameter :: OneB = 1.0_BLASR8, ZeroB = 0.0_BLASR8

  if ((m_ == 0) .and. (n_ == 0)) return

  ! For tiny matrices the overhead of a BLAS call (argument checking,
  ! character comparison, kernel dispatch) dominates the actual work, so
  ! do the multiplication here instead. These loops are not vectorized
  ! for the small m and n of such calls, so their cost grows with k at
  ! scalar speed: beyond a few hundred multiply-adds an optimized BLAS is
  ! faster (with MKL on an Intel CPU, by a factor of 3 to 6 for
  ! m*n*k = 256 to 4096). The limits are set where the two are equal.
  if ((m_ > 0) .and. (n_ > 0) .and. (k_ > 0) .and. (k_ <= kSmall) .and. (m_*n_*k_ <= mnkSmall)) then
    if (beta == ZeroB) then
      c(1:m_,1:n_) = ZeroB
    else if (beta /= OneB) then
      c(1:m_,1:n_) = beta*c(1:m_,1:n_)
    end if
    NoTrA = (transa == 'N') .or. (transa == 'n')
    NoTrB = (transb == 'N') .or. (transb == 'n')
    if (NoTrA .and. NoTrB) then
      do j=1,n_
        do l=1,k_
          tmp = alpha*b(l,j)
          if (tmp /= ZeroB) c(1:m_,j) = c(1:m_,j)+tmp*a(1:m_,l)
        end do
      end do
    else if (NoTrA) then
      do j=1,n_
        do l=1,k_
          tmp = alpha*b(j,l)
          if (tmp /= ZeroB) c(1:m_,j) = c(1:m_,j)+tmp*a(1:m_,l)
        end do
      end do
    else if (NoTrB) then
      do j=1,n_
        do i=1,m_
          c(i,j) = c(i,j)+alpha*sum(a(1:k_,i)*b(1:k_,j))
        end do
      end do
    else
      do j=1,n_
        do i=1,m_
          c(i,j) = c(i,j)+alpha*sum(a(1:k_,i)*b(j,1:k_))
        end do
      end do
    end if
    return
  end if

# ifdef _CUDA_BLAS_
  if (n_*m_ > ncuda) then
    m4 = int(m_,kind=CUDAInt)
    n4 = int(n_,kind=CUDAInt)
    k4 = int(k_,kind=CUDAInt)
    lda4 = int(lda_,kind=CUDAInt)
    ldb4 = int(ldb_,kind=CUDAInt)
    ldc4 = int(ldc_,kind=CUDAInt)
    call cublas_dgemm(transa,transb,m4,n4,k4,alpha,a,lda4,b,ldb4,beta,c,ldc4)
  else
# endif

#   ifdef MOLCAS_TO_BLAS_INT
    m = int(m_,kind=BLASInt)
    n = int(n_,kind=BLASInt)
    k = int(k_,kind=BLASInt)
    lda = int(lda_,kind=BLASInt)
    ldb = int(ldb_,kind=BLASInt)
    ldc = int(ldc_,kind=BLASInt)
    call dgemm(transa,transb,m,n,k,alpha,a,lda,b,ldb,beta,c,ldc)
#   else
    call dgemm(transa,transb,m_,n_,k_,alpha,a,lda_,b,ldb_,beta,c,ldc_)
#   endif

# ifdef _CUDA_BLAS_
  end if
# endif
end subroutine dgemm_

! Call the configured CPU BLAS directly, bypassing the generic CUDA threshold.
subroutine dgemm_cpu_(transa,transb,m_,n_,k_,alpha,a,lda_,b,ldb_,beta,c,ldc_)
  character, intent(in) :: transa, transb
  integer(kind=iwp), intent(in) :: m_, n_, k_, lda_, ldb_, ldc_
  real(kind=BLASR8), intent(in) :: alpha, a(lda_,*), b(ldb_,*), beta
  real(kind=BLASR8), intent(inout) :: c(ldc_,*)
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: k, lda, ldb, ldc, m, n

  m = int(m_,kind=BLASInt)
  n = int(n_,kind=BLASInt)
  k = int(k_,kind=BLASInt)
  lda = int(lda_,kind=BLASInt)
  ldb = int(ldb_,kind=BLASInt)
  ldc = int(ldc_,kind=BLASInt)
  call dgemm(transa,transb,m,n,k,alpha,a,lda,b,ldb,beta,c,ldc)
# else
  call dgemm(transa,transb,m_,n_,k_,alpha,a,lda_,b,ldb_,beta,c,ldc_)
# endif
end subroutine dgemm_cpu_

subroutine dgemv_(trans,m_,n_,alpha,a,lda_,x,incx_,beta,y,incy_)
  character, intent(in) :: trans
  integer(kind=iwp), intent(in) :: m_, n_, lda_, incx_, incy_
  real(kind=BLASR8), intent(in) :: alpha, a(lda_,*), x(*), beta
  real(kind=BLASR8), intent(inout) :: y(*)
  integer(kind=iwp) :: j
  real(kind=BLASR8) :: tmp
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: incx, incy, lda, m, n
# endif
# ifdef _CUDA_BLAS_
  integer(kind=CUDAInt) :: incx4, incy4, lda4, m4, n4
  integer(kind=iwp), parameter :: ncuda = 128*128
# endif
  integer(kind=iwp), parameter :: mnSmall = 64
  real(kind=BLASR8), parameter :: OneB = 1.0_BLASR8, ZeroB = 0.0_BLASR8

  ! For tiny matrices the BLAS call overhead (argument checking,
  ! character comparison, dispatch) dominates the actual work, so do
  ! the multiplication in place instead (see dgemm_ for the limit).
  if ((incx_ == 1) .and. (incy_ == 1) .and. (m_ > 0) .and. (n_ > 0) .and. (m_*n_ <= mnSmall)) then
    if ((trans == 'N') .or. (trans == 'n')) then
      if (beta == ZeroB) then
        y(1:m_) = ZeroB
      else if (beta /= OneB) then
        y(1:m_) = beta*y(1:m_)
      end if
      do j=1,n_
        tmp = alpha*x(j)
        if (tmp /= ZeroB) y(1:m_) = y(1:m_)+tmp*a(1:m_,j)
      end do
    else if (beta == ZeroB) then
      do j=1,n_
        tmp = sum(a(1:m_,j)*x(1:m_))
        y(j) = alpha*tmp
      end do
    else
      do j=1,n_
        tmp = sum(a(1:m_,j)*x(1:m_))
        y(j) = beta*y(j)+alpha*tmp
      end do
    end if
    return
  end if

# ifdef _CUDA_BLAS_
  if (n_*m_ > ncuda) then
    m4 = int(m_,kind=CUDAInt)
    n4 = int(n_,kind=CUDAInt)
    lda4 = int(lda_,kind=CUDAInt)
    incx4 = int(incx_,kind=CUDAInt)
    incy4 = int(incy_,kind=CUDAInt)
    call cublas_dgemv(trans,m4,n4,alpha,a,lda4,x,incx4,beta,y,incy4)
  else
# endif

#   ifdef MOLCAS_TO_BLAS_INT
    m = int(m_,kind=BLASInt)
    n = int(n_,kind=BLASInt)
    lda = int(lda_,kind=BLASInt)
    incx = int(incx_,kind=BLASInt)
    incy = int(incy_,kind=BLASInt)
    call dgemv(trans,m,n,alpha,a,lda,x,incx,beta,y,incy)
#   else
    call dgemv(trans,m_,n_,alpha,a,lda_,x,incx_,beta,y,incy_)
#   endif

# ifdef _CUDA_BLAS_
  end if
# endif
end subroutine dgemv_

subroutine dger_(m_,n_,alpha,x,incx_,y,incy_,a,lda_)
  integer(kind=iwp), intent(in) :: m_, n_, incx_, incy_, lda_
  real(kind=BLASR8), intent(in) :: alpha, x(*), y(*)
  real(kind=BLASR8), intent(inout) :: a(lda_,*)
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: incx, incy, lda, m, n
  m = int(m_,kind=BLASInt)
  n = int(n_,kind=BLASInt)
  incx = int(incx_,kind=BLASInt)
  incy = int(incy_,kind=BLASInt)
  lda = int(lda_,kind=BLASInt)
  call dger(m,n,alpha,x,incx,y,incy,a,lda)
# else
  call dger(m_,n_,alpha,x,incx_,y,incy_,a,lda_)
# endif
end subroutine dger_

function dnrm2_(n_,x,incx_)
  real(kind=BLASR8) :: dnrm2_
  integer(kind=iwp), intent(in) :: n_, incx_
  real(kind=BLASR8), intent(in) :: x(*)
  real(kind=BLASR8), external :: dnrm2
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: incx, n
  n = int(n_,kind=BLASInt)
  incx = int(incx_,kind=BLASInt)
  dnrm2_ = dnrm2(n,x,incx)
# else
  dnrm2_ = dnrm2(n_,x,incx_)
# endif
end function dnrm2_

subroutine drot_(n_,dx,incx_,dy,incy_,c,s)
  integer(kind=iwp), intent(in) :: n_, incx_, incy_
  real(kind=BLASR8), intent(inout) :: dx(*), dy(*)
  real(kind=BLASR8), intent(in) :: c, s
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: incx, incy, n
  n = int(n_,kind=BLASInt)
  incx = int(incx_,kind=BLASInt)
  incy = int(incy_,kind=BLASInt)
  call drot(n,dx,incx,dy,incy,c,s)
# else
  call drot(n_,dx,incx_,dy,incy_,c,s)
# endif
end subroutine drot_

subroutine dscal_(n_,da,dx,incx_)
  integer(kind=iwp), intent(in) :: n_, incx_
  real(kind=BLASR8), intent(in) :: da
  real(kind=BLASR8), intent(inout) :: dx(*)
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: incx, n
  n = int(n_,kind=BLASInt)
  incx = int(incx_,kind=BLASInt)
  call dscal(n,da,dx,incx)
# else
  call dscal(n_,da,dx,incx_)
# endif
end subroutine dscal_

subroutine dspmv_(uplo,n_,alpha,ap,x,incx_,beta,y,incy_)
  character, intent(in) :: uplo
  integer(kind=iwp), intent(in) :: n_, incx_, incy_
  real(kind=BLASR8), intent(in) :: alpha, ap(*), x(*), beta
  real(kind=BLASR8), intent(inout) :: y(*)
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: incx, incy, n
# endif
# ifdef _CUDA_BLAS_
  integer(kind=CUDAInt) :: incx4, incy4, n4
  integer(kind=iwp), parameter :: ncuda = 128
# endif

# ifdef _CUDA_BLAS_
  if (n_ > ncuda) then
    n4 = int(n_,kind=CUDAInt)
    incx4 = int(incx_,kind=CUDAInt)
    incy4 = int(incy_,kind=CUDAInt)
    call cublas_dspmv(uplo,n4,alpha,ap,x,incx4,beta,y,incy4)
  else
# endif

#   ifdef MOLCAS_TO_BLAS_INT
    n = int(n_,kind=BLASInt)
    incx = int(incx_,kind=BLASInt)
    incy = int(incy_,kind=BLASInt)
    call dspmv(uplo,n,alpha,ap,x,incx,beta,y,incy)
#   else
    call dspmv(uplo,n_,alpha,ap,x,incx_,beta,y,incy_)
#   endif

# ifdef _CUDA_BLAS_
  end if
# endif
end subroutine dspmv_

subroutine dspr_(uplo,n_,alpha,x,incx_,ap)
  character, intent(in) :: uplo
  integer(kind=iwp), intent(in) :: n_, incx_
  real(kind=BLASR8), intent(in) :: alpha, x(*)
  real(kind=BLASR8), intent(inout) :: ap(*)
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: incx, n
  n = int(n_,kind=BLASInt)
  incx = int(incx_,kind=BLASInt)
  call dspr(uplo,n,alpha,x,incx,ap)
# else
  call dspr(uplo,n_,alpha,x,incx_,ap)
# endif
end subroutine dspr_

subroutine dspr2_(uplo,n_,alpha,x,incx_,y,incy_,ap)
  character, intent(in) :: uplo
  integer(kind=iwp), intent(in) :: n_, incx_, incy_
  real(kind=BLASR8), intent(in) :: alpha, x(*), y(*)
  real(kind=BLASR8), intent(inout) :: ap(*)
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: incx, incy, n
  n = int(n_,kind=BLASInt)
  incx = int(incx_,kind=BLASInt)
  incy = int(incy_,kind=BLASInt)
  call dspr2(uplo,n,alpha,x,incx,y,incy,ap)
# else
  call dspr2(uplo,n_,alpha,x,incx_,y,incy_,ap)
# endif
end subroutine dspr2_

subroutine dswap_(n_,dx,incx_,dy,incy_)
  integer(kind=iwp), intent(in) :: n_, incx_, incy_
  real(kind=BLASR8), intent(inout) :: dx(*), dy(*)
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: incx, incy, n
  n = int(n_,kind=BLASInt)
  incx = int(incx_,kind=BLASInt)
  incy = int(incy_,kind=BLASInt)
  call dswap(n,dx,incx,dy,incy)
# else
  call dswap(n_,dx,incx_,dy,incy_)
# endif
end subroutine dswap_

subroutine dsyrk_(uplo,trans,n_,k_,alpha,a,lda_,beta,c,ldc_)
  character, intent(in) :: uplo, trans
  integer(kind=iwp), intent(in) :: n_, k_, lda_, ldc_
  real(kind=BLASR8), intent(in) :: alpha, a(lda_,*), beta
  real(kind=BLASR8), intent(inout) :: c(ldc_,*)
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: k, lda, ldc, n

  n = int(n_,kind=BLASInt)
  k = int(k_,kind=BLASInt)
  lda = int(lda_,kind=BLASInt)
  ldc = int(ldc_,kind=BLASInt)
  call dsyrk(uplo,trans,n,k,alpha,a,lda,beta,c,ldc)
# else
  call dsyrk(uplo,trans,n_,k_,alpha,a,lda_,beta,c,ldc_)
# endif
end subroutine dsyrk_

subroutine dsymv_(uplo,n_,alpha,a,lda_,x,incx_,beta,y,incy_)
  character, intent(in) :: uplo
  integer(kind=iwp), intent(in) :: n_, lda_, incx_, incy_
  real(kind=BLASR8), intent(in) :: alpha, a(lda_,*), x(*), beta
  real(kind=BLASR8), intent(inout) :: y(*)
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: incx, incy, lda, n
  n = int(n_,kind=BLASInt)
  lda = int(lda_,kind=BLASInt)
  incx = int(incx_,kind=BLASInt)
  incy = int(incy_,kind=BLASInt)
  call dsymv(uplo,n,alpha,a,lda,x,incx,beta,y,incy)
# else
  call dsymv(uplo,n_,alpha,a,lda_,x,incx_,beta,y,incy_)
# endif
end subroutine dsymv_

subroutine dtpmv_(uplo,trans,diag,n_,ap,x,incx_)
  character, intent(in) :: uplo, trans, diag
  integer(kind=iwp), intent(in) :: n_, incx_
  real(kind=BLASR8), intent(in) :: ap(*)
  real(kind=BLASR8), intent(inout) :: x(*)
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: incx, n
  n = int(n_,kind=BLASInt)
  incx = int(incx_,kind=BLASInt)
  call dtpmv(uplo,trans,diag,n,ap,x,incx)
# else
  call dtpmv(uplo,trans,diag,n_,ap,x,incx_)
# endif
end subroutine dtpmv_

subroutine dtrmv_(uplo,trans,diag,n_,a,lda_,x,incx_)
  character, intent(in) :: uplo, trans, diag
  integer(kind=iwp), intent(in) :: n_, lda_, incx_
  real(kind=BLASR8), intent(in) :: a(lda_,*)
  real(kind=BLASR8), intent(inout) :: x(*)
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: incx, lda, n
  n = int(n_,kind=BLASInt)
  lda = int(lda_,kind=BLASInt)
  incx = int(incx_,kind=BLASInt)
  call dtrmv(uplo,trans,diag,n,a,lda,x,incx)
# else
  call dtrmv(uplo,trans,diag,n_,a,lda_,x,incx_)
# endif
end subroutine dtrmv_

function dznrm2_(n_,x,incx_)
  real(kind=BLASR8) :: dznrm2_
  integer(kind=iwp), intent(in) :: n_, incx_
  complex(kind=BLASR8), intent(in) :: x(*)
  real(kind=BLASR8), external :: dznrm2
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: incx, n
  n = int(n_,kind=BLASInt)
  incx = int(incx_,kind=BLASInt)
  dznrm2_ = dznrm2(n,x,incx)
# else
  dznrm2_ = dznrm2(n_,x,incx_)
# endif
end function dznrm2_

function idamax_(n_,dx,incx_)
  integer(kind=iwp) :: idamax_
  integer(kind=iwp), intent(in) :: n_, incx_
  real(kind=BLASR8), intent(in) :: dx(*)
  integer(kind=BLASInt), external :: idamax
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: incx, n
  n = int(n_,kind=BLASInt)
  incx = int(incx_,kind=BLASInt)
  idamax_ = idamax(n,dx,incx)
# else
  idamax_ = idamax(n_,dx,incx_)
# endif
end function idamax_

function lsame_(ca,cb)
  logical(kind=iwp) :: lsame_
  character, intent(in) :: ca, cb
  logical(kind=BLASInt), external :: lsame
  lsame_ = logical(lsame(ca,cb),kind=iwp)
end function lsame_

subroutine scopy_(n_,sx,incx_,sy,incy_)
  integer(kind=iwp), intent(in) :: n_, incx_, incy_
  real(kind=BLASR4), intent(in) :: sx(*)
  real(kind=BLASR4), intent(_OUT_) :: sy(*)
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: incx, incy, n
  n = int(n_,kind=BLASInt)
  incx = int(incx_,kind=BLASInt)
  incy = int(incy_,kind=BLASInt)
  call scopy(n,sx,incx,sy,incy)
# else
  call scopy(n_,sx,incx_,sy,incy_)
# endif
end subroutine scopy_

subroutine xerbla_(srname,info_)
  character(len=*), intent(in) :: srname
  integer(kind=iwp), intent(in) :: info_
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: info
  info = int(info_,kind=BLASInt)
  call xerbla(srname,info)
# else
  call xerbla(srname,info_)
# endif
end subroutine xerbla_

subroutine zcopy_(n_,dx,incx_,dy,incy_)
  integer(kind=iwp), intent(in) :: n_, incx_, incy_
  complex(kind=BLASR8), intent(in) :: dx(*)
  complex(kind=BLASR8), intent(_OUT_) :: dy(*)
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: incx, incy, n
  n = int(n_,kind=BLASInt)
  incx = int(incx_,kind=BLASInt)
  incy = int(incy_,kind=BLASInt)
  call zcopy(n,dx,incx,dy,incy)
# else
  call zcopy(n_,dx,incx_,dy,incy_)
# endif
end subroutine zcopy_

subroutine zdscal_(n_,da,dx,incx_)
  integer(kind=iwp), intent(in) :: n_, incx_
  real(kind=BLASR8), intent(in) :: da
  complex(kind=BLASR8), intent(inout) :: dx(*)
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: incx, n
  n = int(n_,kind=BLASInt)
  incx = int(incx_,kind=BLASInt)
  call zdscal(n,da,dx,incx)
# else
  call zdscal(n_,da,dx,incx_)
# endif
end subroutine zdscal_

subroutine zgemm_(transa,transb,m_,n_,k_,alpha,a,lda_,b,ldb_,beta,c,ldc_)
  character, intent(in) :: transa, transb
  integer(kind=iwp), intent(in) :: m_, n_, k_, lda_, ldb_, ldc_
  complex(kind=BLASR8), intent(in) :: alpha, a(lda_,*), b(ldb_,*), beta
  complex(kind=BLASR8), intent(inout) :: c(ldc_,*)
# ifdef MOLCAS_TO_BLAS_INT
  integer(kind=BLASInt) :: k, lda, ldb, ldc, m, n
# endif
# ifdef _CUDA_BLAS_
  integer(kind=CUDAInt) :: k4, lda4, ldb4, ldc4, m4, n4
  integer(kind=iwp), parameter :: ncuda = 128*128
# endif

  if ((m_ == 0) .and. (n_ == 0)) return

# ifdef _CUDA_BLAS_
  if (n_*m_ > ncuda) then
    m4 = int(m_,kind=CUDAInt)
    n4 = int(n_,kind=CUDAInt)
    k4 = int(k_,kind=CUDAInt)
    lda4 = int(lda_,kind=CUDAInt)
    ldb4 = int(ldb_,kind=CUDAInt)
    ldc4 = int(ldc_,kind=CUDAInt)
    call cublas_zgemm(transa,transb,m4,n4,k4,alpha,a,lda4,b,ldb4,beta,c,ldc4)
  else
# endif

#   ifdef MOLCAS_TO_BLAS_INT
    m = int(m_,kind=BLASInt)
    n = int(n_,kind=BLASInt)
    k = int(k_,kind=BLASInt)
    lda = int(lda_,kind=BLASInt)
    ldb = int(ldb_,kind=BLASInt)
    ldc = int(ldc_,kind=BLASInt)
    call zgemm(transa,transb,m,n,k,alpha,a,lda,b,ldb,beta,c,ldc)
#   else
    call zgemm(transa,transb,m_,n_,k_,alpha,a,lda_,b,ldb_,beta,c,ldc_)
#   endif

# ifdef _CUDA_BLAS_
  end if
# endif
end subroutine zgemm_

end module blas_wrappers
