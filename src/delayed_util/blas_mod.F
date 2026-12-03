************************************************************************
* This file is part of OpenMolcas.                                     *
*                                                                      *
* OpenMolcas is free software; you can redistribute it and/or modify   *
* it under the terms of the GNU Lesser General Public License, v. 2.1. *
* OpenMolcas is distributed in the hope that it will be useful, but it *
* is provided "as is" and without any express or implied warranties.   *
* For more details see the full text of the license in the file        *
* LICENSE or in <http://www.gnu.org/licenses/>.                        *
************************************************************************

      module BLAS_MOD

      use BLAS_MOD_F90

      implicit none
      private

      public ::                                                         &
     &          caxpy,                                                  &
     &          cgemm,                                                  &
     &          dasum,                                                  &
     &          daxpy,                                                  &
     &          dcabs1,                                                 &
     &          dcopy,                                                  &
     &          ddot,                                                   &
     &          dgemm,                                                  &
     &          dgemv,                                                  &
     &          dger,                                                   &
     &          dnrm2,                                                  &
     &          drot,                                                   &
     &          dscal,                                                  &
     &          dspmv,                                                  &
     &          dspr,                                                   &
     &          dspr2,                                                  &
     &          dswap,                                                  &
     &          dsymm,                                                  &
     &          dsymv,                                                  &
     &          dsyr2,                                                  &
     &          dsyr2k,                                                 &
     &          dsyrk,                                                  &
     &          dtpmv,                                                  &
     &          dtpsv,                                                  &
     &          dtrmm,                                                  &
     &          dtrmv,                                                  &
     &          dtrsm,                                                  &
     &          dtrsv,                                                  &
     &          dznrm2,                                                 &
     &          idamax,                                                 &
     &          lsame,                                                  &
     &          saxpy,                                                  &
     &          scabs1,                                                 &
     &          scopy,                                                  &
     &          sgemm,                                                  &
     &          xerbla,                                                 &
     &          zaxpy,                                                  &
     &          zcopy,                                                  &
     &          zdotc,                                                  &
     &          zdscal,                                                 &
     &          zgemm,                                                  &
     &          zgemv,                                                  &
     &          zgerc,                                                  &
     &          zhemv,                                                  &
     &          zher2,                                                  &
     &          zher2k,                                                 &
     &          zhpmv,                                                  &
     &          zhpr2,                                                  &
     &          zscal,                                                  &
     &          zswap,                                                  &
     &          ztrmm,                                                  &
     &          ztrmv,                                                  &
     &          ztrsm

      contains

#     include "blas.fh"

      end module BLAS_MOD
