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

subroutine cidenmat()

use gugaci_global, only: dm1tmp, LuCiVec, mroot, nci_dim, vector1, vector2
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp) :: i, neigen
real(kind=wp) :: sechc !, x1e(50000)
!character(len=256) :: filename
!logical(kind=iwp) :: logic_mulroot

!=======================================================================
! the main subroutine for ci gradient calculations.
! ican_a and ican_b save canonical order.
! e(*) save the scf orbital energies.
! xlgrn(*) save the lagrangian matrix.

!-----------------------------------------------------------------------
!  initialize the integral index nxo by canonical order
call init_canonical()

! calculate the frozen mo contribution to density matrix
!call density_scf_frz()
!-----------------------------------------------------------------------
! calculate the ci reduced one and two electron density matrix
!ncount1 = ican_a(norb_all)+norb_all
!ncount2 = ican_b(ncount1)+ncount1

!logic_mulroot = .false.
!ndim = mroot*nci_dim
!if (ndim <= max_vector) logic_mulroot = .true.

neigen = mroot
vector1(1:nci_dim) = Zero

! calculated ci density matrix
! need debug here, density matrix is saved in vector2, it is too large t
! keep it.
! read ci vector
!if (logic_mulroot) then
!  call read_ml(lucivec,vector1,neigen*nci_dim,1)
!end if
!write(u6,*) 'density matrix',neigen,ncount2
! should we calculated two-electronic density matrix ?
do i=1,neigen
  call read_ml(lucivec,vector1,nci_dim,i)
  vector2(:) = Zero
  dm1tmp(:) = Zero
  call memcidiag_alloc()
  call diagonal_loop_wyb_g()
  call memcidiag_dealloc()
  call matrix_vector_multi_parallel_drt_g(sechc)
  call ci_density_label_sm(i)
  !call ci_dentest(i)
end do

end subroutine cidenmat
