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

module fmm_shell_pairs

use fmm_global_paras, only: fmm_basis, fmm_sh_pairs, mma_allocate, mma_deallocate
use fmm_utils, only: fmm_quit
use Constants, only: Zero, One, Three, Half
use Definitions, only: wp, iwp, u6

implicit none
private

type(fmm_sh_pairs), allocatable, target :: sh_pairs(:)

public :: fmm_free_shell_pairs, fmm_get_shell_pairs

contains

!-------------------------------------------------------------------------------

subroutine fmm_get_shell_pairs(basis,sh_pairs_ptr)

  type(fmm_basis), intent(in) :: basis
  type(fmm_sh_pairs), pointer, intent(out) :: sh_pairs_ptr(:)
  integer(kind=iwp) :: n_pairs

  if (allocated(sh_pairs)) then
    sh_pairs_ptr => sh_pairs
  else
    ! make list of non-vanishing shell pairs
    call fmm_make_shell_pairs(basis,n_pairs)  ! first get n_pairs
    call mma_allocate(sh_pairs,n_pairs,Label='sh_pairs')
    call fmm_make_shell_pairs(basis,n_pairs)  ! now store list
    sh_pairs_ptr => sh_pairs
    !FIXME add to fmm_stats
    write(u6,*) 'Number of shell pairs =',size(sh_pairs,kind=iwp)
  end if

end subroutine fmm_get_shell_pairs

!-------------------------------------------------------------------------------

subroutine fmm_free_shell_pairs()

  call mma_deallocate(sh_pairs,safe='*')

end subroutine fmm_free_shell_pairs

!-------------------------------------------------------------------------------

function fmm_extent(ExpPI)

  !use fmm_md4_globals, only: fmm_shell_pair_ThrFac, fmm_X0
  !use fmm_md4_globals, only: fmm_grain_inv, fmm_extent_min
  !use fmm_box_utils, only: fmm_branch

  real(kind=wp) :: fmm_extent
  real(kind=wp), intent(in) :: ExpPI
  !integer(kind=iwp) :: bra_min
  !real(kind=wp) :: tmp1, tmp2
  real(kind=wp), parameter :: root3 = sqrt(Three)
  !real(kind=wp), parameter :: erfc_inv = 3.4589_wp  ! 1e-6
  !real(kind=wp), parameter :: erfc_inv = 4.0522_wp  ! 1e-8
  !real(kind=wp), parameter :: erfc_inv = 4.5728_wp  ! 1e-10
  !real(kind=wp), parameter :: erfc_inv = 5.6739_wp  ! 1e-15

  !fmm_extent = fmm_X0*ExpPI

  ! Extent based on Classical overlap
  !tmp1 = sqrt(ExpPI)*erfc_inv

  ! Artificial extent to keep all near-field exact integrals
  !bra_min = fmm_branch(fmm_extent_min,fmm_grain_inv)
  !tmp2 = Half*root3*(bra_min+1)/fmm_grain_inv

  !tmp2 = Zero
  !fmm_extent = max(tmp1,tmp2)

  fmm_extent = sqrt(ExpPI*log(1.0e10_wp))

end function fmm_extent

!-------------------------------------------------------------------------------

subroutine fmm_make_shell_pairs(basis,n_pairs)

  !use fmm_md4_globals, only: fmm_shell_pair_ThrFac

  type(fmm_basis), intent(in) :: basis
  integer(kind=iwp), intent(out) :: n_pairs
  integer(kind=iwp) :: I, II, IJPrim, IPrim1, IPrim2, J, JJ, JPrim1, JPrim2, JPTemp2
  real(kind=wp) :: ABcentr(3), Acentr(3), Bcentr(3), ExpA, ExpAR2, ExpB, ExpKAB, ExpP, ExpPI, extent, P(3), PM(3), R2AB, RAB(3), &
                   tmp_ext
  !real(kind=wp), parameter :: ThrFac = fmm_shell_pair_ThrFac
  real(kind=wp), parameter :: ThrFac = 1.0e-12_wp

  n_pairs = 0

  Ishel: do II=1,basis%nshells

    Acentr(:) = basis%Centr(:,basis%KAtom(II))
    IPrim1 = basis%KStart(II)
    IPrim2 = IPrim1+basis%KontG(II)-1

    Jshel: do JJ=1,II

      Bcentr(:) = basis%Centr(:,basis%KAtom(JJ))
      JPrim1 = basis%KStart(JJ)
      JPrim2 = JPrim1+basis%KontG(JJ)-1

      ABcentr(:) = Half*(Acentr(:)+Bcentr(:))
      RAB(:) = Acentr(:)-Bcentr(:)
      R2AB = dot_product(RAB,RAB)

      extent = Zero
      IJPrim = 0
      do I=IPrim1,IPrim2
        ExpA = basis%Expnt(I)
        ExpAR2 = ExpA*R2AB
        JPTemp2 = JPrim2
        if (II == JJ) JPTemp2 = I
        do J=JPrim1,JPTemp2
          ExpB = basis%Expnt(J)
          ExpP = ExpA+ExpB
          ExpPI = One/ExpP
          ExpKAB = -ExpAR2*ExpB*ExpPI
          if (ExpKAB >= ThrFac) then
            IJPrim = IJPrim+1
            P(:) = (ExpA*Acentr(:)+ExpB*Bcentr(:))*ExpPI
            PM(:) = P(:)-ABcentr(:)
            tmp_ext = fmm_extent(ExpPI)
            tmp_ext = tmp_ext+sqrt(dot_product(PM,PM))
            extent = max(extent,tmp_ext)
          end if
        end do
      end do

      if (IJPrim > 0) then
        n_pairs = n_pairs+1
        if (allocated(sh_pairs)) then
          if (n_pairs > size(sh_pairs,kind=iwp)) call fmm_quit('get_sh_pairs')
          sh_pairs(n_pairs)%I = II
          sh_pairs(n_pairs)%J = JJ
          sh_pairs(n_pairs)%extent = extent
          sh_pairs(n_pairs)%centre(:) = ABcentr(:)
        end if
      end if

    end do Jshel

  end do Ishel

end subroutine fmm_make_shell_pairs

!-------------------------------------------------------------------------------

end module fmm_shell_pairs
