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
! Copyright (C) Per Ake Malmqvist                                      *
!               Steven Vancoillie                                      *
!               2026, Roland Lindh                                     *
!***********************************************************************
!> @brief
!>  Procedure for computing 1-body, 2-body, and 3-body
!>  density elements with active indices only,
!>  and related matrices obtained from contractions with
!>  the diagonal one-electron Hamiltonian.
!> @author Per &Aring;ke Malmqvist
!> @modified_by Steven Vancoillie
!>
!> @details
!> Computation of the 1-, 2-, and 3-body density matrices defined as
!> \f{align}{
!> G1(t,u)         &= \langle 0 \lvert E_{tu} \rvert 0 \rangle \\
!> G2(t,u,v,x)     &= \langle 0 \lvert E_{tuvx} \rvert 0 \rangle \\
!> G3(t,u,v,x,y,z) &= \langle 0 \lvert E_{tuvxyz} \rvert 0 \rangle \\
!> \f}
!> and the contractions with the diagonal 1-el Hamiltonian
!> \f{align}{
!> F1(t,u)         &= \sum_w \langle 0 \lvert E_{tuww} \rvert 0 \rangle e_w \\
!> F2(t,u,v,x)     &= \sum_w \langle 0 \lvert E_{tuvxww} \rvert 0 \rangle e_w \\
!> F3(t,u,v,x,y,z) &= \sum_w \langle 0 \lvert E_{tuvxyzww} \rvert 0 \rangle e_w \\
!> \f}
!> Storage: \p G1 and \p G2 are simple two- and four-index arrays, and
!> include also such zeroes that are implied by symmetry.
!> But \p G3 is quite large, and while it is stored with zeroes, it
!> is made more compact by calculating only the minimum amount of
!> unique values and storing the active indices in the array \p idxG3.
!> Later, the full matrix can be restored on the fly by using the
!> full permutational symmetry (see ::mksmat and ::mkbmat). The
!> same storage applies to the \f$ F \f$ matrices.
!>
!> @param[in]  mkF   switch to activate computation of \f$ F \f$ matrices
!> @param[in]  CI    wave function CI coefficients, with symmetry \c STSYM
!>                   (GAS reference: the products are evaluated in its
!>                   relaxed space, CI_Lib_Prod_State, which makes them exact)
!> @param[in]  nCI   number of CI coefficients, with symmetry \c STSYM
!> @param[out] G1    1-body active density matrix
!> @param[out] G2    2-body active density matrix
!> @param[out] G3    process-local part of 3-body active density matrix
!> @param[out] F1    1-body active density matrix contracted with
!>                   diagonal 1-el Hamiltonian
!> @param[out] F2    2-body active density matrix contracted with
!>                   diagonal 1-el Hamiltonian
!> @param[out] F3    process-local part of 3-body active density matrix
!>                   contracted with diagonal 1-el Hamiltonian
!> @param[out] idxG3 table to translate from process-local array index
!>                   to active indices

subroutine MKFG3(mkF,CI,nCI,G1,F1,G2,F2,G3,F3,idxG3,NLEV,nG1,nG2,nG3)

use CI_Lib_Core, only: CI_Lib_Prod_Embed, CI_Lib_Prod_State
use CI_Lib_Info, only: CI_Lib_Space
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp, byte

implicit none
logical(kind=iwp), intent(in) :: mkF
integer(kind=iwp), intent(in) :: nCI, NLEV, nG1, nG2
real(kind=wp), intent(in) :: CI(nCI)
integer(kind=iwp), intent(inout) :: nG3
real(kind=wp), intent(out) :: G1(NLEV,NLEV), F1(NLEV,NLEV), G2(NLEV,NLEV,NLEV,NLEV), F2(NLEV,NLEV,NLEV,NLEV), G3(nG3), F3(nG3)
integer(kind=byte), intent(out) :: idxG3(6,nG3)
integer(kind=iwp) :: iPrd, nCIP
real(kind=wp), allocatable :: CIP(:)
integer(kind=iwp), parameter :: iState = 1

iPrd = CI_Lib_Prod_State(iState)
if (iPrd == iState) then
  call MKFG3_Core(mkF,CI,nCI,G1,F1,G2,F2,G3,F3,idxG3,NLEV,nG1,nG2,nG3)
else
  ! GAS: the reference in the relaxed space (zero outside the GAS space)
  nCIP = CI_Lib_Space(iPrd)%nCSF(CI_Lib_Space(iState)%STSym)
  call mma_allocate(CIP,nCIP,Label='CIP')
  call CI_Lib_Prod_Embed(iState,CI_Lib_Space(iState)%STSym,nCI,CI,nCIP,CIP)
  call MKFG3_Core(mkF,CIP,nCIP,G1,F1,G2,F2,G3,F3,idxG3,NLEV,nG1,nG2,nG3)
  call mma_deallocate(CIP)
end if

end subroutine MKFG3
