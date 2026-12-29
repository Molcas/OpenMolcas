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
use CI_Verify_Options, only: CI_Verify
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6, byte

implicit none
logical(kind=iwp), intent(in) :: mkF
integer(kind=iwp), intent(in) :: nCI, NLEV, nG1, nG2
real(kind=wp), intent(in) :: CI(nCI)
integer(kind=iwp), intent(inout) :: nG3
real(kind=wp), intent(out) :: G1(NLEV,NLEV), F1(NLEV,NLEV), G2(NLEV,NLEV,NLEV,NLEV), F2(NLEV,NLEV,NLEV,NLEV), G3(nG3), F3(nG3)
integer(kind=byte), intent(out) :: idxG3(6,nG3)
integer(kind=iwp) :: iPrd, nCIP, nG3Mx
real(kind=wp), allocatable :: CIP(:)
integer(kind=iwp), parameter :: iState = 1

iPrd = CI_Lib_Prod_State(iState)
if (iPrd == iState) then
  call MKFG3_Core(.false.,mkF,CI,nCI,G1,F1,G2,F2,G3,F3,idxG3,NLEV,nG1,nG2,nG3)
else
  ! GAS: the reference in the relaxed space (zero outside the GAS space)
  nCIP = CI_Lib_Space(iPrd)%nCSF(CI_Lib_Space(iState)%STSym)
  call mma_allocate(CIP,nCIP,Label='CIP')
  call CI_Lib_Prod_Embed(iState,CI_Lib_Space(iState)%STSym,nCI,CI,nCIP,CIP)
  nG3Mx = nG3
  call MKFG3_Core(.true.,mkF,CIP,nCIP,G1,F1,G2,F2,G3,F3,idxG3,NLEV,nG1,nG2,nG3)
  if (CI_Verify('YES')) call Check_FG3()
  call mma_deallocate(CIP)
end if

contains

!> MOLCAS_CI_VERIFY=YES: compare with the products in the whole relaxed
!> space, which give all elements: those not in the list must be zero.
subroutine Check_FG3()

  integer(kind=iwp) :: i, iPass, k, n, nZero
  real(kind=wp) :: Dev
  integer(kind=byte), allocatable :: idx_(:,:)
  real(kind=wp), allocatable :: A(:), F1_(:,:), F2_(:,:,:,:), F3_(:), G1_(:,:), G2_(:,:,:,:), G3_(:)

  call mma_allocate(G1_,NLEV,NLEV,Label='G1_')
  call mma_allocate(F1_,NLEV,NLEV,Label='F1_')
  call mma_allocate(G2_,NLEV,NLEV,NLEV,NLEV,Label='G2_')
  call mma_allocate(F2_,NLEV,NLEV,NLEV,NLEV,Label='F2_')
  call mma_allocate(G3_,nG3Mx,Label='G3_')
  call mma_allocate(F3_,nG3Mx,Label='F3_')
  call mma_allocate(idx_,6,nG3Mx,Label='idx_')
  n = nG3Mx
  call MKFG3_Core(.false.,mkF,CIP,nCIP,G1_,F1_,G2_,F2_,G3_,F3_,idx_,NLEV,nG1,nG2,n)
  Dev = max(maxval(abs(G1-G1_)),maxval(abs(G2-G2_)))
  if (mkF) Dev = max(Dev,maxval(abs(F1-F1_)),maxval(abs(F2-F2_)))
  ! all elements in one array (the processes hold different ones)
  call mma_allocate(A,NLEV**6,Label='A')
  do iPass=1,2
    if ((iPass == 2) .and. (.not. mkF)) exit
    A(:) = Zero
    do i=1,nG3
      k = iPos(idxG3(:,i))
      A(k) = merge(G3(i),F3(i),iPass == 1)
    end do
    do i=1,n
      k = iPos(idx_(:,i))
      A(k) = A(k)-merge(G3_(i),F3_(i),iPass == 1)
    end do
    call GADGOP(A,NLEV**6,'+')
    Dev = max(Dev,maxval(abs(A)))
  end do
  nZero = n-nG3
  call GAIGOP_SCAL(nZero,'+')
  write(u6,'(1X,A,ES10.3,A,I0,A)') 'MKFG3, GAS: blocked against unblocked products, max. abs. difference',Dev,' (',nZero, &
                                   ' elements left out)'
  if (Dev > 1.0e-11_wp) call SysAbendMsg('MKFG3','the blocked products differ from the unblocked ones','')
  call mma_deallocate(G1_)
  call mma_deallocate(F1_)
  call mma_deallocate(G2_)
  call mma_deallocate(F2_)
  call mma_deallocate(G3_)
  call mma_deallocate(F3_)
  call mma_deallocate(idx_)
  call mma_deallocate(A)

end subroutine Check_FG3

!> The place of the element with the active indices idx in the full array.
function iPos(idx)

  integer(kind=iwp) :: iPos
  integer(kind=byte), intent(in) :: idx(6)
  integer(kind=iwp) :: k

  iPos = 0
  do k=1,6
    iPos = iPos*NLEV+int(idx(k),kind=iwp)-1
  end do
  iPos = iPos+1

end function iPos

end subroutine MKFG3
