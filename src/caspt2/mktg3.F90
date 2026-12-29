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

subroutine MKTG3(LSYM1,LSYM2,CI1,CI2,OVL,TG1,TG2,NTG3,TG3)
! Procedure for computing 1-body, 2-body, and 3-body transition
! density elements with active indices only.

! In: Wave functions CI1, with symmetry LSYM1, and CI2, with
!  symmetry LSYM2. GAS reference: the products are evaluated in its
!  relaxed space (CI_Lib_Prod_State), which makes them exact.
!
! Out: Transition density matrices, denoted here TG1, TG2 and TG3.
! Storage: TG1 and TG2 are simple two- and four-index arrays, and
! includes also such zeroes that are implied by symmetry.
! But TG3 is quite large, and while it is stored with zeroes, it
! is made more compact by the following addressing:

! <Psi1|E_tuvxyz|Psi2> is stored in TG3(ITG3) where
!    ITG3= nTri3_Elem(i-1) + nTri_Elem(j-1) + k
!     i  = max(tu,vx,yz)
!     j  = mid(tu,vx,yz)
!     k  = min(tu,vx,yz)
! tu stands for the pair index tu= t + NASHT*(u-1), etc., and t is
! the usual active orbital number, when they are enumerated across
! all the symmetries (The "absolute" active index).

use CI_Lib_Core, only: CI_Lib_Prod_Embed, CI_Lib_Prod_State
use CI_Lib_Info, only: CI_Lib_Space
use CI_Verify_Options, only: CI_Verify
use caspt2_module, only: MxCI, NASHT, nSym
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: LSYM1, LSYM2, NTG3
real(kind=wp), intent(in) :: CI1(MXCI), CI2(MXCI)
real(kind=wp), intent(out) :: OVL, TG1(NASHT,NASHT), TG2(NASHT,NASHT,NASHT,NASHT), TG3(NTG3)
integer(kind=iwp) :: iPrd, MXP
real(kind=wp), allocatable :: CIP1(:), CIP2(:)
integer(kind=iwp), parameter :: iState = 1

iPrd = CI_Lib_Prod_State(iState)
if (iPrd == iState) then
  call MKTG3_Core(.false.,LSYM1,LSYM2,MXCI,CI1,CI2,OVL,TG1,TG2,NTG3,TG3)
else
  ! GAS: both vectors in the relaxed space (zero outside the GAS space)
  MXP = maxval(CI_Lib_Space(iPrd)%nCSF(1:nSym))
  call mma_allocate(CIP1,MXP,Label='CIP1')
  call mma_allocate(CIP2,MXP,Label='CIP2')
  CIP1(:) = Zero
  CIP2(:) = Zero
  call CI_Lib_Prod_Embed(iState,LSYM1,CI_Lib_Space(iState)%nCSF(LSYM1),CI1,CI_Lib_Space(iPrd)%nCSF(LSYM1),CIP1)
  call CI_Lib_Prod_Embed(iState,LSYM2,CI_Lib_Space(iState)%nCSF(LSYM2),CI2,CI_Lib_Space(iPrd)%nCSF(LSYM2),CIP2)
  call MKTG3_Core(.true.,LSYM1,LSYM2,MXP,CIP1,CIP2,OVL,TG1,TG2,NTG3,TG3)
  if (CI_Verify('YES')) call Check_TG3()
  call mma_deallocate(CIP1)
  call mma_deallocate(CIP2)
end if

contains

!> MOLCAS_CI_VERIFY=YES: compare with the products in the whole relaxed space.
subroutine Check_TG3()

  real(kind=wp) :: Dev, OVL_
  real(kind=wp), allocatable :: TG1_(:,:), TG2_(:,:,:,:), TG3_(:)

  call mma_allocate(TG1_,NASHT,NASHT,Label='TG1_')
  call mma_allocate(TG2_,NASHT,NASHT,NASHT,NASHT,Label='TG2_')
  call mma_allocate(TG3_,NTG3,Label='TG3_')
  call MKTG3_Core(.false.,LSYM1,LSYM2,MXP,CIP1,CIP2,OVL_,TG1_,TG2_,NTG3,TG3_)
  Dev = max(abs(OVL-OVL_),maxval(abs(TG1-TG1_)),maxval(abs(TG2-TG2_)),maxval(abs(TG3-TG3_)))
  write(u6,'(1X,A,ES10.3)') 'MKTG3, GAS: blocked against unblocked products, max. abs. difference',Dev
  if (Dev > 1.0e-11_wp) call SysAbendMsg('MKTG3','the blocked products differ from the unblocked ones','')
  call mma_deallocate(TG1_)
  call mma_deallocate(TG2_)
  call mma_deallocate(TG3_)

end subroutine Check_TG3

end subroutine MKTG3
