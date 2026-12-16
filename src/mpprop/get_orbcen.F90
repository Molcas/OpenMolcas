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

subroutine Get_OrbCen(nPrim,NORBI,Q_MltPl,RCHC,CENTX,CENTY,CENTZ,oCof)
!EB subroutine Get_OrbCen(nPrim,nBas,NORBI,Q_MltPl,RCHC,

use Index_Functions, only: nTri_Elem
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nPrim, NORBI
real(kind=wp), intent(in) :: Q_MltPl(nTri_Elem(nPrim)), CENTX(nTri_Elem(nPrim)), CENTY(nTri_Elem(nPrim)), CENTZ(nTri_Elem(nPrim)), &
                             oCof(NORBI,nPrim)
real(kind=wp), intent(out) :: RCHC(3,NORBI)
integer(kind=iwp) :: I, J, JK, K
real(kind=wp) :: OOQ, QMIN, QPOS
real(kind=wp), allocatable :: RCMI(:,:), RCPO(:,:)

! CALCULATE A CENTER OF CHARGE FOR EACH MOLECULAR ORBITAL

call mma_allocate(RCPO,3,NORBI,label='RCPO')
call mma_allocate(RCMI,3,NORBI,label='RCMI')

RCPO(:,:) = Zero
RCMI(:,:) = Zero
do I=1,NORBI
  QPOS = Zero
  QMIN = Zero
  JK = 0
  do J=1,nPrim
    do K=1,J
      JK = JK+1

      ! THE WEIGHTED AVERAGE OF THE POSITIVE AND NEGATIVE CONTRIBUTIONS

      OOQ = OCOF(I,J)*OCOF(I,K)*Q_MltPl(JK)*Two
      if (OOQ >= Zero) then
        QPOS = QPOS+OOQ
        RCPO(1,I) = RCPO(1,I)+OOQ*CENTX(JK)
        RCPO(2,I) = RCPO(2,I)+OOQ*CENTY(JK)
        RCPO(3,I) = RCPO(3,I)+OOQ*CENTZ(JK)
      else
        QMIN = QMIN+OOQ
        RCMI(1,I) = RCMI(1,I)+OOQ*CENTX(JK)
        RCMI(2,I) = RCMI(2,I)+OOQ*CENTY(JK)
        RCMI(3,I) = RCMI(3,I)+OOQ*CENTZ(JK)
      end if
    end do
    OOQ = OCOF(I,J)*OCOF(I,J)*Q_MltPl(JK)
    if (OOQ >= Zero) then
      QPOS = QPOS-OOQ
      RCPO(1,I) = RCPO(1,I)-OOQ*CENTX(JK)
      RCPO(2,I) = RCPO(2,I)-OOQ*CENTY(JK)
      RCPO(3,I) = RCPO(3,I)-OOQ*CENTZ(JK)
    else
      QMIN = QMIN-OOQ
      RCMI(1,I) = RCMI(1,I)-OOQ*CENTX(JK)
      RCMI(2,I) = RCMI(2,I)-OOQ*CENTY(JK)
      RCMI(3,I) = RCMI(3,I)-OOQ*CENTZ(JK)
    end if
  end do
  RCHC(:,I) = (RCPO(:,I)-RCMI(:,I))/(QPOS-QMIN)
end do

call mma_deallocate(RCPO)
call mma_deallocate(RCMI)

!EB 96 format(I5,3ES15.8)

end subroutine Get_OrbCen
