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
! Copyright (C) 1986,1995, Bernd Artur Hess                            *
!               2005, Jesper Wisborg Krogh                             *
!***********************************************************************

subroutine Even3r(N,V,G,E,A,R,TT,AUXF,AUXH,VEXTT,PVPT,RE1R,W1W1)
!AUXF, RE1R   Scratch
!VEXTT, PVPT  Input
!AUXH, W1W1   Input/Scratch

use Index_Functions, only: nTri_Elem
use Constants, only: Zero, Half
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: N
real(kind=wp), intent(out) :: V(nTri_Elem(N)), G(nTri_Elem(N)), AUXF(N,N), RE1R(N,N)
real(kind=wp), intent(in) :: E(N), A(N), R(N), TT(N), VEXTT(nTri_Elem(N)), PVPT(nTri_Elem(N))
real(kind=wp), intent(inout) :: AUXH(N,N), W1W1(N,N)
integer(kind=iwp) :: I, IE, IJ, J, M

! CONSTRUCT RE1R

!write(u6,*) 'Hello from Even3R'
call xflush(u6)
call DKRE1R(A,R,TT,V,G,RE1R,VEXTT,PVPT,N)

M = N
IJ = 0
do I=1,N
  do J=1,I
    IJ = IJ+1
    V(IJ) = VEXTT(IJ)/(E(I)+E(J))
    G(IJ) = PVPT(IJ)/(E(I)+E(J))
  end do
end do

! W1*W1*E1

! 1/2 E1*W1*W1 + 1/2 W1*W1*E1

do J=1,N
  do I=1,N
    AUXF(I,J) = Half*AUXH(I,J)
  end do
end do
AUXH(:,:) = Zero
call CpLabr(W1W1,AUXF,N,N,N,M,M,AUXH,M,IE)
call CpLabr(AUXF,W1W1,N,N,N,M,M,AUXH,M,IE)

! W1*E1*W1 TERM

IJ = 0
do I=1,N
  do J=1,I
    IJ = IJ+1
    AUXF(I,J) = A(I)*R(I)*G(IJ)*A(J)/R(J)/TT(J)*Half
    AUXF(J,I) = A(J)*R(J)*G(IJ)*A(I)/R(I)/TT(I)*Half
  end do
end do
W1W1(:,:) = Zero
call CpLabr(AUXF,RE1R,N,N,N,M,M,W1W1,M,IE)
IJ = 0
do I=1,N
  do J=1,I
    IJ = IJ+1
    AUXF(I,J) = -A(I)*V(IJ)*A(J)
    AUXF(J,I) = -A(J)*V(IJ)*A(I)
  end do
end do
call CpLabr(W1W1,AUXF,N,N,N,M,M,AUXH,M,IE)

IJ = 0
do I=1,N
  do J=1,I
    IJ = IJ+1
    AUXF(I,J) = A(I)*V(IJ)*A(J)
    AUXF(J,I) = A(J)*V(IJ)*A(I)
  end do
end do
W1W1(:,:) = Zero
call CpLabr(AUXF,RE1R,N,N,N,M,M,W1W1,M,IE)
IJ = 0
do I=1,N
  do J=1,I
    IJ = IJ+1
    AUXF(I,J) = -A(I)/R(I)*G(IJ)*A(J)*R(J)/TT(I)*Half
    AUXF(J,I) = -A(J)/R(J)*G(IJ)*A(I)*R(I)/TT(J)*Half
  end do
end do
call CpLabr(W1W1,AUXF,N,N,N,M,M,AUXH,M,IE)

IJ = 0
do I=1,N
  do J=1,I
    IJ = IJ+1
    AUXF(I,J) = A(I)*V(IJ)*A(J)
    AUXF(J,I) = A(J)*V(IJ)*A(I)
  end do
end do
W1W1(:,:) = Zero
call CpLabr(AUXF,RE1R,N,N,N,M,M,W1W1,M,IE)
IJ = 0
do I=1,N
  do J=1,I
    IJ = IJ+1
    AUXF(I,J) = A(I)*V(IJ)*A(J)
    AUXF(J,I) = A(J)*V(IJ)*A(I)
  end do
end do
call CpLabr(W1W1,AUXF,N,N,N,M,M,AUXH,M,IE)

IJ = 0
do I=1,N
  do J=1,I
    IJ = IJ+1
    AUXF(I,J) = A(I)*R(I)*G(IJ)*A(J)/R(J)/TT(J)*Half
    AUXF(J,I) = A(J)*R(J)*G(IJ)*A(I)/R(I)/TT(I)*Half
  end do
end do
W1W1(:,:) = Zero
call CpLabr(AUXF,RE1R,N,N,N,M,M,W1W1,M,IE)
IJ = 0
do I=1,N
  do J=1,I
    IJ = IJ+1
    AUXF(I,J) = A(I)/R(I)*G(IJ)*A(J)*R(J)/TT(I)*Half
    AUXF(J,I) = A(J)/R(J)*G(IJ)*A(I)*R(I)/TT(J)*Half
  end do
end do
call CpLabr(W1W1,AUXF,N,N,N,M,M,AUXH,M,IE)

! SYMMETRISIEREN

IJ = 0
do I=1,N
  do J=1,I
    IJ = IJ+1
    G(IJ) = Half*(AUXH(I,J)+AUXH(J,I))
  end do
end do

end subroutine Even3r
