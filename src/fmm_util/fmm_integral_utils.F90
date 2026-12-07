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

module fmm_integral_utils

use fmm_global_paras, only: fmm_basis, fmm_prim_batch
use Constants, only: One, Two, Half
use Definitions, only: wp, iwp

implicit none
private

public :: fmm_build_Ecoef1, fmm_build_Ecoef2, fmm_get_prim_batch

contains

!-------------------------------------------------------------------------------

subroutine fmm_get_prim_batch(basis,Ish,Jsh,batch,NPrim)

  type(fmm_basis), intent(in) :: basis
  integer(kind=iwp), intent(in) :: Ish, Jsh
  type(fmm_prim_batch), intent(out) :: batch(:)
  integer(kind=iwp), intent(out) :: NPrim
  integer(kind=iwp) :: I, IPrim1, IPrim2, J, JPrim1, JPrim2, JPTemp2
  real(kind=wp) :: Acentr(3), Bcentr(3), ExpA, ExpAR2, ExpB, ExpKAB, ExpP, ExpPI, P(3), R2AB, RAB(3)
  !fixme
  real(kind=wp), parameter :: ThrFac = -2.30258_wp*13

  Acentr(:) = basis%Centr(:,basis%KAtom(Ish))
  IPrim1 = basis%KStart(Ish)
  IPrim2 = IPrim1+basis%KontG(Ish)-1

  Bcentr(:) = basis%Centr(:,basis%KAtom(Jsh))
  JPrim1 = basis%KStart(Jsh)
  JPrim2 = JPrim1+basis%KontG(Jsh)-1

  RAB(:) = Acentr(:)-Bcentr(:)
  R2AB = dot_product(RAB,RAB)

  NPrim = 0
  do I=IPrim1,IPrim2
    ExpA = basis%Expnt(I)
    ExpAR2 = ExpA*R2AB
    JPTemp2 = JPrim2
    if (Ish == Jsh) JPTemp2 = I
    do J=JPrim1,JPTemp2
      ExpB = basis%Expnt(J)
      ExpP = ExpA+ExpB
      ExpPI = One/ExpP
      ExpKAB = -ExpAR2*ExpB*ExpPI
      if (ExpKAB >= ThrFac) then
        NPrim = NPrim+1
        batch(NPrim)%ExpntP = ExpP
        batch(NPrim)%ExpPHalf = Half*ExpPI
        batch(NPrim)%PreFactAB = exp(ExpKAB)
        batch(NPrim)%CCoefAB = basis%CCoef(I)*basis%CCoef(J)
        if ((Ish == Jsh) .and. (I /= J)) batch(NPrim)%CCoefAB = Two*batch(NPrim)%CCoefAB
        P(:) = (ExpA*Acentr(:)+ExpB*Bcentr(:))*ExpPI
        batch(NPrim)%P(:) = P(:)
        batch(NPrim)%PA(:) = P(:)-Acentr(:)
        batch(NPrim)%PB(:) = P(:)-Bcentr(:)
        !print *, 'ExpP:', ExpP
        !print *, 'PreFactAB:', batch(NPrim)%PreFactAB
        !print *, 'CCoefAB:', batch(NPrim)%CCoefAB
        !print *, 'CntrP:', batch(NPrim)%P
      end if
    end do
  end do

end subroutine fmm_get_prim_batch

!-------------------------------------------------------------------------------

subroutine fmm_build_Ecoef1(batch,NPrim,IAngl,JAngl,ECoefX,ECoefY,ECoefZ)

  type(fmm_prim_batch), intent(in) :: batch(:)
  integer(kind=iwp), intent(in) :: NPrim, IAngl, JAngl
  real(kind=wp), intent(out) :: ECoefX(0:,0:,0:,:), ECoefY(0:,0:,0:,:), ECoefZ(0:,0:,0:,:)
  integer(kind=iwp) :: I, IJ, It, J, JTemp
  real(kind=wp) :: ExpHalf(NPrim), PreFact(NPrim), PXAX(NPrim), PXBX(NPrim), PYAY(NPrim), PYBY(NPrim), PZAZ(NPrim), PZBZ(NPrim)

  ! o Generate E-coefficients (Hermite expansion coefficients) with the three-term recurrence relation

  PXAX(:) = batch(1:Nprim)%PA(1)
  PYAY(:) = batch(1:Nprim)%PA(2)
  PZAZ(:) = batch(1:Nprim)%PA(3)
  PXBX(:) = batch(1:Nprim)%PB(1)
  PYBY(:) = batch(1:Nprim)%PB(2)
  PZBZ(:) = batch(1:Nprim)%PB(3)
  ExpHalf(:) = batch(1:Nprim)%ExpPHalf
  PreFact(:) = batch(1:Nprim)%PreFactAB

  ! o E(0,0,0,NPrim), The prefactor is incorporated.

  ECoefX(0,0,0,1:NPrim) = One
  ECoefY(0,0,0,1:NPrim) = One
  ECoefZ(0,0,0,1:NPrim) = PreFact(1:NPrim)

  ! o Recurrence relation
  !   E(I,J,t,NPrim), 0 <= t <= I + J, IAngl >= JAngl

  if (IAngl == 0) return
  do I=1,IAngl
    JTemp = I
    if (I == IAngl) JTemp = JAngl
    do J=0,JTemp

      ! * Case of It = 0

      It = 0
      if (I+J <= 1) then
        do IJ=1,NPrim
          ECoefX(I,J,It,IJ) = PXAX(IJ)*ECoefX(I-1,J,It,IJ)
          ECoefY(I,J,It,IJ) = PYAY(IJ)*ECoefY(I-1,J,It,IJ)
          ECoefZ(I,J,It,IJ) = PZAZ(IJ)*ECoefZ(I-1,J,It,IJ)
        end do
      else
        do IJ=1,NPrim
          ECoefX(I,J,It,IJ) = PXAX(IJ)*ECoefX(I-1,J,It,IJ)+ECoefX(I-1,J,It+1,IJ)
          ECoefY(I,J,It,IJ) = PYAY(IJ)*ECoefY(I-1,J,It,IJ)+ECoefY(I-1,J,It+1,IJ)
          ECoefZ(I,J,It,IJ) = PZAZ(IJ)*ECoefZ(I-1,J,It,IJ)+ECoefZ(I-1,J,It+1,IJ)
        end do
      end if

      ! * Case of It >= 1

      do It=1,I+J
        if (It == I+J) then
          do IJ=1,NPrim
            ECoefX(I,J,It,IJ) = ExpHalf(IJ)*ECoefX(I-1,J,It-1,IJ)
            ECoefY(I,J,It,IJ) = ExpHalf(IJ)*ECoefY(I-1,J,It-1,IJ)
            ECoefZ(I,J,It,IJ) = ExpHalf(IJ)*ECoefZ(I-1,J,It-1,IJ)
          end do
        else if (It == I+J-1) then
          do IJ=1,NPrim
            ECoefX(I,J,It,IJ) = ExpHalf(IJ)*ECoefX(I-1,J,It-1,IJ)+PXAX(IJ)*ECoefX(I-1,J,It,IJ)
            ECoefY(I,J,It,IJ) = ExpHalf(IJ)*ECoefY(I-1,J,It-1,IJ)+PYAY(IJ)*ECoefY(I-1,J,It,IJ)
            ECoefZ(I,J,It,IJ) = ExpHalf(IJ)*ECoefZ(I-1,J,It-1,IJ)+PZAZ(IJ)*ECoefZ(I-1,J,It,IJ)
          end do
        else
          do IJ=1,NPrim
            ECoefX(I,J,It,IJ) = ExpHalf(IJ)*ECoefX(I-1,J,It-1,IJ)+PXAX(IJ)*ECoefX(I-1,J,It,IJ)+(It+1)*ECoefX(I-1,J,It+1,IJ)
            ECoefY(I,J,It,IJ) = ExpHalf(IJ)*ECoefY(I-1,J,It-1,IJ)+PYAY(IJ)*ECoefY(I-1,J,It,IJ)+(It+1)*ECoefY(I-1,J,It+1,IJ)
            ECoefZ(I,J,It,IJ) = ExpHalf(IJ)*ECoefZ(I-1,J,It-1,IJ)+PZAZ(IJ)*ECoefZ(I-1,J,It,IJ)+(It+1)*ECoefZ(I-1,J,It+1,IJ)
          end do
        end if
      end do

      if (I /= j) then

        ! * Case of It = 0

        It = 0
        if (I+J <= 1) then
          do IJ=1,NPrim
            ECoefX(J,I,It,IJ) = PXBX(IJ)*ECoefX(J,I-1,It,IJ)
            ECoefY(J,I,It,IJ) = PYBY(IJ)*ECoefY(J,I-1,It,IJ)
            ECoefZ(J,I,It,IJ) = PZBZ(IJ)*ECoefZ(J,I-1,It,IJ)
          end do
        else
          do IJ=1,NPrim
            ECoefX(J,I,It,IJ) = PXBX(IJ)*ECoefX(J,I-1,It,IJ)+ECoefX(J,I-1,It+1,IJ)
            ECoefY(J,I,It,IJ) = PYBY(IJ)*ECoefY(J,I-1,It,IJ)+ECoefY(J,I-1,It+1,IJ)
            ECoefZ(J,I,It,IJ) = PZBZ(IJ)*ECoefZ(J,I-1,It,IJ)+ECoefZ(J,I-1,It+1,IJ)
          end do
        end if

        ! * Case of It >= 1

        do It=1,I+J
          if (It == I+J) then
            do IJ=1,NPrim
              ECoefX(J,I,It,IJ) = ExpHalf(IJ)*ECoefX(J,I-1,It-1,IJ)
              ECoefY(J,I,It,IJ) = ExpHalf(IJ)*ECoefY(J,I-1,It-1,IJ)
              ECoefZ(J,I,It,IJ) = ExpHalf(IJ)*ECoefZ(J,I-1,It-1,IJ)
            end do
          else if (It == I+J-1) then
            do IJ=1,NPrim
              ECoefX(J,I,It,IJ) = ExpHalf(IJ)*ECoefX(J,I-1,It-1,IJ)+PXBX(IJ)*ECoefX(J,I-1,It,IJ)
              ECoefY(J,I,It,IJ) = ExpHalf(IJ)*ECoefY(J,I-1,It-1,IJ)+PYBY(IJ)*ECoefY(J,I-1,It,IJ)
              ECoefZ(J,I,It,IJ) = ExpHalf(IJ)*ECoefZ(J,I-1,It-1,IJ)+PZBZ(IJ)*ECoefZ(J,I-1,It,IJ)
            end do
          else
            do IJ=1,NPrim
              ECoefX(J,I,It,IJ) = ExpHalf(IJ)*ECoefX(J,I-1,It-1,IJ)+PXBX(IJ)*ECoefX(J,I-1,It,IJ)+(It+1)*ECoefX(J,I-1,It+1,IJ)
              ECoefY(J,I,It,IJ) = ExpHalf(IJ)*ECoefY(J,I-1,It-1,IJ)+PYBY(IJ)*ECoefY(J,I-1,It,IJ)+(It+1)*ECoefY(J,I-1,It+1,IJ)
              ECoefZ(J,I,It,IJ) = ExpHalf(IJ)*ECoefZ(J,I-1,It-1,IJ)+PZBZ(IJ)*ECoefZ(J,I-1,It,IJ)+(It+1)*ECoefZ(J,I-1,It+1,IJ)
            end do
          end if
        end do

      end if

    end do
  end do

end subroutine fmm_build_Ecoef1

!-------------------------------------------------------------------------------

subroutine fmm_build_Ecoef2(batch,NPrim,IAngl,JAngl,ECoefX,ECoefY,ECoefZ)

  type(fmm_prim_batch), intent(in) :: batch(:)
  integer(kind=iwp), intent(in) :: NPrim, IAngl, JAngl
  real(kind=wp), intent(out) :: ECoefX(0:,0:,0:,:), ECoefY(0:,0:,0:,:), ECoefZ(0:,0:,0:,:)
  integer(kind=iwp) :: I, IJ, It, J, JTemp
  real(kind=wp) :: ExpHalf(NPrim), PreFact(NPrim), PXAX(NPrim), PXBX(NPrim), PYAY(NPrim), PYBY(NPrim), PZAZ(NPrim), PZBZ(NPrim)

  ! o Generate E-coefficients (Hermite expansion coefficients) with the three-term recurrence relation

  PXAX(:) = batch(1:Nprim)%PA(1)
  PYAY(:) = batch(1:Nprim)%PA(2)
  PZAZ(:) = batch(1:Nprim)%PA(3)
  PXBX(:) = batch(1:Nprim)%PB(1)
  PYBY(:) = batch(1:Nprim)%PB(2)
  PZBZ(:) = batch(1:Nprim)%PB(3)
  ExpHalf(:) = batch(1:Nprim)%ExpPHalf
  PreFact(:) = batch(1:Nprim)%PreFactAB

  ! o E(0,0,0,NPrim), The prefactor is incorporated.

  ECoefX(0,0,0,1:NPrim) = One
  ECoefY(0,0,0,1:NPrim) = One
  ECoefZ(0,0,0,1:NPrim) = PreFact(1:NPrim)

  ! o Recurrence relation
  !   E(I,J,t,NPrim), 0 <= t <= I + J, IAngl >= JAngl

  if (JAngl == 0) return
  do J=1,JAngl
    JTemp = J
    if (J == JAngl) JTemp = IAngl
    do I=0,JTemp

      ! * Case of It = 0

      It = 0
      if (I+J <= 1) then
        do IJ=1,NPrim
          ECoefX(I,J,It,IJ) = PXBX(IJ)*ECoefX(I,j-1,It,IJ)
          ECoefY(I,J,It,IJ) = PYBY(IJ)*ECoefY(I,j-1,It,IJ)
          ECoefZ(I,J,It,IJ) = PZBZ(IJ)*ECoefZ(I,j-1,It,IJ)
        end do
      else
        do IJ=1,NPrim
          ECoefX(I,J,It,IJ) = PXBX(IJ)*ECoefX(I,j-1,It,IJ)+ECoefX(I,j-1,It+1,IJ)
          ECoefY(I,J,It,IJ) = PYBY(IJ)*ECoefY(I,j-1,It,IJ)+ECoefY(I,j-1,It+1,IJ)
          ECoefZ(I,J,It,IJ) = PZBZ(IJ)*ECoefZ(I,j-1,It,IJ)+ECoefZ(I,j-1,It+1,IJ)
        end do
      end if

      ! * Case of It >= 1

      do It=1,I+J
        if (It == I+J) then
          do IJ=1,NPrim
            ECoefX(I,J,It,IJ) = ExpHalf(IJ)*ECoefX(I,j-1,It-1,IJ)
            ECoefY(I,J,It,IJ) = ExpHalf(IJ)*ECoefY(I,j-1,It-1,IJ)
            ECoefZ(I,J,It,IJ) = ExpHalf(IJ)*ECoefZ(I,j-1,It-1,IJ)
          end do
        else if (It == I+J-1) then
          do IJ=1,NPrim
            ECoefX(I,J,It,IJ) = ExpHalf(IJ)*ECoefX(I,j-1,It-1,IJ)+PXBX(IJ)*ECoefX(I,j-1,It,IJ)
            ECoefY(I,J,It,IJ) = ExpHalf(IJ)*ECoefY(I,j-1,It-1,IJ)+PYBY(IJ)*ECoefY(I,j-1,It,IJ)
            ECoefZ(I,J,It,IJ) = ExpHalf(IJ)*ECoefZ(I,j-1,It-1,IJ)+PZBZ(IJ)*ECoefZ(I,j-1,It,IJ)
          end do
        else
          do IJ=1,NPrim
            ECoefX(I,J,It,IJ) = ExpHalf(IJ)*ECoefX(I,j-1,It-1,IJ)+PXBX(IJ)*ECoefX(I,j-1,It,IJ)+(It+1)*ECoefX(I,j-1,It+1,IJ)
            ECoefY(I,J,It,IJ) = ExpHalf(IJ)*ECoefY(I,j-1,It-1,IJ)+PYBY(IJ)*ECoefY(I,j-1,It,IJ)+(It+1)*ECoefY(I,j-1,It+1,IJ)
            ECoefZ(I,J,It,IJ) = ExpHalf(IJ)*ECoefZ(I,j-1,It-1,IJ)+PZBZ(IJ)*ECoefZ(I,j-1,It,IJ)+(It+1)*ECoefZ(I,j-1,It+1,IJ)
          end do
        end if
      end do

      if (I /= j) then

        ! * Case of It = 0

        It = 0
        if (I+J <= 1) then
          do IJ=1,NPrim
            ECoefX(J,I,It,IJ) = PXAX(IJ)*ECoefX(J-1,I,It,IJ)
            ECoefY(J,I,It,IJ) = PYAY(IJ)*ECoefY(J-1,I,It,IJ)
            ECoefZ(J,I,It,IJ) = PZAZ(IJ)*ECoefZ(J-1,I,It,IJ)
          end do
        else
          do IJ=1,NPrim
            ECoefX(J,I,It,IJ) = PXAX(IJ)*ECoefX(J-1,I,It,IJ)+ECoefX(J-1,I,It+1,IJ)
            ECoefY(J,I,It,IJ) = PYAY(IJ)*ECoefY(J-1,I,It,IJ)+ECoefY(J-1,I,It+1,IJ)
            ECoefZ(J,I,It,IJ) = PZAZ(IJ)*ECoefZ(J-1,I,It,IJ)+ECoefZ(J-1,I,It+1,IJ)
          end do
        end if

        ! * Case of It >= 1

        do It=1,I+J
          if (It == I+J) then
            do IJ=1,NPrim
              ECoefX(J,I,It,IJ) = ExpHalf(IJ)*ECoefX(J-1,I,It-1,IJ)
              ECoefY(J,I,It,IJ) = ExpHalf(IJ)*ECoefY(J-1,I,It-1,IJ)
              ECoefZ(J,I,It,IJ) = ExpHalf(IJ)*ECoefZ(J-1,I,It-1,IJ)
            end do
          else if (It == I+J-1) then
            do IJ=1,NPrim
              ECoefX(J,I,It,IJ) = ExpHalf(IJ)*ECoefX(J-1,I,It-1,IJ)+PXAX(IJ)*ECoefX(J-1,I,It,IJ)
              ECoefY(J,I,It,IJ) = ExpHalf(IJ)*ECoefY(J-1,I,It-1,IJ)+PYAY(IJ)*ECoefY(J-1,I,It,IJ)
              ECoefZ(J,I,It,IJ) = ExpHalf(IJ)*ECoefZ(J-1,I,It-1,IJ)+PZAZ(IJ)*ECoefZ(J-1,I,It,IJ)
            end do
          else
            do IJ=1,NPrim
              ECoefX(J,I,It,IJ) = ExpHalf(IJ)*ECoefX(J-1,I,It-1,IJ)+PXAX(IJ)*ECoefX(J-1,I,It,IJ)+(It+1)*ECoefX(J-1,I,It+1,IJ)
              ECoefY(J,I,It,IJ) = ExpHalf(IJ)*ECoefY(J-1,I,It-1,IJ)+PYAY(IJ)*ECoefY(J-1,I,It,IJ)+(It+1)*ECoefY(J-1,I,It+1,IJ)
              ECoefZ(J,I,It,IJ) = ExpHalf(IJ)*ECoefZ(J-1,I,It-1,IJ)+PZAZ(IJ)*ECoefZ(J-1,I,It,IJ)+(It+1)*ECoefZ(J-1,I,It+1,IJ)
            end do
          end if
        end do

      end if

    end do
  end do

end subroutine fmm_build_Ecoef2

!-------------------------------------------------------------------------------

end module fmm_integral_utils
