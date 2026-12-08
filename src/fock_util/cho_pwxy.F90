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
! Copyright (C) Francesco Aquilante                                    *
!               2026, Roland Lindh                                     *
!***********************************************************************

!***********************************************************************
! Module Cho_PWXY: the (pw|xy) integrals from Cholesky vectors (p general, w, x, y active):
!
!   (wa|xy) = sum_J L(wa,J) L(xy,J)                       (PWXY_Acc, over the batches of vectors)
!   (pw|xy) = sum_a C(a,p) (wa|xy)                        (PWXY_Tra, once at the end)
!
! with L(wa,J) the half-transformed vectors (w active, a AO) and L(xy,J) the fully transformed
! ones, x <= y in symmetry and lower triangle (x >= y) within one symmetry (iSwap = 5 storage).
! Layout of the result W_PWXY (as required by RASSCF / GET_TUVX): for each sym(p), sym(w) and
! sym(x) <= sym(y) with sym(x) = sym(p) sym(w) sym(y), a block p = 1..nP(sym(p)),
! w = 1..nA(sym(w)) (p fastest), for each pair xy (triangle if sym(x) = sym(y)); the blocks follow
! the loop order sym(p), sym(w), sym(y) (see PWXY_Size).
! The former CHO_eval_waxy (F. Aquilante), split into the accumulation and the transformation,
! with all dimensions as arguments.
!***********************************************************************

module Cho_PWXY

use Symmetry_Info, only: Mul
use Data_Structures, only: DSBA_Type, SBA_Type, twxy_Type
use BLAS_wrappers, only: dgemm_
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
private

public :: PWXY_Acc, PWXY_Size, PWXY_Tra

contains

!***********************************************************************
function PWXY_Size(nSym,nP,nA)
! Number of (pw|xy) integrals for nP(iS) general and nA(iS) active orbitals per irrep (also the
! size of W_PWXY), with the offsets of the blocks in the loop order of PWXY_Tra.

  integer(kind=iwp) :: PWXY_Size
  integer(kind=iwp), intent(in) :: nSym, nP(8), nA(8)
  integer(kind=iwp) :: Off(8,8,8)

  call PWXY_Offsets(nSym,nP,nA,Off,PWXY_Size)

end function PWXY_Size

!***********************************************************************
subroutine PWXY_Offsets(nSym,nP,nA,Off,nTot)
! Offsets Off(sym(p),sym(w),sym(x)) of the blocks of W_PWXY and their total number nTot.
! The strict loop order is required by GET_TUVX.

  integer(kind=iwp), intent(in) :: nSym, nP(8), nA(8)
  integer(kind=iwp), intent(out) :: Off(8,8,8), nTot
  integer(kind=iwp) :: ijSym, iSymp, iSymw, iSymx, iSymy, kl_Orb_pairs

  Off(:,:,:) = 0
  nTot = 0
  do iSymp=1,nSym
    do iSymw=1,nSym
      ijSym = Mul(iSymp,iSymw)
      do iSymy=1,nSym
        iSymx = Mul(ijSym,iSymy)
        if (iSymx <= iSymy) then
          kl_Orb_pairs = nA(iSymy)*nA(iSymx)+min(0,ijSym-2)*nA(iSymy)*(nA(iSymx)-1)/2
          Off(iSymp,iSymw,iSymx) = nTot
          nTot = nTot+nP(iSymp)*nA(iSymw)*kl_Orb_pairs
        end if
      end do
    end do
  end do

end subroutine PWXY_Offsets

!***********************************************************************
subroutine PWXY_Acc(Scr,ChoV1,ChoV2,JSYM,nSym,NumV)
! (wa|xy) = (wa|xy) + sum_J L(wa,J) L(xy,J) for the NumV vectors of symmetry JSYM of one batch.
!   Scr    (inout)  (wa|xy) per symmetry block (Scr%SB(sym(w),sym(x))%A(wa,xy)), twxy storage
!   ChoV1  (in)     L(w,a,J) (iSwap = 0), ChoV2 (in) L(xy,J) (iSwap = 5)
!   JSYM, nSym, NumV (in)

  type(twxy_Type), intent(inout) :: Scr
  type(SBA_Type), intent(in) :: ChoV1, ChoV2
  integer(kind=iwp), intent(in) :: JSYM, nSym, NumV
  integer(kind=iwp) :: iSyma, iSymw, iSymx, iSymy, Nwa, Nxy

  if (NumV < 1) return
  do iSymy=1,nSym
    iSymx = Mul(iSymy,JSYM)
    Nxy = 0
    if (associated(ChoV2%SB(iSymx)%A2)) Nxy = size(ChoV2%SB(iSymx)%A2,1,kind=iwp)
    if ((iSymx > iSymy) .or. (Nxy <= 0)) cycle
    do iSyma=1,nSym
      iSymw = Mul(iSyma,JSYM)
      Nwa = size(ChoV1%SB(iSymw)%A3,1,kind=iwp)*size(ChoV1%SB(iSymw)%A3,2,kind=iwp)
      if (Nwa <= 0) cycle
      call DGEMM_('N','T',Nwa,Nxy,NumV,ONE,ChoV1%SB(iSymw)%A3,Nwa,ChoV2%SB(iSymx)%A2,Nxy,ONE,Scr%SB(iSymw,iSymx)%A,Nwa)
    end do
  end do

end subroutine PWXY_Acc

!***********************************************************************
subroutine PWXY_Tra(Scr,W_PWXY,P,iP0,nP,nA,nBas,nSym,JSYM)
! (pw|xy) = sum_a C(a,p) (wa|xy) for the symmetry blocks with sym(x) sym(y) = JSYM, written into
! W_PWXY in the layout of the module header.
!   Scr     (in)   (wa|xy) from PWXY_Acc
!   W_PWXY  (inout)  size PWXY_Size(nSym,nP,nA); the blocks of this JSYM are overwritten
!   P       (in)   orbitals: column iP0(iS)+p of P%SB(iS), nBas(iS) rows, is orbital p
!   iP0, nP, nA, nBas (in)  per irrep; nSym, JSYM (in)

  type(twxy_Type), intent(in) :: Scr
  real(kind=wp), intent(inout) :: W_PWXY(:)
  type(DSBA_Type), intent(in) :: P
  integer(kind=iwp), intent(in) :: iP0(8), nP(8), nA(8), nBas(8), nSym, JSYM
  integer(kind=iwp) :: ipMpw, iS, iSyma, iSymw, iSymx, iSymy, ixy, nAob_w, nBas_a, nOrb_a, Npw, nTot, Nxy, Off(8,8,8)

  call PWXY_Offsets(nSym,nP,nA,Off,nTot)
  do iSymy=1,nSym
    iSymx = Mul(iSymy,JSYM)
    if (iSymx > iSymy) cycle
    Nxy = nA(iSymx)*nA(iSymy)+min(0,JSYM-2)*nA(iSymx)*(nA(iSymy)-1)/2
    do iSymw=1,nSym
      iSyma = Mul(iSymw,JSYM) ! = sym(p)
      Npw = nP(iSyma)*nA(iSymw)
      if (Npw == 0) cycle
      iS = 1+nBas(iSyma)*iP0(iSyma)
      nBas_a = max(nBas(iSyma),1)
      nAob_w = max(nA(iSymw),1)
      nOrb_a = max(nP(iSyma),1)
      do ixy=1,Nxy
        ipMpw = Off(iSyma,iSymw,iSymx)+1+Npw*(ixy-1)
        ! M(p,w)[xy] = sum_a C(a,p) * M(w,a)[xy]
        call DGEMM_('T','T',nP(iSyma),nA(iSymw),nBas(iSyma),ONE,P%SB(iSyma)%A1(iS:),nBas_a,Scr%SB(iSymw,iSymx)%A(:,ixy),nAob_w, &
                    ZERO,W_PWXY(ipMpw:),nOrb_a)
      end do
    end do
  end do

end subroutine PWXY_Tra

end module Cho_PWXY
