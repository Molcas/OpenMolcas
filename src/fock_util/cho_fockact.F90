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
! Copyright (C) Mickael G. Delcey                                      *
!               2026, Roland Lindh                                     *
!***********************************************************************

!***********************************************************************
! Module Cho_FockAct: the active-space Fock matrix terms from the active half-transformed
! Cholesky/RI vectors L(v,b,J) (v active, b AO), for one batch of JNUM vectors of symmetry JSYM:
!
!   L(v,w,J)  = sum_b L(v,b,J) C(w,b)                       (FockAct_Tra)
!   F(rs)    += -FactCI * sum_J L(rs,J) sum_vw L(v,w,J) D(v,w)  (FockAct_Coul, Coulomb, JSYM = 1)
!   L~(v,w,J) = sum_xy G2(vw,xy) L(x,y,J)                   (FockAct_G2)
!   Q(b,w)   += sum_vJ L(v,b,J) L~(v,w,J)                    (FockAct_QAcc)
!   L(b,v,J)' = sum_v' L(v',b,J) D(v',v)                     (FockAct_ExchHalf)
!   K(a,b)   += -FactXI * sum_vJ L(a,v,J)' L(v,b,J)          (FockAct_ExchAcc, exchange)
!
! FockAct_Batch: the whole active block of MCLR (ChoFock) for one batch, in one fixed order, from
! the half and fully transformed vectors of the active set and (optionally) of its kappa-rotated
! set (made by the caller, e.g. LK_Act_Tr1 and FockAct_Tra: this module does not transform):
! the active Fock matrix terms (J in reduced storage, K), Q, the one-index transformed Q~ and the
! (tu|v~w) integrals.
!
! The terms are exact (no LK screening). Used by the Fock_Build extra Ext_FockAct (LK backend,
! Fock_Build_LK; MCLR ChoFock through module Cho_MCLR_Fock: MCLR_Fock_LK with LK for the inactive
! part, MCLR_FockAct_LK for FockGen from the stored active vectors).
! Layouts (type SBA_Type, Allocate_DT(L,nAsh,nX,JNUM,JSYM,nSym,0)): block SB(iSymv) holds
! A3(nAsh(iSymv),nX(iSymb),JNUM) with iSymb = Mul(iSymv,JSYM); L(v,b,J) has nX = nBas, L(v,w,J)
! and L~(v,w,J) have nX = nAsh, L(b,v,J)' is stored in an nAsh x nBas block as nBas(iSymb) x
! nAsh(iSymv) (leading dimension nBas). C, D (DSBA_Type): C%SB(iS)%A2(nAsh(iS),nBas(iS)) (active
! orbitals, orbital index first), D%SB(iS)%A2(nAsh(iS),nAsh(iS)). Q%SB(iS)%A2(nBas(iS),nAsh(iS)),
! K%SB(iS)%A2(nBas(iS),nBas(iS)). G2: blocks at the offsets iASQ of FockAct_G2Off, each block
! (iSymv,iSymw,iSymx) a matrix G2(v w, x y) with v fastest, w, then x, y (the unfolded 2-RDM of
! the MCLR callers).
!***********************************************************************

module Cho_FockAct

use Symmetry_Info, only: Mul
use Data_Structures, only: Allocate_DT, Deallocate_DT, DSBA_Type, G2_Type, SBA_Type
use BLAS_wrappers, only: dgemm_, dgemv_
use Constants, only: Zero, One, Two
use Definitions, only: wp, iwp

implicit none
private

! options of FockAct_VecIO (the dDaFile codes)
integer(kind=iwp), parameter :: VecIO_Write = 1, VecIO_Read = 2

public :: FockAct_Batch, FockAct_Coul, FockAct_ExchAcc, FockAct_ExchHalf, FockAct_G2, FockAct_G2Off, FockAct_QAcc, FockAct_Tra, &
          FockAct_VecIO, VecIO_Read, VecIO_Write

contains

!***********************************************************************
subroutine FockAct_G2Off(nSym,nAsh,iASQ,nG2)
! Offsets iASQ(iSym,jSym,kSym) of the symmetry blocks of the unfolded 2-RDM G2 (layout in the
! module header), in the loop order sym(ij), sym(i), sym(k) of the MCLR callers, and its size nG2.

  integer(kind=iwp), intent(in) :: nSym, nAsh(8)
  integer(kind=iwp), intent(out) :: iASQ(8,8,8), nG2
  integer(kind=iwp) :: ijSym, iOff, iSym, jSym, kSym, lSym

  iASQ(:,:,:) = 0
  iOff = 0
  do ijSym=1,nSym
    do iSym=1,nSym
      jSym = Mul(iSym,ijSym)
      do kSym=1,nSym
        lSym = Mul(kSym,ijSym)
        iASQ(iSym,jSym,kSym) = iOff
        iOff = iOff+nAsh(iSym)*nAsh(jSym)*nAsh(kSym)*nAsh(lSym)
      end do
    end do
  end do
  nG2 = iOff

end subroutine FockAct_G2Off

!***********************************************************************
subroutine FockAct_VecIO(iOpt,Lu,iAdr0,Lvb,JVEC,JSYM,nSym,nAsh,nBas,JNUM,NumCho)
! Writes (iOpt = VecIO_Write) or reads (iOpt = VecIO_Read) the half-transformed active vectors L(v,b,J) of the batch
! J = JVEC..JVEC+JNUM-1 to/from the cache file Lu (= LuAChoVec(JSYM) of MCLR), from address iAdr0 on (the words
! before it hold the header of the cache): per symmetry block iSymv = Mul(iSymb,JSYM) in the order iSymb = 1..nSym,
! all NumCho vectors of a block contiguous, nAsh(iSymv)*nBas(iSymb) elements per vector.
!   iAdr0 (in) the address of the first vector; Lvb (inout: in for VecIO_Write, out for VecIO_Read), layout in the
!   module header

  integer(kind=iwp), intent(in) :: iOpt, Lu, iAdr0, JVEC, JSYM, nSym, nAsh(8), nBas(8), JNUM, NumCho
  type(SBA_Type), intent(inout) :: Lvb
  integer(kind=iwp) :: iAdr, iOff, iSymb, iSymv, lVec

  iOff = iAdr0
  do iSymb=1,nSym
    iSymv = Mul(iSymb,JSYM)
    lVec = nAsh(iSymv)*nBas(iSymb)*JNUM
    iAdr = (JVEC-1)*nAsh(iSymv)*nBas(iSymb)+iOff
    call dDaFile(Lu,iOpt,Lvb%SB(iSymv)%A3,lVec,iAdr)
    iOff = iOff+nAsh(iSymv)*nBas(iSymb)*NumCho
  end do

end subroutine FockAct_VecIO

!***********************************************************************
subroutine FockAct_Tra(Lvb,C,Lvw,JSYM,nSym,nAsh,nBas,JNUM)
! Active-active transformation L(v,w,J) = sum_b L(v,b,J) C(w,b), one DGEMM per vector.
!   Lvb (in), Lvw (inout: blocks with active orbitals are overwritten); C (in); see the header.

  type(SBA_Type), intent(in) :: Lvb
  type(DSBA_Type), intent(in) :: C
  type(SBA_Type), intent(inout) :: Lvw
  integer(kind=iwp), intent(in) :: JSYM, nSym, nAsh(8), nBas(8), JNUM
  integer(kind=iwp) :: iSymb, iSymv, JVC, NAv, NAw

  do iSymb=1,nSym
    iSymv = Mul(JSYM,iSymb)
    NAv = nAsh(iSymv)
    NAw = nAsh(iSymb)
    if (NAv*NAw == 0) cycle
    do JVC=1,JNUM
      call DGEMM_('N','T',NAv,NAw,nBas(iSymb),One,Lvb%SB(iSymv)%A3(:,:,JVC),NAv,C%SB(iSymb)%A2,NAw,Zero, &
                  Lvw%SB(iSymv)%A3(:,:,JVC),NAv)
    end do
  end do

end subroutine FockAct_Tra

!***********************************************************************
subroutine FockAct_Coul(Lvw,D,Lrs,nRS,FactCI,Frs,JSYM,nSym,nAsh,JNUM)
! Coulomb term of the active Fock matrix in the reduced-set basis (only JSYM = 1):
!   V(J) = sum_vw L(v,w,J) D(v,w),  Frs(rs) = Frs(rs) - FactCI * sum_J Lrs(rs,J) V(J)
!   Lvw, D (in); Lrs(nRS,JNUM) (in) the vectors in the reduced set; Frs(nRS) (inout)

  use stdalloc, only: mma_allocate, mma_deallocate

  type(SBA_Type), intent(in) :: Lvw
  type(DSBA_Type), intent(in) :: D
  integer(kind=iwp), intent(in) :: nRS, JSYM, nSym, nAsh(8), JNUM
  real(kind=wp), intent(in) :: Lrs(nRS,JNUM), FactCI
  real(kind=wp), intent(inout) :: Frs(nRS)
  integer(kind=iwp) :: iSymb, iSymv, NAv, NAw
  real(kind=wp), allocatable :: VJ(:)

  if (JSYM /= 1) return
  call mma_allocate(VJ,JNUM,Label='VJ')
  VJ(:) = Zero
  do iSymb=1,nSym
    iSymv = Mul(JSYM,iSymb)
    NAv = nAsh(iSymv)
    NAw = nAsh(iSymb)
    if (NAv*NAw == 0) cycle
    call DGEMV_('T',NAv*NAw,JNUM,One,Lvw%SB(iSymv)%A3,NAv*NAw,D%SB(iSymb)%A2,1,One,VJ,1)
  end do
  call DGEMV_('N',nRS,JNUM,-FactCI,Lrs,nRS,VJ,1,One,Frs,1)
  call mma_deallocate(VJ)

end subroutine FockAct_Coul

!***********************************************************************
subroutine FockAct_G2(Lvw,G2,nG2,iASQ,Lxy,JSYM,nSym,nAsh,JNUM)
! L~(v,w,J) = sum_xy G2(vw,xy) L(x,y,J), one DGEMM over all vectors per symmetry block.
!   Lvw (in), G2(nG2) (in, offsets iASQ and size nG2 from FockAct_G2Off), Lxy (inout: blocks with active orbitals
!   are overwritten)

  type(SBA_Type), intent(in) :: Lvw
  integer(kind=iwp), intent(in) :: nG2, iASQ(8,8,8), JSYM, nSym, nAsh(8), JNUM
  real(kind=wp), intent(in) :: G2(nG2)
  type(SBA_Type), intent(inout) :: Lxy
  integer(kind=iwp) :: ipG, iSymb, iSymv, iSymx, iSymy, NAv, NAw, NAx, NAy

  do iSymb=1,nSym
    iSymv = Mul(JSYM,iSymb)
    NAv = nAsh(iSymv)
    NAw = nAsh(iSymb)
    if (NAv*NAw == 0) cycle
    Lxy%SB(iSymv)%A3(:,:,:) = Zero
    do iSymx=1,nSym
      iSymy = Mul(JSYM,iSymx)
      NAx = nAsh(iSymx)
      NAy = nAsh(iSymy)
      if (NAx*NAy == 0) cycle
      ipG = 1+iASQ(iSymb,iSymv,iSymx)
      call DGEMM_('N','N',NAv*NAw,JNUM,NAx*NAy,One,G2(ipG),NAv*NAw,Lvw%SB(iSymy)%A3,NAx*NAy,One,Lxy%SB(iSymv)%A3,NAv*NAw)
    end do
  end do

end subroutine FockAct_G2

!***********************************************************************
subroutine FockAct_QAcc(Lvb,Lxy,Q,JSYM,nSym,nAsh,nBas,JNUM)
! Q(b,w) = Q(b,w) + sum_vJ L(v,b,J) L~(v,w,J), one DGEMM per vector.
!   Lvb, Lxy (in); Q (inout)

  type(SBA_Type), intent(in) :: Lvb, Lxy
  type(DSBA_Type), intent(inout) :: Q
  integer(kind=iwp), intent(in) :: JSYM, nSym, nAsh(8), nBas(8), JNUM
  integer(kind=iwp) :: iSymb, iSymv, JVC, NAv, NAw

  do iSymb=1,nSym
    iSymv = Mul(JSYM,iSymb)
    NAv = nAsh(iSymv)
    NAw = nAsh(iSymb)
    if (NAv*NAw == 0) cycle
    do JVC=1,JNUM
      call DGEMM_('T','N',nBas(iSymb),NAw,NAv,One,Lvb%SB(iSymv)%A3(:,:,JVC),NAv,Lxy%SB(iSymv)%A3(:,:,JVC),NAv,One, &
                  Q%SB(iSymb)%A2,nBas(iSymb))
    end do
  end do

end subroutine FockAct_QAcc

!***********************************************************************
subroutine FockAct_ExchHalf(Lvb,D,Lbv,JSYM,nSym,nAsh,nBas,JNUM)
! First half of the active exchange: L(b,v,J)' = sum_v' L(v',b,J) D(v',v), one DGEMM per vector.
!   Lvb, D (in); Lbv (inout: an nAsh x nBas block per symmetry, used as nBas x nAsh, see header)

  type(SBA_Type), intent(in) :: Lvb
  type(DSBA_Type), intent(in) :: D
  type(SBA_Type), intent(inout) :: Lbv
  integer(kind=iwp), intent(in) :: JSYM, nSym, nAsh(8), nBas(8), JNUM
  integer(kind=iwp) :: iSymb, iSymv, JVC, NAv

  do iSymb=1,nSym
    iSymv = Mul(JSYM,iSymb)
    NAv = nAsh(iSymv)
    if (NAv*nBas(iSymb) == 0) cycle
    do JVC=1,JNUM
      call DGEMM_('T','N',nBas(iSymb),NAv,NAv,One,Lvb%SB(iSymv)%A3(:,:,JVC),NAv,D%SB(iSymv)%A2,NAv,Zero, &
                  Lbv%SB(iSymv)%A3(:,:,JVC),nBas(iSymb))
    end do
  end do

end subroutine FockAct_ExchHalf

!***********************************************************************
subroutine FockAct_ExchAcc(Lbv,Lvb,FactXI,K,JSYM,nSym,nAsh,nBas,JNUM)
! Second half of the active exchange: K(a,b) = K(a,b) - FactXI * sum_vJ L(a,v,J)' L(v,b,J), one
! DGEMM per vector (Lvb may be a different, e.g. one-index transformed, set than the one in Lbv).
!   Lbv (from FockAct_ExchHalf), Lvb (in); K (inout)

  type(SBA_Type), intent(in) :: Lbv, Lvb
  real(kind=wp), intent(in) :: FactXI
  type(DSBA_Type), intent(inout) :: K
  integer(kind=iwp), intent(in) :: JSYM, nSym, nAsh(8), nBas(8), JNUM
  integer(kind=iwp) :: iSymb, iSymv, JVC, NAv

  do iSymb=1,nSym
    iSymv = Mul(JSYM,iSymb)
    NAv = nAsh(iSymv)
    if (NAv*nBas(iSymb) == 0) cycle
    do JVC=1,JNUM
      call DGEMM_('N','N',nBas(iSymb),nBas(iSymb),NAv,-FactXI,Lbv%SB(iSymv)%A3(:,:,JVC),nBas(iSymb),Lvb%SB(iSymv)%A3(:,:,JVC), &
                  NAv,One,K%SB(iSymb)%A2,nBas(iSymb))
    end do
  end do

end subroutine FockAct_ExchAcc

!***********************************************************************
subroutine FockAct_Batch(Lvb,Lvw,D,G2,nG2,iASQ,Lrs,nRS,FactCI,FactXI,Frs,K,Q1,Q2,TUVX,JSYM,nSym,nAsh,nBas,JNUM,LvbR,LvwR)
! The active block of MCLR (ChoFock) for one batch of JNUM vectors of symmetry JSYM, in this order
! (the order is part of the definition: results are bitwise those of the former inline block):
!  rotated set present (LvbR, LvwR):
!   1. Q~(b,w) += 2 sum_vJ L(v,b,J) [G2 L(v~w,J)]            (Q2; one G2 block, C1)
!   2. (tu|v~w) += sum_J L(t,u,J) L(v,w~,J)                   (TUVX)
!   3. J: Frs += FactCI * sum_J L(rs,J) sum_vw L(v,w~,J) D(v,w)  (JSYM = 1; FockAct_Coul)
!   4. L~ = G2 L(v,w,J)  (FockAct_G2);  5. Q(b,w) += sum L(v,b,J) L~  (Q1, FockAct_QAcc)
!   6. L(b,v,J)' = sum_v' L(v',b,J) D(v',v)  (FockAct_ExchHalf)
!   7. Q~ += sum L(v~,b,J) L~  (Q2, FockAct_QAcc with LvbR)
!   8. K(a,b) += -FactXI sum_vJ L(a,v,J)' L(v~,b,J)  (FockAct_ExchAcc with LvbR)
!  without the rotated set: steps 2, 3, 8 with Lvw and Lvb, no Q~ (Q2 not used).
!   Lvb, Lvw (in)  L(v,b,J), L(v,w,J) of the active set; LvbR, LvwR (in, optional) of the rotated set
!   D (in) active density; G2(nG2), iASQ (in) 2-RDM and its block offsets (FockAct_G2Off)
!   Lrs(nRS,>=JNUM) (in) the vectors in reduced storage; FactCI, FactXI (in)
!   Frs(nRS) (inout) J accumulator; K, Q1, Q2 (inout) see the module header; TUVX (inout, optional)
!   (tu|v~w) blocks (G2_Type, case 1), step 2 skipped without it; JSYM, nSym, nAsh, nBas, JNUM (in)

  type(SBA_Type), intent(in) :: Lvb, Lvw
  type(DSBA_Type), intent(in) :: D
  integer(kind=iwp), intent(in) :: nG2, iASQ(8,8,8), nRS, JSYM, nSym, nAsh(8), nBas(8), JNUM
  real(kind=wp), intent(in) :: G2(nG2), Lrs(nRS,JNUM), FactCI, FactXI
  real(kind=wp), intent(inout) :: Frs(nRS)
  type(DSBA_Type), intent(inout) :: K, Q1, Q2
  type(G2_Type), intent(inout), optional :: TUVX
  type(SBA_Type), intent(in), optional :: LvbR, LvwR
  integer(kind=iwp) :: iSymb, iSymv, iSymx, iSymy, JVC, NAv, NAw, Nax, Nay
  logical(kind=iwp) :: Rot
  type(SBA_Type) :: Lbv, Lgw, Tmp

  Rot = present(LvbR) .and. present(LvwR)

  ! 1. Q~ term with the rotated pair: Lxy~ = G2 L(v~w), Qpx += 2 Lpy Lxy~
  if (Rot) then
    call Allocate_DT(Tmp,nAsh,nAsh,JNUM,JSYM,nSym,0)
    do iSymb=1,nSym
      iSymv = Mul(JSYM,iSymb)
      NAv = nAsh(iSymv)
      NAw = nAsh(iSymb)
      if (NAv*Naw == 0) cycle
      do JVC=1,JNUM
        call DGEMV_('N',NAv*Naw,NAv*Naw,ONE,G2,NAv*Naw,LvwR%SB(iSymv)%A3(:,:,JVC),1,ZERO,Tmp%SB(iSymv)%A3(:,:,JVC),1)
        call DGEMM_('T','N',NBAS(iSymb),NAw,Nav,Two,Lvb%SB(iSymv)%A3(:,:,JVC),NAv,Tmp%SB(iSymv)%A3(:,:,JVC),Naw, &
                    ONE,Q2%SB(iSymb)%A2,NBAS(iSymb))
      end do
    end do
    call Deallocate_DT(Tmp)
  end if

  ! 2. (tu|v~w) = Ltu*Lv~w (Lvw for both indices without the rotated set)
  if (present(TUVX)) then
    do iSymb=1,nSym
      iSymv = Mul(JSYM,iSymb)
      NAv = nAsh(iSymv)
      NAw = nAsh(iSymb)
      if ((NAv*Naw == 0) .or. (iSymv > iSymb)) cycle
      do isymx=1,iSymb
        iSymy = Mul(JSYM,iSymx)
        if ((iSymy > iSymx) .or. ((iSymb == isymx) .and. (iSymy > iSymv))) cycle
        Nax = nAsh(iSymx)
        Nay = nAsh(iSymy)
        if (NAx*Nay == 0) cycle
        if (Rot) then
          call DGEMM_('N','T',Nav*Naw,NAx*Nay,JNUM,One,Lvw%SB(iSymv)%A3,NAv*Naw,LvwR%SB(iSymx)%A3,NAx*Nay,One, &
                      TUVX%SB(iSymb,iSymv,iSymx)%A2,NAv*Naw)
        else
          call DGEMM_('N','T',Nav*Naw,NAx*Nay,JNUM,One,Lvw%SB(iSymv)%A3,NAv*Naw,Lvw%SB(iSymx)%A3,NAx*Nay,One, &
                      TUVX%SB(iSymb,iSymv,iSymx)%A2,NAv*Naw)
        end if
      end do
    end do
  end if

  ! 3. Coulomb term (with the rotated set if there is one)
  if (Rot) then
    call FockAct_Coul(LvwR,D,Lrs,nRS,FactCI=FactCI,Frs=Frs,JSYM=JSYM,nSym=nSym,nAsh=nAsh,JNUM=JNUM)
  else
    call FockAct_Coul(Lvw,D,Lrs,nRS,FactCI=FactCI,Frs=Frs,JSYM=JSYM,nSym=nSym,nAsh=nAsh,JNUM=JNUM)
  end if

  ! 4., 5. Q matrix Qpx = Lpy Lvw Gxyvw
  call Allocate_DT(Lgw,nAsh,nAsh,JNUM,JSYM,nSym,0)
  call FockAct_G2(Lvw,G2,nG2,iASQ,Lgw,JSYM,nSym,nAsh,JNUM)
  call FockAct_QAcc(Lvb,Lgw,Q1,JSYM,nSym,nAsh,nBas,JNUM)

  ! 6. exchange term, first half: Lbv',J = sum_v' Lv'b,J D(v',v)
  call Allocate_DT(Lbv,nAsh,nBas,JNUM,JSYM,nSym,0)
  call FockAct_ExchHalf(Lvb,D,Lbv,JSYM,nSym,nAsh,nBas,JNUM)

  if (Rot) then
    ! 7. Q~ term with the rotated first index: Qpx += Lp~y Lvw Gxyvw
    call FockAct_QAcc(LvbR,Lgw,Q2,JSYM,nSym,nAsh,nBas,JNUM)
    ! 8. exchange term, second half: KA(a,s) -= FactXI * sum_vJ Lav',J L~vs,J
    call FockAct_ExchAcc(Lbv,LvbR,FactXI=FactXI,K=K,JSYM=JSYM,nSym=nSym,nAsh=nAsh,nBas=nBas,JNUM=JNUM)
  else
    call FockAct_ExchAcc(Lbv,Lvb,FactXI=FactXI,K=K,JSYM=JSYM,nSym=nSym,nAsh=nAsh,nBas=nBas,JNUM=JNUM)
  end if

  call Deallocate_DT(Lbv)
  call Deallocate_DT(Lgw)

end subroutine FockAct_Batch

end module Cho_FockAct
