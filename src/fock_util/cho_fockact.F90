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
! The terms are exact (no LK screening). Used by CHO_LK_MCLR (MCLR, ChoFock, with LK for the
! inactive part) and CHO_Fock_MCLR (MCLR, ChoFock, active Fock matrix of FockGen); the future
! Fock_Build extra Ext_FockAct (fock_build_api.md, A10).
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
use Data_Structures, only: DSBA_Type, SBA_Type
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
private

! options of FockAct_VecIO (the dDaFile codes)
integer(kind=iwp), parameter :: VecIO_Write = 1, VecIO_Read = 2

public :: FockAct_Coul, FockAct_ExchAcc, FockAct_ExchHalf, FockAct_G2, FockAct_G2Off, FockAct_QAcc, FockAct_Tra, FockAct_VecIO, &
          VecIO_Read, VecIO_Write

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
subroutine FockAct_VecIO(iOpt,Lu,Lvb,JVEC,JSYM,nSym,nAsh,nBas,JNUM,NumCho)
! Writes (iOpt = VecIO_Write) or reads (iOpt = VecIO_Read) the half-transformed active vectors L(v,b,J) of the batch
! J = JVEC..JVEC+JNUM-1 to/from the cache file Lu (= LuAChoVec(JSYM) of MCLR): per symmetry block
! iSymv = Mul(iSymb,JSYM) in the order iSymb = 1..nSym, all NumCho vectors of a block contiguous,
! nAsh(iSymv)*nBas(iSymb) elements per vector.
!   Lvb (inout: in for VecIO_Write, out for VecIO_Read), layout in the module header

  integer(kind=iwp), intent(in) :: iOpt, Lu, JVEC, JSYM, nSym, nAsh(8), nBas(8), JNUM, NumCho
  type(SBA_Type), intent(inout) :: Lvb
  integer(kind=iwp) :: iAdr, iOff, iSymb, iSymv, lVec

  iOff = 0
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

end module Cho_FockAct
