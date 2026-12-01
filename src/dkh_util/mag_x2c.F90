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
! Copyright (C) 2019, Thomas J. Duignan                                *
!               2021, Rulin Feng                                       *
!               2026, Roland Lindh                                     *
!***********************************************************************

module MAG_X2C
!***********************************************************************
!                                                                      *
! Object: X2C picture change transformation of the hyperfine magnetic  *
!         integrals (MXTC).                                            *
!                                                                      *
!     Author: Roland Lindh, Dept. of Chemistry - Angstrom,             *
!             Uppsala University, Sweden, 2026                         *
!***********************************************************************

implicit none
private

public :: XDR_MAG

contains

subroutine XDR_MAG(iRC,iCent,nSym,nBP,nBC,nU,U_L,U_S,cLight)
!***********************************************************************
!                                                                      *
! Object: X2C picture change transformation of the hyperfine magnetic  *
!         integrals of the symmetry unique nucleus iCent, and          *
!         formation of the PSO integrals.                              *
!                                                                      *
!   Seward stores, in the primitive basis on ONEREL (label MAGSA, see  *
!   MAGInt), the symmetric and antisymmetric parts S_ab and A_ab of    *
!                                                                      *
!     M_ab(mu,nu) = < mu | (r-R_K)_b / |r-R_K|**3  d/dr_a | nu >       *
!                                                                      *
!   in symmetry blocked form. With the X2C decoupling matrices U_L and *
!   U_S (the latter scaled by c) the picture change transformed        *
!   integrals of a symmetry block (I,J) are                            *
!                                                                      *
!     X1 = U_L(I)^T M_ab(I,J) U_S(J),   X2 = U_S(I)^T M_ab^T(I,J) U_L(J)*
!                                                                      *
!     MAGXP_ab = X1 + X2  (symmetric)                                  *
!     T_ab     = X2 - X1  (antisymmetric)                              *
!                                                                      *
!   with M_ab(I,J) = S_ab(I,J)+A_ab(I,J) and                           *
!   M_ab^T(I,J) = S_ab(I,J)-A_ab(I,J). The PSO integrals are           *
!                                                                      *
!     PSO_1 = T_zy - T_yz,  PSO_2 = T_xz - T_zx,  PSO_3 = T_yx - T_xy  *
!                                                                      *
!   (a = derivative direction, b = field direction), which are stored  *
!   with the sign and the storage conventions of an antisymmetric      *
!   operator as the matrix -PSO. All blocks allowed by the symmetry    *
!   label of the component are treated and contracted, and the         *
!   results are written to ONEINT with that label: MAGXP (components   *
!   1-9) and PSOI (components 1-3).                                    *
!                                                                      *
!   iRC = 0: done, iRC = 1: there are no integrals for nucleus iCent.  *
!                                                                      *
!   In C1 symmetry this reproduces the transformation formerly done    *
!   in XDR_Prop and DKRelInt_DP.                                       *
!                                                                      *
!   Reference: R. Feng, T. J. Duignan, J. Autschbach, J. Chem. Theory  *
!   Comput. 17, 255 (2021), doi:10.1021/acs.jctc.0c01005, Eq. (8) for  *
!   the transformation and Eqs. (9a,b), (10a,b) for the AO matrices    *
!   (equation numbers of the accepted manuscript, OSTI 1831062).       *
!                                                                      *
!     Author: Roland Lindh, Dept. of Chemistry - Angstrom,             *
!             Uppsala University, Sweden, 2026                         *
!***********************************************************************

  use Index_Functions, only: iTri, nTri_Elem
  use Prim2Cont, only: Get_U2C
  use Symmetry_Info, only: Mul
  use OneDat, only: sOpSiz
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: Zero, One
  use Definitions, only: wp, iwp

  integer(kind=iwp), intent(out) :: iRC
  integer(kind=iwp), intent(in) :: iCent, nSym, nBP(nSym), nBC(nSym), nU
  real(kind=wp), intent(in) :: U_L(nU), U_S(nU), cLight
  integer(kind=iwp), parameter :: iPSO(2,3) = reshape([8,6,3,7,4,2],[2,3]), mComp = 9, nAux = 4
  integer(kind=iwp) :: a, iComp, idum(1), iOff, iOffC(8), iOffU(8), iOpt, iS, jPSO, kComp, lOp(2*mComp), Lu_One, mBC, mBP, n_Int, &
                       nCInt, nPInt, nPSz(2*mComp)
  logical(kind=iwp) :: Need_T
  character(len=8) :: Label
  real(kind=wp), allocatable :: AM(:,:), Mt(:,:), Mx(:,:), Prim(:,:), Q(:), R(:), Scr(:,:), T(:,:), U2C(:), ULC(:), USC(:), &
                                W1(:,:), W2(:,:)

  iRC = 0
  write(Label,'(A,I3)') 'MAGSA',iCent

  ! Read the primitive integrals from ONEREL

  iOpt = 0
  Lu_One = 2
  call OpnOne(iRC,iOpt,'ONEREL',Lu_One)
  if (iRC /= 0) call Error('opening ONEREL')
  call OneBas('PRIM')

  iOpt = ibset(0,sOpSiz)
  iComp = 1
  iRC = -1
  call iRdOne(iRC,iOpt,Label,iComp,idum,lOp(1))
  if (iRC /= 0) then
    ! No more nuclei
    iOpt = 0
    call ClsOne(iRC,iOpt)
    iRC = 1
    return
  end if
  nPInt = 0
  do iComp=1,2*mComp
    iOpt = ibset(0,sOpSiz)
    iRC = -1
    kComp = iComp
    call iRdOne(iRC,iOpt,Label,kComp,idum,lOp(iComp))
    if (iRC /= 0) call Error('reading '//Label)
    nPSz(iComp) = idum(1)
    nPInt = max(nPInt,idum(1))
  end do
  call mma_allocate(Prim,nPInt+nAux,2*mComp,label='MAG_Prim')
  do iComp=1,2*mComp
    iOpt = 0
    iRC = -1
    kComp = iComp
    call RdOne(iRC,iOpt,Label,kComp,Prim(:,iComp),lOp(iComp))
    if (iRC /= 0) call Error('reading '//Label)
  end do
  iOpt = 0
  call ClsOne(iRC,iOpt)
  do iComp=1,mComp
    if (lOp(iComp+mComp) /= lOp(iComp)) call Error('inconsistent symmetry labels of '//Label)
  end do

  ! Offsets of the decoupling matrices and the contraction matrices

  mBP = maxval(nBP)
  mBC = maxval(nBC)
  iOff = 0
  do iS=1,nSym
    iOffU(iS) = iOff
    iOff = iOff+nBP(iS)**2
  end do
  if (iOff > nU) call Error('size of U_L and U_S')
  iOff = 0
  do iS=1,nSym
    iOffC(iS) = iOff
    iOff = iOff+nBP(iS)*nBC(iS)
  end do
  call mma_allocate(U2C,max(iOff,1),label='U2C')
  call mma_allocate(ULC,max(iOff,1),label='ULC')
  call mma_allocate(USC,max(iOff,1),label='USC')

  ! The contraction is folded into the decoupling matrices,
  ! ULC(I) = U_L(I) U2C(I) and USC(I) = c U_S(I) U2C(I), such that the
  ! contracted X1 = ULC(I)^T M USC(J) and X2 = USC(I)^T M^T ULC(J).

  do iS=1,nSym
    if (nBP(iS)*nBC(iS) == 0) cycle
    call Get_U2C(iS,nBP(iS),nBC(iS),U2C(iOffC(iS)+1))
    call DGEMM_('N','N',nBP(iS),nBC(iS),nBP(iS),One,U_L(iOffU(iS)+1),nBP(iS),U2C(iOffC(iS)+1),nBP(iS),Zero,ULC(iOffC(iS)+1),nBP(iS))
    call DGEMM_('N','N',nBP(iS),nBC(iS),nBP(iS),cLight,U_S(iOffU(iS)+1),nBP(iS),U2C(iOffC(iS)+1),nBP(iS),Zero,USC(iOffC(iS)+1), &
                nBP(iS))
  end do
  call mma_deallocate(U2C)

  ! Scratch

  call mma_allocate(Mx,mBP,mBP,label='Mx')
  call mma_allocate(Mt,mBP,mBP,label='Mt')
  call mma_allocate(AM,mBP,mBP,label='AM')
  call mma_allocate(W1,mBC,mBC,label='W1')
  call mma_allocate(W2,mBC,mBC,label='W2')
  call mma_allocate(Scr,mBP,mBC,label='Scr')
  nCInt = 0
  do iComp=1,mComp
    call Offsets(lOp(iComp),nBC,n_Int)
    nCInt = max(nCInt,n_Int)
  end do
  call mma_allocate(R,nCInt+nAux,label='MAGXP')
  call mma_allocate(T,nCInt+nAux,mComp,label='T_MAG')
  call mma_allocate(Q,nCInt+nAux,label='PSOI')

  ! Picture change transformation, component by component

  do iComp=1,mComp
    Need_T = any(iPSO(:,:) == iComp)
    call PC_Transform(iComp,Need_T)
    ! Origin and nuclear contribution
    R(n_Int+1:n_Int+nAux) = Prim(nPSz(iComp)+1:nPSz(iComp)+nAux,iComp)
    call Write_Int('MAGXP',iComp,R,lOp(iComp))
  end do

  ! PSO integrals, stored as -PSO

  do jPSO=1,3
    a = iPSO(1,jPSO)
    if (lOp(iPSO(2,jPSO)) /= lOp(a)) call Error('inconsistent symmetry labels of the PSO components')
    call Offsets(lOp(a),nBC,n_Int)
    Q(1:n_Int) = T(1:n_Int,iPSO(2,jPSO))-T(1:n_Int,a)
    Q(n_Int+1:n_Int+nAux) = Prim(nPSz(a)+1:nPSz(a)+nAux,a)
    call Write_Int('PSOI ',jPSO,Q,lOp(a))
  end do

  call mma_deallocate(Prim)
  call mma_deallocate(ULC)
  call mma_deallocate(USC)
  call mma_deallocate(Mx)
  call mma_deallocate(Mt)
  call mma_deallocate(AM)
  call mma_deallocate(W1)
  call mma_deallocate(W2)
  call mma_deallocate(Scr)
  call mma_deallocate(R)
  call mma_deallocate(T)
  call mma_deallocate(Q)

  iRC = 0

  contains

  ! Transform component iComp, all symmetry blocks. The result goes to R
  ! and, if requested, the antisymmetric counterpart to T(:,iComp).

  subroutine PC_Transform(iComp,Need_T)

    integer(kind=iwp), intent(in) :: iComp
    logical(kind=iwp), intent(in) :: Need_T
    integer(kind=iwp) :: i, iPC, iPP, iSym, j, jSym, nCI, nCJ, nPI, nPJ

    call Offsets(lOp(iComp),nBC,n_Int)
    iPP = 0
    iPC = 0
    do iSym=1,nSym
      nPI = nBP(iSym)
      nCI = nBC(iSym)
      do jSym=1,iSym
        if (.not. btest(lOp(iComp),Mul(iSym,jSym)-1)) cycle
        nPJ = nBP(jSym)
        nCJ = nBC(jSym)
        if (nPI*nPJ > 0) then

          ! M and M^T of the block in the primitive basis

          if (iSym == jSym) then
            do j=1,nPJ
              do i=1,nPI
                Mx(i,j) = Prim(iPP+iTri(i,j),iComp)
                if (i > j) then
                  AM(i,j) = Prim(iPP+iTri(i,j),iComp+mComp)
                else if (i < j) then
                  AM(i,j) = -Prim(iPP+iTri(i,j),iComp+mComp)
                else
                  AM(i,j) = Zero
                end if
              end do
            end do
          else
            do j=1,nPJ
              do i=1,nPI
                Mx(i,j) = Prim(iPP+(j-1)*nPI+i,iComp)
                AM(i,j) = Prim(iPP+(j-1)*nPI+i,iComp+mComp)
              end do
            end do
          end if
          Mt(1:nPI,1:nPJ) = Mx(1:nPI,1:nPJ)-AM(1:nPI,1:nPJ)
          Mx(1:nPI,1:nPJ) = Mx(1:nPI,1:nPJ)+AM(1:nPI,1:nPJ)

          ! Contracted X1 = U_L(I)^T M U_S(J) in W1, X2 = U_S(I)^T M^T U_L(J) in W2

          if (nCI*nCJ > 0) then
            call DGEMM_('N','N',nPI,nCJ,nPJ,One,Mx,mBP,USC(iOffC(jSym)+1),nPJ,Zero,Scr,mBP)
            call DGEMM_('T','N',nCI,nCJ,nPI,One,ULC(iOffC(iSym)+1),nPI,Scr,mBP,Zero,W1,mBC)
            call DGEMM_('N','N',nPI,nCJ,nPJ,One,Mt,mBP,ULC(iOffC(jSym)+1),nPJ,Zero,Scr,mBP)
            call DGEMM_('T','N',nCI,nCJ,nPI,One,USC(iOffC(iSym)+1),nPI,Scr,mBP,Zero,W2,mBC)

            ! Symmetric (MAGXP) and antisymmetric (T) combinations

            call Pack_Blk(iSym,jSym,nCI,nCJ,One,R(iPC+1))
            if (Need_T) call Pack_Blk(iSym,jSym,nCI,nCJ,-One,T(iPC+1,iComp))
          end if
        else if (nCI*nCJ > 0) then
          call Error('contracted functions without primitives')
        end if
        if (iSym == jSym) then
          iPP = iPP+nTri_Elem(nPI)
          iPC = iPC+nTri_Elem(nCI)
        else
          iPP = iPP+nPI*nPJ
          iPC = iPC+nCI*nCJ
        end if
      end do
    end do

  end subroutine PC_Transform

  ! Store W2+Sgn*W1 of the contracted block (iSym,jSym) in B, the lower
  ! triangle for a diagonal block.

  subroutine Pack_Blk(iSym,jSym,nCI,nCJ,Sgn,B)

    integer(kind=iwp), intent(in) :: iSym, jSym, nCI, nCJ
    real(kind=wp), intent(in) :: Sgn
    real(kind=wp), intent(inout) :: B(*)
    integer(kind=iwp) :: i, j

    if (iSym == jSym) then
      do j=1,nCJ
        do i=j,nCI
          B(iTri(i,j)) = W2(i,j)+Sgn*W1(i,j)
        end do
      end do
    else
      do j=1,nCJ
        B((j-1)*nCI+1:j*nCI) = W2(1:nCI,j)+Sgn*W1(1:nCI,j)
      end do
    end if

  end subroutine Pack_Blk

  ! Size of the symmetry blocks allowed by the label lOper, for nB
  ! functions per irrep. The blocks are stored in the order traversed
  ! in PC_Transform.

  subroutine Offsets(lOper,nB,nTot)

    integer(kind=iwp), intent(in) :: lOper, nB(nSym)
    integer(kind=iwp), intent(out) :: nTot
    integer(kind=iwp) :: iSym, jSym

    nTot = 0
    do iSym=1,nSym
      do jSym=1,iSym
        if (.not. btest(lOper,Mul(iSym,jSym)-1)) cycle
        if (iSym == jSym) then
          nTot = nTot+nTri_Elem(nB(iSym))
        else
          nTot = nTot+nB(iSym)*nB(jSym)
        end if
      end do
    end do

  end subroutine Offsets

  subroutine Write_Int(Lbl,jComp,A,lOper)

    character(len=*), intent(in) :: Lbl
    integer(kind=iwp), intent(in) :: jComp, lOper
    real(kind=wp), intent(in) :: A(*)
    integer(kind=iwp) :: jOper
    character(len=8) :: OutLbl

    write(OutLbl,'(A5,I3)') Lbl,iCent
    iOpt = 0
    iRC = -1
    call OpnOne(iRC,iOpt,'ONEINT',Lu_One)
    if (iRC /= 0) call Error('opening ONEINT')
    jOper = lOper
    iRC = -1
    call WrOne(iRC,iOpt,OutLbl,jComp,A,jOper)
    if (iRC /= 0) call Error('writing '//OutLbl)
    iOpt = 0
    call ClsOne(iRC,iOpt)

  end subroutine Write_Int

  subroutine Error(Msg)

    character(len=*), intent(in) :: Msg

    call SysAbendMsg('XDR_MAG',Msg,'')

  end subroutine Error

end subroutine XDR_MAG

end module MAG_X2C
