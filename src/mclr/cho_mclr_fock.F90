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
! Module Cho_MCLR_Fock: the Fock-type matrices of MCLR with Cholesky/RI vectors and LK exchange
! (MCLR keyword ChoFock), through Fock_Build (module Fock_Builder): MCLR_Fock_LK (read22_2,
! rint_generic; replaces CHO_LK_MCLR, M. G. Delcey, after CHO_LK_RASSI_X) and MCLR_FockAct_LK
! (FockGen; replaces CHO_Fock_MCLR, M. G. Delcey). The computations are the same, the vector pass
! is the LK backend of Fock_Build.
!***********************************************************************

module Cho_MCLR_Fock

implicit none
private

public :: MCLR_Fock_LK, MCLR_FockAct_LK

contains

!***********************************************************************
subroutine MCLR_Fock_LK(DLT,DA,Ash,CMO,Kappa,CMO_Inv,G2,nOcc,nAsh,LuAChoVec,LuIChoVec,iAChoVec,DoAct,Fake_CMO2,XVecOff,DI,FkI, &
                        FkA,QVec,MO_Int)
! For MCLR (read22_2: Fake_CMO2, the unrotated orbitals; rint_generic: the kappa-rotated set):
!
!   FkI = C^T ( Jt[DLT] + Kt + Kt^T ) C,   Jt = -2 J[DLT],   Kt = 1/2 K[X Y^T]
!
! with X the Cholesky orbitals of DI (CD_InCore, the first nOcc columns), Y = CMO kappa^T CMO^-1 X
! their kappa-rotated set (Y = X with Fake_CMO2), and, if DoAct (active orbitals present), from the
! active orbitals Ash(1) and their rotated set Ash(2) (not with Fake_CMO2), the active density DA
! and the 2-RDM G2 (Fock_Build extras, exact):
!
!   FkA = C^T F_act C           (Ext_FockAct: F_act = 2 J[DA~] - 1/2 (K + K^T), see Fock_Builder)
!   QVec = C^T Q~ - kappa C^T Q (Ext_Q with and without the rotated set; C^T Q with Fake_CMO2)
!   MO_Int += Fac (tu|v x~)     (Ext_IntTUVX in blocks, packed here as the triangle of triangles;
!                                Fac = 1 or 2 for the diagonal pairs, 1/2 for the off-diagonal ones)
!
! The two-set exchange with its |kappa|-dependent screening is Fock_Build's density with Y and
! YNorm = |kappa| (Frobenius norm), Opt%LKOrbCut. The inactive half-transformed vectors of X are
! cached on LuIChoVec (Fock_Dens%XVec_Mode; read22_2 stores, rint_generic reads; with XVecOff,
! keyword NOCAche, they are recomputed uncut), the active ones of Ash(1) on LuAChoVec (Ext_Vec).
! Reduction over the processes: FkA, QVec and MO_Int are summed inside (Fock_Build sums the
! extras); FkI is not (the callers sum FockI).
!   DLT        (in)     the AO density for J (TRI)
!   DA         (in)     active density, DA%SB(iS)%A2(nAsh,nAsh)
!   Ash(2)     (in)     active orbitals and their rotated set, Ash(i)%SB(iS)%A2(nAsh,nBas)
!   CMO        (in)     MO coefficients, nBas x nBas per irrep
!   Kappa      (in)     the orbital rotation (square, nBas x nBas); not used with Fake_CMO2
!   CMO_Inv    (in)     the inverse of CMO; not used with Fake_CMO2
!   G2         (in)     unfolded 2-RDM (layout FockAct_G2Off); may be unallocated without active orbitals
!   nOcc       (in)     the number of Cholesky orbitals of DI used (nIsh)
!   nAsh       (in)     active orbitals per irrep
!   LuAChoVec, LuIChoVec (in)  units of the active and inactive vector caches per vector symmetry
!   iAChoVec   (in)     1: store the caches, 2: read them
!   DoAct, Fake_CMO2 (in)
!   XVecOff    (in)     no inactive-vector cache (keyword NOCAche)
!   DI         (inout)  the inactive AO density (square); its Cholesky orbitals give X (CD_InCore)
!   FkI(1)     (inout)  inactive Fock matrix, REC nBas x nBas; zero on entry, MO basis on exit
!   FkA        (inout)  active Fock matrix, REC; zero on entry, MO basis on exit (DoAct)
!   QVec       (inout)  Q, nBas x nAsh per irrep, overwritten (DoAct)
!   MO_Int     (inout)  the (tu|v x~) integrals are added to it (triangle of triangles over the
!                       active orbitals)

  use Fock_Builder, only: Ext_FockAct, Ext_IntTUVX, Ext_Q, Ext_Vec, Fock_Build, Fock_ChoLK, Fock_Dens, Fock_Dens_Set, Fock_Extra, &
                          Fock_OK, Fock_Opt, TUVX_Blocks, XVec_Read, XVec_Store, XVec_Uncut
  use Cholesky, only: nBas, nSym
  use Symmetry_Info, only: Mul
  use Index_Functions, only: iTri
  use Fock_util_global, only: Deco, dmpk, Nscreen
  use Data_Structures, only: Allocate_DT, Deallocate_DT, DSBA_Type, G2_Type
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: Zero, One, Two, Half
  use Definitions, only: wp, iwp, u6

  type(DSBA_Type), target, intent(in) :: DLT, DA, Ash(2), CMO
  type(DSBA_Type), intent(in) :: Kappa, CMO_Inv
  real(kind=wp), allocatable, target, intent(in) :: G2(:)
  integer(kind=iwp), intent(in) :: nOcc(8), nAsh(8), LuAChoVec(8), LuIChoVec(8), iAChoVec
  logical(kind=iwp), intent(in) :: DoAct, Fake_CMO2, XVecOff
  type(DSBA_Type), intent(inout) :: DI, FkI(1), FkA, QVec
  real(kind=wp), intent(inout) :: MO_Int(:)
  ! CM(1), CM(2): the Cholesky orbitals X of DI and their rotated set Y (nBas x nBas, the first nOcc
  ! columns used); Tmp: scratch; nChMO: the rank of DI from CD_InCore; kAOff: active offsets; Q1:
  ! C^T Q of the unrotated set (rotated case); MOScr: the (tu|v x~) blocks; Ext(1:nExt): the extras
  integer(kind=iwp) :: iAsh, iE, iij, ijS, ikl, ipG, irc, iS, iSa, jAsh, jS, kAOff(8), kAsh, kS, lAsh, lS, nChMO(8), nExt, XMode
  real(kind=wp) :: cJ(1,2), cK(1,2), Fac1, Fac2, YNorm
  logical(kind=iwp) :: Act, SymK(1)
  type(DSBA_Type), target :: CM(2)
  type(DSBA_Type) :: Tmp(2)
  type(G2_Type), target :: MOScr
  type(Fock_Dens) :: Dens(2)
  type(Fock_Extra) :: Ext(5)
  type(Fock_Opt) :: Opt
  real(kind=wp), allocatable, target :: Q1(:)
  real(kind=wp), parameter :: FactCI = -Two, FactXI = Half
  character(len=*), parameter :: SECNAM = 'MCLR_Fock_LK'
  real(kind=wp), external :: ddot_

  if (.not. Deco) then
    write(u6,*) SECNAM//': needs the Cholesky orbitals of the inactive density (Deco)'
    call Abend()
  end if

  ! the Cholesky orbitals X of DI and (not Fake_CMO2) Y = CMO kappa^T CMO^-1 X
  call Allocate_DT(CM(1),nBas,nBas,nSym)
  call Allocate_DT(CM(2),nBas,nBas,nSym)
  call Allocate_DT(Tmp(1),nBas,nBas,nSym)
  call Allocate_DT(Tmp(2),nBas,nBas,nSym)
  nChMO(:) = nOcc(:)
  do iS=1,nSym
    call CD_InCore(DI%SB(iS)%A2,nBas(iS),CM(1)%SB(iS)%A2,nBas(iS),nChMO(iS),1.0e-12_wp,irc)
    if (.not. Fake_CMO2) then
      ! MO transform, one-index transformation, AO transform
      call DGEMM_('T','T',nChMO(iS),nBas(iS),nBas(iS),One,CM(1)%SB(iS)%A2,nBas(iS),CMO_inv%SB(iS)%A2,nBas(iS),Zero, &
                  Tmp(2)%SB(iS)%A2,nChMO(iS))
      call DGEMM_('N','N',nChMO(iS),nBas(iS),nBas(iS),One,Tmp(2)%SB(iS)%A2,nChMO(iS),Kappa%SB(is)%A2,nBas(iS),Zero, &
                  Tmp(1)%SB(iS)%A2,nChMO(iS))
      call DGEMM_('N','T',nBas(iS),nChMO(iS),nBas(iS),One,CMO%SB(iS)%A2,nBas(iS),Tmp(1)%SB(iS)%A2,nChMO(iS),Zero,CM(2)%SB(iS)%A2, &
                  nBas(iS))
    end if
  end do
  call Deallocate_DT(Tmp(2))

  ! the densities: DLT for J; X (and Y) for the exchange, with the inactive-vector cache
  if (XVecOff) then
    XMode = XVec_Uncut
  else if (iAChoVec == 1) then
    XMode = XVec_Store
  else if (iAChoVec == 2) then
    XMode = XVec_Read
  else
    XMode = XVec_Uncut
  end if
  call Fock_Dens_Set(Dens(1),1,nBas,irc,DAO=DLT)
  if (irc == Fock_OK) then
    if (Fake_CMO2) then
      call Fock_Dens_Set(Dens(2),1,nBas,irc,X=CM(1),nX=nOcc,XVec_Mode=XMode,XVec_Lu=LuIChoVec)
    else
      YNorm = sqrt(ddot_(size(Kappa%A0),Kappa%A0,1,Kappa%A0,1))
      call Fock_Dens_Set(Dens(2),1,nBas,irc,X=CM(1),nX=nOcc,Y=CM(2),YNorm=YNorm,XVec_Mode=XMode,XVec_Lu=LuIChoVec)
    end if
  end if
  if (irc /= Fock_OK) then
    write(u6,*) SECNAM//': Fock_Dens_Set failed, rc = ',irc
    call Abend()
  end if
  cJ(1,:) = [FactCI,Zero]
  cK(1,:) = [Zero,FactXI]
  SymK(1) = .true.

  ! options: the screening of MCLR (non-exact shell bound, per-orbital vector cut)
  Opt%Backend = Fock_ChoLK
  Opt%nScreen = Nscreen
  Opt%dmpk = dmpk
  Opt%dFmat = -One
  Opt%LKExactBound = .false.
  Opt%LKOrbCut = .true.

  ! the active extras (all computed in one handler of the vector pass)
  Act = DoAct .and. (sum(nAsh(1:nSym)) > 0)
  nExt = 0
  if (Act) then
    call Allocate_DT(MOScr,nAsh,nSym,1)
    nExt = 3
    Ext(1)%Kind = Ext_FockAct
    Ext(2)%Kind = Ext_Q
    Ext(3)%Kind = Ext_IntTUVX
    Ext(3)%Layout = TUVX_Blocks
    Ext(1)%D => DA
    Ext(1)%G2 => G2
    Ext(1)%Res => FkA%A0
    Ext(2)%P => CMO
    Ext(2)%nP(1:nSym) = nBas(1:nSym)
    Ext(3)%Res => MOScr%A0
    if (Fake_CMO2) then
      Ext(2)%Res => QVec%A0
    else
      call mma_allocate(Q1,size(QVec%A0),Label='Q1')
      Ext(2)%Res => Q1
      nExt = 4
      Ext(4)%Kind = Ext_Q
      Ext(4)%P => CMO
      Ext(4)%nP(1:nSym) = nBas(1:nSym)
      Ext(4)%Res => QVec%A0
    end if
    if ((iAChoVec == 1) .or. (iAChoVec == 2)) then
      nExt = nExt+1
      Ext(nExt)%Kind = Ext_Vec
      Ext(nExt)%Lu(:) = LuAChoVec(:)
      if (iAChoVec == 1) then
        Ext(nExt)%Vec_Mode = XVec_Store
      else
        Ext(nExt)%Vec_Mode = XVec_Read
      end if
    end if
    do iE=1,nExt
      Ext(iE)%A => Ash(1)
      Ext(iE)%nA(:) = nAsh(:)
      if ((.not. Fake_CMO2) .and. (Ext(iE)%Kind /= Ext_Vec) .and. (.not. ((Ext(iE)%Kind == Ext_Q) .and. (iE == 2)))) &
        Ext(iE)%A2 => Ash(2)
    end do
    call Fock_Build(irc,Dens,FkI,cJ,cK,Opt,Ext(1:nExt),SymK)
  else
    call Fock_Build(irc,Dens,FkI,cJ,cK,Opt,SymK=SymK)
  end if
  if (irc /= Fock_OK) then
    write(u6,*) SECNAM//': Fock_Build failed, rc = ',irc
    call Abend()
  end if
  call Deallocate_DT(CM(2))
  call Deallocate_DT(CM(1))

  if (Act) then
    ! MO integrals: pack the (tu|v x~) blocks into the triangle of triangles
    kAOff(1) = 0
    do iS=2,nSym
      kAOff(iS) = kAOff(iS-1)+nAsh(iS-1)
    end do
    do iS=1,nSym
      do jS=1,nSym
        ijS = Mul(iS,jS)
        do kS=1,nSym
          lS = Mul(ijS,kS)
          do iAsh=1,nAsh(iS)
            do jAsh=1,nAsh(jS)
              iij = iTri(iAsh+kAOff(iS),jAsh+kAOff(jS))
              Fac1 = One
              if (iAsh+kAOff(iS) == jAsh+kAOff(jS)) Fac1 = Two
              do kAsh=1,nAsh(kS)
                do lAsh=1,nAsh(lS)
                  ikl = iTri(lAsh+kAOff(lS),kAsh+kAOff(kS))
                  Fac2 = One
                  if (lAsh+kAOff(lS) == kAsh+kAOff(kS)) Fac2 = Two
                  if (iij /= ikl) Fac2 = Fac2*Half
                  ipG = iTri(iij,ikl)
                  MO_Int(ipG) = MO_Int(ipG)+Fac1*Fac2*MOScr%SB(iS,jS,kS)%A4(iAsh,jAsh,kAsh,lAsh)
                end do
              end do
            end do
          end do
        end do
      end do
    end do
    call Deallocate_DT(MOScr)
  end if

  ! Fock matrices to the MO basis, the kappa correction of Q
  iSa = 0
  do iS=1,nSym
    if (nBas(iS) /= 0) then
      if (Act) then
        call DGEMM_('T','N',nBas(iS),nBas(iS),nBas(iS),One,FkA%SB(iS)%A2,nBas(iS),CMO%SB(iS)%A2,nBas(iS),Zero,Tmp(1)%SB(iS)%A2, &
                    nBas(iS))
        call DGEMM_('T','N',nBas(iS),nBas(iS),nBas(iS),One,Tmp(1)%SB(iS)%A2,nBas(iS),CMO%SB(iS)%A2,nBas(iS),Zero,FkA%SB(iS)%A2, &
                    nBas(iS))
      end if
      call DGEMM_('T','N',nBas(iS),nBas(iS),nBas(iS),One,FkI(1)%SB(iS)%A2,nBas(iS),CMO%SB(iS)%A2,nBas(iS),Zero,Tmp(1)%SB(iS)%A2, &
                  nBas(iS))
      call DGEMM_('T','N',nBas(iS),nBas(iS),nBas(iS),One,Tmp(1)%SB(iS)%A2,nBas(iS),CMO%SB(iS)%A2,nBas(iS),Zero,FkI(1)%SB(iS)%A2, &
                  nBas(iS))
      if (Act .and. (.not. Fake_CMO2)) &
        call DGEMM_('N','N',nBas(iS),nAsh(iS),nBas(iS),-One,Kappa%SB(iS)%A2,nBas(iS),Q1(iSa+1),nBas(iS),One,QVec%SB(iS)%A2, &
                    nBas(iS))
    end if
    iSa = iSa+nBas(iS)*nAsh(iS)
  end do
  call Deallocate_DT(Tmp(1))
  if (allocated(Q1)) call mma_deallocate(Q1)

end subroutine MCLR_Fock_LK

!***********************************************************************
subroutine MCLR_FockAct_LK(DA,CVa,CMO,G2,nIsh,nAsh,LuAChoVec,Fock)
! For FockGen (MCLR ChoFock): the active Fock matrix and Q from the active half-transformed vectors
! stored on LuAChoVec by MCLR_Fock_LK (read22_2), exact:
!
!   Fock(:,1:nIsh)           = C^T F_act C (the first nIsh columns), F_act = 2 J[DA] - 1/2 (K + K^T)
!   Fock(:,nIsh+1:nIsh+nAsh) = C^T Q,  Q(b,w) = sum_vJ L(v,b,J) sum_xy G2(vw,xy) L(x,y,J)
!
! i.e. Fock_Build with no densities and the extras Ext_FockAct (A = CVa, D = DA, G2), Ext_Q (P = C)
! and Ext_Vec (the vectors of CVa read from LuAChoVec). Fock is summed over the processes inside
! (Fock_Build sums the extras). Without symmetry only (DA and G2 are FockGen's full active
! matrices, as in all of MCLR's Cholesky code).
!   DA       (in)     active density, DA%SB(1)%A2(nAsh,nAsh)
!   CVa      (in)     active orbitals, CVa%SB(iS)%A2(nAsh,nBas) (orbital first)
!   CMO      (in)     MO coefficients, nBas x nBas per irrep
!   G2       (in)     unfolded 2-RDM (layout FockAct_G2Off)
!   nIsh, nAsh, LuAChoVec (in)
!   Fock     (inout)  REC nBas x nBas per irrep; columns 1..nIsh+nAsh overwritten, the rest zeroed

  use Fock_Builder, only: Ext_FockAct, Ext_Q, Ext_Vec, Fock_Build, Fock_ChoLK, Fock_Dens, Fock_Extra, Fock_Extra_Size, Fock_OK, &
                          Fock_Opt, XVec_Read
  use Cholesky, only: nBas, nSym
  use Data_Structures, only: Allocate_DT, Deallocate_DT, DSBA_Type
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: Zero, One
  use Definitions, only: wp, iwp

  type(DSBA_Type), target, intent(in) :: DA, CVa, CMO
  real(kind=wp), allocatable, target, intent(in) :: G2(:)
  integer(kind=iwp), intent(in) :: nIsh(8), nAsh(8), LuAChoVec(8)
  type(DSBA_Type), intent(inout) :: Fock
  ! Ext: the extras; FA, QR: their results (F_act in AO, C^T Q); Tmp: scratch of C^T F_act
  integer(kind=iwp) :: iE, irc, iS, iX, j
  real(kind=wp) :: cJ(0,0), cK(0,0)
  character(len=20) :: Txt
  type(DSBA_Type) :: F(0), Tmp
  type(Fock_Dens) :: Dens(0)
  type(Fock_Extra) :: Ext(3)
  type(Fock_Opt) :: Opt
  real(kind=wp), allocatable, target :: FA(:), QR(:)
  character(len=*), parameter :: SECNAM = 'MCLR_FockAct_LK'

  if (nSym /= 1) call SysAbendMsg(SECNAM,'not implemented with symmetry','(MCLR Cholesky/RI runs without symmetry)')

  Ext(1)%Kind = Ext_FockAct
  Ext(1)%D => DA
  Ext(1)%G2 => G2
  Ext(2)%Kind = Ext_Q
  Ext(2)%P => CMO
  Ext(2)%nP(1:nSym) = nBas(1:nSym)
  Ext(3)%Kind = Ext_Vec
  Ext(3)%Lu(:) = LuAChoVec(:)
  Ext(3)%Vec_Mode = XVec_Read
  do iE=1,3
    Ext(iE)%A => CVa
    Ext(iE)%nA(:) = nAsh(:)
  end do
  call mma_allocate(FA,Fock_Extra_Size(Ext(1)),Label='FA')
  call mma_allocate(QR,Fock_Extra_Size(Ext(2)),Label='QR')
  Ext(1)%Res => FA
  Ext(2)%Res => QR
  Opt%Backend = Fock_ChoLK
  call Fock_Build(irc,Dens,F,cJ,cK,Opt,Ext)
  if (irc /= Fock_OK) then
    write(Txt,'(A,I0)') 'rc = ',irc
    call SysAbendMsg(SECNAM,'Fock_Build failed',Txt)
  end if

  ! C^T F_act C (first nIsh columns) and C^T Q into Fock
  call Allocate_DT(Tmp,nBas,nBas,nSym,Label='Tmp')
  iX = 0
  iE = 0
  do iS=1,nSym
    if (nBas(iS) /= 0) then
      call DGEMM_('T','N',nBas(iS),nBas(iS),nBas(iS),One,FA(iX+1),nBas(iS),CMO%SB(iS)%A2,nBas(iS),Zero,Tmp%SB(iS)%A2,nBas(iS))
      Fock%SB(iS)%A2(:,:) = Zero
      call DGEMM_('T','N',nBas(iS),nIsh(iS),nBas(iS),One,Tmp%SB(iS)%A2,nBas(iS),CMO%SB(iS)%A2,nBas(iS),Zero,Fock%SB(iS)%A2, &
                  nBas(iS))
      do j=1,nAsh(iS)
        Fock%SB(iS)%A2(:,nIsh(iS)+j) = QR(iE+nBas(iS)*(j-1)+1:iE+nBas(iS)*j)
      end do
    end if
    iX = iX+nBas(iS)**2
    iE = iE+nBas(iS)*nAsh(iS)
  end do
  call Deallocate_DT(Tmp)
  call mma_deallocate(QR)
  call mma_deallocate(FA)

end subroutine MCLR_FockAct_LK

end module Cho_MCLR_Fock
