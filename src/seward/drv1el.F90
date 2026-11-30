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
! Copyright (C) 1991, Roland Lindh                                     *
!               1996, Per Ake Malmqvist                                *
!***********************************************************************

subroutine Drv1El()
!***********************************************************************
!                                                                      *
! Object: driver for computation of one-electron matrices.             *
!                                                                      *
! For each operator the sections below set up, per component iComp,    *
!                                                                      *
!   OperI(iComp): the symmetry label, the set of irreps the component  *
!                 spans (bit i-1 for irrep i, bit 0 the totally        *
!                 symmetric irrep). Only the symmetry blocks allowed   *
!                 by this set are computed and stored.                 *
!   OperC(iComp): the character, the parity mask of the component      *
!                 (bits 0, 1, 2 for x, y, z appearing to an odd        *
!                 power). It gives the sign of the component under     *
!                 each operation in the symmetry adaptation.           *
!   CoorO(:,iComp): the origin of the component.                       *
!                                                                      *
! together with rHrmt, +1 (-1) for a Hermitian (anti-Hermitian)        *
! operator, and nOrdOp, the order of the operator.                     *
!                                                                      *
! The labels and characters are built with the functions of the        *
! module Oper_Symmetry: iSymCart/iChCart (a coordinate), iSymCrd       *
! (a coordinate about an origin C), iSymMon/iChMon (a monomial),       *
! iSymPol (a polynomial about C), iSymAng/iChAng (the angular          *
! momentum about C) and iSymOrb (the images of C). An operator that    *
! is a polynomial in r-C (multipoles, angular momentum) transforms     *
! as that polynomial. An operator that is not invariant when C is      *
! moved by a symmetry operation, e.g. the field (r-C)/|r-C|**3, is     *
! summed over the images of C by its kernel, and its label also        *
! includes the irreps of these images (iSymOrb).                       *
!                                                                      *
!     Author: Roland Lindh, Dept. of Theoretical Chemistry,            *
!             University of Lund, SWEDEN                               *
!             January 1991                                             *
!***********************************************************************

use Index_Functions, only: nTri_Elem1
use AMFI_Info, only: No_AMFI
use Basis_Info, only: dbsc, ExpB, nCnttp, PAMexp, r0
use GeoList, only: Centr, Chrg
use MpmC, only: Coor_MpM
use PrpPnt, only: Den, Occ, Vec
use External_Centers, only: AMP_Center, DMS_Centers, Dxyz, EF_Centers, nDMS, nEF, nOrd_XF, nOrdEF, nWel, OAM_Center, OMQ_Center, &
                            Wel_Info, XF
use Oper_Symmetry, only: iChAng, iChCart, iChMon, iSymAng, iSymCart, iSymCrd, iSymMon, iSymOrb, iSymPol
use Gateway_global, only: Primitive_Pass, PrPrt, Short, SW_FileOrb
use PAM2, only: iPAMcount, iPAMPrim, kCnttpPAM
use DKH_Info, only: BSS, DKroll
use Sizes_of_Seward, only: S
use Gateway_Info, only: Do_FckInt, DoFMM, EMFR, GIAO, kVector, lAMFI, lMXTC, lRel, NEMO, PotNuc, Vlct
use Integral_interfaces, only: int_kernel, int_mem
use Property_Label, only: PLabel
use NDDO, only: oneel_NDDO
#ifdef _FDE_
use Embedding_Global, only: embPot, embPotInBasis, embPotPath
#endif
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Half
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp) :: i, ia, iAddr, iAtom_Number, iB, iC, iCmp, iCnt, iCnttp, iComp, iDisk, iDMS, idum(1), iEF, iLow, iMltpl, iNuc, &
                     iOpt, iPAMBas, iPAMf, iPAMltpl, iRC, iSymR(0:3), iTol, iWel, ix, iy, iz, j, k, kCnttpPAM_, l, lOper, LuTmp, &
                     m, mCnt, mComp, mDMS, mMltpl, mOrdOp, nB, nComp, nOrdOp, nPAMltpl
real(kind=wp) :: Ccoor(3), dum(1), Fact, rHrmt
logical(kind=iwp) :: lECP, lECPnp, lFAIEMP, lPAM2, lPAM2np, lPP
character(len=512) :: FName
character(len=8) :: Label
! ipList: list of pointers to the integrals of each component
!         of the operator
! OperI: list which irreps a particular component of the operator
!        belongs to
! OperC: list the character of each component of the operator
! CoorO: list of origins of the operator, one for each component
integer(kind=iwp), allocatable :: iAtmNr2(:), ipList(:), OperC(:), OperI(:)
real(kind=wp), allocatable :: Charge2(:), CoorO(:), FragP(:), KnE_Int(:), NA_Int(:), Nuc(:), OneHam(:), PtEl(:), PtNuc(:), &
                              SumEl(:), SumNuc(:)
procedure(int_kernel) :: AMPInt, CntInt, D1Int, DMSInt, dTdmu_Int, EFInt, EMFInt, FragPint, KneInt, KneInt_GIAO, M1Int, M2Int, &
                         MAGInt, MltInt, MltInt_GIAO, MVeInt, NAInt, NAInt_GIAO, OAMInt, OMQInt, P_Int, PAM2Int, PPInt, PrjInt, &
                         PXInt, PXPInt, QpVInt, SROInt, VeInt, VPInt, WelInt, XFdInt
procedure(int_mem) :: AMPMem, CntMem, D1Mem, DMSMem, dTdmu_Mem, EFMem, EMFMem, FragPMem, KneMem, KneMem_GIAO, M1Mem, M2Mem, &
                      MAGMem, MltMem, MltMem_GIAO, MVeMem, NAMem, NAMem_GIAO, OAMMem, OMQMem, P_Mem, PAM2Mem, PPMem, PrjMem, &
                      PXMem, PXPMem, QpVMem, SROMem, VeMem, VPMem, WelMem, XFdMem
integer(kind=iwp), external :: MltLbl, n2Tri
#ifdef _FDE_
! Embedding
integer(kind=iwp) :: iEMb, iunit
real(kind=wp), allocatable :: Emb_Int(:)
integer(kind=iwp), external :: isFreeUnit
procedure(int_kernel) :: embPotKernel
procedure(int_mem) :: embPotMem
#endif

#include "warnings.h"

call StatusLine('Seward: ','Computing 1-electron integrals')

call Set_Basis_Mode('Valence')
call Setup_iSD()
#ifdef _FDE_
if (embPot) call EmbPotRdRun()
#endif

lPAM2 = .false.
lECP = .false.
lPP = .false.
lFAIEMP = .false.
do i=1,nCnttp
  lPam2 = lPam2 .or. dbsc(i)%lPam2
  lECP = lECP .or. dbsc(i)%ECP
  lPP = lPP .or. (dbsc(i)%nPP /= 0)
  lFAIEMP = lFAIEMP .or. dbsc(i)%Frag
end do

! set center selector in NDDO to all centers (default)

oneel_NDDO = .false.
if (Prprt .and. DKroll) then
  call WarningMessage(2,'Prprt and DKroll options cannot be combined!')
  call Quit_OnUserError()
end if

! We will always compute the following one-electron integrals per default.
! 1) Multipole moments up to quadrupole moments
! 2) Kinetic energy
! 3) Nuclear Attraction
! 4) ECP contributions
! 5) One-Electron Hamiltonian
! 6) Mass-Velocity
! 7) Darwin 1-electron contact term

lECPnp = lECP
lPAM2np = lPAM2
if (DKroll .and. Primitive_Pass) lECPnp = .false.
if (Prprt) then
  FName = SW_FileOrb
  call GetDens(trim(FName),short)
  call CollapseOutput(1,'   Molecular properties:')
  write(u6,'(3X,A)') '   ---------------------'
  write(u6,*)
end if
!***********************************************************************
!***********************************************************************
!1)                                                                    *
!                                                                      *
!     Multipole Moments starting with the overlap. If SEWARD is run in *
!     the property mode we will skip the overlap integrals.            *
!                                                                      *
!***********************************************************************
!***********************************************************************
PLabel = ''
rHrmt = One
iLow = 0
mMltpl = S%nMltpl
if (Prprt) iLow = 1

! If not Douglas-Kroll and primitive pass do no property integrals

if (Primitive_Pass) then
  iLow = 0
  if (.not. DKroll) mMltpl = -1
end if

do iMltpl=iLow,S%nMltpl
  write(Label,'(A,I2)') 'Mltpl ',iMltpl
  nComp = nTri_Elem1(iMltpl)
  Ccoor(:) = Coor_MPM(:,iMltpl)
  call Allocate_Auxiliary()
  ! Component (x-C_x)**ix (y-C_y)**iy (z-C_z)**iz, C the multipole origin

  iComp = 0
  do ix=iMltpl,0,-1
    do iy=iMltpl-ix,0,-1
      iz = iMltpl-ix-iy
      iComp = iComp+1
      OperI(iComp) = iSymPol(ix,iy,iz,Ccoor)
      OperC(iComp) = iChMon(ix,iy,iz)
      CoorO(3*iComp-2:3*iComp) = Ccoor(:)
    end do
  end do

  call MltNuc(CoorO,Chrg,Centr,S%kCentr,Nuc,iMltpl)
  !--- pow hack
  if (iMltpl == 0) call Put_dScalar('Total Nuclear Charge',Nuc(1))
  !--- pow hack
  nOrdOp = iMltpl
  call OneEl(MltInt,MltMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)
  !                                                                    *
  !*********************************************************************
  !                                                                    *
  ! Write FMM multipole moments to disk

  if ((.not. Prprt) .and. DoFMM) then
    write(Label,'(A,I2)') 'FMMInt',iMltpl
    call OneEl(MltInt,MltMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)

    ! FMM overlap distribution centres:
    ! Pretend they are 1-e integrals with three (x,y,z)
    ! components and write to disk in canonical order

    if (iMltpl == 0) then
      write(Label,'(A)') 'FMMCnX'
      call OneEl(MltInt,MltMem,Label,ipList,OperI,nComp,CoorO,nOrdOp+1,Nuc,rHrmt,OperC,dum,1,0)
      write(Label,'(A)') 'FMMCnY'
      call OneEl(MltInt,MltMem,Label,ipList,OperI,nComp,CoorO,nOrdOp+1,Nuc,rHrmt,OperC,dum,1,0)
      write(Label,'(A)') 'FMMCnZ'
      call OneEl(MltInt,MltMem,Label,ipList,OperI,nComp,CoorO,nOrdOp+1,Nuc,rHrmt,OperC,dum,1,0)
    end if
  end if
  !                                                                    *
  !*********************************************************************
  !                                                                    *
  ! For picture-change corrected integrals.

  if (DKroll .and. Primitive_Pass) then
    write(Label,'(A,I2)') 'pMp   ',iMltpl
    PLabel = 'MltInt'
    Nuc(:) = Zero
    call OneEl(PXPInt,PXPMem,Label,ipList,OperI,nComp,CoorO,nOrdOp+2,Nuc,rHrmt,OperC,dum,1,0)
  end if
  !                                                                    *
  !*********************************************************************
  !                                                                    *
  if (iMltpl == 0) then
    ! these are overlap integrals...
    ! set center selector in NDDO to single center...
    oneel_NDDO = .true.
    write(Label,'(A,I2)') 'MltplS',iMltpl
    call OneEl(MltInt,MltMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)
    ! reset center selector in NDDO to all centers...
    oneel_NDDO = .false.
  end if

  call Deallocate_Auxiliary()

end do
!***********************************************************************
!***********************************************************************
!2)                                                                    *
!                                                                      *
!     PAM integrals                                                    *
!                                                                      *
!***********************************************************************
!***********************************************************************
if (lPAM2np .and. (.not. Primitive_Pass)) then
  call molcas_open(28,'R_vect')
  PLabel = ''
  rHrmt = One
  iPAMcount = 1
  do kCnttpPAM_=1,nCnttp

    kCnttpPAM = kCnttpPAM_
    nPAMltpl = dbsc(kCnttpPAM)%nPAM2

    if (nPAMltpl < 0) cycle

    iAddr = 1
    do iPAMltpl=0,nPAMltpl
      nOrdOp = iPAMltpl
      nComp = nTri_Elem1(iPAMltpl)
      iPAMPrim = int(dbsc(kCnttpPAM)%PAM2(iAddr),kind=iwp)
      iPAMBas = int(dbsc(kCnttpPAM)%PAM2(iAddr+1),kind=iwp)

      if ((iPAMBas /= 0) .and. (iPAMPrim /= 0)) then
        call Allocate_Auxiliary()
        do iComp=0,nComp-1
          CoorO(3*iComp+1:3*iComp+3) = dbsc(kCnttpPAM)%Coor(:,1)
        end do

        !**** Symmetry: the PAM integrals are computed as totally symmetric
        !     (OperI = 1), with the characters of the monomials.

        iComp = 0
        do ix=iPAMltpl,0,-1
          do iy=iPAMltpl-ix,0,-1
            iz = iPAMltpl-ix-iy
            iComp = iComp+1
            OperI(iComp) = 1
            OperC(iComp) = iChMon(ix,iy,iz)
          end do
        end do

        !**** Loop over basis functions

        call mma_allocate(PAMexp,iPAMPrim,2,label='PAMexp')
        PAMExp(:,1) = dbsc(kCnttpPAM)%PAM2(iAddr+2:iAddr+1+iPAMPrim)
        do iPAMf=1,iPAMBas

          PAMExp(:,2) = dbsc(kCnttpPAM)%PAM2(iAddr+iPAMPrim*iPAMf+2:iAddr+iPAMPrim*iPAMf+1+iPAMPrim)
          write(Label,'(A,I2.2,I1.1,I2.2)') 'PAM',kCnttpPAM,iPAMltpl,iPAMf

          Nuc(:) = Zero

          call OneEl(PAM2Int,PAM2Mem,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)

          !iPAMcount = iPAMcount+1

        end do
        call mma_deallocate(PAMexp)
        call Deallocate_Auxiliary()
      end if
      iAddr = iAddr+2+iPAMPrim*(iPAMBas+1)
    end do
  end do
  close(28)
end if
!***********************************************************************
!***********************************************************************
!3)                                                                    *
!                                                                      *
!     Kinetic energy, nuclear attraction and ECP/PP integrals          *
!                                                                      *
!     Mass-velocity and One-electron Darwin contact term integrals.    *
!                                                                      *
!***********************************************************************
!***********************************************************************
PLabel = ''
rHrmt = One
nComp = 1

if (.not. Prprt) then
  call Allocate_Auxiliary()
  CoorO(1:3) = Zero
  OperI(1) = 1  ! totally symmetric
  OperC(1) = 0  ! character of a scalar

  Label = 'Kinetic'
  nOrdOp = 2
  call OneEl(KnEInt,KnEMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,[Zero],rHrmt,OperC,dum,1,0)

  nOrdOp = 0

  Label = 'Attract'
  call OneEl(NAInt,NAMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,[PotNuc],rHrmt,OperC,dum,1,0)

# ifdef _FDE_
  ! Embedding
  if (embPot) then
    Label = 'Embpot'
    call OneEl(EmbPotKernel,EmbPotMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,[Zero],rHrmt,OperC,dum,1,0)
  end if
# endif

  ! set center selector in NDDO to two center NA Int...
  oneel_NDDO = .true.
  Label = 'AttractS'
  call OneEl(NAInt,NAMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,[PotNuc],rHrmt,OperC,dum,1,0)
  ! reset center selector in NDDO to all centers...
  oneel_NDDO = .false.
  if (.not. Primitive_Pass) then
    if (lECPnp) then
      Label = 'PrjInt'
      call OneEl(PrjInt,PrjMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,[Zero],rHrmt,OperC,dum,1,0)
      Label = 'M1Int'
      call OneEl(M1Int,M1Mem,Label,ipList,OperI,nComp,CoorO,nOrdOp,[Zero],rHrmt,OperC,dum,1,0)
      Label = 'M2Int'
      call OneEl(M2Int,M2Mem,Label,ipList,OperI,nComp,CoorO,nOrdOp,[Zero],rHrmt,OperC,dum,1,0)
      Label = 'SROInt'
      call OneEl(SROInt,SROMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,[Zero],rHrmt,OperC,dum,1,0)
    end if
    if (lPP) then
      Label = 'PPInt'
      call OneEl(PPInt,PPMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,[Zero],rHrmt,OperC,dum,1,0)
    end if
    if (allocated(XF)) then
      mOrdOp = nOrd_XF
      Label = 'XFdInt'
      call OneEl(XFdInt,XFdMem,Label,ipList,OperI,nComp,CoorO,mOrdOp,[Zero],rHrmt,OperC,dum,1,0)
    end if
    if (lRel) then
      Label = 'MassVel'
      nOrdOp = 4
      call OneEl(MVeInt,MVeMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,[Zero],rHrmt,OperC,dum,1,0)
      Label = 'Darwin'
      nOrdOp = 0
      call OneEl(D1Int,D1Mem,Label,ipList,OperI,nComp,CoorO,nOrdOp,[Zero],rHrmt,OperC,dum,1,0)
    end if
  end if

  call Deallocate_Auxiliary()
end if
!***********************************************************************
!***********************************************************************
!4)                                                                    *
!                                                                      *
!     Velocity integrals.                                              *
!                                                                      *
!***********************************************************************
!***********************************************************************
PLabel = ''
rHrmt = -One
if (Vlct .and. (.not. Primitive_Pass)) then
  nOrdOp = 1
  Label = 'Velocity'
  nComp = 3
  call Allocate_Auxiliary()
  CoorO(:) = Zero
  ! Component k is d/dr_k
  do k=1,3
    OperI(k) = iSymCart(k)
    OperC(k) = iChCart(k)
  end do

  Nuc(1:3) = Zero
  call OneEl(VeInt,VeMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)

  call Deallocate_Auxiliary()
end if    ! Vlct
!***********************************************************************
!***********************************************************************
!5)                                                                    *
!                                                                      *
!     Electromagnetic field radiation integrals.                       *
!                                                                      *
!     Note that the integral is not symmetric or antisymmetric!        *
!                                                                      *
!***********************************************************************
!***********************************************************************
PLabel = ''
rHrmt = -One ! Note used
if (EMFR .and. (.not. Primitive_Pass)) then

  ! The second term in eq. 14 of Bernadotte et al

  nOrdOp = 0
  Label = 'EMFR0'
  nComp = 2
  call Allocate_Auxiliary()
  ! Here we put in the k-vector
  CoorO(1:3) = KVector(:)
  CoorO(4:) = Zero

  ! The electromagnetic field operator contributes to all
  ! irreducible irreps, hence OperI=255. Since the operator
  ! itself is not symmetry adapted OperC is set to a dummy value.

  OperI(1:nComp) = 255
  OperC(1:nComp) = 0 ! Dummy

  Nuc(:) = Zero
  call OneEl(EMFInt,EMFMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)

  call Deallocate_Auxiliary()

  ! The first (dominating) term in eq. 14 of Bernadotte et al

  nOrdOp = 1
  Label = 'EMFR'
  nComp = 12
  call Allocate_Auxiliary()
  ! Here we put in the k-vector
  CoorO(1:3) = KVector(:)
  CoorO(4:) = Zero

  ! The electromagnetic field operator contributes to all
  ! irreducible irreps, hence OperI=255. Since the operator
  ! itself is not symmetry adapted OperC is set to a dummy value.

  OperI(1:nComp) = 255
  OperC(1:nComp) = 0 ! Dummy

  Nuc(:) = Zero
  call OneEl(EMFInt,EMFMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)

  call Deallocate_Auxiliary()
end if    ! EMFR
!***********************************************************************
!***********************************************************************
!6)                                                                    *
!                                                                      *
!     Electric field integrals.                                        *
!     Electric field gradient integrals.                               *
!                                                                      *
!***********************************************************************
!***********************************************************************

PLabel = ''
rHrmt = One
do nOrdOp=0,nOrdEF

  nComp = nTri_Elem1(nOrdOp)

  call Allocate_Auxiliary()

  do iEF=1,nEF

    ! Note that this parsing is a bit different here!

    write(Label,'(A,I1,I5)') 'EF',nOrdOp,iEF
    Ccoor(:) = EF_Centers(:,iEF)

    ! Component (ix,iy,iz) of the derivative of order nOrdOp of the
    ! potential of C: it transforms as the polynomial in (r-C), and as
    ! 1/|r-C| is not invariant under operations that move C, it also
    ! carries the irreps of the images of C.

    iComp = 0
    do ix=nOrdOp,0,-1
      do iy=nOrdOp-ix,0,-1
        iz = nOrdOp-ix-iy
        iComp = iComp+1
        OperI(iComp) = MltLbl(iSymOrb(Ccoor),iSymPol(ix,iy,iz,Ccoor))
        OperC(iComp) = iChMon(ix,iy,iz)
        CoorO(3*iComp-2:3*iComp) = Ccoor(:)
      end do
    end do

    call EFNuc(CoorO,Chrg,Centr,S%kCentr,Nuc,nOrdOp)
    call OneEl(EFInt,EFMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)
    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! For picture-change corrected property integrals.

    if (DKroll .and. Primitive_Pass) then
      write(Label,'(A,I1,I5)') 'PP',nOrdOp,iEF
      PLabel = 'EFInt'
      Nuc(:) = Zero
      call OneEl(PXPInt,PXPMem,Label,ipList,OperI,nComp,CoorO,nOrdOp+2,Nuc,rHrmt,OperC,dum,1,0)
    end if
    !                                                                  *
    !*******************************************************************
    !                                                                  *
  end do
  call Deallocate_Auxiliary()

  ! For a properties calculation, read the EF values saved in a temp file
  ! and write the sum through Add_Info

  if (PrPrt .and. (nEF > 0)) then
    call mma_allocate(PtEl,nComp,label='PtEl')
    call mma_allocate(PtNuc,nComp,label='PtNuc')
    call mma_allocate(SumEl,nComp,label='SumEl')
    call mma_allocate(SumNuc,nComp,label='SumNuc')
    SumEl(:) = Zero
    SumNuc(:) = Zero
    ! Read and sum the values
    LuTmp = 10
    call DaName(LuTmp,'TMPPRP')
    iDisk = 0
    do iEf=1,nEF
      call dDaFile(LuTmp,2,PtEl,nComp,iDisk)
      call dDaFile(LuTmp,2,PtNuc,nComp,iDisk)
      SumEl(:) = SumEl(:)+PtEl(:)
      SumNuc(:) = SumNuc(:)+PtNuc(:)
    end do
    call DaClos(LuTmp)
    ! set the tolerance according to the total number of centers
    ! (assuming error scales with sqrt(nEF))
    iTol = 5
    iTol = iTol-nint(Half*log10(real(nEF,kind=wp)),kind=iwp)
    write(label,'(a,i1,a)') 'EF',nOrdOp,'   el'
    call Add_Info(label,SumEl,nComp,iTol)
    write(label,'(a,i1,a)') 'EF',nOrdOp,'  nuc'
    call Add_Info(label,SumNuc,nComp,iTol)
    call mma_deallocate(PtEl)
    call mma_deallocate(PtNuc)
    call mma_deallocate(SumEl)
    call mma_deallocate(SumNuc)
  end if

end do
!***********************************************************************
!***********************************************************************
!7)                                                                    *
!                                                                      *
!     Orbital angular momentum integrals.                              *
!                                                                      *
!***********************************************************************
!***********************************************************************
PLabel = ''
rHrmt = -One
if (allocated(OAM_Center) .and. (.not. Primitive_Pass)) then
  Label = 'AngMom'
  nComp = 3
  nOrdOp = 2
  call Allocate_Auxiliary()
  CoorO(1:3) = OAM_Center(:)
  CoorO(4:6) = OAM_Center(:)
  CoorO(7:9) = OAM_Center(:)
  Ccoor(:) = OAM_Center(:)

  ! Component k is L_k about the gauge origin C

  do k=1,3
    OperI(k) = iSymAng(k,Ccoor)
    OperC(k) = iChAng(k)
  end do

  Nuc(:) = Zero
  call OneEl(OAMInt,OAMMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)

  call Deallocate_Auxiliary()
end if   ! OAM_Center
!***********************************************************************
!***********************************************************************
!8)                                                                    *
!                                                                      *
!     Velocity quadrupole.                                             *
!     (the companion symmetric combination to the angular momentum)    *
!                                                                      *
!***********************************************************************
!***********************************************************************
PLabel = ''
rHrmt = -One
if (Vlct .and. (S%nMltpl >= 2) .and. (.not. Primitive_Pass)) then
  Label = 'MLTPV  2'
  nComp = 6
  nOrdOp = 2
  call Allocate_Auxiliary()

  ! Use origin for quadrupole moment
  do iComp=1,nComp
    CoorO((iComp-1)*3+1:iComp*3) = Coor_MPM(:,2)
  end do
  Ccoor(:) = Coor_MPM(:,2)

  ! Calculates QpV_ij = r_i*p_j+p_i*r_j (or rather p -> nabla), i <= j,
  ! with r about C. Component ij transforms as (r-C)_i d/dr_j.
  ! Note: the character set here is that of r_i or r_j (ior). For
  ! i = j the product r_i r_j is even, which this does not reflect.

  iComp = 0
  do i=1,3
    do j=i,3
      iComp = iComp+1
      OperI(iComp) = MltLbl(iSymCrd(i,Ccoor),iSymCart(j))
      OperC(iComp) = ior(iChCart(i),iChCart(j))
    end do
  end do

  Nuc(:) = Zero
  call OneEl(QpVInt,QpVMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)

  call Deallocate_Auxiliary()
end if   ! Vlct .and. (S%nMltpl > 2)
!***********************************************************************
!***********************************************************************
!9)                                                                    *
!                                                                      *
!     Orbital Magnetic Quadrupole integrals.                           *
!                                                                      *
!***********************************************************************
!***********************************************************************
PLabel = ''
rHrmt = -One
if (allocated(OMQ_Center) .and. (.not. Primitive_Pass)) then
  Label = 'OMQ'
  nComp = 9
  nOrdOp = 3
  call Allocate_Auxiliary()

  do iComp=1,nComp
    CoorO((iComp-1)*3+1:iComp*3) = OMQ_Center(:)
  end do
  Ccoor(:) = OMQ_Center(:)

  ! Calculates M_ij = r_j*L_i + L_i*r_j = 2*r_j*L_i + i hbar E_ijk r_k
  ! Since the i hbar is included outside we could do
  ! M_ij = r_j*L_i + L_i*r_j = 2*r_j*L_i + E_ijk r_k
  ! We use all nine components even if we only need 6 of these later.
  ! Component M_ij (i outer, j inner): for i = j it transforms
  ! as r_i L_i, otherwise as the remaining coordinate r_k.
  ! Note: M_yz and M_zy are given the character of z, while their
  ! labels are those of x.

  iComp = 0
  do i=1,3
    do j=1,3
      iComp = iComp+1
      if (i == j) then
        OperI(iComp) = MltLbl(iSymCrd(i,Ccoor),iSymAng(i,Ccoor))
        OperC(iComp) = iChMon(1,1,1)
      else
        k = 6-i-j
        OperI(iComp) = iSymCrd(k,Ccoor)
        OperC(iComp) = iChCart(k)
        if (((i == 2) .and. (j == 3)) .or. ((i == 3) .and. (j == 2))) OperC(iComp) = iChCart(3)
      end if
    end do
  end do

  Nuc(:) = Zero
  call OneEl(OMQInt,OMQMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)

  call Deallocate_Auxiliary()
end if   ! OMQ_Center
!***********************************************************************
!***********************************************************************
!10)                                                                   *
!                                                                      *
!     pVp, and for BSS pV and Vp, integrals for the Douglas-Kroll and  *
!     BSS transformations.                                             *
!                                                                      *
!***********************************************************************
!***********************************************************************
if (DKroll .and. Primitive_Pass) then
  rHrmt = One
  Label = 'pVp'
  PLabel = 'NAInt'
  nOrdOp = 2
  nComp = 1
  call Allocate_Auxiliary()
  CoorO(1:3) = Zero
  OperI(1) = 1  ! totally symmetric
  OperC(1) = 0  ! character of a scalar

  Nuc(:) = Zero
  call OneEl(PXPInt,PXPMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)

  call Deallocate_Auxiliary()

  if (BSS) then
    rHrmt = -One
    nOrdOp = 1
    nComp = 3
    call Allocate_Auxiliary()

    CoorO(:) = Zero
    Nuc(1:3) = Zero

    ! Component k is d/dr_k
    do k=1,3
      OperI(k) = iSymCart(k)
      OperC(k) = iChCart(k)
    end do

    Label = 'pV'
    PLabel = 'NAInt'
    call OneEl(PXInt,PXMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)

    Label = 'Vp'
    call OneEl(VPInt,VPMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)

    call Deallocate_Auxiliary()
  end if    ! BSS
end if
!***********************************************************************
!***********************************************************************
!11)                                                                   *
!                                                                      *
!     Diamagnetic shielding integrals.                                 *
!                                                                      *
!***********************************************************************
!***********************************************************************
PLabel = ''
rHrmt = One

mDMS = nDMS
if (Primitive_Pass) mDMS = 0

do iDMS=1,mDMS
  write(Label,'(A,I2,I2)') 'DMS ',1,iDMS
  nComp = 9
  nOrdOp = 2
  CCoor(:) = DMS_Centers(:,iDMS)
  call Allocate_Auxiliary()
  ! Component (i,j) transforms as (r-C)_i (r-D)_j times the irreps of
  ! the images of the shielding point C, D the gauge origin.

  iComp = 0
  do i=1,3
    do j=1,3
      iComp = iComp+1
      OperI(iComp) = MltLbl(iSymCrd(j,Dxyz),MltLbl(iSymCrd(i,Ccoor),iSymOrb(Ccoor)))
      OperC(iComp) = ieor(iChCart(i),iChCart(j))
      CoorO(3*iComp-2:3*iComp) = Ccoor(:)
    end do
  end do
  CoorO(4:6) = Dxyz(:)

  Nuc(:) = Zero
  call OneEl(DMSInt,DMSMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)

  call Deallocate_Auxiliary()
end do
!***********************************************************************
!***********************************************************************
!12)                                                                   *
!                                                                      *
!     Spherical well integrals.                                        *
!                                                                      *
!***********************************************************************
!***********************************************************************
PLabel = ''
rHrmt = One
if ((.not. Prprt) .and. (.not. Primitive_Pass)) then
  nComp = 1
  iWel = 0
  call Allocate_Auxiliary()
  CoorO(1:3) = Zero
  OperI(1) = 1  ! totally symmetric
  OperC(1) = 0  ! character of a scalar
  do iWel=1,nWel
    r0 = Wel_Info(1,iWel)
    ExpB = Wel_Info(2,iWel)
    write(Label,'(A,I4)') 'Well',iWel
    call OneEl(WelInt,WelMem,Label,ipList,OperI,nComp,CoorO,iWel,[Zero],rHrmt,OperC,dum,1,0)
  end do
  call Deallocate_Auxiliary()
end if  ! .not. Prprt
!***********************************************************************
!***********************************************************************
!13)                                                                   *
!                                                                      *
!     One-electron Hamiltonian integrals.                              *
!                                                                      *
!***********************************************************************
!***********************************************************************
if ((.not. Prprt) .and. (.not. Primitive_Pass)) then
  call mma_allocate(KnE_Int,n2Tri(1)+4,label='KnE_Int')
  call mma_allocate(NA_Int,n2Tri(1)+4,label='NA_Int')
# ifdef _FDE_
  ! Embedding
  if (embpot) call mma_allocate(Emb_Int,n2Tri(1)+4,label='Emb_Int')
# endif
  iOpt = 0
  lOper = 0
  iRC = -1
  iCmp = 1
  Label = 'Kinetic'
  call RdOne(iRC,iOpt,Label,iCmp,KnE_Int,lOper)
  if (iRC /= 0) then
    call WarningMessage(2,'Drv1El: Error reading ONEINT;Label='//Label)
    call Quit(_RC_IO_ERROR_READ_)
  end if
  Label = 'Attract'
  lOper = 0
  iRC = -1
  call RdOne(iRC,iOpt,Label,iCmp,NA_Int,lOper)
  if (iRC /= 0) then
    call WarningMessage(2,'Drv1El: Error reading ONEINT;Label='//Label)
    call Quit(_RC_IO_ERROR_READ_)
  end if
  NA_Int(:) = NA_Int(:)+KnE_Int(:)
# ifdef _FDE_
  ! Embedding
  if (embpot) then
    if (embPotInBasis) then
      !write(u6,*) 'ENTER'
      ! If the potential is given in basis set representation it
      ! has not been calculated with a OneEl call and is just read
      ! from file here.
      iunit = isFreeUnit(1)
      call molcas_open(iunit,embPotPath)
      do iEmb=1,n2Tri(1)
        read(iunit,*) Emb_Int(iEmb)
        !write(u6,*) iEmb-1,': ',Emb_Int(iEmb)
      end do
      close(iunit)
    else
      Label = 'embpot'
      lOper = 0
      iRC = -1
      call RdOne(iRC,iOpt,Label,iCmp,Emb_Int,lOper)
      if (iRC /= 0) then
        call WarningMessage(2,'Drv1El: Error reading ONEINT;Label='//Label)
        call Quit(_RC_IO_ERROR_READ_)
      end if
    end if
    NA_Int(:) = NA_Int(:)+Emb_Int(:)
  end if
# endif

  !--------Add contribution from ECP

  if (lECPnp) then
    Label = 'PrjInt'
    lOper = 0
    iRC = -1
    call RdOne(iRC,iOpt,Label,iCmp,KnE_Int,lOper)
    if (iRC /= 0) then
      call WarningMessage(2,'Drv1El: Error reading ONEINT;Label='//Label)
      call Quit(_RC_IO_ERROR_READ_)
    end if
    NA_Int(:) = NA_Int(:)+KnE_Int(:)
    Label = 'M1Int'
    lOper = 0
    iRC = -1
    call RdOne(iRC,iOpt,Label,iCmp,KnE_Int,lOper)
    if (iRC /= 0) then
      call WarningMessage(2,'Drv1El: Error reading ONEINT;Label='//Label)
      call Quit(_RC_IO_ERROR_READ_)
    end if
    NA_Int(:) = NA_Int(:)+KnE_Int(:)
    Label = 'M2Int'
    lOper = 0
    iRC = -1
    call RdOne(iRC,iOpt,Label,iCmp,KnE_Int,lOper)
    if (iRC /= 0) then
      call WarningMessage(2,'Drv1El: Error reading ONEINT;Label='//Label)
      call Quit(_RC_IO_ERROR_READ_)
    end if
    NA_Int(:) = NA_Int(:)+KnE_Int(:)
    Label = 'SROInt'
    lOper = 0
    iRC = -1
    call RdOne(iRC,iOpt,Label,iCmp,KnE_Int,lOper)
    if (iRC /= 0) then
      call WarningMessage(2,'Drv1El: Error reading ONEINT;Label='//Label)
      call Quit(_RC_IO_ERROR_READ_)
    end if
    NA_Int(:) = NA_Int(:)+KnE_Int(:)
  end if   ! lECPnp

  !--------Add contributions from the Pseudo Potential

  if (lPP) then
    Label = 'PPInt'
    lOper = 0
    iRC = -1
    call RdOne(iRC,iOpt,Label,iCmp,KnE_Int,lOper)
    if (iRC /= 0) then
      call WarningMessage(2,'Drv1El: Error reading ONEINT;Label='//Label)
      call Quit(_RC_IO_ERROR_READ_)
    end if
    NA_Int(:) = NA_Int(:)+KnE_Int(:)
  end if

  !--------Add contributions from the external field

  if (allocated(XF)) then
    Label = 'XFdInt'
    lOper = 0
    iRC = -1
    call RdOne(iRC,iOpt,Label,iCmp,KnE_Int,lOper)
    if (iRC /= 0) then
      call WarningMessage(2,'Drv1El: Error reading ONEINT;Label='//Label)
      call Quit(_RC_IO_ERROR_READ_)
    end if
    NA_Int(:) = NA_Int(:)+KnE_Int(:)
  end if ! XF

  !--------Add contributions from Spherical wells

  if (nWel /= 0) then
    do iWel=1,nWel
      Fact = Wel_Info(3,iWel)
      write(Label,'(A,I4)') 'Well',iWel
      lOper = 0
      iRC = -1
      call RdOne(iRC,iOpt,Label,iCmp,KnE_Int,lOper)
      if (iRC /= 0) then
        call WarningMessage(2,'Drv1El: Error reading ONEINT;Label='//Label)
        call Quit(_RC_IO_ERROR_READ_)
      end if
      NA_Int(:) = NA_Int(:)+Fact*KnE_Int(:)
    end do
  end if  ! nWel /= 0

  Label = 'OneHam'
# ifdef _DEBUGPRINT_
  call PrMtrx(Label,[lOper],1,[1],NA_Int)
# endif
  iRC = -1
  call WrOne(iRC,iOpt,Label,1,NA_Int,lOper)
  if (iRC /= 0) then
    call WarningMessage(2,'Drv1El: Error writing ONEINT;Label='//Label)
    call Quit(_RC_IO_ERROR_WRITE_)
  end if

# ifdef _FDE_
  ! Embedding
  if (embpot) then
    Label = 'embpot'
    iRC = -1
    call WrOne(iRC,iOpt,Label,1,Emb_Int,lOper)
    if (iRC /= 0) then
      call WarningMessage(2,'Drv1El: Error writing ONEINT;Label='//Label)
      call Quit(_RC_IO_ERROR_WRITE_)
    end if
  end if
# endif

  Label = 'OneHam 0'
  iRC = -1
  call WrOne(iRC,iOpt,Label,1,NA_Int,lOper)
  if (iRC /= 0) then
    call WarningMessage(2,'Drv1El: Error writing ONEINT;Label='//Label)
    call Quit(_RC_IO_ERROR_WRITE_)
  end if
  call mma_deallocate(NA_Int)
  call mma_deallocate(KnE_Int)

# ifdef _FDE_
  ! Embedding
  if (embPot) call mma_deallocate(Emb_Int)
# endif
end if
!***********************************************************************
!***********************************************************************
!14)                                                                   *
!                                                                      *
!     Angular momentum products (PAM)                                  *
!                                                                      *
!***********************************************************************
!***********************************************************************
! Hermitized products of angular momentum integrals
! Component(1) is Lx*Lx
! Component(2) is (Lx*Ly+Ly*Lx)/2, etc.
! Coded P-A Malmqvist, Garching, Nov 1996
PLabel = ''
rHrmt = One
if (allocated(AMP_Center) .and. (.not. Primitive_Pass)) then
  Label = 'AMProd'
  nComp = 6
  nOrdOp = 2
  call Allocate_Auxiliary()
  do iComp=1,nComp
    CoorO((iComp-1)*3+1:iComp*3) = AMP_Center(:)
  end do
  CCoor(:) = AMP_Center(:)

  ! Symmetry labels and characters of products. Let G be the full
  ! molecular point group, and Gsub=subgroup of G=stabilizer of
  ! gauge origin. The totally symmetric irrep of Gsub can be
  ! decomposed into irreps of G.
  ! Then symmetry label=packed array of bits, one for each irrep
  ! of G. The bit is set, if that irrep is included in the
  ! decomposition of the totally symmetric irrep of Gsub.
  ! Component (k,l), k <= l, is (L_k L_l + L_l L_k)/2.
  ! Note: the labels of L_k are formed with ibset, i.e. the label of
  ! the second term is used as a bit position, where iSymAng (used
  ! for the angular momentum integrals) forms the union with ior.

  do k=1,3
    l = mod(k,3)+1
    m = mod(l,3)+1
    iSymR(k) = ibset(MltLbl(iSymCrd(l,Ccoor),iSymCart(m)),MltLbl(iSymCrd(m,Ccoor),iSymCart(l)))
  end do
  iComp = 0
  do k=1,3
    do l=k,3
      iComp = iComp+1
      OperI(iComp) = MltLbl(iSymR(k),iSymR(l))
      OperC(iComp) = ieor(iChAng(k),iChAng(l))
    end do
  end do

  Nuc(:) = Zero
  call OneEl(AMPInt,AMPMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)

  call Deallocate_Auxiliary()
end if
!***********************************************************************
!***********************************************************************
!15)                                                                   *
!                                                                      *
!     Contact term integrals                                           *
!                                                                      *
!***********************************************************************
!***********************************************************************
PLabel = ''
rHrmt = One

mCnt = 0
if (nOrdEF == 2) mCnt = nEF

nComp = 1
nOrdOp = 1
do iCnt=1,mCnt
  write(Label,'(A,I5)') 'Cnt',iCnt
  CCoor(:) = EF_Centers(:,iCnt)
  call Allocate_Auxiliary()

  iSymR(0) = iSymOrb(Ccoor)

  OperI(1) = iSymR(0)
  OperC(1) = 0

  Nuc(:) = Zero
  call OneEl(CntInt,CntMem,Label,ipList,OperI,nComp,Ccoor,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)
  !                                                                    *
  !*********************************************************************
  !                                                                    *
  ! For picture-change corrected integrals.

  if (DKroll .and. Primitive_Pass) then
    write(Label,'(A,I2)') 'pCp   ',iCnt
    PLabel = 'CntInt'
    Nuc(:) = Zero
    call OneEl(PXPInt,PXPMem,Label,ipList,OperI,nComp,CCoor,nOrdOp+2,Nuc,rHrmt,OperC,dum,1,0)
  end if

  call Deallocate_Auxiliary()
end do

! For a properties calculation, read the CNT values saved in a temp file
! and write the sum through Add_Info

if (PrPrt .and. (mCnt > 0)) then
  call mma_allocate(PtEl,1,label='PtEl')
  call mma_allocate(PtNuc,1,label='PtNuc')
  call mma_allocate(SumEl,1,label='SumEl')
  call mma_allocate(SumNuc,1,label='SumNuc')
  SumEl(1) = Zero
  SumNuc(1) = Zero
  !     Read and sum the values
  LuTmp = 10
  call DaName(LuTmp,'TMPPRP')
  iDisk = 0
  do iCnt=1,mCnt
    call dDaFile(LuTmp,2,PtEl,1,iDisk)
    call dDaFile(LuTmp,2,PtNuc,1,iDisk)
    SumEl(1) = SumEl(1)+PtEl(1)
    SumNuc(1) = SumNuc(1)+PtNuc(1)
  end do
  call DaClos(LuTmp)
  ! set the tolerance according to the total number of centers
  ! (assuming error scales with sqrt(mCnt))
  iTol = 5
  iTol = iTol-nint(Half*log10(real(mCnt,kind=wp)),kind=iwp)
  write(label,'(a,a)') 'CNT','   el'
  call Add_Info(label,SumEl,1,iTol)
  write(label,'(a,a)') 'CNT','  nuc'
  call Add_Info(label,SumNuc,1,iTol)
  call mma_deallocate(PtEl)
  call mma_deallocate(PtNuc)
  call mma_deallocate(SumEl)
  call mma_deallocate(SumNuc)
end if
!***********************************************************************
!***********************************************************************
!16)                                                                   *
!                                                                      *
!     Gradient of overlap integrals with respect to the magnetic field *
!                                                                      *
!***********************************************************************
!***********************************************************************
if (GIAO .and. (.not. Primitive_Pass)) then
  PLabel = ''
  rHrmt = -One
  nB = 3
  iLow = 0
  mMltpl = 0 ! Do only overlap.
  !mMltpl = -1 ! Do only overlap.
  do iMltpl=iLow,mMltpl
    write(Label,'(A,I2)') 'dMP/dB',iMltpl
    mComp = nTri_Elem1(iMltpl)
    nComp = mComp*nB
    Ccoor(:) = Coor_MpM(:,iMltpl)
    call Allocate_Auxiliary()

    ! Component (ix,iy,iz) of the multipole times the derivative with
    ! respect to B_b, which transforms as the rotation R_b, i.e. as
    ! r_c r_d with (b,c,d) cyclic.
    ! Note: the CoorO index below starts at 0 for the first component.

    iComp = 0
    do ix=iMltpl,0,-1
      do iy=iMltpl-ix,0,-1
        iz = iMltpl-ix-iy
        do iB=1,3
          iC = (iB-1)*mComp+iComp+1
          OperI(iC) = MltLbl(iSymPol(ix,iy,iz,Ccoor),iSymAng(iB,[Zero,Zero,Zero]))
          OperC(iC) = ieor(iChMon(ix,iy,iz),iChAng(iB))
          CoorO((iC-1)*3:(iC-1)*3+2) = Coor_MPM(:,iMltpl)
        end do
        iComp = iComp+1
      end do
    end do

    ! Zero nuclear contribution.
    Nuc(:) = Zero
    call OneEl(MltInt_GIAO,MltMem_GIAO,Label,ipList,OperI,nComp,CoorO,iMltpl,Nuc,rHrmt,OperC,dum,1,0)

    call Deallocate_Auxiliary()

  end do

end if
!***********************************************************************
!***********************************************************************
!17)                                                                   *
!                                                                      *
!     Atomic mean field integrals for spin-orbit calculations          *
!                                                                      *
!***********************************************************************
!***********************************************************************
if (lAMFI .and. (.not. Prprt) .and. (.not. Primitive_Pass)) then
  PLabel = ''
  rHrmt = -One
  Label = 'AMFI'
  nComp = 3
  call Allocate_Auxiliary()
  ! The spin-orbit operator transforms as the rotations R_k, i.e. as
  ! the angular momentum about the nuclei. Drv_AMFI takes no
  ! characters.
  do k=1,3
    OperI(k) = iSymAng(k,[Zero,Zero,Zero])
  end do

  ! BP - Turn off AMFI integrals for certain atom types
  !      as requested by the PAMF keyword
  !
  !      Note that Drv_AMFI will only process dbsc of valence type.
  !      Hence the restriction on the loop.

  call mma_allocate(iAtmNr2,nCnttp,Label='iAtmNr2')
  call mma_allocate(Charge2,nCnttp,Label='Charge2')
  do i=1,nCnttp
    iAtmNr2(i) = dbsc(i)%AtmNr
    Charge2(i) = dbsc(i)%Charge

    iAtom_Number = dbsc(i)%AtmNr
    if ((iAtom_Number < 0) .or. (iAtom_Number > size(No_AMFI))) then
      write(u6,*) 'Illegal atom number.'
      write(u6,*) 'Atom number=',iAtom_Number
      call Abend()
    end if
    if (No_AMFI(iAtom_Number)) then
      write(u6,*) 'Disabling AMFI for atom type ',dbsc(i)%AtmNr
      iAtmNr2(i) = 0
      Charge2(i) = Zero
    end if
  end do

  call Drv_AMFI(Label,OperI,nComp,iAtmNr2,Charge2)

  call mma_deallocate(iAtmNr2)
  call mma_deallocate(Charge2)
  call Deallocate_Auxiliary()
end if
!***********************************************************************
!***********************************************************************
!18)                                                                   *
!                                                                      *
!     Hyperfine magnetic integrals for X2C hyperfine coupling (MXTC).  *
!                                                                      *
!     For each symmetry unique nucleus K, M_ab = (r-R_K)_b/r_K^3 d/dr_a*
!     stored as its symmetric (1-9) and antisymmetric (10-18) parts.   *
!                                                                      *
!***********************************************************************
!***********************************************************************
if (lMXTC .and. DKroll .and. Primitive_Pass) then
  PLabel = ''
  nOrdOp = 1
  rHrmt = One ! per component override in OneEl_Inner
  nComp = 18
  iNuc = 0
  do iCnttp=1,nCnttp
    if (dbsc(iCnttp)%Frag .or. dbsc(iCnttp)%Aux) cycle
    do iCnt=1,dbsc(iCnttp)%nCntr
      iNuc = iNuc+1
      write(Label,'(A,I3)') 'MAGSA',iNuc
      Ccoor(:) = dbsc(iCnttp)%Coor(1:3,iCnt)
      call Allocate_Auxiliary()

      ! Irreps spanned by the images of the nucleus, and by the
      ! field components (r-R_K)_b of the nucleus

      ! Component 3*(a-1)+b transforms as (r-R_K)_b times d/dr_a, times
      ! the irreps of the images of the nucleus

      do ia=1,3
        do ib=1,3
          iComp = 3*(ia-1)+ib
          OperI(iComp) = MltLbl(MltLbl(iSymOrb(Ccoor),iSymCrd(ib,Ccoor)),iSymCart(ia))
          OperC(iComp) = ieor(iChCart(ia),iChCart(ib))
          OperI(iComp+9) = OperI(iComp)
          OperC(iComp+9) = OperC(iComp)
        end do
      end do
      do iComp=1,nComp
        CoorO((iComp-1)*3+1:iComp*3) = Ccoor(:)
      end do
      Nuc(:) = Zero
      call OneEl(MAGInt,MAGMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)
      call Deallocate_Auxiliary()
    end do
  end do
end if ! lMXTC
!***********************************************************************
!***********************************************************************
!19)                                                                   *
!                                                                      *
!     The gradient of the kinetic energy and the nuclear attraction    *
!     energy with respect to the magnetic field.                       *
!                                                                      *
!***********************************************************************
!***********************************************************************
if (GIAO .and. (.not. Primitive_Pass)) then
  PLabel = ''
  rHrmt = -One
  nOrdOp = 0
  nComp = 3
  call Allocate_Auxiliary()
  CoorO(:) = Zero
  ! Component k is d/dr_k
  do k=1,3
    OperI(k) = iSymCart(k)
    OperC(k) = iChCart(k)
  end do

  Nuc(1:3) = Zero

  Label = 'dT/dB'
  call OneEl(KneInt_GIAO,KneMem_GIAO,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)

  nOrdOp = 1
  Label = 'dV/dB'
  call OneEl(NAInt_GIAO,NAMem_GIAO,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)

  call Deallocate_Auxiliary()

  ! Differentiate the generalized kinetic energy operator with respect
  ! to the magnetic moment at the centers.

  nOrdOp = 1
  nComp = 3

  iEF = 0
  do iCnttp=1,nCnttp
    do iCnt=1,dbsc(iCnttp)%nCntr
      iEF = iEF+1
      write(Label,'(A,I2)') 'dT/dmu',iEF
      CCoor(1:3) = dbsc(iCnttp)%Coor(1:3,iCnt)
      call Allocate_Auxiliary()
      ! Component k transforms as (r-C)_k, times the irreps of the
      ! images of the nucleus

      do k=1,3
        OperI(k) = MltLbl(iSymOrb(Ccoor),iSymCrd(k,Ccoor))
        OperC(k) = iChCart(k)
        CoorO(3*k-2:3*k) = Ccoor(:)
      end do

      !call EFNuc(CoorO,Chrg,Centr,S%kCentr,Nuc,nOrdOp)

      call OneEl(dTdmu_Int,dTdmu_Mem,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)

      call Deallocate_Auxiliary()
    end do
  end do
end if
!***********************************************************************
!***********************************************************************
!20)                                                                   *
!                                                                      *
!     Atomic Fock matrix                                               *
!                                                                      *
!***********************************************************************
!***********************************************************************
PLabel = ''
rHrmt = One
nComp = 1
nOrdOp = 0
if ((.not. Prprt) .and. (.not. Primitive_Pass) .and. Do_FckInt) then
  call Allocate_Auxiliary()
  CoorO(1:3) = Zero
  OperI(1) = 1  ! totally symmetric
  OperC(1) = 0  ! character of a scalar

  Label = 'FckInt'
  call Drv_Fck(Label,ipList,OperI,nComp,CoorO,nOrdOp,[Zero],rHrmt,OperC,dum,1,dum,idum,0,0,dum,1,0)

  call Deallocate_Auxiliary()
end if
!                                                                      *
!***********************************************************************
!                                                                      *
! Deallocate memory for property calculation.

if (Prprt) then
  if (Short) call mma_deallocate(Den)
  call mma_deallocate(Vec)
  call mma_deallocate(Occ)
  call CollapseOutput(0,'   Molecular properties:')
end if
!                                                                      *
!***********************************************************************
!                                                                      *
! Is this the second pass in a relativistic calculation?
! In that case: close ONEINT, open ONEREL, read the pVp
! integrals, close ONEREL, re-open ONEINT, calculate the
! DK integrals in the contracted basis set, transform and
! replace the one-electron integrals on ONEINT.

if (DKroll .and. (.not. Primitive_Pass)) then
  if (BSS) then
    call BSSint()
  else
    call DKRelInt_DP()
  end if
end if
!***********************************************************************
!***********************************************************************
!21)                                                                   *
!                                                                      *
!     Produce information for the NEMO interface.                      *
!                                                                      *
!***********************************************************************
!***********************************************************************
if (NEMO) then
  if (Primitive_Pass) then

    ! Compute p-matrix and put it temporarily on ONEREL.
    PLabel = ''
    rHrmt = One
    nComp = 3
    nOrdOp = 0
    call Allocate_Auxiliary()
    ! Computed as totally symmetric
    do iComp=1,nComp
      CoorO((iComp-1)*3+1:iComp*3) = Zero
      OperI(iComp) = 1
      OperC(iComp) = 0
    end do

    Label = 'P_matrix'
    call OneEl(P_Int,P_Mem,Label,ipList,OperI,nComp,CoorO,nOrdOp,[Zero,Zero,Zero],rHrmt,OperC,dum,1,0)
    call Deallocate_Auxiliary()
  else

    !-------Assemble transformation matrix between the contracted and
    !       the primitive basis.

    call NEMO_Opt1()

  end if
end if
!***********************************************************************
!***********************************************************************
!22)                                                                   *
!                                                                      *
!     Fragment AIEMP integrals: projection and 2-electron interaction  *
!                               integrals contracted with the          *
!                               fragment's density matrices            *
!                                                                      *
!***********************************************************************
!***********************************************************************
if (lFAIEMP .and. (.not. Primitive_Pass)) then
  ! projection integrals
  PLabel = ''
  rHrmt = One
  nComp = 1
  nOrdOp = 0
  call Allocate_Auxiliary()
  CoorO(1:3) = Zero
  OperI(1) = 1  ! totally symmetric
  OperC(1) = 0  ! character of a scalar
  Label = 'FragProj'
  call OneEl(FragPInt,FragPMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,[Zero],rHrmt,OperC,dum,1,0)
  call Deallocate_Auxiliary()
  ! add the results to the one-electron hamiltonian
  iOpt = 0
  lOper = 0
  iRC = -1
  iCmp = 1
  call mma_allocate(FragP,n2Tri(1)+4,label='FragP')
  call RdOne(iRC,iOpt,Label,iCmp,FragP,lOper)
  if (iRC /= 0) then
    call WarningMessage(2,'Drv1El: Error reading ONEINT;Label='//Label)
    call Quit(_RC_IO_ERROR_READ_)
  end if
  Label = 'OneHam'
  lOper = 0
  iRC = -1
  call mma_allocate(OneHam,n2Tri(1)+4,label='OneHam')
  call RdOne(iRC,iOpt,Label,iCmp,OneHam,lOper)
  if (iRC /= 0) then
    call WarningMessage(2,'Drv1El: Error reading ONEINT;Label='//Label)
    call Quit(_RC_IO_ERROR_READ_)
  end if
  OneHam(:) = OneHam(:)+FragP(:)
  iRC = -1
  call WrOne(iRC,iOpt,Label,1,OneHam,lOper)
  if (iRC /= 0) then
    call WarningMessage(2,'Drv1El: Error writing ONEINT;Label='//Label)
    call Quit(_RC_IO_ERROR_WRITE_)
  end if
  iRC = -1
  Label = 'OneHam 0'
  call WrOne(iRC,iOpt,Label,1,OneHam,lOper)
  if (iRC /= 0) then
    call WarningMessage(2,'Drv1El: Error writing ONEINT;Label='//Label)
    call Quit(_RC_IO_ERROR_WRITE_)
  end if
  call mma_deallocate(FragP)
  call mma_deallocate(OneHam)
  ! 2-electron interaction integrals (are added to the one-electron
  ! hamiltonian locally)
  call Drv2El_FAIEMP()
end if
!                                                                      *
!***********************************************************************
!                                                                      *
call Free_iSD()
!                                                                      *
!***********************************************************************
!                                                                      *

contains

subroutine Allocate_Auxiliary()

  call mma_Allocate(ipList,nComp,label='ipList')
  call mma_Allocate(OperI,nComp,label='OperI')
  call mma_Allocate(OperC,nComp,label='OperC')
  call mma_Allocate(CoorO,3*nComp,label='CoorO')
  call mma_Allocate(Nuc,nComp,label='Nuc')

end subroutine Allocate_Auxiliary

subroutine Deallocate_Auxiliary()

  call mma_Deallocate(OperC)
  call mma_Deallocate(OperI)
  call mma_Deallocate(ipList)
  call mma_Deallocate(CoorO)
  call mma_Deallocate(Nuc)

end subroutine Deallocate_Auxiliary

end subroutine Drv1el
