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
! Copyright (C) 1991,2026, Roland Lindh                                *
!***********************************************************************

module OneEl_Operators
! The one-electron operators computed by Seward (Drv1El), one routine
! per operator. Each routine sets up the symmetry labels, characters,
! origins and nuclear contributions of the operator and computes all
! its components in one pass (OneEl_Integrals). Then it either
!  - processes the components one at a time (Put_OneEl_Ints): writes
!    them to ONEINT or, in the property mode, computes the properties,
!    as Drv1El does, or
!  - if the optional argument OI is present, returns the integrals in
!    OI and writes nothing.
! OI holds the integrals as computed (no picture-change transformation);
! in a Douglas-Kroll/X2C run, the property integrals on ONEINT are
! replaced by their transformed form (DKRelInt_DP) after the operator
! sections of Drv1El.

use Integral_Interfaces, only: EFNuc, int_kernel, int_mem, MltNuc, OneEl, OneEl_Integrals, OneEl_Put
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
private

! The integrals of one operator, as computed by OneEl_Integrals.
type OneEl_Ints_t
  character(len=8) :: Label = ''           ! label of the operator on ONEINT
  integer(kind=iwp) :: nComp = 0           ! number of components
  integer(kind=iwp) :: nOrdOp = 0          ! order of the operator
  real(kind=wp) :: rHrmt = Zero            ! +1 Hermitian, -1 anti-Hermitian
  integer(kind=iwp), allocatable :: ip(:)  ! ip(iComp): start of component iComp in Ints
  integer(kind=iwp), allocatable :: OperI(:) ! OperI(iComp): irreps spanned (bit i-1 for irrep i)
  integer(kind=iwp), allocatable :: OperC(:) ! OperC(iComp): its character, the parity mask of x, y, z
  ! As computed, without a picture-change transformation (see above).
  ! For each component iComp: the symmetry adapted integrals (lower
  ! triangles of the symmetry blocks allowed by OperI(iComp)), followed
  ! by 4 elements: the origin of the component (x, y, z) and its nuclear
  ! contribution, as on ONEINT.
  real(kind=wp), allocatable :: Ints(:)
end type OneEl_Ints_t

public :: Free_OneEl_Ints, OneEl_AMProd, OneEl_AngMom, OneEl_Attract, OneEl_AttractS, OneEl_Cnt, OneEl_Darwin, OneEl_EF, &
          OneEl_EMFR, OneEl_EMFR0, OneEl_FragProj, OneEl_Ints_t, OneEl_Kinetic, OneEl_M1, OneEl_M2, OneEl_MAG, OneEl_MassVel, &
          OneEl_Mltpl, OneEl_OMQ, OneEl_PMatrix, OneEl_PP, OneEl_Prj, OneEl_pV, OneEl_pVp, OneEl_QpV, OneEl_SRO, OneEl_Velocity, &
          OneEl_Vp, OneEl_Well, OneEl_XF, Put_OneEl_Ints

contains

! Release the arrays of OI.
subroutine Free_OneEl_Ints(OI)

  use stdalloc, only: mma_deallocate

  type(OneEl_Ints_t), intent(inout) :: OI

  if (allocated(OI%ip)) call mma_deallocate(OI%ip)
  if (allocated(OI%OperI)) call mma_deallocate(OI%OperI)
  if (allocated(OI%OperC)) call mma_deallocate(OI%OperC)
  if (allocated(OI%Ints)) call mma_deallocate(OI%Ints)
  OI%Label = ''
  OI%nComp = 0
  OI%nOrdOp = 0
  OI%rHrmt = Zero

end subroutine Free_OneEl_Ints

! Compute the integrals of an operator into OI, with the origin and
! nuclear contribution of each component.
subroutine Fill_OneEl_Ints(Kernel,KrnlMm,Label,nComp,OperI,OperC,CoorO,nOrdOp,rNuc,rHrmt,OI)

  use stdalloc, only: mma_allocate

  procedure(int_kernel) :: Kernel
  procedure(int_mem) :: KrnlMm
  character(len=8), intent(in) :: Label
  integer(kind=iwp), intent(in) :: nComp, OperI(nComp), OperC(nComp), nOrdOp
  real(kind=wp), intent(in) :: CoorO(3,nComp), rNuc(nComp), rHrmt
  type(OneEl_Ints_t), intent(out) :: OI

  OI%Label = Label
  OI%nComp = nComp
  OI%nOrdOp = nOrdOp
  OI%rHrmt = rHrmt
  call mma_allocate(OI%ip,nComp,Label='OI%ip')
  call mma_allocate(OI%OperI,nComp,Label='OI%OperI')
  call mma_allocate(OI%OperC,nComp,Label='OI%OperC')
  OI%OperI(:) = OperI(:)
  OI%OperC(:) = OperC(:)
  call OneEl_Integrals(Kernel,KrnlMm,Label,OI%ip,OperI,nComp,CoorO,nOrdOp,rHrmt,OperC,OI%Ints,rNuc=rNuc)

end subroutine Fill_OneEl_Ints

! Process the components of OI one at a time: write them to ONEINT, or
! compute the properties in the property mode. In the property mode the
! integrals in OI are compressed in place: after Put_OneEl_Ints, OI no
! longer holds the integrals as computed and must not be used again
! (only freed).
subroutine Put_OneEl_Ints(OI)

  use stdalloc, only: mma_allocate, mma_deallocate

  type(OneEl_Ints_t), intent(inout) :: OI
  integer(kind=iwp) :: iComp, iOrg
  real(kind=wp), allocatable :: CoorO(:,:)
  integer(kind=iwp), external :: n2Tri

  ! The origin of each component is stored after its integrals
  call mma_allocate(CoorO,3,OI%nComp,Label='CoorO')
  do iComp=1,OI%nComp
    iOrg = OI%ip(iComp)+n2Tri(OI%OperI(iComp))
    CoorO(:,iComp) = OI%Ints(iOrg:iOrg+2)
  end do
  call OneEl_Put(OI%Label,OI%ip,OI%OperI,OI%nComp,CoorO,OI%Ints)
  call mma_deallocate(CoorO)

end subroutine Put_OneEl_Ints

!***********************************************************************
!                                                                      *
! Multipole moments of order iMltpl, (x-C_x)**ix (y-C_y)**iy           *
! (z-C_z)**iz with ix+iy+iz = iMltpl, about the origin C =             *
! Coor_MPM(:,iMltpl) (label 'Mltpl  n'). Without OI also the FMM       *
! copies, the picture change integrals (pMp, primitive Douglas-Kroll   *
! pass) and, for the overlap, the NDDO single-centre overlap (MltplS). *
!                                                                      *
!***********************************************************************
subroutine OneEl_Mltpl(iMltpl,OI)

  use Index_Functions, only: nTri_Elem1
  use GeoList, only: Centr, Chrg
  use MpmC, only: Coor_MpM
  use Oper_Symmetry, only: iChMon, iSymPol
  use Gateway_global, only: Primitive_Pass, PrPrt
  use DKH_Info, only: DKroll
  use Sizes_of_Seward, only: S
  use Gateway_Info, only: DoFMM
  use Property_Label, only: PLabel
  use NDDO, only: oneel_NDDO
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: One

  integer(kind=iwp), intent(in) :: iMltpl
  type(OneEl_Ints_t), intent(out), optional :: OI
  integer(kind=iwp) :: iComp, ix, iy, iz, nComp, nOrdOp
  real(kind=wp) :: Ccoor(3), dum(1), rHrmt
  character(len=8) :: Label
  type(OneEl_Ints_t) :: OIm
  integer(kind=iwp), allocatable :: ipList(:), OperC(:), OperI(:)
  real(kind=wp), allocatable :: CoorO(:,:), Nuc(:)
  procedure(int_kernel) :: MltInt, PXPInt
  procedure(int_mem) :: MltMem, PXPMem

  rHrmt = One
  write(Label,'(A,I2)') 'Mltpl ',iMltpl
  nComp = nTri_Elem1(iMltpl)
  nOrdOp = iMltpl
  Ccoor(:) = Coor_MPM(:,iMltpl)
  call mma_allocate(ipList,nComp,Label='ipList')
  call mma_allocate(OperI,nComp,Label='OperI')
  call mma_allocate(OperC,nComp,Label='OperC')
  call mma_allocate(CoorO,3,nComp,Label='CoorO')
  call mma_allocate(Nuc,nComp,Label='Nuc')

  ! Component (x-C_x)**ix (y-C_y)**iy (z-C_z)**iz

  iComp = 0
  do ix=iMltpl,0,-1
    do iy=iMltpl-ix,0,-1
      iz = iMltpl-ix-iy
      iComp = iComp+1
      OperI(iComp) = iSymPol(ix,iy,iz,Ccoor)
      OperC(iComp) = iChMon(ix,iy,iz)
      CoorO(:,iComp) = Ccoor(:)
    end do
  end do

  call MltNuc(CoorO(:,1),Chrg,Centr,S%kCentr,Nuc,iMltpl)

  if (present(OI)) then
    call Fill_OneEl_Ints(MltInt,MltMem,Label,nComp,OperI,OperC,CoorO,nOrdOp,Nuc,rHrmt,OI)
  else
    !--- pow hack
    if (iMltpl == 0) call Put_dScalar('Total Nuclear Charge',Nuc(1))
    !--- pow hack
    call Fill_OneEl_Ints(MltInt,MltMem,Label,nComp,OperI,OperC,CoorO,nOrdOp,Nuc,rHrmt,OIm)
    call Put_OneEl_Ints(OIm)

    ! Write FMM multipole moments to disk: the same integrals under the
    ! label FMMInt (not in the property mode, where Put_OneEl_Ints has
    ! compressed them)

    if ((.not. Prprt) .and. DoFMM) then
      write(OIm%Label,'(A,I2)') 'FMMInt',iMltpl
      call Put_OneEl_Ints(OIm)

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

    ! For picture-change corrected integrals.

    if (DKroll .and. Primitive_Pass) then
      write(Label,'(A,I2)') 'pMp   ',iMltpl
      PLabel = 'MltInt'
      Nuc(:) = Zero
      call OneEl(PXPInt,PXPMem,Label,ipList,OperI,nComp,CoorO,nOrdOp+2,Nuc,rHrmt,OperC,dum,1,0)
    end if

    if (iMltpl == 0) then
      ! these are overlap integrals...
      ! set center selector in NDDO to single center...
      oneel_NDDO = .true.
      write(Label,'(A,I2)') 'MltplS',iMltpl
      call OneEl(MltInt,MltMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)
      ! reset center selector in NDDO to all centers...
      oneel_NDDO = .false.
    end if
    call Free_OneEl_Ints(OIm)
  end if

  call mma_deallocate(ipList)
  call mma_deallocate(OperI)
  call mma_deallocate(OperC)
  call mma_deallocate(CoorO)
  call mma_deallocate(Nuc)

end subroutine OneEl_Mltpl

!***********************************************************************
!                                                                      *
! An operator with nComp components: compute all components in one     *
! pass, then process them (Put_OneEl_Ints) or return them in OI.       *
!                                                                      *
!***********************************************************************
subroutine Op_Ints(Kernel,KrnlMm,Label,nComp,OperI,OperC,CoorO,nOrdOp,rNuc,rHrmt,OI)

  use Symmetry_Info, only: nIrrep

  procedure(int_kernel) :: Kernel
  procedure(int_mem) :: KrnlMm
  character(len=*), intent(in) :: Label
  integer(kind=iwp), intent(in) :: nComp, OperI(nComp), OperC(nComp), nOrdOp
  real(kind=wp), intent(in) :: CoorO(3,nComp), rNuc(nComp), rHrmt
  type(OneEl_Ints_t), intent(out), optional :: OI
  character(len=8) :: Lbl
  type(OneEl_Ints_t) :: OIloc

  Lbl = Label
  if (present(OI)) then
    call Fill_OneEl_Ints(Kernel,KrnlMm,Lbl,nComp,OperI,OperC,CoorO,nOrdOp,rNuc,rHrmt,OI)
  else
    ! As OneEl: nothing to do for an operator that spans no irrep
    if (all(iand(OperI(:),2**nIrrep-1) == 0)) return
    call Fill_OneEl_Ints(Kernel,KrnlMm,Lbl,nComp,OperI,OperC,CoorO,nOrdOp,rNuc,rHrmt,OIloc)
    call Put_OneEl_Ints(OIloc)
    call Free_OneEl_Ints(OIloc)
  end if

end subroutine Op_Ints

!***********************************************************************
!                                                                      *
! Scalar, totally symmetric operators (one component, origin 0).       *
!                                                                      *
!***********************************************************************
subroutine Scalar_Op(Kernel,KrnlMm,Label,nOrdOp,rNuc,OI)

  use Constants, only: One

  procedure(int_kernel) :: Kernel
  procedure(int_mem) :: KrnlMm
  character(len=*), intent(in) :: Label
  integer(kind=iwp), intent(in) :: nOrdOp
  real(kind=wp), intent(in) :: rNuc
  type(OneEl_Ints_t), intent(out), optional :: OI
  real(kind=wp) :: CoorO(3,1)
  integer(kind=iwp), parameter :: OperC(1) = [0], & ! scalar: even in x, y and z
                                  OperI(1) = [1]    ! totally symmetric

  CoorO(:,1) = Zero
  call Op_Ints(Kernel,KrnlMm,Label,1,OperI,OperC,CoorO,nOrdOp,[rNuc],One,OI)

end subroutine Scalar_Op

! Kinetic energy (label 'Kinetic').
subroutine OneEl_Kinetic(OI)
  type(OneEl_Ints_t), intent(out), optional :: OI
  procedure(int_kernel) :: KnEInt
  procedure(int_mem) :: KnEMem
  call Scalar_Op(KnEInt,KnEMem,'Kinetic',2,Zero,OI)
end subroutine OneEl_Kinetic

! Nuclear attraction (label 'Attract'); the nuclear contribution is the
! nuclear repulsion energy PotNuc.
subroutine OneEl_Attract(OI)
  use Gateway_Info, only: PotNuc
  type(OneEl_Ints_t), intent(out), optional :: OI
  procedure(int_kernel) :: NAInt
  procedure(int_mem) :: NAMem
  call Scalar_Op(NAInt,NAMem,'Attract',0,PotNuc,OI)
end subroutine OneEl_Attract

! Nuclear attraction restricted to two-centre terms for NDDO (label
! 'AttractS').
subroutine OneEl_AttractS(OI)
  use Gateway_Info, only: PotNuc
  use NDDO, only: oneel_NDDO
  type(OneEl_Ints_t), intent(out), optional :: OI
  procedure(int_kernel) :: NAInt
  procedure(int_mem) :: NAMem
  ! set center selector in NDDO to two center NA Int...
  oneel_NDDO = .true.
  call Scalar_Op(NAInt,NAMem,'AttractS',0,PotNuc,OI)
  ! reset center selector in NDDO to all centers...
  oneel_NDDO = .false.
end subroutine OneEl_AttractS

! ECP: projection operator (label 'PrjInt').
subroutine OneEl_Prj(OI)
  type(OneEl_Ints_t), intent(out), optional :: OI
  procedure(int_kernel) :: PrjInt
  procedure(int_mem) :: PrjMem
  call Scalar_Op(PrjInt,PrjMem,'PrjInt',0,Zero,OI)
end subroutine OneEl_Prj

! ECP: M1 term (label 'M1Int').
subroutine OneEl_M1(OI)
  type(OneEl_Ints_t), intent(out), optional :: OI
  procedure(int_kernel) :: M1Int
  procedure(int_mem) :: M1Mem
  call Scalar_Op(M1Int,M1Mem,'M1Int',0,Zero,OI)
end subroutine OneEl_M1

! ECP: M2 term (label 'M2Int').
subroutine OneEl_M2(OI)
  type(OneEl_Ints_t), intent(out), optional :: OI
  procedure(int_kernel) :: M2Int
  procedure(int_mem) :: M2Mem
  call Scalar_Op(M2Int,M2Mem,'M2Int',0,Zero,OI)
end subroutine OneEl_M2

! ECP: spectral resolution operator (label 'SROInt').
subroutine OneEl_SRO(OI)
  type(OneEl_Ints_t), intent(out), optional :: OI
  procedure(int_kernel) :: SROInt
  procedure(int_mem) :: SROMem
  call Scalar_Op(SROInt,SROMem,'SROInt',0,Zero,OI)
end subroutine OneEl_SRO

! Pseudopotential (label 'PPInt').
subroutine OneEl_PP(OI)
  type(OneEl_Ints_t), intent(out), optional :: OI
  procedure(int_kernel) :: PPInt
  procedure(int_mem) :: PPMem
  call Scalar_Op(PPInt,PPMem,'PPInt',0,Zero,OI)
end subroutine OneEl_PP

! External field of point multipoles (label 'XFdInt'), of order nOrd_XF.
subroutine OneEl_XF(OI)
  use External_Centers, only: nOrd_XF
  type(OneEl_Ints_t), intent(out), optional :: OI
  procedure(int_kernel) :: XFdInt
  procedure(int_mem) :: XFdMem
  call Scalar_Op(XFdInt,XFdMem,'XFdInt',nOrd_XF,Zero,OI)
end subroutine OneEl_XF

! Mass-velocity (label 'MassVel').
subroutine OneEl_MassVel(OI)
  type(OneEl_Ints_t), intent(out), optional :: OI
  procedure(int_kernel) :: MVeInt
  procedure(int_mem) :: MVeMem
  call Scalar_Op(MVeInt,MVeMem,'MassVel',4,Zero,OI)
end subroutine OneEl_MassVel

! One-electron Darwin contact term (label 'Darwin').
subroutine OneEl_Darwin(OI)
  type(OneEl_Ints_t), intent(out), optional :: OI
  procedure(int_kernel) :: D1Int
  procedure(int_mem) :: D1Mem
  call Scalar_Op(D1Int,D1Mem,'Darwin',0,Zero,OI)
end subroutine OneEl_Darwin

!***********************************************************************
!                                                                      *
! Velocity integrals d/dx, d/dy, d/dz (label 'Velocity'),              *
! anti-Hermitian.                                                      *
!                                                                      *
!***********************************************************************
subroutine OneEl_Velocity(OI)

  use Oper_Symmetry, only: iChCart, iSymCart
  use Constants, only: One

  type(OneEl_Ints_t), intent(out), optional :: OI
  integer(kind=iwp) :: k, OperC(3), OperI(3)
  real(kind=wp) :: CoorO(3,3), Nuc(3)
  procedure(int_kernel) :: VeInt
  procedure(int_mem) :: VeMem

  ! Component k is d/dr_k
  do k=1,3
    OperI(k) = iSymCart(k)
    OperC(k) = iChCart(k)
  end do
  CoorO(:,:) = Zero
  Nuc(:) = Zero
  call Op_Ints(VeInt,VeMem,'Velocity',3,OperI,OperC,CoorO,1,Nuc,-One,OI)

end subroutine OneEl_Velocity

!***********************************************************************
!                                                                      *
! Electromagnetic field radiation integrals, eq. 14 of Bernadotte et   *
! al.: the second term (label 'EMFR0', 2 components, order 0) and the  *
! first, dominating term (label 'EMFR', 12 components, order 1). The   *
! k-vector is stored as the origin of the first component. The         *
! integrals are neither symmetric nor antisymmetric, and the operator  *
! is not symmetry adapted: it spans all irreps (OperI = 255) and       *
! OperC is a dummy. On ONEINT, OneEl stores the components under the   *
! labels 'EMFR0  R'/'EMFR0  I' and 'EMFR  RS'/'RA'/'IS'/'IA' (3        *
! components each); OI keeps the label and components of the           *
! operator.                                                            *
!                                                                      *
!***********************************************************************
subroutine OneEl_EMFR0(OI)
  type(OneEl_Ints_t), intent(out), optional :: OI
  call EMFR_Op('EMFR0',2,0,OI)
end subroutine OneEl_EMFR0

subroutine OneEl_EMFR(OI)
  type(OneEl_Ints_t), intent(out), optional :: OI
  call EMFR_Op('EMFR',12,1,OI)
end subroutine OneEl_EMFR

subroutine EMFR_Op(Label,nComp,nOrdOp,OI)

  use Gateway_Info, only: KVector
  use Constants, only: One

  character(len=*), intent(in) :: Label
  integer(kind=iwp), intent(in) :: nComp, nOrdOp
  type(OneEl_Ints_t), intent(out), optional :: OI
  integer(kind=iwp) :: OperC(nComp), OperI(nComp)
  real(kind=wp) :: CoorO(3,nComp), Nuc(nComp)
  procedure(int_kernel) :: EMFInt
  procedure(int_mem) :: EMFMem

  CoorO(:,:) = Zero
  CoorO(:,1) = KVector(:)
  OperI(:) = 255
  OperC(:) = 0 ! Dummy
  Nuc(:) = Zero
  ! rHrmt is not used for these integrals
  call Op_Ints(EMFInt,EMFMem,Label,nComp,OperI,OperC,CoorO,nOrdOp,Nuc,-One,OI)

end subroutine EMFR_Op

!***********************************************************************
!                                                                      *
! Electric potential (nOrdOp = 0), field (1) and field gradient (2) at *
! the point EF_Centers(:,iEF) (label 'EFnOrdOpiEF'). Component         *
! (ix,iy,iz) of the derivative of order nOrdOp of the potential of C   *
! transforms as the polynomial in (r-C) and, as 1/|r-C| is not         *
! invariant under operations that move C, it also carries the irreps   *
! of the images of C. Without OI also the picture change integrals     *
! (label 'PP', primitive Douglas-Kroll pass).                          *
!                                                                      *
!***********************************************************************
subroutine OneEl_EF(nOrdOp,iEF,OI)

  use Index_Functions, only: nTri_Elem1
  use GeoList, only: Centr, Chrg
  use External_Centers, only: EF_Centers
  use Oper_Symmetry, only: iChMon, iSymOrb, iSymPol
  use Gateway_global, only: Primitive_Pass
  use DKH_Info, only: DKroll
  use Sizes_of_Seward, only: S
  use Property_Label, only: PLabel
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: One

  integer(kind=iwp), intent(in) :: nOrdOp, iEF
  type(OneEl_Ints_t), intent(out), optional :: OI
  integer(kind=iwp) :: iComp, ipList(nTri_Elem1(nOrdOp)), ix, iy, iz, nComp
  real(kind=wp) :: Ccoor(3), dum(1)
  character(len=8) :: Label
  integer(kind=iwp), allocatable :: OperC(:), OperI(:)
  real(kind=wp), allocatable :: CoorO(:,:), Nuc(:)
  procedure(int_kernel) :: EFInt, PXPInt
  procedure(int_mem) :: EFMem, PXPMem
  integer(kind=iwp), external :: MltLbl

  nComp = nTri_Elem1(nOrdOp)
  write(Label,'(A,I1,I5)') 'EF',nOrdOp,iEF
  Ccoor(:) = EF_Centers(:,iEF)
  call mma_allocate(OperI,nComp,Label='OperI')
  call mma_allocate(OperC,nComp,Label='OperC')
  call mma_allocate(CoorO,3,nComp,Label='CoorO')
  call mma_allocate(Nuc,nComp,Label='Nuc')

  iComp = 0
  do ix=nOrdOp,0,-1
    do iy=nOrdOp-ix,0,-1
      iz = nOrdOp-ix-iy
      iComp = iComp+1
      OperI(iComp) = MltLbl(iSymOrb(Ccoor),iSymPol(ix,iy,iz,Ccoor))
      OperC(iComp) = iChMon(ix,iy,iz)
      CoorO(:,iComp) = Ccoor(:)
    end do
  end do

  call EFNuc(CoorO(:,1),Chrg,Centr,S%kCentr,Nuc,nOrdOp)
  call Op_Ints(EFInt,EFMem,Label,nComp,OperI,OperC,CoorO,nOrdOp,Nuc,One,OI)

  ! For picture-change corrected property integrals.

  if ((.not. present(OI)) .and. DKroll .and. Primitive_Pass) then
    write(Label,'(A,I1,I5)') 'PP',nOrdOp,iEF
    PLabel = 'EFInt'
    Nuc(:) = Zero
    call OneEl(PXPInt,PXPMem,Label,ipList,OperI,nComp,CoorO,nOrdOp+2,Nuc,One,OperC,dum,1,0)
  end if

  call mma_deallocate(OperI)
  call mma_deallocate(OperC)
  call mma_deallocate(CoorO)
  call mma_deallocate(Nuc)

end subroutine OneEl_EF

!***********************************************************************
!                                                                      *
! Orbital angular momentum L = (r-C) x nabla about C = OAM_Center      *
! (label 'AngMom'), anti-Hermitian. Component k is L_k.                *
!                                                                      *
!***********************************************************************
subroutine OneEl_AngMom(OI)

  use External_Centers, only: OAM_Center
  use Oper_Symmetry, only: iChAng, iSymAng
  use Constants, only: One

  type(OneEl_Ints_t), intent(out), optional :: OI
  integer(kind=iwp) :: k, OperC(3), OperI(3)
  real(kind=wp) :: CoorO(3,3), Nuc(3)
  procedure(int_kernel) :: OAMInt
  procedure(int_mem) :: OAMMem

  do k=1,3
    CoorO(:,k) = OAM_Center(:)
    OperI(k) = iSymAng(k,OAM_Center)
    OperC(k) = iChAng(k)
  end do
  Nuc(:) = Zero
  call Op_Ints(OAMInt,OAMMem,'AngMom',3,OperI,OperC,CoorO,2,Nuc,-One,OI)

end subroutine OneEl_AngMom

!***********************************************************************
!                                                                      *
! Velocity quadrupole (label 'MLTPV  2'), anti-Hermitian, about the    *
! origin C = Coor_MPM(:,2) of the quadrupole moment. Component ij,     *
! i <= j, is r_i*p_j+p_i*r_j with r about C (p -> nabla); it           *
! transforms as (r-C)_i d/dr_j plus (r-C)_j d/dr_i, with the character *
! of r_i r_j.                                                          *
!                                                                      *
!***********************************************************************
subroutine OneEl_QpV(OI)

  use MpmC, only: Coor_MpM
  use Oper_Symmetry, only: iChCart, iSymCart, iSymCrd
  use Constants, only: One

  type(OneEl_Ints_t), intent(out), optional :: OI
  integer(kind=iwp) :: i, iComp, j, OperC(6), OperI(6)
  real(kind=wp) :: Ccoor(3), CoorO(3,6), Nuc(6)
  procedure(int_kernel) :: QpVInt
  procedure(int_mem) :: QpVMem
  integer(kind=iwp), external :: MltLbl

  Ccoor(:) = Coor_MPM(:,2)
  iComp = 0
  do i=1,3
    do j=i,3
      iComp = iComp+1
      OperI(iComp) = ior(MltLbl(iSymCrd(i,Ccoor),iSymCart(j)),MltLbl(iSymCart(i),iSymCrd(j,Ccoor)))
      OperC(iComp) = ieor(iChCart(i),iChCart(j))
      CoorO(:,iComp) = Ccoor(:)
    end do
  end do
  Nuc(:) = Zero
  call Op_Ints(QpVInt,QpVMem,'MLTPV  2',6,OperI,OperC,CoorO,2,Nuc,-One,OI)

end subroutine OneEl_QpV

!***********************************************************************
!                                                                      *
! Orbital magnetic quadrupole (label 'OMQ'), anti-Hermitian, about     *
! C = OMQ_Center. M_ij = r_j*L_i + L_i*r_j = 2*r_j*L_i + E_ijk r_k     *
! (the factor i hbar is applied outside); all nine components, i       *
! outer, j inner. M_ij transforms as (r-C)_j L_i, plus for i /= j      *
! the term (r-C)_k, k /= i,j, with the character of r_j L_i.           *
!                                                                      *
!***********************************************************************
subroutine OneEl_OMQ(OI)

  use External_Centers, only: OMQ_Center
  use Oper_Symmetry, only: iChAng, iChCart, iSymAng, iSymCrd
  use Constants, only: One

  type(OneEl_Ints_t), intent(out), optional :: OI
  integer(kind=iwp) :: i, iComp, j, OperC(9), OperI(9)
  real(kind=wp) :: CoorO(3,9), Nuc(9)
  procedure(int_kernel) :: OMQInt
  procedure(int_mem) :: OMQMem
  integer(kind=iwp), external :: MltLbl

  iComp = 0
  do i=1,3
    do j=1,3
      iComp = iComp+1
      OperI(iComp) = MltLbl(iSymCrd(j,OMQ_Center),iSymAng(i,OMQ_Center))
      if (i /= j) OperI(iComp) = ior(OperI(iComp),iSymCrd(6-i-j,OMQ_Center))
      OperC(iComp) = ieor(iChCart(j),iChAng(i))
      CoorO(:,iComp) = OMQ_Center(:)
    end do
  end do
  Nuc(:) = Zero
  call Op_Ints(OMQInt,OMQMem,'OMQ',9,OperI,OperC,CoorO,3,Nuc,-One,OI)

end subroutine OneEl_OMQ

!***********************************************************************
!                                                                      *
! Integrals for the Douglas-Kroll and BSS transformations (primitive   *
! pass): pVp (label 'pVp', Hermitian, scalar), and for BSS pV and Vp   *
! (labels 'pV', 'Vp', anti-Hermitian, component k with d/dr_k). V is   *
! the nuclear attraction (PLabel = 'NAInt').                           *
!                                                                      *
!***********************************************************************
subroutine OneEl_pVp(OI)
  use Property_Label, only: PLabel
  use Constants, only: One
  type(OneEl_Ints_t), intent(out), optional :: OI
  real(kind=wp) :: CoorO(3,1)
  integer(kind=iwp), parameter :: OperC(1) = [0], & ! scalar: even in x, y and z
                                  OperI(1) = [1]    ! totally symmetric
  procedure(int_kernel) :: PXPInt
  procedure(int_mem) :: PXPMem
  PLabel = 'NAInt'
  CoorO(:,1) = Zero
  call Op_Ints(PXPInt,PXPMem,'pVp',1,OperI,OperC,CoorO,2,[Zero],One,OI)
end subroutine OneEl_pVp

subroutine OneEl_pV(OI)
  type(OneEl_Ints_t), intent(out), optional :: OI
  procedure(int_kernel) :: PXInt
  procedure(int_mem) :: PXMem
  call PV_Op(PXInt,PXMem,'pV',OI)
end subroutine OneEl_pV

subroutine OneEl_Vp(OI)
  type(OneEl_Ints_t), intent(out), optional :: OI
  procedure(int_kernel) :: VPInt
  procedure(int_mem) :: VPMem
  call PV_Op(VPInt,VPMem,'Vp',OI)
end subroutine OneEl_Vp

subroutine PV_Op(Kernel,KrnlMm,Label,OI)

  use Property_Label, only: PLabel
  use Oper_Symmetry, only: iChCart, iSymCart
  use Constants, only: One

  procedure(int_kernel) :: Kernel
  procedure(int_mem) :: KrnlMm
  character(len=*), intent(in) :: Label
  type(OneEl_Ints_t), intent(out), optional :: OI
  integer(kind=iwp) :: k, OperC(3), OperI(3)
  real(kind=wp) :: CoorO(3,3), Nuc(3)

  ! Component k is d/dr_k
  do k=1,3
    OperI(k) = iSymCart(k)
    OperC(k) = iChCart(k)
  end do
  CoorO(:,:) = Zero
  Nuc(:) = Zero
  PLabel = 'NAInt'
  call Op_Ints(Kernel,KrnlMm,Label,3,OperI,OperC,CoorO,1,Nuc,-One,OI)

end subroutine PV_Op

!***********************************************************************
!                                                                      *
! Spherical well iWel (label 'Welliiii'), with the radius and exponent *
! from Wel_Info(:,iWel); the kernel takes iWel as the operator order.  *
!                                                                      *
!***********************************************************************
subroutine OneEl_Well(iWel,OI)

  use Basis_Info, only: ExpB, r0
  use External_Centers, only: Wel_Info
  use Constants, only: One

  integer(kind=iwp), intent(in) :: iWel
  type(OneEl_Ints_t), intent(out), optional :: OI
  real(kind=wp) :: CoorO(3,1)
  character(len=8) :: Label
  integer(kind=iwp), parameter :: OperC(1) = [0], & ! scalar: even in x, y and z
                                  OperI(1) = [1]    ! totally symmetric
  procedure(int_kernel) :: WelInt
  procedure(int_mem) :: WelMem

  r0 = Wel_Info(1,iWel)
  ExpB = Wel_Info(2,iWel)
  write(Label,'(A,I4)') 'Well',iWel
  CoorO(:,1) = Zero
  call Op_Ints(WelInt,WelMem,Label,1,OperI,OperC,CoorO,iWel,[Zero],One,OI)

end subroutine OneEl_Well

!***********************************************************************
!                                                                      *
! Hermitized products of angular momenta about C = AMP_Center (label   *
! 'AMProd', P-A Malmqvist). Component (k,l), k <= l, is                *
! (L_k L_l + L_l L_k)/2; its label is the product of those of L_k and  *
! L_l, and its character that of L_k L_l.                              *
!                                                                      *
!***********************************************************************
subroutine OneEl_AMProd(OI)

  use External_Centers, only: AMP_Center
  use Oper_Symmetry, only: iChAng, iSymAng
  use Constants, only: One

  type(OneEl_Ints_t), intent(out), optional :: OI
  integer(kind=iwp) :: iComp, k, l, OperC(6), OperI(6)
  real(kind=wp) :: CoorO(3,6), Nuc(6)
  procedure(int_kernel) :: AMPInt
  procedure(int_mem) :: AMPMem
  integer(kind=iwp), external :: MltLbl

  iComp = 0
  do k=1,3
    do l=k,3
      iComp = iComp+1
      OperI(iComp) = MltLbl(iSymAng(k,AMP_Center),iSymAng(l,AMP_Center))
      OperC(iComp) = ieor(iChAng(k),iChAng(l))
      CoorO(:,iComp) = AMP_Center(:)
    end do
  end do
  Nuc(:) = Zero
  call Op_Ints(AMPInt,AMPMem,'AMProd',6,OperI,OperC,CoorO,2,Nuc,One,OI)

end subroutine OneEl_AMProd

!***********************************************************************
!                                                                      *
! Contact term at the point EF_Centers(:,iCnt) (label 'Cnt' iCnt). Its *
! label is that of the images of the point. Without OI also the        *
! picture change integrals (label 'pCp', primitive Douglas-Kroll       *
! pass).                                                               *
!                                                                      *
!***********************************************************************
subroutine OneEl_Cnt(iCnt,OI)

  use External_Centers, only: EF_Centers
  use Oper_Symmetry, only: iSymOrb
  use Gateway_global, only: Primitive_Pass
  use DKH_Info, only: DKroll
  use Property_Label, only: PLabel
  use Constants, only: One

  integer(kind=iwp), intent(in) :: iCnt
  type(OneEl_Ints_t), intent(out), optional :: OI
  integer(kind=iwp) :: ipList(1), OperC(1), OperI(1)
  real(kind=wp) :: CoorO(3,1), dum(1), Nuc(1)
  character(len=8) :: Label
  procedure(int_kernel) :: CntInt, PXPInt
  procedure(int_mem) :: CntMem, PXPMem

  write(Label,'(A,I5)') 'Cnt',iCnt
  CoorO(:,1) = EF_Centers(:,iCnt)
  OperI(1) = iSymOrb(CoorO(:,1))
  OperC(1) = 0
  Nuc(:) = Zero
  call Op_Ints(CntInt,CntMem,Label,1,OperI,OperC,CoorO,1,Nuc,One,OI)

  ! For picture-change corrected integrals.

  if ((.not. present(OI)) .and. DKroll .and. Primitive_Pass) then
    write(Label,'(A,I2)') 'pCp   ',iCnt
    PLabel = 'CntInt'
    call OneEl(PXPInt,PXPMem,Label,ipList,OperI,1,CoorO,3,Nuc,One,OperC,dum,1,0)
  end if

end subroutine OneEl_Cnt

!***********************************************************************
!                                                                      *
! Hyperfine magnetic integrals for X2C hyperfine coupling (MXTC) of    *
! the nucleus iNuc at Ccoor (label 'MAGSA' iNuc, primitive pass):      *
! <mu|(r-R_K)_b/r_K**3 d/dr_a|nu>, stored as its symmetric (components *
! 1-9) and antisymmetric (10-18) parts. Component 3*(a-1)+b transforms *
! as (r-R_K)_b times d/dr_a, times the irreps of the images of the     *
! nucleus; rHrmt is overridden per component in OneEl_Inner.           *
!                                                                      *
!***********************************************************************
subroutine OneEl_MAG(iNuc,Ccoor,OI)

  use Oper_Symmetry, only: iChCart, iSymCart, iSymCrd, iSymOrb
  use Constants, only: One

  integer(kind=iwp), intent(in) :: iNuc
  real(kind=wp), intent(in) :: Ccoor(3)
  type(OneEl_Ints_t), intent(out), optional :: OI
  integer(kind=iwp) :: ia, ib, iComp, OperC(18), OperI(18)
  real(kind=wp) :: CoorO(3,18), Nuc(18)
  character(len=8) :: Label
  procedure(int_kernel) :: MAGInt
  procedure(int_mem) :: MAGMem
  integer(kind=iwp), external :: MltLbl

  write(Label,'(A,I3)') 'MAGSA',iNuc
  do ia=1,3
    do ib=1,3
      iComp = 3*(ia-1)+ib
      OperI(iComp) = MltLbl(MltLbl(iSymOrb(Ccoor),iSymCrd(ib,Ccoor)),iSymCart(ia))
      OperC(iComp) = ieor(iChCart(ia),iChCart(ib))
      OperI(iComp+9) = OperI(iComp)
      OperC(iComp+9) = OperC(iComp)
    end do
  end do
  do iComp=1,18
    CoorO(:,iComp) = Ccoor(:)
  end do
  Nuc(:) = Zero
  call Op_Ints(MAGInt,MAGMem,Label,18,OperI,OperC,CoorO,1,Nuc,One,OI)

end subroutine OneEl_MAG

!***********************************************************************
!                                                                      *
! Fragment AIEMP projection integrals (label 'FragProj').              *
!                                                                      *
!***********************************************************************
subroutine OneEl_FragProj(OI)
  type(OneEl_Ints_t), intent(out), optional :: OI
  procedure(int_kernel) :: FragPInt
  procedure(int_mem) :: FragPMem
  call Scalar_Op(FragPInt,FragPMem,'FragProj',0,Zero,OI)
end subroutine OneEl_FragProj

!***********************************************************************
!                                                                      *
! p-matrix for the NEMO interface (label 'P_matrix', primitive pass),  *
! three components computed as totally symmetric.                      *
!                                                                      *
!***********************************************************************
subroutine OneEl_PMatrix(OI)

  use Constants, only: One

  type(OneEl_Ints_t), intent(out), optional :: OI
  real(kind=wp) :: CoorO(3,3), Nuc(3)
  integer(kind=iwp), parameter :: OperC(3) = [0,0,0], OperI(3) = [1,1,1]
  procedure(int_kernel) :: P_Int
  procedure(int_mem) :: P_Mem

  CoorO(:,:) = Zero
  Nuc(:) = Zero
  call Op_Ints(P_Int,P_Mem,'P_matrix',3,OperI,OperC,CoorO,0,Nuc,One,OI)

end subroutine OneEl_PMatrix

end module OneEl_Operators
