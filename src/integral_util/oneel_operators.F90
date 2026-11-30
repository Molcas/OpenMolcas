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
! origins and nuclear contributions of the operator and either
!  - writes the integrals to ONEINT (or computes the properties, in the
!    property mode), as Drv1El does, or
!  - if the optional argument OI is present, returns the integrals in
!    OI and writes nothing.

use Integral_Interfaces, only: int_kernel, int_mem, MltNuc, OneEl, OneEl_Integrals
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
  ! For each component iComp: the symmetry adapted integrals (lower
  ! triangles of the symmetry blocks allowed by OperI(iComp)), followed
  ! by 4 elements: the origin of the component (x, y, z) and its nuclear
  ! contribution, as on ONEINT.
  real(kind=wp), allocatable :: Ints(:)
end type OneEl_Ints_t

public :: Free_OneEl_Ints, OneEl_Attract, OneEl_AttractS, OneEl_Darwin, OneEl_Ints_t, OneEl_Kinetic, OneEl_M1, OneEl_M2, &
          OneEl_MassVel, OneEl_Mltpl, OneEl_PP, OneEl_Prj, OneEl_SRO, OneEl_XF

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
    call OneEl(MltInt,MltMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)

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
  end if

  call mma_deallocate(ipList)
  call mma_deallocate(OperI)
  call mma_deallocate(OperC)
  call mma_deallocate(CoorO)
  call mma_deallocate(Nuc)

end subroutine OneEl_Mltpl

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
  integer(kind=iwp) :: ipList(1)
  real(kind=wp) :: CoorO(3,1), dum(1)
  character(len=8) :: Lbl
  integer(kind=iwp), parameter :: OperC(1) = [0], & ! scalar: even in x, y and z
                                  OperI(1) = [1]    ! totally symmetric

  Lbl = Label
  CoorO(:,1) = Zero
  if (present(OI)) then
    call Fill_OneEl_Ints(Kernel,KrnlMm,Lbl,1,OperI,OperC,CoorO,nOrdOp,[rNuc],One,OI)
  else
    call OneEl(Kernel,KrnlMm,Lbl,ipList,OperI,1,CoorO,nOrdOp,[rNuc],One,OperC,dum,1,0)
  end if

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

end module OneEl_Operators
