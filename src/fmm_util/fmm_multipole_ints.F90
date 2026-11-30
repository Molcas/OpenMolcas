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

module fmm_multipole_ints

use Index_Functions, only: nTri_Elem1
use fmm_global_paras, only: fmm_basis, fmm_prim_batch, fmm_sh_pairs, LUINTM
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, Pi
use Definitions, only: wp, iwp

implicit none
private

real(kind=wp), allocatable :: CarMpole(:,:,:), ECoefX(:,:,:,:), ECoefY(:,:,:,:), ECoefZ(:,:,:,:), MIntX(:,:,:), MIntY(:,:,:), &
                              MIntZ(:,:,:), MpoleX(:,:,:,:), MpoleY(:,:,:,:), MpoleZ(:,:,:,:), SphMpole(:,:,:)

public :: fmm_build_multipoles, fmm_free_multipole_ints, fmm_init_multipole_ints

contains

!-------------------------------------------------------------------------------

subroutine fmm_init_multipole_ints(basis,MaxMul)

  type(fmm_basis), intent(in) :: basis
  integer(kind=iwp), intent(in) :: MaxMul
  integer(kind=iwp) :: MaxAngl, MaxSgm2

  MaxAngl = basis%maxangl
  MaxSgm2 = basis%maxsgm2

  call mma_allocate(ECoefX,[0,MaxAngl],[0,MaxAngl],[0,MaxAngl*2],[1,MaxSgm2],Label='ECoefX')
  call mma_allocate(ECoefY,[0,MaxAngl],[0,MaxAngl],[0,MaxAngl*2],[1,MaxSgm2],Label='ECoefY')
  call mma_allocate(ECoefZ,[0,MaxAngl],[0,MaxAngl],[0,MaxAngl*2],[1,MaxSgm2],Label='ECoefZ')

  call mma_allocate(MIntX,[-1,MaxMul+1],[-1,MaxMul+1],[1,MaxSgm2],Label='MIntX')
  call mma_allocate(MIntY,[-1,MaxMul+1],[-1,MaxMul+1],[1,MaxSgm2],Label='MIntY')
  call mma_allocate(MIntZ,[-1,MaxMul+1],[-1,MaxMul+1],[1,MaxSgm2],Label='MIntZ')

  call mma_allocate(MpoleX,[0,MaxAngl],[0,MaxAngl],[0,MaxMul],[1,MaxSgm2],Label='MpoleX')
  call mma_allocate(MpoleY,[0,MaxAngl],[0,MaxAngl],[0,MaxMul],[1,MaxSgm2],Label='MpoleY')
  call mma_allocate(MpoleZ,[0,MaxAngl],[0,MaxAngl],[0,MaxMul],[1,MaxSgm2],Label='MpoleZ')

end subroutine fmm_init_multipole_ints

!-------------------------------------------------------------------------------

subroutine fmm_free_multipole_ints()

  call mma_deallocate(ECoefX)
  call mma_deallocate(ECoefY)
  call mma_deallocate(ECoefZ)

  call mma_deallocate(MIntX)
  call mma_deallocate(MIntY)
  call mma_deallocate(MIntZ)

  call mma_deallocate(MpoleX)
  call mma_deallocate(MpoleY)
  call mma_deallocate(MpoleZ)

  call mma_deallocate(CarMpole,safe='*')
  call mma_deallocate(SphMpole,safe='*')

end subroutine fmm_free_multipole_ints

!-------------------------------------------------------------------------------

subroutine fmm_build_multipoles(basis,MaxMul,sh_pairs)

  use fmm_car_to_sph, only: fmm_free_car_to_sph, fmm_init_car_to_sph
  use fmm_integral_utils, only: fmm_build_Ecoef1, fmm_build_Ecoef2, fmm_get_prim_batch

  type(fmm_basis), intent(in) :: basis
  integer(kind=iwp), intent(in) :: MaxMul
  type(fmm_sh_pairs), intent(in) :: sh_pairs(:)
  integer(kind=iwp) :: i, IAnglA, IAnglB, ij, Ish, Jsh, nmoms, NPrim
  character(len=255) :: FBuf
  type(fmm_prim_batch) :: batch(basis%MaxSgm2)
  !fixme
  character(len=*), parameter :: FName = 'multipoles'

  call fmm_init_car_to_sph(MaxMul)

  FBuf = trim(FName)//'.fmm1'
  call fmm_open(LUINTM,trim(FBuf),.true.)
  rewind(LUINTM)

  nmoms = 0
  do ij=1,size(sh_pairs)
    !print *, SIZE(sh_pairs), ij

    Ish = sh_pairs(ij)%I
    Jsh = sh_pairs(ij)%J

    ! Prepare batch of primitives
    call fmm_get_prim_batch(basis,Ish,Jsh,batch,NPrim)
    ! Build Hermite expansion E-coefficients
    IAnglA = basis%KType(Ish)
    IAnglB = basis%KType(Jsh)
    if (IAnglA >= IAnglB) then
      call fmm_build_Ecoef1(batch,NPrim,IAnglA,IAnglB,ECoefX,ECoefY,ECoefZ)
    else
      call fmm_build_Ecoef2(batch,NPrim,IAnglA,IAnglB,ECoefX,ECoefY,ECoefZ)
    end if

    ! Set multipole origin
    do i=1,NPrim
      batch(i)%PC(:) = batch(i)%P(:)-sh_pairs(ij)%centre(:)
    end do
    ! Build Hermite multipole moment integrals
    call fmm_build_Mints(batch,NPrim,MaxMul)

    ! Build spherical multipole integrals for Cartesian GTOs
    ! assuming final Fock matrix in spherical GTOs
    ! (only difference is we use spherical AO contraction coefs)
    ! When using these multipoles need Cartesian form of
    ! density and J_matrices
    call fmm_build_Mpole_ints(IAnglA,IAnglB,NPrim,MaxMul)
    call fmm_build_SphMpole(basis,batch,Ish,Jsh,NPrim,MaxMul)
    call fmm_store_SphMpole(basis,batch,Ish,Jsh,NPrim,MaxMul,sh_pairs(ij)%centre,nmoms)
  end do

  ! Mark end of file with negative L-index
  write(LUINTM) 0,-1,0,0,0,Zero,Zero,Zero,Zero
  close(LUINTM)

  FBuf = trim(FName)//'.fmm1header'
  call fmm_open(LUINTM,trim(FBuf),.true.)
  write(LUINTM) MaxMul,basis%nbas,nmoms
  close(LUINTM)

  call fmm_free_car_to_sph()

end subroutine fmm_build_multipoles

!-------------------------------------------------------------------------------

subroutine fmm_build_Mints(batch,NPrim,MaxMul)

  ! o Evaluate 1D multipole-moment integrals

  type(fmm_prim_batch), intent(in) :: batch(:)
  integer(kind=iwp), intent(in) :: NPrim, MaxMul
  integer(kind=iwp) :: Ie, IJ, It
  real(kind=wp) :: ExpntP(NPrim), ExpPHalf(NPrim), PXCX(NPrim), PYCY(NPrim), PZCZ(NPrim)

  PXCX(:) = batch(1:Nprim)%PC(1)
  PYCY(:) = batch(1:Nprim)%PC(2)
  PZCZ(:) = batch(1:Nprim)%PC(3)
  ExpPHalf(:) = batch(1:Nprim)%ExpPHalf
  ExpntP(:) = batch(1:Nprim)%ExpntP

  ! o Recurrence relation
  !   M(t,e,NPrim)

  MIntX(:,:,:) = Zero
  MIntY(:,:,:) = Zero
  MIntZ(:,:,:) = Zero

  MIntX(0,0,1:NPrim) = sqrt(Pi/ExpntP(:))
  MIntY(0,0,1:NPrim) = sqrt(Pi/ExpntP(:))
  MIntZ(0,0,1:NPrim) = sqrt(Pi/ExpntP(:))

  do Ie=1,MaxMul
    do It=0,Ie
      do IJ=1,NPrim
        MIntX(It,Ie,IJ) = real(It,kind=wp)*MIntX(It-1,Ie-1,IJ)
        MIntY(It,Ie,IJ) = real(It,kind=wp)*MIntY(It-1,Ie-1,IJ)
        MIntZ(It,Ie,IJ) = real(It,kind=wp)*MIntZ(It-1,Ie-1,IJ)
      end do
      do IJ=1,NPrim
        MIntX(It,Ie,IJ) = MIntX(It,Ie,IJ)+PXCX(IJ)*MIntX(It,Ie-1,IJ)
        MIntY(It,Ie,IJ) = MIntY(It,Ie,IJ)+PYCY(IJ)*MIntY(It,Ie-1,IJ)
        MIntZ(It,Ie,IJ) = MIntZ(It,Ie,IJ)+PZCZ(IJ)*MIntZ(It,Ie-1,IJ)
      end do
      do IJ=1,NPrim
        MIntX(It,Ie,IJ) = MIntX(It,Ie,IJ)+ExpPHalf(IJ)*MIntX(It+1,Ie-1,IJ)
        MIntY(It,Ie,IJ) = MIntY(It,Ie,IJ)+ExpPHalf(IJ)*MIntY(It+1,Ie-1,IJ)
        MIntZ(It,Ie,IJ) = MIntZ(It,Ie,IJ)+ExpPHalf(IJ)*MIntZ(It+1,Ie-1,IJ)
      end do
    end do
  end do

end subroutine fmm_build_Mints

!-------------------------------------------------------------------------------

subroutine fmm_build_Mpole_ints(IAnglA,IAnglB,NPrim,MaxMul)

  integer(kind=iwp), intent(in) :: IAnglA, IAnglB, NPrim, MaxMul
  integer(kind=iwp) :: Ie, IJ, It, It1, It2, ItMax

  MpoleX(:,:,:,:) = Zero
  MpoleY(:,:,:,:) = Zero
  MpoleZ(:,:,:,:) = Zero

  do It1=0,IAnglA
    do It2=0,IAnglB
      do Ie=0,MaxMul
        ItMax = min((It1+It2),Ie)
        do It=0,ItMax
          do IJ=1,NPrim
            MpoleX(It1,It2,Ie,IJ) = MpoleX(It1,It2,Ie,IJ)+ECoefX(It1,It2,It,IJ)*MIntX(It,Ie,IJ)
            MpoleY(It1,It2,Ie,IJ) = MpoleY(It1,It2,Ie,IJ)+ECoefY(It1,It2,It,IJ)*MIntY(It,Ie,IJ)
            MpoleZ(It1,It2,Ie,IJ) = MpoleZ(It1,It2,Ie,IJ)+ECoefZ(It1,It2,It,IJ)*MIntZ(It,Ie,IJ)
          end do
        end do
      end do
    end do
  end do

end subroutine fmm_build_Mpole_ints

!-------------------------------------------------------------------------------

subroutine fmm_build_SphMpole(basis,batch,Ish,Jsh,NPrim,MaxMul)

  use fmm_car_to_sph, only: fmm_transform_car_to_sph

  type(fmm_basis), intent(in) :: basis
  type(fmm_prim_batch), intent(in) :: batch(:)
  integer(kind=iwp), intent(in) :: Ish, Jsh, NPrim, MaxMul
  integer(kind=iwp) :: IAnglA, IAnglB, IBatch, IeX, IeY, IeZ, IJ, IL1, IL2, IL2Temp, IL3, It1, It2, Iu1, Iu2, Iv1, Iv2, Labelp, &
                       Labelq, MCar, MType, ndim
  real(kind=wp) :: Temp1, Temp2
  logical(kind=iwp) :: IEqJ
  !fixme
  real(kind=wp), parameter :: ThrInt = 1.0e-12_wp

  IAnglA = basis%KType(Ish)
  IAnglB = basis%KType(Jsh)

  ndim = (basis%LtuvMax_Car(IAnglA)-basis%LtuvMin_Car(IAnglA)+1)*(basis%LtuvMax_Car(IAnglB)-basis%LtuvMin_Car(IAnglB)+1)
  ndim = ndim*NPrim

  call mma_allocate(CarMpole,[1,ndim],[1,nTri_Elem1(MaxMul)],[0,MaxMul],Label='CarMpole')
  if (.not. allocated(SphMpole)) call mma_allocate(SphMpole,[1,ndim],[1,2*MaxMul+1],[0,MaxMul],Label='SphMpole')

  CarMpole(:,:,:) = Zero

  IEqJ = (ISh == JSh)
  IBatch = 0
  !IIBatch = 0
  Labelp = basis%KLoc_Car(ISh)
  do IL1=basis%LtuvMin_Car(IAnglA),basis%LtuvMax_Car(IAnglA)
    Labelp = Labelp+1
    It1 = basis%Lt(IL1)
    Iu1 = basis%Lu(IL1)
    Iv1 = basis%Lv(IL1)

    Labelq = basis%KLoc_Car(JSh)
    IL2Temp = basis%LtuvMax_Car(IAnglB)
    if (IEqJ) IL2Temp = IL1
    do IL2=basis%LtuvMin_Car(IAnglB),IL2Temp
      IBatch = IBatch+1
      Labelq = Labelq+1
      It2 = basis%Lt(IL2)
      Iu2 = basis%Lu(IL2)
      Iv2 = basis%Lv(IL2)

      !contracted functions
      do MType=0,MaxMul
        do MCar=1,nTri_Elem1(MType)
          IL3 = MCar+basis%LtuvMin_Car(MType)-1
          IeX = basis%Lt(IL3)
          IeY = basis%Lu(IL3)
          IeZ = basis%Lv(IL3)

          Temp1 = Zero
          do IJ=1,NPrim
            Temp2 = MpoleX(It1,It2,IeX,IJ)*MpoleY(Iu1,Iu2,IeY,IJ)*MpoleZ(Iv1,Iv2,IeZ,IJ)*batch(IJ)%CCoefAB
            Temp1 = Temp1+Temp2
          end do

          if (abs(Temp1) >= ThrInt) CarMpole(IBatch,MCar,MType) = Temp1

        end do
      end do

      !primitive functions
      !do IJ=1, NPrim
      !  IIbatch = IIbatch +1
      !  do MType=0,MaxMul
      !    do MCar=1,(MType+1)*(MType+2)/2
      !
      !      IL3 = MCar+basis%LtuvMin_Car(MType)-1
      !      IeX = basis%Lt(IL3)
      !      IeY = basis%Lu(IL3)
      !      IeZ = basis%Lv(IL3)
      !      Temp1 = MpoleX(It1,It2,IeX,IJ)*MpoleY(Iu1,Iu2,IeY,IJ)*MpoleZ(Iv1,Iv2,IeZ,IJ)*batch(IJ)%CCoefAB
      !      if (abs(Temp1) >= ThrInt) CarMpole(IIBatch,MCar,MType) = Temp1
      !
      !    end do
      !  end do
      !end do
      !------------

    end do
  end do

  !print *, 'carmpole:'
  !do iex=1,size(carmpole,1)
  !  do MType=0,MaxMul
  !    do MCar=1,(MType+1)*(MType+2)/2
  !      print *, mtype,mcar,carmpole(iex,mcar,mtype)
  !    end do
  !  end do
  !end do

  ! Transform batch of cartesian integrals to spherical moments
  !ndim = MAX(Ibatch,IIbatch)
  ndim = size(CarMpole,1)
  call fmm_transform_car_to_sph(CarMpole,SphMpole,ndim,MaxMul)

  call mma_deallocate(CarMpole)

end subroutine fmm_build_SphMpole

!-------------------------------------------------------------------------------

subroutine fmm_store_SphMpole(basis,batch,Ish,Jsh,NPrim,MaxMul,mcntr,nmoms)

# include "macros.fh"

  type(fmm_basis), intent(in) :: basis
  type(fmm_prim_batch), intent(in) :: batch(:)
  integer(kind=iwp), intent(in) :: ISh, JSh, NPrim, MaxMul
  real(kind=wp), intent(in) :: mcntr(3)
  integer(kind=iwp), intent(inout) :: nmoms
  integer(kind=iwp) :: IAnglA, IAnglB, IBatch, IL1, IL2, IL2Temp, Labelp, Labelq, MSph, MType
  logical(kind=iwp) :: flag, IEqJ
  real(kind=wp), parameter :: MomScrn = 1.0e-15_wp

  IEqJ = (ISh == JSh)
  IAnglA = basis%KType(Ish)
  IAnglB = basis%KType(Jsh)

  IBatch = 0
  !IIBatch = 0
  Labelp = basis%KLoc_Car(ISh)
  do IL1=basis%LtuvMin_Car(IAnglA),basis%LtuvMax_Car(IAnglA)
    Labelp = Labelp+1
    Labelq = basis%KLoc_Car(JSh)
    IL2Temp = basis%LtuvMax_Car(IAnglB)
    if (IEqJ) IL2Temp = IL1
    do IL2=basis%LtuvMin_Car(IAnglB),IL2Temp
      IBatch = IBatch+1
      Labelq = Labelq+1

      !contracted functions
      flag = .false.
      do MType=0,MaxMul
        do MSph=1,(MType+MType+1)
          ! Weak screening
          if (abs(SphMpole(IBatch,MSph,MType)) < MomScrn) cycle
          flag = .true.
          write(LUINTM) nmoms+1,MType,(MSph-MType-1),Labelp,Labelq,mcntr(1:3),SphMpole(IBatch,MSph,MType)
        end do
      end do
      if (flag) nmoms = nmoms+1

      unused_var(batch)
      unused_var(NPrim)

      !primitive functions
      !do IJ=1,NPrim
      !  IIBatch = IIBatch + 1
      !  flag = .false.
      !  do MType=0,MaxMul
      !    do MSph=1,(MType+MType+1)
      !      ! Weak screening
      !      if (ABS(SphMpole(IIBatch,MSph,MType)) < MomScrn) cycle
      !      flag = .true.
      !      write(LUINTM) nmoms,MType,(MSph-MType-1),Labelp,Labelq,batch(IJ)%P(1:3),SphMpole(IIBatch,MSph,MType)
      !    end do
      !  end do
      !  if (flag) nmoms = nmoms + 1
      !end do
      !------------

    end do
  end do

  call mma_deallocate(SphMpole,safe='*')

end subroutine fmm_store_SphMpole

!-------------------------------------------------------------------------------

end module fmm_multipole_ints
