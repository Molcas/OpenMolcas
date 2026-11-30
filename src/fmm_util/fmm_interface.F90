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

module fmm_interface

use Index_Functions, only: nTri_Elem, nTri_Elem1, nTri3_Elem1
use fmm_global_paras, only: fmm_basis, fmm_sh_pairs, GFC_FMM, LUINTM, scheme_paras
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two, Half
use Definitions, only: wp, iwp

implicit none
private

type(fmm_basis) :: basis

public :: fmm_final, fmm_get_boundary_potential, fmm_get_J_matrix, fmm_initial

contains

!-------------------------------------------------------------------------------

! integer(kind=iwp) :: NAtom    =  number of atoms
! integer(kind=iwp) :: NShel    =  number of shells
! integer(kind=iwp) :: NPrim    =  number of primitive exponents
! integer(kind=iwp) :: NBF_Car  =  dimension of AO Fock matrix

! integer(kind=iwp) :: MaxAngl  =  maximum angular momentum primitive
! integer(kind=iwp) :: MaxSgm2  =  maximum number of primitive pairs in any AO-pair

! integer(kind=iwp) :: KAtom(NShel)     =  map from shells to atoms
! integer(kind=iwp) :: KType(NShel)     =  angular momentum of shell
! integer(kind=iwp) :: KStart(NShel)    =  first primitive in this shell
! integer(kind=iwp) :: KontG(NShel)     =  number of primitives in this shell
! integer(kind=iwp) :: KLoc_Car(NShel)  =  first (contracted) AO in this shell -1

! real(kind=wp) :: Centr(3,NAtom)   =  array of atomic positions
! real(kind=wp) :: Expnt(NPrim)     =  primitive exponents
! real(kind=wp) :: CCoef(NPrim)     =  contraction coefficients (normalized)

!-------------------------------------------------------------------------------

subroutine fmm_initial(NAtom,NShel,NPrim,NBF_Car,MaxAngl,MaxSgm2,KAtom,KType,KStart,KontG,KLoc_Car,Centr,Expnt,CCoef,mode)

  use fmm_scheme_builder, only: fmm_get_scheme, fmm_init_scheme
  use fmm_shell_pairs, only: fmm_get_shell_pairs

  integer(kind=iwp), intent(in) :: NAtom, NShel, NPrim, NBF_Car, MaxAngl, MaxSgm2, KAtom(NShel), KType(NShel), KStart(NShel), &
                                   KontG(NShel), KLoc_Car(NShel), mode
  real(kind=wp), intent(in) :: Centr(3,NAtom), Expnt(NPrim), CCoef(NPrim)
  integer(kind=iwp) :: lmax
  type(fmm_sh_pairs), pointer :: sh_pairs(:)
  type(scheme_paras), pointer :: scheme

  ! Initialise FMM run-type parameters
  call fmm_init_scheme(mode)
  call fmm_get_scheme(scheme)
  lmax = scheme%raw_lmax

  ! Initialise basis set information
  call fmm_init_basis(NAtom,NShel,NPrim,NBF_Car,MaxAngl,lmax,maxsgm2,KAtom,KType,KStart,KontG,KLoc_Car,Centr,Expnt,CCoef)

  ! Get list of non-vanishing shell pairs
  call fmm_get_shell_pairs(basis,sh_pairs)

  ! Build and store on disk density-independent integral components
  select case (mode)
    !case (FE_FMM)
    !  call fmm_init_fefmm(scheme,basis,lmax,sh_pairs)
    case default
      call fmm_init_md4fmm(basis,lmax,sh_pairs)
  end select

  nullify(sh_pairs)

end subroutine fmm_initial

!-------------------------------------------------------------------------------

subroutine fmm_init_md4fmm(basis,lmax,sh_pairs)

  use fmm_multipole_ints, only: fmm_build_multipoles, fmm_free_multipole_ints, fmm_init_multipole_ints

  type(fmm_basis), intent(in) :: basis
  integer(kind=iwp), intent(in) :: lmax
  type(fmm_sh_pairs), intent(in) :: sh_pairs(:)

  call fmm_init_multipole_ints(basis,lmax)
  call fmm_build_multipoles(basis,lmax,sh_pairs)
  call fmm_free_multipole_ints()

end subroutine fmm_init_md4fmm

!-------------------------------------------------------------------------------

subroutine fmm_get_J_matrix(nBas,dens,fockAO)

  use fmm_driver, only: fmm_build_J_matrix

  integer(kind=iwp), intent(in) :: nBas
  real(kind=wp), intent(in) :: dens(nTri_Elem(nBas))
  real(kind=wp), intent(inout) :: fockAO(nTri_Elem(nBas))
  integer(kind=iwp) :: i, ij, j
  real(kind=wp) :: J_matrix(nBas,nBas), sq_dens(nBas,nBas)
  character(len=255) :: FBuf
  character(len=*), parameter :: FName = 'multipoles'

  ! Write null header file for nuclear moments (not computed!)
  FBuf = trim(FName)//'.fmm2header'
  call fmm_open(LUINTM,trim(FBuf),.true.)
  write(LUINTM) 0
  close(LUINTM)

  sq_dens(:,:) = Zero
  ij = 0
  do j=1,nBas
    do i=1,j
      ij = ij+1
      sq_dens(i,j) = Two*dens(ij)
      sq_dens(j,i) = sq_dens(i,j)
    end do
    sq_dens(j,j) = Half*sq_dens(j,j)
  end do

  call fmm_build_J_matrix('TWO_EL',sq_dens,J_matrix)

  ij = 0
  do j=1,nBas
    do i=1,j
      ij = ij+1
      fockAO(ij) = fockAO(ij)+J_matrix(i,j)
    end do
  end do

end subroutine fmm_get_J_matrix

!-------------------------------------------------------------------------------

subroutine fmm_get_boundary_potential(npoints,nBas,coor,dens,potential)

  use fmm_stats, only: stat_points
  use fmm_scheme_builder, only: fmm_get_scheme
  use fmm_driver, only: fmm_get_multipole_potential
  !use fmm_boxed_multipole_ints, only: fmm_pack_boxed_mpoles
  use fmm_utils, only: fmm_matrix_norm

  integer(kind=iwp), intent(in) :: npoints, nBas
  real(kind=wp), intent(in) :: coor(3,npoints), dens(nTri_Elem(nBas))
  real(kind=wp), intent(out) :: potential(npoints)
  integer(kind=iwp) :: i, ij, j
  real(kind=wp) :: sq_dens(nBas,nBas), Vtmp(1,npoints)
  type(scheme_paras), pointer :: scheme

  stat_points = npoints

  sq_dens(:,:) = Zero
  ij = 0
  do j=1,nBas
    do i=1,j
      ij = ij+1
      sq_dens(i,j) = Two*dens(ij)
      sq_dens(j,i) = sq_dens(i,j)
    end do
    sq_dens(j,j) = Half*sq_dens(j,j)
  end do

  call fmm_get_scheme(scheme)
  ! Pack moments (with density) to reduce memory in FMM readin
  !call fmm_pack_boxed_mpoles(scheme%raw_lmax,nBas,sq_dens)

  ! Rewrite files for LHS potential grid points
  call fmm_initialise_gfc_grid(npoints,coor)

  !call fmm_get_multipole_potential(GFC_FMM,dummy_dens,Vtmp)
  call fmm_get_multipole_potential(GFC_FMM,sq_dens,Vtmp)
  potential(:) = Vtmp(1,:)
  call fmm_matrix_norm('fmm_V',potential,npoints)

end subroutine fmm_get_boundary_potential

!-------------------------------------------------------------------------------

subroutine fmm_initialise_gfc_grid(npoints,coor)

  integer(kind=iwp), intent(in) :: npoints
  real(kind=wp), intent(in) :: coor(3,npoints)
  integer(kind=iwp) :: i
  character(len=255) :: FBuf
  character(len=*), parameter :: FName = 'multipoles'

  ! Write grid points to disk
  FBuf = trim(FName)//'.fmm2'
  call fmm_open(LUINTM,trim(FBuf),.true.)
  rewind(LUINTM)
  do i=1,npoints
    write(LUINTM) 0,0,0,0,0,coor(1,i),coor(2,i),coor(3,i),One
  end do
  close(LUINTM)

  ! Write header file
  FBuf = trim(FName)//'.fmm2header'
  call fmm_open(LUINTM,trim(FBuf),.true.)
  write(LUINTM) npoints
  close(LUINTM)

end subroutine fmm_initialise_gfc_grid

!-------------------------------------------------------------------------------

subroutine fmm_init_basis(NAtom,NShel,NPrim,NBF_Car,MaxAngl,lmax,maxsgm2,KAtom,KType,KStart,KontG,KLoc_Car,Centr,Expnt,CCoef)

  integer(kind=iwp), intent(in) :: NAtom, NShel, NPrim, NBF_Car, MaxAngl, lmax, maxsgm2, KAtom(NShel), KType(NShel), &
                                   KStart(NShel), KontG(NShel), KLoc_Car(NShel)
  real(kind=wp), intent(in) :: Centr(3,NAtom), Expnt(NPrim), CCoef(NPrim)
  integer(kind=iwp) :: IL, It, Ituv, Iu, Iv, MaxLtuv, Maxtuv
  integer(kind=iwp), allocatable :: tmp(:)

  Maxtuv = max(MaxAngl,lmax)
  MaxLtuv = nTri3_Elem1(Maxtuv)

  allocate(basis%Centr(3,NAtom))
  allocate(basis%KAtom(NShel))
  allocate(basis%KType(NShel))
  allocate(basis%KStart(NShel))
  allocate(basis%KontG(NShel))
  allocate(basis%KLoc_Car(NShel))
  allocate(basis%Expnt(NPrim))
  allocate(basis%CCoef(NPrim))
  allocate(basis%LtuvMin_Car(0:Maxtuv))
  allocate(basis%LtuvMax_Car(0:Maxtuv))
  allocate(basis%Lt(MaxLtuv))
  allocate(basis%Lu(MaxLtuv))
  allocate(basis%Lv(MaxLtuv))

  basis%nshells = NShel
  basis%nbas = NBF_Car
  basis%maxangl = MaxAngl
  basis%maxsgm2 = MaxSgm2
  basis%Centr(:,:) = Centr(:,:)
  basis%KAtom(:) = KAtom(:)
  basis%KType(:) = KType(:)
  basis%KStart(:) = KStart(:)
  basis%KontG(:) = KontG(:)
  basis%KLoc_Car(:) = KLoc_Car(:)
  basis%Expnt(:) = Expnt(:)
  basis%CCoef(:) = CCoef(:)

  ! Now initialise LtuvMin_Car, LtuvMax_Car, Lt, Lu, Lv

  call mma_allocate(tmp,[0,Maxtuv],Label='tmp')
  tmp(0) = 1
  basis%LtuvMin_Car(0) = 1
  basis%LtuvMax_Car(0) = 1
  do IL=1,Maxtuv
    tmp(IL) = nTri_Elem1(IL)
    basis%LtuvMin_Car(IL) = basis%LtuvMin_Car(IL-1)+tmp(IL-1)
    basis%LtuvMax_Car(IL) = basis%LtuvMax_Car(IL-1)+tmp(IL)
  end do

  Ituv = 0
  do IL=0,Maxtuv
    do It=Maxtuv,0,-1
      do Iu=Maxtuv,0,-1
        do Iv=Maxtuv,0,-1
          if (It+Iu+Iv == IL) then
            Ituv = Ituv+1
            basis%Lt(Ituv) = It
            basis%Lu(Ituv) = Iu
            basis%Lv(Ituv) = Iv
          end if
        end do
      end do
    end do
  end do
  call mma_deallocate(tmp)

  ! Print section
  !write(u6,*) '------------'
  !write(u6,*) 'NAtom',NAtom
  !write(u6,*) 'NShel',NShel
  !write(u6,*) 'NPrim',NPrim
  !write(u6,*) 'NBF_Car',NBF_Car
  !write(u6,*) '------------'
  !write(u6,*) 'Maxangl',MaxAngl
  !write(u6,*) 'Maxsgm2',MaxSgm2
  !write(u6,*) '------------'
  !write(u6,*) 'katom:'
  !do ii=1,nshel
  !  write(u6,*) ii,KAtom(ii)
  !end do
  !write(u6,*) '------------'
  !write(u6,*) 'ktype:'
  !do ii=1,nshel
  !  write(u6,*) ii,KType(ii)
  !end do
  !write(u6,*) '------------'
  !write(u6,*) 'kstart:'
  !do ii=1,nshel
  !  write(u6,*) ii,KStart(ii)
  !end do
  !write(u6,*) '------------'
  !write(u6,*) 'kontg:'
  !do ii=1,nshel
  !  write(u6,*) ii,KontG(ii)
  !end do
  !write(u6,*) '------------'
  !write(u6,*) 'kloc_car:'
  !do ii=1,nshel
  !  write(u6,*) ii,KLoc_Car(ii)
  !end do
  !write(u6,*) '------------'
  !write(u6,*) 'expnt:'
  !do ii=1,nprim
  !  write(u6,*) ii,Expnt(ii)
  !end do
  !write(u6,*) '------------'
  !write(u6,*) 'ccoef:'
  !do ii=1,nprim
  !  write(u6,*) ii,CCoef(ii)
  !end do
  !write(u6,*) '------------'

end subroutine fmm_init_basis

!-------------------------------------------------------------------------------

subroutine fmm_final()

  use fmm_shell_pairs, only: fmm_free_shell_pairs

  deallocate(basis%Centr)
  deallocate(basis%KAtom)
  deallocate(basis%KType)
  deallocate(basis%KStart)
  deallocate(basis%KontG)
  deallocate(basis%KLoc_Car)
  deallocate(basis%Expnt)
  deallocate(basis%CCoef)
  deallocate(basis%LtuvMin_Car)
  deallocate(basis%LtuvMax_Car)
  deallocate(basis%Lt)
  deallocate(basis%Lu)
  deallocate(basis%Lv)
  call fmm_free_shell_pairs()

end subroutine fmm_final

!-------------------------------------------------------------------------------

end module fmm_interface
