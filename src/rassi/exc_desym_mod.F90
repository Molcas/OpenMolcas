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
! Copyright (C) 2009, Giovanni Li Manni                                *
!               2009, Francesco Aquilante                              *
!               2020, Oskar Weser                                      *
!               2023,2026, Andy Kaiser                                 *
!***********************************************************************

module Exc_Desym_Mod

use Definitions, only: wp, iwp, u6

implicit none
private

integer(kind=iwp), parameter :: nNumber = 61
character, parameter :: number(nNumber) = ['1','2','3','4','5','6','7','8','9','0', &
                                           'a','b','c','d','e','f','g','h','i','j', &
                                           'k','l','m','n','o','p','q','r','s','t', &
                                           'u','v','w','x','y','z','A','B','C','D', &
                                           'E','F','G','H','I','J','K','L','M','N', &
                                           'O','P','Q','R','S','T','V','W','X','Y', &
                                           'Z']

public :: exc_desym

contains

subroutine exc_desym(CMO,AO)
  ! Orbital coefficients of a monomer with symmetry (CMO, symmetry blocks, all
  ! orbitals) in the basis of the atomic basis functions without symmetry (AO,
  ! orbitals in columns), in the order of a C1 calculation. Spherical basis
  ! functions only.
  !
  ! Taken from src/expbas/desymmetrize_mod.F90 (INPORB with symmetry -> DeSymOrb):
  !   G. Li Manni, F. Aquilante, University of Geneva, June 2009
  !   Oskar Weser, MPI FKF Stuttgart, November 2020

  use Basis_Info, only: dbsc, MolWgh, nBas, nCnttp, Shells
  use Center_Info, only: dc
  use linalg_mod, only: verify_
  use Molcas, only: LenIn, MaxBfn, MaxBfn_Aux, MxAtom
  use Symmetry_Info, only: nIrrep
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: Zero

  real(kind=wp), intent(inout) :: CMO(:)
  real(kind=wp), intent(out) :: AO(:,:)
  integer(kind=iwp) :: i, iAtom, iB, ic, iCntr, iCnttp, icontr, iDeg, ii, iIrrep, ik, ipc, iShell, j, k, kk, l, mdc, nAtom, nB, &
                       nBasisi, nDeg
  logical(kind=iwp) :: exists, found
  integer(kind=iwp), allocatable :: Cent(:), Center(:), iBas_Lab(:), nCent(:), Phase(:)
  real(kind=wp), allocatable :: CMO2(:), Coor(:,:), Znuc(:)
  character(len=LenIn+9), allocatable :: gtolabel(:)
  character(len=LenIn+8), allocatable :: Label(:)
  character(len=LenIn), allocatable :: AtomLabel(:)
  character(len=*), parameter :: baslab_0(1) = ['01s     '], &
                                 baslab_1(3) = ['02px    ','02py    ','02pz    '], &
                                 baslab_2(5) = ['03d02-  ','03d01-  ','03d00   ','03d01+  ','03d02+  '], &
                                 baslab_3(7) = ['04f03-  ','04f02-  ','04f01-  ','04f00   ','04f01+  ','04f02+  ','04f03+  '], &
                                 baslab_4(9) = ['05g04-  ','05g03-  ','05g02-  ','05g01-  ','05g00   ', &
                                                '05g01+  ','05g02+  ','05g03+  ','05g04+  '], &
                                 baslab_5(11) = ['06h05-  ','06h04-  ','06h03-  ','06h02-  ','06h01-  ','06h00   ', &
                                                 '06h01+  ','06h02+  ','06h03+  ','06h04+  ','06h05+  ']

  call f_Inquire('RUNFILE',exists)
  call verify_(exists,'Error finding RUNFILE')

  ! Read the characteristics of all different basis sets,
  ! provide each atom with a nuclear charge and establish
  ! a link between an atom and its basis set ---
  !
  ! NOTICE!!!
  ! This call will also fill Basis_Info and Center_Info

  call mma_allocate(AtomLabel,MxAtom,label='AtomLabel')
  call mma_allocate(iBas_Lab,MxAtom,label='iBas_Lab')
  call mma_allocate(Coor,3,MxAtom,label='Coor')
  call mma_allocate(Znuc,MxAtom,label='Znuc')
  call Inter1(AtomLabel,iBas_Lab,Coor,Znuc,nAtom)
  call mma_deallocate(iBas_Lab)
  call mma_deallocate(Coor)
  call mma_deallocate(Znuc)

  ! total number of contracted basis functions
  nB = sum(nBas(0:nIrrep-1))
  call mma_allocate(Center,nB,label='Center')
  call mma_allocate(gtolabel,nB,label='gtolabel')

  ! Construct a label for each atomic basis function (gtolabel), in the order of
  ! a calculation without symmetry. This list is used below in the transformation
  ! of the symmetry adapted basis functions.

  iAtom = 0
  mdc = 0
  kk = 0
  do iCnttp=1,nCnttp    ! loop over unique basis sets
    if (.not. (dbsc(iCnttp)%Aux .or. dbsc(iCnttp)%Frag)) then
      do iCntr=1,dbsc(iCnttp)%nCntr    ! loop over symmetry unique centers
        mdc = mdc+1
        nDeg = nIrrep/dc(mdc)%nStab
        do iDeg=1,nDeg    ! loop over centers
          iAtom = iAtom+1

          if (dbsc(iCnttp)%nVal > 6) then
            write(u6,*) 'exc_desym: too high angular momentum!'
            write(u6,*) 'iCnttp and dbsc(iCnttp)%nVal= ',iCnttp,dbsc(iCnttp)%nVal
            call Abend()
          end if

          do l=0,dbsc(iCnttp)%nVal-1
            iShell = dbsc(iCnttp)%iVal+l
            nBasisi = Shells(iShell)%nBasis
            if (nBasisi > nNumber) then
              write(u6,*) 'exc_desym: too many contracted functions!'
              write(u6,*) 'nBasisi=',Shells(iShell)%nBasis
              call Abend()
            end if

            ! Iterate over each contracted GTO

            select case (l)
              case (0)
                do i=1,size(baslab_0,kind=iwp)
                  do icontr=1,nBasisi
                    kk = kk+1
                    gtolabel(kk) = AtomLabel(iAtom)//baslab_0(i)//number(icontr)
                    Center(kk) = iAtom
                  end do
                end do
              case (1)
                do i=1,size(baslab_1,kind=iwp)
                  do icontr=1,nBasisi
                    kk = kk+1
                    gtolabel(kk) = AtomLabel(iAtom)//baslab_1(i)//number(icontr)
                    Center(kk) = iAtom
                  end do
                end do
              case (2)
                do i=1,size(baslab_2,kind=iwp)
                  do icontr=1,nBasisi
                    kk = kk+1
                    gtolabel(kk) = AtomLabel(iAtom)//baslab_2(i)//number(icontr)
                    Center(kk) = iAtom
                  end do
                end do
              case (3)
                do i=1,size(baslab_3,kind=iwp)
                  do icontr=1,nBasisi
                    kk = kk+1
                    gtolabel(kk) = AtomLabel(iAtom)//baslab_3(i)//number(icontr)
                    Center(kk) = iAtom
                  end do
                end do
              case (4)
                do i=1,size(baslab_4,kind=iwp)
                  do icontr=1,nBasisi
                    kk = kk+1
                    gtolabel(kk) = AtomLabel(iAtom)//baslab_4(i)//number(icontr)
                    Center(kk) = iAtom
                  end do
                end do
              case (5)
                do i=1,size(baslab_5,kind=iwp)
                  do icontr=1,nBasisi
                    kk = kk+1
                    gtolabel(kk) = AtomLabel(iAtom)//baslab_5(i)//number(icontr)
                    Center(kk) = iAtom
                  end do
                end do
            end select
          end do
        end do
      end do
    end if
  end do
  if (kk /= nB) then
    write(u6,*) 'exc_desym: wrong number of basis functions (only spherical functions are possible)'
    write(u6,*) 'nB, kk=',nB,kk
    call Abend()
  end if

  call mma_deallocate(AtomLabel)

  ! coefficients of the symmetry adapted basis functions as a matrix nB x nB
  call mma_allocate(CMO2,nB**2,label='CMO2')
  call Dens_IF_SCF(CMO2,CMO,'F')

  ! symmetry information of the symmetry adapted basis functions (SOout)
  !
  ! Label  --- label, as in gtolabel
  ! nCent  --- degeneracy of a basis function
  ! Cent   --- centres over which the basis function is delocalized
  ! Phase  --- phase of the AO in the linear combination
  call mma_allocate(Cent,8*nB,label='Cent')
  call mma_allocate(Phase,8*nB,label='Phase')
  call mma_allocate(nCent,nB,label='nCent')
  call mma_allocate(Label,MaxBfn+MaxBfn_Aux,label='Label')
  Phase(:) = 0
  Cent(:) = 0
  call SOout(Label,Cent,Phase)
  do i=1,nB
    nCent(i) = count(Cent(8*(i-1)+1:8*i) /= 0,kind=iwp)
  end do

  ! Back transformation:
  !   - take a symmetry adapted basis function (loop i)
  !   - find the atomic basis functions with the same label (loop j)
  !   - add the coefficients of the symmetry adapted function, multiplied by
  !     the phase and divided by the (square root of the) number of centres
  AO(:,:) = Zero
  i = 0
  ik = 0
  do iIrrep=0,nIrrep-1
    do iB=1,nBas(iIrrep)
      i = i+1

      ! number of the contracted function within the same label
      if (iB == 1) then
        ik = 1
      else if (Label(i-1) == Label(i)) then
        ik = ik+1
      else
        ik = 1
      end if

      found = .false.
      do j=1,nB
        if (gtolabel(j) /= Label(i)//number(ik)) cycle
        do k=1,8
          ipc = (i-1)*8+k
          if (Cent(ipc) /= Center(j)) cycle
          found = .true.
          do ii=1,nB
            ic = (ii-1)*nB+i
            if (MolWgh == 0) then
              AO(j,ii) = AO(j,ii)+CMO2(ic)*real(Phase(ipc),kind=wp)/real(nCent(i),kind=wp)
            else
              AO(j,ii) = AO(j,ii)+CMO2(ic)*real(Phase(ipc),kind=wp)/sqrt(real(nCent(i),kind=wp))
            end if
          end do
        end do
      end do
      if (.not. found) then
        write(u6,*) 'exc_desym: no atomic basis function found for '//Label(i)//number(ik)
        call Abend()
      end if
    end do
  end do

  call mma_deallocate(Label)
  call mma_deallocate(gtolabel)
  call mma_deallocate(Cent)
  call mma_deallocate(Phase)
  call mma_deallocate(nCent)
  call mma_deallocate(Center)
  call mma_deallocate(CMO2)

  call ClsSew()

end subroutine exc_desym

end module Exc_Desym_Mod
