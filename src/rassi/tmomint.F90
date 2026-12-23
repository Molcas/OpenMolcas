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

subroutine TMOMInt( &
#                  define _CALLING_
#                  include "tmomint_interface.fh"
                  )
!***********************************************************************
!                                                                      *
! Object: driver for computation of TMOM integrals                     *
!                                                                      *
!         For iOpt <= 2 the integrals are returned in memory, in TMInt *
!         and not written to ONEINT. Each component is stored as on    *
!         ONEINT: the nTM elements of the symmetry blocks in lOpTM,    *
!         then the origin (3) and the nuclear contribution (1),        *
!         starting at TMInt(ipTM). The components are ordered as       *
!         TMOM RS, TMOM IS, TMOM RA, TMOM IA (x, y, z each), then      *
!         TMOM0 R and TMOM0 I (iOpt = 2 only; ipTM = 0 otherwise).     *
!                                                                      *
!***********************************************************************

!#define _DEBUGPRINT_
use Integral_interfaces, only: int_kernel, int_mem, OneEl_Integrals

#ifdef _DEBUGPRINT_
use Index_Functions, only: nTri_Elem, nTri_Elem1
use OneDat, only: sOpSiz
use Sizes_of_Seward, only: S
use Basis_Info, only: nBas
use Symmetry_Info, only: Mul, nIrrep
use Definitions, only: u6
#endif
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two
use Definitions, only: wp, iwp

implicit none
#include "tmomint_interface.fh"
integer(kind=iwp) :: iComp_, ip0(2), ip1(12), iPrp, lOp0(2), lOp1(12), n0, n1, nComp, nOrdOp
real(kind=wp) :: dum(1), rHrmt
character(len=8) :: Label
integer(kind=iwp), allocatable :: ipList(:), OperC(:), OperI(:)
real(kind=wp), allocatable :: CoorO(:), Ints0(:), Ints1(:), Nuc(:)
! The TMOM component (RS, RA, IS, IA, as computed) of each TMOM entry of TMInt (RS, IS, RA, IA)
integer(kind=iwp), parameter :: iMap(12) = [1,2,3,7,8,9,4,5,6,10,11,12]
procedure(int_kernel) :: EMFInt
procedure(int_mem) :: EMFMem
integer(kind=iwp), external :: n2Tri
#ifdef _DEBUGPRINT_
integer(kind=iwp) :: i, iCase, iComp, idum(1), ij, ilen, iMltpl, IOFF(8,8), iOpt0, iOpt1, iRc, iSyLbl, iSyLbl_TMOM, ix, iy, iz, j, &
                     jOff, Len_, Length, nInts, nInts_TMOM, Phase
real(kind=wp), allocatable :: Fact, Int_I(:), Int_I_O(:), Int_R(:), Int_R_O(:), Temp, Temp_Int(:), x, xy, xyz
#endif

#include "warnings.h"
! ipList: list of pointers to the integrals of each component
!         of the operator
! OperI: list which irreps a particular component of the operator
!        belongs to
! OperC: list the character of each component of the operator
! CoorO: list of origins of the operator, one for each component

call Set_Basis_Mode('Valence')
call Setup_iSD()

ipTM(:) = 0
nTM(:) = 0
lOpTM(:) = 0
ip0(:) = 0
lOp0(:) = 0

!***********************************************************************
!***********************************************************************
!                                                                      *
!     Electromagnetic field radiation integrals.                       *
!                                                                      *
!     Note that the integral is neither symmetric nor antisymmetric!   *
!                                                                      *
!***********************************************************************
!***********************************************************************
rHrmt = -One ! Not used

! B*s Magnetic * Spin: not that this boils down to just integrals
! over A.

if (iOpt == 2) then
  rHrmt = One
  nOrdOp = 0
  Label = 'TMOM0'
  nComp = 2
  call Allocate_Aux()
  ! Here we put in the k-vector
  CoorO(1:3) = wavevector(:)
  CoorO(4:) = Zero

  ! The electromagnetic field operator contributes to all
  ! irreducible irreps, hence OperI=255. The exp(ik.r) factor is
  ! handled in EMFInt, there is no other factor (OperC=0).

  OperI(:) = 255
  OperC(:) = 0

  Nuc(:) = Zero
  call OneEl_Integrals(EMFInt,EMFMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,rHrmt,OperC,Ints0,rNuc=Nuc)
  ip0(:) = ipList(:)
  lOp0(:) = OperI(:)

  call Deallocate_Aux()
# ifdef _DEBUGPRINT_

  call mma_allocate(CoorO,6,Label='CoorO')
  CoorO(:) = Zero
  CoorO(1:3) = wavevector(:)
  write(u6,*) 'Wavevector=',Wavevector

  ! This section of the code is for pure debugging and will replace
  ! exact operator with truncated expansions of the operator in
  ! terms of multipole integrals

  iOpt0 = 0 ! Read
  iOpt1 = ibset(0,sOpSiz) ! Read just data size and symmetry
  ! The size and the symmetry label of TMOM0 (the same for R and I).
  iSyLbl_TMOM = lOp0(1)
  nInts_TMOM = n2Tri(iSyLbl_TMOM)
  call mma_allocate(Int_R,nInts_TMOM+4,Label='Int_R')
  call mma_allocate(Int_I,nInts_TMOM+4,Label='Int_I')
  call mma_allocate(Int_R_O,nInts_TMOM+4,Label='Int_R_O')
  call mma_allocate(Int_I_O,nInts_TMOM+4,Label='Int_I_O')

  Int_R_O(:) = Ints0(ip0(1):ip0(1)+nInts_TMOM+3)
  Int_I_O(:) = Ints0(ip0(2):ip0(2)+nInts_TMOM+3)
  Length = 0
  IOFF(:,:) = -1
  do i=1,nIrrep
    do j=1,i
      ij = Mul(i,j)-1
      if (btest(iSyLbl_TMOM,ij)) then
        IOFF(i,j) = Length+1
        if (i == j) then
          Len_ = nTri_Elem(nBas(i-1))
        else
          Len_ = nBas(i-1)*nBas(j-1)
        end if
        Length = Length+Len_
      end if
    end do
  end do

  Int_R(:) = Zero
  Int_R(nInts_TMOM+1:nInts_TMOM+3) = CoorO(:)
  Int_I(:) = Zero
  Int_I(nInts_TMOM+1:nInts_TMOM+3) = CoorO(:)

  S%nMltpl = 9
  iCase = 1
  Phase = One
  do iMltpl=0,S%nMltpl
    write(Label,'(A,I2)') 'Mltpl ',iMltpl
    nComp = nTri_Elem1(iMltpl)
    iComp = 0
    do ix=iMltpl,0,-1
      x = CoorO(1)**ix
      do iy=iMltpl-ix,0,-1
        xy = x*CoorO(2)**iy
        iz = iMltpl-ix-iy
        xyz = xy*CoorO(3)**iz

        Fact = Phase*xyz/(gamma(real(ix+1,kind=wp))*gamma(real(iy+1,kind=wp))*gamma(real(iz+1,kind=wp)))

        iComp = iComp+1
        if (Fact == Zero) cycle
        call iRdOne(iRc,iOpt1,Label,iComp,idum,iSyLbl)
        if (iRC /= 0) then
          write(u6,*) 'TMOMINT: Error reading ',Label
          call Abend()
        end if
        nInts = idum(1)
        call mma_allocate(Temp_Int,nInts+4,Label='Temp_Int')
        call RdOne(iRc,iOpt0,Label,iComp,Temp_Int,iSyLbl)

        Length = 0
        do i=1,nIrrep
          do j=1,i
            ij = Mul(i,j)-1
            if (btest(iSyLbl,ij)) then
              jOff = Length+1
              if (i == j) then
                Len_ = nTri_Elem(nBas(i-1))
              else
                Len_ = nBas(i-1)*nBas(j-1)
              end if
              if (iCase == 1) then
                ! Contribution to the real part
                Int_R(IOFF(i,j):IOFF(i,j)+Len_-1) = Int_R(IOFF(i,j):IOFF(i,j)+Len_-1)+Fact*Temp_Int(jOff:jOff+Len_-1)
              else
                ! Contribution to the imaginary part
                Int_I(IOFF(i,j):IOFF(i,j)+Len_-1) = Int_I(IOFF(i,j):IOFF(i,j)+Len_-1)+Fact*Temp_Int(jOff:jOff+Len_-1)
              end if
              Length = Length+Len_
            end if
          end do
        end do
        call mma_deallocate(Temp_Int)
      end do
    end do

    if (iCase == 1) then
      iCase = 2
    else
      iCase = 1
      Phase = -Phase
    end if
  end do

  ! Compare exact integrals with approximated.

# define _COMPARE_
# ifdef _COMPARE_
  Length = 0
  do i=1,nIrrep
    do j=1,i
      ij = Mul(i,j)-1
      if (btest(iSyLbl_TMOM,ij)) then
        if (i == j) then
          Len_ = nTri_Elem(nBas(i-1))
        else
          Len_ = nBas(i-1)*nBas(j-1)
        end if
        do iLen=1,Len_
          temp = abs(Int_R_O(Length+iLen)-Int_R(Length+iLen))/max(abs(Int_R_O(Length+iLen)),abs(Int_R(Length+iLen)),1.0e-8_wp)
          if (temp > 1.0e-2_wp) then
            write(u6,*) 'isym,jsym,iLen=',i,j,iLen
            write(u6,*) 'Int_R,Int_Q=',Int_R_O(Length+iLen),Int_R(Length+iLen)
          end if
          temp = abs(Int_I_O(Length+iLen)-Int_I(Length+iLen))/max(abs(Int_I_O(Length+iLen)),abs(Int_I(Length+iLen)),1.0e-8_wp)
          if (temp > 1.0e-2_wp) then
            write(u6,*) 'isym,jsym,iLen=',i,j,iLen
            write(u6,*) 'Int_I,Int_J=',Int_I_O(Length+iLen),Int_I(Length+iLen)
          end if
        end do
        Length = Length+Len_
      end if
    end do
  end do
# endif

  ! Overwrite the integrals with a truncated expansion.

  Ints0(ip0(1):ip0(1)+nInts_TMOM+3) = Int_R(:)
  Ints0(ip0(2):ip0(2)+nInts_TMOM+3) = Int_I(:)

  call mma_deallocate(Int_R_O)
  call mma_deallocate(Int_I_O)
  call mma_deallocate(Int_R)
  call mma_deallocate(Int_I)
  call mma_deallocate(CoorO)

# endif
end if

! A*nabla. Note that when used the numbers are multiplied with -i to
! generate A*p.

if (iOpt <= 2) then
  nOrdOp = 1
  Label = 'TMOM'
  nComp = 12
  call Allocate_Aux()
  ! Here we put in the k-vector
  CoorO(1:3) = wavevector(:)
  CoorO(4:) = Zero

  ! The electromagnetic field operator contributes to all
  ! irreducible irreps, hence OperI=255. The exp(ik.r) factor is
  ! handled in EMFInt, OperC gives the symmetry of the nabla factor
  ! of each component (x, y, z for Re/Im of the two parts).

  OperI(:) = 255
  OperC(:) = [1,2,4,1,2,4,1,2,4,1,2,4]

  Nuc(:) = Zero
  call OneEl_Integrals(EMFInt,EMFMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,rHrmt,OperC,Ints1,rNuc=Nuc)
  ip1(:) = ipList(:)
  lOp1(:) = OperI(:)

  call Deallocate_Aux()

  ! Collect the components in TMInt in the order of the callers.

  n1 = size(Ints1,kind=iwp)
  n0 = 0
  if (iOpt == 2) n0 = size(Ints0,kind=iwp)
  call mma_allocate(TMInt,n1+n0,Label='TMInt')
  TMInt(1:n1) = Ints1(:)
  do iPrp=1,12
    iComp_ = iMap(iPrp)
    ipTM(iPrp) = ip1(iComp_)
    lOpTM(iPrp) = lOp1(iComp_)
    nTM(iPrp) = n2Tri(lOpTM(iPrp))
  end do
  call mma_deallocate(Ints1)
  if (iOpt == 2) then
    TMInt(n1+1:n1+n0) = Ints0(:)
    do iPrp=13,14
      ipTM(iPrp) = n1+ip0(iPrp-12)
      lOpTM(iPrp) = lOp0(iPrp-12)
      nTM(iPrp) = n2Tri(lOpTM(iPrp))
    end do
    call mma_deallocate(Ints0)
  end if
end if

! The A^2 term (written to ONEINT; not returned in TMInt)

if (iOpt > 2) then
  nOrdOp = 0
  Label = 'TMOM2'
  nComp = 2
  call Allocate_Aux()
  ! Here we put in the k-vector
  ! Change the argument to 2xA
  CoorO(1:3) = Two*wavevector(:)
  CoorO(4:) = Zero

  ! The electromagnetic field operator contributes to all
  ! irreducible irreps, hence OperI=255. The exp(ik.r) factor is
  ! handled in EMFInt, there is no other factor (OperC=0).

  OperI(:) = 255
  OperC(:) = 0

  Nuc(:) = Zero
  call OneEl(EMFInt,EMFMem,Label,ipList,OperI,nComp,CoorO,nOrdOp,Nuc,rHrmt,OperC,dum,1,0)

  call Deallocate_Aux()
end if
!                                                                      *
!***********************************************************************
!                                                                      *
call Free_iSD()
!                                                                      *
!***********************************************************************
!                                                                      *

contains

subroutine Allocate_Aux()

  call mma_Allocate(ipList,nComp,Label='ipList')
  call mma_Allocate(OperI,nComp,Label='OperI')
  call mma_Allocate(OperC,nComp,Label='OperC')
  call mma_Allocate(CoorO,3*nComp,Label='CoorO')
  call mma_Allocate(Nuc,nComp,Label='Nuc')

end subroutine Allocate_Aux

subroutine Deallocate_Aux()

  call mma_Deallocate(OperC)
  call mma_Deallocate(OperI)
  call mma_Deallocate(ipList)
  call mma_Deallocate(CoorO)
  call mma_Deallocate(Nuc)

end subroutine Deallocate_Aux

end subroutine TMOMInt
