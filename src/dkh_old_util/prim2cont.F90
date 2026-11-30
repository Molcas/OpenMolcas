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

module Prim2Cont
!***********************************************************************
!                                                                      *
! Object: the map from the contracted to the primitive symmetry        *
!         adapted basis functions, used in the X2C transformations.    *
!***********************************************************************

implicit none
private

public :: Get_Cont_Info, Get_U2C

contains

subroutine Get_Cont_Info(nrBasTot,icaddr,mcaddr,numb,numc)
!***********************************************************************
!                                                                      *
! Object: map the contracted symmetry adapted basis functions onto     *
!         the primitive ones. For contracted function k               *
!                                                                      *
!           icaddr(k): offset of its contraction coefficients in rCof  *
!           mcaddr(k): its first primitive, counted within the irrep   *
!           numb(k)  : its number of primitives                        *
!           numc(k)  : number of contracted functions of its shell     *
!                                                                      *
!         Extracted from repmat.                                       *
!***********************************************************************

  use Basis_Info, only: dbsc, icent, lmag, lnang, nAngr, nBasisr, nCnttp, nPrimr, nrBas
  use Symmetry_Info, only: nIrrep
  use stdalloc, only: mma_allocate, mma_deallocate
  use Definitions, only: iwp

  integer(kind=iwp), intent(in) :: nrBasTot
  integer(kind=iwp), intent(out) :: icaddr(nrBasTot), mcaddr(nrBasTot), numb(nrBasTot), numc(nrBasTot)
  integer(kind=iwp) :: ia, iCnt, iCnttp, iCont, iSym, k, ka, kbias, la, nAngrMax, nAtomTot, numck, numcl
  logical(kind=iwp) :: New_Center, New_l, New_m, Old_Center, Old_l
  integer(kind=iwp), allocatable :: ihelp(:,:)

  nAtomTot = 0
  do iCnttp=1,nCnttp
    nAtomTot = nAtomTot+dbsc(iCnttp)%nCntr
  end do
  nAngrMax = 0
  do ia=1,nAtomTot
    nAngrMax = max(nAngrMax,nAngr(ia)+1)
  end do
  call mma_allocate(ihelp,nAtomTot,nAngrMax,label='ihelp')

  ! set up pointer

  k = 0
  ia = 0  ! center index
  ka = 0  ! shell index
  do iCnttp=1,nCnttp
    do icnt=1,dbsc(iCnttp)%nCntr
      ia = ia+1
      do la=1,nAngr(ia)+1
        ka = ka+1
        ihelp(ia,la) = k
        k = k+nPrimr(ka)*nBasisr(ka)
      end do
    end do
  end do

  ! Loop over irreps

  k = 0
  do iSym=1,nIrrep
    numck = 1
    numcl = 0
    kbias = 0

    ! Loop over basis functions in irrep

    do iCont=1,nrBas(iSym)
      k = k+1
      if (iCont > 1) then
        New_Center = icent(k) /= icent(k-1)
        New_l = lnang(k) /= lnang(k-1)
        New_m = lmag(k) /= lmag(k-1)
        if (New_m) kbias = kbias-numc(k-1)
        if ((New_Center) .or. New_l) kbias = 0
      end if
      kbias = kbias+1
      ka = 0
      ia = 0
      do iCnttp=1,nCnttp
        do iCnt=1,dbsc(iCnttp)%nCntr
          ia = ia+1
          do la=1,nAngr(ia)+1
            ka = ka+1
            Old_Center = icent(k) == ia
            Old_l = lnang(k) == (la-1)
            if (Old_Center .and. Old_l) then
              numc(k) = nBasisr(ka)
              numb(k) = nPrimr(ka)
              icaddr(k) = ihelp(ia,la)+(kbias-1)*nPrimr(ka)
              if ((k > 1) .and. (kbias == 1)) numck = numcl+numck
              mcaddr(k) = numck
              numcl = nPrimr(ka)
            end if
          end do  ! la
        end do    ! iCnt
      end do      ! iCnttp
    end do        ! iCont
  end do          ! iSym

  call mma_deallocate(ihelp)

end subroutine Get_Cont_Info

subroutine Get_U2C(iSym,np,nc,U2C)
!***********************************************************************
!                                                                      *
! Object: the primitive to contracted transformation matrix of irrep   *
!         iSym (1-based), such that a matrix A in the primitive basis  *
!         of irreps iSym and jSym is contracted as                     *
!                                                                      *
!           A_c = U2C(iSym)^T A U2C(jSym)                              *
!                                                                      *
!         np: number of primitive functions of the irrep               *
!         nc: number of contracted functions of the irrep              *
!                                                                      *
!     Author: Roland Lindh, Dept. of Chemistry - Angstrom,             *
!             Uppsala University, Sweden, 2026                         *
!***********************************************************************

  use Basis_Info, only: nrBas, rCof
  use Symmetry_Info, only: nIrrep
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: Zero
  use Definitions, only: wp, iwp

  integer(kind=iwp), intent(in) :: iSym, np, nc
  real(kind=wp), intent(out) :: U2C(np,nc)
  integer(kind=iwp) :: iCon, iPrim, k0, kCon, nrBasTot
  integer(kind=iwp), allocatable :: icaddr(:), mcaddr(:), numb(:), numc(:)

  nrBasTot = sum(nrBas(1:nIrrep))
  call mma_allocate(icaddr,nrBasTot,label='icaddr')
  call mma_allocate(mcaddr,nrBasTot,label='mcaddr')
  call mma_allocate(numb,nrBasTot,label='numb')
  call mma_allocate(numc,nrBasTot,label='numc')
  call Get_Cont_Info(nrBasTot,icaddr,mcaddr,numb,numc)

  k0 = sum(nrBas(1:iSym-1))
  U2C(:,:) = Zero
  do iCon=1,nc
    kCon = k0+iCon
    do iPrim=1,numb(kCon)
      U2C(mcaddr(kCon)-1+iPrim,iCon) = rCof(icaddr(kCon)+iPrim)
    end do
  end do

  call mma_deallocate(icaddr)
  call mma_deallocate(mcaddr)
  call mma_deallocate(numb)
  call mma_deallocate(numc)

end subroutine Get_U2C

end module Prim2Cont
