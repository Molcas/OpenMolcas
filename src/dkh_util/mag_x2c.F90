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
! Copyright (C) 2026, Roland Lindh                                     *
!***********************************************************************

module MAG_X2C
!***********************************************************************
!                                                                      *
! Object: access to the hyperfine magnetic integrals (MXTC) for the    *
!         X2C picture change transformation.                           *
!                                                                      *
!     Author: Roland Lindh, Dept. of Chemistry - Angstrom,             *
!             Uppsala University, Sweden, 2026                         *
!***********************************************************************

implicit none
private

public :: Rd_MAG_Prim

contains

subroutine Rd_MAG_Prim(iRC,iCent,iComp,Side,MAG,lMAG,lOper)
!***********************************************************************
!                                                                      *
! Object: read the hyperfine magnetic integrals of nucleus iCent,      *
!         component iComp = 3*(a-1)+b, from the currently open one-    *
!         electron file and return them in the packed (lower          *
!         triangular) form used by the X2C property code:             *
!                                                                      *
!           Side = 'XP' : M(i,j) = S(ij)+A(ij),  i >= j                *
!           Side = 'PX' : M(j,i) = S(ij)-A(ij),  i >= j                *
!                                                                      *
!         with M_ab(mu,nu) = <mu|(r-R_K)_b/|r-R_K|**3 d/dr_a|nu>.      *
!         The integrals are stored by Seward under the label MAGSA as  *
!         their symmetric (S, components 1-9) and antisymmetric (A,    *
!         components 10-18) parts, see MAGInt.                         *
!                                                                      *
!         lMAG = 0 on input: only the size is returned in lMAG.        *
!         Otherwise MAG must hold the integrals and the 4 auxiliary    *
!         words (origin and nuclear contribution) of the record.      *
!***********************************************************************

  use OneDat, only: sOpSiz
  use stdalloc, only: mma_allocate, mma_deallocate
  use Definitions, only: wp, iwp

  integer(kind=iwp), intent(out) :: iRC, lOper
  integer(kind=iwp), intent(in) :: iCent, iComp
  character(len=2), intent(in) :: Side
  real(kind=wp), intent(inout) :: MAG(:)
  integer(kind=iwp), intent(inout) :: lMAG
  integer(kind=iwp) :: iCmp, idum(1), iOpt, n_Int
  character(len=80) :: Detail
  character(len=8) :: Label
  real(kind=wp), allocatable :: AA(:)
  integer(kind=iwp), parameter :: nAux = 4

  if ((iComp < 1) .or. (iComp > 9)) then
    write(Detail,'(A,I6)') 'iComp=',iComp
    call SysAbendMsg('Rd_MAG_Prim','illegal component',Detail)
  end if

  write(Label,'(A,I3)') 'MAGSA',iCent

  ! Size of the integrals

  iRC = -1
  iOpt = ibset(0,sOpSiz)
  lOper = -1
  iCmp = iComp
  call iRdOne(iRC,iOpt,Label,iCmp,idum,lOper)
  if (iRC /= 0) return
  n_Int = idum(1)
  if (lMAG == 0) then
    lMAG = n_Int
    return
  end if
  if ((lMAG < n_Int) .or. (size(MAG) < n_Int+nAux)) then
    write(Detail,'(A,3I12)') 'lMAG,size(MAG),n_Int=',lMAG,size(MAG),n_Int
    call SysAbendMsg('Rd_MAG_Prim','insufficient space',Detail)
  end if

  ! Symmetric part, S, and antisymmetric part, A

  iRC = -1
  iOpt = 0
  lOper = -1
  iCmp = iComp
  call RdOne(iRC,iOpt,Label,iCmp,MAG,lOper)
  if (iRC /= 0) return
  call mma_allocate(AA,n_Int+nAux,label='MAG_A')
  iRC = -1
  iCmp = iComp+9
  call RdOne(iRC,iOpt,Label,iCmp,AA,lOper)
  if (iRC /= 0) then
    call mma_deallocate(AA)
    return
  end if

  select case (Side)
    case ('XP')
      MAG(1:n_Int) = MAG(1:n_Int)+AA(1:n_Int)
    case ('PX')
      MAG(1:n_Int) = MAG(1:n_Int)-AA(1:n_Int)
    case default
      call SysAbendMsg('Rd_MAG_Prim','illegal Side',Side)
  end select
  call mma_deallocate(AA)

end subroutine Rd_MAG_Prim

end module MAG_X2C
