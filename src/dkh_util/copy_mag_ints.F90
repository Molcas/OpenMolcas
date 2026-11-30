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

subroutine copy_mag_ints()
!**************************************************************
!
! Copy the primitive hyperfine magnetic integrals from ONEREL to
! ONEINT, where they register the MAGXP/MAGPX properties of each
! symmetry unique nucleus for the picture change transformation.
!
! Seward stores the integrals as symmetric and antisymmetric parts
! (label MAGSA, see MAGInt), which are here recombined into the
! lower (MAGXP) and upper (MAGPX) triangles of the square matrix.
!
!**************************************************************

use MAG_X2C, only: Rd_MAG_Prim
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp) :: iCent, iComp, iopt, irc, jtri, lMAG, lOper, lu_one, tOper
real(kind=wp) :: dum(1)
character(len=8) :: Label
character(len=2) :: Side
real(kind=wp), allocatable :: scrt(:)
integer(kind=iwp), parameter :: MaxCen = 999, nComp = 9

lu_one = 2
iopt = 0
irc = -1
call OpnOne(irc,iopt,'ONEREL',lu_one)
if (irc /= 0) call Error()

do iCent=1,MaxCen
  ! Size of the integrals of this nucleus, exit when no more nuclei
  lMAG = 0
  call Rd_MAG_Prim(irc,iCent,1,'XP',dum,lMAG,lOper)
  if (irc /= 0) exit
  call mma_allocate(scrt,lMAG+4,label='scratch')
  do jtri=1,2
    if (jtri == 1) then
      Side = 'XP'
      write(Label,'(A,I3)') 'MAGXP',iCent
    else
      Side = 'PX'
      write(Label,'(A,I3)') 'MAGPX',iCent
    end if
    do iComp=1,nComp
      ! Read the primitives from ONEREL
      call Rd_MAG_Prim(irc,iCent,iComp,Side,scrt,lMAG,lOper)
      if (irc /= 0) call Error()
      call ClsOne(irc,iopt)
      ! Write the primitives to ONEINT (C1, as expected by nProp_Int)
      tOper = 255
      call OpnOne(irc,iopt,'ONEINT',lu_one)
      if (irc /= 0) call Error()
      call WrOne(irc,iopt,Label,iComp,scrt,tOper)
      if (irc /= 0) call Error()
      call ClsOne(irc,iopt)
      call OpnOne(irc,iopt,'ONEREL',lu_one)
      if (irc /= 0) call Error()
    end do
  end do
  call mma_deallocate(scrt)
end do
call ClsOne(irc,iopt)

contains

subroutine Error()
  call SysAbendMsg('Copy_Mag_Ints','error reading or writing the one-electron file','Label = '//Label)
end subroutine Error

end subroutine copy_mag_ints
