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
! Copyright (C) 2015, Roland Lindh                                     *
!***********************************************************************

subroutine MK_PROP(PROP,IPROP,ISTATE_,JSTATE_,LABEL,ITYPE,BUFF,NBUFF,DENS,NDENS,MASK,ISY12,IOFF)
!***********************************************************************
!     Objective: to compute the transition property between state      *
!                ISTATE and JSTATE of property IPROP.                  *
!                                                                      *
!     This routine will be generalized to a direct routine later.      *
!                                                                      *
!     Author: Roland Lindh, Uppsala University, 23 Dec. 2015           *
!***********************************************************************

use OneDat, only: sOpSiz
use Cntrl, only: ICOMP, NPROP, NSTATE
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: IPROP, ISTATE_, JSTATE_, ITYPE, NBUFF, NDENS, MASK, ISY12, IOFF(8)
real(kind=wp), intent(inout) :: PROP(NSTATE,NSTATE,NPROP), BUFF(NBUFF)
character(len=8), intent(inout) :: LABEL
real(kind=wp), intent(in) :: DENS(NDENS,4)
integer(kind=iwp) :: IC, IDUM(1), IOPT, IRC, ISCHK, NSIZ

IC = ICOMP(IPROP)
!write(u6,*) 'Mk_Prop: Label=',Label
!write(u6,*) 'Mk_Prop:    IC=',IC
IOPT = ibset(0,sOpSiz)
NSIZ = 0
call iRDONE(IRC,IOPT,LABEL,IC,IDUM,ISCHK)
if (IRC == 0) NSIZ = IDUM(1)
if (mod(ISCHK/MASK,2) == 0) return
IOPT = 0

call RDONE(IRC,IOPT,LABEL,IC,BUFF,ISCHK)

!write(u6,*) 'NBUFF,NSIZ=',NBUFF,NSIZ
if ((IRC /= 0) .and. (LABEL(1:4) /= 'TMOM')) then
  write(u6,*)
  write(u6,'(6X,A)') '*** ERROR IN SUBROUTINE MK_PROP ***'
  write(u6,'(6X,A)') '  FAILED IN READING FROM  ONEINT'
  write(u6,'(6X,A,A)') '  LABEL     = ',LABEL
  write(u6,'(6X,A,I2)') '  COMPONENT = ',IC
  write(u6,*)
  return
end if
call MK_PROP_Buff(PROP,IPROP,ISTATE_,JSTATE_,LABEL,ITYPE,BUFF,NBUFF,NSIZ,ISCHK,DENS,NDENS,ISY12,IOFF)

end subroutine MK_PROP
