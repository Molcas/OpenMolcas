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

subroutine Mk_Hss_Q()

use Slapaf_Info, only: BMx, BSet, Coor, Cx, Delta, DipM, dqInt, HSet, iter, lNmHss, mRowH, mTROld, mTtAtm, nDimBC, NmIter, qInt
use Constants, only: Zero, Two, Half
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp) :: iNeg, mInt, nsAtom
real(kind=wp) :: rDum(1), ZeroH(9)

#include "warnings.h"

! Compute the Hessian in internal coordinates.

!#define _DEBUGPRINT_
#ifdef _DEBUGPRINT_
call RecPrt('Mk_Hss_Q: DipM',' ',DipM,size(DipM,1,kind=iwp),size(DipM,2,kind=iwp))
#endif
if ((lNmHss .or. allocated(mRowH)) .and. (iter == NmIter)) then
  mInt = nDimBC-mTROld
  nsAtom = size(Coor,2,kind=iwp)
  call Put_dArray('Unique Coordinates',Cx,3*nsAtom)
  call Put_Coord_New(Cx,nsAtom)

  ! A monatomic system has no rotational or vibrational degrees of freedom.
  if ((mTtAtm == 1) .and. (mInt == 0)) then
    ZeroH(:) = Zero
    rDum(1) = Zero
    call Put_dArray('Hss_X',ZeroH,nDimBC**2)
    call Put_dArray('Hss_Q',rDum,0)
    call Put_dArray('Hss_upd',rDum,0)
    write(u6,*)
    call Monoatomic_Thermo()
    write(u6,*)
    write(u6,'(A)') ' Monatomic system: no vibrational geometry step.'
    call Quit(_RC_ALL_IS_WELL_)
    return
  end if
  if (allocated(mRowH)) then
    if (BSet .and. HSet) call Hss_Q()
    call RowHessian(NmIter,mInt,Delta/(Two+Half))
  else
    call FormNumHess(iter,mInt,Delta,nsAtom,iNeg,DipM)
  end if

  Coor(:,:) = Cx(:,:,1)
  call Get_dArray('BMxOld',BMx,size(Coor,kind=iwp)*size(qInt,1,kind=iwp))
  qInt(:,Iter) = qInt(:,1)
  dqInt(:,Iter) = dqInt(:,1)
else if (BSet .and. HSet) then
  call Hss_Q()
end if
!                                                                      *
!***********************************************************************
!                                                                      *

end subroutine Mk_Hss_Q
