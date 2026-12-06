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
! Copyright (C) 1990,1991,1993,1999, Roland Lindh                      *
!               1990, IBM                                              *
!***********************************************************************

!#define _DEBUGPRINT_
subroutine OneEl(Kernel,KrnlMm,Label,ip,lOper,nComp,CoorO,nOrdOp,rNuc,rHrmt,iChO,PtChrg,nGrid,iAddPot)

use Symmetry_Info, only: nIrrep
use Integral_interfaces, only: int_kernel, int_mem, OneEl_Integrals, OneEl_Put
use stdalloc, only: mma_deallocate
use Definitions, only: wp, iwp
#ifdef _DEBUGPRINT_
use Definitions, only: u6
#endif

implicit none
procedure(int_kernel) :: Kernel
procedure(int_mem) :: KrnlMm
character(len=8), intent(in) :: Label
integer(kind=iwp), intent(in) :: nComp, lOper(nComp), nOrdOp, iChO(nComp), nGrid, iAddPot
integer(kind=iwp), intent(out) :: ip(nComp)
real(kind=wp), intent(in) :: CoorO(3,nComp), rNuc(nComp), rHrmt, PtChrg(nGrid)
integer(kind=iwp) :: iComp, iIrrep, nIC
real(kind=wp), allocatable :: Array(:)
#ifdef _DEBUGPRINT_
integer(kind=iwp), external :: n2Tri
#endif

!                                                                      *
!***********************************************************************
!                                                                      *
#ifdef _DEBUGPRINT_
write(u6,*) ' In OneEl: Label',Label
write(u6,*) ' In OneEl: nComp'
write(u6,'(1X,8I5)') nComp
write(u6,*) ' In OneEl: lOper'
write(u6,'(1X,8I5)') lOper
write(u6,*) ' In OneEl: n2Tri'
do iComp=1,nComp
  ip(iComp) = n2Tri(lOper(iComp))
end do
write(u6,'(1X,8I5)') (ip(iComp),iComp=1,nComp)
call RecPrt(' CoorO',' ',CoorO,3,nComp)
#endif
!                                                                      *
!***********************************************************************
!                                                                      *
! Compute the number of blocks from each component of the operator
! and the irreps it will span.

nIC = 0
do iComp=1,nComp
  do iIrrep=0,nIrrep-1
    if (btest(lOper(iComp),iIrrep)) nIC = nIC+1
  end do
end do
#ifdef _DEBUGPRINT_
write(u6,*) ' nIC =',nIC
#endif

if (nIC == 0) return
!                                                                      *
!***********************************************************************
!                                                                      *
! Compute all SO integrals for all components of the operator, with the
! origin and nuclear contribution of each component (as on ONEINT).

call OneEl_Integrals(Kernel,KrnlMm,Label,ip,lOper,nComp,CoorO,nOrdOp,rHrmt,iChO,Array,rNuc=rNuc,PtChrg=PtChrg,nGrid=nGrid, &
                     iAddPot=iAddPot)
! Process the components: write them to ONEINT or compute properties.

call OneEl_Put(Label,ip,lOper,nComp,CoorO,Array)
!                                                                      *
!***********************************************************************
!                                                                      *
! Deallocate memory for integral

call mma_deallocate(Array)
!                                                                      *
!***********************************************************************
!                                                                      *

end subroutine OneEl
