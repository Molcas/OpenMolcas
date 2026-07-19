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

subroutine espf_CEFld(DoCEFLd,nAtom,Cord,IsMM,CEFld,Ext)
! Compute the external electrostatic potential and derivatives generated
! by a constant electric field. The origin of ESPF charge-based dipole
! moments is the system center of mass


use espf_global, only: MxExtPotComp
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
logical(kind=iwp), intent(in) :: DoCEFld
integer(kind=iwp), intent(in) :: nAtom, IsMM(nAtom)
real(kind=wp), intent(in) :: Cord(3,nAtom), CEFld(3)
real(kind=wp), intent(inout) :: Ext(MxExtPotComp,natom)
character(len=12) :: ExtPotFormat
real(kind=wp) :: CoM(3), tmp
integer(kind=iwp) :: iPL, iAtom, IFilePot
integer(kind=iwp), external :: iPL_espf, IsFreeUnit

iPL = iPL_espf()
write(ExtPotFormat,'(a4,i2,a6)') '(I4,',MxExtPotComp,'F13.8)'
call Get_dArray('Center of Mass',CoM,3)
Ext(:,:) = Zero
do iAtom=1,nAtom
  if (IsMM(iAtom) == 0) then
    Ext(1,iAtom) = Ext(1,iAtom) - dot_product(Cord(:,iAtom)-CoM(:),CEFld(:))
    Ext(2,iAtom) = Ext(2,iAtom) - CEFld(1)
    Ext(3,iAtom) = Ext(3,iAtom) - CEFld(2)
    Ext(4,iAtom) = Ext(4,iAtom) - CEFld(3)
  else
    write(u6,'(A)') 'QM/MM not allowed when a Constant Electric Field is used'
    call Quit_OnUserError()
  end if
end do

!----------------------------------------------------------------------*
!     Exit                                                             *
!----------------------------------------------------------------------*

return

end subroutine espf_CEFld
