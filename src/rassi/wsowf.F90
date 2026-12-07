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

subroutine WSOWF(NSS,NSTATE,MAPST,MAPSP,UMATR,UMATI)
!Write SO weight blocks

use Definitions, only: iwp, wp
use Constants, only: Zero, Half
use stdalloc, only: mma_allocate, mma_deallocate

implicit none
integer(kind=iwp), intent(in) :: NSS, NSTATE, MAPST(NSS), MAPSP(NSS)
real(kind=wp), intent(in) :: UMATR(NSS,NSS), UMATI(NSS,NSS)
integer(kind=iwp) :: Lu, ISO, ISF, JSS
integer(kind=iwp), external :: IsFreeUnit
real(kind=wp), allocatable :: Spin(:), Weight(:)

call mma_allocate(Spin,NSTATE,Label='Spin')
call mma_allocate(Weight,NSTATE,Label='Weight')

do JSS=1,NSS
  Spin(MAPST(JSS)) = Half*real(MAPSP(JSS)-1,kind=wp)
end do

Lu = IsFreeUnit(88)
call molcas_open(Lu,'SOWEIGHTS')
write(Lu,'(A)') '# SO_state SF_state S Weight'

do ISO=1,NSS
  Weight(:) = Zero
  do JSS=1,NSS
    ISF = MAPST(JSS)
    Weight(ISF) = Weight(ISF)+UMATR(JSS,ISO)**2+UMATI(JSS,ISO)**2
  end do
  do ISF=1,NSTATE
    write(Lu,'(I0,1X,I0,1X,F5.1,1X,ES25.16E3)') ISO, ISF, Spin(ISF), Weight(ISF)
  end do
end do

close(Lu)
call mma_deallocate(Weight)
call mma_deallocate(Spin)

end subroutine WSOWF
