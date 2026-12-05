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

subroutine PRCMAT2(INPUT,NSS,XMATR,XMATI)
! Write out matrix elements over states as a complex matrix
! in parsable format

use Cntrl, only: ISOCMP, SOPRNM
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: INPUT, NSS
real(kind=wp), intent(in) :: XMATR(NSS,NSS), XMATI(NSS,NSS)
integer(kind=iwp) :: f_iostat, ISS, JSTA, LU
logical(kind=iwp) :: is_error
character(len=200) :: FILENAME
character(len=8) :: PROPERTY
character :: DIRECTION
integer(kind=iwp), external :: IsFreeUnit

if (INPUT > 0) then
  PROPERTY = SOPRNM(INPUT)
else
  PROPERTY = 'EIGVEC'
end if

write(DIRECTION,'(I1)') ISOCMP(INPUT)
if (PROPERTY(1:5) == 'MLTPL') then
  if (PROPERTY(8:8) == '0') then
    FILENAME = 'monopole-'//DIRECTION//'.txt'
  else if (PROPERTY(8:8) == '1') then
    FILENAME = 'dipole-'//DIRECTION//'.txt'
  else if (PROPERTY(8:8) == '2') then
    FILENAME = 'quadrupole-'//DIRECTION//'.txt'
  else
    return
  end if
else if (PROPERTY(1:5) == 'MLTPV') then
  if (PROPERTY(8:8) == '2') then
    FILENAME = 'velocity_quadrupole-'//DIRECTION//'.txt'
  else
    return
  end if
else if (PROPERTY(1:4) == 'VELO') then
  FILENAME = 'velocity_dipole-'//DIRECTION//'.txt'
else if (PROPERTY(1:4) == 'ANGM') then
  FILENAME = 'angmom-'//DIRECTION//'.txt'
else if (PROPERTY(1:6) == 'EIGVEC') then
  FILENAME = 'eigvectors.txt'
else
  return
end if
Lu = IsFreeUnit(88)
call molcas_open_ext2(Lu,FILENAME,'SEQUENTIAL','FORMATTED',f_iostat,.false.,1,'REPLACE',is_error)
write(LU,*) '#NROW NCOL REAL IMAG'
do JSTA=1,NSS
  do ISS=1,NSS
    write(LU,'(I6,1X,I6,A1,ES25.16,A1,ES25.16)') ISS,JSTA,' ',XMATR(ISS,JSTA),' ',XMATI(ISS,JSTA)
  end do
end do
close(LU)

contains

end subroutine PRCMAT2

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
open(Lu,file='soweights.txt',status='REPLACE',action='WRITE')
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
