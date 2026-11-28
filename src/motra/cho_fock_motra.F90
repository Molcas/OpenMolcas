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

subroutine Cho_Fock_MoTra(nSym,nBas,nFro,W_DLT,W_DSQ,W_FLT,nFLT,W_FSQ,ExFac)

use Data_Structures, only: Allocate_DT, Deallocate_DT, DSBA_Type
use Fock_Builder, only: Fock_Build_JK, Fock_ChoLK, Fock_Opt
use Constants, only: Zero, Half
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: nSym, nBas(nSym), nFro(nSym), nFLT
real(kind=wp), intent(in) :: W_DLT(*), ExFac
real(kind=wp), intent(inout) :: W_DSQ(*), W_FLT(nFLT), W_FSQ(*)
integer(kind=iwp) :: i, irc, ja, NScreen, NumV, nXorb(8)
real(kind=wp) :: ChFracMem, dFKmat, dmpk, Thr, Ymax
type(DSBA_Type) :: FLT(1), MOs(1), DLT(1), DSQ

!****************************************************************
! CALCULATE AND RETURN FMAT DUE TO FROZEN ORBITALS ONLY
!****************************************************************

NScreen = 10
dmpK = 0.1_wp
dFKmat = Zero
nXorb(:)=0

! Initialize Cholesky information

ChFracMem = Zero
call CHO_X_INIT(irc,ChFracMem)
if (irc /= 0) then
  write(u6,*) 'Cho_Fock_Motra: Cho_X_Init returns error code ',irc
  call AbEnd()
end if

call Allocate_DT(DLT(1),nBas,nBas,nSym,aCase='TRI',Ref=W_DLT)
call Allocate_DT(DSQ,nBas,nBas,nSym,aCase='REC',Ref=W_DSQ)
call Allocate_DT(MOs(1),nBas,nBas,nSym)

do i=1,nSym
  if (nBas(i) > 0) then
    Ymax = Zero
    do ja=1,nBas(i)
      Ymax = max(Ymax,DSQ%SB(i)%A2(ja,ja))
    end do
    Thr = 1.0e-8_wp*Ymax
    call CD_InCore(DSQ%SB(i)%A2,nBas(i),MOs(1)%SB(i)%A2,nBas(i),NumV,Thr,irc)
    if (irc /= 0) then
      write(u6,*) 'Cho_Fock_Motra: CD_incore returns rc ',irc
      call AbEnd()
    end if

    if (NumV /= nFro(i)) then
      write(u6,'(a,i6,a,i6,a,i6,a,i6,a,i6)') 'Warning! Cho_Fock_Motra: nr of Frozen orbitals from the decomposition of the '// &
                                             'density matrix is ',numV,' in symm. ',i,'; Expected value = ',nFro(i), &
                                             '; Max diagonal of the density in symm. ',i,' is equal to ',Ymax
    end if

  end if

end do

call Allocate_DT(FLT(1),nBas,nBas,nSym,aCase='TRI',Ref=W_FLT)

! FLT += J[DLT] - ExFac/2*K of the frozen orbitals MOs(1) (decomposition of DSQ), by LK
nXorb(1:nSym) = nFro(1:nSym)
call Fock_Build_JK(irc,FLT,nBas,DLT(1),MOs(1),nXorb,-Half*ExFac, &
                   Fock_Opt(Backend=Fock_ChoLK,nScreen=NScreen,dmpk=dmpk,dFmat=dFKmat))

if (irc /= 0) then
  write(u6,*) 'Cho_Fock_Motra: Fock_Build returns error code ',irc
  call AbEnd()
end if

call Deallocate_DT(FLT(1))

call GADGOP(W_FLT,nFLT,'+')

call deallocate_DT(MOs(1))
call deallocate_DT(DSQ)
call deallocate_DT(DLT(1))

! Finalize Cholesky information

call CHO_X_FINAL(irc)
if (irc /= 0) then
  write(u6,*) 'Cho_Fock_Motra: Cho_X_Final returns error code ',irc
  write(u6,*) 'Try recovery -- continue.'
end if

return

end subroutine Cho_Fock_MoTra
