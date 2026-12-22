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

subroutine FA_Refresh(CMO,D1A,FA)
!***********************************************************************
!                                                                      *
!     Rebuild the active Fock matrix FA (AO basis, two-electron part)  *
!     from the current active density D1A.                             *
!                                                                      *
!     TRACTL2 builds FA together with FI before the CI step, i.e.      *
!     with D1A of the previous CI step. Upd_FA (in Fmat) refreshes     *
!     only the blocks with an active index, so without this rebuild    *
!     the inactive-inactive, inactive-secondary and secondary-         *
!     secondary blocks of FA seen by the orbital step lag one CI step. *
!     Same definition and kernel as in TRACTL2:                        *
!     FA = J[D1A] - ExFac/2 K[D1A], with                               *
!     - conventional integrals: FTwo_Drv (FockTwo_Drv, as TRA_CTL2);   *
!     - Cholesky/RI: Fock_Build with the LK backend and the Cholesky   *
!       orbitals of D1A per irrep, as CHO_CAS_DRV; with LK switched    *
!       off (CHO_CAS_DRV then calls the unscreened CHO_FMCSCF) the     *
!       same call with the LK screening switched off.                  *
!                                                                      *
!     calling arguments:                                               *
!     CMO     : input, MO coefficients (nTot2)                         *
!     D1A     : input, active density, AO basis, square blocks (nTot2) *
!     FA      : output, active Fock matrix, AO basis, triangular       *
!               blocks (nTot1)                                         *
!                                                                      *
!***********************************************************************

use fortran_strings, only: str
use Data_Structures, only: Allocate_DT, Deallocate_DT, DSBA_Type
use Fock_Builder, only: Fock_Build, Fock_ChoLK, Fock_Dens, Fock_Dens_Set, Fock_OK, Fock_Opt
use Fock_util_global, only: dmpk, DoCholesky, DoLocK, nScreen
use rasscf_global, only: CBLBM, ExFac
use Orbital_Spaces, only: nAsh, nBas, nSym, nTot1, nTot2
#ifdef _MOLCAS_MPP_
use Para_Info, only: Is_Real_Par, nProcs
#endif
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Half
use Definitions, only: wp, iwp

implicit none
real(kind=wp), intent(in) :: CMO(nTot2), D1A(nTot2)
real(kind=wp), intent(out) :: FA(nTot1)
integer(kind=iwp) :: iSym, Keep(8), nChM(8), NumV, rc
real(kind=wp) :: cJ(1,1), cK(1,1)
type(DSBA_Type) :: DDec, FLT(1)
type(DSBA_Type), target :: CVa, DLT
type(Fock_Dens) :: FDens(1)
type(Fock_Opt) :: Opt
real(kind=wp), allocatable :: DTri(:)
! LK damping that makes the screening ineffective (NoLK); CD_InCore threshold of CHO_CAS_DRV
real(kind=wp), parameter :: Dmpk_NoScreen = 1.0e-14_wp, Thr = 1.0e-12_wp

FA(:) = Zero

if (.not. DoCholesky) then

  call mma_allocate(DTri,nTot1,Label='DTri')
  call Fold(nSym,nBas,D1A,DTri)
  Keep(:) = 0
  call FTwo_Drv(nSym,nBas,nAsh,Keep,DTri,D1A,FA,nTot1,ExFac,maxval(nBas(1:nSym)),CMO)
  call mma_deallocate(DTri)

else

  ! packed density and its Cholesky orbitals per irrep (irreps without active orbitals: none)
  call Allocate_DT(DLT,nBas,nBas,nSym,aCase='TRI')
  call Fold(nSym,nBas,D1A,DLT%A0)
  call Allocate_DT(CVa,nBas,nBas,nSym)
  call Allocate_DT(DDec,nBas,nBas,nSym)
  DDec%A0(1:nTot2) = D1A(1:nTot2)
  do iSym=1,nSym
    nChM(iSym) = 0
    if (nAsh(iSym) > 0) then
      call CD_InCore(DDec%SB(iSym)%A2,nBas(iSym),CVa%SB(iSym)%A2,nBas(iSym),NumV,Thr,rc)
      if (rc /= 0) call SysAbendMsg('FA_Refresh','ill-defined dens decomp for active, rc = ',str(rc))
      nChM(iSym) = NumV
    end if
  end do
  call Deallocate_DT(DDec)

  call Allocate_DT(FLT(1),nBas,nBas,nSym,aCase='TRI',Ref=FA)
  call Fock_Dens_Set(FDens(1),1,nBas,rc,DAO=DLT,X=CVa,nX=nChM)
  if (rc /= Fock_OK) call SysAbendMsg('FA_Refresh','Fock_Dens_Set rc = ',str(rc))
  cJ(1,1) = One
  cK(1,1) = -Half*ExFac
  if (DoLocK) then
    Opt = Fock_Opt(Backend=Fock_ChoLK,nScreen=nScreen,dmpk=dmpk,dFmat=abs(CBLBM),LKExactBound=.false.)
  else
    Opt = Fock_Opt(Backend=Fock_ChoLK,nScreen=nScreen,dmpk=Dmpk_NoScreen)
  end if
  call Fock_Build(rc,FDens,FLT,cJ,cK,Opt)
  if (rc /= Fock_OK) call SysAbendMsg('FA_Refresh','Fock_Build rc = ',str(rc))
  call Deallocate_DT(FLT(1))
  call Deallocate_DT(CVa)
  call Deallocate_DT(DLT)

# ifdef _MOLCAS_MPP_
  ! Fock_Build does not sum F over the processes (as in TRACTL2)
  if ((nProcs > 1) .and. Is_Real_Par()) call GADgop(FA,nTot1,'+')
# endif

end if

end subroutine FA_Refresh
