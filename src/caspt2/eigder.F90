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
! Copyright (C) 1994, Per Ake Malmqvist                                *
!***********************************************************************
!--------------------------------------------*
! 1994  PER-AAKE MALMQUIST                   *
! DEPARTMENT OF THEORETICAL CHEMISTRY        *
! UNIVERSITY OF LUND                         *
! SWEDEN                                     *
!--------------------------------------------*

subroutine EigDer(NBSQT,nAshT,DPT2,DPT2C,DRDM,Trf,FPT2,FPT2C,FIFA,FIMO,RDM)

use caspt2_global, only: OLag
use Orbital_Spaces, only: NASH
use caspt2_module, only: NBAS, NBAST, NDEL, NFRO, NISH, NSYM
use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two, Four
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: NBSQT, nAshT
real(kind=wp), intent(in) :: DPT2(NBSQT), DPT2C(NBSQT), Trf(NBSQT), FPT2(NBSQT), FPT2C(NBSQT), FIFA(NBSQT), FIMO(NBSQT), &
                             RDM(nAshT**2)
real(kind=wp), intent(inout) :: DRDM(nAshT**2)
integer(kind=iwp) :: iSQ, iSQA, iSym, iT, iTabs, iTU, iTUA, iU, iUabs, nAshI, nCor, nFroI, nIshI, nOrbI
real(kind=wp), allocatable :: RDMqc(:), WRK1(:)

call mma_allocate(WRK1,NBSQT,Label='WRK1')

!! FPT2 and FPT2C are the Fock matrices in MO, and only the occupied columns are needed

iSQ = 1
do iSym=1,nSym
  nOrbI = nBas(iSym)-nDel(iSym) !! nOrb(iSym)
  nFroI = nFro(iSym)
  nIshI = nIsh(iSym)
  nAshI = nAsh(iSym)
  ! nSshI = nSsh(iSym)
  ! nDelI = nDel(iSym)
  nCor = nFroI+nIshI
  !! Inactive orbital contributions: (p,q) = (all,inact)
  OLAG(iSQ:iSQ+nOrbI*nCor-1) = OLAG(iSQ:iSQ+nOrbI*nCor-1)+Four*FPT2(iSQ:iSQ+nOrbI*nCor-1)
  !! Active orbital contributions: (p,q) = (all,act)
  call mma_allocate(RDMqc,nAshI**2,Label='RDMqc')
  ! Construct the active density of the orbital energy
  ! Assume the state-averaged density (SS- and XMS-CASPT2)
  !nSeq = 0
  !WRK1(1:nAshI**2) = Zero
  !do iState=1,nState
  !  Wgt = DWgt(iState,iState)/real(nState,kind=wp)
  !  WRK1(1:nDRef) = WRK1(1:nDRef)+Wgt*DMIX(:,iState)
  !end do
  ! RDM of CASSCF
  ! RDM is defined by a set of natural orbitals.
  ! Here, we have to transform to a set of quasi-canonical
  ! orbitals (RDMqc), so forward transformation is appropriate.
  !call SQUARE(WRK1,RDMqc,1,nAshI,nAshI)
  RDMqc(1:nAshI**2) = RDM(1:nAshI**2)
  !! nbast?
  call DGemm_('T','N',nAshT,nAshT,nAshT,One,Trf(iSQ+nBasT*nCor+nCor),nBasT,RDMqc,nAshT,Zero,WRK1,nAshT)
  call DGemm_('N','N',nAshT,nAshT,nAshT,One,WRK1,nAshT,Trf(iSQ+nBasT*nCor+nCor),nBasT,Zero,RDMqc,nAshT)
  ! Then just multiply with G(DPT2)
  call DGEMM_('N','N',nOrbI,nAshI,nAshI,Two,FPT2(iSQ+nOrbI*nCor),nOrbI,RDMqc,nAshI,One,OLAG(iSQ+nOrbI*nCor),nOrbI)
  call mma_deallocate(RDMqc)
  !! From the third term of U_{ij}
  ! FIFA is already in quasi-canonical basis
  !if (nFroI == 0) then
  !  call SQUARE(FIFA(iSQ),WRK1,1,nOrbI,nOrbI)
  !else
  !  call OLagFroSq(iSym,NBSQT,FIFA(iSQ),WRK1)
  !end if
  call DGEMM_('N','T',nOrbI,nOrbI,nOrbI,Two,FIFA(iSQ),nOrbI,DPT2(iSQ),nOrbI,One,OLAG,nOrbI)

  !! explicit derivative of the effective Hamiltonian
  !! dfpq/da = d/da(C_{mu p} C_{nu q} f_{mu nu})
  !!         = f_{mu nu}^a + (C_{mu m} U_{mp} C_{nu q}
  !!                       + C_{mu p} C_{nu m} U_{mq}) * f_{mu nu}
  !!         = f_{mu nu}^a + U_{mp} f_{mq} + U_{mq} f_{pm}
  !! U_{pq}  = f_{pm} df_{qm} + f_{mp} df_{mq}
  call DGEMM_('N','T',nOrbI,nOrbI,nOrbI,One,FIMO(iSQ),nOrbI,DPT2C(iSQ),nOrbI,One,OLAG,nOrbI)
  call DGEMM_('T','N',nOrbI,nOrbI,nOrbI,One,FIMO(iSQ),nOrbI,DPT2C(iSQ),nOrbI,One,OLAG,nOrbI)
  !end if
  !! Implicit derivative of inactive orbitals (DPT2C)
  OLAG(iSQ:iSQ+nOrbI*nCor-1) = OLAG(iSQ:iSQ+nOrbI*nCor-1)+Four*FPT2C(iSQ:iSQ+nOrbI*nCor-1)
  iSQ = iSQ+nOrbI*nOrbI
end do

! ----- CASSCF density derivative contribution in active space

iSQ = 1
iSQA = 1
do iSym=1,nSym
  nOrbI = nBas(iSym)-nDel(iSym) !! nOrb(iSym)
  nFroI = nFro(iSym)
  nIshI = nIsh(iSym)
  nAshI = nAsh(iSym)
  nCor = nFroI+nIshI
  do iT=1,nAshI
    iTabs = nCor+iT
    do iU=1,nAshI
      iUabs = nCor+iU
      iTU = iTabs-1+nOrbI*(iUabs-1)
      iTUA = iT-1+nAshI*(iU-1)
      DRDM(iSQA+iTUA) = DRDM(iSQA+iTUA)+Two*FPT2(iSq+iTU)
      !write(u6,'(2i3,f20.10)') it,iu,FPT2(iSq+iTU)
    end do
  end do
  iSQ = iSQ+nOrbI*nOrbI
  iSQA = iSQA+nAshI*nAshI
end do

call mma_deallocate(WRK1)

end subroutine EigDer
