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
! Copyright (C) 2021, Yoshio Nishimoto                                 *
!***********************************************************************

subroutine OLagFro1(NBSQT,nOLag,Trf,DFro,OLag)

use caspt2_global, only: FIFA_all, if_FroSCF
use Orbital_Spaces, only: NASH
use caspt2_module, only: NBAS, NBAST, NDEL, NFRO, NISH, NSSH, NSYM
use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Half
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: NBSQT, nOLag
real(kind=wp), intent(in) :: Trf(NBSQT)
real(kind=wp), intent(out) :: DFro(NBSQT)
real(kind=wp), intent(inout) :: OLag(nOLag)
integer(kind=iwp) :: iEps, iMO, iOrb, iSym, jOrb, nBasI, nDelI, nFroI, nIshI, nOcc, nSshI
real(kind=wp), allocatable :: EPS(:), WRK(:,:), ZPT2(:,:)

! The frozen-inactive and secondary-deleted densities (DFro) are the multipliers of the conditions that the Fock matrix is zero
! between these orbitals. The frozen and deleted orbitals are determined by the Fock matrix constructed with the RDM of RASSCF.
! With if_FroSCF, the orbital energies of RASSCF are used, and Trf transforms the PT2 orbitals to the canonical ones of RASSCF.
! Otherwise, the Fock matrix of CASPT2 is used, which is exact only if it is constructed with the state-averaged density.

call mma_allocate(EPS,nBasT,Label='EPS')
if (if_FroSCF) then
  ! (canonical) orbital energies of RASSCF
  call Get_dArray('RASSCF OrbE',EPS,nBasT)
else
  ! (canonical) orbital energies of PT2
  iMO = 0
  iEps = 0
  do iSym=1,nSym
    nBasI = nBas(iSym)
    do iOrb=1,nBasI
      EPS(iEps+iOrb) = FIFA_all(iMO+iOrb+nBasI*(iOrb-1))
    end do
    iMO = iMO+nBasI*nBasI
    iEps = iEps+nBasI
  end do
end if

DFro(:) = Zero
iMO = 1
iEps = 0
do iSym=1,nSym
  nBasI = nBas(iSym)
  nFroI = nFro(iSym)
  nIshI = nIsh(iSym)
  !! frozen-inactive
  if (nFroI > 0) then
    call mma_allocate(ZPT2,nFroI,nIshI,Label='ZPT2')
    call mma_allocate(WRK,nFroI,nIshI,Label='WRK')
    !! Make sure that the frozen orbital derivative is zero
    !! (it does not appear in the PT2 energy)
    OLag(iMO:iMO+nBasI*nFroI-1) = Zero
    do jOrb=1,nIshI
      do iOrb=1,nFroI
        ZPT2(iOrb,jOrb) = -Half*(OLag(iMO+iOrb-1+nBasI*(nFroI+jOrb-1))-OLag(iMO+nFroI+jOrb-1+nBasI*(iOrb-1)))
      end do
    end do
    if (if_FroSCF) then
      ! PT2 orbitals --> canonical orbitals of RASSCF
      call DGEMM_('N','N',nFroI,nIshI,nFroI,One,Trf(iMO),nBasI,ZPT2,nFroI,Zero,WRK,nFroI)
      call DGEMM_('N','T',nFroI,nIshI,nIshI,One,WRK,nFroI,Trf(iMO+nFroI+nBasI*nFroI),nBasI,Zero,ZPT2,nFroI)
    end if
    do jOrb=1,nIshI
      ZPT2(:,jOrb) = ZPT2(:,jOrb)/(EPS(iEps+1:iEps+nFroI)-EPS(iEps+nFroI+jOrb))
    end do
    if (if_FroSCF) then
      ! canonical orbitals of RASSCF --> PT2 orbitals
      call DGEMM_('T','N',nFroI,nIshI,nFroI,One,Trf(iMO),nBasI,ZPT2,nFroI,Zero,WRK,nFroI)
      call DGEMM_('N','N',nFroI,nIshI,nIshI,One,WRK,nFroI,Trf(iMO+nFroI+nBasI*nFroI),nBasI,Zero,ZPT2,nFroI)
    end if
    do jOrb=1,nIshI
      do iOrb=1,nFroI
        DFro(iMO+iOrb-1+nBasI*(nFroI+jOrb-1)) = ZPT2(iOrb,jOrb)
        DFro(iMO+nFroI+jOrb-1+nBasI*(iOrb-1)) = ZPT2(iOrb,jOrb)
      end do
    end do
    call mma_deallocate(ZPT2)
    call mma_deallocate(WRK)
  end if
  !! secondary-deleted
  nOcc = nFroI+nIshI+nAsh(iSym)
  nSshI = nSsh(iSym)
  nDelI = nDel(iSym)
  if (nSshI*nDelI > 0) then
    call mma_allocate(ZPT2,nSshI,nDelI,Label='ZPT2')
    call mma_allocate(WRK,nSshI,nDelI,Label='WRK')
    do jOrb=1,nDelI
      do iOrb=1,nSshI
        ZPT2(iOrb,jOrb) = -Half*(OLag(iMO+nOcc+iOrb-1+nBasI*(nOcc+nSshI+jOrb-1))-OLag(iMO+nOcc+nSshI+jOrb-1+nBasI*(nOcc+iOrb-1)))
      end do
    end do
    if (if_FroSCF) then
      ! PT2 orbitals --> canonical orbitals of RASSCF (the deleted orbitals are not rotated)
      call DGEMM_('N','N',nSshI,nDelI,nSshI,One,Trf(iMO+nOcc+nBasI*nOcc),nBasI,ZPT2,nSshI,Zero,WRK,nSshI)
      ZPT2(:,:) = WRK(:,:)
    end if
    do jOrb=1,nDelI
      ZPT2(:,jOrb) = ZPT2(:,jOrb)/(EPS(iEps+nOcc+1:iEps+nOcc+nSshI)-EPS(iEps+nOcc+nSshI+jOrb))
    end do
    if (if_FroSCF) then
      ! canonical orbitals of RASSCF --> PT2 orbitals
      call DGEMM_('T','N',nSshI,nDelI,nSshI,One,Trf(iMO+nOcc+nBasI*nOcc),nBasI,ZPT2,nSshI,Zero,WRK,nSshI)
      ZPT2(:,:) = WRK(:,:)
    end if
    do jOrb=1,nDelI
      do iOrb=1,nSshI
        DFro(iMO+nOcc+iOrb-1+nBasI*(nOcc+nSshI+jOrb-1)) = ZPT2(iOrb,jOrb)
        DFro(iMO+nOcc+nSshI+jOrb-1+nBasI*(nOcc+iOrb-1)) = ZPT2(iOrb,jOrb)
      end do
    end do
    call mma_deallocate(ZPT2)
    call mma_deallocate(WRK)
  end if
  iMO = iMO+nBasI*nBasI
  iEps = iEps+nBasI
end do
call mma_deallocate(EPS)

end subroutine OLagFro1
