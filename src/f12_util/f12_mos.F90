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
!
! Reference orbitals in the union basis (F12_Union): CMOU(nUT,nOrbT)
! holds the MOs of all irreps (irrep blocks in order), zero on the ABS
! functions. EOrb orbital energies, iSymO irrep, Occ (.true. for internal
! orbitals). From the RunFile as written by SCF ('Last orbitals', 'OrbE',
! 'nOrb', 'nIsh') or RASSCF ('Last orbitals', 'RASSCF OrbE', 'nFro',
! 'nIsh', 'nAsh', 'nDel'): internal = frozen + inactive + active.

module F12_MOs

use F12_Union, only: iOffU, nB, nIrr, nUT
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
private

! per irrep: nAct active, nDocc frozen+inactive, nOcc = nDocc+nAct internal,
! nOrb all orbitals; nActT, nOccT, nOrbT the totals
integer(kind=iwp) :: nAct(0:7) = 0, nActT = 0, nDocc(0:7) = 0, nOcc(0:7) = 0, nOccT = 0, nOrb(0:7) = 0, nOrbT = 0
! iOccIdx(k)/iVirIdx(k): column of CMOU of the k-th internal/external orbital;
! iActFlag(k): internal orbital k is active; iSymO(m): irrep of column m
integer(kind=iwp), allocatable :: iActFlag(:), iOccIdx(:), iSymO(:), iVirIdx(:)
! CMOU(nUT,nOrbT): MOs in the union basis; EOrb(nOrbT): orbital energies
real(kind=wp), allocatable :: CMOU(:,:), EOrb(:)
! Occ(m): column m is internal
logical(kind=iwp), allocatable :: Occ(:)

public :: CMOU, EOrb, F12_Get_MOs, F12_MOs_Free, iActFlag, iOccIdx, iSymO, iVirIdx, nAct, nActT, nDocc, nOcc, nOccT, nOrb, nOrbT, &
          Occ

contains

! read the reference orbitals from the RunFile into the module data above
subroutine F12_Get_MOs()

  ! Orbital spaces: SCF reference: occupied = nIsh; RASSCF/CASSCF reference
  ! (nAsh on the RunFile and Relax Method CASSCF/RASSCF): internal =
  ! frozen + inactive + active, nDocc = frozen + inactive. "Occupied"
  ! (iOccIdx, Occ, nOcc) always means internal.
  integer(kind=iwp) :: i, iB, iC, iE, iO, iV, j, n, nBB, nnB, nTmp(0:7)
  logical(kind=iwp) :: Found, MCRef
  character(len=8) :: Method
  real(kind=wp), allocatable :: C(:), E(:)

  call F12_MOs_Free()
  call Get_cArray('Relax Method',Method,8)
  call qpg_iArray('nAsh',Found,n)
  MCRef = Found .and. ((Method(1:6) == 'CASSCF') .or. (Method(1:6) == 'RASSCF'))
  nAct(:) = 0
  nDocc(:) = 0
  if (MCRef) then
    call Get_iArray('nIsh',nDocc,nIrr)
    call Get_iArray('nAsh',nAct,nIrr)
    call qpg_iArray('nFro',Found,n)
    if (Found) then
      call Get_iArray('nFro',nTmp,nIrr)
      nDocc(0:nIrr-1) = nDocc(0:nIrr-1)+nTmp(0:nIrr-1)
    end if
  else
    call Get_iArray('nIsh',nDocc,nIrr)
  end if
  nOcc(0:nIrr-1) = nDocc(0:nIrr-1)+nAct(0:nIrr-1)
  call qpg_iArray('nOrb',Found,n)
  if (Found .and. (.not. MCRef)) then
    call Get_iArray('nOrb',nOrb,nIrr)
  else
    nOrb(0:nIrr-1) = nB(0:nIrr-1)
    call qpg_iArray('nDel',Found,n)
    if (Found) then
      call Get_iArray('nDel',nTmp,nIrr)
      nOrb(0:nIrr-1) = nB(0:nIrr-1)-nTmp(0:nIrr-1)
    end if
  end if
  nOrbT = sum(nOrb(0:nIrr-1))
  nOccT = sum(nOcc(0:nIrr-1))
  nActT = sum(nAct(0:nIrr-1))
  nBB = sum(nB(0:nIrr-1)**2)
  nnB = sum(nB(0:nIrr-1))
  call mma_allocate(C,nBB,label='CMO')
  call mma_allocate(E,nnB,label='EOrbIn')
  call Get_dArray('Last orbitals',C,nBB)
  E(:) = Zero
  if (MCRef) then
    call qpg_dArray('RASSCF OrbE',Found,n)
    if (Found) call Get_dArray('RASSCF OrbE',E,nnB)
  else
    call Get_dArray('OrbE',E,nnB)
  end if

  call mma_allocate(CMOU,nUT,nOrbT,label='CMOU')
  call mma_allocate(EOrb,nOrbT,label='EOrb')
  call mma_allocate(iSymO,nOrbT,label='iSymO')
  call mma_allocate(Occ,nOrbT,label='Occ')
  call mma_allocate(iOccIdx,max(nOccT,1),label='iOccIdx')
  call mma_allocate(iVirIdx,max(nOrbT-nOccT,1),label='iVirIdx')
  call mma_allocate(iActFlag,max(nOccT,1),label='iActFlag')
  CMOU(:,:) = Zero
  iC = 0      ! offset in C
  iE = 0      ! offset in E
  iO = 0      ! running orbital index
  iV = 0
  i = 0
  do j=0,nIrr-1
    do iB=1,nOrb(j)
      iO = iO+1
      CMOU(iOffU(j)+1:iOffU(j)+nB(j),iO) = C(iC+(iB-1)*nB(j)+1:iC+iB*nB(j))
      EOrb(iO) = E(iE+iB)
      iSymO(iO) = j
      Occ(iO) = iB <= nOcc(j)
      if (Occ(iO)) then
        i = i+1
        iOccIdx(i) = iO
        iActFlag(i) = merge(1,0,iB > nDocc(j))
      else
        iV = iV+1
        iVirIdx(iV) = iO
      end if
    end do
    iC = iC+nB(j)**2
    iE = iE+nB(j)
  end do
  call mma_deallocate(C)
  call mma_deallocate(E)

end subroutine F12_Get_MOs

! release the orbital data
subroutine F12_MOs_Free()
  if (allocated(CMOU)) call mma_deallocate(CMOU)
  if (allocated(EOrb)) call mma_deallocate(EOrb)
  if (allocated(iSymO)) call mma_deallocate(iSymO)
  if (allocated(Occ)) call mma_deallocate(Occ)
  if (allocated(iOccIdx)) call mma_deallocate(iOccIdx)
  if (allocated(iVirIdx)) call mma_deallocate(iVirIdx)
  if (allocated(iActFlag)) call mma_deallocate(iActFlag)
end subroutine F12_MOs_Free

end module F12_MOs
