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
! Copyright (C) 2026, Andrew M. Sand                                   *
!***********************************************************************

subroutine molel_write(CMO)

use CI_Lib_Info, only: CI_Lib_Space
use onedat, only: snoori
use rasscf_global, only: lRoots
use Orbital_Spaces, only: nash, nbas, nfro, nish, nsym, ntot, ntot1, ntot2
use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
real(kind=wp), intent(in) :: cmo(ntot2)
integer(kind=iwp) :: comp, counter, i, ibas, isym, j, molet_lu, nActOrb, offset, opt, rc, sylbl, tot_el
character(len=80) :: FMT1
character(len=8) :: label
real(kind=wp), allocatable :: F1_PDFT(:), int1e_ovlp(:), OvMat(:), tmp1(:), tmp3(:), tmp4(:), tmp5(:)
integer(kind=iwp), parameter :: iState = 1
integer(kind=iwp), external :: isFreeUnit

!overlap matrix - AO
rc = -1
opt = ibset(0,sNoOri)
comp = 1
sylbl = 1
label = 'Mltpl  0'

call mma_allocate(int1e_ovlp,ntot1+4,label='int1e_ovlp')
call mma_allocate(OvMat,ntot**2,label='OvMat')
call rdone(rc,opt,label,comp,int1e_ovlp,sylbl)
molet_lu = IsFreeUnit(40)
call molcas_open(molet_lu,'MOLEL')
nActOrb = sum(nAsh(1:nsym))

Tot_El = 2*sum(nfro+nish)+CI_Lib_Space(iState)%nActEl

FMT1 = '(I4,1X,I4,1X,I4,1X,I4,1X,I4)'
write(molet_lu,*) 'Number of states,orbitals,electrons,ActOrb,ActEl'
write(molet_lu,FMT1) lroots,nTot,Tot_El,nActOrb,CI_Lib_Space(iState)%nActEl
write(molet_lu,*) 'Overlap Matrix (AO)'

FMT1 = '(I4,1X,I4,1X,F20.14)'
counter = 0
offset = 0
do isym=1,nsym
  iBas = nBas(iSym)
  do i=1,iBas
    do j=1,i
      write(molet_lu,FMT1) i+offset,j+offset,int1e_ovlp(1+counter)
      OvMat(1+(i+offset-1)*ntot+(j+offset-1)) = int1e_ovlp(1+counter)
      OvMat(1+(j+offset-1)*ntot+(i+offset-1)) = int1e_ovlp(1+counter)
      counter = counter+1
    end do
  end do
  offset = offset+iBas
end do
call mma_deallocate(int1e_ovlp)

write(molet_lu,*) 'Molecular orbital coefficients'
counter = 0
offset = 0
do isym=1,nsym
  iBas = nBas(iSym)
  do i=1,iBas
    do j=1,iBas
      write(molet_lu,FMT1) i+offset,j+offset,CMO(1+counter)
      counter = counter+1
    end do
  end do
  offset = offset+iBas
end do

!Read this in, but it is in MO - convert to AO
!call mma_allocate(F1_PDFT,NTOT1,Label='F1p')
!call get_darray('F1_PDFT',FMO1t,ntot1)
write(molet_lu,*) 'Effective Hamiltonian(s) (AO)'

!S * C * F_mo * C^T * S
call mma_allocate(F1_PDFT,NTOT1,Label='F1p')
call mma_allocate(tmp1,ntot**2,Label='tmp1')
call mma_allocate(tmp3,ntot**2,Label='tmp3')
call mma_allocate(tmp4,ntot**2,Label='tmp4')
call mma_allocate(tmp5,ntot**2,Label='tmp5')

call DGEMM_('N','N',ntot,ntot,ntot,One,OvMat,ntot,CMO,ntot,Zero,tmp1,ntot)

call get_darray('F1_PDFT',F1_PDFT,ntot1)

call Square(F1_PDFT,tmp3,1,ntot,ntot)

call DGEMM_('N','N',ntot,ntot,ntot,One,Tmp1,ntot,Tmp3,ntot,Zero,Tmp4,ntot)
call DGEMM_('N','T',ntot,ntot,ntot,One,Tmp4,ntot,Tmp1,ntot,Zero,Tmp5,ntot)

counter = 1
do i=1,ntot
  do j=1,ntot
    write(molet_lu,FMT1) i,j,tmp5(counter)
    counter = counter+1
  end do
end do

close(molet_lu)

call mma_deallocate(OvMat)
call mma_deallocate(tmp1)
call mma_deallocate(tmp3)
call mma_deallocate(tmp4)
call mma_deallocate(tmp5)
call mma_deallocate(F1_PDFT)

end subroutine molel_write
