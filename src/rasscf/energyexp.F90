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
! Copyright (C) 2026, Khaled Abdulhaq                                  *
!***********************************************************************

module EnergyExp


use rasscf_global, only: EMY, ISTORP, ISTORD, l_casdft, nFint
use Orbital_Spaces, only: NASH, NBAS, NFRO, NISH, NORB, NSYM, NTOT1, NTOT2
use rasscf_files, only: LUINTM
use Definitions, only: wp, iwp, u6
use Constants, only: Zero, One, Half
use Fock_util_global, only: ALGO, DoCholesky
use stdalloc, only: mma_allocate, mma_deallocate
use BLAS_wrappers, only: ddot_, dgemm_
#include "intent.fh"

implicit none
private

real(kind=wp) :: E_AA
logical :: Calculate_Exp_Hamil = .false.
public :: Calculate_Exp_Hamil, RDMs_Energy, E_AA, Calculate_State_Energy

contains

subroutine RDMs_Energy(FINT, P, CMO, FI_ST, D1A)

!*******************************************************************
!   FINT  : input.  Active two-electron integrals in MO basis.     *
!   P     : input.  Active 2RDM in MO basis                        *
!   CMO   : input.                                                 *
!   FI_ST : input.  Inactive fock Matrix in AO basis set           *
!   D1A   : input.  In AO basis set                                *
!*******************************************************************

    implicit none
    real(kind=wp), intent(in) :: P(*), FINT(*), CMO(*), FI_ST(*), D1A(*)
    integer(kind=iwp) :: NO, ISYM, NAO, NUVX, ISTP, JSTF, ipQs, ISTAV(8), ISTSQ(8), NT, NTT, NIO, ipMOs, NQ, NIAIA
    real(kind=wp), allocatable :: Q(:), DA(:)

    E_AA = EMY
    ISTSQ(1) = 0
    ISTAV(1) = 0
    NIAIA = sum((NISH(1:NSYM)+NASH(1:NSYM))**2)
    NQ = max(NIAIA,maxval(NASH(1:NSYM)*NORB(1:NSYM)))
    call mma_allocate(Q,NQ,Label='Q')
    call mma_allocate(DA,nTot1,Label='DA')
    call Fold(nSym,nBas,D1A,DA)
    E_AA = E_AA + dDot_(nTot1,FI_ST,1,DA,1)
    do ISYM=2,nSym
      ISTSQ(ISYM) = ISTSQ(ISYM-1)+NBAS(ISYM-1)**2
      ISTAV(ISYM) = ISTAV(ISYM-1)+NBAS(ISYM-1)*NASH(ISYM-1)
    end do

    do ISYM=1,NSYM
      NO = NORB(ISYM)
      NIO = NISH(ISYM)
      NAO = NASH(ISYM)
      ! If no orbitals in this symmetry block go to next symm
      if (NO /= 0) then
        if (NAO /= 0) then
          ISTP = ISTORP(ISYM)+1
          JSTF = ISTORD(ISYM)+1
          NUVX = (ISTORP(ISYM+1)-ISTORP(ISYM))/NAO
          if ((.not. DoCholesky) .or. (ALGO == 1)) then
            call DGEMM_('N','N',NO,NAO,NUVX,One,FINT(JSTF),NO,P(ISTP),NUVX,Zero,Q,NO)
          else if (ALGO == 2) then
            ipQS = 1+ISTAV(iSym)
            ipMOs = 1+ISTSQ(iSym)+nBas(iSym)*nFro(iSym)
            call DGEMM_('T','N',nOrb(iSym),nAsh(iSym),nBas(iSym),One,CMO(ipMOs),nBas(iSym),Q(ipQS),nBas(iSym),Zero,Q(1),nOrb(iSym))
          else
            write(u6,*) 'FOCK: illegal Cholesky parameter ALGO= ',ALGO
          end if
          do NT=1,NAO
            NTT = (NT-1)*NO+NIO+NT
            E_AA = E_AA + Half*Q(NTT)
          end do
        end if
      end if
    end do
    call mma_deallocate(Q)
    call mma_deallocate(DA)
end subroutine RDMs_Energy

subroutine Calculate_State_Energy(CMO,FI_ST,DMAT,PSMAT)
    real(kind=wp), intent(in) :: CMO(*), FI_ST(*),DMAT(*),PSMAT(*)
    real(kind=wp), allocatable :: D1A(:), STRP(:), PUVX_CO(:)
    integer(kind=iwp) :: DiskPointer
    call mma_allocate(D1A,NTOT2,Label='D1A')
    call Get_D1A_RASSCF(CMO,DMAT,D1A)


    if ((.not. DoCholesky) .or. (ALGO == 1)) then
      if (nFint > 0) then
        DiskPointer = 0
        call mma_allocate(PUVX_CO,nFint,Label='PUVX_CO')
        call DDaFile(LUINTM,2,PUVX_CO,nFint,DiskPointer)
      else
        call mma_allocate(PUVX_CO,1,Label='PUVX_CO')
      end if
    end if

    if (.not. l_casdft) then
      if (ISTORP(NSYM+1) > 0) then
        call mma_allocate(STRP,ISTORP(NSYM+1),Label='STRP')
        call PMAT_RASSCF(PSMAT,STRP)
      else
        call mma_allocate(STRP,1,Label='STRP')
      end if
    else
      if (ISTORP(NSYM+1) > 0) then
        call mma_allocate(STRP,ISTORP(NSYM+1),Label='STRP')
        call DmatDmat(DMAT,STRP)
      else
        call mma_allocate(STRP,1,Label='STRP')
      end if
    end if
    call RDMs_Energy(PUVX_CO,STRP,CMO,FI_ST,D1A)

    call mma_deallocate(D1A)
    call mma_deallocate(STRP)
    call mma_deallocate(PUVX_CO)

end subroutine Calculate_State_Energy

end module EnergyExp
