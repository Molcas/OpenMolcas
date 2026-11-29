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
! Copyright (C) 2026, Okan Koeksal                                     *
!***********************************************************************

subroutine ROMP2_Read(ierr,Message)

use MBPT2_Global, only: MBPT2_All_Finite
use UMP2_Global, only: CAlpha, CBeta, DoCholesky, EOrbA, EOrbB, ESCF, nBas, nOccA, nOccB, nOrb, nSym, ReferenceMethod
use Para_Info, only: Is_Real_Par, nProcs
use stdalloc, only: mma_allocate
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(out) :: ierr
character(len=*), intent(out) :: Message
integer(kind=iwp) :: l, MPIFlag, mult, nb(1), nd(1), nel, nf(1), ns(1), nv(1)
logical(kind=iwp) :: df, found
character(len=8) :: method

ierr = 1
Message = 'ROMP2 requires C1 high-spin determinant RASSCF with conventional or Cholesky integrals.'
call Get_cArray('Relax Method',method,8)
MPIFlag = 0
if ((method(1:6) /= 'CASSCF') .and. (method(1:6) /= 'RASSCF')) MPIFlag = 1
if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
if (MPIFlag /= 0) return
call DecideOnCholesky(DoCholesky)
call DecideOnDF(df)
MPIFlag = 0
if (df) MPIFlag = 1
if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
if (MPIFlag /= 0) then
  Message = 'ROMP2 RI/DF integrals are unsupported: use Cholesky or conventional integrals.'
  return
end if
call Get_iScalar('nSym',nSym)
MPIFlag = 0
if (nSym /= 1) MPIFlag = 1
if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
if (MPIFlag /= 0) return
call Get_iArray('nBas',nb,1)
call Get_iArray('nIsh',nd,1)
call Get_iArray('nAsh',ns,1)
call Get_iArray('nFro',nf,1)
call Get_iArray('nDel',nv,1)
call Get_iScalar('Multiplicity',mult)
call Get_iScalar('nActel',nel)
! CAS(nOpen,nOpen), maximum spin: exactly one determinant.
! Frozen/deleted RASSCF orbitals are excluded from the determinant reference.
MPIFlag = 0
if ((nf(1) /= 0) .or. (nv(1) /= 0)) MPIFlag = 1
if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
if (MPIFlag /= 0) return
MPIFlag = 0
if ((ns(1) < 0) .or. (nd(1) < 0) .or. (nel /= ns(1)) .or. (mult /= ns(1)+1)) MPIFlag = 1
if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
if (MPIFlag /= 0) return
nBas = nb(1)
nOrb = nBas
nOccA = nd(1)+ns(1)
nOccB = nd(1)
MPIFlag = 0
if ((nBas < 1) .or. (nOccA > nBas)) MPIFlag = 1
if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
if (MPIFlag /= 0) return
MPIFlag = 0
if (nBas > huge(l)/nBas) MPIFlag = 1
if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
if (MPIFlag /= 0) return
call qpg_dArray('RASSCF orbitals',found,l)
MPIFlag = 0
if (.not. found) MPIFlag = 1
if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
if (MPIFlag /= 0) return
MPIFlag = 0
if (l /= nBas*nBas) MPIFlag = 1
if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
if (MPIFlag /= 0) return
call mma_allocate(CAlpha,nBas,nOrb,label='ROMP2 alpha orbitals')
call mma_allocate(CBeta,nBas,nOrb,label='ROMP2 beta orbitals')
call mma_allocate(EOrbA,nOrb,label='ROMP2 alpha energies')
call mma_allocate(EOrbB,nOrb,label='ROMP2 beta energies')
call Get_dArray('RASSCF orbitals',CAlpha,nBas*nBas)
CBeta(:,:) = CAlpha(:,:)
call Get_dScalar('Last energy',ESCF)
MPIFlag = 0
if ((.not. MBPT2_All_Finite(CAlpha)) .or. (.not. MBPT2_All_Finite(ESCF))) MPIFlag = 1
if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
if (MPIFlag /= 0) return
ReferenceMethod = 'ROHF'
ierr = 0
Message = ''

end subroutine ROMP2_Read
