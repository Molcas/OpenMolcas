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

use UMP2_Global, only: CAlpha, CBeta, DoCholesky, EOrbA, EOrbB, ESCF, nBas, nOccA, nOccB, nOrb, nSym, ReferenceMethod
use stdalloc, only: mma_allocate
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(out) :: ierr
character(len=*), intent(out) :: Message
integer(kind=iwp) :: mult, nb(1), nd(1), nel, nf(1), ns(1), nv(1)
logical(kind=iwp) :: df
character(len=8) :: method

ierr = 1
Message = 'ROMP2 requires C1 high-spin determinant RASSCF with conventional or Cholesky integrals.'
call Get_cArray('Relax Method',method,8)
if ((method(1:6) /= 'CASSCF') .and. (method(1:6) /= 'RASSCF')) return
call DecideOnCholesky(DoCholesky)
call DecideOnDF(df)
if (df) then
  Message = 'ROMP2 RI/DF integrals are unsupported: use Cholesky or conventional integrals.'
  return
end if
call Get_iScalar('nSym',nSym)
if (nSym /= 1) return
call Get_iArray('nBas',nb,1)
call Get_iArray('nIsh',nd,1)
call Get_iArray('nAsh',ns,1)
call Get_iArray('nFro',nf,1)
call Get_iArray('nDel',nv,1)
call Get_iScalar('Multiplicity',mult)
call Get_iScalar('nActel',nel)
! CAS(nOpen,nOpen), maximum spin: exactly one determinant.
! Frozen/deleted RASSCF orbitals are excluded from the determinant reference.
if ((nf(1) /= 0) .or. (nv(1) /= 0)) return
if ((ns(1) < 0) .or. (nd(1) < 0) .or. (nel /= ns(1)) .or. (mult /= ns(1)+1)) return
nBas = nb(1)
nOrb = nBas
nOccA = nd(1)+ns(1)
nOccB = nd(1)
if ((nBas < 1) .or. (nOccA > nBas)) return
call mma_allocate(CAlpha,nBas,nOrb,Label='ROMP2 alpha orbitals')
call mma_allocate(CBeta,nBas,nOrb,Label='ROMP2 beta orbitals')
call mma_allocate(EOrbA,nOrb,Label='ROMP2 alpha energies')
call mma_allocate(EOrbB,nOrb,Label='ROMP2 beta energies')
call Get_dArray('RASSCF orbitals',CAlpha,nBas**2)
CBeta(:,:) = CAlpha(:,:)
call Get_dScalar('Last energy',ESCF)
ReferenceMethod = 'ROHF'
ierr = 0
Message = ''

end subroutine ROMP2_Read
