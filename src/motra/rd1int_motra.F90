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
! Copyright (C) 1991, Markus P. Fuelscher                              *
!***********************************************************************

subroutine Rd1Int_Motra()
!***********************************************************************
!                                                                      *
! Objective: Read the header of the one-electron integral file         *
!            Extract also symmetry and basis set information.          *
!            In addition read the overlap, the nuclear attraction      *
!            and kinetic integrals.                                    *
!                                                                      *
!**** M.P. Fuelscher, University of Lund, Sweden, 1991 *****************

use Index_Functions, only: nTri_Elem
use motra_global, only: BsLbl, Header, HOne, iRFpert, Kine, n2max, nBas, nSym, nTot1, nTot2, Ovlp, PotNuc
use OneDat, only: sNoNuc, sNoOri
use Molcas, only: MxOrb
use BLAS_wrappers, only: daxpy_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: One
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp) :: iComp, iOpt, iRc, iSyLbl, nDim, nTemp
real(kind=wp) :: ERFself
logical(kind=iwp) :: Found
character(len=8) :: OneLbl
real(kind=wp), allocatable :: Temp(:)

!----------------------------------------------------------------------*
! Read one-electron integral file header etc.                          *
!----------------------------------------------------------------------*
call Get_cArray('Seward Title',Header,144)
!----------------------------------------------------------------------*
! Read no.of symm. species                                             *
!----------------------------------------------------------------------*
call Get_iScalar('nSym',nSym)
!----------------------------------------------------------------------*
! Read symm. oper per symm. species                                    *
!----------------------------------------------------------------------*
!call Get_iArray('Symmetry operations',iOper,nSym)
!----------------------------------------------------------------------*
! Read no. of basis functions per symm. species                        *
!----------------------------------------------------------------------*
call Get_iArray('nBas',nBas,nSym)
!----------------------------------------------------------------------*
! Read no. of basis functions per symm. species                        *
!----------------------------------------------------------------------*
nDim = sum(nBas(1:nSym))
call mma_allocate(BsLbl,mxOrb,label='BsLbl') ! allocate much more than needed, it will be assumed by other programs
call Get_cArray('Unique Basis Names',BsLbl,len(BsLbl,kind=iwp)*nDim)
BsLbl(nDim+1:) = ''
!----------------------------------------------------------------------*
! Read no. of unique atoms in the system                               *
!----------------------------------------------------------------------*
!call Get_iScalar('Unique atoms',nAtoms)
!----------------------------------------------------------------------*
! Read atom labels                                                     *
!----------------------------------------------------------------------*
!call Get_cArray('Unique Atom Names',AtLbl,LenIn*nAtoms)
!----------------------------------------------------------------------*
! Read coordinates of atoms                                            *
!----------------------------------------------------------------------*
!call Get_dArray('Unique Coordinates',Coor,3*nAtoms)
!----------------------------------------------------------------------*
! Read nuclear repulsion energy                                        *
!----------------------------------------------------------------------*
!call Get_PotNuc(PotNuc)
call Get_dScalar('PotNuc',PotNuc)
!----------------------------------------------------------------------*
! Allocate memory for one-electron integrals                           *
!----------------------------------------------------------------------*
nTot1 = sum(nTri_Elem(nBas(1:nSym)))
nTot2 = sum(nBas(1:nSym)**2)
n2max = maxval(nBas(1:nSym)**2)

call mma_allocate(Ovlp,nTot1+4,label='Ovlp')
call mma_allocate(Kine,nTot1+4,label='Kine')
call mma_allocate(HOne,nTot1+4,label='HOne')
!----------------------------------------------------------------------*
! Read overlap integrals                                               *
!----------------------------------------------------------------------*
iRc = -1
iOpt = ibset(ibset(0,sNoOri),sNoNuc)
iComp = 1
iSyLbl = 1
OneLbl = 'Mltpl  0'
call RdOne(iRc,iOpt,OneLbl,iComp,Ovlp,iSyLbl)

if (iRc /= 0) call Error()
!----------------------------------------------------------------------*
! Read core Hamiltonian                                                *
!----------------------------------------------------------------------*
iRc = -1
iOpt = ibset(ibset(0,sNoOri),sNoNuc)
iComp = 1
iSyLbl = 1
OneLbl = 'OneHam'
call RdOne(iRc,iOpt,OneLbl,iComp,HOne,iSyLbl)

if (iRc /= 0) call Error()
!----------------------------------------------------------------------*
! Read kinetic energy integrals                                        *
!----------------------------------------------------------------------*
iRc = -1
iOpt = ibset(ibset(0,sNoOri),sNoNuc)
iComp = 1
iSyLbl = 1
OneLbl = 'Kinetic'
call RdOne(iRc,iOpt,OneLbl,iComp,Kine,iSyLbl)

if (iRc /= 0) call Error()
!----------------------------------------------------------------------*
! If this is a perturbative reaction field calculation then            *
! modifiy the one-electron Hamiltonian by the reaction field and       *
! the nuclear attraction by the cavity self-energy                     *
!----------------------------------------------------------------------*
if (iRFpert /= 0) then
  nTemp = sum(nTri_Elem(nBas(1:nSym)))
  call mma_allocate(Temp,nTemp,label='RFFLD')
  call f_Inquire('RUNOLD',Found)
  if (Found) call NameRun('RUNOLD')
  call Get_dScalar('RF Self Energy',ERFself)
  call Get_dArray('Reaction field',Temp,nTemp)
  if (Found) call NameRun('#Pop')
  PotNuc = PotNuc+ERFself
  call Daxpy_(nTemp,One,Temp,1,HOne,1)
  call mma_deallocate(Temp)
end if
!----------------------------------------------------------------------*
! Normal termination                                                   *
!----------------------------------------------------------------------*

contains

subroutine Error()
  write(u6,*) 'Rd1Int: Error reading from ONEINT'
  write(u6,*) 'OneLbl=',OneLbl
  call Abend()
end subroutine Error

end subroutine Rd1Int_Motra
