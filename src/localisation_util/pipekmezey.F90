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
! Copyright (C) Yannick Carissan                                       *
!               Thomas Bondo Pedersen                                  *
!***********************************************************************

!#define _SCR_DEFAULT_
subroutine PipekMezey(Functional,CMO,nBas,nOrb2Loc,nFro,nSym,Converged)
! Author: Y. Carissan [modified by T.B. Pedersen].
!
! Purpose: Pipek-Mezey localisation of occupied orbitals.
!          With IAO charges (ChargeType=3) these are intrinsic bond
!          orbitals; with LocVVO the virtual orbitals are first rotated
!          into valence virtual orbitals, of which only the valence part
!          is localised (localized intrinsic valence virtual orbitals).
!          With LocVVHV, the remaining (hard) virtuals are in addition
!          replaced by local orthonormal hard virtuals (VV-HV scheme).

use Index_Functions, only: nTri_Elem
use Localisation_globals, only: BName, ChargeType, Debug, EOrb, IAO_Proj, LocVVHV, LocVVO, nAtoms, nBas_per_Atom, nBas_Start, &
                                nIAO_per_Atom, nIAO_Start, Ovlp, ScrFac
use OneDat, only: sNoOri
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6
#ifdef _SCR_DEFAULT_
use Localisation_globals, only: OptMeth
use Constants, only: Half
#endif

implicit none
real(kind=wp), intent(out) :: Functional
real(kind=wp), intent(inout) :: CMO(*)
integer(kind=iwp), intent(in) :: nSym, nBas(nSym), nOrb2Loc(nSym), nFro(nSym)
logical(kind=iwp), intent(out) :: Converged
integer(kind=iwp) :: iComp, iOpt, irc, iSyLbl, kOffC, lOaux, nBasT, nFroT, nOrb2LocT, nOrbPM
character(len=8) :: Label
real(kind=wp), allocatable :: FockV(:,:), Oaux(:), PA(:,:,:)
character(len=*), parameter :: SecNam = 'PipekMezey'

! Symmetry is NOT allowed!!
! -------------------------

if (nSym /= 1) call SysAbendMsg(SecNam,'Symmetry not implemented!','Sorry!')

! Initializations.
! ----------------

Functional = -huge(Functional)

nBasT = nBas(1)
nOrb2LocT = nOrb2Loc(1)
nFroT = nFro(1)
kOffC = nBasT*nFroT+1

Converged = .false.

! Read overlap matrix.
! --------------------

lOaux = nTri_Elem(nBasT)+4
call mma_allocate(Ovlp,nBasT,nBasT,label='Ovlp')
call mma_allocate(Oaux,lOaux,label='AuxOvlp')

irc = -1
iOpt = ibset(0,sNoOri)
iComp = 1
iSyLbl = 1
Label = 'Mltpl  0'
call RdOne(irc,iOpt,Label,iComp,Oaux,iSyLbl)
if (irc /= 0) then
  write(u6,*) SecNam,': RdOne returned ',irc
  write(u6,*) 'Label = ',Label,'  iSyLbl = ',iSyLbl
  call SysAbendMsg(SecNam,'I/O error in RdOne',' ')
end if

if (Debug) then
  write(u6,*)
  write(u6,*) ' Triangular overlap matrix at start'
  write(u6,*) ' ----------------------------------'
  call TriPrt('Overlap',' ',Oaux,nBasT)
end if

call Tri2Rec(Oaux,Ovlp,nBasT)
call mma_deallocate(Oaux)

! Allocate and get index arrays for basis functions per atom.
! -----------------------------------------------------------

call mma_allocate(nBas_per_Atom,nAtoms,label='nB_per_Atom')
call mma_allocate(nBas_Start,nAtoms,label='nB_Start')
call BasFun_Atom(nBas_per_Atom,nBas_Start,BName,nBasT,nAtoms,Debug)

! Intrinsic atomic orbitals, built from the occupied reference space
! spanned by the frozen orbitals and the orbitals to localise (IBOs), or
! by the frozen orbitals only (LIVVOs). For LIVVOs, only the valence
! virtual orbitals (the first nOrbPM after the rotation) are localised.
! ----------------------------------------------------------------------

nOrbPM = nOrb2LocT
if (ChargeType == 3) then
  if (LocVVO) then
    call IAO_Setup(CMO,nBasT,nFroT,nAtoms,nBas_per_Atom,nBas_Start,BName)
    if (LocVVHV) then
      ! virtual Fock matrix from the input (pseudo)canonical virtuals
      call mma_allocate(FockV,nBasT,nBasT,label='FockV')
      call Get_FockVir(CMO(kOffC),EOrb(nFroT+1),nBasT,nOrb2LocT,FockV)
    end if
    call Get_VVOs(CMO(kOffC),nBasT,nOrb2LocT,nFroT,nOrbPM)
  else
    call IAO_Setup(CMO,nBasT,nFroT+nOrb2LocT,nAtoms,nBas_per_Atom,nBas_Start,BName)
  end if
end if

if (ScrFac /= Zero) call Scram(CMO(kOffC),nSym,[nBasT],[nOrbPM],ScrFac)
#ifdef _SCR_DEFAULT_
if ((OptMeth == 2) .or. (OptMeth == 4) .or. (OptMeth == 5)) call Scram(CMO(kOffC),nSym,[nBasT],[nOrbPM],Half)
#endif

! Allocate PA array.
! ------------------
call mma_Allocate(PA,nOrbPM,nOrbPM,nAtoms,Label='PA')
PA(:,:,:) = Zero

! Localise orbitals.
! ------------------

! this offset to get to the part of CMO which should be localized.
if (debug) call RecPrt('cMO before localization',' ',cMO,nBasT,norb2locT)
if (nOrbPM > 0) then
  call PipekMezey_Iter(Functional,CMO(kOffC),PA,nBasT,nOrbPM,Converged)
else
  Functional = Zero
  Converged = .true.
end if

! VV-HV: local orthonormal hard virtuals spanning the rest of the virtual space.
if (LocVVHV) then
  call Get_HVs(CMO,nBasT,nFroT,nOrbPM,nOrb2LocT,nAtoms,nBas_per_Atom,nBas_Start,BName,FockV)
  call mma_deallocate(FockV)
end if
if (debug) call RecPrt('cMO after localization',' ',cMO,nBasT,norb2locT)
! De-allocations.
! ---------------

call mma_deallocate(PA)
call mma_deallocate(IAO_Proj,safe='*')
call mma_deallocate(nIAO_per_Atom,safe='*')
call mma_deallocate(nIAO_Start,safe='*')
call mma_deallocate(nBas_per_Atom)
call mma_deallocate(nBas_Start)
call mma_deallocate(Ovlp)

end subroutine PipekMezey
