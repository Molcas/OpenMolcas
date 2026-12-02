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
! Copyright (C) 2026, Arta Safari                                      *
!***********************************************************************

subroutine Get_HVs(CMO,nBas,nOcc,nVVO,nVir,nAtoms,nBas_per_Atom,nBas_Start,BName,FockV)
! Purpose: local orthonormal hard virtual orbitals (HVs) of the VV-HV
!          scheme, J.E. Subotnik, A.D. Dutoi, M. Head-Gordon, JCP 123,
!          114108 (2005), in the variant of Z. Wang, A. Aldossary, T. Shi,
!          Y. Liu, X.S. Li, M. Head-Gordon (local MP2 with a single
!          threshold):
!
!          1. project the non-minimal-basis AOs onto the hard virtual space
!             H (the virtual space minus the valence virtuals), which is
!             spanned on input by columns nOcc+nVVO+1:nOcc+nVir of CMO;
!          2. weighted symmetric orthonormalisation, with weights equal to
!             the inverse spatial spread <r^2>-<r>^2 of each projected AO;
!          3. pseudo-canonicalise the HVs atom by atom (each HV belongs to
!             the atom of its parent AO) with the virtual Fock matrix FockV
!             (AO basis, covariant).
!
!          With ANO-RCC-MB as minimal basis, the number of non-minimal AOs
!          equals the dimension of H (no deleted orbitals).

use Localisation_globals, only: Ovlp
use linalg_mod, only: sym_diagonalize
use Molcas, only: LenIn
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: nBas, nOcc, nVVO, nVir, nAtoms, nBas_per_Atom(nAtoms), nBas_Start(nAtoms)
real(kind=wp), intent(inout) :: CMO(nBas,nBas)
character(len=LenIn+8), intent(in) :: BName(nBas)
real(kind=wp), intent(in) :: FockV(nBas,nBas)
integer(kind=iwp) :: iAt, iBas, iComp, iEnd, irc, k, kOff, nBlk, nHV, nMin, nNonMin
real(kind=wp) :: Orig1(3), Orig2(3), rc(3), rr
logical(kind=iwp) :: DoCanon
integer(kind=iwp), allocatable :: iMin(:), iNonMin(:), nMin_per_Atom(:), nHV_per_Atom(:)
real(kind=wp), allocatable :: Eps(:), FHH(:,:), M(:,:), MX(:,:), R(:,:), Spread(:), V(:,:), X(:,:)
integer(kind=iwp), parameter :: nPass = 2 ! orthonormalisation passes (as for PAOs)
character(len=*), parameter :: SecNam = 'Get_HVs'

nHV = nVir-nVVO
if (nHV < 1) return

! Non-minimal AOs and their atoms.
! --------------------------------

call mma_allocate(iMin,nBas,label='iMin')
call mma_allocate(nMin_per_Atom,nAtoms,label='nMin_per_Atom')
call Get_MinBas(nBas,nAtoms,nBas_per_Atom,nBas_Start,BName,iMin,nMin,nMin_per_Atom)
nNonMin = nBas-nMin
if (nNonMin /= nHV) then
  write(u6,*) SecNam,': number of non-minimal AOs = ',nNonMin,', number of hard virtuals = ',nHV
  call SysAbendMsg(SecNam,'Hard virtuals require all virtual orbitals to be localised','and no deleted orbitals')
end if
call mma_allocate(iNonMin,nNonMin,label='iNonMin')
call mma_allocate(nHV_per_Atom,nAtoms,label='nHV_per_Atom')
k = 0
do iBas=1,nBas
  if (any(iMin(1:nMin) == iBas)) cycle
  k = k+1
  iNonMin(k) = iBas
end do
nHV_per_Atom(:) = nBas_per_Atom(:)-nMin_per_Atom(:)
call mma_deallocate(iMin)
call mma_deallocate(nMin_per_Atom)

! 1. Normalised projections of the non-minimal AOs onto H.
! --------------------------------------------------------

call mma_allocate(R,nBas,nBas,label='R')
call GetRawPAOs(R,CMO,[nBas],[nBas],[nOcc+nVVO],[nHV],1,.true.)
call mma_allocate(X,nBas,nHV,label='XHV')
X(:,:) = R(:,iNonMin(:))
call mma_deallocate(R)

! 2. Spatial spreads and weighted symmetric orthonormalisation.
! -------------------------------------------------------------

call mma_allocate(Spread,nHV,label='Spread')
call mma_allocate(M,nBas,nBas,label='Mltpl')
call mma_allocate(MX,nBas,nHV,label='MX')
call mma_allocate(V,3,nHV,label='rExp')
! <r-O1> from dipole integrals
do iComp=1,3
  call Get_Mltpl('Mltpl  1',iComp,M,Orig1)
  call DGEMM_('N','N',nBas,nHV,nBas,One,M,nBas,X,nBas,Zero,MX,nBas)
  do k=1,nHV
    V(iComp,k) = dot_product(X(:,k),MX(:,k))
  end do
end do
! <|r-O2|^2> from the diagonal quadrupole components xx, yy, zz
Spread(:) = Zero
do iComp=1,6
  if ((iComp /= 1) .and. (iComp /= 4) .and. (iComp /= 6)) cycle
  call Get_Mltpl('Mltpl  2',iComp,M,Orig2)
  call DGEMM_('N','N',nBas,nHV,nBas,One,M,nBas,X,nBas,Zero,MX,nBas)
  do k=1,nHV
    Spread(k) = Spread(k)+dot_product(X(:,k),MX(:,k))
  end do
end do
! spread = <|r-O2|^2> - |<r>-O2|^2
do k=1,nHV
  rc(:) = V(:,k)+Orig1(:)-Orig2(:)
  rr = dot_product(rc,rc)
  Spread(k) = Spread(k)-rr
  if (Spread(k) <= Zero) call SysAbendMsg(SecNam,'Non-positive spread of a projected AO',' ')
  X(:,k) = X(:,k)/Spread(k)
end do
call mma_deallocate(V)
call mma_deallocate(M)
write(u6,'(/,1X,A)') 'Hard virtual orbitals (VV-HV), refs. Subotnik et al. JCP 123, 114108 (2005); Wang et al.'
write(u6,'(1X,A,I6)') 'Number of hard virtuals        :',nHV
write(u6,'(1X,A,2ES12.4)') 'Min./max. spread of projected AOs (bohr^2):',minval(Spread),maxval(Spread)
call mma_deallocate(Spread)

call Ortho_Orb(X,Ovlp,nBas,nHV,nPass,.false.)

! 3. Atom-wise pseudo-canonicalisation.
! -------------------------------------

DoCanon = any(abs(FockV) > 1.0e-12_wp)
if (DoCanon) then
  call mma_allocate(FHH,nHV,nHV,label='FHH')
  call DGEMM_('N','N',nBas,nHV,nBas,One,FockV,nBas,X,nBas,Zero,MX,nBas)
  call DGEMM_('T','N',nHV,nHV,nBas,One,X,nBas,MX,nBas,Zero,FHH,nHV)
  kOff = 0
  do iAt=1,nAtoms
    nBlk = nHV_per_Atom(iAt)
    if (nBlk > 0) then
      iEnd = kOff+nBlk
      call mma_allocate(V,nBlk,nBlk,label='V')
      call mma_allocate(Eps,nBlk,label='Eps')
      call sym_diagonalize(FHH(kOff+1:iEnd,kOff+1:iEnd),V,Eps)
      call DGEMM_('N','N',nBas,nBlk,nBlk,One,X(:,kOff+1:iEnd),nBas,V,nBlk,Zero,MX(:,1:nBlk),nBas)
      X(:,kOff+1:iEnd) = MX(:,1:nBlk)
      call mma_deallocate(Eps)
      call mma_deallocate(V)
    end if
    kOff = kOff+nBlk
  end do
  call mma_deallocate(FHH)
  write(u6,'(1X,A)') 'Hard virtuals pseudo-canonicalised atom by atom.'
else
  write(u6,'(1X,A)') 'WARNING: no virtual orbital energies on input; hard virtuals are not pseudo-canonicalised.'
end if
call mma_deallocate(MX)

CMO(:,nOcc+nVVO+1:nOcc+nVir) = X(:,:)
call mma_deallocate(X)
call mma_deallocate(iNonMin)
call mma_deallocate(nHV_per_Atom)

contains

subroutine Get_Mltpl(Label,iComp,Mat,Orig)
  ! Read component iComp of a multipole operator as a square matrix,
  ! together with the origin of the operator.
  use Index_Functions, only: nTri_Elem
  character(len=8), intent(in) :: Label
  integer(kind=iwp), intent(in) :: iComp
  real(kind=wp), intent(out) :: Mat(nBas,nBas), Orig(3)
  integer(kind=iwp) :: iOpt, iSyLbl, lAux
  real(kind=wp), allocatable :: Aux(:)

  lAux = nTri_Elem(nBas)+4
  call mma_allocate(Aux,lAux,label='MltplAux')
  irc = -1
  iOpt = 0
  iSyLbl = 1
  call RdOne(irc,iOpt,Label,iComp,Aux,iSyLbl)
  if (irc /= 0) then
    write(u6,*) SecNam,': RdOne returned ',irc,' for ',Label,' component ',iComp
    call SysAbendMsg(SecNam,'I/O error in RdOne',' ')
  end if
  Orig(:) = Aux(lAux-3:lAux-1)
  call Tri2Rec(Aux,Mat,nBas)
  call mma_deallocate(Aux)

end subroutine Get_Mltpl

end subroutine Get_HVs

subroutine Get_FockVir(CMOVir,EVir,nBas,nVir,FockV)
! Purpose: covariant AO representation of the Fock operator restricted to
!          the virtual space spanned by the (pseudo)canonical orbitals
!          CMOVir with orbital energies EVir:  FockV = S C e C^T S.

use Localisation_globals, only: Ovlp
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nBas, nVir
real(kind=wp), intent(in) :: CMOVir(nBas,nVir), EVir(nVir)
real(kind=wp), intent(out) :: FockV(nBas,nBas)
integer(kind=iwp) :: k
real(kind=wp), allocatable :: SC(:,:), SCe(:,:)

call mma_allocate(SC,nBas,nVir,label='SC')
call mma_allocate(SCe,nBas,nVir,label='SCe')
call DGEMM_('N','N',nBas,nVir,nBas,One,Ovlp,nBas,CMOVir,nBas,Zero,SC,nBas)
do k=1,nVir
  SCe(:,k) = SC(:,k)*EVir(k)
end do
call DGEMM_('N','T',nBas,nBas,nVir,One,SCe,nBas,SC,nBas,Zero,FockV,nBas)
call mma_deallocate(SCe)
call mma_deallocate(SC)

end subroutine Get_FockVir
