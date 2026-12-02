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

subroutine IAO_Setup(CMO,nBas,nOcc,nAtoms,nBas_per_Atom,nBas_Start,BName)
! Purpose: construct the intrinsic atomic orbitals (IAOs) of
!          G. Knizia, J. Chem. Theory Comput. 9, 4834 (2013)
!          and store the projection matrix
!             IAO_Proj = A^T S   (nIAO x nBas),
!          where A holds the symmetrically orthonormalised IAOs in the AO
!          basis, such that IAO_Proj*C gives the expansion coefficients
!          of the orbitals C in the orthonormal IAO basis.
!
!          The reference minimal basis is ANO-RCC-MB. It is not computed
!          separately: for ANO-type basis sets the minimal basis consists
!          of the leading contracted functions of each shell of the main
!          basis, i.e. the minimal basis is a subset of the main basis
!          (B2 is a subset of B1 in the notation of Knizia). Then
!          S12 = S(:,min), S2 = S(min,min), and P12 = S^-1 S12 is
!          simply the embedding of the minimal functions into the main basis.
!
!          The occupied reference space is spanned by the first nOcc
!          columns of CMO (frozen + orbitals to localise for IBOs, only the
!          frozen orbitals for LIVVOs).
!
! Note:    symmetry is not supported (nSym = 1 assumed by the caller).

use Localisation_globals, only: IAO_Proj, nIAO_per_Atom, nIAO_Start, Occ, Ovlp
use Molcas, only: LenIn
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two, Half
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: nBas, nOcc, nAtoms, nBas_per_Atom(nAtoms), nBas_Start(nAtoms)
real(kind=wp), intent(in) :: CMO(nBas,nOcc)
character(len=LenIn+8), intent(in) :: BName(nBas)
integer(kind=iwp) :: i, iAt, info, j, nMin
real(kind=wp) :: Dev, DevMax, Pop, Q
integer(kind=iwp), allocatable :: iMin(:)
real(kind=wp), allocatable :: A(:,:), Ct(:,:), Mat(:,:), Occ_Pop(:), SC(:,:), SMin(:,:), Tmp(:,:), Y1(:,:), Y2(:,:)
integer(kind=iwp), parameter :: nPass = 2 ! orthonormalisation passes (as for PAOs)
character(len=*), parameter :: SecNam = 'IAO_Setup'

! Select the minimal-basis functions (ANO-RCC-MB) from the main basis.
! --------------------------------------------------------------------

call mma_allocate(iMin,nBas,label='iMin')
call mma_allocate(nIAO_per_Atom,nAtoms,label='nIAO_per_Atom')
call mma_allocate(nIAO_Start,nAtoms,label='nIAO_Start')
call Get_MinBas(nBas,nAtoms,nBas_per_Atom,nBas_Start,BName,iMin,nMin,nIAO_per_Atom)
nIAO_Start(1) = 1
do iAt=2,nAtoms
  nIAO_Start(iAt) = nIAO_Start(iAt-1)+nIAO_per_Atom(iAt-1)
end do

write(u6,'(/,1X,A)') 'Intrinsic atomic orbitals (IAOs), ref. G. Knizia, JCTC 9, 4834 (2013)'
write(u6,'(1X,A)') 'Reference minimal basis: ANO-RCC-MB (leading contractions of the ANO basis)'
write(u6,'(1X,A,I6)') 'Number of IAOs                 :',nMin
write(u6,'(1X,A,I6)') 'Occupied reference orbitals    :',nOcc
if (nOcc > nMin) call SysAbendMsg(SecNam,'More occupied reference orbitals than IAOs',' ')

! Overlap blocks: SMin = S(:,min), S2 = S(min,min).
! -------------------------------------------------

call mma_allocate(SMin,nBas,nMin,label='SMin')
do j=1,nMin
  SMin(:,j) = Ovlp(:,iMin(j))
end do

! Ct_min = S2^-1 S21 C   (nMin x nOcc), by Cholesky solve
call mma_allocate(Mat,nMin,nMin,label='S2')
do j=1,nMin
  Mat(:,j) = SMin(iMin(1:nMin),j)
end do
call mma_allocate(Y1,nMin,nOcc,label='CtMin')
call DGEMM_('T','N',nMin,nOcc,nBas,One,SMin,nBas,CMO,nBas,Zero,Y1,nMin)
call dposv_('U',nMin,nOcc,Mat,nMin,Y1,nMin,info)
if (info /= 0) call SysAbendMsg(SecNam,'Minimal-basis overlap matrix is not positive definite',' ')
call mma_deallocate(Mat)

! Ct = P12 Ct_min (embedding into the main basis), then Lowdin
! orthonormalise: Ct <- Ct (Ct^T S Ct)^-1/2.
call mma_allocate(Ct,nBas,nOcc,label='Ct')
Ct(:,:) = Zero
do j=1,nMin
  Ct(iMin(j),:) = Y1(j,:)
end do
call mma_deallocate(Y1)
call Ortho_Orb(Ct,Ovlp,nBas,nOcc,nPass,.false.)

! A = P12 + 2 C C^T S Ct Ct^T S P12 - C C^T S P12 - Ct Ct^T S P12
!   = P12 + C (2 (C^T S Ct) Y2 - Y1) - Ct Y2,
! with Y1 = C^T S P12 = C^T SMin and Y2 = Ct^T SMin.
call mma_allocate(Y1,nOcc,nMin,label='Y1')
call mma_allocate(Y2,nOcc,nMin,label='Y2')
call DGEMM_('T','N',nOcc,nMin,nBas,One,CMO,nBas,SMin,nBas,Zero,Y1,nOcc)
call DGEMM_('T','N',nOcc,nMin,nBas,One,Ct,nBas,SMin,nBas,Zero,Y2,nOcc)
call mma_allocate(SC,nBas,nOcc,label='SC')
call DGEMM_('N','N',nBas,nOcc,nBas,One,Ovlp,nBas,Ct,nBas,Zero,SC,nBas)
call mma_allocate(Mat,nOcc,nOcc,label='CSCt')
call DGEMM_('T','N',nOcc,nOcc,nBas,One,CMO,nBas,SC,nBas,Zero,Mat,nOcc)
call mma_deallocate(SC)
call DGEMM_('N','N',nOcc,nMin,nOcc,Two,Mat,nOcc,Y2,nOcc,-One,Y1,nOcc)
call mma_deallocate(Mat)
call mma_allocate(A,nBas,nMin,label='IAO')
A(:,:) = Zero
do j=1,nMin
  A(iMin(j),j) = One
end do
call DGEMM_('N','N',nBas,nMin,nOcc,One,CMO,nBas,Y1,nOcc,One,A,nBas)
call DGEMM_('N','N',nBas,nMin,nOcc,-One,Ct,nBas,Y2,nOcc,One,A,nBas)
call mma_deallocate(Y1)
call mma_deallocate(Y2)
call mma_deallocate(Ct)
call mma_deallocate(SMin)

! Symmetric orthonormalisation of the IAOs.
call Ortho_Orb(A,Ovlp,nBas,nMin,nPass,.false.)

! Projector onto orthonormal IAOs: IAO_Proj = A^T S.
call mma_allocate(IAO_Proj,nMin,nBas,label='IAO_Proj')
call DGEMM_('T','N',nMin,nBas,nBas,One,A,nBas,Ovlp,nBas,Zero,IAO_Proj,nMin)
call mma_deallocate(A)

! Check that the occupied reference orbitals are spanned by the IAOs and
! compute IAO partial charges from the occupied reference orbitals.
! ----------------------------------------------------------------------

call mma_allocate(Tmp,nMin,nOcc,label='IAOxC')
call DGEMM_('N','N',nMin,nOcc,nBas,One,IAO_Proj,nMin,CMO,nBas,Zero,Tmp,nMin)
DevMax = Zero
do i=1,nOcc
  Dev = abs(One-dot_product(Tmp(:,i),Tmp(:,i)))
  DevMax = max(DevMax,Dev)
end do
write(u6,'(1X,A,ES12.4)') 'Max. deviation of |P_IAO C|^2 from 1 (occupied reference orbitals):',DevMax
if (DevMax > 1.0e-6_wp) then
  write(u6,'(1X,A)') 'WARNING: the occupied reference orbitals are not fully spanned by the IAOs.'
end if

call mma_allocate(Occ_Pop,nOcc,label='Occ_Pop')
Occ_Pop(:) = Occ(1:nOcc)
if (sum(Occ_Pop) > Half) then
  write(u6,'(/,1X,A)') 'IAO populations of the occupied reference orbitals (weighted with occupation numbers)'
  write(u6,'(1X,A)') '  Atom        nIAO      Population'
  Q = Zero
  do iAt=1,nAtoms
    Pop = Zero
    do i=1,nOcc
      do j=nIAO_Start(iAt),nIAO_Start(iAt)+nIAO_per_Atom(iAt)-1
        Pop = Pop+Occ_Pop(i)*Tmp(j,i)**2
      end do
    end do
    Q = Q+Pop
    if (nBas_per_Atom(iAt) > 0) write(u6,'(3X,A,1X,I6,F16.6)') BName(nBas_Start(iAt))(1:LenIn),nIAO_per_Atom(iAt),Pop
  end do
  write(u6,'(3X,A,7X,F16.6,/)') 'Total ',Q
end if
call mma_deallocate(Occ_Pop)
call mma_deallocate(Tmp)
call mma_deallocate(iMin)

end subroutine IAO_Setup

subroutine Get_MinBas(nBas,nAtoms,nBas_per_Atom,nBas_Start,BName,iMin,nMin,nMin_per_Atom)
! Purpose: find the basis functions of the main basis that make up the
!          ANO-RCC-MB minimal basis, i.e. the leading nMB(l) contracted
!          functions of each shell l of each atom (ANO-type basis sets).
!          iMin(1:nMin) are their indices (in increasing order) and
!          nMin_per_Atom the number of them on each atom.

use Molcas, only: LenIn
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: nBas, nAtoms, nBas_per_Atom(nAtoms), nBas_Start(nAtoms)
character(len=LenIn+8), intent(in) :: BName(nBas)
integer(kind=iwp), intent(out) :: iMin(nBas), nMin, nMin_per_Atom(nAtoms)
integer(kind=iwp) :: iAt, iBas, iCntrc, iNuc, iStat, l, m, nMB(0:3), nNuc
logical(kind=iwp) :: Found
character(len=LenIn) :: Lbl
real(kind=wp), allocatable :: ZNuc(:)
character(len=LenIn), allocatable :: AtLbl(:)
character(len=*), parameter :: SecNam = 'Get_MinBas'

! Nuclear charges (atomic numbers) and labels of the atoms.
! ---------------------------------------------------------

call Get_iScalar('Unique atoms',nNuc)
call mma_allocate(ZNuc,nNuc,label='ZNuc')
call mma_allocate(AtLbl,nNuc,label='AtLbl')
call Get_dArray('Nuclear charge',ZNuc,nNuc)
call Get_cArray('Unique Atom Names',AtLbl,LenIn*nNuc)

! Select the minimal-basis functions.
! -----------------------------------

nMin = 0
do iAt=1,nAtoms
  nMin_per_Atom(iAt) = 0
  if (nBas_per_Atom(iAt) < 1) cycle
  Lbl = BName(nBas_Start(iAt))(1:LenIn)
  Found = .false.
  do iNuc=1,nNuc
    if (AtLbl(iNuc) == Lbl) then
      Found = .true.
      exit
    end if
  end do
  if (.not. Found) call SysAbendMsg(SecNam,'Atom label not found on runfile:',Lbl)
  call MinBas_ANO(nint(ZNuc(iNuc)),nMB)
  do iBas=nBas_Start(iAt),nBas_Start(iAt)+nBas_per_Atom(iAt)-1
    call Name_to_lm(BName(iBas)(LenIn+1:),l,m)
    if ((l < 0) .or. (l > 3)) cycle ! Cartesian or higher angular momentum
    if (nMB(l) == 0) cycle
    read(BName(iBas)(LenIn+1:LenIn+2),*,iostat=iStat) iCntrc
    if (iStat /= 0) then
      write(u6,*) SecNam,': cannot identify the shell of basis function ',BName(iBas)
      call SysAbendMsg(SecNam,'IAOs require a contracted all-electron ANO-type basis set','(e.g. ANO-RCC)')
    end if
    iCntrc = iCntrc-l
    if (iCntrc <= nMB(l)) then
      nMin = nMin+1
      iMin(nMin) = iBas
      nMin_per_Atom(iAt) = nMin_per_Atom(iAt)+1
    end if
  end do
  if (nMin_per_Atom(iAt) /= nMB(0)+3*nMB(1)+5*nMB(2)+7*nMB(3)) then
    write(u6,*) SecNam,': atom ',Lbl,' Z = ',nint(ZNuc(iNuc))
    write(u6,*) '  minimal basis (s,p,d,f): ',nMB(:)
    write(u6,*) '  functions found        : ',nMin_per_Atom(iAt)
    call SysAbendMsg(SecNam,'Main basis does not contain the minimal basis','(use a spherical ANO-type basis, e.g. ANO-RCC)')
  end if
end do
call mma_deallocate(ZNuc)
call mma_deallocate(AtLbl)

end subroutine Get_MinBas

subroutine MinBas_ANO(iZ,nMB)
! Number of s, p, d, f contracted functions in the ANO-RCC-MB minimal
! basis for nuclear charge iZ (from basis_library/basis.tbl).

use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: iZ
integer(kind=iwp), intent(out) :: nMB(0:3)
character(len=12) :: Txt

nMB(:) = 0
select case (iZ)
  case (:0)
    ! ghost atom / no nucleus: no reference functions
  case (1:2)
    nMB(:) = [1,0,0,0]
  case (3:10)
    nMB(:) = [2,1,0,0]
  case (11:18)
    nMB(:) = [3,2,0,0]
  case (19:20)
    nMB(:) = [4,3,0,0]
  case (21:36)
    nMB(:) = [4,3,1,0]
  case (37:38)
    nMB(:) = [5,4,1,0]
  case (39:54)
    nMB(:) = [5,4,2,0]
  case (55:56)
    nMB(:) = [6,5,2,0]
  case (57:86)
    nMB(:) = [6,5,3,1]
  case (87:88)
    nMB(:) = [7,6,3,1]
  case (89:96)
    nMB(:) = [7,6,4,2]
  case default
    write(Txt,'(A,I4)') 'Z =',iZ
    call SysAbendMsg('MinBas_ANO','No ANO-RCC-MB definition for element',Txt)
end select

end subroutine MinBas_ANO
