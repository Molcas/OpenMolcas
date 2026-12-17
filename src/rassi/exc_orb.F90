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
! Copyright (C) 2026, Andy Kaiser                                      *
!***********************************************************************

module Exc_Orb
! Occupied (inactive and active) orbitals of a monomer whose states come from
! several JobIphs with different orbitals, for the exchange and overlap terms of
! the excitonic couplings (P1EX/KCOUL).
!
! The Cholesky vectors, overlaps and potentials are transformed only once, with
! one set of orbitals per monomer. Therefore the occupied orbitals of all JobIphs
! are collected in one orthonormal set X (item ExcCMO of the monomer file). The
! orbitals of the states i and j of every state pair, to which the transition
! densities refer (biorthonormal after FINDT), are
!   C_i = X*U_i, U_i = X^T*S*C_i
! U_i and U_j are written as item ExcTra; calc_sapt transforms the densities with
! them: D(X) = U_i*D*U_j^T. No approximation is made.
! With one JobIph, none of this is needed and the item ExcTra is not written.
!
! Check of the transformation (MOLCAS_EXC_AOCHECK=YES, also with one JobIph): X are
! the basis functions themselves (X = 1, U_i = C_i). All terms of P1EX/KCOUL are then
! computed with the densities (1- and 2-TDMs) and integrals in the basis of the
! atomic orbitals, and they must not change.

use Index_Functions, only: nTri_Elem
use Symmetry_Info, only: nIrrep
use rassi_data, only: NBASF, NBSQ, NCMO, NOSH
use Exc_IO, only: Exc_PutR, ExcCMO, ExcTra
use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
private

! AOMode: check in the AO basis (MOLCAS_EXC_AOCHECK): -1 not read yet, 0 no, 1 yes
! nCom:   number of common orbitals X
! SX:     S*X (basis functions of the monomer, nCom)
integer(kind=iwp) :: AOMode = -1, nCom = 0
real(kind=wp), allocatable :: SX(:,:)

public :: Desym_Occ, Exc_Orb_AO, Exc_Orb_Free, Exc_Orb_Pair

contains

subroutine Exc_Orb_Pair(istate,jstate,CMO1,CMO2)
! orbitals CMO1 (istate) and CMO2 (jstate) of a state pair in the common orbitals

  integer(kind=iwp), intent(in) :: istate, jstate
  real(kind=wp), intent(in) :: CMO1(NCMO), CMO2(NCMO)
  integer(kind=iwp) :: nB, nOcc
  real(kind=wp), allocatable :: C(:,:), U(:,:,:)

  ! common orbitals of all JobIphs, at the first state pair
  if (.not. allocated(SX)) call Common_Orbitals()

  nB = size(SX,1,kind=iwp)
  nOcc = sum(NOSH(1:nIrrep))
  call mma_allocate(C,nB,nOcc,Label='COcc')
  call mma_allocate(U,nCom,nOcc,2,Label='UOcc')
  call Occ_Orbitals(CMO1,C)
  call dgemm_('T','N',nCom,nOcc,nB,One,SX,nB,C,nB,Zero,U(:,:,1),nCom)
  call Occ_Orbitals(CMO2,C)
  call dgemm_('T','N',nCom,nOcc,nB,One,SX,nB,C,nB,Zero,U(:,:,2),nCom)
  call Exc_PutR(ExcTra,istate,jstate,U,size(U,kind=iwp))
  call mma_deallocate(C)
  call mma_deallocate(U)

end subroutine Exc_Orb_Pair

function Exc_Orb_AO()
! check of the transformation in the basis of the atomic orbitals (MOLCAS_EXC_AOCHECK=YES)

  logical(kind=iwp) :: Exc_Orb_AO
  character(len=16) :: Env

  if (AOMode < 0) then
    call get_environment_variable('MOLCAS_EXC_AOCHECK',Env)
    call UpCase(Env)
    AOMode = 0
    if (Env == 'YES') AOMode = 1
  end if
  Exc_Orb_AO = AOMode == 1

end function Exc_Orb_AO

subroutine Exc_Orb_Free()

  call mma_deallocate(SX,safe='*')
  nCom = 0

end subroutine Exc_Orb_Free

subroutine Desym_Occ(CMO,CMOm)
! inactive and active orbitals CMO (NOSH per irrep) in the basis without symmetry:
! CMOm(:,p) with p = all orbitals, irrep by irrep; the columns of the secondary
! orbitals are zero (they do not contribute to the densities)

  use Exc_Desym_Mod, only: exc_desym

  real(kind=wp), intent(in) :: CMO(NCMO)
  real(kind=wp), intent(out) :: CMOm(:,:)
  integer(kind=iwp) :: iOcc, iSq, iSym, nOcc
  real(kind=wp), allocatable :: CMOsq(:)

  call mma_allocate(CMOsq,NBSQ,Label='CMOsq')
  CMOsq(:) = Zero
  iOcc = 0
  iSq = 0
  do iSym=1,nIrrep
    nOcc = NOSH(iSym)*NBASF(iSym)
    CMOsq(iSq+1:iSq+nOcc) = CMO(iOcc+1:iOcc+nOcc)
    iOcc = iOcc+nOcc
    iSq = iSq+NBASF(iSym)**2
  end do
  call exc_desym(CMOsq,CMOm)
  call mma_deallocate(CMOsq)

end subroutine Desym_Occ

! private routines

subroutine Occ_Orbitals(CMO,C)
! inactive and active orbitals CMO as columns of C, in the basis without symmetry

  real(kind=wp), intent(in) :: CMO(NCMO)
  real(kind=wp), intent(out) :: C(:,:)
  integer(kind=iwp) :: iOcc, iSh, iSym, nB
  real(kind=wp), allocatable :: CMOm(:,:)

  if (nIrrep == 1) then
    C(:,:) = reshape(CMO,shape(C,kind=iwp))
  else
    nB = size(C,1,kind=iwp)
    call mma_allocate(CMOm,nB,nB,Label='CMOm')
    call Desym_Occ(CMO,CMOm)
    iOcc = 0
    iSh = 0
    do iSym=1,nIrrep
      C(:,iOcc+1:iOcc+NOSH(iSym)) = CMOm(:,iSh+1:iSh+NOSH(iSym))
      iOcc = iOcc+NOSH(iSym)
      iSh = iSh+NBASF(iSym)
    end do
    call mma_deallocate(CMOm)
  end if

end subroutine Occ_Orbitals

subroutine Common_Orbitals()
! orthonormal set X of the occupied orbitals of all JobIphs (pivoted Gram-Schmidt
! with the overlap S of the basis functions); X is written as item ExcCMO

  use frenkel_global_vars, only: labb, nbas_totA, nbas_totAB, nbas_totB
  use Cntrl, only: NJOB

  integer(kind=iwp) :: iOff, iPass, iPiv, iPnt, JOB, n, nB, nData, nOcc, nX, nXmax
  real(kind=wp) :: Dev, Diff, VMax
  logical(kind=iwp) :: Found
  real(kind=wp), allocatable :: C(:,:), CMO(:), CMO_com(:,:), CSC(:,:), S(:,:), S_com(:,:), SAO(:), SC(:,:), V(:), X(:,:), XSC(:)
  ! Thr:  orbitals with a smaller remainder are already contained in X
  ! ThrS: largest deviation of C^T*S*C from the unit matrix
  real(kind=wp), parameter :: Thr = 1.0e-8_wp, ThrS = 1.0e-3_wp

  ! basis functions of this monomer in the dimer basis (A first, then B)
  if (labb) then
    iOff = nbas_totA(1)
    nB = nbas_totB(1)
  else
    iOff = 0
    nB = nbas_totA(1)
  end if
  nOcc = sum(NOSH(1:nIrrep))
  nXmax = min(nB,NJOB*nOcc)
  if (Exc_Orb_AO()) nXmax = nB

  ! overlap of the basis functions (SEWARD keyword EXOE, first dimer run)
  n = nTri_Elem(nbas_totAB(1))
  call NameRun('AUXRFIL1')
  call Qpg_dArray('Exciton SAO',Found,nData)
  if ((.not. Found) .or. (nData /= n)) then
    write(u6,*) ' Exc_Orb: Exciton SAO not found on AUXRFIL1.'
    write(u6,*) ' Add the keyword EXOE to SEWARD of both dimer runs (bsse=1 and bsse=2).'
    call Abend()
  end if
  call mma_allocate(SAO,n,Label='SAO')
  call Get_dArray('Exciton SAO',SAO,n)
  call NameRun('#Pop')    ! switch back to old RUNFILE
  call mma_allocate(S_com,nbas_totAB(1),nbas_totAB(1),Label='S_com')
  call square(SAO,S_com,1,nbas_totAB(1),nbas_totAB(1))
  call mma_deallocate(SAO)
  call mma_allocate(S,nB,nB,Label='S')
  S(:,:) = S_com(iOff+1:iOff+nB,iOff+1:iOff+nB)
  call mma_deallocate(S_com)

  call mma_allocate(X,nB,nXmax,Label='X')
  call mma_allocate(CMO,NCMO,Label='CMO')
  call mma_allocate(C,nB,nOcc,Label='C')
  call mma_allocate(SC,nB,nOcc,Label='SC')
  call mma_allocate(CSC,nOcc,nOcc,Label='CSC')
  call mma_allocate(V,nB,Label='V')
  call mma_allocate(XSC,max(nXmax,nOcc),Label='XSC')
  X(:,:) = Zero
  nX = 0
  do JOB=1,NJOB
    call RDCMO_RASSI(JOB,CMO)
    call Occ_Orbitals(CMO,C)

    ! the orbitals must be orthonormal with the overlap of the dimer run, otherwise
    ! the order of the atoms or basis functions is different
    call dgemm_('N','N',nB,nOcc,nB,One,S,nB,C,nB,Zero,SC,nB)
    call dgemm_('T','N',nOcc,nOcc,nB,One,C,nB,SC,nB,Zero,CSC,nOcc)
    do iPnt=1,nOcc
      CSC(iPnt,iPnt) = CSC(iPnt,iPnt)-One
    end do
    Dev = maxval(abs(CSC(:,:)))
    if (Dev > ThrS) then
      write(u6,*) ' Exc_Orb: the orbitals of JobIph',JOB,' are not orthonormal in the basis of the dimer:',Dev
      write(u6,*) ' The geometry or the order of the atoms differs between the monomer and the dimer.'
      call Abend()
    end if

    ! check in the basis of the atomic orbitals: X = 1
    if (Exc_Orb_AO()) cycle

    ! project out the orbitals found so far
    do iPass=1,2
      if (nX > 0) call Project(C,nOcc)
    end do
    ! add the largest remainder until nothing is left
    Diff = -One
    do
      call dgemm_('N','N',nB,nOcc,nB,One,S,nB,C,nB,Zero,SC,nB)
      do iPnt=1,nOcc
        XSC(iPnt) = dot_product(C(:,iPnt),SC(:,iPnt))
      end do
      iPiv = maxloc(XSC(1:nOcc),1)
      VMax = sqrt(max(Zero,XSC(iPiv)))
      if (Diff < Zero) Diff = VMax
      if ((VMax < Thr) .or. (nX == nXmax)) exit
      V(:) = C(:,iPiv)/VMax
      if (nX > 0) call Project(V,1)
      call dgemm_('N','N',nB,1,nB,One,S,nB,V,nB,Zero,SC,nB)
      VMax = sqrt(dot_product(V,SC(:,1)))
      nX = nX+1
      X(:,nX) = V(:)/VMax
      C(:,iPiv) = Zero
      call Project(C,nOcc)
    end do
    ! 0: the orbitals span the same space, 1: an orbital is completely different
    if (JOB > 1) write(u6,'(1X,A,I0,A,F9.6)') 'Exc_Orb: JobIph ',JOB, &
                                              ', largest part of an orbital outside the previous JobIphs: ',Diff
  end do
  nCom = nX
  if (Exc_Orb_AO()) then
    nCom = nB
    do iPnt=1,nB
      X(iPnt,iPnt) = One
    end do
    write(u6,'(1X,A,I0,A)') 'Exc_Orb: check with MOLCAS_EXC_AOCHECK, P1EX/KCOUL in the basis of the ',nB, &
                            ' atomic orbitals of this monomer'
  else
    write(u6,'(1X,A,I0,A,I0,A,I0,A)') 'Exc_Orb: ',NJOB,' JobIphs with ',nOcc,' occupied orbitals each, ',nCom, &
                                      ' common orbitals for P1EX/KCOUL'
  end if

  call mma_allocate(SX,nB,nCom,Label='SX')
  if (Exc_Orb_AO()) then
    ! U_i = C_i: the densities become contravariant AO densities
    SX(:,:) = X(:,1:nCom)
  else
    call dgemm_('N','N',nB,nCom,nB,One,S,nB,X,nB,Zero,SX,nB)
  end if

  ! in the dimer basis, stored row by row (as in exctdm)
  call mma_allocate(CMO_com,nbas_totAB(1),nbas_totAB(1),Label='CMO_com')
  CMO_com(:,:) = Zero
  CMO_com(iOff+1:iOff+nCom,iOff+1:iOff+nB) = transpose(X(:,1:nCom))
  call Exc_PutR(ExcCMO,0,0,CMO_com,nbas_totAB(1)**2)
  call mma_deallocate(CMO_com)

  call mma_deallocate(S)
  call mma_deallocate(X)
  call mma_deallocate(CMO)
  call mma_deallocate(C)
  call mma_deallocate(SC)
  call mma_deallocate(CSC)
  call mma_deallocate(V)
  call mma_deallocate(XSC)

  contains

  subroutine Project(W,nW)
  ! W = W - X*X^T*S*W

    integer(kind=iwp), intent(in) :: nW
    real(kind=wp), intent(inout) :: W(nB,nW)
    real(kind=wp), allocatable :: SW(:,:), T(:,:)

    call mma_allocate(SW,nB,nW,Label='SW')
    call mma_allocate(T,nX,nW,Label='T')
    call dgemm_('N','N',nB,nW,nB,One,S,nB,W,nB,Zero,SW,nB)
    call dgemm_('T','N',nX,nW,nB,One,X,nB,SW,nB,Zero,T,nX)
    call dgemm_('N','N',nB,nW,nX,-One,X,nB,T,nX,One,W,nB)
    call mma_deallocate(SW)
    call mma_deallocate(T)

  end subroutine Project

end subroutine Common_Orbitals

end module Exc_Orb
