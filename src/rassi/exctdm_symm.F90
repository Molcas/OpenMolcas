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
! Copyright (C) 2023-2026, Andy Kaiser                                 *
!***********************************************************************

subroutine exctdm_symm(SIJ,TRAD,TDMAB,iRC,CMO1,CMO2,TDMZZ,TRASD,TSDMAB,TSDMZZ,istate,jstate,TDM2,NTDM2)
! As exctdm, for a monomer with symmetry: the densities and orbitals are
! desymmetrised first (exc_desym)
! TRAD refers to the orbitals CMO1 (istate) and CMO2 (jstate). States of different
! JobIphs have different orbitals, they are then biorthonormal (see FINDT)

use Index_Functions, only: nTri_Elem
use Symmetry_Info, only: nIrrep
use Data_structures, only: Allocate_DT, Deallocate_DT, DSBA_Type
use Exc_Desym_Mod, only: exc_desym
use Exc_IO, only: Exc_PutR, ExcCMO, ExcG, ExcM, ExcShell
use Exc_Orb, only: Desym_Occ, Exc_Orb_AO, Exc_Orb_Pair
use frenkel_global_vars, only: doexch, doK, eNucB, labb, nbas_A, nbas_B, nbas_totA, nbas_totAB, nbas_totB, p1ex, VNucB
use RASSI_aux, only: IPGLOB
use Cntrl, only: LSYM1, LSYM2, MLTPLT, NJOB, NSTATE
use rassi_data, only: CHFRACMEM, NASH, NASHT, NBASF, NBSQ, NCMO, NFRO, NISH, NISHT, NSSH, NSSHT, NTDMAB, NTDMZZ
use BLAS_wrappers, only: ddot_, dgemm_, dscal_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two, Half
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: istate, jstate, NTDM2
real(kind=wp), intent(in) :: SIJ, TRAD(NASHT**2), CMO1(NCMO), CMO2(NCMO), TRASD(NASHT**2), TDM2(NTDM2)
real(kind=wp), intent(out) :: TDMAB(NTDMAB), TDMZZ(NTDMZZ)
integer(kind=iwp), intent(out) :: iRC
real(kind=wp), intent(inout) :: TSDMAB(NTDMAB), TSDMZZ(NTDMZZ)
integer(kind=iwp) :: dim, i, integ, ipnb, j, k, m(1), maxi, mini, n(1), NNLTD, run, shift, sym
type(DSBA_Type) :: DLT(1), Salpha(1), Sbeta(1), SDLT(1)
integer(kind=iwp), allocatable :: bas_shift(:), TRtwo(:), TRzr(:)
real(kind=wp), allocatable :: AO(:), CMO1m_(:,:), CMO2m_(:,:), CMO_com(:,:), CMO_f(:), deAO(:,:), deAOinterm(:,:), MOm(:,:), &
                              shell(:), STDMZZ_mtx(:,:), STDMZZ_new(:), STDMZZ_symm_mtx(:,:), TDMZZ_mtx(:,:), TDMZZ_new(:)

sym = 1
! Write number of states in files, since they can differ on monomers
if (IPGLOB >= 3) write(u6,*) 'NSTATE in exctdm_symm',NSTATE

! get the dimensions of the packed lower triangular TDM
NNLTD = nTri_Elem(nbas_totAB(1))
m(1) = nbas_totAB(1)
n(1) = nbas_totAB(1)

!> regular-TDM
call MKTDAB(SIJ,TRAD,TDMAB,iRC)
call MKTDZZ(CMO1,CMO2,TDMAB,TDMZZ,iRC)
call Allocate_DT(DLT(1),nbas_totAB,nbas_totAB,sym,aCase='TRI')

if (doexch) then
  ! for the exchange part we need the spin density
  !> spin-TDM
  call MKTDAB(Zero,TRASD,TSDMAB,iRC)

  !> transform to AO basis
  call MKTDZZ(CMO1,CMO2,TSDMAB,TSDMZZ,iRC)

  ! alpha part of the spin density
  if (MLTPLT(1) == 1) then
    call Allocate_DT(Salpha(1),nbas_totAB,nbas_totAB,sym)
  else
    call Allocate_DT(Salpha(1),nbas_totAB,nbas_totAB,sym)
    call Allocate_DT(Sbeta(1),nbas_totAB,nbas_totAB,sym)
    ! allocate matrix for the spin density difference
    call Allocate_DT(SDLT(1),nbas_totAB,nbas_totAB,sym)
    SDLT(1)%A00(:) = Zero
  end if
end if

! case where MON B of the exciton calculation was calculated first
if (labb) then
  call mma_allocate(TDMZZ_mtx,nbas_totAB(1),nbas_totAB(1))
  call mma_allocate(TDMZZ_new,nbas_totAB(1)*nbas_totAB(1))
  call mma_allocate(AO,nbas_totB(1)*nbas_totB(1))
  call mma_allocate(deAOinterm,nbas_totB(1),nbas_totB(1))
  call mma_allocate(deAO,nbas_totB(1),nbas_totB(1))
  call mma_allocate(CMO1m_,nbas_totB(1),nbas_totB(1))
  call mma_allocate(CMO2m_,nbas_totB(1),nbas_totB(1))
  call mma_allocate(MOm,nbas_totB(1),nbas_totB(1))

  shift = nIrrep+1
  call mma_allocate(bas_shift,shift)
  TDMZZ_mtx(:,:) = Zero
  TDMZZ_new(:) = Zero
  MOm(:,:) = Zero
  AO(:) = Zero
  bas_shift(:) = 0
  do i=2,shift
    bas_shift(i) = bas_shift(i-1)+nbas_B(i-1)
  end do
  maxi = 0
  mini = 0
  do i=1,nIrrep
    maxi = maxi+NSSH(i)
    mini = mini+NFRO(i)+NISH(i)
  end do
  call mma_allocate(TRzr,maxi)
  call mma_allocate(TRtwo,mini)

  ! orbitals of the states istate (CMO1) and jstate (CMO2) in the basis without symmetry
  call Desym_Occ(CMO1,CMO1m_)
  call Desym_Occ(CMO2,CMO2m_)

  ! array with labels of zero rows and columns of TRAD
  run = 0
  do k=1,nIrrep
    do i=1,nbas_B(k)
      if (i > (nbas_B(k)-NSSH(k))) then
        run = run+1
        TRzr(run) = i+bas_shift(k)
      end if
    end do
  end do
  if (IPGLOB >= 3) write(u6,*) 'zeros of TRAD in r&c:',TRzr(:)
  ! array with labels of zero rows and columns except diags of TRAD
  run = 0
  do k=1,nIrrep
    do i=1,nbas_B(k)
      if (i <= NISH(k)) then
        run = run+1
        TRtwo(run) = i+bas_shift(k)
      end if
    end do
  end do
  if (IPGLOB >= 3) write(u6,*) 'twos of TRAD in r&c:',TRtwo(:)

  ! sort TRAD and fill MOm
  run = 0
  do j=1,nbas_totB(1)
    do i=1,nbas_totB(1)
      if ((any(j == TRzr)) .or. (any(i == TRzr))) then
        MOm(j,i) = Zero
      else if ((any(j == TRtwo)) .or. (any(i == TRtwo))) then
        MOm(j,i) = Zero
      else
        run = run+1
        MOm(i,j) = TRAD(run)
      end if
    end do
  end do

  ! inactive orbitals: 2*overlap of the two states, as in MKTDAB
  if (LSYM1 == LSYM2) then
    do i=1,mini
      MOm(TRtwo(i),TRtwo(i)) = Two*SIJ
    end do
  end if

  ! write gamma1 and gamma2
  call Exc_PutR(ExcM,istate,jstate,MOm,nbas_totB(1)*nbas_totB(1))
  if (IPGLOB >= 3) write(u6,*) 'ntdmab in exctdm',NTDMAB
  if (IPGLOB >= 3) write(u6,*) 'ntdm2 in exctdm',NTDM2
  call Exc_PutR(ExcG,istate,jstate,TDM2,NTDM2)

  dim = nbas_totB(1)
  call dgemm_('N','T',dim,dim,dim,One,MOm,dim,CMO2m_,dim,Zero,deAOinterm,dim)

  call dgemm_('N','N',dim,dim,dim,One,CMO1m_,dim,deAOinterm,dim,Zero,deAO,dim)

  ! fill a matrix in combined basis with the TDM of MON B
  ! here, one shifts the entries of row and column of the matrix
  ! by the number of basis functions of MON A
  do i=1,nbas_totB(1)
    do j=1,nbas_totB(1)
      TDMZZ_mtx(i+nbas_totA(1),j+nbas_totA(1)) = deAO(i,j)
    end do
  end do

  ! fill the TDM in common basis in an array
  ! in column-major order
  run = 0
  do i=1,nbas_totAB(1)
    do j=1,nbas_totAB(1)
      run = run+1
      TDMZZ_new(run) = TDMZZ_mtx(i,j)
    end do
  end do
  ! fill DLT (=TDM in common basis in packed, lower triangular storage)
  do i=1,nbas_totAB(1)
    do j=1,i-1
      DLT(1)%A00(max(i,j)*(max(i,j)-3)/2+i+j) = TDMZZ_new(nbas_totAB(1)*(j-1)+i)+TDMZZ_new(nbas_totAB(1)*(i-1)+j)
    end do
    DLT(1)%A00(j*(j-3)/2+2*j) = TDMZZ_new(nbas_totAB(1)*(j-1)+j)
  end do

  ! spin part if KCOUL is requested in excitonic section
  if (doexch) then
    call mma_allocate(STDMZZ_mtx,nbas_totAB(1),nbas_totAB(1))
    call mma_allocate(STDMZZ_symm_mtx,nbas_totAB(1),nbas_totAB(1))
    call mma_allocate(STDMZZ_new,nbas_totAB(1)*nbas_totAB(1))
    STDMZZ_mtx(:,:) = Zero
    STDMZZ_symm_mtx(:,:) = Zero
    STDMZZ_new(:) = Zero

    do i=1,nbas_totB(1)
      do j=1,nbas_totB(1)
        STDMZZ_mtx(i+nbas_totA(1),j+nbas_totA(1)) = deAO(i,j)
      end do
    end do

    ! fill Salpha from matrix, due to the row major data type
    run = 0
    do i=1,nbas_totAB(1)
      do j=1,nbas_totAB(1)
        run = run+1
        Salpha(1)%SB(1)%A1(run) = TDMZZ_mtx(i,j)
      end do
    end do

    if (MLTPLT(1) > 1) then
      ! Salpha(1) becomes TM + SDLT = GAA+GBB+GAA-GBB=2GAA
      run = 0
      do i=1,nbas_totAB(1)
        do j=1,nbas_totAB(1)
          run = run+1
          Salpha(1)%SB(1)%A1(run) = Salpha(1)%SB(1)%A1(run)+SDLT(1)%SB(1)%A1(run)
        end do
      end do
      ! Salpha(1) becomes GAA
      integ = int(nbas_totAB(1)*nbas_totAB(1),kind=iwp)
      call dscal_(integ,Half,Salpha(1)%A00(1),1)
      ! Sbeta(1) becomes GBB
      run = 0
      do i=1,nbas_totAB(1)
        do j=1,nbas_totAB(1)
          run = run+1
          Sbeta(1)%SB(1)%A1(run) = TDMZZ_mtx(i,j)-Salpha(1)%SB(1)%A1(run)
        end do
      end do
    end if

    call mma_deallocate(STDMZZ_new)
    call mma_deallocate(STDMZZ_mtx)
    call mma_deallocate(STDMZZ_symm_mtx)
  end if

  call mma_deallocate(TDMZZ_new)
  call mma_deallocate(TDMZZ_mtx)
  call mma_deallocate(MOm)
  call mma_deallocate(deAO)
  call mma_deallocate(deAOinterm)
  call mma_deallocate(bas_shift)
  call mma_deallocate(TRzr)
  call mma_deallocate(TRtwo)

end if

! case where MON A was calculated first
if (.not. labb) then
  call mma_allocate(TDMZZ_mtx,nbas_totAB(1),nbas_totAB(1))
  call mma_allocate(TDMZZ_new,nbas_totAB(1)*nbas_totAB(1))
  call mma_allocate(AO,nbas_totA(1)*nbas_totA(1))
  call mma_allocate(deAOinterm,nbas_totA(1),nbas_totA(1))
  call mma_allocate(deAO,nbas_totA(1),nbas_totA(1))
  call mma_allocate(CMO1m_,nbas_totA(1),nbas_totA(1))
  call mma_allocate(CMO2m_,nbas_totA(1),nbas_totA(1))
  call mma_allocate(MOm,nbas_totA(1),nbas_totA(1))
  shift = nIrrep+1
  call mma_allocate(bas_shift,shift)
  TDMZZ_mtx(:,:) = Zero
  TDMZZ_new(:) = Zero
  MOm(:,:) = Zero
  bas_shift(:) = 0
  do i=2,shift
    bas_shift(i) = bas_shift(i-1)+nbas_A(i-1)
  end do
  maxi = 0
  mini = 0
  do i=1,nIrrep
    maxi = maxi+NSSH(i)
    mini = mini+NFRO(i)+NISH(i)
  end do
  call mma_allocate(TRzr,maxi)
  call mma_allocate(TRtwo,mini)

  ! orbitals of the states istate (CMO1) and jstate (CMO2) in the basis without symmetry
  call Desym_Occ(CMO1,CMO1m_)
  call Desym_Occ(CMO2,CMO2m_)

  ! array with labels of zero rows and columns of TRAD
  run = 0
  do k=1,nIrrep
    do i=1,nbas_A(k)
      if (i > (nbas_A(k)-NSSH(k))) then
        run = run+1
        TRzr(run) = i+bas_shift(k)
      end if
    end do
  end do
  if (IPGLOB >= 3) write(u6,*) 'zeros of TRAD in r&c:',TRzr(:)

  ! array with labels of zero rows and columns except diags of TRAD
  run = 0
  do k=1,nIrrep
    do i=1,nbas_A(k)
      if (i <= NISH(k)) then
        run = run+1
        TRtwo(run) = i+bas_shift(k)
      end if
    end do
  end do
  if (IPGLOB >= 3) write(u6,*) 'twos of TRAD in r&c:',TRtwo(:)

  run = 0
  do j=1,nbas_totA(1)
    do i=1,nbas_totA(1)
      if ((any(j == TRzr)) .or. (any(i == TRzr))) then
        MOm(j,i) = Zero
      else if ((any(j == TRtwo)) .or. (any(i == TRtwo))) then
        MOm(j,i) = Zero
      else
        run = run+1
        MOm(i,j) = TRAD(run)
      end if
    end do
  end do

  ! inactive orbitals: 2*overlap of the two states, as in MKTDAB
  if (LSYM1 == LSYM2) then
    do i=1,mini
      MOm(TRtwo(i),TRtwo(i)) = Two*SIJ
    end do
  end if

  ! write gamma1 and gamma2
  call Exc_PutR(ExcM,istate,jstate,MOm,nbas_totA(1)*nbas_totA(1))

  if (IPGLOB >= 3) write(u6,*) 'ntdmab in exctdm',NTDMAB
  if (IPGLOB >= 3) write(u6,*) 'ntdm2 in exctdm',NTDM2
  call Exc_PutR(ExcG,istate,jstate,TDM2,NTDM2)

  dim = nbas_totA(1)
  call dgemm_('N','T',dim,dim,dim,One,MOm,dim,CMO2m_,dim,Zero,deAOinterm,dim)

  call dgemm_('N','N',dim,dim,dim,One,CMO1m_,dim,deAOinterm,dim,Zero,deAO,dim)

  do i=1,nbas_totA(1)
    do j=1,nbas_totA(1)
      TDMZZ_mtx(i,j) = deAO(i,j)
    end do
  end do

  ! fill TDM back as array
  run = 0
  do i=1,nbas_totAB(1)
    do j=1,nbas_totAB(1)
      run = run+1
      TDMZZ_new(run) = TDMZZ_mtx(j,i)
    end do
  end do

  ! fill DLT in packed lower triangular storage
  do i=1,nbas_totAB(1)
    do j=1,i-1
      DLT(1)%A00(max(i,j)*(max(i,j)-3)/2+i+j) = TDMZZ_new(nbas_totAB(1)*(j-1)+i)+TDMZZ_new(nbas_totAB(1)*(i-1)+j)
    end do
    DLT(1)%A00(j*(j-3)/2+2*j) = TDMZZ_new(nbas_totAB(1)*(j-1)+j)
  end do

  ! spin part
  if (doexch) then
    call mma_allocate(STDMZZ_mtx,nbas_totAB(1),nbas_totAB(1))
    call mma_allocate(STDMZZ_new,nbas_totAB(1)*nbas_totAB(1))
    call mma_allocate(STDMZZ_symm_mtx,nbas_totAB(1),nbas_totAB(1))
    STDMZZ_mtx(:,:) = Zero
    STDMZZ_symm_mtx(:,:) = Zero
    STDMZZ_new(:) = Zero
    do k=1,nIrrep
      run = 0
      do i=1,nbas_A(k)
        do j=1,nbas_A(k)
          run = run+1
          STDMZZ_mtx(j,i) = AO(run)
        end do
      end do
    end do
    ! fill SDLT (spin density difference)
    if (MLTPLT(1) > 1) then
      run = 0
      do i=1,nbas_totAB(1)
        do j=1,nbas_totAB(1)
          run = run+1
          SDLT(1)%SB(1)%A1(run) = STDMZZ_symm_mtx(i,j)
        end do
      end do
    end if

    ! fill Salpha from matrix, since here the row major data type
    run = 0
    do i=1,nbas_totAB(1)
      do j=1,nbas_totAB(1)
        run = run+1
        Salpha(1)%SB(1)%A1(run) = TDMZZ_mtx(i,j)
      end do
    end do

    if (MLTPLT(1) > 1) then
      ! Salpha(1) becomes TM + SDLT = GAA+GBB+GAA-GBB=2GAA
      run = 0
      do i=1,nbas_totAB(1)
        do j=1,nbas_totAB(1)
          run = run+1
          Salpha(1)%SB(1)%A1(run) = Salpha(1)%SB(1)%A1(run)+SDLT(1)%SB(1)%A1(run)
        end do
      end do
      ! Salpha(1) becomes GAA
      integ = int(nbas_totAB(1)*nbas_totAB(1),kind=iwp)
      call dscal_(integ,Half,Salpha(1)%A00(1),1)
      ! Sbeta(1) becomes GBB
      run = 0
      do i=1,nbas_totAB(1)
        do j=1,nbas_totAB(1)
          run = run+1
          Sbeta(1)%SB(1)%A1(run) = TDMZZ_mtx(i,j)-Salpha(1)%SB(1)%A1(run)
        end do
      end do
    end if
    call mma_deallocate(STDMZZ_new)
    call mma_deallocate(STDMZZ_mtx)
    call mma_deallocate(STDMZZ_symm_mtx)
  end if

  call mma_deallocate(TDMZZ_new)
  call mma_deallocate(TDMZZ_mtx)
  call mma_deallocate(MOm)
  call mma_deallocate(deAO)
  call mma_deallocate(deAOinterm)
  call mma_deallocate(bas_shift)
  call mma_deallocate(TRzr)
  call mma_deallocate(TRtwo)
end if

! for P1EX and KCOUL: the CMOs in the dimer basis (A block first, then B), to read
! them later in exc_cho_trdens and prep_sapt. They are written in column major order
! for the routines used later (cho_x_getvtra)
if ((p1ex .or. doK) .and. ((NJOB > 1) .or. Exc_Orb_AO())) then
  ! several JobIphs: common orbitals of all of them (or the check in the AO basis)
  call Exc_Orb_Pair(istate,jstate,CMO1,CMO2)
else if (p1ex .or. doK) then
  call mma_allocate(CMO_f,NBSQ)
  call rdcmo_cmplt(1,CMO_f)
  call exc_desym(CMO_f,CMO1m_)
  call mma_deallocate(CMO_f)
  call mma_allocate(CMO_com,nbas_totAB(1),nbas_totAB(1))
  CMO_com(:,:) = Zero
  if (labb) then
    CMO_com(nbas_totA(1)+1:,nbas_totA(1)+1:) = CMO1m_(:,:)
  else
    CMO_com(1:nbas_totA(1),1:nbas_totA(1)) = CMO1m_(:,:)
  end if
  CMO_com(:,:) = transpose(CMO_com)
  call Exc_PutR(ExcCMO,0,0,CMO_com,nbas_totAB(1)**2)
  call mma_deallocate(CMO_com)
end if

if (istate == 1) then
  call mma_allocate(shell,2)
  shell(1) = NISHT
  shell(2) = NASHT
  call Exc_PutR(ExcShell,0,0,shell,2)
  call mma_deallocate(shell)
end if

! for SAPT with symmetry; all info about irreps, active spaces and basis
if (IPGLOB >= 3) then
  write(u6,'(6X,A,I2)') 'Nr of irreps:',nIrrep
  write(u6,'(6X,A,I4,4X,8I4)') 'INACTIVE    ',NISHT,(NISH(i),i=1,nIrrep)
  write(u6,'(6X,A,I4,4X,8I4)') 'ACTIVE      ',NASHT,(NASH(i),i=1,nIrrep)
  write(u6,'(6X,A,I4,4X,8I4)') 'SECONDARY   ',NSSHT,(NSSH(i),i=1,nIrrep)
  write(u6,'(6X,A,I4,4X,8I4)') 'BASIS       ',sum(NBASF(1:nIrrep)),(NBASF(i),i=1,nIrrep)
  write(u6,*)
end if

ipnb = nTri_Elem(istate-1)+jstate

! calculate rho-nuc interaction (TDM with core potential)
eNucB(ipnb) = ddot_(NNLTD,DLT(1)%A0,1,VNucB(1),1)
call mma_deallocate(AO)
call mma_deallocate(CMO1m_)
call mma_deallocate(CMO2m_)

! change the RunFile to the one
! from bsse calculation to get the cholesky vectors
call NameRun('AUXRFIL1')
call Cho_X_Init(iRC,CHFRACMEM)
if (iRC /= 0) then
  write(u6,*) ' exctdm_symm: Cho_X_Init failed, rc =',iRC
  call Abend()
end if
call Exc_Cho_TrDens(iRC,DLT(1),istate,jstate,(p1ex .or. doK))
call NameRun('#Pop')    ! switch back to old RUNFILE
call Deallocate_DT(DLT(1))
if (doexch) then
  if (MLTPLT(1) == 1) then
    call Deallocate_DT(Salpha(1))
  else
    call Deallocate_DT(Salpha(1))
    call Deallocate_DT(Sbeta(1))
    call Deallocate_DT(SDLT(1))
  end if
end if

end subroutine exctdm_symm
