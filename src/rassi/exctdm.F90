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
! Copyright (C) 2022-2026, Andy Kaiser                                 *
!***********************************************************************

subroutine exctdm(SIJ,TRAD,TDMAB,iRC,CMO1,CMO2,TDMZZ,TRASD,TSDMAB,TSDMZZ,istate,jstate,TDM2,NTDM2)
! Transition densities of the state pair (istate,jstate) of a monomer without
! symmetry, in the dimer basis: interaction with the nuclei of the other
! monomer, Cholesky intermediates and, for P1EX/KCOUL, the files for calc_sapt

use Index_Functions, only: nTri_Elem
use Symmetry_Info, only: nIrrep
use Basis_Info, only: nBas
use Data_structures, only: Allocate_DT, Deallocate_DT, DSBA_Type
use Exc_IO, only: Exc_PutR, ExcCMO, ExcG, ExcM, ExcShell
use Exc_Orb, only: Exc_Orb_AO, Exc_Orb_Pair
use frenkel_global_vars, only: doexch, doK, eNucB, labb, nbas_totA, nbas_totAB, nbas_totB, p1ex, VNucB
use Cntrl, only: IFSO, MLTPLT, NJOB, NSTATE
use rassi_data, only: CHFRACMEM, NASHT, NBASF, NCMO, NISHT, NTDMAB, NTDMZZ
use BLAS_wrappers, only: ddot_, dscal_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, Half
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: istate, jstate, NTDM2
real(kind=wp), intent(in) :: SIJ, TRAD(NASHT,NASHT), CMO1(NCMO), CMO2(NCMO), TRASD(NASHT,NASHT), TDM2(NTDM2)
real(kind=wp), intent(out) :: TDMAB(NTDMAB), TDMZZ(NTDMZZ)
integer(kind=iwp), intent(out) :: iRC
real(kind=wp), intent(inout) :: TSDMAB(NTDMAB), TSDMZZ(NTDMZZ)
integer(kind=iwp) :: I, icounter, INTEG, IPNB, J, m(1), n(1), nb, nbas_A(1), nbas_B(1), nbas_tot(1), nData, NNLTD, run
logical(kind=iwp) :: Found
type(DSBA_Type) :: DCMO(1), DLT(1), Salpha(1), Sbeta(1), SDLT(1)
real(kind=wp), allocatable :: CMO1_(:), CMO_com(:,:), shell(:), STDMZZ_mtx(:,:), STDMZZ_new(:), TDMZZ_mtx(:,:), TDMZZ_new(:)
#ifdef _DEBUGPRINT_
logical(kind=iwp), parameter :: debug_rassi_code = .true.
#else
logical(kind=iwp), parameter :: debug_rassi_code = .false.
#endif

! Write number of states in files, since they can differ on monomers
if (debug_rassi_code) write(u6,*) 'NSTATE in exctdm',NSTATE

! get number of basis functions for different monomers

if (labb) then
  nbas_B(1) = NBASF(1)
  if (debug_rassi_code) write(u6,*) 'basis functions of mon B',nbas_B
  call NameRun('AUXRFIL1')
  ! dimer runfile without symmetry: nBas has length 1
  call Get_iArray('nBas',nBas,1)
  nbas_tot(1) = nBas(0)
  call NameRun('#Pop')    ! switch back to old RUNFILE
  if (debug_rassi_code) write(u6,*) 'total num of basis functions',nbas_tot
  nbas_A(1) = nbas_tot(1)-nbas_B(1)
  if (debug_rassi_code) write(u6,*) 'basis functions of mon A',nbas_A
  nbas_totAB(1) = nbas_tot(1)
  nbas_totA(1) = nbas_A(1)
  nbas_totB(1) = nbas_B(1)
end if

if (.not. labb) then
  nbas_A(1) = NBASF(1)
  if (debug_rassi_code) write(u6,*) 'basis functions of mon A',nbas_A
  call NameRun('AUXRFIL1')
  ! dimer runfile without symmetry: nBas has length 1
  call Get_iArray('nBas',nBas,1)
  nbas_tot(1) = nBas(0)
  call NameRun('#Pop')    ! switch back to old RUNFILE
  if (debug_rassi_code) write(u6,*) 'total num of basis functions',nbas_tot
  nbas_B(1) = nbas_tot(1)-nbas_A(1)
  if (debug_rassi_code) write(u6,*) 'basis functions of mon B',nbas_B
  nbas_totAB(1) = nbas_tot(1)
  nbas_totA(1) = nbas_A(1)
  nbas_totB(1) = nbas_B(1)
end if
! get the dimensions of the packed lower triangular TDM
NNLTD = nTri_Elem(nbas_tot(1))
m(1) = nbas_tot(1)
n(1) = nbas_tot(1)

!> regular-TDM
call MKTDAB(SIJ,TRAD,TDMAB,iRC)
!> transform to AO basis
call MKTDZZ(CMO1,CMO2,TDMAB,TDMZZ,iRC)
call Allocate_DT(DLT(1),n,m,nIrrep,aCase='TRI')

if (doexch) then
  ! for the exchange part we need the spin density
  !> spin-TDM
  call MKTDAB(Zero,TRASD,TSDMAB,iRC)
  !> transform to AO basis
  call MKTDZZ(CMO1,CMO2,TSDMAB,TSDMZZ,iRC)
  ! alpha part of the spin density
  if ((MLTPLT(1) > 1) .or. IFSO) then
    call Allocate_DT(Salpha(1),nbas_tot,nbas_tot,nIrrep)
    call Allocate_DT(Sbeta(1),nbas_tot,nbas_tot,nIrrep)
    ! allocate matrix for the spin density difference
    call Allocate_DT(SDLT(1),nbas_tot,nbas_tot,nIrrep)
    SDLT(1)%A00(:) = Zero
  else
    call Allocate_DT(Salpha(1),nbas_tot,nbas_tot,nIrrep)
    call Allocate_DT(DCMO(1),nbas_tot,nbas_tot,nIrrep)
  end if
end if

! case where MON B of the exciton calculation was calculated first
if (labb) then
  call mma_allocate(TDMZZ_mtx,nbas_tot(1),nbas_tot(1))
  call mma_allocate(TDMZZ_new,nbas_tot(1)*nbas_tot(1))
  TDMZZ_mtx(:,:) = Zero
  TDMZZ_new(:) = Zero
  ! fill a matrix in combined basis with the TDM of MON B
  ! here, one shifts the entries of row and column of the matrix
  ! by the number of basis functions of MON A
  ! the fast running index is the column, because TDMZZ is filled in
  ! column-major order
  run = 0
  do I=1,nbas_B(1)
    do J=1,nbas_B(1)
      run = run+1
      TDMZZ_mtx(J+nbas_A(1),I+nbas_A(1)) = TDMZZ(run)
    end do
  end do
  ! fill the TDM in common basis in an array
  ! in column-major order
  run = 0
  do I=1,nbas_tot(1)
    do J=1,nbas_tot(1)
      run = run+1
      TDMZZ_new(run) = TDMZZ_mtx(J,I)
    end do
  end do
  ! fill DLT (=TDM in common basis in packed, lower triangular storage)
  do I=1,nbas_tot(1)
    do J=1,I-1
      DLT(1)%A00(max(I,J)*(max(I,J)-3)/2+I+J) = TDMZZ_new(nbas_tot(1)*(J-1)+I)+TDMZZ_new(nbas_tot(1)*(I-1)+J)
    end do
    DLT(1)%A00(J*(J-3)/2+2*J) = TDMZZ_new(nbas_tot(1)*(J-1)+J)
  end do

  ! files for the exchange/overlap terms (calc_sapt) and, for the old
  ! exchange (DoExch), the spin densities
  if (doexch .or. p1ex .or. doK) then

    ! spin part, only for the old exchange (DoExch)
    if (doexch) then
      call mma_allocate(STDMZZ_mtx,nbas_tot(1),nbas_tot(1))
      call mma_allocate(STDMZZ_new,nbas_tot(1)*nbas_tot(1))
      STDMZZ_mtx(:,:) = Zero
      STDMZZ_new(:) = Zero
      run = 0
      do I=1,nbas_B(1)
        do J=1,nbas_B(1)
          run = run+1
          STDMZZ_mtx(J+nbas_A(1),I+nbas_A(1)) = TSDMZZ(run)
        end do
      end do
      run = 0
      do I=1,nbas_tot(1)
        do J=1,nbas_tot(1)
          run = run+1
          STDMZZ_new(run) = STDMZZ_mtx(J,I)
        end do
      end do
      ! fill SDLT (spin density difference)
      if ((MLTPLT(1) > 1) .or. IFSO) then
        run = 0
        do I=1,nbas_tot(1)
          do J=1,nbas_tot(1)
            run = run+1
            SDLT(1)%SB(1)%A1(run) = STDMZZ_mtx(I,J)
          end do
        end do
      end if
      ! fill Salpha from matrix, due to the row major data type
      run = 0
      do I=1,nbas_tot(1)
        do J=1,nbas_tot(1)
          run = run+1
          Salpha(1)%SB(1)%A1(run) = TDMZZ_mtx(I,J)
        end do
      end do

      if ((MLTPLT(1) > 1) .or. IFSO) then
        ! Salpha(1) becomes TM + SDLT = GAA+GBB+GAA-GBB=2GAA
        run = 0
        do I=1,nbas_tot(1)
          do J=1,nbas_tot(1)
            run = run+1
            Salpha(1)%SB(1)%A1(run) = Salpha(1)%SB(1)%A1(run)+SDLT(1)%SB(1)%A1(run)
          end do
        end do
        ! Salpha(1) becomes GAA
        INTEG = int(nbas_tot(1)*nbas_tot(1),kind=iwp)
        call dscal_(INTEG,Half,Salpha(1)%A00(1),1)
        ! Sbeta(1) becomes GBB
        run = 0
        do I=1,nbas_tot(1)
          do J=1,nbas_tot(1)
            run = run+1
            Sbeta(1)%SB(1)%A1(run) = TDMZZ_mtx(I,J)-Salpha(1)%SB(1)%A1(run)
          end do
        end do
      end if

      call mma_deallocate(STDMZZ_new)
      call mma_deallocate(STDMZZ_mtx)
    end if

    ! write gamma1 and gamma2 to files for each pair of states
    call Exc_PutR(ExcM,istate,jstate,TDMAB,NTDMAB)

    if (debug_rassi_code) write(u6,*) 'ntdm2 exctdm',NTDM2
    call Exc_PutR(ExcG,istate,jstate,TDM2,NTDM2)

    if (istate == 1) then
      call mma_allocate(shell,2)
      shell(1) = NISHT
      shell(2) = NASHT
      call Exc_PutR(ExcShell,0,0,shell,2)
      call mma_deallocate(shell)
    end if

  end if

  call mma_deallocate(TDMZZ_new)
  call mma_deallocate(TDMZZ_mtx)
end if

! case where MON A was calculated first
if (.not. labb) then
  call mma_allocate(TDMZZ_mtx,nbas_tot(1),nbas_tot(1))
  call mma_allocate(TDMZZ_new,nbas_tot(1)*nbas_tot(1))
  TDMZZ_mtx(:,:) = Zero
  TDMZZ_new(:) = Zero
  ! fill matrix with the TDM in common basis (column-major order)
  run = 0
  do I=1,nbas_A(1)
    do J=1,nbas_A(1)
      run = run+1
      TDMZZ_mtx(J,I) = TDMZZ(run)
    end do
  end do
  ! fill TDM back as array
  run = 0
  do I=1,nbas_tot(1)
    do J=1,nbas_tot(1)
      run = run+1
      TDMZZ_new(run) = TDMZZ_mtx(J,I)
    end do
  end do

  ! fill DLT in packed lower triangular storage
  do I=1,nbas_tot(1)
    do J=1,I-1
      DLT(1)%A00(max(I,J)*(max(I,J)-3)/2+I+J) = TDMZZ_new(nbas_tot(1)*(J-1)+I)+TDMZZ_new(nbas_tot(1)*(I-1)+J)
    end do
    DLT(1)%A00(J*(J-3)/2+2*J) = TDMZZ_new(nbas_tot(1)*(J-1)+J)
  end do

  ! files for the exchange/overlap terms (calc_sapt) and, for the old
  ! exchange (DoExch), the spin densities
  if (doexch .or. p1ex .or. doK) then

    ! spin part, only for the old exchange (DoExch)
    if (doexch) then
      call mma_allocate(STDMZZ_mtx,nbas_tot(1),nbas_tot(1))
      call mma_allocate(STDMZZ_new,nbas_tot(1)*nbas_tot(1))
      STDMZZ_mtx(:,:) = Zero
      STDMZZ_new(:) = Zero
      run = 0
      do I=1,nbas_A(1)
        do J=1,nbas_A(1)
          run = run+1
          STDMZZ_mtx(J,I) = TSDMZZ(run)
        end do
      end do
      ! fill back as array
      run = 0
      do I=1,nbas_tot(1)
        do J=1,nbas_tot(1)
          run = run+1
          STDMZZ_new(run) = STDMZZ_mtx(I,J)
        end do
      end do
      ! fill SDLT (spin density difference)
      if ((MLTPLT(1) > 1) .or. IFSO) then
        run = 0
        do I=1,nbas_tot(1)
          do J=1,nbas_tot(1)
            run = run+1
            SDLT(1)%SB(1)%A1(run) = STDMZZ_mtx(I,J)
          end do
        end do
      end if

      ! fill Salpha from matrix, since here the row major data type
      run = 0
      do I=1,nbas_tot(1)
        do J=1,nbas_tot(1)
          run = run+1
          Salpha(1)%SB(1)%A1(run) = TDMZZ_mtx(I,J)
        end do
      end do

      if ((MLTPLT(1) > 1) .or. IFSO) then
        ! Salpha(1) becomes TM + SDLT = GAA+GBB+GAA-GBB=2GAA
        run = 0
        do I=1,nbas_tot(1)
          do J=1,nbas_tot(1)
            run = run+1
            Salpha(1)%SB(1)%A1(run) = Salpha(1)%SB(1)%A1(run)+SDLT(1)%SB(1)%A1(run)
          end do
        end do
        ! Salpha(1) becomes GAA
        INTEG = int(nbas_tot(1)*nbas_tot(1),kind=iwp)
        call dscal_(INTEG,Half,Salpha(1)%A00(1),1)
        if (debug_rassi_code) write(u6,*) 'Salpha',Salpha(1)%SB(1)%A1(:)
        ! Sbeta(1) becomes GBB
        run = 0
        do I=1,nbas_tot(1)
          do J=1,nbas_tot(1)
            run = run+1
            Sbeta(1)%SB(1)%A1(run) = TDMZZ_mtx(I,J)-Salpha(1)%SB(1)%A1(run)
          end do
        end do
      end if
      call mma_deallocate(STDMZZ_new)
      call mma_deallocate(STDMZZ_mtx)
    end if

    ! write gamma1 and gamma2
    call Exc_PutR(ExcM,istate,jstate,TDMAB,NTDMAB)

    call Exc_PutR(ExcG,istate,jstate,TDM2,NTDM2)

    if (istate == 1) then
      call mma_allocate(shell,2)
      shell(1) = NISHT
      shell(2) = NASHT
      call Exc_PutR(ExcShell,0,0,shell,2)
      call mma_deallocate(shell)
    end if

  end if

  call mma_deallocate(TDMZZ_new)
end if

IPNB = nTri_Elem(istate-1)+jstate
! calculate rho-nuc interaction (TDM with core potential)
eNucB(IPNB) = ddot_(NNLTD,DLT(1)%A0,1,VNucB(1),1)

! files for calc_sapt are needed for P1EX and for KCOUL
if (p1ex .or. doK) then
  ! AO overlap of the dimer basis (SEWARD keyword EXOE, first dimer run), read in prep_sapt
  nb = nTri_Elem(nbas_tot(1))
  call NameRun('AUXRFIL1')
  call Qpg_dArray('Exciton SAO',Found,nData)
  if ((.not. Found) .or. (nData /= nb)) then
    write(u6,*) ' exctdm: Exciton SAO not found on AUXRFIL1.'
    write(u6,*) ' Add the keyword EXOE to SEWARD of both dimer runs (bsse=1 and bsse=2).'
    call Abend()
  end if
  call NameRun('#Pop')    ! switch back to old RUNFILE

  if ((NJOB > 1) .or. Exc_Orb_AO()) then
    ! several JobIphs: common orbitals of all of them (or the check in the AO basis)
    call Exc_Orb_Pair(istate,jstate,CMO1,CMO2)
  else
    ! CMOs of this monomer in the dimer basis (A block first, then B)
    call mma_allocate(CMO_com,nbas_totAB(1),nbas_totAB(1))
    CMO_com(:,:) = Zero
    if (labb) then
      call mma_allocate(CMO1_,nbas_B(1)*nbas_B(1))
      call rdcmo_cmplt(1,CMO1_)
      icounter = 1
      do I=1,nbas_B(1)
        do J=1,nbas_B(1)
          CMO_com(J+nbas_A(1),I+nbas_A(1)) = CMO1_(icounter)
          icounter = icounter+1
        end do
      end do
    else
      call mma_allocate(CMO1_,nbas_A(1)*nbas_A(1))
      call rdcmo_cmplt(1,CMO1_)
      icounter = 1
      do I=1,nbas_A(1)
        do J=1,nbas_A(1)
          CMO_com(J,I) = CMO1_(icounter)
          icounter = icounter+1
        end do
      end do
    end if

    ! write CMOs in files for monomer A and B to read them later in exc_cho_trdens
    ! CMOs written in column major order for the routines used later (cho_x_getvtra)
    CMO_com(:,:) = transpose(CMO_com)
    call Exc_PutR(ExcCMO,0,0,CMO_com,nbas_totAB(1)**2)

    call mma_deallocate(CMO1_)
    call mma_deallocate(CMO_com)
  end if
end if

call mma_deallocate(TDMZZ_mtx,safe='*')

call NameRun('AUXRFIL1')
call Cho_X_Init(iRC,CHFRACMEM)
if (iRC /= 0) then
  write(u6,*) ' exctdm: Cho_X_Init failed, rc =',iRC
  call Abend()
end if
if (debug_rassi_code) write(u6,*) 'states in exctdm',istate,jstate

call Exc_Cho_TrDens(iRC,DLT(1),istate,jstate,(p1ex .or. doK))
if (debug_rassi_code) write(u6,*) 'after Exc_Cho_TrDens'

call NameRun('#Pop')    ! switch back to old RUNFILE

call Deallocate_DT(DLT(1))
if (doexch) then
  if ((MLTPLT(1) > 1) .or. IFSO) then
    call Deallocate_DT(Salpha(1))
    call Deallocate_DT(Sbeta(1))
    call Deallocate_DT(SDLT(1))
  else
    call Deallocate_DT(Salpha(1))
    call Deallocate_DT(DCMO(1))
  end if
end if

end subroutine exctdm
