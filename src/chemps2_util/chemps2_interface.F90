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
! Copyright (C) 2016,2018,2026, Quan Phung                               *
!               2016, Sebastian Wouters                                *
!               2026, Vic Austen                                       *
!***********************************************************************

#include "intent.fh"

!> CheMPS2 interface (CHEMPS2=ON): RASSCF control, densities, RDM files for CASPT2
module CheMPS2_Interface

implicit none
private

public :: CHEMPS2_DENSI_RASSCF, chemps2_load2pdm, chemps2_load3pdm, chemps2_load3pdm_all, chemps2_tran2pdm, chemps2_tran3pdm, &
          Chemps2Ctl

contains

! CheMPS2-Molcas main interface
! Based on Block interface, written by N. Nakatani
! Written by Quan Phung and Sebastian Wouters, Leuven, Aug 2016
! Adapted for Molcas 8.1 by Quan Phung, Leuven, Oct 2016
! Adapted for OpenMolcas 26.06 by Vic Austen, Nagoya, Sept 2026

subroutine Chemps2Ctl(W1,TUVX,IFINAL,IRST)

# ifdef _MOLCAS_MPP_
  use MPI_Wrapper, only: MPI_COMM_WORLD
  use Para_Info, only: Is_Real_Par, King
  use filesystem, only: remove_, symlink_
  use CheMPS2_Data, only: ITER
  use Definitions, only: MPIInt
# endif
  use Index_Functions, only: nTri_Elem
  use CheMPS2_Data, only: CBLBM, chemps2_blb, chemps2_can, chemps2_lrestart, chemps2_no4rdm, chemps2_noise, chemps2_restart, &
                          davidson_tol, Do3RDM, Energy, hfocc, iCIonly, iOrbTyp, ISPIN, lroots, max_canonical, max_sweep, MxDMRG, &
                          NAC, NACTEL, NASH, NSYM, STSYM, THRE
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: Zero, Five, Ten, Half
  use Definitions, only: wp, iwp, u6

  real(kind=wp), intent(in) :: W1(*), TUVX(*)
  integer(kind=iwp), intent(in) :: IFINAL, IRST
  integer(kind=iwp) :: activesize(8), chemps2_info, chemroot, conversion(8), dtemp, iChMolpro(8), iErr, ihfocc, iOper(0:7), iOrb, &
                       iSigma, iSym, jOrb, labelpsi4, LINSIZE, lSymMolpro, LUCHEMIN, LUCONV, LUTOTE, nIrrep, nooctemp, NUM_TEI
  integer(kind=iwp), allocatable :: OrbSym(:)
# ifdef _MOLCAS_MPP_
  integer(kind=MPIInt) :: IERROR
# endif
  real(kind=wp) :: chemps2_conv, chemps2_totale_4d, revdiff
  logical(kind=iwp) :: fiedler, Found, mps0
  character(len=100) :: imp1, imp2
  character(len=10) :: rootindex
  character(len=3) :: Label
  integer(kind=iwp), external :: AixRm, isFreeUnit

  ! A noncanonical calculation must reuse the last optimized (natural-orbital)
  ! MPS when the final RDMs are evaluated.  This replaces the separate,
  ! largely duplicated Chemps2Ctl_nocan routine in the original implementation.
  if (.not. chemps2_can) chemps2_lrestart = 2

  ! Quan: FIXME: Do we need this?
  ! Load symmetry info from RunFile
  iOper(:) = 0
  call Get_iScalar('NSYM',nIrrep)
  call Get_iArray('Symmetry operations',iOper,nIrrep)
  call Get_iScalar('Rotational Symmetry Number',iSigma)

  ! Get character table to convert MOLPRO symmetry format
  call MOLPRO_ChTab(nSym,Label,iChMolpro)

  ! Convert orbital symmetry into MOLPRO format
  call mma_allocate(OrbSym,NAC,label='OrbSym')
  iOrb = 1
  do iSym=1,nSym
    do jOrb=1,NASH(iSym)
      OrbSym(iOrb) = iChMolpro(iSym)
      iOrb = iOrb+1
    end do
  end do
  lSymMolpro = iChMolpro(stSym)

  !*********************
  !  WRITEOUT FCIDUMP  *
  !*********************

  LINSIZE = nTri_Elem(NAC)
  NUM_TEI = nTri_Elem(LINSIZE)
  call FCIDUMP_OUTPUT(NAC,NACTEL,ISPIN-1,lSymMolpro,OrbSym,Zero,W1,TUVX,LINSIZE,NUM_TEI)

  call mma_deallocate(OrbSym)

  !*************************
  !  WRITEOUT ACTIVE FOCK  *
  !*************************

  !write(u6,*) 'Currently the Fock matrix is printed in fckpt2.f'

  !************************
  !  WRITEOUT INPUT FILE  *
  !************************

# ifdef _MOLCAS_MPP_
  if (KING() .or. (.not. Is_Real_Par())) then
# endif
    if (IRST == 0) then
      ! Cleanup chemps2.log.total
      imp1 = 'chemps2.log.total'
      call f_inquire(imp1,Found)
      if (Found) iErr = AixRm(imp1)
      ! Check if checkpoint files exist
      if (chemps2_restart) then
        call f_inquire('CHEMNATFIE',fiedler)
        call f_inquire('CHEMNATMPS0',mps0)
        if (fiedler .and. mps0) then
          write(u6,*) 'CHEMPS2> Found checkpoint files for DMRG-SCF'
          ! Copy CheMPS2_natorb_MPSxxx.h5 to CheMPS2_MPSxxx.h5
          call fcopy('CHEMNATFIE','CHEMFIE',iErr)
          do chemroot=1,lroots
            write(rootindex,'(i2)') chemroot-1
            imp1 = 'CheMPS2_natorb_MPS'//trim(adjustl(rootindex))//'.h5'
            imp2 = 'CheMPS2_MPS'//trim(adjustl(rootindex))//'.h5'
            call fcopy(imp1,imp2,iErr)
          end do
        else
          ! Reset chemps2_restart = .false. if not checkpoint files
          write(u6,*) 'CHEMPS2> No checkpoint files for DMRG-SCF'
          chemps2_restart = .false.
        end if
      end if
      ! Check if checkpoint files for 3RDM exist
      if (chemps2_can .and. (chemps2_lrestart == 1)) then
        call f_inquire('CHEMCANFIE',fiedler)
        call f_inquire('CHEMCANMPS0',mps0)
        if (fiedler .and. mps0) then
          write(u6,*) 'CHEMPS2> Found checkpoint files for n-RDM'
        else
          write(u6,*) 'CHEMPS2> No checkpoint files for n-RDM'
          chemps2_lrestart = 0
        end if
      end if
    end if
# ifdef _MOLCAS_MPP_
  end if
# endif

  LUCHEMIN = isFreeUnit(29)
  call molcas_open(LUCHEMIN,'chemps2.input')
  write(LUCHEMIN,*) 'FCIDUMP = FCIDUMP_CHEMPS2'

  call group_psi4number(Label,Labelpsi4)
  write(LUCHEMIN,'(1x,a8,i1)') 'GROUP = ',Labelpsi4
  write(LUCHEMIN,*)

  write(LUCHEMIN,'(1x,a13,i2)') 'EXCITATION = ',lRoots-1
  write(LUCHEMIN,*)

  if (((abs(CBLBM) > chemps2_blb) .and. (IFINAL /= 2)) .or. &
      ((IRST == 0) .and. (.not. chemps2_restart)) .or. &
      ((IFINAL == 2) .and. Do3RDM .and. chemps2_can .and. (chemps2_lrestart == 0)) .or. &
      ((IFINAL == 2) .and. (iOrbTyp == 2) .and. (chemps2_lrestart == 0))) then

    imp1 = 'molcas_fiedler.txt'
    call f_inquire(imp1,Found)
    if (Found) iErr = AixRm(imp1)
    !Quan: FIXME: how to remove CheMPS2_MPS0.h5, etc with aixrm
    call systemf('rm -f CheMPS2_MPS*.h5',iErr)
    write(LUCHEMIN,*) 'MOLCAS_MPS     = TRUE'
    write(u6,*) 'CHEMPS2> Start DMRG from scratch'

    write(LUCHEMIN,'(1x,a21)',advance='NO') 'SWEEP_STATES       = '
    dtemp = 500
    do
      write(LUCHEMIN,('(i7,a2)'),advance='NO') dtemp,','
      dtemp = dtemp+min(dtemp,1000)
      if (dtemp >= MxDMRG) then
        write(LUCHEMIN,'(i7,a2,i7)') MxDMRG,',',MxDMRG
        exit
      end if
    end do

    write(LUCHEMIN,'(1x,a21)',advance='NO') 'SWEEP_ENERGY_CONV  = '
    dtemp = 500
    do
      if (dtemp == 500) then
        write(LUCHEMIN,'(es12.5,a3)',advance='NO') THRE*1.0e3_wp,','
      else
        write(LUCHEMIN,'(es12.5,a3)',advance='NO') THRE*1.0e2_wp,','
      end if

      dtemp = dtemp+min(dtemp,1000)
      if (dtemp >= MxDMRG) then
        write(LUCHEMIN,'(es12.5,a3,es12.5)') THRE*Five,',',THRE*Half
        exit
      end if
    end do

    write(LUCHEMIN,'(1x,a21)',advance='NO') 'SWEEP_MAX_SWEEPS   = '
    dtemp = 500
    do
      if (dtemp == 500) then
        write(LUCHEMIN,'(i7,a3)',advance='NO') max_sweep,','
      else
        write(LUCHEMIN,'(i7,a3)',advance='NO') max_sweep/2,','
      end if

      dtemp = dtemp+min(dtemp,1000)
      if (dtemp >= MxDMRG) then
        if (IFINAL == 2) then
          if (Do3RDM .or. (iOrbTyp == 2)) then
            write(LUCHEMIN,'(i7,a3,i7)') max_sweep/2,',',max_canonical
          else
            write(LUCHEMIN,'(i7,a3,i7)') max_sweep/2,',',max_sweep*5
          end if
        else
          write(LUCHEMIN,'(i7,a3,i7)') max_sweep/2,',',max_sweep
        end if
        exit
      end if
    end do

    write(LUCHEMIN,'(1x,a21)',advance='NO') 'SWEEP_NOISE_PREFAC = '
    dtemp = 500
    do
      write(LUCHEMIN,'(es12.5,a3)',advance='NO') chemps2_noise,','
      dtemp = dtemp+min(dtemp,1000)
      if (dtemp >= MxDMRG) then
        write(LUCHEMIN,'(es12.5,a10)') chemps2_noise,' ,   0.00'
        exit
      end if
    end do

    write(LUCHEMIN,'(1x,a21)',advance='NO') 'SWEEP_DVDSON_RTOL  = '
    dtemp = 500
    do
      if (dtemp == 500) then
        write(LUCHEMIN,'(a9)',advance='NO') '1.0e-3 ,'
      else
        write(LUCHEMIN,'(a9)',advance='NO') '1.0e-4 ,'
      end if

      dtemp = dtemp+min(dtemp,1000)
      if (dtemp >= MxDMRG) then
        write(LUCHEMIN,'(a9,es12.5)') '1.0e-4 ,',davidson_tol
        exit
      end if
    end do
    write(LUCHEMIN,*)

  else
    ! DMRG restart with fixed orbital order
    if (((abs(CBLBM) > chemps2_blb/Ten) .and. (IFINAL /= 2)) .or. ((IRST == 0) .and. chemps2_restart)) then
      write(u6,*) 'CHEMPS2> Partial restart DMRG from previous step'

      write(LUCHEMIN,*) 'MOLCAS_MPS     = TRUE'
      write(LUCHEMIN,'(1x,a21)',advance='NO') 'SWEEP_STATES       = '
      write(LUCHEMIN,'(i7,a2,i7)') MxDMRG,',',MxDMRG

      write(LUCHEMIN,'(1x,a21)',advance='NO') 'SWEEP_ENERGY_CONV  = '
      write(LUCHEMIN,'(es12.5,a3,es12.5)') THRE*Five,',',THRE*Half

      write(LUCHEMIN,'(1x,a21)',advance='NO') 'SWEEP_MAX_SWEEPS   = '
      if (IFINAL == 2) then
        if (Do3RDM .or. (iOrbTyp == 2)) then
          write(LUCHEMIN,'(i7,a3,i7)') max_sweep/2,',',max_canonical
        else
          write(LUCHEMIN,'(i7,a3,i7)') max_sweep/2,',',max_sweep*5
        end if
      else
        write(LUCHEMIN,'(i7,a3,i7)') max_sweep/2,',',max_sweep
      end if

      write(LUCHEMIN,'(1x,a21)',advance='NO') 'SWEEP_NOISE_PREFAC = '
      write(LUCHEMIN,'(es12.5,a10)') chemps2_noise,' ,   0.00'

      write(LUCHEMIN,'(1x,a21)',advance='NO') 'SWEEP_DVDSON_RTOL  = '
      write(LUCHEMIN,'(a9,es12.5)') '1.0e-4 ,',davidson_tol
      write(LUCHEMIN,*)
    else
      !write(u6,*) 'Full Restart'
      write(u6,*) 'CHEMPS2> Fully restart DMRG from previous step'
      write(LUCHEMIN,*) 'MOLCAS_MPS     = TRUE'
      write(LUCHEMIN,'(1x,a21)',advance='NO') 'SWEEP_STATES       = '
      write(LUCHEMIN,'(i7)') MxDMRG

      write(LUCHEMIN,'(1x,a21)',advance='NO') 'SWEEP_ENERGY_CONV  = '
      write(LUCHEMIN,'(es12.5)') THRE*Half

      write(LUCHEMIN,'(1x,a21)',advance='NO') 'SWEEP_MAX_SWEEPS   = '
      if ((IFINAL == 2) .or. ((IFINAL == 1) .and. (iCIonly == 1))) then
        if ((IFINAL == 2) .and. (Do3RDM .or. (iOrbTyp == 2))) then
          write(LUCHEMIN,'(i7)') max_canonical
        else
          write(LUCHEMIN,'(i7)') max_sweep*5
        end if
      else
        write(LUCHEMIN,'(i7)') max_sweep
      end if

      write(LUCHEMIN,'(1x,a21)',advance='NO') 'SWEEP_NOISE_PREFAC = '
      write(LUCHEMIN,'(a16)') '   0.00'

      write(LUCHEMIN,'(1x,a21)',advance='NO') 'SWEEP_DVDSON_RTOL  = '
      write(LUCHEMIN,'(es12.5)') davidson_tol
      write(LUCHEMIN,*)
    end if
  end if

  write(LUCHEMIN,'(a8)',advance='nO') 'NOCC = '
  do nooctemp=1,NSYM-1
    write(LUCHEMIN,'(a5)',advance='NO') '0 ,'
  end do
  write(LUCHEMIN,'(a3)') '0'

  write(LUCHEMIN,'(a8)',advance='NO') 'NACT = '
  call molpro2psi(Label,conversion)
  do iSym=1,nSym
    activesize(conversion(iChMolpro(iSym))) = NASH(iSym)
  end do
  do nooctemp=1,NSYM-1
    write(LUCHEMIN,'(i3,a2)',advance='NO') activesize(nooctemp),' ,'
  end do
  write(LUCHEMIN,'(i3)') activesize(NSYM)

  write(LUCHEMIN,'(a8)',advance='NO') 'NVIR = '
  do nooctemp=1,NSYM-1
    write(LUCHEMIN,'(a5)',advance='NO') '0 ,'
  end do
  write(LUCHEMIN,'(a3)') '0'
  write(LUCHEMIN,*)

  write(LUCHEMIN,*) 'MOLCAS_FIEDLER = TRUE'
  write(LUCHEMIN,*) 'MOLCAS_STATE_AVG = TRUE'
  write(LUCHEMIN,*) 'MOLCAS_2RDM    = molcas_2rdm.h5'

  if (sum(hfocc) == NACTEL) then
    write(u6,*) 'CHEMPS2> Using user-specified ROHF guess'
    write(LUCHEMIN,'(a13)',advance='NO') 'MOLCAS_OCC ='
    do ihfocc=1,NAC-1
      write(LUCHEMIN,'(i3,a2)',advance='NO') HFOCC(ihfocc),', '
    end do
    write(LUCHEMIN,'(i3)') HFOCC(NAC)
  else
    write(u6,*) 'CHEMPS2> Using noise guess'
  end if

  if ((IFINAL == 2) .and. Do3RDM .and. (NACTEL > 2)) then
    write(u6,*) 'CHEMPS2> Running 3-RDM'
    write(LUCHEMIN,*) 'MOLCAS_3RDM    = molcas_3rdm.h5'
    if (chemps2_no4rdm) then
      write(u6,*) 'CHEMPS2> F.4-RDM calculation disabled'
    else
      write(u6,*) 'CHEMPS2> Running F.4-RDM'
      write(LUCHEMIN,*) 'MOLCAS_F4RDM   = molcas_f4rdm.h5'
    end if
    write(LUCHEMIN,*) 'MOLCAS_FOCK    = FOCK_CHEMPS2'
  end if

  write(LUCHEMIN,*)

  write(LUCHEMIN,*) 'PRINT_CORR = TRUE'
  write(LUCHEMIN,*) 'TMP_FOLDER = ./'

  close(LUCHEMIN)

# ifdef _MOLCAS_MPP_
  write(u6,'(1x,a21,i3)') 'CHEMPS2> ITERATION : ',ITER
  if (KING() .or. (.not. Is_Real_Par())) then
# endif

    ! Quan: overwrite CheMPS2_xxxorb_MPSX.h5 to CheMPS2_MPSX.h5
    if (((IFINAL == 2) .and. Do3RDM .and. (chemps2_lrestart > 0)) .or. &
        ((IFINAL == 2) .and. (iOrbTyp == 2) .and. (chemps2_lrestart > 0))) then
      if (chemps2_can .and. (chemps2_lrestart == 1)) then
        write(u6,*) 'CHEMPS2> Using user-supplied checkpoint files'
        call fcopy('CHEMCANFIE','CHEMFIE',iErr)
        do chemroot=1,lroots
          write(rootindex,'(i2)') chemroot-1
          imp1 = 'CheMPS2_canorb_MPS'//trim(adjustl(rootindex))//'.h5'
          imp2 = 'CheMPS2_MPS'//trim(adjustl(rootindex))//'.h5'
          call fcopy(imp1,imp2,iErr)
        end do
      end if

      if (chemps2_lrestart == 2) then
        if (chemps2_can) then
          write(u6,*) 'CHEMPS2> Using checkpoint files from previous step (not recommended)'
        else
          write(u6,*) 'CHEMPS2> Using noncanonical checkpoint files from previous step'
        end if
        call fcopy('CHEMNATFIE','CHEMFIE',iErr)
        do chemroot=1,lroots
          write(rootindex,'(i2)') chemroot-1
          imp1 = 'CheMPS2_natorb_MPS'//trim(adjustl(rootindex))//'.h5'
          imp2 = 'CheMPS2_MPS'//trim(adjustl(rootindex))//'.h5'
          call fcopy(imp1,imp2,iErr)
        end do
      end if
    end if

    ! Quan: save CANORB before actually calculating
    if (((IFINAL == 2) .and. Do3RDM) .or. ((IFINAL == 2) .and. (iOrbTyp == 2))) then
      write(u6,*) 'CHEMPS2> Save CANORB'
      ! Quan: FIXME: Bug!
      !call OrbFiles(JOBIPH,IPRLEV)
    end if

    call systemf('chemps2 --file=chemps2.input > chemps2.log',iErr)
    call systemf('cat chemps2.log >> chemps2.log.total',iErr)

    ! Quan: save natorb checkpoint file in all iteration
    if ((IFINAL < 2) .or. (.not. chemps2_can)) then
      if (IFINAL == 1) write(u6,*) 'CHEMPS2> Save natorb checkpoint files'
      call fcopy('CHEMFIE','CHEMNATFIE',iErr)
      do chemroot=1,lroots
        write(rootindex,'(i2)') chemroot-1
        imp1 = 'CheMPS2_natorb_MPS'//trim(adjustl(rootindex))//'.h5'
        imp2 = 'CheMPS2_MPS'//trim(adjustl(rootindex))//'.h5'
        call fcopy(imp2,imp1,iErr)
      end do
    end if

    ! Quan: save canorb checkpoint file if possible
    if (chemps2_can .and. (((IFINAL == 2) .and. Do3RDM) .or. ((IFINAL == 2) .and. (iOrbTyp == 2)))) then

      write(u6,*) 'CHEMPS2> Save canorb checkpoint files'
      call fcopy('CHEMFIE','CHEMCANFIE',iErr)
      do chemroot=1,lroots
        write(rootindex,'(i2)') chemroot-1
        imp1 = 'CheMPS2_canorb_MPS'//trim(adjustl(rootindex))//'.h5'
        imp2 = 'CheMPS2_MPS'//trim(adjustl(rootindex))//'.h5'
        call fcopy(imp2,imp1,iErr)
      end do
    end if

    ! Quan: Cleanup checkpoint files
    if (IFINAL == 2) then
      imp1 = 'molcas_fiedler.txt'
      call f_inquire(imp1,Found)
      if (Found) iErr = AixRm(imp1)
      !Quan: FIXME: how to remove CheMPS2_MPS0.h5, etc with aixrm
      call systemf('rm -f CheMPS2_MPS*.h5',iErr)
    end if

# ifdef _MOLCAS_MPP_
  end if

  if (Is_Real_Par()) call MPI_Barrier(MPI_COMM_WORLD,IERROR)

  ! Soft-link all the n-RDM files
  if (Is_Real_Par() .and. (.not. KING())) then
    do chemroot=1,lroots
      write(rootindex,'(i2)') chemroot-1
      call link_from_parent('molcas_2rdm.h5.r'//trim(adjustl(rootindex)))
      call link_from_parent('molcas_2rdm.h5.r'//trim(adjustl(rootindex))//'.tran')
      call link_from_parent('molcas_3rdm.h5.r'//trim(adjustl(rootindex)))
      call link_from_parent('molcas_3rdm.h5.r'//trim(adjustl(rootindex))//'.tran')
      call link_from_parent('molcas_f4rdm.h5.r'//trim(adjustl(rootindex)))
      call link_from_parent('molcas_f4rdm.h5.r'//trim(adjustl(rootindex))//'.tran')
    end do

    call link_from_parent('CheMPS2_natorb_MPS0.h5')
    call link_from_parent('CheMPS2_canorb_MPS0.h5')
    call link_from_parent('molcas_natorb_fiedler.txt')
    call link_from_parent('molcas_canorb_fiedler.txt')
    call link_from_parent('chemps2.log')
  end if
# endif

  !Quan: a very dirty way to extract the total energy
  call systemf('grep "***  2-RDM" -B 5 chemps2.log | grep "all instructions" | cut -c 61- > chemps2_totale_4d',iErr)

  !Quan: fix bug E(FCI) != E(CASSCF)
  call systemf('grep "Econst" chemps2.log | cut -c 39- > chemps2_totale',iErr)

  LUTOTE = isFreeUnit(30)
  call molcas_open(LUTOTE,'chemps2_totale')

  !Quan: write energy to ENER
  do chemroot=1,lroots
    read(LUTOTE,*) Energy(chemroot)
  end do
  close(LUTOTE)

  !Quan: check the difference between ener and ener_4d
  LUTOTE = isFreeUnit(30)
  call molcas_open(LUTOTE,'chemps2_totale_4d')
  do chemroot=1,lroots
    read(LUTOTE,*) chemps2_totale_4d
    revdiff = abs(chemps2_totale_4d-Energy(chemroot))/chemps2_totale_4d
    if (revdiff > 1.0e-9_wp) &
      write(u6,*) 'CHEMPS2> large (E(4m) - E(m))/E(4m) = ',revdiff,'for root',chemroot,', consider increasing m!'
  end do
  close(LUTOTE)

  !Quan: check chemps2 convergence
  write(rootindex,'(i2)') lroots+9
  imp1 = ''
  imp1 = 'grep "***  2-RDM" -B '//trim(adjustl(rootindex))//' chemps2.log | grep "Energy difference" | cut -c 69- > chemps2_conv'
  call systemf(imp1,iErr)

  LUCONV = isFreeUnit(30)
  call molcas_open(LUCONV,'chemps2_conv')
  do chemroot=1,lroots
    read(LUCONV,*) chemps2_conv
    write(u6,'(1x,a14,i3,a30,es10.2)') 'CHEMPS2> Root ',chemroot,' :: DMRG energy convergence : ',chemps2_conv
    if (abs(chemps2_conv) > THRE*Half) write(u6,*) 'CHEMPS2> DMRG not converged, consider increasing MXSWeep'
  end do
  close(LUCONV)

  !Quan: check if CheMPS2 finished without error
  imp1 = 'grep "Info on DMRG" chemps2.log | cut -c 43- > chemps2_info'
  call systemf(imp1,iErr)

  LUCONV = isFreeUnit(30)
  call molcas_open(LUCONV,'chemps2_info')
  read(LUCONV,*) chemps2_info
  close(LUCONV)
  if (chemps2_info /= 0) write(u6,*) 'CHEMPS2> CheMPS2 ends abnormally, check calculation'

  ! Vic: Create links to files in the parent work directory without invoking a shell.
  ! Removing the existing destination first preserves the behavior of "ln -sf".
# ifdef _MOLCAS_MPP_
  contains

  subroutine link_from_parent(file_name)

    character(len=*), intent(in) :: file_name
    integer(kind=iwp) :: link_error

    call remove_(trim(file_name))
    call symlink_('../'//trim(file_name),trim(file_name),link_error)

    if (link_error /= 0) then
      write(u6,*) 'CHEMPS2> Could not create symbolic link for ',trim(file_name)
      call abend()
    end if

  end subroutine link_from_parent
# endif

end subroutine Chemps2Ctl

! CheMPS2-Molcas main interface
! Based on Block interface, writen by N. Nakatani
! Written by Quan Phung and Sebastian Wouters, Leuven, Aug 2016

subroutine CHEMPS2_DENSI_RASSCF(jRoot,D,DS,PS,PA,PT)

  use CheMPS2_Data, only: NAC, NACPAR, NACPR2, NACTEL
  use Constants, only: Zero, Half
  use Definitions, only: wp, iwp, u6

  integer(kind=iwp), intent(in) :: jRoot
  real(kind=wp), intent(out) :: D(NACPAR), DS(NACPAR), PS(NACPR2), PA(NACPR2), PT(NAC,NAC,NAC,NAC)
  integer(kind=iwp) :: I, IJ_pack, IJKL_pack, J, K, L, LLIM
  real(kind=wp) :: D1sum

  D(:) = Zero
  DS(:) = Zero
  PS(:) = Zero
  PA(:) = Zero

  if (NACTEL <= 1) then
    ! special case for NACTEL = 1
    write(u6,*) 'CheMPS2 does not allow 1 electron.'
    return
  end if

  call chemps2_load2pdm(NAC,PT,jRoot,.false.)
  IJ_pack = 1
  do J=1,NAC
    do I=1,J
      D1sum = Zero
      do K=1,NAC
        D1sum = D1sum+PT(K,K,I,J)
      end do
      D(IJ_pack) = D1sum/(NACTEL-1)
      IJ_pack = IJ_pack+1
    end do
  end do

  IJKL_pack = 0
  do I=1,NAC
    do J=1,I
      do K=1,I
        LLIM = K
        if (K == I) LLIM = J
        do L=1,LLIM
          IJKL_pack = IJKL_pack+1
          if (K == L) then
            PS(IJKL_pack) = Half*PT(L,K,J,I)
          else
            PS(IJKL_pack) = Half*(PT(L,K,J,I)+PT(K,L,J,I))
            PA(IJKL_pack) = Half*(PT(L,K,J,I)-PT(K,L,J,I))
          end if
        end do
      end do
    end do
  end do

end subroutine CHEMPS2_DENSI_RASSCF

! Subroutine to load 2RDM
! Written by Quan Phung and Sebastian Wouters, Leuven, Aug 2016

subroutine chemps2_load2pdm(NAC,PT,CHEMROOT,TRANS)

  use mh5, only: mh5_close_file, mh5_close_group, mh5_fetch_dset, mh5_open_file_r, mh5_open_group
  use stdalloc, only: mma_allocate, mma_deallocate
  use Definitions, only: wp, iwp, u6

  integer(kind=iwp), intent(in) :: NAC, CHEMROOT
  real(kind=wp), intent(out) :: PT(NAC,NAC,NAC,NAC)
  logical(kind=iwp), intent(in) :: TRANS
  integer(kind=iwp) :: file_h5, group_h5, i, idx, j, k, l
  logical(kind=iwp) :: irdm
  character(len=30) :: file_2rdm
  character(len=10) :: rootindex
  real(kind=wp), allocatable :: two_rdm(:)

  write(rootindex,'(i2)') chemroot-1
  file_2rdm = 'molcas_2rdm.h5.r'//trim(adjustl(rootindex))
  if (TRANS) file_2rdm = trim(file_2rdm)//'.tran'
  file_2rdm = trim(adjustl(file_2rdm))
  call f_inquire(file_2rdm,irdm)
  if (.not. irdm) then
    write(u6,'(1x,a15,i3,a16)') 'CHEMPS2> Root: ',CHEMROOT,' :: No 2RDM file'
    call abend()
  end if

!#ifdef _MOLCAS_MPP_
!if (MPP() .and. KING()) then
!#endif

  call mma_allocate(two_rdm,NAC**4,label='two_rdm')

  file_h5 = mh5_open_file_r(file_2rdm)
  group_h5 = mh5_open_group(file_h5,'2-RDM')
  call mh5_fetch_dset(group_h5,'elements',two_rdm)
  call mh5_close_group(group_h5)
  call mh5_close_file(file_h5)
!#ifdef _MOLCAS_MPP_
!end if
!call MPI_Bcast(two_rdm,NAC**4,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,IERROR4)
!#endif

  do i=1,NAC
    do j=1,NAC
      do k=1,NAC
        do l=1,NAC
          idx = i+NAC*(k-1+NAC*(j-1+NAC*(l-1)))
          PT(i,j,k,l) = two_rdm(idx)
        end do
      end do
    end do
  end do

  call mma_deallocate(two_rdm)

end subroutine chemps2_load2pdm

! Subroutine to load 3-RDM and F4-RDM
! Written by Quan Phung and Sebastian Wouters, Leuven, Aug 2016
! Adapted to Molcas 26.06 by Vic Austen, Nagoya, Sep 2026

subroutine chemps2_load3pdm(NAC,idxG3,NG3,storage,doG3,EPSA,F2,chemroot,TRANS)

  use mh5, only: mh5_close_file, mh5_close_group, mh5_fetch_dset, mh5_open_file_r, mh5_open_group
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: Zero
  use Definitions, only: wp, iwp, byte, u6

  integer(kind=iwp), intent(in) :: NAC, NG3, chemroot
  integer(kind=byte), intent(in) :: idxG3(6,NG3)
  real(kind=wp), intent(_OUT_) :: storage(*)
  logical(kind=iwp), intent(in) :: doG3, TRANS
  real(kind=wp), intent(in) :: EPSA(NAC)
  real(kind=wp), intent(out) :: F2(NAC,NAC,NAC,NAC)
  integer(kind=iwp) :: file_h5, group_h5, idx, iG3, ip1, ip2, ip3, iq1, iq2, iq3
  logical(kind=iwp) :: rdm_found
  character(len=30) :: file_3rdm, file_f4rdm
  character(len=10) :: rootindex
  real(kind=wp), allocatable :: buffer(:)

  write(rootindex,'(i2)') chemroot-1
  file_3rdm = 'molcas_3rdm.h5.r'//trim(adjustl(rootindex))
  file_f4rdm = 'molcas_f4rdm.h5.r'//trim(adjustl(rootindex))
  if (TRANS) then
    file_3rdm = trim(file_3rdm)//'.tran'
    file_f4rdm = trim(file_f4rdm)//'.tran'
  end if
  file_3rdm = trim(adjustl(file_3rdm))
  file_f4rdm = trim(adjustl(file_f4rdm))
  if (doG3) then
    call f_inquire(file_3rdm,rdm_found)
  else
    call f_inquire(file_f4rdm,rdm_found)
  end if
  if (.not. rdm_found) then
    if (doG3) then
      write(u6,'(1x,a15,i3,a17)') 'CHEMPS2> Root: ',CHEMROOT,' :: No 3-RDM file'
    else
      write(u6,'(1x,a15,i3,a19)') 'CHEMPS2> Root: ',CHEMROOT,' :: No F.4-RDM file'
    end if
    call abend()
  end if

  call mma_allocate(buffer,NAC**6,label='buffer')

!#ifdef _MOLCAS_MPP_
!if (MPP() .and. KING()) then
!#endif
  if (doG3) then
    file_h5 = mh5_open_file_r(file_3rdm)
    group_h5 = mh5_open_group(file_h5,'3-RDM')
  else
    file_h5 = mh5_open_file_r(file_f4rdm)
    group_h5 = mh5_open_group(file_h5,'F.4-RDM')
  end if
  call mh5_fetch_dset(group_h5,'elements',buffer)
  call mh5_close_group(group_h5)
  call mh5_close_file(file_h5)
!#ifdef _MOLCAS_MPP_
!end if
!call MPI_Bcast(buffer,NAC**6,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,IERROR4)
!#endif

  do iG3=1,NG3
    ip1 = idxG3(1,iG3)-1
    iq1 = idxG3(2,iG3)-1
    ip2 = idxG3(3,iG3)-1
    iq2 = idxG3(4,iG3)-1
    ip3 = idxG3(5,iG3)-1
    iq3 = idxG3(6,iG3)-1
    idx = ip1+NAC*(ip2+NAC*(ip3+NAC*(iq1+NAC*(iq2+NAC*iq3))))
    storage(iG3) = buffer(1+idx)
  end do

  if (doG3) then
    do iq2=1,NAC
      do ip2=1,NAC
        do iq1=1,NAC
          do ip1=1,NAC
            F2(ip1,iq1,ip2,iq2) = Zero
            do ip3=1,NAC
              idx = ip1+NAC*(ip2-1+NAC*(ip3-1+NAC*(iq1-1+NAC*(iq2-1+NAC*(ip3-1)))))
              F2(ip1,iq1,ip2,iq2) = F2(ip1,iq1,ip2,iq2)+EPSA(ip3)*buffer(idx)
            end do
          end do
        end do
      end do
    end do
  end if

  call mma_deallocate(buffer)

end subroutine chemps2_load3pdm

! Load all elements of a CheMPS2 3-RDM. The flattened ordering is the
! native CheMPS2 ordering: p1,p2,p3,q1,q2,q3.

subroutine chemps2_load3pdm_all(NAC,storage,chemroot,TRANS)

  use mh5, only: mh5_close_file, mh5_close_group, mh5_fetch_dset, mh5_open_file_r, mh5_open_group
  use Definitions, only: wp, iwp, u6

  integer(kind=iwp), intent(in) :: NAC, chemroot
  real(kind=wp), intent(out) :: storage(NAC**6)
  logical(kind=iwp), intent(in) :: TRANS
  integer(kind=iwp) :: file_h5, group_h5
  logical(kind=iwp) :: rdm_found
  character(len=64) :: file_3rdm
  character(len=10) :: rootindex

  write(rootindex,'(i10)') chemroot-1
  file_3rdm = 'molcas_3rdm.h5.r'//trim(adjustl(rootindex))
  if (TRANS) file_3rdm = trim(file_3rdm)//'.tran'

  call f_inquire(trim(file_3rdm),rdm_found)
  if (.not. rdm_found) then
    write(u6,'(1x,a15,i3,a17)') 'CHEMPS2> Root: ',chemroot,' :: No 3-RDM file'
    call abend()
  end if

  file_h5 = mh5_open_file_r(trim(file_3rdm))
  group_h5 = mh5_open_group(file_h5,'3-RDM')
  call mh5_fetch_dset(group_h5,'elements',storage)
  call mh5_close_group(group_h5)
  call mh5_close_file(file_h5)

end subroutine chemps2_load3pdm_all

! Transform CheMPS2 RDMs from the optimized active-orbital basis to the
! pseudocanonical basis used internally by CASPT2.  The transformed data
! are stored in separate .tran files, preserving the original RDMs.

subroutine chemps2_tran2pdm(nact,xmat,chemroot)

# ifdef _MOLCAS_MPP_
  use MPI, only: MPI_COMM_WORLD
  use Para_Info, only: Is_Real_Par, King
  use Definitions, only: MPIInt
# endif
  use Definitions, only: wp, iwp, u6

  integer(kind=iwp), intent(in) :: nact, chemroot
  real(kind=wp), intent(in) :: xmat(nact,nact)
# ifdef _MOLCAS_MPP_
  integer(kind=MPIInt) :: mpi_error

  if (King() .or. (.not. Is_Real_Par())) call transform_file(4,'2-RDM','molcas_2rdm.h5')
  if (Is_Real_Par()) call MPI_Barrier(MPI_COMM_WORLD,mpi_error)
# else
  call transform_file(4,'2-RDM','molcas_2rdm.h5')
# endif

  contains

  subroutine transform_file(rank,group_name,base_name)

    use mh5, only: mh5_close_dset, mh5_close_file, mh5_close_group, mh5_fetch_dset, mh5_open_dset, mh5_open_file_r, &
                   mh5_open_file_rw, mh5_open_group, mh5_put_dset
    use filesystem, only: copy_
    use stdalloc, only: mma_allocate, mma_deallocate

    integer(kind=iwp), intent(in) :: rank
    character(len=*), intent(in) :: group_name, base_name
    integer(kind=iwp) :: dset_h5, file_h5, group_h5, ierr
    logical(kind=iwp) :: exists
    character(len=64) :: source_file, target_file
    character(len=10) :: rootindex
    real(kind=wp), allocatable :: rdm(:)

    write(rootindex,'(i2)') chemroot-1
    source_file = trim(base_name)//'.r'//trim(adjustl(rootindex))
    target_file = trim(source_file)//'.tran'
    call f_inquire(trim(source_file),exists)
    if (.not. exists) then
      write(u6,*) 'CHEMPS2> Missing RDM file: ',trim(source_file)
      call abend()
    end if
    call mma_allocate(rdm,nact**rank,label='chemps2_rdm')
    file_h5 = mh5_open_file_r(trim(source_file))
    group_h5 = mh5_open_group(file_h5,group_name)
    call mh5_fetch_dset(group_h5,'elements',rdm)
    call mh5_close_group(group_h5)
    call mh5_close_file(file_h5)
    call transform_tensor(rank,rdm)
    call copy_(source_file,target_file,ierr)
    if (ierr /= 0) then
      write(u6,*) 'CHEMPS2> Could not create ',trim(target_file)
      call abend()
    end if
    file_h5 = mh5_open_file_rw(trim(target_file))
    group_h5 = mh5_open_group(file_h5,group_name)
    dset_h5 = mh5_open_dset(group_h5,'elements')
    call mh5_put_dset(dset_h5,rdm)
    call mh5_close_dset(dset_h5)
    call mh5_close_group(group_h5)
    call mh5_close_file(file_h5)
    call mma_deallocate(rdm)

  end subroutine transform_file

  subroutine transform_tensor(rank,rdm)

    use filesystem, only: copy_
    use BLAS_wrappers, only: dgemv_
    use stdalloc, only: mma_allocate, mma_deallocate
    use Constants, only: Zero, One

    integer(kind=iwp), intent(in) :: rank
    real(kind=wp), intent(inout) :: rdm(nact**rank)
    integer(kind=iwp) :: blocksize, group, i, iter, offset
    real(kind=wp), allocatable :: tmp(:), vin(:), vout(:)

    blocksize = nact**(rank-1)
    call mma_allocate(tmp,nact**rank,label='chemps2_rdm_out')
    call mma_allocate(vin,nact,label='chemps2_rdm_vin')
    call mma_allocate(vout,nact,label='chemps2_rdm_vout')
    do iter=1,rank
      do group=1,blocksize
        offset = (group-1)*nact
        vin(:) = rdm(offset+1:offset+nact)
        call dgemv_('T',nact,nact,One,xmat,nact,vin,1,Zero,vout,1)
        do i=1,nact
          tmp(group+(i-1)*blocksize) = vout(i)
        end do
      end do
      rdm(:) = tmp(:)
    end do
    call mma_deallocate(vout)
    call mma_deallocate(vin)
    call mma_deallocate(tmp)

  end subroutine transform_tensor

end subroutine chemps2_tran2pdm

! Transform CheMPS2 RDMs from the optimized active-orbital basis to the
! pseudocanonical basis used internally by CASPT2.  The transformed data
! are stored in separate .tran files, preserving the original RDMs.

subroutine chemps2_tran3pdm(nact,xmat,chemroot,tran3rdm)

# ifdef _MOLCAS_MPP_
  use MPI, only: MPI_COMM_WORLD
  use Para_Info, only: Is_Real_Par, King
  use Definitions, only: MPIInt
# endif
  use Definitions, only: wp, iwp, u6

  integer(kind=iwp), intent(in) :: nact, chemroot
  real(kind=wp), intent(in) :: xmat(nact,nact)
  logical(kind=iwp), intent(in) :: tran3rdm
# ifdef _MOLCAS_MPP_
  integer(kind=MPIInt) :: mpi_error
# endif
  character(len=18) :: base_name
  character(len=8) :: group_name

  if (tran3rdm) then
    group_name = '3-RDM'
    base_name = 'molcas_3rdm.h5'
  else
    group_name = 'F.4-RDM'
    base_name = 'molcas_f4rdm.h5'
  end if
# ifdef _MOLCAS_MPP_
  if (King() .or. (.not. Is_Real_Par())) call transform_file()
  if (Is_Real_Par()) call MPI_Barrier(MPI_COMM_WORLD,mpi_error)
# else
  call transform_file()
# endif

  contains

  subroutine transform_file()

    use mh5, only: mh5_close_dset, mh5_close_file, mh5_close_group, mh5_fetch_dset, mh5_open_dset, mh5_open_file_r, &
                   mh5_open_file_rw, mh5_open_group, mh5_put_dset
    use BLAS_wrappers, only: dgemv_
    use filesystem, only: copy_
    use stdalloc, only: mma_allocate, mma_deallocate
    use Constants, only: Zero, One

    integer(kind=iwp) :: blocksize, dset_h5, file_h5, group, group_h5, i, ierr, iter, offset
    logical(kind=iwp) :: exists
    character(len=64) :: source_file, target_file
    character(len=10) :: rootindex
    real(kind=wp), allocatable :: rdm(:), tmp(:), vin(:), vout(:)

    write(rootindex,'(i2)') chemroot-1
    source_file = trim(base_name)//'.r'//trim(adjustl(rootindex))
    target_file = trim(source_file)//'.tran'
    call f_inquire(trim(source_file),exists)
    if (.not. exists) then
      write(u6,*) 'CHEMPS2> Missing RDM file: ',trim(source_file)
      call abend()
    end if
    blocksize = nact**5
    call mma_allocate(rdm,nact**6,label='chemps2_3rdm')
    call mma_allocate(tmp,nact**6,label='chemps2_3rdm_out')
    call mma_allocate(vin,nact,label='chemps2_3rdm_vin')
    call mma_allocate(vout,nact,label='chemps2_3rdm_vout')
    file_h5 = mh5_open_file_r(trim(source_file))
    group_h5 = mh5_open_group(file_h5,trim(group_name))
    call mh5_fetch_dset(group_h5,'elements',rdm)
    call mh5_close_group(group_h5)
    call mh5_close_file(file_h5)
    do iter=1,6
      do group=1,blocksize
        offset = (group-1)*nact
        vin(:) = rdm(offset+1:offset+nact)
        call dgemv_('T',nact,nact,One,xmat,nact,vin,1,Zero,vout,1)
        do i=1,nact
          tmp(group+(i-1)*blocksize) = vout(i)
        end do
      end do
      rdm(:) = tmp(:)
    end do
    call copy_(source_file,target_file,ierr)
    if (ierr /= 0) then
      write(u6,*) 'CHEMPS2> Could not create ',trim(target_file)
      call abend()
    end if
    file_h5 = mh5_open_file_rw(trim(target_file))
    group_h5 = mh5_open_group(file_h5,trim(group_name))
    dset_h5 = mh5_open_dset(group_h5,'elements')
    call mh5_put_dset(dset_h5,rdm)
    call mh5_close_dset(dset_h5)
    call mh5_close_group(group_h5)
    call mh5_close_file(file_h5)
    call mma_deallocate(vout)
    call mma_deallocate(vin)
    call mma_deallocate(tmp)
    call mma_deallocate(rdm)

  end subroutine transform_file

end subroutine chemps2_tran3pdm

! Subroutine to convert character table in Molcas, Molpro and psi4
! Written by Sebastian Wouters, Leuven, Aug 2016

!  MOLCAS conventions (counting starts from 1)
!
!  'c1 '  ag
!  'ci '  ag  au
!  'c2 '  a   b
!  'cs '  a'  a"
!  'd2 '  a   b2  b1  b3
!  'c2v'  a1  b1  a2  b2
!  'c2h'  ag  bg  au  bu
!  'd2h'  ag  b2g b1g b3g au  b2u b1u b3u
!
!  MOLPRO conventions (counting starts from 1)
!
!  'c1 '  ag
!  'ci '  ag  au
!  'c2 '  a   b
!  'cs '  a'  a"
!  'd2 '  a   b3  b2  b1
!  'c2v'  a1  b1  b2  a2
!  'c2h'  ag  au  bu  bg
!  'd2h'  ag  b3u b2u b1g b1u b2g b3g au
!
!  PSI4 conventions (counting starts from 0)
!
!  'c1 '  ag
!  'ci '  ag  au
!  'c2 '  a   b
!  'cs '  a'  a"
!  'd2 '  a   b1  b2  b3
!  'c2v'  a1  a2  b1  b2
!  'c2h'  ag  bg  au  bu
!  'd2h'  ag  b1g b2g b3g au  b1u b2u b3u

subroutine group_psi4number(groupname,psi4number)

  use Definitions, only: iwp

  character(len=3), intent(in) :: groupname
  integer(kind=iwp), intent(out) :: psi4number

  select case (groupname)
    case ('c1')
      psi4number = 0
    case ('ci')
      psi4number = 1
    case ('c2')
      psi4number = 2
    case ('cs')
      psi4number = 3
    case ('d2')
      psi4number = 4
    case ('c2v')
      psi4number = 5
    case ('c2h')
      psi4number = 6
    case ('d2h')
      psi4number = 7
    case default
      psi4number = -1 ! Error output
  end select

end subroutine group_psi4number

subroutine molpro2psi(groupname,conversion)

  use Definitions, only: iwp

  character(len=3), intent(in) :: groupname
  integer(kind=iwp), intent(out) :: conversion(8)
  integer(kind=iwp), parameter :: X = -1

  select case (groupname)
    case ('c1')
      conversion(1:8) = [1,X,X,X,X,X,X,X]
    case ('ci')
      conversion(1:8) = [1,2,X,X,X,X,X,X]
    case ('c2')
      conversion(1:8) = [1,2,X,X,X,X,X,X]
    case ('cs')
      conversion(1:8) = [1,2,X,X,X,X,X,X]
    case ('d2')
      conversion(1:8) = [1,4,3,2,X,X,X,X]
    case ('c2v')
      conversion(1:8) = [1,3,4,2,X,X,X,X]
    case ('c2h')
      conversion(1:8) = [1,3,4,2,X,X,X,X]
    case ('d2h')
      conversion(1:8) = [1,8,7,2,6,3,4,5]
    case default
      conversion(1:8) = [X,X,X,X,X,X,X,X] ! Error output
  end select

end subroutine molpro2psi

end module CheMPS2_Interface
