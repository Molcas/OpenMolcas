!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!***********************************************************************

module refwfn

use UnixInfo, only: ProgName
use Molcas, only: LenIn, MxAct, MxLev, MxOrb, MxRoot, MxSym
use caspt2_global, only: CMO, CMO_Internal, IDCIEX, IDTCEX, LUCIEX, LUONEM, NCMO, Weight
use caspt2_module, only: bName, DMRG, DoCumulant, GASREF, header, iAd1m, IEOF1M, IFQCAN, iRoot, ISCF, lRoots, mState, nAPart, &
                         nAPOrb, nBas, nBSqt, nConf, nDel, nFro, nIsh, nRas1, nRas2, nRas3, nRoots, nSsh, nState, nSym, OrbIn, &
                         PotNuc, RefEne, Title
use RASDim, only: MxIter, MxTit
use CI_Lib_States, only: CI_No_GAS, CI_Space, CI_Space_Free, CI_Space_Rd_H5, CI_Space_Rd_JobIph
#ifdef _HDF5_
use mh5, only: mh5_close_file, mh5_exists_attr, mh5_exists_dset, mh5_fetch_attr, mh5_fetch_dset, mh5_is_hdf5, mh5_open_file_r
use caspt2_module, only: nDet
#endif
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
private

integer(kind=iwp) :: IADR15(30), iq, L2ACT(MXLEV) = [(1,iq=1,MXLEV)], LEVEL(MXLEV) = [(1,iq=1,MXLEV)], refwfn_id
logical(kind=iwp) :: refwfn_active = .false., refwfn_is_h5
character(len=128) :: refwfn_filename
! the CI space of the reference (CI-space record; CASPT2: kept until its CI
! state is set up from it, then freed)
type(CI_Space) :: Ref_Space

public :: IADR15, L2Act, Level, Ref_Space, refwfn_active, refwfn_close, refwfn_data, refwfn_filename, refwfn_id, refwfn_info, &
          refwfn_init, refwfn_is_h5

contains

!***********************************************************************
subroutine refwfn_init(Filename)
!***********************************************************************

  character(len=*), intent(in) :: Filename
  integer(kind=iwp) :: I, IAD15

  refwfn_is_h5 = .false.

  if (refwfn_active) then
    write(u6,*) ' trying to activate refwfn twice, aborting!'
    call abend()
  else
    refwfn_active = .true.
  end if

  ! if not a standard filename, call fileorb??
  if (FileName /= 'JOBIPH') then
    call fileorb(Filename,refwfn_filename)
  else
    refwfn_filename = 'JOBIPH'
  end if

# ifdef _HDF5_
  if (mh5_is_hdf5(refwfn_filename)) then
    refwfn_is_h5 = .true.
    write(u6,'(1X,A)') 'wavefunction data from HDF5 file:'
    write(u6,'(3X,A)') trim(refwfn_filename)
    refwfn_id = mh5_open_file_r(refwfn_filename)
  else
# endif
    refwfn_is_h5 = .false.
    ! Assume reference wavefunction is stored as JobIph format
    refwfn_id = 15
    call DANAME(refwfn_id,refwfn_filename)
    ! Read table of contents into IADR15() array.
    ! There are two possible different layouts, 15 or 30 integers:
    IAD15 = 0
    call IDAFILE(refwfn_id,2,IADR15,15,IAD15)
    if (IADR15(15) == -1) then
      IAD15 = 0
      call IDAFILE(refwfn_id,2,IADR15,30,IAD15)
    else
      do I=16,30
        IADR15(I) = 0
      end do
      call WarningMessage(1,'Old JOBIPH file layout.')
    end if
# ifdef _HDF5_
  end if
# endif

end subroutine refwfn_init

!***********************************************************************
subroutine refwfn_close()
!***********************************************************************

# ifdef _HDF5_
  if (refwfn_is_h5) then
    call mh5_close_file(refwfn_id)
  else
# endif
    call DaClos(refwfn_id)
# ifdef _HDF5_
  end if
# endif
  refwfn_active = .false.

end subroutine refwfn_close

!***********************************************************************
subroutine refwfn_info()
!***********************************************************************
!SVC: initialize the reference wavefunction info

  use Orbital_Spaces, only: nAsh
  use CI_Input, only: iSpin, nActel, nElec3, nHole1, STSym
  use qcmaquis_info, only: qcmaquis_info_init
# ifdef _HDF5_
  use qcmaquis_info, only: qcm_group_names
# endif

# ifdef _HDF5_
  character, allocatable :: typestring(:)
# endif
  integer(kind=iwp) :: IAD15, iSym, ref_nBas(mxSym), ref_nSym
  real(kind=wp) :: lWeight(mxRoot)
  logical(kind=iwp) :: Found, GAS

  if (.not. refwfn_active) then
    write(u6,*) ' refwfn not yet activated, aborting!'
    call abend()
  end if

# ifdef _HDF5_
  if (refwfn_is_h5) then
    ! general wavefunction attributes
    !call mh5_fetch_attr(refwfn_id, 'TITLE', Title)
    call mh5_fetch_attr(refwfn_id,'SPINMULT',iSpin)
    call mh5_fetch_attr(refwfn_id,'NSYM',ref_nSym)
    call mh5_fetch_attr(refwfn_id,'LSYM',stSym)
    call mh5_fetch_attr(refwfn_id,'NBAS',ref_nBas)

    call mh5_fetch_attr(refwfn_id,'NACTEL',nActEl)
    call mh5_fetch_attr(refwfn_id,'NHOLE1',nHole1)
    call mh5_fetch_attr(refwfn_id,'NELEC3',nElec3)
    call mh5_fetch_attr(refwfn_id,'NCONF',nConf)
    call mh5_fetch_attr(refwfn_id,'NSTATES',nRoots)
    call mh5_fetch_attr(refwfn_id,'NROOTS',lRoots)
    call mh5_fetch_attr(refwfn_id,'STATE_ROOTID',iRoot)
    call mh5_fetch_attr(refwfn_id,'STATE_WEIGHT',lWeight)
    if (mh5_exists_attr(refwfn_id,'NDET')) then
      call mh5_fetch_attr(refwfn_id,'NDET',nDet)
    else
      ! to avoid runtime error
      nDet = 1
    end if

    call mma_allocate(typestring,sum(ref_nbas(1:nsym)))
    call mh5_fetch_dset(refwfn_id,'MO_TYPEINDICES',typestring)
    call tpstr2orb(ref_nsym,ref_nbas,typestring,nfro,nish,nras1,nras2,nras3,nssh,ndel)
    nash(:) = nras1(:)+nras2(:)+nras3(:)
    call mma_deallocate(typestring)
    ! Leon 14/6/2017 -- do not read CI vectors if NEVPT2 is attempted
    ! because for now we only support DMRG-NEVPT2
    ! if (ProgName(1:6) == 'caspt2') then
    !   if (.not. mh5_exists_dset(refwfn_id,'CI_VECTORS')) then
    !     write(u6,'(1X,A)') 'The HDF5 file does not contain CI vectors,'
    !     write(u6,'(1X,A)') 'make sure it was created by rasscf/caspt2.'
    !     call AbEnd()
    !   end if
    ! end if
    if (.not. mh5_exists_dset(refwfn_id,'MO_VECTORS')) then
      write(u6,'(1X,A)') 'The HDF5 file does not contain MO vectors,'
      write(u6,'(1X,A)') 'make sure it was created by rasscf/caspt2/nevpt2.'
      call AbEnd()
    end if
    IFQCAN = 0
    if (mh5_exists_dset(refwfn_id,'QCMAQUIS_CHECKPOINT')) then
      call qcmaquis_info_init(1,nroots,-1)
      call mh5_fetch_dset(refwfn_id,'QCMAQUIS_CHECKPOINT',qcm_group_names(1)%states)
    end if
  else
# endif
    ! Sizes in the GSLIST is counted in INTEGERS.
    ! Note that the title field in the JOBIPH file is not used for anything
    ! in this program, it is just a dummy read.
    ! Another title field is read from input a little later, it is called
    ! TITLE2. That one is printed out in PRINP_CASPT2.
    IAD15 = IADR15(1)
    call WR_RASSCF_Info(refwfn_id,2,iAd15,NACTEL,ISPIN,REF_NSYM,STSYM,NFRO,NISH,NASH,NDEL,REF_NBAS,8,BNAME,(LenIn+8)*MXORB,NCONF, &
                        HEADER,144,TITLE,4*18*mxTit,POTNUC,LROOTS,NROOTS,IROOT,MXROOT,NRAS1,NRAS2,NRAS3,NHOLE1,nElec3,IFQCAN, &
                        lWeight)
    nssh(:) = ref_nbas(:)-nfro(:)-nish(:)-nash(:)-ndel(:)
# ifdef _HDF5_
  end if
# endif
  ! the CI space of the reference (record of RASSCF): CASPT2 keeps it
  ! (GAS references: GASPT2); the other programs stop on GAS
  if (refwfn_is_h5) then
    call CI_Space_Rd_H5(refwfn_id,Found,GAS,Ref_Space)
  else
    call CI_Space_Rd_JobIph(refwfn_id,IADR15(19),Found,GAS,Ref_Space)
  end if
  if (GAS .and. (ProgName(1:6) /= 'caspt2')) call CI_No_GAS(ProgName)
  if (ProgName(1:6) /= 'caspt2') call CI_Space_Free(Ref_Space)
  GASREF = GAS
  if (nSym /= ref_nSym) then
    write(u6,*) ' Number of irreps of the reference wavefunction'
    write(u6,*) ' does not match the data on the RunFile, abort!'
    call AbEnd()
  else
    do iSym=1,nSym
      if (nBas(iSym) /= ref_nBas(iSym)) then
        write(u6,*) ' Number of basis functions of the reference'
        write(u6,*) ' wavefunction does not match the data on the'
        write(u6,*) ' RunFile, abort!'
        call AbEnd()
      end if
    end do
  end if

  ! the active partitions of the reference: the blocks of the
  ! pseudo-canonical orbitals and of the CI transformation
  NAPORB(:,:) = 0
  if (GASREF) then
    ! GAS: the active orbitals count as RAS2 (as on HDF5, MO_TYPEINDICES),
    ! the partitions come from the CI-space record
    nRas1(1:nSym) = 0
    nRas2(1:nSym) = nAsh(1:nSym)
    nRas3(1:nSym) = 0
    NAPART = Ref_Space%nPart
    NAPORB(1:NAPART,1:nSym) = transpose(Ref_Space%nOrb(1:nSym,1:NAPART))
    if (any(sum(NAPORB(1:NAPART,1:nSym),dim=1) /= nAsh(1:nSym))) &
      call SysAbendMsg('refwfn_info','the GAS partitions of the CI-space record do not match the active orbitals','')
  else
    NAPART = 3
    NAPORB(1,1:nSym) = nRas1(1:nSym)
    NAPORB(2,1:nSym) = nRas2(1:nSym)
    NAPORB(3,1:nSym) = nRas3(1:nSym)
  end if

  if (ProgName(1:6) == 'caspt2') then
    ! Weight is deallocated in PT2CLS()
    call mma_allocate(Weight,nRoots,Label='Weight')
    Weight(1:nRoots) = lWeight(1:nRoots)
  end if

end subroutine refwfn_info

!***********************************************************************
subroutine refwfn_data()
!***********************************************************************
!SVC: initialize the reference wavefunction data

  integer(kind=iwp) :: I, IAD, IAD15, ID, IDISK, II, ISNUM, IT, NEJOB, NMAYBE
  real(kind=wp) :: AEMAX, E, Root_Energies(mxRoot)
  real(kind=wp), allocatable :: ejob(:,:), tmp(:)

  if (.not. refwfn_active) then
    write(u6,*) ' refwfn not yet activated, aborting!'
    call abend()
  end if

  !---  Read the MO coefficients from HDF5/JOBIPH and store on LUONEM
  NCMO = NBSQT
  call mma_allocate(CMO_internal,NCMO,label='LCMORAS')
  CMO => CMO_Internal
# ifdef _HDF5_
  if (refwfn_is_h5) then
    call mh5_fetch_dset(refwfn_id,'MO_VECTORS',CMO)
  else
# endif
    IAD15 = IADR15(9)
    if (IFQCAN == 0) IAD15 = IADR15(2)
    call DDAFILE(refwfn_id,2,CMO,NCMO,IAD15)
# ifdef _HDF5_
  end if
# endif
  IAD1M(:) = -1
  IEOF1M = 0
  IDISK = IEOF1M
  IAD1M(1) = IDISK
  call DDAFILE(LUONEM,1,CMO,NCMO,IDISK)
  IEOF1M = IDISK

  nullify(CMO)
  call mma_deallocate(CMO_Internal)

  ! IDCIEX: Present EOF on LUCIEX.
  call mma_allocate(IDCIEX,nState,Label='IDCIEX')
  call mma_allocate(IDTCEX,nState,Label='IDTCEX')
  IDCIEX(1) = 0
  ID = IDCIEX(1)
  ! Skip when using cumulant reconstruction of (3-,) 4-RDM
  !     Leon 14/6/2017 -- do not read CI vectors if NEVPT2 is attempted
  !     because for now we only support DMRG-NEVPT2
  if (ProgName(1:6) == 'caspt2') then
    if ((.not. DoCumulant) .and. (ISCF == 0)) then
      call mma_allocate(tmp,NCONF,label='LCI')
      do I=1,NSTATE
        ISNUM = MSTATE(I)
        IDCIEX(I) = ID
#       ifdef _HDF5_
        if (refwfn_is_h5) then
          !---  Read the CI coefficients from the HDF5 file
          if (.not. DMRG) then
            call mh5_fetch_dset(refwfn_id,'CI_VECTORS',tmp,[nconf,1],[0,ISNUM-1])
          else
            ! if this is a DMRG calculation we fake the CI array,
            ! for each state we store a CI array of one element
            ! on LUCIEX with a 1.0 inside
            tmp(1) = One
            call DDAFILE(LUCIEX,1,tmp,NCONF,ID)
          end if
        else
#       endif
          !---  Read the CI coefficients from the JOBIPH file
          IDISK = IADR15(4)
          do II=1,ISNUM-1
            call DDAFILE(refwfn_id,0,tmp,NCONF,IDISK)
          end do
          call DDAFILE(refwfn_id,2,tmp,NCONF,IDISK)
#       ifdef _HDF5_
        end if
#       endif
        ! Copy selected vectors to LUCI:
        call DDAFILE(LUCIEX,1,tmp,NCONF,ID)
      end do
      ! Disk address = present EOF on LUCIEX.
      ! IDTCEX = Disk address to transformed CI.
      if (ORBIN == 'TRANSFOR') then
        ! Dummy writes:
        do II=1,NSTATE
          IDTCEX(II) = ID
          call DDAFILE(LUCIEX,0,tmp,NCONF,ID)
        end do
      else
        IDTCEX(:) = IDCIEX(:)
      end if
      call mma_deallocate(tmp)
    else
      ! If this is Closed-shell or Hi-spin SCF case
      ! Just in case...
      if ((.not. DoCumulant) .and. ((NSTATE /= 1) .or. (NCONF /= 1)) .and. (.not. DMRG)) then
        write(u6,*) ' readin_caspt2: A Closed-shell or Hi-spin SCF'
        write(u6,*) ' but nr of states is: NSTATE=',NSTATE
        write(u6,*) ' and nr of CSFs is    NCONF= ',NCONF
        write(u6,*) ' Program error?? Must stop.'
        call ABEND()
      end if
      ! This should be solved elsewhere in the code...just for now,
      ! make a write of a CI vector to LUCIEX, so other routines do not get
      ! their knickers into a twist:
      NCONF = 1
      call mma_allocate(tmp,NCONF,label='LCI')
      tmp(1) = One
      call DDAFILE(LUCIEX,1,tmp,NCONF,ID)
      call mma_deallocate(tmp)
    end if
  end if
  ! Now, the selected original CASCI expansions are on LUCIEX
  ! beginning from disk address 0.

  !SVC: read the L2ACT and LEVEL arrays
# ifdef _HDF5_
  if (refwfn_is_h5) then
    call mh5_fetch_attr(refwfn_id,'L2ACT',L2ACT)
    call mh5_fetch_attr(refwfn_id,'A2LEV',LEVEL)
  else
# endif
    IAD15 = IADR15(18)
    call IDAFILE(refwfn_id,2,L2ACT,mxAct,IAD15)
    call IDAFILE(refwfn_id,2,LEVEL,mxAct,IAD15)
# ifdef _HDF5_
  end if
# endif
  ! If not properly initiated default to incremental indexation.
  if (Level(1) == 0) Level(:) = [(iq,iq=1,size(Level,kind=iwp))]
  if (L2Act(1) == 0) L2Act(:) = [(iq,iq=1,size(L2Act,kind=iwp))]

# ifdef _HDF5_
  if (refwfn_is_h5) then
    call mh5_fetch_dset(refwfn_id,'ROOT_ENERGIES',ROOT_ENERGIES)
  else
# endif
    !PAM 2015: We will no longer recompute the RASSCF energies
    ! but just assume they can be obtained from the JOBIPH file.
    ! There is table with unknown length with all energies from
    ! all iterations (!) there.
    NEJOB = MXROOT*MXITER
    call mma_allocate(ejob,MXROOT,MXITER,label='EJOB')
    IAD = IADR15(6)
    call DDAFILE(refwfn_id,2,ejob,NEJOB,IAD)
    ! Note that there is no info on nr of iterations
    ! so we cannot know what energies to pick...
    ! Let us make a guess: The correct set of energy values in the
    ! table of energies/iteration is the last one with not all zeroes.
    NMAYBE = 0
    do IT=1,MXITER
      AEMAX = Zero
      do I=1,MXROOT
        E = ejob(I,IT)
        AEMAX = max(AEMAX,abs(E))
      end do
      if (abs(AEMAX) < 1.0e-12_wp) exit
      NMAYBE = IT
    end do
    if (NMAYBE == 0) then
      write(u6,*) ' PT2INI tried to read energies from the'
      write(u6,*) ' JOBIPH file, but could not find any.'
      call ABEND()
    end if
    ! And then put the energies into the Hamiltonian matrix,
    ! unless already filled in by the EFFE keyword
    do I=1,mxRoot
      Root_Energies(I) = ejob(I,NMAYBE)
    end do
    ! No more use for the array EJOB.
    call mma_deallocate(ejob)
# ifdef _HDF5_
  end if
# endif
  ! Leon: MSTATE(I) is initialised only in caspt2
  ! if it's initialised somewhere else, feel free to change the line below
  if (ProgName(1:6) == 'caspt2') then
    do I=1,NSTATE
      REFENE(I) = ROOT_ENERGIES(MSTATE(I))
    end do
  else
    ! since it isn't initialised, we just assume that we need the states in the
    ! same order as they're written on JobIph
    ! Apparently, nstates is also initialised in caspt2 only, but nroots is
    ! available from here, so we use nroots
    ! > stknecht: initialize nstate here nevertheless - can be used in nevpt2 initialization as well
    nstate = nroots
    refene(1:nroots) = ROOT_ENERGIES(1:nroots)
  end if

end subroutine refwfn_data

end module refwfn
