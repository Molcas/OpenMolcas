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

#include "macros.fh"

module RASWfn

use Index_Functions, only: nTri_Elem
use Definitions, only: iwp

implicit none
private

integer(kind=iwp) :: wfn_basfns, wfn_cicoef, wfn_dens, wfn_energy, wfn_fileid, wfn_iter, wfn_mocoef, wfn_occnum, wfn_orbene, &
                     wfn_ovlmat, wfn_spindens, wfn_supsym, wfn_transdens, wfn_transsdens
integer(kind=iwp) :: wfn_dmrg_checkpoint

public :: cre_raswfn, wfn_basfns, wfn_cicoef, wfn_dens, wfn_energy, wfn_fileid, wfn_iter, wfn_mocoef, wfn_occnum, wfn_orbene, &
          wfn_ovlmat, wfn_spindens, wfn_supsym, wfn_transdens, wfn_transsdens
public :: wfn_dmrg_checkpoint

contains

subroutine cre_raswfn(With_CI_Vectors,With_State_Files)
! SVC: Create a wavefunction file. If another .wfn file already
! exists, it will be overwritten.
# ifdef _HDF5_

  use mh5, only: mh5_close_dset, mh5_create_attr_int, mh5_create_dset_int, mh5_create_dset_real, mh5_create_dset_str, &
                 mh5_create_file, mh5_init_attr, mh5_put_dset
  use sxci, only: IDXCI, IDXSX
  use CI_Input, only: iDoGAS, IGSOCCX, NGAS, NGSSH
  use input_ras, only: Key
  use Orbital_Spaces, only: NBAS, NDEL, NFRO, NISH, NSSH, NSYM, NSYM, NTOT, NTOT2
  use CI_Input, only: ISPIN, NACTEL, NELEC3, NHOLE1, NRS1, NRS2, NRS3, STSYM
  use rasscf_global, only: NCONF, NDET
  use CI_Lib_Info, only: CI_Lib_Space
  use CI_Lib_States, only: CI_Space_Rec_Len, CI_Space_To_Rec
  use Molcas, only: MxAct, MxSym
  use rasscf_global, only: IROOT, IXSYM, LROOTS, NAC, NROOTS, WEIGHT
  use stdalloc, only: mma_allocate, mma_deallocate

  implicit none
  logical(kind=iwp), intent(in) :: With_CI_Vectors, With_State_Files
  integer(kind=iwp) :: dsetid, NTMP1(mxsym), NTMP2(mxsym), NTMP3(mxsym), SpaceRec(CI_Space_Rec_Len)
  logical(kind=iwp) :: HaveSpace
  character, allocatable :: typestring(:)
  integer(kind=iwp), parameter :: istate = 1

  ! create a new wavefunction file!
  wfn_fileid = mh5_create_file('RASWFN')

  ! set module type
  call mh5_init_attr(wfn_fileid,'MOLCAS_MODULE','RASSCF')

  ! copy basic molecular information to the HDF5 file
  call run2h5_molinfo(wfn_fileid)
  call one2h5_ovlmat(wfn_fileid,nsym,nbas)
  call one2h5_fckint(wfn_fileid,nsym,nbas)
  call one2h5_crtmom(wfn_fileid,nsym,nbas)

  ! set wavefunction type
  if (iDoGAS) then
    call mh5_init_attr(wfn_fileid,'CI_TYPE','GAS')
  else if (CI_Lib_Space(istate)%nRsPrt == 1) then
    ! one partition: CAS (IFRAS also counts the irreps with active orbitals)
    call mh5_init_attr(wfn_fileid,'CI_TYPE','CAS')
  else
    call mh5_init_attr(wfn_fileid,'CI_TYPE','RAS')
  end if

  ! general wavefunction attributes
  call mh5_init_attr(wfn_fileid,'SPINMULT',iSpin)
  call mh5_init_attr(wfn_fileid,'LSYM',stSym)
  call mh5_init_attr(wfn_fileid,'NACTEL',nActEl)
  call mh5_init_attr(wfn_fileid,'NHOLE1',nHole1)
  call mh5_init_attr(wfn_fileid,'NELEC3',nElec3)
  call mh5_init_attr(wfn_fileid,'NCONF',nConf)
  call mh5_init_attr(wfn_fileid,'NSTATES',nRoots)
  call mh5_init_attr(wfn_fileid,'NROOTS',lRoots)
  call mh5_init_attr(wfn_fileid,'NDET',nDet)

  call mh5_init_attr(wfn_fileid,'L2ACT',1,[mxAct],IDXSX)
  ! the CI space (partitions, electron bounds, HEXS/DEXS, GAS flag)
  call CI_Space_To_Rec(istate,iDoGAS,CI_Space_Rec_Len,SpaceRec,HaveSpace)
  if (HaveSpace) call mh5_init_attr(wfn_fileid,'CI_SPACE',1,[CI_Space_Rec_Len],SpaceRec)
  call mh5_init_attr(wfn_fileid,'A2LEV',1,[mxAct],IDXCI)

  ! the split graph (Shavitt graph) of the CSF space, which fixes the CSF order of CI_VECTORS, follows from SPINMULT, LSYM,
  ! NACTEL, the active orbitals (MO_TYPEINDICES), the RAS (NHOLE1, NELEC3) or GAS (GAS_*) restrictions and the level order
  ! (L2ACT); the midlevel is the one chosen by SGUGA (MKMID)
  if (CI_Lib_Space(istate)%MidLev > 0) call mh5_init_attr(wfn_fileid,'MIDLEVEL',CI_Lib_Space(istate)%MidLev)

  ! GAS restrictions
  if (iDoGAS) then
    dsetid = mh5_create_dset_int(wfn_fileid,'GAS_ORBITALS',2,[NSYM,NGAS])
    call mh5_init_attr(dsetid,'DESCRIPTION','Number of active orbitals of each irrep in each GAS space, arranged as '// &
                       'blocks of size [NSYM], one for each GAS space')
    call mh5_put_dset(dsetid,pack(transpose(NGSSH(1:NGAS,1:NSYM)),.true.))
    call mh5_close_dset(dsetid)
    dsetid = mh5_create_dset_int(wfn_fileid,'GAS_MIN_ELECTRONS',1,[NGAS])
    call mh5_init_attr(dsetid,'DESCRIPTION','Minimum number of electrons in the GAS spaces 1..k together, for each k')
    call mh5_put_dset(dsetid,IGSOCCX(1:NGAS,1))
    call mh5_close_dset(dsetid)
    dsetid = mh5_create_dset_int(wfn_fileid,'GAS_MAX_ELECTRONS',1,[NGAS])
    call mh5_init_attr(dsetid,'DESCRIPTION','Maximum number of electrons in the GAS spaces 1..k together, for each k')
    call mh5_put_dset(dsetid,IGSOCCX(1:NGAS,2))
    call mh5_close_dset(dsetid)
  end if

  ! iteration(s)
  wfn_iter = mh5_create_attr_int(wfn_fileid,'RASSCF_ITERATIONS')

  ! molecular orbital type index
  if (iDoGAS) then
    NTMP1(:) = 0
    NTMP2(:) = sum(NGSSH(1:NGAS,:),dim=1)
    NTMP3(:) = 0
  else
    NTMP1(:) = NRS1(:)
    NTMP2(:) = NRS2(:)
    NTMP3(:) = NRS3(:)
  end if
  call mma_allocate(typestring,ntot)
  call orb2tpstr(NSYM,NBAS,NFRO,NISH,NTMP1,NTMP2,NTMP3,NSSH,NDEL,typestring)
  dsetid = mh5_create_dset_str(wfn_fileid,'MO_TYPEINDICES',1,[NTOT],1)
  call mh5_init_attr(dsetid,'DESCRIPTION','Type index of the molecular orbitals arranged as blocks of size [NBAS(i)], i=1,#irreps')
  call mh5_put_dset(dsetid,typestring)
  call mma_deallocate(typestring)
  call mh5_close_dset(dsetid)

  ! roots
  call mh5_init_attr(wfn_fileid,'STATE_ROOTID',1,[nRoots],iRoot)
  call mh5_init_attr(wfn_fileid,'STATE_WEIGHT',1,[nRoots],Weight)

  ! energy (for each CI root)
  wfn_energy = mh5_create_dset_real(wfn_fileid,'ROOT_ENERGIES',1,[lRoots])
  call mh5_init_attr(wfn_energy,'DESCRIPTION','Energy for each root in the CI, arranged as array of [NROOTS]')

  ! molecular orbital coefficients
  wfn_mocoef = mh5_create_dset_real(wfn_fileid,'MO_VECTORS',1,[NTOT2])
  call mh5_init_attr(wfn_mocoef,'DESCRIPTION','Coefficients of the average orbitals, arranged as blocks of size '// &
                     '[NBAS(i)**2], i=1,#irreps')

  ! molecular orbital occupation numbers
  wfn_occnum = mh5_create_dset_real(wfn_fileid,'MO_OCCUPATIONS',1,[NTOT])
  call mh5_init_attr(wfn_occnum,'DESCRIPTION','Occupation numbers of the average orbitals arranged as blocks of size '// &
                     '[NBAS(i)], i=1,#irreps')

  ! molecular orbital energies
  wfn_orbene = mh5_create_dset_real(wfn_fileid,'MO_ENERGIES',1,[NTOT])
  call mh5_init_attr(wfn_orbene,'DESCRIPTION','Orbital energies of the average orbitals arranged as blocks of size '// &
                     '[NBAS(i)], i=1,#irreps')

  ! molecular orbital symmetry irreps
  wfn_supsym = mh5_create_dset_int(wfn_fileid,'SUPSYM_IRREP_INDICES',1,[NTOT])
  call mh5_init_attr(wfn_supsym,'DESCRIPTION','Supersymmetry ID of the average orbitals arranged as blocks of size '// &
                     '[NBAS(i)], i=1,#irreps')
  call mh5_put_dset(wfn_supsym,IXSYM)

  ! CI data for each root

  if (With_CI_Vectors) then

    wfn_cicoef = mh5_create_dset_real(wfn_fileid,'CI_VECTORS',2,[nConf,lRoots])
    call mh5_init_attr(wfn_cicoef,'DESCRIPTION','Coefficients of configuration state functions in Split-GUGA ordering, size '// &
                       '[NCONF] for each root in NROOTS: [NROOTS,NCONF].')
  end if

  ! density matrices for each root
  wfn_dens = mh5_create_dset_real(wfn_fileid,'DENSITY_MATRIX',3,[NAC,NAC,lRoots])
  call mh5_init_attr(wfn_dens,'DESCRIPTION','active 1-body density matrix, size [NAC,NAC] for each root in NROOTS: '// &
                     '[NROOTS,NAC,NAC].')

  wfn_spindens = mh5_create_dset_real(wfn_fileid,'SPINDENSITY_MATRIX',3,[NAC,NAC,lRoots])
  call mh5_init_attr(wfn_spindens,'DESCRIPTION','active 1-body spin density matrix, size [NAC,NAC] for each root in NROOTS: '// &
                     '[NROOTS,NAC,NAC].')

  if (Key('TDM')) then
    wfn_transdens = mh5_create_dset_real(wfn_fileid,'TRANSITION_DENSITY_MATRIX',3,[NAC,NAC,nTri_Elem(lRoots-1)])
    call mh5_init_attr(wfn_transdens,'DESCRIPTION','active 1-body transition density matrix, size [NAC,NAC] for each pair of '// &
                       'roots in NROOTS: [NROOTS*(NROOTS-1)/2,NAC,NAC].')

    if (iSpin > 1) then
      wfn_transsdens = mh5_create_dset_real(wfn_fileid,'TRANSITION_SPIN_DENSITY_MATRIX',3,[NAC,NAC,nTri_Elem(lRoots-1)])
      call mh5_init_attr(wfn_transsdens,'DESCRIPTION','active 1-body transition spin density matrix, size [NAC,NAC] for each '// &
                         'pair of roots in NROOTS: [NAC,NAC,NROOTS*(NROOTS-1)/2].')
    end if
  end if

  if (With_State_Files) then
    ! Leon 1/12/2016: Add the name of the file of each state (QCMaquis checkpoint) to the wave function file
    ! maximum allowed filename length is equal to MH5_MAX_LBL_LEN=256
    wfn_dmrg_checkpoint = mh5_create_dset_str(wfn_fileid,'QCMAQUIS_CHECKPOINT',1,[lRoots],256)
    call mh5_init_attr(wfn_dmrg_checkpoint,'DESCRIPTION','QCMaquis checkpoint directory names for each root in [NROOTS].')
  end if

# else
  logical(kind=iwp), intent(in) :: With_CI_Vectors, With_State_Files
  unused_var(With_CI_Vectors)
  unused_var(With_State_Files)
# endif
end subroutine cre_raswfn

end module RASWfn
