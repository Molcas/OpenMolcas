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
! Copyright (C) 2020, Chen Zhou                                        *
!***********************************************************************
! 2023, Matthew R. Hennefarth - modified to modern fortran             *
!***********************************************************************

module write_pdft_job

use Molcas, only: MxRoot
use RASDim, only: MxIter
use BLAS_wrappers, only: dgemm_
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
private

public :: writejob

contains

!> @brief Write energy and rotation matrix to JobIph or h5
!>
!> @author Matthew R. Hennefarth
!>
!> @param[in] e_states final PDFT energy for each state
!> @param[in] nstates number of states
!> @param[in] si_pdft Optional orthonormal eigenvectors to diagonalize effective Hamiltonian
subroutine writejob(e_states,nstates,si_pdft)

  integer(kind=iwp), intent(in) :: nstates
  real(kind=wp), intent(in) :: e_states(nstates)
  real(kind=wp), optional, intent(in) :: si_pdft(nstates,nstates)
  integer(kind=iwp) :: i, j
  real(kind=wp) :: energy(mxroot*mxiter)

  ! get energies
  energy(:) = Zero
  do i=1,mxIter
    do j=1,nstates
      energy(mxRoot*(i-1)+j) = e_states(j)
    end do
  end do

  call save_energies(energy)

  if (present(si_pdft)) call save_ci(si_pdft,nstates)

end subroutine writejob

!> @brief Save energies to wavefunction file
!>
!> @author Matthew R. Hennefarth
!>
!> @param[in] e_states state energies
subroutine save_energies(e_states)

  use rasscf_files, only: jobiph
# ifdef _HDF5_
  use mcpdft_input, only: mcpdft_options
  use mh5, only: mh5_close_file, mh5_open_attr, mh5_open_dset, mh5_open_file_rw, mh5_put_attr, mh5_put_dset
# endif

# include "intent.fh"

  real(kind=wp), intent(_IN_) :: e_states(:)
  integer(kind=iwp) :: adr19(15), disk
# ifdef _HDF5_
  integer(kind=iwp) :: module_name, refwfn_id, wfn_energy
  character(len=8) :: module_label
# endif

# ifdef _HDF5_
  if (mcpdft_options%is_hdf5_wfn) then
    module_label = 'MCPDFT'
    if (mcpdft_options%mspdft) module_label = 'MSPDFT'
    if (mcpdft_options%lpdft) module_label = 'LPDFT'
    refwfn_id = mh5_open_file_rw(mcpdft_options%wfn_file)
    module_name = mh5_open_attr(refwfn_id,'MOLCAS_MODULE')
    call mh5_put_attr(module_name,trim(module_label))
    wfn_energy = mh5_open_dset(refwfn_id,'ROOT_ENERGIES')
    call mh5_put_dset(wfn_energy,e_states)
    call mh5_close_file(refwfn_id)
  else
# endif
    adr19(:) = 0
    disk = 0
    call iDaFile(JOBIPH,2,adr19,15,disk)
    disk = adr19(6)
    call DDaFile(jobiph,1,e_states,size(e_states),disk)
# ifdef _HDF5_
  end if
# endif

end subroutine save_energies

!> @brief Save MSPDFT final eigenvectors to wavefunction file
!>
!> @author Matthew R. Hennefarth
!>
!> @param[in] si_pdft Rotation matrix to final eigenstate basis
!> @param[in] nstates number of states
subroutine save_ci(si_pdft,nstates)

  use rasscf_files, only: jobiph
  use rasscf_global, only: nconf
# ifdef _HDF5_
  use mcpdft_input, only: mcpdft_options
  use mh5, only: mh5_close_file, mh5_fetch_dset, mh5_open_dset, mh5_open_file_rw, mh5_put_dset
# endif
  use stdalloc, only: mma_allocate, mma_deallocate

  integer(kind=iwp), intent(in) :: nstates
  real(kind=wp), intent(in) :: si_pdft(nstates,nstates)
  integer(kind=iwp) :: ad19, adr19(30), disk, state
# ifdef _HDF5_
  integer(kind=iwp) :: refwfn_id, wfn_cicoef
# endif
  real(kind=wp), allocatable :: ci_rot(:,:), tCI(:,:)

  adr19(:) = 0

  call mma_allocate(tCI,nconf,nstates,label='tCI')
  call mma_allocate(ci_rot,nconf,nstates,label='CI_Rot')

# ifdef _HDF5_
  if (mcpdft_options%is_hdf5_wfn) then
    refwfn_id = mh5_open_file_rw(mcpdft_options%wfn_file)
    call mh5_fetch_dset(refwfn_id,'CI_VECTORS',tCI)
  else
# endif
    ad19 = 0
    call iDaFile(JOBIPH,2,adr19,15,ad19)
    disk = adr19(4)
    do state=1,nstates
      call DDafile(jobiph,2,tCI(:,state),nconf,disk)
    end do
# ifdef _HDF5_
  end if
# endif

  call dgemm_('n','n',nconf,nstates,nstates,One,tCI,nconf,si_pdft,nstates,Zero,ci_rot,nconf)

# ifdef _HDF5_
  if (mcpdft_options%is_hdf5_wfn) then
    wfn_cicoef = mh5_open_dset(refwfn_id,'CI_VECTORS')
    call mh5_put_dset(wfn_cicoef,ci_rot)
    call mh5_close_file(refwfn_id)
  else
# endif
    disk = adr19(4)
    do state=1,nstates
      call DDafile(jobiph,1,ci_rot(:,state),nconf,disk)
    end do
# ifdef _HDF5_
  end if
# endif

  call mma_deallocate(ci_rot)
  call mma_deallocate(tCI)

end subroutine save_ci

end module write_pdft_job
