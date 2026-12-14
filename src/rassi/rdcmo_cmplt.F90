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

subroutine RDCMO_CMPLT(JOB,CMO)
! as RDCMO_RASSI, but returns all orbitals, i.e. the complete square blocks (NBSQ elements)

use rassi_aux, only: ipglob
use Cntrl, only: IDCMO, iTOC15, JBNAME, LuIph, NJOB
use rassi_data, only: NBSQ
#ifdef _HDF5_
use mh5, only: mh5_close_file, mh5_fetch_dset, mh5_is_hdf5, mh5_open_file_r
#endif
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: JOB
real(kind=wp), intent(out) :: CMO(NBSQ)
integer(kind=iwp) :: IAD, IDISK
#ifdef _HDF5_
integer(kind=iwp) :: refwfn_id
#endif

if ((JOB < 1) .or. (JOB > NJOB)) then
  write(u6,*) ' RDCMO_CMPLT: Invalid JOB parameter.'
  write(u6,*) ' JOB, NJOB:',JOB,NJOB
  call ABEND()
end if
if (IPGLOB >= 4) write(u6,*) ' RDCMO_CMPLT called for file '//trim(JBNAME(JOB))
! READ ORBITAL COEFFICIENTS FROM INTERFACE. ORIGINALLY ALL
! CMO COEFFS, INCLUDING VIRTUALS, WERE WRITTEN CONTIGUOUSLY.

#ifdef _HDF5_
if (mh5_is_hdf5(jbname(job))) then
  !*********************************************************************
  !
  ! For HDF5 formatted job files
  !
  !*********************************************************************
  refwfn_id = mh5_open_file_r(jbname(job))
  call mh5_fetch_dset(refwfn_id,'MO_VECTORS',CMO)
  call mh5_close_file(refwfn_id)
else
#endif
  !*********************************************************************
  !
  ! For JOBIPH/JOBMIX formatted job files
  !
  !*********************************************************************
  call DANAME(LUIPH,JBNAME(JOB))
  IAD = 0
  call IDAFILE(LUIPH,2,ITOC15,30,IAD)
  IDISK = IDCMO(JOB)
  call DDAFILE(LUIPH,2,CMO,NBSQ,IDISK)
  call DACLOS(LUIPH)
#ifdef _HDF5_
end if
!***********************************************************************
#endif

if (IPGLOB >= 5) then
  write(u6,*) ' NBSQ=',NBSQ
  write(u6,'(1x,5f16.8)') CMO(:)
end if

end subroutine RDCMO_CMPLT
