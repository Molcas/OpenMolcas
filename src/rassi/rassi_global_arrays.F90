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
! Copyright (C) 2019, Roland Lindh                                     *
!***********************************************************************

module RASSI_GLOBAL_ARRAYS

use Definitions, only: wp, iwp

implicit none
private

integer(kind=iwp), allocatable :: JBNUM(:), LROOT(:), PART(:)
real(kind=wp), allocatable :: EIGVEC(:,:), ESHFT(:), HAM(:,:), HDIAG(:), SFDYS(:,:,:), SODYSAMPS(:,:), SODYSAMPSI(:,:), &
                              SODYSAMPSR(:,:)

public :: EIGVEC, ESHFT, HAM, HDIAG, JBNUM, LROOT, PART, SFDYS, SODYSAMPS, SODYSAMPSI, SODYSAMPSR

end module RASSI_GLOBAL_ARRAYS
