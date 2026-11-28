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
! Copyright (C) 2019,2026, Roland Lindh                                *
!***********************************************************************

!> Tables of the Slater-determinant CI of RASSI (rassi_sd_util): the
!> local CI backend of RASSI, kept apart so that it can be dropped once
!> RASSI works through the generic CI library (ci_lib_util).
module RASSI_SD_Data

use Definitions, only: wp, iwp

implicit none
private

!> Number of bits per MORS occupation word (substring tables)
integer(kind=iwp), parameter :: MORSBITS = 8
!> Hash table of the configuration tables: multiplier and size
integer(kind=iwp), parameter :: MULT = 37, NHASH = 997
!> Print level of the backend (set by RASSI from its global print level)
integer(kind=iwp) :: SD_Print = 0

! Tables shared by bra and ket:
!   OrbTab: active spin-orbital table (NEWORBTAB)
!   SSTAB:  substring table, substring types by population, MS2 and symmetry (NEWSSTAB)
!   FSBARR: FS-block array of the vertex table (MKVERTAB)
integer(kind=iwp), allocatable :: FSBARR(:), OrbTab(:), SSTAB(:)
! Tables of the bra (1) and ket (2) wave functions; TARGET: the builders
! fill them through a pointer to the bra or ket table
!   CNFTAB1/2: configuration tables (NEWCNFTAB)
!   REST1/2:   RAS restriction (GAS) tables (NEWGASTAB)
!   FSBTAB1/2: FS-block tables of the determinant spaces (NEWFSBTAB)
!   FSBANN1-4: work slots for the FS-block tables FSBOP makes (a space after
!              one spin-orbital annihilation or creation)
!   SPNTAB1/2: spin-coupling tables (NEWSCTAB)
!   TRANS1/2:  CSF -> determinant spin-coupling coefficients (NEWSCTAB)
integer(kind=iwp), allocatable, target :: CNFTAB1(:), CNFTAB2(:), FSBANN1(:), FSBANN2(:), FSBANN3(:), FSBANN4(:), FSBTAB1(:), &
                                          FSBTAB2(:), REST1(:), REST2(:), SPNTAB1(:), SPNTAB2(:)
real(kind=wp), allocatable, target :: TRANS1(:), TRANS2(:)

public :: CNFTAB1, CNFTAB2, FSBANN1, FSBANN2, FSBANN3, FSBANN4, FSBARR, FSBTAB1, FSBTAB2, MORSBITS, MULT, NHASH, OrbTab, REST1, &
          REST2, SD_Print, SPNTAB1, SPNTAB2, SSTAB, TRANS1, TRANS2

end module RASSI_SD_Data
