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

module gugadrt_global

use Definitions, only: wp, iwp

implicit none
private

#ifndef _I8_
integer(kind=iwp), parameter :: iintbit = 32, max_ref = 64, n16int = 2, n32int = 4
#else
integer(kind=iwp), parameter :: iintbit = 64, max_ref = 128, n16int = 1, n32int = 2
#endif
integer(kind=iwp), parameter :: max_innorb = 60, max_node = 36000, max_orb = 260

integer(kind=iwp) :: iprint, iref_occ(max_innorb,max_ref), iseg_downwei(25), iseg_sta(26), ja_sys, jb_sys, jc_sys, jd(8), &
                     jpad_upwei(41), jroute_sys, js(8), jt(8), jv, lsm_inn(max_innorb), ludrt, mxnode, n_electron, n_ref, nci_dim, &
                     ng_sm, nlsm_all(8), nlsm_bas(8), nlsm_ext(8), nlsmddel(8), nlsmedel(8), no(0:max_innorb), norb_act, norb_all, &
                     norb_dbl, norb_dz, norb_ext, norb_frz, norb_inn, ns_sm, nstart_act, nu_ad(41), nu_ae(25)
real(kind=wp) :: spin
logical(kind=iwp) :: logic_mr, logic_mrelcas
integer(kind=iwp), allocatable :: ja(:), jb(:), jj(:,:), jm(:), kk(:)

public :: iintbit, iprint, iref_occ, iseg_downwei, iseg_sta, ja, ja_sys, jb, jb_sys, jc_sys, jd, jj, jm, jpad_upwei, jroute_sys, &
          js, jt, jv, kk, logic_mr, logic_mrelcas, lsm_inn, ludrt, max_innorb, max_node, max_orb, max_ref, mxnode, n16int, n32int, &
          n_electron, n_ref, nci_dim, ng_sm, nlsm_all, nlsm_bas, nlsm_ext, nlsmddel, nlsmedel, no, norb_act, norb_all, norb_dbl, &
          norb_dz, norb_ext, norb_frz, norb_inn, ns_sm, nstart_act, nu_ad, nu_ae, spin

end module gugadrt_global
