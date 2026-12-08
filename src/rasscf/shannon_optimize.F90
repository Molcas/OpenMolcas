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
! Copyright (C) 2026, Roland Lindh                                     *
!***********************************************************************

!> Post-convergence rotation of the active orbitals to the most compact CSF
!> representation (keyword SHANnon): minimize I_tot(CSF) = sum_p s_CSF(p) by
!> Jacobi sweeps over the rotations that leave the energy invariant (same
!> symmetry, same RAS/GAS space), with the orbital order of the graph fixed.
!>
!> One pair: phi'_s = cos(t) phi_s + sin(t) phi_r, phi'_r = cos(t) phi_r -
!> sin(t) phi_s, i.e. phi' = phi exp(K), K(r,s) = -K(s,r) = t. The CI vector
!> in the rotated orbitals is Psi(t) = exp(-t A) Psi, A = E_rs - E_sr. The
!> spectrum of A is {0, +-i, +-2i}, so
!>   Psi(t) = sum_{k=0}^{4} c_k(t) A^k Psi,
!>   c0 = 1, c2 = (cos 2t - 16 cos t + 15)/12, c4 = cos t - 1 + c2,
!>   c3 = (sin(2t)/2 - sin t)/3, c1 = -sin t + c3,
!> exactly, for every t (t = pi/2 is the permutation of the two orbitals).
!> With sigma_k = A^k Psi (eight E_pq actions) and the 15 label-resolved
!> products M_kl(x,p) = sum_CSF P_x(p) sigma_k sigma_l, w_x(p)(t) and
!> I_tot(t) follow for every t at O(n) cost: exact line search over [0,pi).
!>
!> After the sweeps the accumulated rotation is applied to the original CI
!> vector with TRACI (TRACI_LT + CI_Lib_Transform, as in TRACI_MASTER); products
!> with small LU pivots (PAMTMT does not pivot) are split. The TRACI vector
!> is compared with the closed-form one, the wave function is analysed in the
!> new orbitals, and the orbitals are written to $Project.ShaOrb.
!>
!> Shannon_Core does the work; iMode = 0 (post convergence, Shannon_Optimize):
!> start from the given orbitals (or, after a tracked CASSCF, from the tracked
!> orbitals of the last macro-iteration), analyse and write ShaOrb; iMode = 2
!> (tracking step of a CASSCF macro-iteration): a single sweep, each pair
!> rotation restricted to |t| <= TCap (no swaps), quiet; iMode = 4: tracking
!> step near convergence, the full line search over [0,pi) (exchanges allowed)
!> and sweeps to convergence, quiet; iMode = 3: as 0,
!> but quiet and nothing written (to compare the starts); iMode = 1 (start
!> of the CASSCF, Shannon_Start): Pipek-Mezey localization of the active
!> orbitals within each energy-invariant block first (exact pair maximization
!> of sum_A Q_A^2, Mulliken charges on the symmetry-unique centres), then the
!> Shannon sweeps; nothing is written. Both return the rotated CI vector (file
!> order), the new CMO and the active rotation U (phi' = phi U).

subroutine Shannon_Optimize(iState,ISYCI,CI,nConf,CMO)

use CI_Lib_Info, only: CI_Lib_Space
use Shannon_Monitor, only: CISha, CMOTrk, HaveTrk, Shannon_Print, SpD, SpG, StepStat, TrackOnly, TrN, USha
use Orbital_Spaces, only: NTOT2
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: iState, ISYCI, nConf
real(kind=wp), intent(in) :: CI(nConf), CMO(NTOT2)
real(kind=wp) :: INat, ITrk
real(kind=wp), allocatable :: CINew(:), CMONew(:), UNew(:)

call Shannon_Print()
call mma_allocate(CINew,nConf,Label='CINew')
call mma_allocate(CMONew,NTOT2,Label='CMONew')
call mma_allocate(UNew,max(1,CI_Lib_Space(iState)%nLev**2),Label='UNew')
! after a tracked CASSCF: the optimization from the tracked orbitals and from
! the natural orbitals can end in different minima; keep the lower one
if (HaveTrk .and. (.not. TrackOnly)) then
  call Shannon_Core(iState,ISYCI,CI,nConf,CMO,3,CINew,CMONew,UNew)
  ITrk = StepStat(2)
  HaveTrk = .false.
  call Shannon_Core(iState,ISYCI,CI,nConf,CMO,3,CINew,CMONew,UNew)
  INat = StepStat(2)
  HaveTrk = (ITrk <= INat)
  write(u6,*)
  write(u6,'(6X,A,F15.8,A,F15.8,A)') 'SHANnon: ShaOrb optimum from the tracked orbitals',ITrk,', from the natural orbitals',INat, &
                                     merge(' -> tracked',' -> natural',HaveTrk)
end if
call Shannon_Core(iState,ISYCI,CI,nConf,CMO,0,CINew,CMONew,UNew)
if (allocated(CMOTrk)) call mma_deallocate(CMOTrk)
call mma_deallocate(SpG,safe='*')
call mma_deallocate(SpD,safe='*')
! CITRuncation: keep the optimum for the truncated CI test in the Shannon orbitals
if (allocated(TrN)) then
  call mma_deallocate(CISha,safe='*')
  call mma_deallocate(USha,safe='*')
  call mma_allocate(CISha,nConf,Label='CISha')
  call mma_allocate(USha,size(UNew,kind=iwp),Label='USha')
  CISha(:) = CINew(:)
  USha(:) = UNew(:)
end if
HaveTrk = .false.
call mma_deallocate(UNew)
call mma_deallocate(CMONew)
call mma_deallocate(CINew)

end subroutine Shannon_Optimize
