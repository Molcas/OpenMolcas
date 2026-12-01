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

#include "intent.fh"

module Shannon_Start_Mod

implicit none
private

public :: Shannon_Restored, Shannon_Start

contains

!> SHANnon in the CASSCF macro-iterations. Once the energy has settled
!> (|E - E(previous)| < ThrStart, not before the second iteration), after the super-CI step the
!> active orbitals are replaced by Shannon orbitals started from Pipek-Mezey
!> localized orbitals (Shannon_Core, iMode = 1). The CI vector on JOBIPH (the
!> start vector of the next CI) is transformed with TRACI, the orbitals on
!> JOBIPH and the active density matrix DMAT (MO basis, symmetry-blocked as after the CI step) follow
!> the same rotation, so the AO density D1A computed from them afterwards is
!> unchanged. The energy is invariant: only rotations within the same
!> symmetry and RAS/GAS space are used. Single root only.
!> In the later macro-iterations (step 2) the orbitals track the minimum of
!> I_tot of the current CI vector: one Jacobi sweep with each pair angle
!> restricted to |t| <= 15 deg (no swaps; Shannon_Core, iMode = 2), applied
!> in the same way. The compactness of the CI vector is recorded
!> (Shannon_Monitor) and printed with the final analysis; the tracked
!> orbitals are kept (CMOTrk) as the start of the final ShaOrb optimization.
!> Near convergence (|E - E(previous iteration)| < ThrExch) the step is the
!> full optimization instead (iMode = 4: line search over [0,pi), so orbital
!> exchanges are taken when they lower I_tot, sweeps to convergence); with
!> TRACk the capped sweep is repeated (at most MxRep times) only while the
!> previous sweep reached the cap.
subroutine Shannon_Start(CMO,OCC,DMAT,nConf,Iter)

  use Shannon_Monitor, only: TShan
  use Orbital_Spaces, only: NTOT, NTOT2
  use rasscf_global, only: NACPAR
  use Constants, only: Zero
  use Definitions, only: wp, iwp

  real(kind=wp), intent(inout) :: CMO(NTOT2), DMAT(NACPAR)
  real(kind=wp), intent(_IN_) :: OCC(NTOT)
  integer(kind=iwp), intent(in) :: nConf, Iter
  integer(kind=iwp) :: c0, c1, cr

  if (Iter == 1) TShan = Zero
  call system_clock(c0,cr)
  call Shannon_Start_Step(CMO,OCC,DMAT,nConf,Iter)
  call system_clock(c1)
  TShan = TShan+real(c1-c0,kind=wp)/real(max(cr,1_iwp),kind=wp)

end subroutine Shannon_Start

!> One SHANnon step of a macro-iteration (see Shannon_Start).
subroutine Shannon_Start_Step(CMO,OCC,DMAT,nConf,Iter)

  use CI_Lib_Info, only: CI_Lib_Space
  use CI_Lib_Checks, only: CI_Basis_To_File, CI_File_To_Basis
  use Shannon_Optimize_Mod, only: Shannon_Core
  use MCSCF_Optimizer, only: SX_Reset_QN
  use Shannon_Monitor, only: CMOTrk, EPrev, HaveTrk, ShanMode, Shannon_Record, SpD, SpG, Started, StepStat, TrackOnly, TrkConv
  use wadr, only: PMAT
  use CI_Input, only: NACTEL, STSYM
  use Index_Functions, only: iTri
  use input_ras, only: Key
  use rasscf_global, only: ECAS, IADR15, lRoots, NACPAR
  use rasscf_files, only: JOBIPH
  use Orbital_Spaces, only: NTOT, NTOT2
# ifdef _HDF5_
  use mh5, only: mh5_put_dset
  use RASWfn, only: wfn_mocoef
# endif
  use BLAS_wrappers, only: dgemm_
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: Zero, One, Half
  use Definitions, only: wp, iwp, u6

  real(kind=wp), intent(inout) :: CMO(NTOT2), DMAT(NACPAR)
  real(kind=wp), intent(_IN_) :: OCC(NTOT)
  integer(kind=iwp), intent(in) :: nConf, Iter
  integer(kind=iwp) :: a, b, i, iDisk, iMode, j, nLev, nRep
  real(kind=wp) :: x
  character(len=40) :: Tag
  real(kind=wp), allocatable :: CIb(:), CIf(:), CIn(:), CMOn(:), CMOr(:), Dsq(:,:), DU(:,:), U(:,:), Uc(:,:), Ur(:,:)
  integer(kind=iwp), parameter :: iState = 1, MxRep = 5
  ! TrkTol: slack (deg) of the test whether a sweep reached the cap TrkCap; ThrZero: smaller elements of U^T D U are zeroed
  real(kind=wp), parameter :: ThrExch = 1.0e-4_wp, ThrStart = 1.0e-3_wp, ThrTrk = 1.0e-2_wp, ThrZero = 1.0e-14_wp, &
                              TrkCap = 15.0_wp, TrkTol = 1.0e-8_wp

  if (Iter == 1) then
    Started = .false.
    TrackOnly = Key('TRAC')
    TrkConv = .not. TrackOnly
    ! TRACk schedules: 3 (default) no steps in the macro-iterations, the final step a rotation minimizing the
    ! spatial entropy from the RDMs of the last macro-iteration; 1 (TRPOlish) no steps in the macro-iterations,
    ! the final CSF optimization starts from the orbitals of the last macro-iteration; 0 (TRSWeeps) tracking
    ! sweeps in every macro-iteration
    ShanMode = 0
    if (TrackOnly) then
      ShanMode = 3
      if (Key('TRPO')) ShanMode = 1
      if (Key('TRSW')) ShanMode = 0
      if (ShanMode /= 0) TrkConv = .true.
    end if
  end if
  if (lRoots /= 1) TrkConv = .true.
  if (lRoots /= 1) then
    if (Iter == 1) write(u6,'(6X,A)') 'SHANnon: the starting orbitals are optimized for a single root only; skipped.'
    return
  end if
  nLev = CI_Lib_Space(iState)%nLev
  if (nLev < 2) then
    TrkConv = .true.
    return
  end if

  ! TRACk (TRPOlish and the default): keep the current orbitals as the start of the final optimization; no step.
  ! TRACk default: also the active 1- and 2-RDM of this iteration (in these orbitals), for the final rotation to the
  ! minimum of the spatial entropy
  if ((ShanMode == 1) .or. (ShanMode == 3)) then
    if (.not. allocated(CMOTrk)) call mma_allocate(CMOTrk,NTOT2,Label='CMOTrk')
    CMOTrk(1:NTOT2) = CMO(1:NTOT2)
    HaveTrk = .true.
    EPrev = ECAS
    if (ShanMode == 3) then
      call mma_deallocate(SpG,safe='*')
      call mma_deallocate(SpD,safe='*')
      call Spatial_RDMs()
    end if
    return
  end if

  call mma_allocate(CIb,nConf,Label='CIb')
  call mma_allocate(CIf,nConf,Label='CIf')
  call mma_allocate(CIn,nConf,Label='CIn')
  call mma_allocate(CMOn,NTOT2,Label='CMOn')
  call mma_allocate(U,nLev,nLev,Label='U')

  ! the CI vector of this iteration (basis of the CI back end) -> file order
  iDisk = IADR15(4)
  call DDafile(JOBIPH,2,CIb,nConf,iDisk)
  call CI_Basis_To_File(iState,STSYM,nConf,CIb,CIf)

  if (TrackOnly .and. (Iter > 1)) Started = .true.
  if (.not. Started) then
    ! step 1 (Pipek-Mezey + full Shannon optimization) once the energy has settled: the
    ! transformed CI vector is then a good start for the Davidson solver of the next
    ! iteration (from a poor vector in localized orbitals it can converge to an excited state)
    if ((Iter == 1) .or. (abs(ECAS-EPrev) >= ThrStart)) then
      call Shannon_Record(iState,STSYM,CIf,nConf,Iter,'(before the start)')
      EPrev = ECAS
      call mma_deallocate(U)
      call mma_deallocate(CMOn)
      call mma_deallocate(CIn)
      call mma_deallocate(CIf)
      call mma_deallocate(CIb)
      return
    end if
    call Shannon_Core(iState,STSYM,CIf,nConf,CMO,1,CIn,CMOn,U)
    Tag = 'PM + Shannon (start of the next CI)'
    Started = .true.
    SX_Reset_QN = .true.
  else
    ! step 2: one small tracking rotation; near convergence with exchanges.
    ! TRACk: one capped sweep; near convergence the sweep is repeated (at most MxRep sweeps)
    ! while the previous one reached the cap, i.e. while the minimum is still far away.
    ! Repeating every sweep to convergence costs as much as the CI for large spaces, a single
    ! sweep delays the convergence by one macro-iteration per 15 deg still to go.
    if (TrackOnly) then
      iMode = 2
    else
      iMode = merge(4,2,abs(ECAS-EPrev) < ThrExch)
    end if
    call Shannon_Core(iState,STSYM,CIf,nConf,CMO,iMode,CIn,CMOn,U)
    nRep = 1
    if (TrackOnly .and. (ShanMode == 0) .and. (abs(ECAS-EPrev) < ThrExch)) then
      call mma_allocate(CMOr,NTOT2,Label='CMOr')
      call mma_allocate(Ur,nLev,nLev,Label='Ur')
      call mma_allocate(Uc,nLev,nLev,Label='Uc')
      do while ((nRep < MxRep) .and. (StepStat(4) >= TrkCap-TrkTol))
        nRep = nRep+1
        CIf(:) = CIn(:)
        CMOr(1:NTOT2) = CMOn(1:NTOT2)
        call Shannon_Core(iState,STSYM,CIf,nConf,CMOr,2,CIn,CMOn,Ur)
        ! C_new = C U U_r
        call DGEMM_('N','N',nLev,nLev,nLev,One,U,nLev,Ur,nLev,Zero,Uc,nLev)
        U(:,:) = Uc(:,:)
      end do
      call mma_deallocate(Uc)
      call mma_deallocate(Ur)
      call mma_deallocate(CMOr)
    end if
    write(Tag,'(A,F11.6,A,F6.2,A)') 'tracked (',StepStat(1),',',StepStat(4),' deg)'
    if (iMode == 4) Tag = trim(Tag)//' +x'
    if (nRep > 1) write(Tag,'(A,A,I1)') trim(Tag),' x',nRep
    ! a large rotation (exchange): restart the quasi-Newton update of the orbital step
    if (StepStat(4) > TrkCap+TrkTol) SX_Reset_QN = .true.
    ! TRACk: the CASSCF is converged only when the tracking step is below ThrTrk (degrees)
    if (TrackOnly .and. (ShanMode == 0)) TrkConv = (StepStat(4) < ThrTrk)
  end if
  EPrev = ECAS

  ! back to JOBIPH: the start vector of the next CI and the new orbitals
  call Shannon_Record(iState,STSYM,CIn,nConf,Iter,Tag)
  call CI_File_To_Basis(iState,STSYM,nConf,CIn,CIb)
  iDisk = IADR15(4)
  call DDafile(JOBIPH,1,CIb,nConf,iDisk)
  CMO(1:NTOT2) = CMOn(1:NTOT2)
  iDisk = IADR15(2)
  call DDafile(JOBIPH,1,CMO,NTOT2,iDisk)
  call DDafile(JOBIPH,1,OCC,NTOT,iDisk)
# ifdef _HDF5_
  call mh5_put_dset(wfn_mocoef,CMO)
# endif
  if (.not. allocated(CMOTrk)) call mma_allocate(CMOTrk,NTOT2,Label='CMOTrk')
  CMOTrk(1:NTOT2) = CMO(1:NTOT2)
  HaveTrk = .true.

  ! DMAT <- U^T DMAT U (active orbitals in symmetry order, as U). DMAT is
  ! symmetry-blocked as RASSCF keeps it after the CI step (one triangle per
  ! irrep, DBLOCK); U rotates only within irreps, so the blocks are read and
  ! written in place (D_Index) and the elements between irreps stay zero
  call mma_allocate(Dsq,nLev,nLev,Label='Dsq')
  call mma_allocate(DU,nLev,nLev,Label='DU')
  do i=1,nLev
    do j=1,i
      Dsq(i,j) = D_Elem(i,j)
      Dsq(j,i) = Dsq(i,j)
    end do
  end do
  call DGEMM_('N','N',nLev,nLev,nLev,One,Dsq,nLev,U,nLev,Zero,DU,nLev)
  call DGEMM_('T','N',nLev,nLev,nLev,One,U,nLev,DU,nLev,Zero,Dsq,nLev)
  do a=1,nLev
    do b=1,a
      if (D_Index(a,b) == 0) cycle
      x = Dsq(a,b)
      if (abs(x) < ThrZero) x = Zero
      DMAT(D_Index(a,b)) = x
    end do
  end do
  call mma_deallocate(DU)
  call mma_deallocate(Dsq)

  call mma_deallocate(U)
  call mma_deallocate(CMOn)
  call mma_deallocate(CIn)
  call mma_deallocate(CIf)
  call mma_deallocate(CIb)

  contains

  !> SpD, SpG from DMAT (symmetry-blocked, D_Elem) and PMAT (packed as in UnzipP2), the 2-RDM scaled to the trace
  !> sum_pr Gamma_pprr = N(N-1); the partial trace sum_r Gamma_pqrr = (N-1) D_pq is printed as a check.
  subroutine Spatial_RDMs()
    integer(kind=iwp) :: ij, kl, p, q, r, s
    real(kind=wp) :: Dev, Fact, Trc, Y
    call mma_allocate(SpD,nLev,nLev,Label='SpD')
    call mma_allocate(SpG,nLev,nLev,nLev,nLev,Label='SpG')
    do p=1,nLev
      do q=1,p
        SpD(p,q) = D_Elem(p,q)
        SpD(q,p) = SpD(p,q)
      end do
    end do
    do p=1,nLev
      do q=1,nLev
        ij = iTri(p,q)
        do r=1,nLev
          do s=1,nLev
            kl = iTri(r,s)
            Fact = Half
            if ((ij >= kl) .and. (r == s)) Fact = One
            if ((kl >= ij) .and. (p == q)) Fact = One
            SpG(p,q,r,s) = PMAT(iTri(ij,kl))*Fact
          end do
        end do
      end do
    end do
    Trc = Zero
    do p=1,nLev
      do r=1,nLev
        Trc = Trc+SpG(p,p,r,r)
      end do
    end do
    SpG(:,:,:,:) = SpG(:,:,:,:)*real(NACTEL*(NACTEL-1),kind=wp)/Trc
    Dev = Zero
    do p=1,nLev
      do q=1,nLev
        Y = -real(NACTEL-1,kind=wp)*SpD(p,q)
        do r=1,nLev
          Y = Y+SpG(p,q,r,r)
        end do
        Dev = max(Dev,abs(Y))
      end do
    end do
    if (Iter <= 2) write(u6,'(6X,A,ES12.4,A,ES10.2)') 'SHANnon spatial: 2-RDM scale ', &
                                                      real(NACTEL*(NACTEL-1),kind=wp)/Trc,', partial-trace check',Dev
  end subroutine Spatial_RDMs

  !> Position of the active pair (p,q) (symmetry order) in DMAT as RASSCF keeps
  !> it after the CI step: one lower triangle per irrep, the irreps in order
  !> (DBLOCK); 0 if p and q are in different irreps
  function D_Index(p,q) result(k)
    use Index_Functions, only: nTri_Elem
    use Orbital_Spaces, only: NASH, NSYM
    integer(kind=iwp), intent(in) :: p, q
    integer(kind=iwp) :: k
    integer(kind=iwp) :: iA, iSym, kOff
    k = 0
    iA = 0
    kOff = 0
    do iSym=1,NSYM
      if ((p > iA) .and. (p <= iA+NASH(iSym))) then
        if ((q > iA) .and. (q <= iA+NASH(iSym))) k = kOff+iTri(p-iA,q-iA)
        return
      end if
      iA = iA+NASH(iSym)
      kOff = kOff+nTri_Elem(NASH(iSym))
    end do
  end function D_Index

  !> D_pq from the symmetry-blocked DMAT (zero between irreps)
  function D_Elem(p,q) result(Dpq)
    integer(kind=iwp), intent(in) :: p, q
    real(kind=wp) :: Dpq
    integer(kind=iwp) :: k
    k = D_Index(p,q)
    Dpq = Zero
    if (k > 0) Dpq = DMAT(k)
  end function D_Elem

end subroutine Shannon_Start_Step

!> The orbital step restored earlier orbitals together with their CI vectors
!> (OPTImizer = SECOnd, rejection by the active-space guard). The SHANnon
!> state of the rejected iteration no longer matches them: the tracked
!> orbitals become the restored ones, the reference energy of the schedule
!> the restored energy, a TRACk tracking step that converged on the rejected
!> orbitals no longer counts, the RDMs for the final spatial rotation are
!> dropped (Shannon_Start takes them again), and plain SHANnon makes its
!> start (Pipek-Mezey + Shannon) again, since the restored orbitals may be
!> those from before it.
subroutine Shannon_Restored(CMO,ECAS_R)

  use Shannon_Monitor, only: CMOTrk, EPrev, HaveTrk, ShanMode, SpD, SpG, Started, TrackOnly, TrkConv
  use Orbital_Spaces, only: NTOT2
  use stdalloc, only: mma_deallocate
  use Definitions, only: wp, u6

  real(kind=wp), intent(in) :: CMO(NTOT2), ECAS_R

  if (allocated(CMOTrk) .and. HaveTrk) CMOTrk(1:NTOT2) = CMO(1:NTOT2)
  EPrev = ECAS_R
  if (TrackOnly .and. (ShanMode == 0)) TrkConv = .false.
  if (.not. TrackOnly) Started = .false.
  call mma_deallocate(SpG,safe='*')
  call mma_deallocate(SpD,safe='*')
  write(u6,'(6X,A)') 'SHANnon: orbitals and CI vectors were restored by the orbital step; tracking state reset.'

end subroutine Shannon_Restored

end module Shannon_Start_Mod
