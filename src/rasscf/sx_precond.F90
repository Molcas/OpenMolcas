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

module SX_Precond
! Fock-block preconditioner of the super-CI Davidson (DAVCRE) for the rotations into the secondary orbitals.
!
! In each irrep the elements (r,e) of the super-CI vector with r an inactive or active orbital (nIA of them) and e a
! secondary orbital (nEO) form one block. In the scaled coordinates of SIGVEC (N = diag(SXN), constant over e) the
! super-CI Hamiltonian and metric restricted to that block are
!   H = A0 (x) 1 + B (x) F,   S = B (x) 1,   A0 = N (G + SXDAMP) N + SXSHFT,   B = N DIA N + SX_Shift,
! with G = SXG, DIA the (inactive+active) density block of the metric, F the secondary-secondary block of F2.
! With F = V eps V^T and the pencil A0 W = B W lam (W^T B W = 1), E S - H is diagonal in the basis (W, V) up to the
! term SX_Shift*eps of B (x) F, which is dropped. The correction for a residual R (nIA x nEO) is
!   D = W [ (W^T R V) / ((E - eps_e) - lam_r) ] V^T,
! with the same guard on small denominators as the diagonal rule. The diagonal rule E S_kk - H_kk is kept for all
! other elements. The factorizations are done once per DAVCRE call; they are taken from rank 0 so that all ranks use
! the same vectors (signs, degenerate subspaces).
! If B is not positive definite or LAPACK fails in any irrep, the preconditioner is not used in that call (diagonal
! rule everywhere) and a line is printed.

use Orbital_Spaces, only: NASH, NISH, NSSH, NSYM
use rasscf_global, only: NROOT, SXDAMP, SXSHFT
use SX_Metric, only: SX_Shift
use Rank0_Sync, only: Rank0_Bcast
use BLAS_wrappers, only: dgemm_
use LAPACK_wrappers, only: dsyev_, dsygv_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Half
use Definitions, only: wp, iwp, u6

implicit none
private

! Per irrep with nIA*nEO > 0, consecutive: PV = V (nEO x nEO), PE = eps (nEO), PW = W (nIA x nIA), PL = lam (nIA).
! PR, PT1, PT2: work blocks of SX_Precond_Apply.
real(kind=wp), allocatable :: PE(:), PL(:), PR(:), PT1(:), PT2(:), PV(:), PW(:)

public :: SX_Precond_Apply, SX_Precond_Free, SX_Precond_Setup

contains

subroutine SX_Precond_Setup(SXG,DIA,nIAIA,F2,nAEAE,SXN,nSXS,Usable)
! Factorizations of the preconditioner for the current SX problem (once per DAVCRE call).
! SXG, DIA: (inactive+active)^2 blocks per irrep (nIAIA); F2: (active+secondary)^2 blocks per irrep (nAEAE);
! SXN: scaling of the SX elements (nSXS). Usable = .false.: the preconditioner cannot be used (diagonal rule).

  integer(kind=iwp), intent(in) :: nIAIA, nAEAE, nSXS
  real(kind=wp), intent(in) :: SXG(nIAIA), DIA(nIAIA), F2(nAEAE), SXN(nSXS)
  logical(kind=iwp), intent(out) :: Usable
  integer(kind=iwp) :: iAE, iBM, iIA, info, iq, iS, jE, jL, jV, jW, lw, mx, nae, nao, nE, neo, nia, nio, nL, nV, nW, r
  real(kind=wp), allocatable :: Bc(:), Bm(:), nr(:), wB(:), wk(:)

  call SX_Precond_Free()
  nV = 0
  nE = 0
  nW = 0
  nL = 0
  mx = 1
  do iS=1,NSYM
    nia = NISH(iS)+NASH(iS)
    neo = NSSH(iS)
    if (nia*neo == 0) cycle
    nV = nV+neo**2
    nE = nE+neo
    nW = nW+nia**2
    nL = nL+nia
    mx = max(mx,nia,neo)
  end do
  call mma_allocate(PV,max(nV,1),Label='PV')
  call mma_allocate(PE,max(nE,1),Label='PE')
  call mma_allocate(PW,max(nW,1),Label='PW')
  call mma_allocate(PL,max(nL,1),Label='PL')
  call mma_allocate(PR,mx**2,Label='PR')
  call mma_allocate(PT1,mx**2,Label='PT1')
  call mma_allocate(PT2,mx**2,Label='PT2')
  lw = 64*mx
  call mma_allocate(Bm,mx**2,Label='Bm')
  call mma_allocate(Bc,mx**2,Label='Bc')
  call mma_allocate(wB,mx,Label='wB')
  call mma_allocate(nr,mx,Label='nr')
  call mma_allocate(wk,lw,Label='wk')

  Usable = .true.
  iIA = 1
  iAE = 1
  iBM = 1
  jV = 1
  jE = 1
  jW = 1
  jL = 1
  do iS=1,NSYM
    nio = NISH(iS)
    nao = NASH(iS)
    neo = NSSH(iS)
    nia = nio+nao
    nae = nao+neo
    if (nia*neo /= 0) then
      ! F: secondary-secondary block of F2 (symmetrized), F = V eps V^T
      do iq=1,neo
        do r=1,neo
          PV(jV-1+r+neo*(iq-1)) = Half*(F2(iAE-1+nao+r+nae*(nao+iq-1))+F2(iAE-1+nao+iq+nae*(nao+r-1)))
        end do
      end do
      call dsyev_('V','U',neo,PV(jV),neo,PE(jE),wk,lw,info)
      if (info /= 0) Usable = .false.
      ! scaling of row r in the secondary columns of this irrep
      nr(1:nia) = SXN(iBM+nia*nao:iBM+nia*nao+nia-1)
      ! A0 (in PW) and B (in Bm), symmetrized
      do iq=1,nia
        do r=1,nia
          PW(jW-1+r+nia*(iq-1)) = nr(r)*Half*(SXG(iIA-1+r+nia*(iq-1))+SXG(iIA-1+iq+nia*(r-1)))*nr(iq)
          Bm(r+nia*(iq-1)) = nr(r)*Half*(DIA(iIA-1+r+nia*(iq-1))+DIA(iIA-1+iq+nia*(r-1)))*nr(iq)
        end do
        PW(jW-1+iq+nia*(iq-1)) = PW(jW-1+iq+nia*(iq-1))+SXDAMP*nr(iq)**2+SXSHFT
        Bm(iq+nia*(iq-1)) = Bm(iq+nia*(iq-1))+SX_Shift
      end do
      ! the pencil needs B positive definite: lowest eigenvalue checked before dsygv_
      Bc(1:nia**2) = Bm(1:nia**2)
      call dsyev_('N','U',nia,Bc,nia,wB,wk,lw,info)
      if ((info /= 0) .or. (wB(1) <= Zero)) Usable = .false.
      if (Usable) then
        call dsygv_(1,'V','U',nia,PW(jW),nia,Bm,nia,PL(jL),wk,lw,info)
        if (info /= 0) Usable = .false.
      end if
      jV = jV+neo**2
      jE = jE+neo
      jW = jW+nia**2
      jL = jL+nia
    end if
    iIA = iIA+nia**2
    iAE = iAE+nae**2
    iBM = iBM+nia*nae
  end do
  call mma_deallocate(Bm)
  call mma_deallocate(Bc)
  call mma_deallocate(wB)
  call mma_deallocate(nr)
  call mma_deallocate(wk)

  ! all ranks follow rank 0: same choice, same vectors
  call Rank0_Bcast(Usable)
  if (Usable) then
    call Rank0_Bcast(PV)
    call Rank0_Bcast(PE)
    call Rank0_Bcast(PW)
    call Rank0_Bcast(PL)
  else
    write(u6,'(1X,A)') 'SX_Precond: Fock-block preconditioner not applicable in this SX solution (B not positive '// &
                       'definite or LAPACK failure); diagonal preconditioner used'
    call SX_Precond_Free()
  end if

end subroutine SX_Precond_Setup

subroutine SX_Precond_Apply(EI,Res,D,HD,NDIM,Thr)
! Replaces the correction vector D on the (inactive+active, secondary) elements by the Fock-block correction of the
! residual Res for the eigenvalue estimate EI. Res, D, HD: super-CI vectors (NDIM = NROOT+nSXS); elements with
! HD > 1e20 (removed rotations) do not enter. Thr: guard on small denominators (as for the diagonal rule).

  integer(kind=iwp), intent(in) :: NDIM
  real(kind=wp), intent(in) :: EI, Res(NDIM), HD(NDIM), Thr
  real(kind=wp), intent(inout) :: D(NDIM)
  integer(kind=iwp) :: iBM, ioff, iq, iS, jE, jL, jV, jW, k, nae, nao, neo, nia, r
  real(kind=wp) :: den

  iBM = 1
  jV = 1
  jE = 1
  jW = 1
  jL = 1
  do iS=1,NSYM
    nao = NASH(iS)
    neo = NSSH(iS)
    nia = NISH(iS)+nao
    nae = nao+neo
    if (nia*neo /= 0) then
      ioff = NROOT+iBM-1+nia*nao
      do k=1,nia*neo
        PR(k) = Res(ioff+k)
        if (HD(ioff+k) > 1.0e20_wp) PR(k) = Zero
      end do
      call DGEMM_('T','N',nia,neo,nia,One,PW(jW),nia,PR,nia,Zero,PT1,nia)
      call DGEMM_('N','N',nia,neo,neo,One,PT1,nia,PV(jV),neo,Zero,PT2,nia)
      do iq=1,neo
        do r=1,nia
          den = (EI-PE(jE-1+iq))-PL(jL-1+r)
          if (abs(den) < Thr) den = One
          PT2(r+nia*(iq-1)) = PT2(r+nia*(iq-1))/den
        end do
      end do
      call DGEMM_('N','N',nia,neo,nia,One,PW(jW),nia,PT2,nia,Zero,PT1,nia)
      call DGEMM_('N','T',nia,neo,neo,One,PT1,nia,PV(jV),neo,Zero,PT2,nia)
      D(ioff+1:ioff+nia*neo) = PT2(1:nia*neo)
      jV = jV+neo**2
      jE = jE+neo
      jW = jW+nia**2
      jL = jL+nia
    end if
    iBM = iBM+nia*nae
  end do

end subroutine SX_Precond_Apply

subroutine SX_Precond_Free()
! Releases the factorizations and work blocks (no-op if not allocated).

  if (allocated(PV)) call mma_deallocate(PV)
  if (allocated(PE)) call mma_deallocate(PE)
  if (allocated(PW)) call mma_deallocate(PW)
  if (allocated(PL)) call mma_deallocate(PL)
  if (allocated(PR)) call mma_deallocate(PR)
  if (allocated(PT1)) call mma_deallocate(PT1)
  if (allocated(PT2)) call mma_deallocate(PT2)

end subroutine SX_Precond_Free

end module SX_Precond
