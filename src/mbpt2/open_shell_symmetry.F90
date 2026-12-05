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
! Copyright (C) 2026, Okan Koeksal                                     *
!***********************************************************************

module Open_Shell_Symmetry
! Abelian symmetry energy path. C1 continues to use the existing drivers.
! AO pair metrics and occupied-virtual pairs are grouped by product irrep.
! Conventional metrics and transformed vectors are replicated: computation
! is distributed. This is an in-core implementation, with memory checks.

use UMP2_Global, only: nSym, SymFrozen, SymOcc, UMP2_Clean
use Symmetry_Info, only: Mul
use Index_Functions, only: nTri_Elem
use Para_Info, only: Is_Real_Par, MyRank, nProcs
use BLAS_wrappers, only: ddot_, dgemm_
use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
use Constants, only: Zero, One, Three, Four, Five, Ten, Half
use Definitions, only: wp, iwp, u6

implicit none
private

integer(kind=iwp) :: bs(8), frozen(8), iPL, nb, ns, occ(8,2), off(8), rankid, workers
real(kind=wp) :: eref, singles(2)
logical(kind=iwp) :: cho, restricted
character(len=256) :: message
integer(kind=iwp), allocatable :: pairindex(:,:), qindex(:,:,:), symorb(:)
real(kind=wp), allocatable :: coeff(:,:,:), density(:,:,:), eps(:,:), fock(:,:,:), hcore(:,:)
! Pair ordering matches ORDINT: high-irrep AO outer, low-irrep AO inner.
type Pair_Block
  integer(kind=iwp) :: np = 0, nq = 0, nlocal = 0, nglobal = 0, voff = 0
  integer(kind=iwp), allocatable :: mu(:), nu(:), qi(:), qa(:), spin(:)
  real(kind=wp), allocatable :: metric(:,:), vectors(:,:), projected(:,:), kernel(:,:)
end type Pair_Block
type(Pair_Block) :: blocks(8)

public :: Open_Shell_Symmetry_Driver

contains

subroutine Open_Shell_Symmetry_Driver(method,ireturn)
  character(len=*), intent(in) :: method
  integer(kind=iwp), intent(out) :: ireturn
  integer(kind=iwp) :: first, g, ierr, iOnce, last, MPIFlag, n, rc, s, spin
  real(kind=wp) :: corr, e(3), total
  logical(kind=iwp) :: cho_open
  real(kind=wp), allocatable :: c(:,:), en(:), f(:,:)
  integer(kind=iwp), external :: iPrintLevel
  logical(kind=iwp), external :: Reduce_Prt
# include "warnings.h"
  ireturn = _RC_INPUT_ERROR_
  iPL = iPrintLevel(-1)
  if (Reduce_Prt() .and. (iPL < 3)) iPL = 0
  message = 'Symmetry reference initialization failed.'
  cho_open = .false.
  restricted = (method(1:6) == 'CASSCF') .or. (method(1:6) == 'RASSCF')
  workers = 1
  rankid = 0
  if ((nProcs > 1) .and. Is_Real_Par()) then
    workers = nProcs
    rankid = MyRank
  end if
  calculation: do iOnce=1,1
    call ReadReference(ierr)
    MPIFlag = 0
    if (ierr /= 0) MPIFlag = 1
    if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
    if (MPIFlag /= 0) then
      if (ierr /= 0) write(u6,'(A,I6,2A)') ' MBPT2 rank ',MyRank,': ',trim(message)
      ierr = 1
      message = 'MBPT2 failed on at least one rank: see preceding diagnostics.'
    end if
    if (ierr /= 0) exit calculation
    ! RUNFILE records are logically global, but make rank zero authoritative
    ! for all real reference data used by distributed contractions.  This
    ! avoids rank-local RUNFILE state from changing the MPI result.
    call SynchronizeReference()
    call UMP2_Clean()
    nSym = ns
    SymOcc(1:ns,:) = occ(1:ns,:)
    call RdInp(.true.,ierr,message)
    if (ierr == 0) frozen(1:ns) = SymFrozen(1:ns)
    MPIFlag = 0
    if (ierr /= 0) MPIFlag = 1
    if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
    if (MPIFlag /= 0) then
      if (ierr /= 0) write(u6,'(A,I6,2A)') ' MBPT2 rank ',MyRank,': ',trim(message)
      ierr = 1
      message = 'MBPT2 failed on at least one rank: see preceding diagnostics.'
    end if
    if (ierr /= 0) exit calculation
    ! Likewise use the root input parse as the single frozen-space definition.
    call SynchronizeFrozen()
    call MakePairs(ierr)
    if (ierr /= 0) exit calculation
    if (cho) then
      call ReadCholesky(ierr,cho_open)
    else
      call ReadConventional(ierr)
    end if
    if (ierr /= 0) exit calculation
    singles(:) = Zero
    if (restricted) then
      call ReferenceFock(ierr)
      if (ierr /= 0) exit calculation
      ! Each irrep and spin is diagonalized independently. Occupied and
      ! virtual subspaces never mix, including in degenerate spectra.
      ierr = 0
      if ((nProcs <= 1) .or. (.not. Is_Real_Par()) .or. (MyRank == 0)) then
        do spin=1,2
          do s=1,ns
            n = bs(s)
            if (n == 0) cycle
            first = off(s)+1
            last = off(s)+n
            call mma_allocate(c,n,n,Label='symmetry semi coefficients')
            call mma_allocate(f,n,n,Label='symmetry semi Fock')
            call mma_allocate(en,n,Label='symmetry semi energies')
            c(:,:) = coeff(first:last,first:last,spin)
            f(:,:) = fock(first:last,first:last,spin)
            call ROMP2_Semicanonical(c,f,n,occ(s,spin),frozen(s),en,corr,rc)
            if (rc /= 0) ierr = rc
            coeff(first:last,first:last,spin) = c(:,:)
            eps(first:last,spin) = en(:)
            singles(spin) = singles(spin)+corr
            call mma_deallocate(c)
            call mma_deallocate(f)
            call mma_deallocate(en)
          end do
        end do
      end if
      message = 'Symmetry-block semicanonicalization or singles failed.'
      MPIFlag = 0
      if (ierr /= 0) MPIFlag = 1
      if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
      if (MPIFlag /= 0) then
        if (ierr /= 0) write(u6,'(A,I6,2A)') ' MBPT2 rank ',MyRank,': ',trim(message)
        ierr = 1
        message = 'MBPT2 failed on at least one rank: see preceding diagnostics.'
      end if
      if (ierr /= 0) exit calculation
      if ((nProcs > 1) .and. Is_Real_Par()) then
        if (MyRank /= 0) then
          coeff(:,:,:) = Zero
          eps(:,:) = Zero
          singles(:) = Zero
        end if
        call GADGOp(coeff(1,1,1),size(coeff),'+')
        call GADGOp(eps(1,1),size(eps),'+')
        call GADGOp(singles(1),2,'+')
      end if
    end if
    call mma_deallocate(hcore,safe='*')
    call mma_deallocate(density,safe='*')
    call mma_deallocate(fock,safe='*')
    call TransformPairs(ierr)
    if (ierr /= 0) exit calculation
    call Doubles(e,ierr)
    if (ierr /= 0) exit calculation
    corr = sum(e)+sum(singles)
    total = eref+corr
    call Chk4NAN(1,[total],ierr)
    MPIFlag = 0
    if (ierr /= 0) MPIFlag = 1
    if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
    if (MPIFlag /= 0) then
      message = 'NaN encountered in symmetry MP2 energy.'
      exit calculation
    end if
    if (cho_open) then
      call Cho_X_Final(ierr)
      cho_open = .false.
      message = 'Symmetry Cholesky finalization failed.'
      MPIFlag = 0
      if (ierr /= 0) MPIFlag = 1
      if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
      if (MPIFlag /= 0) then
        if (ierr /= 0) write(u6,'(A,I6,2A)') ' MBPT2 rank ',MyRank,': ',trim(message)
        ierr = 1
        message = 'MBPT2 failed on at least one rank: see preceding diagnostics.'
      end if
      if (ierr /= 0) exit calculation
    end if
    if (((nProcs <= 1) .or. (.not. Is_Real_Par()) .or. (MyRank == 0)) .and. (iPL >= 2)) then
      write(u6,'(/,6X,A)') repeat('*',104)
      write(u6,'(6X,A)') '*                                               Results                                                *'
      write(u6,'(6X,A/)') repeat('*',104)

      if (restricted) then
        write(u6,'(6X,A,T48,A)') 'Method','= Semicanonical ROHF-MBPT(2)'
      else
        write(u6,'(6X,A,T48,A)') 'Method','= Canonical UMP2'
      end if
      if (cho) then
        write(u6,'(6X,A,T48,A)') 'Integral treatment','= Symmetry-blocked Cholesky'
      else
        write(u6,'(6X,A,T48,A)') 'Integral treatment','= Symmetry-blocked conventional'
      end if
      if (iPL >= 3) then
        write(u6,'(6X,A,T48,A,8I6)') 'Basis functions per irrep','=',bs(1:ns)
        write(u6,'(6X,A,T48,A,8I6)') 'Alpha occupied per irrep','=',occ(1:ns,1)
        write(u6,'(6X,A,T48,A,8I6)') 'Beta occupied per irrep','=',occ(1:ns,2)
        write(u6,'(6X,A,T48,A,8I6)') 'Frozen orbitals per irrep','=',frozen(1:ns)
        write(u6,'(6X,A,T48,A,8I8)') 'AO pairs per product irrep','=',blocks(1:ns)%np
        write(u6,'(6X,A,T48,A,8I8)') 'OV pairs per product irrep','=',blocks(1:ns)%nq
        write(u6,'(6X,A)') 'Frozen-core convention: lowest occupied energies within each irrep and spin'
      end if

      if (restricted) then
        write(u6,'(//6X,A,T48,A,F20.10,A)') 'ROHF reference energy','=',eref,' a.u.'
        write(u6,'(6X,A,T48,A,F20.10,A)') 'Second-order correlation energy','=',corr,' a.u.'
        write(u6,'(6X,A,T48,A,F20.10,A)') 'Total ROMP2 energy','=',total,' a.u.'
      else
        write(u6,'(//6X,A,T48,A,F20.10,A)') 'UHF reference energy','=',eref,' a.u.'
        write(u6,'(6X,A,T48,A,F20.10,A)') 'Second-order correlation energy','=',corr,' a.u.'
        write(u6,'(6X,A,T48,A,F20.10,A)') 'Total UMP2 energy','=',total,' a.u.'
      end if
      write(u6,*)
      call PrintResult(u6,'(6X,A,T50,F19.10)','Total MBPT2 energy',0,'',[total],1)
      write(u6,*)
    end if
    call Store_Energies(1,[total],1)
    call Put_iScalar('mp2prpt',0)
    if (restricted) then
      call Put_cArray('Relax Method','ROMP2   ',8)
      call Add_Info('E_ROMP2',[total],1,8)
    else
      call Put_cArray('Relax Method','UMP2    ',8)
      call Add_Info('E_MP2',[total],1,8)
    end if
    ireturn = _RC_ALL_IS_WELL_
  end do calculation
  if (cho_open) call Cho_X_Final(rc)
  if ((ireturn /= _RC_ALL_IS_WELL_) .and. ((nProcs <= 1) .or. (.not. Is_Real_Par()) .or. (MyRank == 0))) &
    write(u6,'(A)') ' Symmetry MP2 error: '//trim(message)
  do g=1,8
    call mma_deallocate(blocks(g)%mu,safe='*')
    call mma_deallocate(blocks(g)%nu,safe='*')
    call mma_deallocate(blocks(g)%qi,safe='*')
    call mma_deallocate(blocks(g)%qa,safe='*')
    call mma_deallocate(blocks(g)%spin,safe='*')
    call mma_deallocate(blocks(g)%metric,safe='*')
    call mma_deallocate(blocks(g)%vectors,safe='*')
    call mma_deallocate(blocks(g)%projected,safe='*')
    call mma_deallocate(blocks(g)%kernel,safe='*')
    blocks(g)%np = 0
    blocks(g)%nq = 0
    blocks(g)%nlocal = 0
    blocks(g)%nglobal = 0
    blocks(g)%voff = 0
  end do
  call mma_deallocate(coeff,safe='*')
  call mma_deallocate(eps,safe='*')
  call mma_deallocate(symorb,safe='*')
  call mma_deallocate(pairindex,safe='*')
  call mma_deallocate(qindex,safe='*')
  call mma_deallocate(hcore,safe='*')
  call mma_deallocate(density,safe='*')
  call mma_deallocate(fock,safe='*')
end subroutine Open_Shell_Symmetry_Driver

function MemoryOK(elements)
  logical(kind=iwp) :: MemoryOK
  real(kind=wp), intent(in) :: elements
  integer(kind=iwp) :: available, MPIFlag
  call mma_maxDBLE(available)
  MPIFlag = 0
  if (elements > 0.65_wp*real(available,kind=wp)) MPIFlag = 1
  if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
  MemoryOK = (MPIFlag == 0)
  if (.not. MemoryOK) message = 'Insufficient memory for in-core symmetry MP2.'
end function MemoryOK

subroutine ReadReference(ierr)
  integer(kind=iwp), intent(out) :: ierr
  integer(kind=iwp) :: active(8), i, j, k, mult, n, ndel(8), nel, nf(8), norb(8), s, spin
  logical(kind=iwp) :: df
  character(len=20) :: label
  real(kind=wp), allocatable :: buffer(:)
  ierr = 1
  call Get_iScalar('nSym',ns)
  call DecideOnCholesky(cho)
  call DecideOnDF(df)
  message = 'Density fitting is not implemented in symmetry open-shell MP2.'
  if (df) return
  bs(:) = 0
  occ(:,:) = 0
  nf(:) = 0
  call Get_iArray('nBas',bs,ns)
  call Get_iArray('nIsh',occ(:,1),ns)
  call Get_iArray('nFro',nf,ns)
  message = 'Reference-frozen orbitals are unsupported: freeze only in MBPT2.'
  if (any(nf(1:ns) /= 0)) return
  if (restricted) then
    active(:) = 0
    ndel(:) = 0
    call Get_iArray('nAsh',active,ns)
    call Get_iArray('nDel',ndel,ns)
    message = 'ROMP2 symmetry requires full orbital spaces and a maximum-spin CAS(n,n) determinant.'
    if (any(ndel(1:ns) /= 0)) return
    call Get_iScalar('Multiplicity',mult)
    call Get_iScalar('nActel',nel)
    if ((nel /= sum(active(1:ns))) .or. (mult /= nel+1)) return
    occ(:,2) = occ(:,1)
    occ(:,1) = occ(:,1)+active(:)
    call Get_dScalar('Last energy',eref)
  else
    norb(:) = 0
    call Get_iArray('nIsh_ab',occ(:,2),ns)
    call Get_iArray('nOrb',norb,ns)
    message = 'Symmetry UMP2 currently requires no deleted or linearly dependent basis directions.'
    if (any(norb(1:ns) /= bs(1:ns))) return
    call Get_dScalar('SCF energy',eref)
  end if
  nb = sum(bs(1:ns))
  if (nb <= 0) return
  if (.not. MemoryOK(Five*real(nb,kind=wp)**2+Three*real(nb,kind=wp))) return
  off(:) = 0
  do s=2,ns
    off(s) = off(s-1)+bs(s-1)
  end do
  call mma_allocate(coeff,nb,nb,2,Label='symmetry MO coefficients')
  call mma_allocate(eps,nb,2,Label='symmetry MO energies')
  call mma_allocate(symorb,nb,Label='orbital irreps')
  coeff(:,:,:) = Zero
  eps(:,:) = Zero
  do s=1,ns
    symorb(off(s)+1:off(s)+bs(s)) = s
  end do
  n = sum(bs(1:ns)**2)
  call mma_allocate(buffer,n,Label='symmetry coefficient input')
  do spin=1,2
    label = 'SCF orbitals'
    if (spin == 2) label = 'SCF orbitals_ab'
    if (restricted) label = 'RASSCF orbitals'
    call Get_dArray(trim(label),buffer,n)
    k = 0
    do s=1,ns
      do j=1,bs(s)
        do i=1,bs(s)
          k = k+1
          coeff(off(s)+i,off(s)+j,spin) = buffer(k)
        end do
      end do
    end do
    if (restricted) cycle
    label = 'OrbE'
    if (spin == 2) label = 'OrbE_ab'
    call Get_dArray(trim(label),eps(:,spin),nb)
  end do
  call mma_deallocate(buffer)
  ierr = 0
end subroutine ReadReference

subroutine SynchronizeReference()
  ! Explicitly replicate root reference data before any MPI-distributed
  ! Fock, transformation, or doubles work.  The C1 drivers are untouched:
  ! this routine is used only by the non-C1 symmetry path.
  real(kind=wp) :: scalar(1)
  if (.not. ((nProcs > 1) .and. Is_Real_Par())) return
  scalar(1) = Zero
  if (MyRank == 0) then
    scalar(1) = eref
  else
    coeff(:,:,:) = Zero
    eps(:,:) = Zero
  end if
  call GADGOp(coeff(1,1,1),size(coeff),'+')
  call GADGOp(eps(1,1),size(eps),'+')
  call GADGOp(scalar(1),1,'+')
  eref = scalar(1)
end subroutine SynchronizeReference

subroutine SynchronizeFrozen()
  ! The shared open-shell input reader parses MBPT2 input on every rank: make
  ! rank zero's accepted counts authoritative for all subsequent maps.
  if (.not. ((nProcs > 1) .and. Is_Real_Par())) return
  if (MyRank /= 0) frozen(1:ns) = 0
  call gaIgOP(frozen(1),ns,'+')
end subroutine SynchronizeFrozen

subroutine MakePairs(ierr)
  integer(kind=iwp), intent(out) :: ierr
  integer(kind=iwp) :: a, g, i, j, mu, nu, p, s, spin, t
  ierr = 1
  if (.not. MemoryOK(Five*real(nb,kind=wp)**2)) return
  call mma_allocate(pairindex,nb,nb,Label='AO pair map')
  call mma_allocate(qindex,nb,nb,2,Label='OV pair map')
  pairindex(:,:) = 0
  qindex(:,:,:) = 0
  do g=1,ns
    p = 0
    do s=1,ns
      t = Mul(g,s)
      if (s < t) cycle
      if (s == t) then
        p = p+nTri_Elem(bs(s))
      else
        p = p+bs(s)*bs(t)
      end if
    end do
    blocks(g)%np = p
    call mma_allocate(blocks(g)%mu,p,Label='pair first AO')
    call mma_allocate(blocks(g)%nu,p,Label='pair second AO')
    p = 0
    do s=1,ns
      t = Mul(g,s)
      if (s < t) cycle
      do i=1,bs(s)
        do j=1,bs(t)
          if ((s == t) .and. (j > i)) cycle
          p = p+1
          mu = off(s)+i
          nu = off(t)+j
          blocks(g)%mu(p) = mu
          blocks(g)%nu(p) = nu
          pairindex(mu,nu) = p
          pairindex(nu,mu) = p
        end do
      end do
    end do
    p = 0
    do spin=1,2
      do s=1,ns
        t = Mul(g,s)
        p = p+(occ(s,spin)-frozen(s))*(bs(t)-occ(t,spin))
      end do
    end do
    blocks(g)%nq = p
    call mma_allocate(blocks(g)%qi,p,Label='pair occupied MO')
    call mma_allocate(blocks(g)%qa,p,Label='pair virtual MO')
    call mma_allocate(blocks(g)%spin,p,Label='pair spin')
    p = 0
    do spin=1,2
      do s=1,ns
        t = Mul(g,s)
        do i=frozen(s)+1,occ(s,spin)
          do a=occ(t,spin)+1,bs(t)
            p = p+1
            blocks(g)%qi(p) = off(s)+i
            blocks(g)%qa(p) = off(t)+a
            blocks(g)%spin(p) = spin
            qindex(off(s)+i,off(t)+a,spin) = p
          end do
        end do
      end do
    end do
  end do
  ierr = 0
end subroutine MakePairs

subroutine ReadConventional(ierr)
  integer(kind=iwp), intent(out) :: ierr
  integer(kind=iwp) :: fb(8), fs, g, iOnce, lu, MPIFlag, nmat, np, nq, opt, p, p0, q0, rc, rc2, ReadErr, s, skip(8), t, u, v
  real(kind=wp) :: needed
  logical(kind=iwp) :: exists, opnd, square
  real(kind=wp), allocatable :: buffer(:)
  ierr = 1
  opnd = .false.
  needed = Zero
  do g=1,ns
    needed = needed+real(blocks(g)%np,kind=wp)**2
  end do
  if (.not. MemoryOK(needed+real(nb,kind=wp)**2+Four)) return
  do g=1,ns
    call mma_allocate(blocks(g)%metric,blocks(g)%np,blocks(g)%np,Label='symmetry AO pair metric')
    blocks(g)%metric(:,:) = Zero
  end do
  call mma_allocate(buffer,nb**2+1,Label='ORDINT symmetry row')

  ! In a real MPI calculation ORDINT is distributed over the ranks.
  ! Therefore every rank must open and read its local ORDINT contribution.
  ! Each packed AO-pair row is reconstructed by a global sum before it is
  ! copied into the replicated symmetry-block metric.
  read_integrals: do iOnce=1,1
    rc = 0
    call f_Inquire('ORDINT',exists)
    if (.not. exists) rc = 1
    MPIFlag = 0
    if (rc /= 0) MPIFlag = 1
    if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
    if (MPIFlag /= 0) exit read_integrals

    lu = 43
    call OpnOrd(rc,0,'ORDINT',lu)
    if (rc == 0) opnd = .true.
    MPIFlag = 0
    if (rc /= 0) MPIFlag = 1
    if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
    if (MPIFlag /= 0) exit read_integrals

    call GetOrd(rc,square,fs,fb,skip)
    if (rc == 0) then
      if ((fs /= ns) .or. any(fb(1:ns) /= bs(1:ns)) .or. any(skip(1:ns) /= 0)) rc = 1
    end if
    MPIFlag = 0
    if (rc /= 0) MPIFlag = 1
    if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
    if (MPIFlag /= 0) exit read_integrals

    ReadErr = 0
    do g=1,ns
      do s=1,ns
        t = Mul(g,s)
        if ((s < t) .or. (bs(s)*bs(t) == 0)) cycle
        np = bs(s)*bs(t)
        if (s == t) np = nTri_Elem(bs(s))
        p0 = pairindex(off(s)+1,off(t)+1)-1
        do u=1,ns
          v = Mul(g,u)
          if ((u < v) .or. (bs(u)*bs(v) == 0)) cycle
          ! Packed ORDINT stores only the lower symmetry-pair triangle.
          if ((.not. square) .and. (nTri_Elem(s-1)+t < nTri_Elem(u-1)+v)) cycle
          nq = bs(u)*bs(v)
          if (u == v) nq = nTri_Elem(bs(u))
          q0 = pairindex(off(u)+1,off(v)+1)-1
          opt = 1
          do p=1,np
            buffer(:) = Zero
            if (ReadErr == 0) then
              call RdOrd_(rc,opt,s,t,u,v,buffer,nq+1,nmat)
              opt = 2
              if ((rc /= 0) .or. (nmat /= 1)) then
                ReadErr = 1
                buffer(:) = Zero
              end if
            end if
            if ((nProcs > 1) .and. Is_Real_Par()) call GADGOp(buffer(1),nq,'+')

            blocks(g)%metric(p0+p,q0+1:q0+nq) = buffer(1:nq)
            if (.not. square) blocks(g)%metric(q0+1:q0+nq,p0+p) = buffer(1:nq)
          end do
        end do
      end do
    end do
    if (ReadErr /= 0) rc = 1
  end do read_integrals
  rc2 = 0
  if (opnd) then
    call ClsOrd(rc2)
    opnd = .false.
  end if
  if ((rc == 0) .and. (rc2 /= 0)) rc = rc2

  call mma_deallocate(buffer)
  message = 'Symmetry ORDINT read failed or dimensions disagree with the reference.'
  MPIFlag = 0
  if (rc /= 0) MPIFlag = 1
  if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
  if (MPIFlag /= 0) then
    if (rc /= 0) write(u6,'(A,I6,2A)') ' MBPT2 rank ',MyRank,': ',trim(message)
    rc = 1
    message = 'MBPT2 failed on at least one rank: see preceding diagnostics.'
  end if
  if (rc /= 0) return

  ierr = 0
end subroutine ReadConventional

subroutine ReadCholesky(ierr,initialized)
  use Cholesky, only: nDimRS, NumCho
  use Data_Structures, only: Allocate_DT, Deallocate_DT, SBA_Type
  integer(kind=iwp), intent(out) :: ierr
  logical(kind=iwp), intent(out) :: initialized
  integer(kind=iwp) :: g, iswap, j, MPIFlag, mu, nread, nu, p, pos, rc, redset, s, skip(8), t
  real(kind=wp) :: needed
  type(SBA_Type), target :: ao
  integer(kind=iwp), allocatable :: counts(:,:)
  real(kind=wp), allocatable :: red(:)
# include "warnings.h"
  initialized = .false.
  call Cho_X_Init(rc,Zero)
  MPIFlag = 0
  if (rc /= 0) MPIFlag = 1
  if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
  if (MPIFlag /= 0) then
    ! Initialization can fail partially: do not finalize on a subset.
    call Quit(_RC_CHO_INI_)
    ierr = 1
    return
  end if
  initialized = .true.
  ierr = 1
  call mma_allocate(counts,ns,workers,Label='symmetry Cholesky ownership')
  counts(:,:) = 0
  counts(:,rankid+1) = NumCho(1:ns)
  if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP(counts(1,1),size(counts),'+')
  needed = Zero
  do g=1,ns
    blocks(g)%nlocal = counts(g,rankid+1)
    blocks(g)%nglobal = sum(counts(g,:))
    blocks(g)%voff = sum(counts(g,1:rankid))
    needed = needed+real(blocks(g)%np,kind=wp)*real(blocks(g)%nlocal,kind=wp)
  end do
  call mma_deallocate(counts)
  message = 'No Cholesky vectors found in any symmetry sector.'
  if (sum(blocks(1:ns)%nglobal) <= 0) return
  nread = max(1,maxval(nDimRS))
  if (.not. MemoryOK(needed+real(nread,kind=wp)+real(nb,kind=wp)**2)) return
  call mma_allocate(red,nread,Label='symmetry reduced vector')
  skip(:) = 1
  do g=1,ns
    call mma_allocate(blocks(g)%vectors,blocks(g)%np,blocks(g)%nlocal,Label='local symmetry AO vectors')
    call Allocate_DT(ao,bs(1:ns),bs(1:ns),1,g,ns,0,Label='symmetry full vector')
    ! Allocate_DT with iCase=0 lays out every symmetry block SB(s)
    ! consecutively in A0, including both orientations for g > 1.
    ! Cho_X_getVfull(iSwap=0) writes only the unique s >= Mul(g,s)
    ! blocks, but its ipOff values must still point to the actual starts
    ! of those blocks in the full iCase=0 allocation.  Therefore advance
    ! over every allocated SB(s), not only the unique Cholesky blocks.
    pos = 1
    do s=1,ns
      t = Mul(g,s)
      ao%ipOff(s) = pos
      pos = pos+bs(s)*bs(t)
    end do
    redset = -1
    rc = 0
    iswap = 0
    if (g == 1) iswap = 2
    do j=1,blocks(g)%nlocal
      call Cho_X_getVfull(rc,red,nread,j,1,g,iswap,redset,ao,skip,.true.)
      if (rc /= 0) exit
      do p=1,blocks(g)%np
        mu = blocks(g)%mu(p)
        nu = blocks(g)%nu(p)
        s = symorb(mu)
        t = symorb(nu)
        blocks(g)%vectors(p,j) = ao%SB(s)%A3(mu-off(s),nu-off(t),1)
      end do
    end do
    call Deallocate_DT(ao)
    message = 'Symmetry Cholesky vector read failed.'
    ! Rank-local vector loops have unequal lengths: synchronize afterwards.
    MPIFlag = 0
    if (rc /= 0) MPIFlag = 1
    if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
    if (MPIFlag /= 0) then
      if (rc /= 0) write(u6,'(A,I6,2A)') ' MBPT2 rank ',MyRank,': ',trim(message)
      rc = 1
      message = 'MBPT2 failed on at least one rank: see preceding diagnostics.'
    end if
    if (rc /= 0) exit
  end do
  call mma_deallocate(red)
  if (rc /= 0) return
  ierr = 0
end subroutine ReadCholesky

subroutine ReadOne(ierr)
  use OneDat, only: AuxOne, sNoNuc, sNoOri
  integer(kind=iwp), intent(out) :: ierr
  integer(kind=iwp) :: comp, i, j, k, MPIFlag, np, opt, rc, rc2, s, sy
  logical(kind=iwp) :: opnd
  character(len=8) :: label
  real(kind=wp), allocatable :: buffer(:)
  np = sum(nTri_Elem(bs(1:ns)))
  call mma_allocate(buffer,np+4,Label='symmetry ONEINT buffer')
  hcore(:,:) = Zero
  rc = 0
  opnd = .false.
  if ((nProcs <= 1) .or. (.not. Is_Real_Par()) .or. (MyRank == 0)) then
    if (.not. AuxOne%Opn) then
      call OpnOne(rc,0,'ONEINT',41)
      opnd = (rc == 0)
    end if
    if (rc == 0) then
      opt = ibset(ibset(0,sNoOri),sNoNuc)
      comp = 1
      sy = 1
      label = 'OneHam'
      call RdOne(rc,opt,label,comp,buffer,sy)
      if (rc == 0) then
        k = 0
        do s=1,ns
          do i=1,bs(s)
            do j=1,i
              k = k+1
              hcore(off(s)+i,off(s)+j) = buffer(k)
              hcore(off(s)+j,off(s)+i) = buffer(k)
            end do
          end do
        end do
      end if
    end if
    if (opnd) then
      call ClsOne(rc2,0)
      if (rc2 /= 0) rc = rc2
    end if
  end if
  call mma_deallocate(buffer)
  message = 'Symmetry ONEINT read failed.'
  MPIFlag = 0
  if (rc /= 0) MPIFlag = 1
  if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
  if (MPIFlag /= 0) then
    if (rc /= 0) write(u6,'(A,I6,2A)') ' MBPT2 rank ',MyRank,': ',trim(message)
    rc = 1
    message = 'MBPT2 failed on at least one rank: see preceding diagnostics.'
  end if
  ierr = rc
  if (rc /= 0) return
  if ((nProcs > 1) .and. Is_Real_Par()) call GADGOp(hcore(1,1),size(hcore),'+')
end subroutine ReadOne

function AOIntegral(i,j,k,l)
  real(kind=wp) :: AOIntegral
  integer(kind=iwp), intent(in) :: i, j, k, l
  integer(kind=iwp) :: g
  AOIntegral = Zero
  g = Mul(symorb(i),symorb(j))
  if (g /= Mul(symorb(k),symorb(l))) return
  AOIntegral = blocks(g)%metric(pairindex(i,j),pairindex(k,l))
end function AOIntegral

subroutine ReferenceFock(ierr)
  integer(kind=iwp), intent(out) :: ierr
  integer(kind=iwp) :: first, g, i, iOnce, j, k, l, last, m, MPIFlag, mu, n, nu, other, p, s, spin, t, v
  real(kind=wp) :: charge, check, enuc, grad, oi, oj
  real(kind=wp), allocatable :: exchange(:,:), mat(:,:), vec(:,:), work(:,:)
  ierr = 1
  if (.not. MemoryOK(Ten*real(nb,kind=wp)**2+Four)) return
  call mma_allocate(hcore,nb,nb,Label='symmetry core Hamiltonian')
  call mma_allocate(density,nb,nb,2,Label='symmetry spin densities')
  call mma_allocate(fock,nb,nb,2,Label='symmetry spin Fock')
  call mma_allocate(work,nb,nb,Label='symmetry Fock work')
  call mma_allocate(mat,nb,nb,Label='symmetry MO Fock')
  call mma_allocate(vec,nb,nb,Label='symmetry AO vector')
  call mma_allocate(exchange,nb,nb,Label='symmetry exchange')
  build_fock: do iOnce=1,1
    call ReadOne(ierr)
    if (ierr /= 0) exit build_fock
    ierr = 1
    density(:,:,:) = Zero
    do s=1,ns
      n = bs(s)
      if (n == 0) cycle
      first = off(s)+1
      do spin=1,2
        call DGEMM_('N','T',n,n,occ(s,spin),One,coeff(first,first,spin),nb,coeff(first,first,spin),nb,Zero, &
                    density(first,first,spin),nb)
      end do
    end do
    fock(:,:,:) = Zero
    if ((nProcs <= 1) .or. (.not. Is_Real_Par()) .or. (MyRank == 0)) then
      fock(:,:,1) = hcore(:,:)
      fock(:,:,2) = hcore(:,:)
    end if
    if (cho) then
      do g=1,ns
        do v=1,blocks(g)%nlocal
          vec(:,:) = Zero
          do p=1,blocks(g)%np
            mu = blocks(g)%mu(p)
            nu = blocks(g)%nu(p)
            vec(mu,nu) = blocks(g)%vectors(p,v)
            vec(nu,mu) = blocks(g)%vectors(p,v)
          end do
          if (g == 1) then
            charge = sum((density(:,:,1)+density(:,:,2))*vec)
            fock(:,:,1) = fock(:,:,1)+charge*vec(:,:)
            fock(:,:,2) = fock(:,:,2)+charge*vec(:,:)
          end if
          do s=1,ns
            t = Mul(g,s)
            n = bs(s)
            m = bs(t)
            if (n*m == 0) cycle
            first = off(s)+1
            last = off(s)+n
            other = off(t)+1
            do spin=1,2
              call DGEMM_('N','N',n,m,m,One,vec(first,other),nb,density(other,other,spin),nb,Zero,work,nb)
              call DGEMM_('N','T',n,n,m,One,work,nb,vec(first,other),nb,Zero,exchange,nb)
              fock(first:last,first:last,spin) = fock(first:last,first:last,spin)-exchange(1:n,1:n)
            end do
          end do
        end do
      end do
    else if ((nProcs <= 1) .or. (.not. Is_Real_Par()) .or. (MyRank == 0)) then
      ! The conventional AO metric is replicated.  Build the small reference
      ! Fock deterministically on rank zero, exactly as in the serial path,
      ! then distribute it below.  MPI work-sharing remains in TransformPairs
      ! and Doubles, where it materially reduces the MP2 cost.
      do i=1,nb
        s = symorb(i)
        do j=off(s)+1,off(s)+bs(s)
          do k=1,nb
            t = symorb(k)
            do l=off(t)+1,off(t)+bs(t)
              charge = (density(k,l,1)+density(k,l,2))*AOIntegral(i,j,k,l)
              fock(i,j,1) = fock(i,j,1)+charge-density(k,l,1)*AOIntegral(i,k,j,l)
              fock(i,j,2) = fock(i,j,2)+charge-density(k,l,2)*AOIntegral(i,k,j,l)
            end do
          end do
        end do
      end do
    end if
    if ((nProcs > 1) .and. Is_Real_Par()) call GADGOp(fock(1,1,1),size(fock),'+')
    call Get_dScalar('PotNuc',enuc)
    check = enuc+Half*(sum(density(:,:,1)*(hcore+fock(:,:,1)))+sum(density(:,:,2)*(hcore+fock(:,:,2))))
    message = 'Reconstructed symmetry ROHF energy differs from RASSCF.'
    MPIFlag = 0
    if (abs(check-eref) > 1.0e-7_wp) MPIFlag = 1
    if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
    if (MPIFlag /= 0) exit build_fock
    ! Stationarity test in the shared spatial ROHF basis, before rotation.
    vec(:,:) = Zero
    do s=1,ns
      n = bs(s)
      if (n == 0) cycle
      first = off(s)+1
      do spin=1,2
        call DGEMM_('N','N',n,n,n,One,fock(first,first,spin),nb,coeff(first,first,1),nb,Zero,work,nb)
        call DGEMM_('T','N',n,n,n,One,coeff(first,first,1),nb,work,nb,Zero,mat,nb)
        do i=1,n
          oi = Zero
          if (i <= occ(s,spin)) oi = One
          do j=1,n
            oj = Zero
            if (j <= occ(s,spin)) oj = One
            vec(off(s)+i,off(s)+j) = vec(off(s)+i,off(s)+j)+(oi-oj)*mat(i,j)
          end do
        end do
      end do
    end do
    grad = maxval(abs(vec))
    message = 'ROHF symmetry stationarity check failed: tighten RASSCF convergence.'
    MPIFlag = 0
    if (grad > 1.0e-5_wp) MPIFlag = 1
    if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
    if (MPIFlag /= 0) exit build_fock
    ierr = 0
  end do build_fock
  call mma_deallocate(work)
  call mma_deallocate(mat)
  call mma_deallocate(vec)
  call mma_deallocate(exchange)
end subroutine ReferenceFock

subroutine TransformPairs(ierr)
  integer(kind=iwp), intent(out) :: ierr
  integer(kind=iwp) :: a, g, i, mu, nglobal, nlocal, np, nq, nu, p, q, spin, start
  real(kind=wp) :: required
  real(kind=wp), allocatable :: projection(:,:), work(:,:)
  ierr = 1
  do g=1,ns
    np = blocks(g)%np
    nq = blocks(g)%nq
    nlocal = blocks(g)%nlocal
    nglobal = blocks(g)%nglobal
    required = real(np,kind=wp)*real(nq+1,kind=wp)
    if (cho) then
      required = required+real(nq,kind=wp)*real(nglobal,kind=wp)
    else
      required = required+real(nq,kind=wp)**2
    end if
    if (.not. MemoryOK(required)) return
    call mma_allocate(projection,np,nq,Label='symmetry AO to OV projection')
    projection(:,:) = Zero
    do q=1,nq
      i = blocks(g)%qi(q)
      a = blocks(g)%qa(q)
      spin = blocks(g)%spin(q)
      do p=1,np
        mu = blocks(g)%mu(p)
        nu = blocks(g)%nu(p)
        ! An AO pair contributes only to the corresponding irrep pair.
        if (((symorb(mu) /= symorb(a)) .or. (symorb(nu) /= symorb(i))) .and. &
            ((symorb(nu) /= symorb(a)) .or. (symorb(mu) /= symorb(i)))) cycle
        projection(p,q) = coeff(mu,a,spin)*coeff(nu,i,spin)
        if (mu /= nu) projection(p,q) = projection(p,q)+coeff(nu,a,spin)*coeff(mu,i,spin)
      end do
    end do
    if (cho) then
      call mma_allocate(blocks(g)%projected,nq,nglobal,Label='global symmetry OV vectors')
      blocks(g)%projected(:,:) = Zero
      start = blocks(g)%voff+1
      if ((np > 0) .and. (nq > 0) .and. (nlocal > 0)) &
        call DGEMM_('T','N',nq,nlocal,np,One,projection,np,blocks(g)%vectors,np,Zero,blocks(g)%projected(1,start),nq)
      if ((nProcs > 1) .and. Is_Real_Par() .and. (nq*nglobal > 0)) &
        call GADGOp(blocks(g)%projected(1,1),size(blocks(g)%projected),'+')
      call mma_deallocate(blocks(g)%vectors)
    else
      call mma_allocate(blocks(g)%kernel,nq,nq,Label='symmetry OV integral kernel')
      call mma_allocate(work,np,1,Label='symmetry metric projection')
      blocks(g)%kernel(:,:) = Zero
      if ((np > 0) .and. (nq > 0)) then
        do q=1,nq
          if (mod(q-1,workers) /= rankid) cycle
          call DGEMM_('N','N',np,1,np,One,blocks(g)%metric,np,projection(1,q),np,Zero,work,np)
          call DGEMM_('T','N',nq,1,np,One,projection,np,work,np,Zero,blocks(g)%kernel(1,q),nq)
        end do
      end if
      if ((nProcs > 1) .and. Is_Real_Par() .and. (nq > 0)) call GADGOp(blocks(g)%kernel(1,1),size(blocks(g)%kernel),'+')
      call mma_deallocate(work)
      call mma_deallocate(blocks(g)%metric)
    end if
    call mma_deallocate(projection)
  end do
  ierr = 0
end subroutine TransformPairs

function IsOccupied(i,spin)
  logical(kind=iwp) :: IsOccupied
  integer(kind=iwp), intent(in) :: i, spin
  integer(kind=iwp) :: s
  s = symorb(i)
  IsOccupied = (i-off(s) > frozen(s)) .and. (i-off(s) <= occ(s,spin))
end function IsOccupied

function IsVirtual(a,spin)
  logical(kind=iwp) :: IsVirtual
  integer(kind=iwp), intent(in) :: a, spin
  IsVirtual = a-off(symorb(a)) > occ(symorb(a),spin)
end function IsVirtual

function MOIntegral(i,a,spin,j,b,other)
  real(kind=wp) :: MOIntegral
  integer(kind=iwp), intent(in) :: i, a, spin, j, b, other
  integer(kind=iwp) :: g, p, q
  g = Mul(symorb(i),symorb(a))
  MOIntegral = Zero
  if (g /= Mul(symorb(j),symorb(b))) return
  p = qindex(i,a,spin)
  q = qindex(j,b,other)
  if (cho) then
    if (blocks(g)%nglobal > 0) &
      MOIntegral = ddot_(blocks(g)%nglobal,blocks(g)%projected(p,1),blocks(g)%nq,blocks(g)%projected(q,1),blocks(g)%nq)
  else
    MOIntegral = blocks(g)%kernel(p,q)
  end if
end function MOIntegral

subroutine Doubles(energy,ierr)
  real(kind=wp), intent(out) :: energy(3)
  integer(kind=iwp), intent(out) :: ierr
  integer(kind=iwp) :: a, b, component, i, j, MPIFlag, other, paircount, spin
  real(kind=wp) :: den, val
  energy(:) = Zero
  ierr = 0
  do component=1,3
    spin = 1
    other = 1
    if (component == 2) then
      spin = 2
      other = 2
    else if (component == 3) then
      other = 2
    end if
    paircount = 0
    do i=1,nb
      if (.not. IsOccupied(i,spin)) cycle
      do j=1,nb
        if (.not. IsOccupied(j,other)) cycle
        if ((spin == other) .and. (j >= i)) cycle
        paircount = paircount+1
        if (mod(paircount-1,workers) /= rankid) cycle
        do a=1,nb
          if (.not. IsVirtual(a,spin)) cycle
          do b=1,nb
            if (.not. IsVirtual(b,other)) cycle
            if ((spin == other) .and. (b >= a)) cycle
            if (Mul(symorb(i),symorb(a)) /= Mul(symorb(j),symorb(b))) cycle
            den = eps(i,spin)+eps(j,other)-eps(a,spin)-eps(b,other)
            if (abs(den) <= 1.0e-12_wp) then
              ierr = 1
              cycle
            end if
            val = MOIntegral(i,a,spin,j,b,other)
            if (spin == other) val = val-MOIntegral(i,b,spin,j,a,spin)
            energy(component) = energy(component)+val*val/den
          end do
        end do
      end do
    end do
  end do
  message = 'Near-zero orbital-energy denominator in symmetry doubles.'
  MPIFlag = 0
  if (ierr /= 0) MPIFlag = 1
  if ((nProcs > 1) .and. Is_Real_Par()) call gaIgOP_SCAL(MPIFlag,'max')
  if (MPIFlag /= 0) then
    if (ierr /= 0) write(u6,'(A,I6,2A)') ' MBPT2 rank ',MyRank,': ',trim(message)
    ierr = 1
    message = 'MBPT2 failed on at least one rank: see preceding diagnostics.'
  end if
  if (ierr /= 0) return
  if ((nProcs > 1) .and. Is_Real_Par()) call GADGOp(energy(1),3,'+')
end subroutine Doubles

end module Open_Shell_Symmetry
