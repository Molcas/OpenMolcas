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

module Shannon_Trunc_Mod

implicit none
private

public :: Shannon_Trunc, Shannon_Trunc_Rot

contains

!> CITRuncation: truncated CI test in the CSF basis of the orbitals of the
!> final CI. For each N of the input list the N CSFs of largest weight in the
!> converged vector CI (CI-basis order) are selected and H is diagonalized in
!> the space they span (Lanczos with full reorthogonalization in that space,
!> started from the truncated vector, sigma vectors P H P from CI_Lib_Sigma).
!> Printed: the weight of the selected CSFs, the energy of the truncated,
!> renormalized vector, and the lowest eigenvalue in the selected space,
!> both relative to the full CI. With the exact SGUGA diagonal <I|H|I>
!> available (SG_Avail) the P-space eigenvector Psi_P is corrected at second
!> order from the rest Q of the space (Loewdin partitioning, diagonal H_QQ):
!> Epstein-Nesbet E2 = sum_Q <Q|H|Psi_P>^2/(E_P-H_QQ) (one sigma vector per N)
!> and its Brillouin-Wigner form E = E_P + sum_Q <Q|H|Psi_P>^2/(E-H_QQ),
!> solved by Newton from E_P; for N = 1 the latter is the SplitGAS energy of a
!> single CSF in fixed orbitals. nIntr: CSFs of Q with H_QQ < E_P.
subroutine Shannon_Trunc(iState,STSYM,nConf,CI,nTU,TU,nTUVX,TUVX,Basis)

  use Shannon_Monitor, only: TrN
  use CI_Lib_Checks, only: CI_File_To_Basis, CI_SG_Avail, CI_SG_HDiag_G
  use CI_Lib, only: CI_Lib_Sigma
  use BLAS_wrappers, only: ddot_, dgemv_
  use LAPACK_wrappers, only: dsyev_
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: Zero, One, Half
  use Definitions, only: wp, iwp, u6

  integer(kind=iwp), intent(in) :: iState, STSYM, nConf, nTU, nTUVX
  real(kind=wp), intent(in) :: CI(nConf), TU(nTU), TUVX(nTUVX)
  character(len=*), intent(in) :: Basis
  integer(kind=iwp) :: i, iBis, iN, iNew, Info, it, k, nIntr, nK, nWork
  real(kind=wp) :: cMax, dE, E0, E2, Ebw, Ek, Eprev, Etr, fd, fv, hi, lo, mid, rNorm, Wsel
  logical(kind=iwp) :: DoPT2
  integer(kind=iwp), allocatable :: Idx(:)
  real(kind=wp), allocatable :: Dg(:), Ev(:), Hs(:,:), Hw(:,:), Map(:), Ov(:), Q(:,:), Sg(:), SQ(:,:), V(:), Work(:)
  integer(kind=iwp), parameter :: MxK = 40
  ! ThrBis: relative width at which the bisection for the selection threshold stops; ThrLin: norm below which a new
  ! Lanczos vector is linearly dependent; ThrDg: relative deviation of the exact diagonal from <I|H|I> that is
  ! reported; ThrBW: convergence of the Brillouin-Wigner energy
  real(kind=wp), parameter :: ThrBis = 1.0e-15_wp, ThrBW = 1.0e-10_wp, ThrDg = 1.0e-8_wp, ThrE = 1.0e-8_wp, ThrLin = 1.0e-10_wp

  if (.not. allocated(TrN)) return
  call mma_allocate(V,nConf,Label='TrV')
  call mma_allocate(Sg,nConf,Label='TrSg')
  V(:) = Zero
  Sg(:) = Zero

  ! energy of the full vector with the same sigma routine
  rNorm = sqrt(dDot_(nConf,CI,1,CI,1))
  V(1:nConf) = CI(:)/rNorm
  call CI_Lib_Sigma(iState,0,STSYM,STSYM,.false.,.true.,nTU,TU,nTUVX,TUVX,nConf,V,nConf,Sg)
  E0 = dDot_(nConf,V,1,Sg,1)
  cMax = maxval(abs(V(1:nConf)))

  ! exact diagonal <I|H|I> (split-graph order) permuted to the CI-basis order
  DoPT2 = CI_SG_Avail()
  if (DoPT2) then
    call mma_allocate(Dg,nConf,Label='TrDg')
    call mma_allocate(Map,nConf,Label='TrMap')
    call CI_SG_HDiag_G('FAST',iState,nConf,STSYM,TUVX,nTUVX,TU,nTU,Sg)
    do i=1,nConf
      Map(i) = real(i,kind=wp)
    end do
    call CI_File_To_Basis(iState,STSYM,nConf,Map,Dg)
    Map(:) = Dg(:)
    do i=1,nConf
      Dg(i) = Sg(nint(abs(Map(i)),kind=iwp))
    end do
    call mma_deallocate(Map)
    Sg(:) = Zero
  end if

  write(u6,*)
  write(u6,'(6X,A)') repeat('=',100)
  write(u6,'(6X,A)') 'CITRuncation: CI in the N CSFs of largest weight, '//trim(Basis)
  write(u6,'(6X,A,F20.10)') 'Energy of the full vector (active part):',E0
  write(u6,'(6X,A,I12)') 'CSFs in the full space:',nConf
  write(u6,'(6X,A)') 'dE(trunc): energy of the truncated, renormalized vector; dE(diag): lowest eigenvalue of H in the'
  write(u6,'(6X,A)') 'space of the N CSFs (Lanczos); both relative to the full CI, in E_h'
  if (DoPT2) then
    write(u6,'(6X,A)') 'dE(EN2), dE(BW): dE(diag) with the second-order correction from the other CSFs (Epstein-Nesbet,'
    write(u6,'(6X,A)') 'exact diagonal; Brillouin-Wigner, self-consistent in E); nIntr: other CSFs with H_QQ < E_P'
    write(u6,'(6X,A)') '         N   weight(N)       dE(trunc)        dE(diag)   Lanczos it.         dE(EN2)          dE(BW)'// &
                       '      nIntr'
  else
    write(u6,'(6X,A)') '         N   weight(N)       dE(trunc)        dE(diag)   Lanczos it.'
  end if

  call mma_allocate(Hs,MxK,MxK,Label='TrHs')
  call mma_allocate(Hw,MxK,MxK,Label='TrHw')
  call mma_allocate(Ev,MxK,Label='TrEv')
  call mma_allocate(Ov,MxK,Label='TrOv')
  nWork = 3*MxK
  call mma_allocate(Work,nWork,Label='TrWork')

  do iN=1,size(TrN)
    ! threshold on |c| that selects (at least) TrN(iN) CSFs
    if (TrN(iN) >= nConf) then
      lo = Zero
    else
      lo = Zero
      hi = cMax
      do iBis=1,100
        mid = Half*(lo+hi)
        if (count(abs(V(1:nConf)) >= mid) >= TrN(iN)) then
          lo = mid
        else
          hi = mid
        end if
        if (hi-lo <= ThrBis*cMax) exit
      end do
    end if
    nK = count(abs(V(1:nConf)) >= lo)
    call mma_allocate(Idx,nK,Label='TrIdx')
    k = 0
    do i=1,nConf
      if (abs(V(i)) >= lo) then
        k = k+1
        Idx(k) = i
      end if
    end do
    call mma_allocate(Q,nK,MxK,Label='TrQ')
    call mma_allocate(SQ,nK,MxK,Label='TrSQ')
    Q(:,1) = V(Idx)
    Wsel = dDot_(nK,Q(:,1),1,Q(:,1),1)
    Q(:,1) = Q(:,1)/sqrt(Wsel)
    Eprev = Zero
    Etr = Zero
    Ek = Zero
    it = 0
    do k=1,min(MxK,nK)
      it = k
      Sg(:) = Zero
      Sg(Idx) = Q(:,k)
      call CI_Lib_Sigma(iState,0,STSYM,STSYM,.false.,.true.,nTU,TU,nTUVX,TUVX,nConf,Sg,nConf,V)
      SQ(:,k) = V(Idx)
      do i=1,k
        Hs(i,k) = dDot_(nK,Q(:,i),1,SQ(:,k),1)
        Hs(k,i) = Hs(i,k)
      end do
      Hw(1:k,1:k) = Hs(1:k,1:k)
      call dsyev_('V','L',k,Hw,MxK,Ev,Work,nWork,Info)
      Ek = Ev(1)
      if (k == 1) Etr = Ek
      if ((k > 1) .and. (abs(Ek-Eprev) < ThrE)) exit
      Eprev = Ek
      if (k == min(MxK,nK)) exit
      ! next Lanczos vector: P H q_k orthogonalized to all previous ones (twice)
      Q(:,k+1) = SQ(:,k)
      do i=1,2
        call DGEMV_('T',nK,k,One,Q,nK,Q(:,k+1),1,Zero,Ov,1)
        call DGEMV_('N',nK,k,-One,Q,nK,Ov,1,One,Q(:,k+1),1)
      end do
      rNorm = sqrt(dDot_(nK,Q(:,k+1),1,Q(:,k+1),1))
      if (rNorm < ThrLin) exit
      Q(:,k+1) = Q(:,k+1)/rNorm
    end do
    if (DoPT2) then
      ! Psi_P = Q z (z: lowest eigenvector of the last Lanczos matrix), V = H Psi_P
      Sg(:) = Zero
      do i=1,it
        Sg(Idx) = Sg(Idx)+Hw(i,1)*Q(:,i)
      end do
      rNorm = sqrt(dDot_(nConf,Sg,1,Sg,1))
      Sg(1:nConf) = Sg(1:nConf)/rNorm
      call CI_Lib_Sigma(iState,0,STSYM,STSYM,.false.,.true.,nTU,TU,nTUVX,TUVX,nConf,Sg,nConf,V)
      Ek = dDot_(nConf,Sg,1,V,1)
      ! consistency of the permuted diagonal: for one CSF E_P = H_II
      if ((nK == 1) .and. (abs(Dg(Idx(1))-Ek) > ThrDg*max(One,abs(Ek)))) &
        write(u6,'(6X,A,2F20.10)') 'CITRuncation: WARNING, diagonal and sigma disagree for a single CSF:',Dg(Idx(1)),Ek
      V(Idx) = Zero
      E2 = Zero
      nIntr = 0
      do i=1,nConf
        if (V(i) == Zero) cycle
        E2 = E2+V(i)**2/(Ek-Dg(i))
        if (Dg(i) < Ek) nIntr = nIntr+1
      end do
      ! Brillouin-Wigner: f(E) = E-E_P-sum V^2/(E-D) = 0 by Newton from E_P
      Ebw = Ek
      do iNew=1,100
        fv = Ebw-Ek
        fd = One
        do i=1,nConf
          if (V(i) == Zero) cycle
          fv = fv-V(i)**2/(Ebw-Dg(i))
          fd = fd+V(i)**2/(Ebw-Dg(i))**2
        end do
        dE = -fv/fd
        Ebw = Ebw+dE
        if (abs(dE) < ThrBW) exit
      end do
      write(u6,'(6X,I10,F12.8,2ES16.6,I8,2ES16.6,I11)') nK,Wsel,Etr-E0,Ek-E0,it,Ek+E2-E0,Ebw-E0,nIntr
    else
      write(u6,'(6X,I10,F12.8,2ES16.6,I8)') nK,Wsel,Etr-E0,Ek-E0,it
    end if
    call mma_deallocate(SQ)
    call mma_deallocate(Q)
    call mma_deallocate(Idx)
    ! restore the normalized full vector for the next selection
    V(1:nConf) = CI(:)/sqrt(dDot_(nConf,CI,1,CI,1))
  end do
  write(u6,'(6X,A)') repeat('=',100)

  if (DoPT2) call mma_deallocate(Dg)
  call mma_deallocate(Work)
  call mma_deallocate(Ov)
  call mma_deallocate(Ev)
  call mma_deallocate(Hw)
  call mma_deallocate(Hs)
  call mma_deallocate(Sg)
  call mma_deallocate(V)

end subroutine Shannon_Trunc

!> CITRuncation in the Shannon orbitals: the active integrals TU (packed
!> triangle) and TUVX (packed triangle of packed pairs) are transformed with
!> U (C_new(:,j) = sum_i U(i,j) C(:,i), C1 only) and the test is repeated for
!> the rotated vector CIF (file order).
subroutine Shannon_Trunc_Rot(iState,STSYM,nConf,CIF,nAc,U,nTU,TU,nTUVX,TUVX)

  use Index_Functions, only: iTri, nTri_Elem
  use CI_Lib_Checks, only: CI_File_To_Basis
  use BLAS_wrappers, only: dgemm_
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: Zero, One
  use Definitions, only: wp, iwp

  integer(kind=iwp), intent(in) :: iState, STSYM, nConf, nAc, nTU, nTUVX
  real(kind=wp), intent(in) :: CIF(nConf), U(nAc,nAc), TU(nTU), TUVX(nTUVX)
  integer(kind=iwp) :: p, q, r, s
  real(kind=wp), allocatable :: CIB(:), F(:,:), G(:,:,:,:), G2(:,:,:,:), TUn(:), TUVXn(:)

  if (nTU /= nTri_Elem(nAc)) return
  call mma_allocate(F,nAc,nAc,Label='TrF')
  call mma_allocate(G,nAc,nAc,nAc,nAc,Label='TrG')
  call mma_allocate(G2,nAc,nAc,nAc,nAc,Label='TrG2')
  do p=1,nAc
    do q=1,p
      F(p,q) = TU(iTri(p,q))
      F(q,p) = F(p,q)
    end do
  end do
  call DGEMM_('N','N',nAc,nAc,nAc,One,F,nAc,U,nAc,Zero,G2,nAc)
  call DGEMM_('T','N',nAc,nAc,nAc,One,U,nAc,G2,nAc,Zero,F,nAc)
  do p=1,nAc
    do q=1,nAc
      do r=1,nAc
        do s=1,nAc
          G(p,q,r,s) = TUVX(iTri(iTri(p,q),iTri(r,s)))
        end do
      end do
    end do
  end do
  ! four quarter transformations
  call Quarter(G,G2)
  call Quarter(G2,G)
  call Quarter(G,G2)
  call Quarter(G2,G)
  call mma_allocate(TUn,nTU,Label='TrTUn')
  call mma_allocate(TUVXn,nTUVX,Label='TrTUVXn')
  TUVXn(:) = Zero
  do p=1,nAc
    do q=1,p
      TUn(iTri(p,q)) = F(p,q)
      do r=1,nAc
        do s=1,r
          if (iTri(p,q) >= iTri(r,s)) TUVXn(iTri(iTri(p,q),iTri(r,s))) = G(p,q,r,s)
        end do
      end do
    end do
  end do
  call mma_allocate(CIB,nConf,Label='TrCIB')
  call CI_File_To_Basis(iState,STSYM,nConf,CIF,CIB)
  call Shannon_Trunc(iState,STSYM,nConf,CIB,nTU,TUn,nTUVX,TUVXn,'Shannon orbitals ($Project.ShaOrb)')
  call mma_deallocate(CIB)
  call mma_deallocate(TUVXn)
  call mma_deallocate(TUn)
  call mma_deallocate(G2)
  call mma_deallocate(G)
  call mma_deallocate(F)

  contains

  !> B(q,r,s,p') = sum_p A(p,q,r,s) U(p,p'): transform the first index and
  !> move it to the end (four calls transform all indices).
  subroutine Quarter(A,B)
    real(kind=wp), intent(in) :: A(nAc,nAc**3)
    real(kind=wp), intent(out) :: B(nAc**3,nAc)
    call DGEMM_('T','N',nAc**3,nAc,nAc,One,A,nAc,U,nAc,Zero,B,nAc**3)
  end subroutine Quarter

end subroutine Shannon_Trunc_Rot

end module Shannon_Trunc_Mod
