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
! Copyright (C) 2022-2026, Andy Kaiser                                 *
!***********************************************************************

subroutine frenkelexc(Frenkeltri,dim,nst1,nst2,ovlp,H0_arr,M_arr,tag)
! Both cases solve the ordinary eigenvalue problem for the Lowdin-transformed
! Hamiltonian up to O(S^2),
!   Htilde = Sigma^(-1/2) H Sigma^(-1/2)
!          = H0 + K + X2 - Sigma2*(H0+K) - (H0+K)*Sigma2,
!   Sigma  = I + 2*Sigma2,  2*Sigma2_IJ = 2P_IJ - delta_IJ*(P_II+P_JJ),
! i.e. Sigma2 has a zero diagonal and Sigma2_IJ = P_IJ = S_IJ/2 (I /= J).
! The monomer energies E drop out of all O(S^2) terms: the (H_A+H_B) part of
! HP+PH gives (E_I+E_J)*P_IJ, which cancels against the E part of the
! normalisation term (diagonal) and of the Lowdin term (off-diagonal).
! calc_sapt contains only the intermolecular (V) part of HP+PH, so both the
! normalisation term and the Lowdin term are built with H0 = elstat only:
!   Frenkeltri : E + elstat + K + X2 (V part of HP+PH, calc_sapt), hartree
!   H0_arr     : elstat_IJ (the monomer energies are added here)
!   M_arr      : elstat_IJ + K_IJ (H0+K of the Lowdin term, without E)
! tag = ''   : P1EX
! tag = '_K' : KCOUL, H = E + elstat + K (HP + PH exchange) with S = 1, so
!              P = 0 and Sigma2 = 0 (no normalisation and no Lowdin term)
!              (results stored as E_FRENKEL_K and FRENKEL_OSCSTR_K)

use Index_Functions, only: nTri_Elem
use Exc_IO, only: Exc_GetR, Exc_Len, ExcDip, ExcEner
use frenkel_global_vars, only: excl, iTyp, jTyp, nestla, nestlb, SizeCons, valst
use BLAS_wrappers, only: dgemm_
use LAPACK_wrappers, only: dsyev_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two, Three, auToEV ! add Half if the Lowdin correction (BSSE) is re-enabled
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: dim, nst1, nst2
real(kind=wp), intent(inout) :: Frenkeltri(nTri_Elem(dim)), ovlp(nTri_Elem(dim)), H0_arr(nTri_Elem(dim))
real(kind=wp), intent(in) :: M_arr(nTri_Elem(dim))
character(len=*), intent(in) :: tag
! ij, H0el, Pdiag:  normalisation of H by subtraction (see below)
! corr1, corrN, H0d, tmpm: normalisation terms for the analysis output (packed, hartree) and diagonal parts
! corrL, Mmat, Sig2: Lowdin term -(Sigma2*M + M*Sigma2), M = elstat + K (hartree)
! keyword SIZE (SizeCons): couplings, normalisation term and Sigma2 between the
! ground state |11> and the excited states are set to zero (size consistency)
! withS: .true. for P1EX (overlap, normalisation and Lowdin analysis printed),
! .false. for KCOUL (S = 1)
integer(kind=iwp) :: a, b, I, ij, info, iPL, J, K, L, lwork, ntrans, run, tri
real(kind=wp) :: corr1, DIPNORM, GS
logical(kind=iwp) :: withS
real(kind=wp), allocatable :: corrL(:,:), corrN(:), Dip1(:,:,:), Dip2(:,:,:), DipFrintermx(:,:), DipFrintermx2(:,:), &
                              DipFrintermy(:,:), DipFrintermy2(:,:), DipFrintermz(:,:), DipFrintermz2(:,:), DipFrx(:,:), &
                              DipFry(:,:), DipFrz(:,:), E_FRENKEL(:), EDIFF(:), EigEn(:), EigEnHa(:), eigval(:), Frenkelquad(:,:), &
                              Frenkelsq(:), H0_mtx(:,:), H0d(:), H0el(:), Mmat(:,:), OSCSTR(:), ovlp_mtx(:,:), Pdiag(:), &
                              Rassi1(:), Rassi2(:), Sig2(:,:), tmpm(:,:), work1(:)
character(len=8), allocatable :: Hamelembra(:), Hamelemket(:)
integer(kind=iwp), external :: iPrintLevel
#ifdef _DEBUGPRINT_
logical(kind=iwp), parameter :: debug_rassi_code = .true.
#else
logical(kind=iwp), parameter :: debug_rassi_code = .false.
#endif

2 format(5X,(1x,I4,3x,I4,3x,F18.8,3x,F18.8,3x,F18.8,3x,F18.8,3x,F18.8,3x,F18.8))
3 format(6X,A,5x,A,6x,A,6x,A,19x,A,19x,A,19x,A,13x,A)
443 format(3x,I4,3x,I4,3x,F18.8,3x,F18.8,3x,F18.8)
551 format(5X,A,4x,A,10x,A,20x,A,20x,A)

withS = (len_trim(tag,kind=iwp) == 0)
write(u6,*)
if (withS) then
  write(u6,*) '***** Frenkel exciton Hamiltonian: Lowdin-transformed H up to O(S^2) (P1EX) *****'
  write(u6,'(1X,A)') 'H_IJ = delta_IJ*(E_A+E_B)            monomer energies (diagonal)'
  write(u6,'(1X,A)') '     + elstat_IJ + Vexch_IJ          couplings (section above)'
  write(u6,'(1X,A)') '     - (P_I+P_J)*elstat_IJ           normalisation term, P_I = (S_II-1)/2'
  write(u6,'(1X,A)') '     - [Sigma2*M + M*Sigma2]_IJ      Lowdin term, M = elstat + K,'
  write(u6,'(1X,A)') '                                     Sigma2_IJ = S_IJ/2 (I /= J), Sigma2_II = 0'
  write(u6,'(1X,A)') '     - <11|H|11>*delta_IJ            energies relative to |11>'
else
  write(u6,*) '***** Frenkel exciton Hamiltonian: H = E + elstat + K, orthogonal basis (KCOUL) *****'
  write(u6,'(1X,A)') 'H_IJ = delta_IJ*(E_A+E_B) + elstat_IJ + K_IJ - <11|H|11>*delta_IJ'
  write(u6,'(1X,A)') '(S = 1: no normalisation term, no Lowdin term)'
end if
write(u6,*)
call GETPRINTLEVEL()
iPL = iPrintLevel(-1)

call mma_allocate(Frenkelsq,dim*dim)
call mma_allocate(Frenkelquad,dim,dim)
call mma_allocate(Rassi1,nst1)
call mma_allocate(Rassi2,nst2)
call mma_allocate(E_FRENKEL,dim)

!=======================================================================
! read in rassi energies of both monomers to add them
! to the diagonal elements
!=======================================================================
if (debug_rassi_code) write(u6,*) 'iTyp=',iTyp,'jTyp=',jTyp

if (iTyp < jTyp) then
  write(u6,*) 'Monomer B was calculated first.'
  write(u6,*) 'Index 1 refers to A.'
else
  write(u6,*) 'Monomer A was calculated first.'
  write(u6,*) 'Index 1 refers to B.'
  iTyp = 2
  jTyp = 1
end if

write(u6,'(A,1X,I1,A,I3.3)') 'Number of states of system',iTyp,'=',nst1
write(u6,'(A,1X,I1,A,I3.3)') 'Number of states of system',jTyp,'=',nst2
! RASSI state energies of both monomers
call Exc_GetR(iTyp,ExcEner,0,0,Rassi1,nst1)
call Exc_GetR(jTyp,ExcEner,0,0,Rassi2,nst2)

! add rassi energies to diag of exciton coupl matrix
do i=1,nst1
  write(u6,*) 'State energy of system 1',Rassi1(i)
end do
do i=1,nst2
  write(u6,*) 'State energy of system 2',Rassi2(i)
end do

! H0 without the monomer energies (= elstat), needed for the normalisation term
call mma_allocate(H0el,nTri_Elem(dim),Label='H0el')
H0el(:) = H0_arr(:)

tri = 0
do a=1,nst1
  do b=1,nst2
    if ((a /= 1) .or. (b /= 1)) then
      if (EXCL) then
        if ((all(nestla /= a)) .or. (all(nestlb /= b))) cycle
      else
        if ((a <= valst) .and. (b <= valst)) cycle
        if ((a > valst) .and. (b > valst)) cycle
      end if
    end if
    tri = tri+1
    Frenkeltri(nTri_Elem(tri)) = Frenkeltri(nTri_Elem(tri))+Rassi1(a)+Rassi2(b)
    H0_arr(nTri_Elem(tri)) = H0_arr(nTri_Elem(tri))+Rassi1(a)+Rassi2(b)
    if (debug_rassi_code) then
      write(u6,*) 'tri counter',tri
      write(u6,*) 'add energies 1 and 2',Rassi1(a),Rassi2(b)
    end if
  end do
end do

!=======================================================================
! normalisation by subtraction, up to O(S^2) (in hartree, before any shift):
!   P_I      = <Psi_I|P|Psi_I> = (S_II-1)/2
!   H_IJ     = H_IJ - (P_I+P_J)*H0_IJ
! with H0_IJ = elstat (intermolecular part only, without monomer energies)
! With the keyword SIZE (size consistency) the couplings between the ground state
! |11> (index 1) and the excited states are zero in H, so the normalisation term
! is zero there as well.
!=======================================================================
call mma_allocate(Pdiag,dim,Label='Pdiag')
do i=1,dim
  Pdiag(i) = (ovlp(nTri_Elem(i))-One)/Two
end do
if (withS) then
  write(u6,*) 'P_II = <Psi_I|P|Psi_I> = (S_II-1)/2 of the basis states:'
  do i=1,dim
    write(u6,'(1X,I4,ES18.8)') i,Pdiag(i)
  end do
end if

call mma_allocate(corrN,nTri_Elem(dim),Label='corrN')
corrN(:) = Zero
do i=1,dim
  do j=1,i
    if (SizeCons .and. (j == 1) .and. (i > 1)) cycle
    ij = nTri_Elem(i-1)+j
    corr1 = -(Pdiag(i)+Pdiag(j))*H0el(ij)
    Frenkeltri(ij) = Frenkeltri(ij)+corr1
    corrN(ij) = corr1
  end do
end do
! diagonal part for the analysis output: elstat_II
call mma_allocate(H0d,dim,Label='H0d')
do i=1,dim
  H0d(i) = H0el(nTri_Elem(i))
end do
call mma_deallocate(H0el)

!=======================================================================
! Lowdin term up to O(S^2) (hartree, before any shift):
!   H_IJ = H_IJ - [Sigma2*M + M*Sigma2]_IJ,  M = elstat + K
!   Sigma2_IJ = S_IJ/2 (I /= J), Sigma2_II = 0
! With SIZE, Sigma2 and M vanish between |11> and the excited states, so the
! Lowdin term vanishes there as well.
!=======================================================================
call mma_allocate(Sig2,dim,dim,Label='Sig2')
call mma_allocate(Mmat,dim,dim,Label='Mmat')
call mma_allocate(tmpm,dim,dim,Label='tmpm')
call mma_allocate(corrL,dim,dim,Label='corrL')
Sig2(:,:) = Zero
do i=2,dim
  do j=1,i-1
    if (SizeCons .and. (j == 1)) cycle
    Sig2(i,j) = ovlp(nTri_Elem(i-1)+j)/Two
    Sig2(j,i) = Sig2(i,j)
  end do
end do
call square(M_arr,Mmat,1,dim,dim)
call dgemm_('N','N',dim,dim,dim,One,Sig2,dim,Mmat,dim,Zero,tmpm,dim)
do i=1,dim
  do j=1,dim
    corrL(i,j) = -(tmpm(i,j)+tmpm(j,i))
  end do
end do
do i=1,dim
  do j=1,i
    ij = nTri_Elem(i-1)+j
    Frenkeltri(ij) = Frenkeltri(ij)+corrL(i,j)
  end do
end do
call mma_deallocate(Mmat)
call mma_deallocate(tmpm)

! subtract gs energy (after the normalisation and the Lowdin term, before the diagonalisation)
gs = Frenkeltri(1)
do i=1,dim
  Frenkeltri(nTri_Elem(i)) = Frenkeltri(nTri_Elem(i))-gs
end do

! convert to eV
Frenkeltri(:) = Frenkeltri(:)*auToEV
call mma_allocate(H0_mtx,dim,dim)
call square(H0_arr,H0_mtx,1,dim,dim)

!=======================================================================
! overlap matrix (only printed for analysis; it enters the Hamiltonian via
! the normalisation term and the Lowdin term above)
!=======================================================================
call mma_allocate(ovlp_mtx,dim,dim)
call square(ovlp,ovlp_mtx,1,dim,dim)
if (withS) then
  write(u6,*) 'Overlap matrix S unnormalized:'
  do i=1,dim
    write(u6,'(1000E18.8)') (ovlp_mtx(i,j),j=1,dim)
  end do
end if

! The Lowdin transformation is done up to O(S^2) by the normalisation term and
! the Lowdin term above; an explicit transformation of H and of the eigenvectors
! with 1/sqrt(S) = 1-P is not used.

!=======================================================================
! make a full Hamilton matrix from the lower triangular
!=======================================================================
call square(Frenkeltri,Frenkelsq,1,dim,dim)
if (debug_rassi_code) then
  write(u6,*) 'Frenkelsq:'
  do i=1,dim
    write(u6,'(1000ES18.8)') (Frenkelsq(j+(i-1)*dim),j=1,dim)
  end do
end if
! form a real quadratic matrix from Frenkelsq -> Frenkelquad
run = 0
do i=1,dim
  do j=1,dim
    run = run+1
    Frenkelquad(i,j) = Frenkelsq(run)
  end do
end do

call mma_allocate(Hamelembra,dim)
call mma_allocate(Hamelemket,dim)
tri = 0
do a=1,nst1
  do b=1,nst2
    if ((a /= 1) .or. (b /= 1)) then
      if (EXCL) then
        if ((all(nestla /= a)) .or. (all(nestlb /= b))) cycle
      else
        if ((a <= valst) .and. (b <= valst)) cycle
        if ((a > valst) .and. (b > valst)) cycle
      end if
    end if
    tri = tri+1
    write(Hamelemket(tri),'(A,I3.3,I3.3,A)') '|',a,b,'>'
    write(Hamelembra(tri),'(A,I3.3,I3.3,A)') '<',a,b,'|'
  end do
end do

write(u6,*) 'Frenkel Hamiltonian [eV] (all terms, relative to <11|H|11>):'
write(u6,'(11X)',advance='NO')
write(u6,'(100(A,8X))',advance='YES') (Hamelemket(i),i=1,dim)
do i=1,dim
  write(u6,'(A,1X,100(ES16.8))') Hamelembra(i),(Frenkelquad(i,j),j=1,dim)
end do

!=======================================================================
! analysis of the normalisation term -(P_I+P_J)*H0_IJ with H0_IJ = elstat_IJ
!=======================================================================
if (withS) then
  write(u6,*) 'Normalisation term on the diagonal, -2*P_I*elstat_II:'
  write(u6,'(1X,A8,1X,A16,1X,A18,1X,A22)') 'state','P_I','elstat_II [Eh]','-2P_I*elstat [eV]'
  do i=1,dim
    write(u6,'(1X,A8,1X,ES16.8,1X,ES18.8,1X,ES22.10)') Hamelembra(i),Pdiag(i),H0d(i),corrN(nTri_Elem(i))*auToEV
  end do

  call mma_allocate(tmpm,dim,dim,Label='tmpm')
  call square(corrN,tmpm,1,dim,dim)
  write(u6,*) 'Normalisation term -(P_I+P_J)*elstat_IJ [eV]:'
  write(u6,'(11X)',advance='NO')
  write(u6,'(100(A,8X))',advance='YES') (Hamelemket(i),i=1,dim)
  do i=1,dim
    write(u6,'(A,1X,100(ES16.8))') Hamelembra(i),(tmpm(i,j)*auToEV,j=1,dim)
  end do
  call mma_deallocate(tmpm)

  write(u6,*) 'Overlap normalized (Sigma = I + 2*Sigma2, Sigma2_IJ = S_IJ/2 for I /= J):'
  write(u6,'(11X)',advance='NO')
  write(u6,'(100(A,8X))',advance='YES') (Hamelemket(i),i=1,dim)
  do i=1,dim
    write(u6,'(A,1X,100(ES16.8))') Hamelembra(i),(Two*Sig2(i,j),j=1,i-1),One,(Two*Sig2(i,j),j=i+1,dim)
  end do

  write(u6,*) 'Lowdin term -(Sigma2*(elstat+K) + (elstat+K)*Sigma2) [eV]:'
  write(u6,'(11X)',advance='NO')
  write(u6,'(100(A,8X))',advance='YES') (Hamelemket(i),i=1,dim)
  do i=1,dim
    write(u6,'(A,1X,100(ES16.8))') Hamelembra(i),(corrL(i,j)*auToEV,j=1,dim)
  end do
end if
call mma_deallocate(corrN)
call mma_deallocate(H0d)
call mma_deallocate(Sig2)
call mma_deallocate(corrL)

call mma_allocate(eigval,dim)

!=======================================================================
! ordinary eigenvalue problem H C = C E (orthogonal basis, no overlap)
!=======================================================================
info = 0
lwork = max(dim*dim,3*dim)
call mma_allocate(work1,lwork)
call dsyev_('V','L',dim,Frenkelquad,dim,eigval,work1,lwork,info)
if (info /= 0) then
  write(u6,*) ' Error in the diagonalization of the Frenkel Hamiltonian!'
  write(u6,*) ' Dsyev exited with code:',info
  call Abend()
end if

! eigenvectors
write(u6,*) 'Frenkel eigenvectors (column wise):'
write(u6,'(11X)',advance='NO')
write(u6,'(100(I3.3,13X))',advance='YES') (i,i=1,dim)
do i=1,dim
  write(u6,'(A,1X,100(ES16.8))') Hamelembra(i),(Frenkelquad(i,j),j=1,dim)
end do

! eigenvalues
write(u6,*) 'Hamiltonian eigenvalues [eV]:'
do i=1,dim
  E_FRENKEL(i) = eigval(i)
  write(u6,*) eigval(i)
end do

call Add_Info('E_FRENKEL'//trim(tag),E_FRENKEL,dim,6)

call mma_deallocate(E_FRENKEL)
call mma_deallocate(Hamelembra)
call mma_deallocate(Hamelemket)

ntrans = 0
do i=1,dim-1
  ntrans = ntrans+i
end do

!=======================================================================
! transition dipole matrices of both monomers (RASSI states, all pairs)
! from the monomer files; the lower triangle <j|r|i> (j > i) is used for
! both triangles and the diagonal (permanent dipoles) is set to zero
!=======================================================================
call mma_allocate(Dip1,nst1,nst1,3)
call mma_allocate(Dip2,nst2,nst2,3)
call mma_allocate(EigEn,dim)
call mma_allocate(EigEnHa,dim)
call mma_allocate(EDIFF,ntrans)
call mma_allocate(OSCSTR,ntrans)
call mma_allocate(DipFrx,dim,dim)
call mma_allocate(DipFry,dim,dim)
call mma_allocate(DipFrz,dim,dim)
call mma_allocate(DipFrintermx,dim,dim)
call mma_allocate(DipFrintermx2,dim,dim)
call mma_allocate(DipFrintermy,dim,dim)
call mma_allocate(DipFrintermy2,dim,dim)
call mma_allocate(DipFrintermz,dim,dim)
call mma_allocate(DipFrintermz2,dim,dim)

call Get_Dip(iTyp,nst1,Dip1)
call Get_Dip(jTyp,nst2,Dip2)

write(u6,*) 'Transition dipole vectors of system 1:'
write(u6,551) 'from','to','x','y','z'
do i=1,nst1
  do j=i+1,nst1
    write(u6,443) i,j,(Dip1(i,j,k),k=1,3)
  end do
end do

write(u6,*) 'Transition dipole vectors of system 2:'
write(u6,551) 'from','to','x','y','z'
do i=1,nst2
  do j=i+1,nst2
    write(u6,443) i,j,(Dip2(i,j,k),k=1,3)
  end do
end do

write(u6,*) 'relative excitonic state eigenenergies [eV]:'
do i=1,dim
  EigEn(i) = eigval(i)-eigval(1)
  write(u6,*) 'EigEn:',i,EigEn(i)
end do

if (iPL >= 3) then
  write(u6,*) 'relative excitonic state eigenenergies in hartree:'
  do i=1,dim
    ! EigEn is in eV
    EigEnHa(i) = EigEn(i)/auToEV
    write(u6,*) 'EigEn:',i,EigEnHa(i)
  end do
end if

!=======================================================================
! dipole matrix in the product basis and transformation to the
! excitonic basis, x component
!=======================================================================
a = 0
b = 0
DipFrx(:,:) = Zero
do i=1,nst1
  do k=1,nst2
    if ((i /= 1) .or. (k /= 1)) then
      if (excl) then
        if ((all(nestla /= i)) .or. (all(nestlb /= k))) cycle
      else
        if ((i <= valst) .and. (k <= valst)) cycle
        if ((i > valst) .and. (k > valst)) cycle
      end if
    end if
    a = a+1
    b = 0
    do j=1,nst1
      do l=1,nst2
        if ((j /= 1) .or. (l /= 1)) then
          if (EXCL) then
            if ((all(nestla /= j)) .or. (all(nestlb /= l))) cycle
          else
            if ((j <= valst) .and. (l <= valst)) cycle
            if ((j > valst) .and. (l > valst)) cycle
          end if
        end if
        b = b+1
        if (k == l) DipFrx(a,b) = Dip1(i,j,1)
        if (i == j) DipFrx(a,b) = Dip2(k,l,1)
      end do
    end do
  end do
end do

if (iPL >= 3) then
  write(u6,*) 'DipFrx:'
  do i=1,dim
    write(u6,'(100ES18.8)') (DipFrx(i,j),j=1,dim)
  end do
end if

! transform dipole matrix in dipole basis
! Frenkelquad contains the eigenvectors
call dgemm_('N','N',dim,dim,dim,One,DipFrx,dim,Frenkelquad,dim,Zero,DipFrintermx,dim)
call dgemm_('T','N',dim,dim,dim,One,Frenkelquad,dim,DipFrintermx,dim,Zero,DipFrintermx2,dim)

if (iPL >= 3) then
  write(u6,*) 'trafo U^(t)DU, dipole mtx in exc. basis, X'
  do i=1,dim
    write(u6,'(100ES18.8)') (DipFrintermx2(i,j),j=1,dim)
  end do
end if

!=======================================================================
! y component
!=======================================================================
a = 0
b = 0
DipFry(:,:) = Zero
do i=1,nst1
  do k=1,nst2
    if ((i /= 1) .or. (k /= 1)) then
      if (EXCL) then
        if ((all(nestla /= i)) .or. (all(nestlb /= k))) cycle
      else
        if ((i <= valst) .and. (k <= valst)) cycle
        if ((i > valst) .and. (k > valst)) cycle
      end if
    end if
    a = a+1
    b = 0
    do j=1,nst1
      do l=1,nst2
        if ((j /= 1) .or. (l /= 1)) then
          if (EXCL) then
            if ((all(nestla /= j)) .or. (all(nestlb /= l))) cycle
          else
            if ((j <= valst) .and. (l <= valst)) cycle
            if ((j > valst) .and. (l > valst)) cycle
          end if
        end if
        b = b+1
        if (k == l) DipFry(a,b) = Dip1(i,j,2)
        if (i == j) DipFry(a,b) = Dip2(k,l,2)
      end do
    end do
  end do
end do

if (iPL >= 3) then
  write(u6,*) 'DipFry:'
  do i=1,dim
    write(u6,'(100ES18.8)') (DipFry(i,j),j=1,dim)
  end do
end if

! transform dipole matrix in dipole basis
call dgemm_('N','N',dim,dim,dim,One,DipFry,dim,Frenkelquad,dim,Zero,DipFrintermy,dim)
call dgemm_('T','N',dim,dim,dim,One,Frenkelquad,dim,DipFrintermy,dim,Zero,DipFrintermy2,dim)

if (iPL >= 3) then
  write(u6,*) 'trafo U^(t)DU, dipole mtx in exc. basis, Y'
  do i=1,dim
    write(u6,'(100ES18.8)') (DipFrintermy2(i,j),j=1,dim)
  end do
end if

!=======================================================================
! z component
!=======================================================================
a = 0
b = 0
DipFrz(:,:) = Zero
do i=1,nst1
  do k=1,nst2
    if ((i /= 1) .or. (k /= 1)) then
      if (excl) then
        if ((all(nestla /= i)) .or. (all(nestlb /= k))) cycle
      else
        if ((i <= valst) .and. (k <= valst)) cycle
        if ((i > valst) .and. (k > valst)) cycle
      end if
    end if
    a = a+1
    b = 0
    do j=1,nst1
      do l=1,nst2
        if ((j /= 1) .or. (l /= 1)) then
          if (excl) then
            if ((all(nestla /= j)) .or. (all(nestlb /= l))) cycle
          else
            if ((j <= valst) .and. (l <= valst)) cycle
            if ((j > valst) .and. (l > valst)) cycle
          end if
        end if
        b = b+1
        if (k == l) then
          if ((k > 1) .and. (l > 1)) cycle
          DipFrz(a,b) = Dip1(i,j,3)
        end if
        if (i == j) DipFrz(a,b) = Dip2(k,l,3)
      end do
    end do
  end do
end do

if (iPL >= 3) then
  write(u6,*) 'DipFrz:'
  do i=1,dim
    write(u6,'(100ES18.8)') (DipFrz(i,j),j=1,dim)
  end do
end if

! transform dipole matrix in dipole basis
call dgemm_('N','N',dim,dim,dim,One,DipFrz,dim,Frenkelquad,dim,Zero,DipFrintermz,dim)
call dgemm_('T','N',dim,dim,dim,One,Frenkelquad,dim,DipFrintermz,dim,Zero,DipFrintermz2,dim)

if (iPL >= 3) then
  write(u6,*) 'trafo U^(t)DU, dipole mtx in exc. basis, Z'
  do i=1,dim
    write(u6,'(100ES18.8)') (DipFrintermz2(i,j),j=1,dim)
  end do
end if

!=======================================================================
! calc and print spectrum
!=======================================================================
run = 0
write(u6,*) 'Excitonic absorption spectrum'
write(u6,3) 'from','to','excitation energy [eV]','Dx','Dy','Dz','osc.str.','dipnorm'
do i=1,dim
  do j=i+1,dim
    run = run+1
    EDIFF(run) = EigEn(j)-EigEn(i)
    dipnorm = DipFrintermx2(i,j)*DipFrintermx2(i,j)+DipFrintermy2(i,j)*DipFrintermy2(i,j)+DipFrintermz2(i,j)*DipFrintermz2(i,j)
    OSCSTR(run) = (Two/Three)*EDIFF(run)*dipnorm
    OSCSTR(run) = OSCSTR(run)/auToEV
    write(u6,2) i,j,EDIFF(run),DipFrintermx2(i,j),DipFrintermy2(i,j),DipFrintermz2(i,j),OSCSTR(run),dipnorm
  end do
end do

call Add_Info('FRENKEL_OSCSTR'//trim(tag),OSCSTR,nTri_Elem(dim-1),6)

if (iPL >= 3) then
  run = 0
  write(u6,*) 'Excitonic absorption spectrum'
  write(u6,3) 'from','to','excitation energy [Ha]','Dx','Dy','Dz','osc.str.','dipnorm'
  do i=1,dim
    do j=i+1,dim
      run = run+1
      EDIFF(run) = (EigEn(j)-EigEn(i))/auToEV
      dipnorm = DipFrintermx2(i,j)*DipFrintermx2(i,j)+DipFrintermy2(i,j)*DipFrintermy2(i,j)+DipFrintermz2(i,j)*DipFrintermz2(i,j)
      OSCSTR(run) = (Two/Three)*EDIFF(run)*dipnorm
      write(u6,2) i,j,EDIFF(run),DipFrintermx2(i,j),DipFrintermy2(i,j),DipFrintermz2(i,j),OSCSTR(run)
    end do
  end do
end if

! the global MO quantities of prep_sapt are deallocated in exccoupl

call mma_deallocate(Dip1)
call mma_deallocate(Dip2)
call mma_deallocate(EigEn)
call mma_deallocate(EigEnHa)
call mma_deallocate(EDIFF)
call mma_deallocate(OSCSTR)
call mma_deallocate(Frenkelsq)
call mma_deallocate(Frenkelquad)
call mma_deallocate(Rassi1)
call mma_deallocate(Rassi2)
call mma_deallocate(DipFrx)
call mma_deallocate(DipFry)
call mma_deallocate(DipFrz)
call mma_deallocate(DipFrintermx)
call mma_deallocate(DipFrintermx2)
call mma_deallocate(DipFrintermy)
call mma_deallocate(DipFrintermy2)
call mma_deallocate(DipFrintermz)
call mma_deallocate(DipFrintermz2)
call mma_deallocate(ovlp_mtx)
call mma_deallocate(Pdiag)
call mma_deallocate(eigval)
call mma_deallocate(work1)
call mma_deallocate(H0_mtx)

contains

subroutine Get_Dip(iMon,nSt,Dip)
! transition dipole matrix of monomer iMon (item ExcDip of the monomer file)

  integer(kind=iwp), intent(in) :: iMon, nSt
  real(kind=wp), intent(out) :: Dip(nSt,nSt,3)
  integer(kind=iwp) :: ii, jj

  if (Exc_Len(iMon,ExcDip,0,0) /= 3*nSt**2) then
    write(u6,*) ' frenkelexc: the dipole matrix of monomer',iMon,' is missing (MLTPL 1 not available in RASSI).'
    call Abend()
  end if
  call Exc_GetR(iMon,ExcDip,0,0,Dip,3*nSt**2)
  do ii=1,nSt
    Dip(ii,ii,:) = Zero
    do jj=ii+1,nSt
      Dip(ii,jj,:) = Dip(jj,ii,:)
    end do
  end do

end subroutine Get_Dip

end subroutine frenkelexc
