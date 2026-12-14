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
! Copyright (C) 2024-2026, Andy Kaiser                                 *
!***********************************************************************

subroutine CALC_SAPT(in,jn,kn,ln,eeCoupl,eAnucB,eBnucA,AB_nuc,VNN_AB,sapt_tot,siteovlp,exCoupl,Kexch,swapAn,swapBn)
! SAPT/exchange couplings without symmetry: reads the dimensions of A and B
! (item ExcShell of the monomer files), sets the identity index maps and calls
! the common core.

use Exc_IO, only: Exc_GetR, ExcShell
use RASSI_aux, only: IPGLOB
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: in, jn, kn, ln, swapAn, swapBn
real(kind=wp), intent(in) :: eeCoupl, eAnucB, eBnucA, AB_nuc, VNN_AB
real(kind=wp), intent(out) :: sapt_tot, siteovlp
real(kind=wp), intent(inout) :: exCoupl
real(kind=wp), intent(out) :: Kexch
integer(kind=iwp) :: dima, dimb, i, iType, jType, nAshA, nAshB, nIshA, nIshB
character(len=48) :: STLNE1, STLNE2
real(kind=wp), allocatable :: shellA(:), shellB(:)
integer(kind=iwp), allocatable :: mapA(:), mapB(:), srtAcA(:), srtAcB(:), srtInA(:), srtInB(:)

write(STLNE1,'(A6)') 'RASSI:'
write(STLNE2,'(A33,I5,A5,I5)') 'Calculating SAPT for states ',jn,' and ',in
call StatusLine(STLNE1,STLNE2)

! A is always monomer file 1, B always 2
iType = 1
jType = 2

! number of inactive and active orbitals of A and B
call mma_allocate(shellA,2)
call Exc_GetR(iType,ExcShell,0,0,shellA,2)
call mma_allocate(shellB,2)
call Exc_GetR(jType,ExcShell,0,0,shellB,2)
nIshA = int(shellA(1),kind=iwp)
nAshA = int(shellA(2),kind=iwp)
nIshB = int(shellB(1),kind=iwp)
nAshB = int(shellB(2),kind=iwp)

dima = nIshA+nAshA
dimb = nIshB+nAshB
if (IPGLOB >= 3) then
  write(u6,*) 'dimA',dima
  write(u6,*) 'dimB',dimb
end if

! identity maps: occupied orbital p of A (B) is MO p, inactive first, then active
call mma_allocate(mapA,dima,Label='mapA')
call mma_allocate(mapB,dimb,Label='mapB')
call mma_allocate(srtInA,nIshA,Label='srtInA')
call mma_allocate(srtAcA,nAshA,Label='srtAcA')
call mma_allocate(srtInB,nIshB,Label='srtInB')
call mma_allocate(srtAcB,nAshB,Label='srtAcB')
do i=1,dima
  mapA(i) = i
end do
do i=1,dimb
  mapB(i) = i
end do
do i=1,nIshA
  srtInA(i) = i
end do
do i=1,nAshA
  srtAcA(i) = nIshA+i
end do
do i=1,nIshB
  srtInB(i) = i
end do
do i=1,nAshB
  srtAcB(i) = nIshB+i
end do

call calc_sapt_core(in,jn,kn,ln,eeCoupl,eAnucB,eBnucA,AB_nuc,VNN_AB,sapt_tot,siteovlp,exCoupl,Kexch,swapAn,swapBn,iType,jType, &
                    nIshA,nAshA,nIshB,nAshB,dima,dimb,mapA,mapB,srtInA,srtAcA,srtInB,srtAcB,'C1')

call mma_deallocate(mapA)
call mma_deallocate(mapB)
call mma_deallocate(srtInA)
call mma_deallocate(srtAcA)
call mma_deallocate(srtInB)
call mma_deallocate(srtAcB)
call mma_deallocate(shellA)
call mma_deallocate(shellB)

end subroutine CALC_SAPT

!***********************************************************************

subroutine CALC_SAPT_CORE(in,jn,kn,ln,eeCoupl,eAnucB,eBnucA,AB_nuc,VNN_AB,sapt_tot,siteovlp,exCoupl,Kexch,swapAn,swapBn, &
                          iTypA,iTypB,nIshA,nAshA,nIshB,nAshB,nFullA,nFullB,mapA,mapB,srtInA,srtAcA,srtInB,srtAcB,ltag)
! Common core of calc_sapt (no symmetry) and calc_sapt_symm (desymmetrised
! monomers): all HP and PH terms in the compressed occupied (inactive+active)
! orbital space of A (dimension nIshA+nAshA) and B.
!   mapA(p)          : MO index (1..nFullA) of the occupied orbital p of A
!   srtInA, srtAcA   : position of the inactive/active orbitals in 1..dimA
!   iTypA, iTypB     : monomer files of A and B (TDMs ExcM/ExcG)
! without symmetry the maps are the identity and nFull = dim.
! If the states of a monomer come from several JobIphs (item ExcTra), all quantities
! are in the common orbitals of this monomer instead (see Exc_Orb): dima (dimb) is
! their number, and they are the first MOs.
!   Kexch            : exchange K = HP + PH = 2*HP, HP = -1/2 sum rhoA*rhoB*(AB|BA) (keyword KCOUL)
! With KCOUL but without P1EX only K is computed, all other terms are skipped.

use Exc_IO, only: Exc_GetR, Exc_Len, ExcG, ExcM, ExcTra
use frenkel_global_vars, only: CHOAA, CHOAB, CHOBA, CHOBB, DevCoul, doK, E1_AB, E2_BA, Epot1_MO, Epot2_MO, free_sapt_integrals, &
                               Kint_AABA, Kint_AAAB, Kint_AABB, Kint_ABBA, Kint_ABBB, Kint_BABB, nbas_totA, nVec, p1ex, SMO
use BLAS_wrappers, only: ddot_, dgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use RASSI_aux, only: IPGLOB
use Constants, only: Zero, One, Two, Four, Half, auToEV
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: in, jn, kn, ln, swapAn, swapBn, iTypA, iTypB, nIshA, nAshA, nIshB, nAshB, nFullA, nFullB
integer(kind=iwp), intent(in) :: mapA(nIshA+nAshA), mapB(nIshB+nAshB), srtInA(nIshA), srtAcA(nAshA), srtInB(nIshB), &
                                 srtAcB(nAshB)
real(kind=wp), intent(in) :: eeCoupl, eAnucB, eBnucA, AB_nuc, VNN_AB
real(kind=wp), intent(out) :: sapt_tot, siteovlp
real(kind=wp), intent(inout) :: exCoupl
real(kind=wp), intent(out) :: Kexch
character(len=*), intent(in) :: ltag
integer(kind=iwp) :: dima, dimb, icount, ii, iin, ij, ik, ika, il, ila, im, ip, iq, ir, is, nTraA, nTraB
logical(kind=iwp) :: Konly
! MO index of the orbitals 1..dima and 1..dimb
integer(kind=iwp), allocatable :: moA(:), moB(:)
! overlap terms S2 and S4 (see s4.F90)
real(kind=wp) :: S4val, Ssum
real(kind=wp) :: fft_sum, fftL_sum, frst, frst_we, frthA_sum, frthAL_sum, frthI_sum, frthIL_sum, ovlp, scnd1, scnd1L, &
                 scnd2A, scnd2AL, scnd2B, scnd2BL, thrdB_sum, thrdBL_sum, thrdI_sum, thrdIL_sum, total
real(kind=wp), allocatable :: f(:,:,:,:), fg(:,:), frst1(:,:), frst1_ar(:), frst2_ar(:), frst3_ar(:), g(:,:,:,:), gamma1a(:,:), &
                              gamma1b(:,:), gamma2a(:,:,:,:), gamma2b(:,:,:,:)
! SMO, E1_AB, E2_BA, Epot1_MO, Epot2_MO restricted to the occupied orbitals
real(kind=wp), allocatable :: E1c(:,:), E2c(:,:), Ep1c(:,:), Ep2c(:,:), SMOc(:,:)

dima = nIshA+nAshA
dimb = nIshB+nAshB
! several JobIphs: number of common orbitals (ExcTra: two matrices, common x occupied orbitals)
nTraA = Exc_Len(iTypA,ExcTra,in,jn)
nTraB = Exc_Len(iTypB,ExcTra,kn,ln)
if (nTraA > 0) dima = nTraA/(2*(nIshA+nAshA))
if (nTraB > 0) dimb = nTraB/(2*(nIshB+nAshB))
call mma_allocate(moA,dima,Label='moA')
call mma_allocate(moB,dimb,Label='moB')
if (nTraA > 0) then
  moA(:) = [(ip,ip=1,dima)]
else
  moA(:) = mapA(:)
end if
if (nTraB > 0) then
  moB(:) = [(ip,ip=1,dimb)]
else
  moB(:) = mapB(:)
end if
! only the exchange K is needed (KCOUL without P1EX)
Konly = doK .and. (.not. p1ex)

! read the spin-summed 1-TDMs (files M) and 2-TDMs (files G) of A and B
! and fill gamma1 and gamma2 (same index order as the Cholesky integrals)
call mma_allocate(gamma1a,dima,dima,Label='gamma1a')
call mma_allocate(gamma2a,dima,dima,dima,dima,Label='gamma2a')
call mma_allocate(gamma1b,dimb,dimb,Label='gamma1b')
call mma_allocate(gamma2b,dimb,dimb,dimb,dimb,Label='gamma2b')
if (nTraA > 0) then
  call fill_density_tra(iTypA,in,jn,nIshA,nAshA,nIshA+nAshA,nFullA,mapA,srtInA,srtAcA,dima,gamma1a,gamma2a)
else
  call fill_density(iTypA,in,jn,nIshA,nAshA,dima,nFullA,mapA,srtInA,srtAcA,gamma1a,gamma2a)
end if
if (nTraB > 0) then
  call fill_density_tra(iTypB,kn,ln,nIshB,nAshB,nIshB+nAshB,nFullB,mapB,srtInB,srtAcB,dimb,gamma1b,gamma2b)
else
  call fill_density(iTypB,kn,ln,nIshB,nAshB,dimb,nFullB,mapB,srtInB,srtAcB,gamma1b,gamma2b)
end if

! transpose the densities of swapped state pairs
if (swapAn == 1) then
  gamma1a(:,:) = transpose(gamma1a)
  gamma2a(:,:,:,:) = reshape(gamma2a,shape=[dima,dima,dima,dima],order=[4,3,2,1])
end if

if (swapBn == 1) then
  gamma1b(:,:) = transpose(gamma1b)
  gamma2b(:,:,:,:) = reshape(gamma2b,shape=[dimb,dimb,dimb,dimb],order=[4,3,2,1])
end if

! check of these densities and orbitals
DevCoul = max(DevCoul,abs(coulomb_mo()-eeCoupl))

! overlap and one-electron potentials restricted to the occupied orbitals of A and B
call mma_allocate(SMOc,dimb,dima,Label='SMOc')
call mma_allocate(E1c,dima,dimb,Label='E1c')
call mma_allocate(E2c,dimb,dima,Label='E2c')
call mma_allocate(Ep1c,dima,dima,Label='Ep1c')
call mma_allocate(Ep2c,dimb,dimb,Label='Ep2c')
do ip=1,dima
  do iq=1,dimb
    SMOc(iq,ip) = SMO(moB(iq),moA(ip))
    E1c(ip,iq) = E1_AB(moA(ip),moB(iq))
    E2c(iq,ip) = E2_BA(moB(iq),moA(ip))
  end do
  do iq=1,dima
    Ep1c(iq,ip) = Epot1_MO(moA(iq),moA(ip))
  end do
end do
do ip=1,dimb
  do iq=1,dimb
    Ep2c(iq,ip) = Epot2_MO(moB(iq),moB(ip))
  end do
end do

! state-independent 2e integral blocks: built once, reused for all state pairs
if (allocated(Kint_ABBA)) then
  if ((size(Kint_ABBA,1) /= dima) .or. (size(Kint_ABBA,2) /= dimb)) call free_sapt_integrals()
end if
if (.not. allocated(Kint_ABBA)) call build_integrals()

!=======================================================================
! exchange term rhoA*rhoB*(AB|BA), HP part
!=======================================================================

scnd1 = Zero
do ip=1,dima    ! A
  do is=1,dimb    ! B
    do iq=1,dimb    ! B
      do ir=1,dima    ! A
        scnd1 = scnd1+((Half*gamma1a(ip,ir))*(Half*gamma1b(iq,is))*Kint_ABBA(ip,is,iq,ir))
      end do
    end do
  end do
end do
scnd1 = -Two*scnd1
exCoupl = scnd1
! exchange K for KCOUL (ordinary eigenvalue problem in exccoupl/frenkelexc):
! K = HP + PH; the PH sum below is the HP sum with renamed indices, so
! K = 2*HP (with P1EX, K is set to exCoupl = scnd1+scnd1L below)
Kexch = Two*scnd1
if (doK) call prt_ev('HP exchange:',scnd1)
if (doK) call prt_ev('K (HP+PH exchange, KCOUL):',Kexch)
if (Konly) then
  ! KCOUL without P1EX: all overlap terms are skipped
  sapt_tot = Zero
  if ((in == jn) .and. (kn == ln)) then
    siteovlp = One
  else
    siteovlp = Zero
  end if
  if (IPGLOB >= 3) write(u6,'(1X,3A,I0,A,I0)') 'calc_sapt_core [2026-11-24, ',trim(ltag),', K only]: dimA = ',dima,', dimB = ',dimb
  call mma_deallocate(gamma1a)
  call mma_deallocate(gamma2a)
  call mma_deallocate(gamma1b)
  call mma_deallocate(gamma2b)
  call mma_deallocate(SMOc)
  call mma_deallocate(E1c)
  call mma_deallocate(E2c)
  call mma_deallocate(Ep1c)
  call mma_deallocate(Ep2c)
  call mma_deallocate(moA)
  call mma_deallocate(moB)
  return
end if

!=======================================================================
! exchange term, PH part
!=======================================================================
scnd1L = Zero
do ik=1,dima    ! A
  do ir=1,dima    ! A
    do il=1,dimb    ! B
      do is=1,dimb    ! B
        scnd1L = scnd1L+((Half*gamma1a(ik,ir))*(Half*gamma1b(il,is))*Kint_ABBA(ik,is,il,ir))
      end do
    end do
  end do
end do
scnd1L = -Two*scnd1L
exCoupl = scnd1+scnd1L
Kexch = exCoupl

!=======================================================================
! overlap term Sab*Sba*rhoA*rhoB
!=======================================================================
call mma_allocate(frst1_ar,dima*dimb)

frst1_ar(:) = Zero
! sum (Half*gamma1a(ip,ir))*(Half*gamma1b(iq,is))*S(is,ip)*S(iq,ir)
icount = 1
do ip=1,dima    ! A
  do iq=1,dimb    ! B
    do ir=1,dima    ! A
      frst1_ar(icount) = frst1_ar(icount)+(Half*gamma1a(ip,ir))*SMOc(iq,ir)
    end do
    icount = icount+1
  end do
end do

call mma_allocate(frst2_ar,dima*dimb)
frst2_ar(:) = Zero
icount = 1
do ip=1,dima    ! A
  do iq=1,dimb    ! B
    do is=1,dimb    ! B
      frst2_ar(icount) = frst2_ar(icount)+(Half*gamma1b(iq,is))*SMOc(is,ip)
    end do
    icount = icount+1
  end do
end do

frst = ddot_(dima*dimb,frst1_ar,1,frst2_ar,1)

ovlp = Two*frst
! for comparison (printed only): sums of the overlap matrix and the fourth-order
! overlap term S4 (spin-summed, see s4.F90)
if (IPGLOB >= 3) then
  call S4(dima,dimb,gamma2a,gamma2b,SMOc,S4val)
  Ssum = sum(SMOc(:,:))
  write(u6,*) 'S2 only',(Two*Ssum)**2
  write(u6,*) 'S4 only',(Two*Ssum)**4
  write(u6,*) 'S2',ovlp
  write(u6,*) 'S4',S4val
end if
! with the electrostatic interaction (SAPT)
frst = ovlp*(eeCoupl+eAnucB+eBnucA+AB_nuc-VNN_AB)
! without it (used here)
frst_we = ovlp*(-VNN_AB)

call mma_deallocate(frst1_ar)
call mma_deallocate(frst2_ar)

!=======================================================================
! -Sab*rhoA*Vba*rhoB, HP part
!=======================================================================

call mma_allocate(frst1_ar,dima*dimb)
frst1_ar(:) = Zero
icount = 1
do ik=1,dima    ! A
  do ii=1,dimb    ! B
    do il=1,dima    ! A
      frst1_ar(icount) = frst1_ar(icount)+(Half*gamma1a(ik,il))*E2c(ii,il)
    end do
    icount = icount+1
  end do
end do

call mma_allocate(frst2_ar,dima*dimb)
frst2_ar(:) = Zero
icount = 1
do ik=1,dima    ! A
  do ii=1,dimb    ! B
    do iin=1,dimb    ! B
      frst2_ar(icount) = frst2_ar(icount)+(Half*gamma1b(ii,iin))*SMOc(iin,ik)
    end do
    icount = icount+1
  end do
end do

scnd2A = ddot_(dima*dimb,frst1_ar,1,frst2_ar,1)

scnd2A = -Two*scnd2A
call mma_deallocate(frst1_ar)
call mma_deallocate(frst2_ar)

!=======================================================================
! -Sab*rhoA*Vba*rhoB, PH part
!=======================================================================
call mma_allocate(frst1_ar,dima*dimb)
frst1_ar(:) = Zero
icount = 1
do ik=1,dima    ! A
  do il=1,dimb    ! B
    do iq=1,dimb    ! B
      frst1_ar(icount) = frst1_ar(icount)+(Half*gamma1b(il,iq))*E2c(iq,ik)
    end do
    icount = icount+1
  end do
end do

call mma_allocate(frst2_ar,dima*dimb)
frst2_ar(:) = Zero
icount = 1
do ik=1,dima    ! A
  do il=1,dimb    ! B
    do iin=1,dima    ! A
      frst2_ar(icount) = frst2_ar(icount)+(Half*gamma1a(ik,iin))*SMOc(il,iin)
    end do
    icount = icount+1
  end do
end do

scnd2AL = ddot_(dima*dimb,frst1_ar,1,frst2_ar,1)

scnd2AL = -Two*scnd2AL
call mma_deallocate(frst1_ar)
call mma_deallocate(frst2_ar)

!=======================================================================
! -Sba*rhoB*Vab*rhoA, HP part
!=======================================================================

call mma_allocate(frst1_ar,dima*dimb)
frst1_ar(:) = Zero
icount = 1
do ii=1,dima    ! A
  do im=1,dimb    ! B
    do il=1,dima    ! A
      frst1_ar(icount) = frst1_ar(icount)+(Half*gamma1a(ii,il))*SMOc(im,il)
    end do
    icount = icount+1
  end do
end do

call mma_allocate(frst2_ar,dima*dimb)
frst2_ar(:) = Zero
icount = 1
do ii=1,dima    ! A
  do im=1,dimb    ! B
    do iin=1,dimb    ! B
      frst2_ar(icount) = frst2_ar(icount)+(Half*gamma1b(im,iin))*E1c(ii,iin)
    end do
    icount = icount+1
  end do
end do

scnd2B = ddot_(dima*dimb,frst1_ar,1,frst2_ar,1)

scnd2B = -Two*scnd2B
call mma_deallocate(frst1_ar)
call mma_deallocate(frst2_ar)

!=======================================================================
! -Sba*rhoB*Vab*rhoA, PH part
!=======================================================================
call mma_allocate(frst1_ar,dima*dimb)
frst1_ar(:) = Zero
icount = 1
do ik=1,dima    ! A
  do il=1,dimb    ! B
    do iq=1,dima    ! A
      frst1_ar(icount) = frst1_ar(icount)+(Half*gamma1a(ik,iq))*E1c(iq,il)
    end do
    icount = icount+1
  end do
end do

call mma_allocate(frst2_ar,dima*dimb)
frst2_ar(:) = Zero
icount = 1
do ik=1,dima    ! A
  do il=1,dimb    ! B
    do im=1,dimb    ! B
      frst2_ar(icount) = frst2_ar(icount)+(Half*gamma1b(il,im))*SMOc(im,ik)
    end do
    icount = icount+1
  end do
end do

scnd2BL = ddot_(dima*dimb,frst1_ar,1,frst2_ar,1)

scnd2BL = -Two*scnd2BL
call mma_deallocate(frst1_ar)
call mma_deallocate(frst2_ar)

!=======================================================================
! Sab*Sba*Vb*rhoB*gammaA, HP part
!=======================================================================

call mma_allocate(frst1,dima,dima)
frst1(:,:) = Zero

do il=1,dima    ! A
  do ik=1,dima    ! A
    do ii=1,dima    ! A
      do ij=1,dima    ! A
        frst1(il,ik) = frst1(il,ik)+gamma2a(il,ik,ii,ij)*Ep1c(ii,ij)
      end do
    end do
  end do
end do

call mma_allocate(frst2_ar,dimb*dima)
frst2_ar(:) = Zero
icount = 1
do im=1,dimb    ! B
  do ik=1,dima    ! A
    do il=1,dima    ! A
      frst2_ar(icount) = frst2_ar(icount)+frst1(il,ik)*SMOc(im,il)
    end do
    icount = icount+1
  end do
end do

call mma_allocate(frst3_ar,dimb*dima)
frst3_ar(:) = Zero
icount = 1
do im=1,dimb    ! B
  do ik=1,dima    ! A
    do iin=1,dimb    ! B
      frst3_ar(icount) = frst3_ar(icount)+gamma1b(im,iin)*SMOc(iin,ik)
    end do
    icount = icount+1
  end do
end do

thrdB_sum = ddot_(dima*dimb,frst2_ar,1,frst3_ar,1)

thrdB_sum = -Half*thrdB_sum
call mma_deallocate(frst1)
call mma_deallocate(frst2_ar)
call mma_deallocate(frst3_ar)

!=======================================================================
! Sab*Sba*Vb*rhoB*gammaA, PH part
!=======================================================================

call mma_allocate(frst1,dima,dima)
frst1(:,:) = Zero

do iin=1,dima    ! A
  do ik=1,dima    ! A
    do iq=1,dima    ! A
      do ip=1,dima    ! A
        frst1(iin,ik) = frst1(iin,ik)+gamma2a(iq,ip,iin,ik)*Ep1c(ip,iq)
      end do
    end do
  end do
end do

call mma_allocate(frst2_ar,dimb*dima)
frst2_ar(:) = Zero
icount = 1
do il=1,dimb    ! B
  do ik=1,dima    ! A
    do iin=1,dima    ! A
      frst2_ar(icount) = frst2_ar(icount)+frst1(iin,ik)*SMOc(il,iin)
    end do
    icount = icount+1
  end do
end do

call mma_allocate(frst3_ar,dimb*dima)
frst3_ar(:) = Zero
icount = 1
do il=1,dimb    ! B
  do ik=1,dima    ! A
    do im=1,dimb    ! B
      frst3_ar(icount) = frst3_ar(icount)+gamma1b(il,im)*SMOc(im,ik)
    end do
    icount = icount+1
  end do
end do

thrdBL_sum = ddot_(dima*dimb,frst2_ar,1,frst3_ar,1)

thrdBL_sum = -Half*thrdBL_sum
call mma_deallocate(frst1)
call mma_deallocate(frst2_ar)
call mma_deallocate(frst3_ar)

!=======================================================================
! Sab*(AA|BA)*rhoB*gammaA, HP part
!=======================================================================

call mma_allocate(frst1_ar,dimb*dima)
frst1_ar(:) = Zero
icount = 1
do ii=1,dimb    ! B
  do ika=1,dima    ! A
    do iin=1,dimb    ! B
      frst1_ar(icount) = frst1_ar(icount)+gamma1b(ii,iin)*SMOc(iin,ika)
    end do
    icount = icount+1
  end do
end do

call mma_allocate(frst2_ar,dimb*dima)
frst2_ar(:) = Zero
icount = 1
do ii=1,dimb    ! B
  do ika=1,dima    ! A
    do ik=1,dima    ! A
      do il=1,dima    ! A
        do ila=1,dima    ! A
          frst2_ar(icount) = frst2_ar(icount)+gamma2a(ila,ika,ik,il)*Kint_AABA(ik,il,ii,ila)
        end do
      end do
    end do
    icount = icount+1
  end do
end do

thrdI_sum = ddot_(dima*dimb,frst1_ar,1,frst2_ar,1)

thrdI_sum = -Half*thrdI_sum

call mma_deallocate(frst1_ar)
call mma_deallocate(frst2_ar)

!=======================================================================
! Sab*(AA|BA)*rhoB*gammaA, PH part
!=======================================================================

call mma_allocate(frst1_ar,dimb*dima)
frst1_ar(:) = Zero
icount = 1
do is=1,dimb    ! B
  do iin=1,dima    ! A
    do il=1,dimb    ! B
      frst1_ar(icount) = frst1_ar(icount)+gamma1b(il,is)*SMOc(il,iin)
    end do
    icount = icount+1
  end do
end do

call mma_allocate(frst2_ar,dimb*dima)
frst2_ar(:) = Zero
icount = 1
do is=1,dimb    ! B
  do iin=1,dima    ! A
    do ir=1,dima    ! A
      do ip=1,dima    ! A
        do ik=1,dima    ! A
          frst2_ar(icount) = frst2_ar(icount)+gamma2a(ir,ip,iin,ik)*Kint_AAAB(ip,ir,ik,is)
        end do
      end do
    end do
    icount = icount+1
  end do
end do

thrdIL_sum = ddot_(dima*dimb,frst1_ar,1,frst2_ar,1)
thrdIL_sum = -Half*thrdIL_sum

call mma_deallocate(frst1_ar)
call mma_deallocate(frst2_ar)

!=======================================================================
! Sab*Sba*Va*rhoA*gammaB, HP part
!=======================================================================

call mma_allocate(frst1,dimb,dimb)
frst1(:,:) = Zero

do iin=1,dimb    ! B
  do im=1,dimb    ! B
    do ii=1,dimb    ! B
      do ij=1,dimb    ! B
        frst1(iin,im) = frst1(iin,im)+gamma2b(iin,im,ii,ij)*Ep2c(ii,ij)
      end do
    end do
  end do
end do

call mma_allocate(frst2_ar,dimb*dima)
frst2_ar(:) = Zero
icount = 1
do iin=1,dimb    ! B
  do ila=1,dima    ! A
    do im=1,dimb    ! B
      frst2_ar(icount) = frst2_ar(icount)+frst1(iin,im)*SMOc(im,ila)
    end do
    icount = icount+1
  end do
end do

call mma_allocate(frst3_ar,dimb*dima)
frst3_ar(:) = Zero
icount = 1
do iin=1,dimb    ! B
  do ila=1,dima    ! A
    do ik=1,dima    ! A
      frst3_ar(icount) = frst3_ar(icount)+gamma1a(ik,ila)*SMOc(iin,ik)
    end do
    icount = icount+1
  end do
end do

frthA_sum = ddot_(dima*dimb,frst2_ar,1,frst3_ar,1)

frthA_sum = -Half*frthA_sum
call mma_deallocate(frst1)
call mma_deallocate(frst2_ar)
call mma_deallocate(frst3_ar)

!=======================================================================
! Sab*Sba*Va*rhoA*gammaB, PH part
!=======================================================================

call mma_allocate(frst1,dimb,dimb)
frst1(:,:) = Zero

do im=1,dimb    ! B
  do il=1,dimb    ! B
    do iq=1,dimb    ! B
      do ip=1,dimb    ! B
        frst1(im,il) = frst1(im,il)+gamma2b(iq,ip,im,il)*Ep2c(ip,iq)
      end do
    end do
  end do
end do

call mma_allocate(frst2_ar,dimb*dima)
frst2_ar(:) = Zero
icount = 1
do im=1,dimb    ! B
  do iin=1,dima    ! A
    do il=1,dimb    ! B
      frst2_ar(icount) = frst2_ar(icount)+frst1(im,il)*SMOc(il,iin)
    end do
    icount = icount+1
  end do
end do

call mma_allocate(frst3_ar,dimb*dima)
frst3_ar(:) = Zero
icount = 1
do im=1,dimb    ! B
  do iin=1,dima    ! A
    do ik=1,dima    ! A
      frst3_ar(icount) = frst3_ar(icount)+gamma1a(ik,iin)*SMOc(im,ik)
    end do
    icount = icount+1
  end do
end do

frthAL_sum = ddot_(dima*dimb,frst2_ar,1,frst3_ar,1)

frthAL_sum = -Half*frthAL_sum
call mma_deallocate(frst1)
call mma_deallocate(frst2_ar)
call mma_deallocate(frst3_ar)

!=======================================================================
! Sba*(AB|BB)*rhoA*gammaB, HP part
!=======================================================================

call mma_allocate(frst1_ar,dima*dimb)
frst1_ar(:) = Zero
icount = 1
do ik=1,dima    ! A
  do im=1,dimb    ! B
    do ila=1,dima    ! A
      frst1_ar(icount) = frst1_ar(icount)+gamma1a(ik,ila)*SMOc(im,ila)
    end do
    icount = icount+1
  end do
end do

call mma_allocate(frst2_ar,dima*dimb)
frst2_ar(:) = Zero
icount = 1
do ik=1,dima    ! A
  do im=1,dimb    ! B
    do iin=1,dimb    ! B
      do ii=1,dimb    ! B
        do ij=1,dimb    ! B
          frst2_ar(icount) = frst2_ar(icount)+gamma2b(iin,im,ii,ij)*Kint_ABBB(ik,iin,ii,ij)
        end do
      end do
    end do
    icount = icount+1
  end do
end do

frthI_sum = ddot_(dima*dimb,frst1_ar,1,frst2_ar,1)
frthI_sum = -Half*frthI_sum

call mma_deallocate(frst1_ar)
call mma_deallocate(frst2_ar)

!=======================================================================
! Sba*(AB|BB)*rhoA*gammaB, PH part
!=======================================================================

call mma_allocate(frst1_ar,dima*dimb)
frst1_ar(:) = Zero
icount = 1
do ir=1,dima    ! A
  do im=1,dimb    ! B
    do ik=1,dima    ! A
      frst1_ar(icount) = frst1_ar(icount)+gamma1a(ik,ir)*SMOc(im,ik)
    end do
    icount = icount+1
  end do
end do

call mma_allocate(frst2_ar,dima*dimb)
frst2_ar(:) = Zero
icount = 1
do ir=1,dima    ! A
  do im=1,dimb    ! B
    do is=1,dimb    ! B
      do iq=1,dimb    ! B
        do il=1,dimb    ! B
          frst2_ar(icount) = frst2_ar(icount)+gamma2b(is,iq,im,il)*Kint_BABB(il,ir,iq,is)
        end do
      end do
    end do
    icount = icount+1
  end do
end do

frthIL_sum = ddot_(dima*dimb,frst1_ar,1,frst2_ar,1)
frthIL_sum = -Half*frthIL_sum

call mma_deallocate(frst1_ar)
call mma_deallocate(frst2_ar)

!=======================================================================
! Sab*Sba*(AA|BB)*gammaA*gammaB, HP part
!=======================================================================

call mma_allocate(f,dima,dimb,dima,dima)
f(:,:,:,:) = Zero
do ila=1,dima    ! A
  do iin=1,dimb    ! B
    do ik=1,dima    ! A
      do il=1,dima    ! A
        do ika=1,dima    ! A
          f(ila,iin,ik,il) = f(ila,iin,ik,il)+gamma2a(ila,ika,ik,il)*SMOc(iin,ika)
        end do
      end do
    end do
  end do
end do

call mma_allocate(g,dima,dimb,dimb,dimb)
g(:,:,:,:) = Zero
do ila=1,dima    ! A
  do iin=1,dimb    ! B
    do ii=1,dimb    ! B
      do ij=1,dimb    ! B
        do im=1,dimb    ! B
          g(ila,iin,ii,ij) = g(ila,iin,ii,ij)+gamma2b(iin,im,ii,ij)*SMOc(im,ila)
        end do
      end do
    end do
  end do
end do

! fft = sum_{x,y,z} f(x,y)*g(x,z)*(AA|BB)(y,z) with x=(ila,iin), y=(ik,il), z=(ii,ij)
call mma_allocate(fg,dima*dima,dimb*dimb,Label='fg')
call dgemm_('T','N',dima*dima,dimb*dimb,dima*dimb,One,f,dima*dimb,g,dima*dimb,Zero,fg,dima*dima)
fft_sum = ddot_(dima*dima*dimb*dimb,fg,1,Kint_AABB,1)
call mma_deallocate(fg)

fft_sum = -Half*fft_sum

call mma_deallocate(f)
call mma_deallocate(g)

!=======================================================================
! Sab*Sba*(AA|BB)*gammaA*gammaB, PH part
!=======================================================================

call mma_allocate(f,dima,dima,dima,dimb)
f(:,:,:,:) = Zero
do ir=1,dima    ! A
  do ip=1,dima    ! A
    do iin=1,dima    ! A
      do im=1,dimb    ! B
        do ik=1,dima    ! A
          f(ir,ip,iin,im) = f(ir,ip,iin,im)+gamma2a(ir,ip,iin,ik)*SMOc(im,ik)
        end do
      end do
    end do
  end do
end do

call mma_allocate(g,dimb,dimb,dima,dimb)
g(:,:,:,:) = Zero
do is=1,dimb    ! B
  do iq=1,dimb    ! B
    do im=1,dimb    ! B
      do iin=1,dima    ! A
        do il=1,dimb    ! B
          g(is,iq,iin,im) = g(is,iq,iin,im)+gamma2b(is,iq,im,il)*SMOc(il,iin)
        end do
      end do
    end do
  end do
end do

! fftL = sum f(ir,ip,iin,im)*g(is,iq,iin,im)*(AA|BB)(ip,ir,iq,is)
! M((ir,ip),(is,iq)) = sum_{(iin,im)} f*g, then contract with the integrals
call mma_allocate(fg,dima*dima,dimb*dimb,Label='fg')
call dgemm_('N','T',dima*dima,dimb*dimb,dima*dimb,One,f,dima*dima,g,dimb*dimb,Zero,fg,dima*dima)
fftL_sum = Zero
do iq=1,dimb    ! B
  do is=1,dimb    ! B
    do ip=1,dima    ! A
      do ir=1,dima    ! A
        fftL_sum = fftL_sum+fg(ir+(ip-1)*dima,is+(iq-1)*dimb)*Kint_AABB(ip,ir,iq,is)
      end do
    end do
  end do
end do
call mma_deallocate(fg)

fftL_sum = -Half*fftL_sum

call mma_deallocate(f)
call mma_deallocate(g)

!=======================================================================
! sums of the terms
!=======================================================================
! SAPT expression, with the electrostatic interaction, HP part
total = frst+scnd2A+scnd2B+scnd1+thrdB_sum+thrdI_sum+frthA_sum+frthI_sum+fft_sum

call prt_ev('(-Vnn)*Sab*Sba*rhoA*rhoB',frst_we)
call prt_ev('(Elst - Vnn)*Sab*Sba*rhoA*rhoB',frst)
if (IPGLOB >= 3) write(u6,*) '--------------------------------'
call prt_ev('-Sab*rhoA*Vba*rhoB',scnd2A)
call prt_ev('PH -Sba*rhoA*Vab*rhoB',scnd2AL)
if (IPGLOB >= 3) write(u6,*) '--------------------------------'
call prt_ev('-Sba*rhoB*Vab*rhoA',scnd2B)
call prt_ev('PH -Sab*rhoB*Vba*rhoA',scnd2BL)
if (IPGLOB >= 3) write(u6,*) '--------------------------------'
call prt_ev('HP -1/2*rhoA*rhoB*integral(AB|BA)',scnd1)
call prt_ev('PH -1/2*rhoA*rhoB*integral(BA|AB)',scnd1L)
if (IPGLOB >= 3) write(u6,*) '--------------------------------'
call prt_ev('Sba*rhoB*Sab*Vab*gammaA',thrdB_sum)
call prt_ev('PH Sba*rhoB*Sab*Vab*gammaA',thrdBL_sum)
if (IPGLOB >= 3) write(u6,*) '--------------------------------'
call prt_ev('Sab*integral(AB|AA)+gammaA*rhoB',thrdI_sum)
call prt_ev('PH Sab*integral(AB|AA)+gammaA*rhoB',thrdIL_sum)
if (IPGLOB >= 3) write(u6,*) '--------------------------------'
call prt_ev('Sab*rhoA*Sba*Vba*gammaB',frthA_sum)
call prt_ev('PHSab*rhoA*Sba*Vba*gammaB',frthAL_sum)
if (IPGLOB >= 3) write(u6,*) '--------------------------------'
call prt_ev('Sba*integral(AB|BB)*rhoA*gammaB',frthI_sum)
call prt_ev('PH Sba*integral(AB|BB)*rhoA*gammaB',frthIL_sum)
if (IPGLOB >= 3) write(u6,*) '--------------------------------'
call prt_ev('-Sab*Sba*integral(AB|AB)*gammaA*gammaB',fft_sum)
call prt_ev('PH-Sab*Sba*integral(AB|AB)*gammaA*gammaB',fftL_sum)
if (IPGLOB >= 3) write(u6,*) '--------------------------------'

sapt_tot = total
call prt_ev('SAPT 1 (Eexch(S^2))',sapt_tot)

! without the electrostatic interaction, HP part
total = frst_we+scnd2A+scnd2B+scnd1+thrdB_sum+thrdI_sum+frthA_sum+frthI_sum+fft_sum

sapt_tot = total
call prt_ev('A*V (Eexch(S^2))',sapt_tot)

! without the electrostatic interaction, HP and PH part
total = Two*frst_we+scnd2A+scnd2AL+scnd2B+scnd2BL+scnd1+scnd1L+thrdB_sum+thrdBL_sum+thrdI_sum+thrdIL_sum+frthA_sum+frthAL_sum &
        +frthI_sum+frthIL_sum+fft_sum+fftL_sum
sapt_tot = total
call prt_ev('V*A+A*V (Eexch(S^2))',sapt_tot)

if ((in == jn) .and. (kn == ln)) then
  if (IPGLOB >= 3) write(u6,*) 'Site overlap HP',One-ovlp
else
  if (IPGLOB >= 3) write(u6,*) 'Site overlap HP',-ovlp
end if

! overlap from HP and PH
if ((in == jn) .and. (kn == ln)) then
  if (IPGLOB >= 3) write(u6,*) 'Site overlap HP+PH',One-Two*ovlp
  siteovlp = One-Two*ovlp
else
  if (IPGLOB >= 3) write(u6,*) 'Site overlap HP+PH',-Two*ovlp
  siteovlp = -Two*ovlp
end if

! version tag and dimensions (shows that the common core with cached integrals ran)
if (IPGLOB >= 3) write(u6,'(1X,3A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'calc_sapt_core [2026-11-23, ',trim(ltag),']: dimA = ',dima, &
  ' (nIsh = ',nIshA,', nAsh = ',nAshA,'), dimB = ',dimb,' (nIsh = ',nIshB,', nAsh = ',nAshB,')'

call mma_deallocate(gamma1a)
call mma_deallocate(gamma2a)
call mma_deallocate(gamma1b)
call mma_deallocate(gamma2b)
call mma_deallocate(SMOc)
call mma_deallocate(E1c)
call mma_deallocate(E2c)
call mma_deallocate(Ep1c)
call mma_deallocate(Ep2c)
call mma_deallocate(moA)
call mma_deallocate(moB)

contains

subroutine fill_density(iTypX,i1,i2,nIsh,nAsh,nDim,nFull,map,srtIn,srtAc,gamma1,gamma2)
  ! Reads the spin-summed 1-TDM (item ExcM, nFull x nFull MOs) and the active 2-TDM
  ! (item ExcG) of one monomer for the state pair (i1,i2) and fills gamma1 and gamma2
  ! in the compressed occupied space (nDim = nIsh+nAsh), including the inactive
  ! and inactive-active blocks. gamma2 is stored in the same index order as the
  ! Cholesky integrals (neither Dirac nor Mulliken notation).
  !   map(p)   : MO index of the occupied orbital p
  !   srtIn(i) : position of the i-th inactive orbital in 1..nDim
  !   srtAc(t) : position of the t-th active orbital in 1..nDim

  integer(kind=iwp), intent(in) :: iTypX, i1, i2, nIsh, nAsh, nDim, nFull, map(nDim), srtIn(nIsh), srtAc(nAsh)
  real(kind=wp), intent(out) :: gamma1(nDim,nDim), gamma2(nDim,nDim,nDim,nDim)
  integer(kind=iwp) :: iCnt, iCntr, j1, j2, j3, j4, jj, jjjj, nA, nB, nTDM1, nTDM2, x1, x2
  real(kind=wp) :: Ovl
  real(kind=wp), allocatable :: g1(:), g1f(:,:), g2(:)

  gamma1(:,:) = Zero
  gamma2(:,:,:,:) = Zero

  ! 1-TDM in the (desymmetrised) MO basis, the array is column major
  call mma_allocate(g1,nFull*nFull,Label='g1')
  call mma_allocate(g1f,nFull,nFull,Label='g1f')
  g1(:) = Zero
  call Exc_GetR(iTypX,ExcM,i1,i2,g1,nFull*nFull)
  iCnt = 0
  do x1=1,nFull
    do x2=1,nFull
      iCnt = iCnt+1
      g1f(x2,x1) = g1(iCnt)
    end do
  end do
  call mma_deallocate(g1)
  ! restrict to the occupied orbitals
  do x1=1,nDim
    do x2=1,nDim
      gamma1(x2,x1) = g1f(map(x2),map(x1))
    end do
  end do
  call mma_deallocate(g1f)

  ! active 2-TDM (lower triangle)
  nTDM1 = nAsh**2
  nTDM2 = nTDM1*(nTDM1+1)/2
  call mma_allocate(g2,nTDM2,Label='g2')
  g2(:) = Zero
  call Exc_GetR(iTypX,ExcG,i1,i2,g2,nTDM2)
  ! multiply the diagonal by 2, it is halved in mktdm2
  jjjj = 0
  do jj=1,nAsh**2
    jjjj = jjjj+jj
    g2(jjjj) = Two*g2(jjjj)
  end do

  ! sort gamma2 and fill the active block
  ! the symmetry of operators/indices compared to SR version:
  ! SR=ijkl -> ljki -> ljik=summed/symmetrized
  ! so first swap index 4&1 then swap 3&4 of the result
  iCntr = 1
  nB = 0
  do j1=1,nAsh
    do j2=1,nAsh
      nB = nB+1
      nA = 0
      do j3=1,nAsh
        do j4=1,nAsh
          nA = nA+1
          if (nA <= nB) then
            ! fill in same order as the integrals (it is not Dirac and not Mulliken notation!)
            gamma2(srtAc(j1),srtAc(j2),srtAc(j3),srtAc(j4)) = g2(iCntr)
            gamma2(srtAc(j3),srtAc(j4),srtAc(j1),srtAc(j2)) = g2(iCntr)
            iCntr = iCntr+1
          end if
        end do
      end do
    end do
  end do
  call mma_deallocate(g2)

  ! inactive block, cholint notation: multiplied by the overlap of the two states, which
  ! is one for diagonal state pairs. Different states of the same JobIph are orthogonal,
  ! states of different JobIphs in general not (1-TDM of the inactive orbitals = 2*overlap)
  Ovl = Zero
  if (i1 == i2) then
    Ovl = One
  else if (nIsh > 0) then
    if (Exc_Len(iTypX,ExcTra,i1,i2) > 0) Ovl = Half*gamma1(srtIn(1),srtIn(1))
  end if
  if (Ovl /= Zero) then
    do j1=1,nIsh
      do j2=1,nIsh
        if (j1 == j2) then
          gamma2(srtIn(j1),srtIn(j2),srtIn(j2),srtIn(j1)) = Two*Ovl
        else
          gamma2(srtIn(j1),srtIn(j1),srtIn(j2),srtIn(j2)) = Four*Ovl
          gamma2(srtIn(j1),srtIn(j2),srtIn(j2),srtIn(j1)) = -Two*Ovl
        end if
      end do
    end do
  end if

  ! inactive-active block, needs the 1-TDM in MO basis, same order as chol ints
  do j1=1,nIsh
    do j2=1,nAsh
      do j3=1,nAsh
        x1 = srtAc(j2)
        x2 = srtAc(j3)
        jj = srtIn(j1)
        gamma2(x1,x2,jj,jj) = Two*gamma1(x2,x1)
        gamma2(x1,jj,jj,x2) = -gamma1(x2,x1)
        gamma2(jj,jj,x1,x2) = Two*gamma1(x2,x1)
        gamma2(jj,x2,x1,jj) = -gamma1(x2,x1)
      end do
    end do
  end do

end subroutine fill_density

subroutine fill_density_tra(iTypX,i1,i2,nIsh,nAsh,nOcc,nFull,map,srtIn,srtAc,nDim,gamma1,gamma2)
  ! As fill_density for a monomer with several JobIphs: gamma1 and gamma2 in the nDim
  ! common orbitals of the monomer. The TDMs of the state pair (i1,i2) refer to the
  ! occupied orbitals of these two states, U1 and U2 (item ExcTra) are these orbitals
  ! in the common orbitals.

  integer(kind=iwp), intent(in) :: iTypX, i1, i2, nIsh, nAsh, nOcc, nFull, map(nOcc), srtIn(nIsh), srtAc(nAsh), nDim
  real(kind=wp), intent(out) :: gamma1(nDim,nDim), gamma2(nDim,nDim,nDim,nDim)
  real(kind=wp), allocatable :: g1(:,:), g2(:,:,:,:), T1(:,:), T2(:,:), T3(:,:), U(:,:,:)

  call mma_allocate(g1,nOcc,nOcc,Label='g1')
  call mma_allocate(g2,nOcc,nOcc,nOcc,nOcc,Label='g2')
  call fill_density(iTypX,i1,i2,nIsh,nAsh,nOcc,nFull,map,srtIn,srtAc,g1,g2)
  call mma_allocate(U,nDim,nOcc,2,Label='U')
  call Exc_GetR(iTypX,ExcTra,i1,i2,U,size(U))

  ! first index of gamma1: state i1, second index: state i2
  call mma_allocate(T1,nDim,nOcc,Label='T1')
  call dgemm_('N','N',nDim,nOcc,nOcc,One,U(:,:,1),nDim,g1,nOcc,Zero,T1,nDim)
  call dgemm_('N','T',nDim,nDim,nOcc,One,T1,nDim,U(:,:,2),nDim,Zero,gamma1,nDim)
  call mma_deallocate(T1)
  call mma_deallocate(g1)

  ! indices 1 and 3 of gamma2: state i2, indices 2 and 4: state i1. In each step the
  ! first index is transformed and becomes the last one
  call mma_allocate(T1,nOcc**3,nDim,Label='T1')
  call dgemm_('T','T',nOcc**3,nDim,nOcc,One,g2,nOcc,U(:,:,2),nDim,Zero,T1,nOcc**3)
  call mma_deallocate(g2)
  call mma_allocate(T2,nOcc**2*nDim,nDim,Label='T2')
  call dgemm_('T','T',nOcc**2*nDim,nDim,nOcc,One,T1,nOcc,U(:,:,1),nDim,Zero,T2,nOcc**2*nDim)
  call mma_deallocate(T1)
  call mma_allocate(T3,nOcc*nDim**2,nDim,Label='T3')
  call dgemm_('T','T',nOcc*nDim**2,nDim,nOcc,One,T2,nOcc,U(:,:,2),nDim,Zero,T3,nOcc*nDim**2)
  call mma_deallocate(T2)
  call dgemm_('T','T',nDim**3,nDim,nOcc,One,T3,nOcc,U(:,:,1),nDim,Zero,gamma2,nDim**3)
  call mma_deallocate(T3)
  call mma_deallocate(U)

end subroutine fill_density_tra

function coulomb_mo()
  ! Coulomb interaction of the electrons, sum gamma1a*gamma1b*(AA|BB), from the densities
  ! and MO Cholesky vectors used for the exchange terms. It must be equal to eeCoupl, which
  ! comes from the densities in the AO basis

  real(kind=wp) :: coulomb_mo
  integer(kind=iwp) :: jv, x1, x2
  real(kind=wp) :: VA, VB

  coulomb_mo = Zero
  do jv=1,nVec
    VA = Zero
    do x2=1,dima
      do x1=1,dima
        VA = VA+gamma1a(x1,x2)*CHOAA(moA(x1),moA(x2),jv)
      end do
    end do
    VB = Zero
    do x2=1,dimb
      do x1=1,dimb
        VB = VB+gamma1b(x1,x2)*CHOBB(moB(x1)+nbas_totA(1),moB(x2)+nbas_totA(1),jv)
      end do
    end do
    coulomb_mo = coulomb_mo+VA*VB
  end do

end function coulomb_mo

subroutine build_integrals()
  ! State-independent 2e integral blocks from the MO Cholesky vectors,
  ! (pq|rs) = sum_J L(pq,J)*L(rs,J), computed with dgemm. They are kept in
  ! frenkel_global_vars and reused for all state pairs.

  integer(kind=iwp) :: jv, nA, x1, x2
  real(kind=wp), allocatable :: LAA(:,:), LAB(:,:), LBA(:,:), LBB(:,:)

  nA = nbas_totA(1)
  call mma_allocate(LAA,dima*dima,nVec,Label='LAA')
  call mma_allocate(LBB,dimb*dimb,nVec,Label='LBB')
  call mma_allocate(LAB,dima*dimb,nVec,Label='LAB')
  call mma_allocate(LBA,dimb*dima,nVec,Label='LBA')
  do jv=1,nVec
    do x2=1,dima
      do x1=1,dima
        LAA(x1+(x2-1)*dima,jv) = CHOAA(moA(x1),moA(x2),jv)
      end do
    end do
    do x2=1,dimb
      do x1=1,dimb
        LBB(x1+(x2-1)*dimb,jv) = CHOBB(moB(x1)+nA,moB(x2)+nA,jv)
      end do
    end do
    do x2=1,dimb
      do x1=1,dima
        LAB(x1+(x2-1)*dima,jv) = CHOAB(moA(x1),moB(x2)+nA,jv)
      end do
    end do
    do x2=1,dima
      do x1=1,dimb
        LBA(x1+(x2-1)*dimb,jv) = CHOBA(moB(x1)+nA,moA(x2),jv)
      end do
    end do
  end do

  ! (AB|BA) is needed for the exchange K, the other blocks only for the overlap terms (P1EX)
  call mma_allocate(Kint_ABBA,dima,dimb,dimb,dima,Label='Kint_ABBA')
  call dgemm_('N','T',dima*dimb,dimb*dima,nVec,One,LAB,dima*dimb,LBA,dimb*dima,Zero,Kint_ABBA,dima*dimb)
  if (.not. Konly) then
    call mma_allocate(Kint_AABA,dima,dima,dimb,dima,Label='Kint_AABA')
    call mma_allocate(Kint_AAAB,dima,dima,dima,dimb,Label='Kint_AAAB')
    call mma_allocate(Kint_ABBB,dima,dimb,dimb,dimb,Label='Kint_ABBB')
    call mma_allocate(Kint_BABB,dimb,dima,dimb,dimb,Label='Kint_BABB')
    call mma_allocate(Kint_AABB,dima,dima,dimb,dimb,Label='Kint_AABB')
    call dgemm_('N','T',dima*dima,dimb*dima,nVec,One,LAA,dima*dima,LBA,dimb*dima,Zero,Kint_AABA,dima*dima)
    call dgemm_('N','T',dima*dima,dima*dimb,nVec,One,LAA,dima*dima,LAB,dima*dimb,Zero,Kint_AAAB,dima*dima)
    call dgemm_('N','T',dima*dimb,dimb*dimb,nVec,One,LAB,dima*dimb,LBB,dimb*dimb,Zero,Kint_ABBB,dima*dimb)
    call dgemm_('N','T',dimb*dima,dimb*dimb,nVec,One,LBA,dimb*dima,LBB,dimb*dimb,Zero,Kint_BABB,dimb*dima)
    call dgemm_('N','T',dima*dima,dimb*dimb,nVec,One,LAA,dima*dima,LBB,dimb*dimb,Zero,Kint_AABB,dima*dima)
  end if

  call mma_deallocate(LAA)
  call mma_deallocate(LBB)
  call mma_deallocate(LAB)
  call mma_deallocate(LBA)

  if (IPGLOB >= 3) write(u6,'(1X,A,F12.3,A)') 'calc_sapt: 2e integral blocks built once and cached, ', &
    8.0e-6_wp*real(2*dima**3*dimb+2*dima*dimb**3+2*dima**2*dimb**2,kind=wp),' MB'

end subroutine build_integrals

subroutine prt_ev(LAB,val)
  ! one energy term of the coupling in hartree and eV (print level VERBOSE and higher;
  ! the main quantities are printed per coupling in exccoupl)

  character(len=*), intent(in) :: LAB
  real(kind=wp), intent(in) :: val

  if (IPGLOB >= 3) write(u6,'(1X,A,T48,ES18.8,A,ES18.8,A)') LAB,val,' Eh',val*auToEV,' eV'

end subroutine prt_ev

end subroutine CALC_SAPT_CORE
