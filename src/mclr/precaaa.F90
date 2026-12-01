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
! Copyright (C) 1996, Anders Bernhardsson                              *
!***********************************************************************

subroutine Precaaa(iC,is,js,nd,ir,rOut,nbai,focki_i,fock_i,nbaj,focki,fock,Sgn,Scr,nScr,ActInt)
!***********************************************************************
!                                                                      *
!                                        [2]                           *
!   Calculates the diagonal submatrix of E    that couple              *
!                                                                      *
!   kappa                with   kappa                for a             *
!        kactive,kactive            kactive,kactive                    *
!                                                                      *
!   single active index.                                               *
!   Used for preconditioner.                                           *
!                                                                      *
!   See Olsen,Yeager, Joergensen:                                      *
!    "Optimization and characterization of an MCSCF state"             *
!                                                                      *
!     Eq. C.12e                                                        *
!                                                                      *
!   Called by Prec and Prec_dig (TD)                                   *
!                                                                      *
!   iC,iS       :       active index (and its symmetry) of the block   *
!   jS          :       symmetry of the other indices of the block     *
!   rOut        :       Submatrix (triangular, nd)                     *
!   Focki_i, Fock_i (nbai x nbai): the inactive and the generalized    *
!                       Fock matrix of symmetry iS; Focki, Fock        *
!                       (nbaj x nbaj) those of symmetry jS. For iS /=  *
!                       jS (perturbations of other symmetries) the     *
!                       terms between iS and jS vanish by symmetry.    *
!                                                                      *
!***********************************************************************

use Index_Functions, only: iTri, nTri_Elem
use MCLR_Data, only: G1t, G2t, nA
use Orbital_Spaces, only: nAsh, nIsh, nSym
use CI_Input, only: nRS1, nRS2, nRS3
use input_mclr, only: ntAsh
use Constants, only: One, Two, Four
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: iC, iS, jS, nD, iR, nbai, nbaj, nScr
real(kind=wp), intent(inout) :: rout(nTri_Elem(nd))
real(kind=wp), intent(in) :: Focki_i(nbai,nbai), Fock_i(nbai,nbai), Focki(nbaj,nbaj), Fock(nbaj,nbaj), Sgn, &
                             ActInt(ntAsh,ntAsh,ntAsh,ntAsh)
real(kind=wp), intent(out) :: Scr(nScr)
integer(kind=iwp) :: i, iA, iAA, iCC, j, jB, jBB, jD, jDD, jE, jEE, jF, jFF, jjB, jjD, kS, nTri
real(kind=wp) :: rdac, rdad, rdbc, rdbd

!                                                                      *
!***********************************************************************
!                                                                      *
nTri = nTri_Elem(nd)
iCC = iC+nA(iS)
!iiC = iC+nIsh(iS)
iA = iC
iAA = iCC

i = iTri(iAA,iCC)
! Construct for all active orbitals first
Scr(1:nTri_Elem(ntAsh)) = 0
Scr(i) = One
!                                                                      *
!***********************************************************************
!                                                                      *
do jB=1,nAsh(jS) !! index B
  jBB = jB+nA(jS)
  !jjB = nd-(jB+nIsh(jS))+1
  do jD=1,jB    !! index D
    jDD = jD+nA(jS)
    !jjD = nd-(jD+nIsh(jS))+1
    !i = nTri-iTri(jjB,jjD)+1
    i = iTri(jBB,jDD)
    if (iS == jS) then
      ! e and f of the same symmetry (all other elements vanish)
      do kS=1,nSym
        do jE=1,nAsh(ks) !! index E
          jEE = jE+nA(ks)
          do jF=1,nAsh(kS) !! index F
            jFF = jF+nA(ks)
            call Add_EF(i,jEE,jFF)
          end do
        end do
      end do
    else
      ! iS /= jS: the exchange-type terms need sym(e) x sym(f) = iS x jS,
      ! so all pairs of active orbitals (the elements forbidden by
      ! symmetry are zero in ActInt and G2t)
      do jEE=1,ntAsh
        do jFF=1,ntAsh
          call Add_EF(i,jEE,jFF)
        end do
      end do
    end if
  end do
end do
!                                                                      *
!***********************************************************************
!                                                                      *
! Work(ipG1) -> \rho_{ab}^{(1)}
i = 0 ! dummy initialize

! the remaining third and fourth terms
do jB=1,nAsh(jS)
  jBB = jB+nA(jS)
  !jjB = nd-(jB+nIsh(jS))+1
  do jD=1,jB
    jDD = jD+nA(jS)
    !jjD = nd-(jD+nIsh(jS))+1

    !i = nTri-iTri(jjB,jjD)+1
    i = iTri(jBB,jDD)

    rDbd = G1t(iTri(jBB,jDD))
    rDac = G1t(iTri(iAA,iCC))
    rDad = G1t(iTri(iAA,jDD))
    rDbc = G1t(iTri(jBB,iCC))

    ! third term (the elements between iS and jS only for iS = jS)
    if (iS == jS) then
      Scr(i) = Scr(i)+Sgn*Two*(rDbd*Focki(iA+nIsh(iS),iC+nIsh(iS))+rDac*Focki(jB+nIsh(jS),jD+nIsh(jS))- &
                               rDad*Focki(jB+nIsh(jS),iC+nIsh(iS))-rDbc*Focki(iA+nIsh(iS),jD+nIsh(jS)))
    else
      Scr(i) = Scr(i)+Sgn*Two*(rDbd*Focki_i(iA+nIsh(iS),iC+nIsh(iS))+rDac*Focki(jB+nIsh(jS),jD+nIsh(jS)))
    end if
    ! fourth term
    if (iS == jS) then
      if (iA == jD) Scr(i) = Scr(i)+Sgn*Two*Fock(iC+nIsh(iS),jB+nIsh(jS))
      if (jB == iC) Scr(i) = Scr(i)+Sgn*Two*Fock(jD+nIsh(jS),iA+nIsh(iS))
    end if
    if (jB == jD) Scr(i) = Scr(i)-Sgn*Two*Fock_i(iC+nIsh(iS),iA+nIsh(iS)) ! = Fock for iS = jS
    if (iA == iC) Scr(i) = Scr(i)-Sgn*Two*Fock(jD+nIsh(jS),jB+nIsh(jS))
  end do
end do
!                                                                      *
!***********************************************************************
!                                                                      *
! Then, Scr -> rOut
! Scr is nAsh*(nAsh+1)/2 dimension
! rOut is iOrb-nRASx space, where x is the space iC belongs to.
!nseq = 0
!do i=1,5
!  do j=1,5
!    nseq = nseq+1
!    nseq = iTri(i,j)
!    a_j(i+5*(j-1)) = scr(nseq)
!    a_j(j+5*(i-1)) = scr(nseq)
!  end do
!end do
!call sqprt(a_j,5)
!write(u6,*) 'ir = ',ir
select case (iR)
  case (1)
    do jB=nRs1(jS)+1,nAsh(jS)
      jBB = jB+nA(jS)
      jjB = nd-(jB-nRs1(jS)+nIsh(jS))+1
      do jD=nRs1(jS)+1,jB
        jDD = jD+nA(jS)
        jjD = nd-(jD-nRs1(jS)+nIsh(jS))+1
        i = iTri(jBB,jDD)
        j = nTri-iTri(jjB,jjD)+1
        rOut(j) = rOut(j)+Scr(i)
      end do
    end do
  case (2)
    do jB=1,nRs1(jS)+nRs3(jS)
      jBB = jB+nA(jS)
      if (jB > nRs1(jS)) jBB = jBB+nRs2(jS)
      jjB = nd-(jB+nIsh(jS))+1
      do jD=1,jB
        jDD = jD+nA(jS)
        if (jD > nRs1(jS)) jDD = jDD+nRs2(jS)
        jjD = nd-(jD+nIsh(jS))+1
        i = iTri(jBB,jDD)
        j = nTri-iTri(jjB,jjD)+1
        rOut(j) = rOut(j)+Scr(i)
      end do
    end do
  case (3)
    do jB=1,nRs1(jS)+nRs2(jS)
      jBB = jB+nA(jS)
      jjB = nd-(jB+nIsh(jS))+1
      do jD=1,jB
        jDD = jD+nA(jS)
        jjD = nd-(jD+nIsh(jS))+1
        i = iTri(jBB,jDD)
        j = nTri-iTri(jjB,jjD)+1
        rOut(j) = rOut(j)+Scr(i)
      end do
    end do
end select
!                                                                      *
!***********************************************************************
!                                                                      *

contains

!> The two-electron terms of Eq. C.12e for the summed active orbitals e,
!> f (absolute indices jEE, jFF) added to Scr(i), i = (b,d).
subroutine Add_EF(i,jEE,jFF)
  integer(kind=iwp), intent(in) :: i, jEE, jFF
  real(kind=wp) :: acef, adef, aecf, aedf, bcef, bdef, becf, bedf, rdacef, rdadef, rdaecf, rdaedf, rdbcef, rdbdef, rdbecf, rdbedf

  ! first term
  aecf = ActInt(iAA,jEE,iCC,jFF)
  bedf = ActInt(jBB,jEE,jDD,jFF)
  becf = ActInt(jBB,jEE,iCC,jFF)
  aedf = ActInt(iAA,jEE,jDD,jFF)
  rDbedf = G2t(iTri(iTri(jBB,jEE),iTri(jDD,jFF)))
  rDaecf = G2t(iTri(iTri(iAA,jEE),iTri(iCC,jFF)))
  rDaedf = G2t(iTri(iTri(iAA,jEE),iTri(jDD,jFF)))
  rDbecf = G2t(iTri(iTri(jBB,jEE),iTri(iCC,jFF)))
  Scr(i) = Scr(i)+Four*(aecf*rDbedf+bedf*rDaecf-becf*rDaedf-aedf*rDbecf)*Sgn

  ! second term
  acef = ActInt(iAA,iCC,jEE,jFF)
  bdef = ActInt(jBB,jDD,jEE,jFF)
  bcef = ActInt(jBB,iCC,jEE,jFF)
  adef = ActInt(iAA,jDD,jEE,jFF)
  rDbdef = G2t(iTri(iTri(jBB,jDD),iTri(jEE,jFF)))
  rDacef = G2t(iTri(iTri(iAA,iCC),iTri(jEE,jFF)))
  rDadef = G2t(iTri(iTri(iAA,jDD),iTri(jEE,jFF)))
  rDbcef = G2t(iTri(iTri(jBB,iCC),iTri(jEE,jFF)))
  Scr(i) = Scr(i)+Two*(acef*rDbdef+bdef*rDacef-bcef*rDadef-adef*rDbcef)*Sgn

end subroutine Add_EF

end subroutine Precaaa
