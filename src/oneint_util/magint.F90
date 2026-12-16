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

!#define _DEBUGPRINT_
subroutine MAGInt( &
#                 define _CALLING_
#                 include "int_interface.fh"
                 )
!***********************************************************************
!                                                                      *
! Object: kernel routine for the hyperfine magnetic (paramagnetic      *
!         spin-orbit type) integrals used in X2C hyperfine coupling.   *
!                                                                      *
!   For a nucleus K at CoorO and Cartesian directions a,b = x,y,z      *
!                                                                      *
!   M_ab(mu,nu) = < mu | (r-R_K)_b / |r-R_K|**3  d/dr_a | nu >         *
!                                                                      *
!   where d/dr_a acts on the ket only. M is neither symmetric nor      *
!   antisymmetric. To make the integrals compatible with the packed    *
!   (symmetry blocked) storage of OneEl/SOSctt they are delivered as   *
!                                                                      *
!     component  1- 9 : S_ab = (M_ab + M_ab^T)/2   (rHrmt = +1)        *
!     component 10-18 : A_ab = (M_ab - M_ab^T)/2   (rHrmt = -1)        *
!                                                                      *
!   with the component index iComp = 3*(a-1)+b, which is the order     *
!   expected by the X2C property code (XDR_MAG) and RASSI (HFCOp).     *
!                                                                      *
!   M and M^T are both evaluated for the bra/ket orientation given     *
!   by the caller, using d/dx x^n exp(-c x^2) = n x^(n-1) - 2c x^(n+1):*
!     M_ab(mu,nu) = n_a <mu|E_b|nu-1_a> - 2 beta  <mu|E_b|nu+1_a>      *
!     M_ab(nu,mu) = n_a <mu-1_a|E_b|nu> - 2 alpha <mu+1_a|E_b|nu>      *
!   where E_b = (r-R_K)_b/|r-R_K|**3. The four sets of primitive       *
!   field integrals, <a|E|b+-1> and <a+-1|E|b>, all follow from the    *
!   one-center integrals [e|E] (Rys-Gauss quadrature) by the           *
!   horizontal recurrence relation (HRR). The two sets of the same     *
!   total angular momentum, la+lb+1 or la+lb-1, share one quadrature   *
!   and are distributed with HRR, instead of one quadrature per set.   *
!   HRR places e on the center with the higher angular momentum, so    *
!   the sharing applies if both sets have e on the same center, i.e.,  *
!   unless A /= B and la = lb or la = lb-1.                            *
!                                                                      *
!   Symmetry adaptation is done, as in DMSInt, by an explicit loop     *
!   over the images of the operator center (DCR) followed by SymAdO    *
!   with the labels of the MAG operator itself.                        *
!                                                                      *
!   Reference: R. Feng, T. J. Duignan, J. Autschbach, J. Chem. Theory  *
!   Comput. 17, 255 (2021), doi:10.1021/acs.jctc.0c01005. M_ab are the *
!   integrals <mu|F_v|d_u nu> of Eqs. (10a,b), with F = r_K/r_K**3 up  *
!   to the prefactor, which make up the AO matrices h^UL and h^LU of   *
!   Eqs. (9a,b) of the hyperfine operator of Eq. (7); the X2C picture  *
!   change transformation of Eq. (8) is done in XDR_MAG. (Equation     *
!   numbers of the accepted manuscript, OSTI 1831062.)                 *
!                                                                      *
!     Author: Roland Lindh, Dept. of Chemistry - Angstrom,             *
!             Uppsala University, Sweden, 2026                         *
!***********************************************************************

use Index_Functions, only: C_Ind, nTri3_Elem1, nTri_Elem1
use Rys_interfaces, only: cff2d_kernel, modu2_kernel, rys2d_kernel, tval_kernel
use Constants, only: Zero, One, Two, Half
use Definitions, only: wp, iwp

implicit none
#include "int_interface.fh"
integer(kind=iwp) :: iAlpha, iBeta, iComp, iDCRT(0:7), ipAlph, ipArr, ipBeta, ipBm, ipBp, ipKm, ipKp, ipRes, iStabO(0:7), iZeta, &
                     lDCRT, llOper, LmbdT, mArr, nam, nap, nbm, nbp, nDCRT, nip, nOp, nStabO
real(kind=wp) :: TC(3)
logical(kind=iwp) :: AeqB
character(len=80) :: Detail
integer(kind=iwp), parameter :: lcd = 3, mComp = 9
procedure(cff2d_kernel) :: XCff2D
procedure(modu2_kernel) :: Fake
procedure(rys2d_kernel) :: XRys2D
procedure(tval_kernel) :: TNAI
integer(kind=iwp), external :: NrOpr
logical(kind=iwp), external :: EQ

#include "macros.fh"
unused_var(nHer)
unused_var(PtChrg)
unused_var(iAddPot)

if ((nComp /= 2*mComp) .or. (nOrdOp /= 1)) then
  write(Detail,'(A,2I6)') 'nComp,nOrdOp=',nComp,nOrdOp
  call SysAbendMsg('MAGInt','illegal nComp or nOrdOp',Detail)
end if

!                                                                      *
!***********************************************************************
!                                                                      *
! Partition the work array.

nbp = nTri_Elem1(la)*nTri_Elem1(lb+1)
nbm = 0
if (lb > 0) nbm = nTri_Elem1(la)*nTri_Elem1(lb-1)
nap = nTri_Elem1(la+1)*nTri_Elem1(lb)
nam = 0
if (la > 0) nam = nTri_Elem1(la-1)*nTri_Elem1(lb)

nip = 1
ipAlph = nip
nip = nip+nZeta
ipBeta = nip
nip = nip+nZeta
ipKp = nip                    ! <a|E|b+1>, 3 components
nip = nip+nZeta*nbp*lcd
ipKm = nip                    ! <a|E|b-1>
nip = nip+nZeta*nbm*lcd
ipBp = nip                    ! <a+1|E|b>
nip = nip+nZeta*nap*lcd
ipBm = nip                    ! <a-1|E|b>
nip = nip+nZeta*nam*lcd
ipRes = nip                   ! S and A, 18 components
nip = nip+nZeta*nTri_Elem1(la)*nTri_Elem1(lb)*nComp
ipArr = nip                   ! HRR and Rys work space
mArr = nArr-(nip-1)/nZeta
if (mArr < 0) then
  write(Detail,'(A,3I12)') 'nArr,nip,nZeta=',nArr,nip,nZeta
  call SysAbendMsg('MAGInt','insufficient work space, mArr < 0',Detail)
end if

! Expanded exponents, alpha fastest.

do iBeta=1,nBeta
  do iAlpha=1,nAlpha
    iZeta = (iBeta-1)*nAlpha+iAlpha
    Array(ipAlph+iZeta-1) = Alpha(iAlpha)
    Array(ipBeta+iZeta-1) = Beta(iBeta)
  end do
end do

rFinal(:,:,:,:) = Zero
AeqB = EQ(A,RB)

llOper = lOper(1)
do iComp=2,nComp
  llOper = ior(llOper,lOper(iComp))
end do
call SOS(iStabO,nStabO,llOper)
call DCR(LmbdT,iStabM,nStabM,iStabO,nStabO,iDCRT,nDCRT)

do lDCRT=0,nDCRT-1
  call OA(iDCRT(lDCRT),CoorO(:,1),TC)

  ! Primitive electric field integrals with shifted angular momenta

  call MAG_EF(1,1)
  call MAG_EF(1,2)
  if (.not. AeqB) then
    call MAG_EF(2,1)
    call MAG_EF(2,2)
  end if

  ! Assemble the S and A components

  call Assemble_MAG(Array(ipRes:ipArr-1))

  ! Symmetry adapt with the labels of the MAG operator

  nOp = NrOpr(iDCRT(lDCRT))
  call SymAdO(Array(ipRes),nZeta,la,lb,nComp,rFinal,nIC,nOp,lOper,iChO,One)
end do

#ifdef _DEBUGPRINT_
call RecPrt('MAGInt: rFinal',' ',rFinal,nZeta*nTri_Elem1(la)*nTri_Elem1(lb),nIC)
#endif

contains

! The primitive field integrals <a|E_b|b> for the image TC of the
! nucleus. The sets (la,lb+1) and (la+1,lb) (iCls = 1), and (la,lb-1)
! and (la-1,lb) (iCls = 2), have the same total angular momentum. The
! sets of a class with e on the same center, A (iGrp = 1) or B
! (iGrp = 2), share one quadrature for [e|E], HRR then distributes
! them over a and b. If A = B all sets of a class are done for iGrp = 1.
! Rys provides [e|E] from e = max(iAnga(1),iAnga(2)), hence iAnga is
! taken from the set with the lowest e needed. The layout of the work
! space follows MAGMem.

subroutine MAG_EF(iGrp,iCls)

  integer(kind=iwp), intent(in) :: iGrp, iCls
  integer(kind=iwp) :: iAnga(4), iLow, ipH, ipIn, ipR, ipT(4), it, kab, lab, labt, laT(4), lbT(4), mabMax, mabMin, mabMn(4), &
                       mabMx(4), mcdMax, mcdMin, MemR, mH, mR, nFlop, nMem
  real(kind=wp) :: CoorAC(3,2), Coori(3,4)
  logical(kind=iwp) :: InSet(4)
  logical(kind=iwp), parameter :: NoSpecial = .true.

  laT(:) = [la,la+1,la,la-1]
  lbT(:) = [lb+1,lb,lb-1,lb]
  ipT(:) = [ipKp,ipBp,ipKm,ipBm]
  do it=1,4
    InSet(it) = ((it+1)/2 == iCls) .and. (laT(it) >= 0) .and. (lbT(it) >= 0)
    if (InSet(it) .and. (.not. AeqB)) InSet(it) = (laT(it) >= lbT(it)) .eqv. (iGrp == 1)
  end do
  if (.not. any(InSet)) return

  ! Range of e of the quadrature and size of the HRR work space

  mabMin = huge(mabMin)
  mabMax = 0
  mH = 0
  iLow = 0
  do it=1,4
    if (.not. InSet(it)) cycle
    if (AeqB) then
      mabMn(it) = nTri3_Elem1(laT(it)+lbT(it)-1)
    else
      mabMn(it) = nTri3_Elem1(max(laT(it),lbT(it))-1)
    end if
    mabMx(it) = nTri3_Elem1(laT(it)+lbT(it))-1
    mabMin = min(mabMin,mabMn(it))
    mabMax = max(mabMax,mabMx(it))
    call mHRR(laT(it),lbT(it),nFlop,nMem)
    mH = max(mH,lcd*(mabMx(it)-mabMn(it)+1),lcd*nMem)
    if (iLow == 0) then
      iLow = it
    else if (max(laT(it),lbT(it)) < max(laT(iLow),lbT(iLow))) then
      iLow = it
    end if
  end do
  lab = mabMax-mabMin+1

  ! Work space of Rys

  iAnga(:) = [laT(iLow),lbT(iLow),nOrdOp,0]
  call MemRys(iAnga,MemR)
  mR = mArr-mH
  if (mR < MemR) then
    write(Detail,'(A,3I12)') 'mArr,mH,MemR=',mArr,mH,MemR
    call SysAbendMsg('MAGInt','insufficient work space for Rys',Detail)
  end if
  ipH = ipArr
  ipR = ipH+nZeta*mH

  mcdMin = nTri3_Elem1(nOrdOp-1)
  mcdMax = nTri3_Elem1(nOrdOp)-1
  Coori(:,1) = A(:)
  Coori(:,2) = RB(:)
  Coori(:,3) = TC(:)
  Coori(:,4) = TC(:)
  if (iGrp == 1) then
    CoorAC(:,1) = A(:)
  else
    CoorAC(:,1) = RB(:)
  end if
  CoorAC(:,2) = TC(:)
  call Rys(iAnga,nZeta,Zeta,ZInv,nZeta,[One],[One],1,P,nZeta,TC,1,rKappa,[One],Coori,Coori,CoorAC,mabMin,mabMax,mcdMin,mcdMax, &
           Array(ipR),mR*nZeta,TNAI,Fake,XCff2D,XRys2D,NoSpecial)

  ! Distribute over a and b. Note that EFPrm returns these integrals
  ! with the opposite sign.

  do it=1,4
    if (.not. InSet(it)) cycle
    labt = mabMx(it)-mabMn(it)+1
    kab = nTri_Elem1(laT(it))*nTri_Elem1(lbT(it))
    call DGetMO(Array(ipR+nZeta*(mabMn(it)-mabMin)),nZeta*lab,nZeta*labt,lcd,Array(ipH),lcd)
    call mHRR(laT(it),lbT(it),nFlop,nMem)
    call HRR(laT(it),lbT(it),A,RB,Array(ipH),lcd*nZeta,nMem,ipIn)
    call DGetMO(Array(ipH-1+ipIn),lcd,lcd,nZeta*kab,Array(ipT(it)),nZeta*kab)
  end do

end subroutine MAG_EF

subroutine Assemble_MAG(Res)

  real(kind=wp), intent(out) :: Res(nZeta,nTri_Elem1(la),nTri_Elem1(lb),2*mComp)
  integer(kind=iwp) :: a, b, iCmp, ix, ixyz(3), iy, iz, ja, jam, jap, jb, jbm, jbp, jx, jxyz(3), jy, jz
  real(kind=wp) :: Mbra(nZeta), Mket(nZeta)

  do ix=la,0,-1
    do iy=la-ix,0,-1
      iz = la-ix-iy
      ja = C_Ind(la,ix,iz)
      ixyz(:) = [ix,iy,iz]
      do jx=lb,0,-1
        do jy=lb-jx,0,-1
          jz = lb-jx-jy
          jb = C_Ind(lb,jx,jz)
          jxyz(:) = [jx,jy,jz]

          do a=1,3
            jbp = Shift(lb,jxyz,a,+1)
            jbm = 0
            if (jxyz(a) > 0) jbm = Shift(lb,jxyz,a,-1)
            jap = Shift(la,ixyz,a,+1)
            jam = 0
            if (ixyz(a) > 0) jam = Shift(la,ixyz,a,-1)
            do b=1,3
              iCmp = 3*(a-1)+b

              ! M(mu,nu): derivative on the ket, d/dr_a |nu>

              Mket(:) = -Two*Array(ipBeta:ipBeta+nZeta-1)*Elem(ipKp,nTri_Elem1(la),nTri_Elem1(lb+1),ja,jbp,b)
              if (jbm > 0) Mket(:) = Mket(:)+real(jxyz(a),kind=wp)*Elem(ipKm,nTri_Elem1(la),nTri_Elem1(lb-1),ja,jbm,b)

              ! M(nu,mu): derivative on the bra, d/dr_a <mu|

              Mbra(:) = -Two*Array(ipAlph:ipAlph+nZeta-1)*Elem(ipBp,nTri_Elem1(la+1),nTri_Elem1(lb),jap,jb,b)
              if (jam > 0) Mbra(:) = Mbra(:)+real(ixyz(a),kind=wp)*Elem(ipBm,nTri_Elem1(la-1),nTri_Elem1(lb),jam,jb,b)

              Res(:,ja,jb,iCmp) = Half*(Mket(:)+Mbra(:))
              Res(:,ja,jb,iCmp+mComp) = Half*(Mket(:)-Mbra(:))
            end do
          end do

        end do
      end do
    end do
  end do

end subroutine Assemble_MAG

! Index of the Cartesian component obtained by shifting the power along
! direction a by +-1.

function Shift(l,ixyz,a,iSh)

  integer(kind=iwp) :: Shift
  integer(kind=iwp), intent(in) :: l, ixyz(3), a, iSh
  integer(kind=iwp) :: kxyz(3)

  kxyz(:) = ixyz(:)
  kxyz(a) = kxyz(a)+iSh
  Shift = C_Ind(l+iSh,kxyz(1),kxyz(3))

end function Shift

! The nZeta primitive integrals of element (iA,iB), field component
! iE, of a block stored as (nZeta,nA,nB,3) starting at ipStart.

function Elem(ipStart,nA,nB,iA,iB,iE)

  real(kind=wp) :: Elem(nZeta)
  integer(kind=iwp), intent(in) :: ipStart, nA, nB, iA, iB, iE
  integer(kind=iwp) :: ip

  ip = ipStart+nZeta*(((iE-1)*nB+(iB-1))*nA+(iA-1))
  Elem(:) = Array(ip:ip+nZeta-1)

end function Elem

end subroutine MAGInt
