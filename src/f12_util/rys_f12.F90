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

! Rys_F12: drop-in replacement for Rys (rys_util/rys.F90) for the F12
! kernels described in F12_Kernel_Data.
!
! The argument list is identical to that of Rys so that the routine can
! later be used through a procedure pointer in DrvRys. The kernel
! procedure arguments (Tvalue, ModU2_k, Cff2D_k, Rys2D_k) and NoSpecial
! are ignored: the 2D integrals are always built with vCff2D/vRys2D and
! assembled with RysEF, using the general (no special case) branch of
! Rys with exactly the same memory layout. Only the roots/weights step
! differs. Breit (nOrdOp /= 0) and FMM are not supported.
!
! For Kernel_R2_GG the 2D integrals are built with nabMax+2, ncdMax+2
! and r12**2 is applied per Cartesian direction using
!   (x1-x2)**2 = (p-q+k)**2,  p = x1-Ax, q = x2-Cx, k = Ax-Cx,
! in a dedicated assembly routine (F12_R2_EF). RysEF cannot be used for
! this: it assumes the x and y 2D integrals are 1 at (0,0).
!
! Output: Array(1:nT*(mabMax-mabMin+1)*(mcdMax-mcdMin+1)) = [e0|f0]
! Memory: nArray >= Mem_Rys_F12(iAnga,nT)
subroutine Rys_F12(iAnga,nT,Zeta,ZInv,nZeta,Eta,EInv,nEta,P,lP,Q,lQ,rKapab,rKapcd,Coori,Coora,CoorAC,mabMin,mabMax,mcdMin, &
                   mcdMax,Array,nArray,Tvalue,ModU2_k,Cff2D_k,Rys2D_k,NoSpecial)

use F12_Roots_Weights, only: F12_GG_RootsWeights, F12_GGR_RootsWeights
use F12_Kernel_Data, only: Coef, F12_nRaise, F12_nRys, iKernel, Kernel_GG, Kernel_GG_R, Kernel_R2_GG, Mem_Rys_F12, nGem, Omega
use Rys_interfaces, only: cff2d_kernel, modu2_kernel, rys2d_kernel, tval_kernel
use Breit, only: nOrdOp
#ifdef _OPENMP
use omp_lib, only: omp_get_max_threads
#endif
use BLAS_wrappers, only: dcopy_
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: iAnga(4), nT, nZeta, nEta, lP, lQ, mabMin, mabMax, mcdMin, mcdMax, nArray
real(kind=wp), intent(in) :: Zeta(nZeta), ZInv(nZeta), Eta(nEta), EInv(nEta), P(lP,3), Q(lQ,3), rKapab(nZeta), rKapcd(nEta), &
                             Coori(3,4), Coora(3,4), CoorAC(3,2)
real(kind=wp), intent(inout) :: Array(nArray)
procedure(tval_kernel) :: Tvalue
procedure(modu2_kernel) :: ModU2_k
procedure(cff2d_kernel) :: Cff2D_k
procedure(rys2d_kernel) :: Rys2D_k
logical(kind=iwp), intent(in) :: NoSpecial
integer(kind=iwp) :: iabPA, iC, icdQC, iEta, iOff, ip, ip_Array_Dummy, ipAC, ipArg, ipB00, ipB01, ipB10, ipEInv, ipEta, ipFact, &
                     ipP, ipQ, iprKapab, iprKapcd, ipScr, ipU2, ipxyz, ipZeta, ipZInv, iZeta, la, labMax, lb, lB00, lB01, lB10, &
                     lc, ld, mOut, nabcdX, nabMax, nabMin, nabX, ncdMax, ncdMin, ncdX, nChunk, nRaise, nRys, nTR
logical(kind=iwp) :: AeqB, CeqD, SerRoots
! minimum number of primitive quartets per OpenMP chunk
integer(kind=iwp), parameter :: MinChunk = 8
logical(kind=iwp), external :: EQ
procedure(cff2d_kernel) :: vCff2D
procedure(rys2d_kernel) :: vRys2D

#include "macros.fh"
unused_var(NoSpecial)
#ifdef _WARNING_WORKAROUND_
! the kernel procedures of Rys are not used (never executed)
if (.false.) then
  call Tvalue(Zeta,Eta,P,Q,rKapab,rKapcd,Array(1:nT),Array(nT+1:2*nT),Array(2*nT+1:3*nT),nT,nT,Zeta(1),nT)
  call ModU2_k(Array,nT,nT,Array)
  call Cff2D_k(nT,nT,nT,Zeta,ZInv,Eta,EInv,nT,Coori,CoorAC,P,Q,nT,nT,nT,nT,Array,Array,Array,Array,Array,nT,Array,nT)
  call Rys2D_k(Array,nT,nT,nT,nT,Array,Array,Array,Array,Array)
end if
#endif

if (nOrdOp /= 0) then
  write(u6,*) 'Rys_F12: Breit-type operators are not supported.'
  call Abend()
end if
if ((iKernel /= Kernel_GG) .and. (iKernel /= Kernel_GG_R) .and. (iKernel /= Kernel_R2_GG)) then
  write(u6,*) 'Rys_F12: kernel not implemented, iKernel=',iKernel
  call Abend()
end if
if (nArray < Mem_Rys_F12(iAnga,nT)) then
  write(u6,*) 'Rys_F12: insufficient memory, nArray, need=',nArray,Mem_Rys_F12(iAnga,nT)
  call Abend()
end if

la = iAnga(1)
lb = iAnga(2)
lc = iAnga(3)
ld = iAnga(4)

nRys = F12_nRys(la+lb+lc+ld)
nRaise = F12_nRaise()

nabMax = la+lb
nabMin = max(la,lb)
ncdMax = lc+ld
ncdMin = max(lc,ld)
! dimensions of the 2D integrals actually built
nabX = nabMax+nRaise
ncdX = ncdMax+nRaise
nabcdX = (nabX+1)*(ncdX+1)
mOut = nT*(mabMax-mabMin+1)*(mcdMax-mcdMin+1)
ip_Array_Dummy = nArray

!----------------------------------------------------------------------*
! Memory layout: identical to the general branch of Rys with
! nOrdOp = 0, NoSpecial = .false. and no FMM. Note that PAQP and QCPQ
! are aliased into the xyz2D array, as vRys2D expects.

ip = 1
ipAC = ip
ip = ip+mOut
ipFact = ip
ip = ip+nT
ipxyz = ip
ip = ip+nabcdX*3*nT*nRys
nTR = nT*nRys
! PAQP and QCPQ: offsets (in units of 3*nT*nRys) of xyz2D(:,:,:,1,0) and
! xyz2D(:,:,:,0,1), used within each chunk; their slots below stay unused
iabPA = 1
icdQC = nabX+1
ip = ip+nTR*3
ip = ip+nTR*3
lB10 = max(min(nabX-1,1),0)
if (lB10 >= 1) then
  ipB10 = ip
else
  ipB10 = ip_Array_Dummy
end if
ip = ip+nTR*3*lB10
labMax = min(nabX,ncdX)
lB00 = max(min(labMax,1),0)
if (lB00 >= 1) then
  ipB00 = ip
else
  ipB00 = ip_Array_Dummy
end if
ip = ip+nTR*3*lB00
lB01 = max(min(ncdX-1,1),0)
if (lB01 >= 1) then
  ipB01 = ip
else
  ipB01 = ip_Array_Dummy
end if
ip = ip+nTR*3*lB01
ipU2 = ip
ip = ip+nT*nRys
ipZeta = ip
ip = ip+nT
ipEta = ip
ip = ip+nT
ipZInv = ip
ip = ip+nT
ipEInv = ip
ip = ip+nT
ipP = ip
ip = ip+3*nT
ipQ = ip
ip = ip+3*nT
iprKapab = ip
ip = ip+nT
iprKapcd = ip
ip = ip+nT
ipScr = ip
ip = ip+nT*nRys
ipArg = ip
ip = ip+nT*nGem

!----------------------------------------------------------------------*
! Expand the bra and ket pair data to nT = nZeta*nEta (or a 1:1 list).

! the pair bookkeeping and the work-array partitioning below follow Rys
! (rys_util/rys.F90; also RysG1/RysG2): carry upstream fixes over
if (nEta*nZeta /= nT) then
  if ((nEta /= nT) .and. (nZeta /= nT)) then
    write(u6,*) 'Rys_F12: Corrupted parameters!'
    call Abend()
  end if
  iOff = 0
  call dcopy_(nZeta,Zeta,1,Array(iOff+ipZeta),1)
  call dcopy_(nZeta,ZInv,1,Array(iOff+ipZInv),1)
  call dcopy_(nZeta,rKapab,1,Array(iOff+iprKapab),1)
  call dcopy_(nZeta,P(1,1),1,Array(iOff+ipP),1)
  iOff = iOff+nT
  call dcopy_(nZeta,P(1,2),1,Array(iOff+ipP),1)
  iOff = iOff+nT
  call dcopy_(nZeta,P(1,3),1,Array(iOff+ipP),1)
  iOff = 0
  call dcopy_(nEta,Eta,1,Array(iOff+ipEta),1)
  call dcopy_(nEta,EInv,1,Array(iOff+ipEInv),1)
  call dcopy_(nEta,rKapcd,1,Array(iOff+iprKapcd),1)
  call dcopy_(nEta,Q(1,1),1,Array(iOff+ipQ),1)
  iOff = iOff+nT
  call dcopy_(nEta,Q(1,2),1,Array(iOff+ipQ),1)
  iOff = iOff+nT
  call dcopy_(nEta,Q(1,3),1,Array(iOff+ipQ),1)
else
  do iEta=1,nEta
    iOff = (iEta-1)*nZeta
    call dcopy_(nZeta,Zeta,1,Array(iOff+ipZeta),1)
    call dcopy_(nZeta,ZInv,1,Array(iOff+ipZInv),1)
    call dcopy_(nZeta,rKapab,1,Array(iOff+iprKapab),1)
    call dcopy_(nZeta,P(1,1),1,Array(iOff+ipP),1)
    iOff = iOff+nZeta*nEta
    call dcopy_(nZeta,P(1,2),1,Array(iOff+ipP),1)
    iOff = iOff+nZeta*nEta
    call dcopy_(nZeta,P(1,3),1,Array(iOff+ipP),1)
  end do
  do iZeta=1,nZeta
    iOff = iZeta-1
    call dcopy_(nEta,Eta,1,Array(iOff+ipEta),nZeta)
    call dcopy_(nEta,EInv,1,Array(iOff+ipEInv),nZeta)
    call dcopy_(nEta,rKapcd,1,Array(iOff+iprKapcd),nZeta)
    call dcopy_(nEta,Q(1,1),1,Array(iOff+ipQ),nZeta)
    iOff = iOff+nZeta*nEta
    call dcopy_(nEta,Q(1,2),1,Array(iOff+ipQ),nZeta)
    iOff = iOff+nZeta*nEta
    call dcopy_(nEta,Q(1,3),1,Array(iOff+ipQ),nZeta)
  end do
end if

!----------------------------------------------------------------------*
! Roots, 2D integrals and assembly, in chunks of the primitive quartets
! (OpenMP). Every work array except the output is linear in nT and only
! used within its chunk, so chunk iC works in the slice of each array
! that starts at its first quartet (local layout with nTc quartets); the
! output rows of the chunk are written in place (leading dimension nT).
! The roots of Kernel_GG_R use scratch allocations (RtsWgh): they are
! generated chunk by chunk before the parallel part.

AeqB = EQ(Coora(1,1),Coora(1,2))
CeqD = EQ(Coora(1,3),Coora(1,4))
nChunk = 1
#ifdef _OPENMP
nChunk = max(1,min(4*omp_get_max_threads(),nT/MinChunk))
#endif
SerRoots = iKernel == Kernel_GG_R
if (SerRoots) then
  do iC=1,nChunk
    call Chunk(1+((iC-1)*nT)/nChunk,(iC*nT)/nChunk-((iC-1)*nT)/nChunk,.true.,.false.)
  end do
end if
!$omp parallel do if(nChunk > 1) schedule(dynamic)
do iC=1,nChunk
  call Chunk(1+((iC-1)*nT)/nChunk,(iC*nT)/nChunk-((iC-1)*nT)/nChunk,.not. SerRoots,.true.)
end do
!$omp end parallel do

contains

! DoRoots: roots, weights and prefactor; DoRest: 2D integrals and assembly
subroutine Chunk(t0,nTc,DoRoots,DoRest)

  integer(kind=iwp), intent(in) :: t0, nTc
  logical(kind=iwp), intent(in) :: DoRoots, DoRest
  integer(kind=iwp) :: jB00, jB01, jB10, jPAQP, jQCPQ, jxyz, k, s
  real(kind=wp) :: Pc(nTc,3), Qc(nTc,3)

  s = t0-1
  do k=1,3
    Pc(:,k) = Array(ipP+(k-1)*nT+s:ipP+(k-1)*nT+s+nTc-1)
    Qc(:,k) = Array(ipQ+(k-1)*nT+s:ipQ+(k-1)*nT+s+nTc-1)
  end do
  jxyz = ipxyz+nabcdX*3*nRys*s
  jPAQP = ip_Array_Dummy
  if (nabX >= 1) jPAQP = jxyz+3*nTc*nRys*iabPA
  jQCPQ = ip_Array_Dummy
  if (ncdX >= 1) jQCPQ = jxyz+3*nTc*nRys*icdQC
  jB10 = ip_Array_Dummy
  if (lB10 >= 1) jB10 = ipB10+3*nRys*s
  jB00 = ip_Array_Dummy
  if (lB00 >= 1) jB00 = ipB00+3*nRys*s
  jB01 = ip_Array_Dummy
  if (lB01 >= 1) jB01 = ipB01+3*nRys*s

  ! roots (final U2, no ModU2 step), weights (into the z-component of
  ! xyz2D(:,:,0,0)) and the prefactor
  if (DoRoots) then
    select case (iKernel)
      case (Kernel_GG,Kernel_R2_GG)
        call F12_GG_RootsWeights(Array(ipZeta+s),Array(ipEta+s),Pc,Qc,Array(iprKapab+s),Array(iprKapcd+s),nTc,nRys,Omega,Coef, &
                                 Array(ipU2+nRys*s),Array(jxyz+2*nTc*nRys),Array(ipFact+s))
      case (Kernel_GG_R)
        call F12_GGR_RootsWeights(la,lb,lc,ld,Array(ipZeta+s),Array(ipEta+s),Pc,Qc,Array(iprKapab+s),Array(iprKapcd+s),nTc,nGem, &
                                  Omega,Coef,nRys/nGem,Array(ipU2+nRys*s),Array(jxyz+2*nTc*nRys),Array(ipFact+s), &
                                  Array(ipArg+nGem*s))
    end select
  end if
  if (.not. DoRest) return

  ! recurrence coefficients, 2D integrals and assembly: unchanged Coulomb
  ! machinery; vCff2D decides which coefficients to build from la+lb and
  ! lc+ld, so the raise is passed through la and lc
  call vCff2D(max(nabX-1,0),max(ncdX-1,0),nRys,Array(ipZeta+s),Array(ipZInv+s),Array(ipEta+s),Array(ipEInv+s),nTc,Coori, &
              CoorAC,Pc,Qc,la+nRaise,lb,lc+nRaise,ld,Array(ipU2+nRys*s),Array(jPAQP),Array(jQCPQ),Array(jB10),Array(jB00), &
              labMax,Array(jB01),nOrdOp)
  call vRys2D(Array(jxyz),nTc,nRys,nabX,ncdX,Array(jPAQP),Array(jQCPQ),Array(jB10),Array(jB00),Array(jB01))
  if (nRaise == 0) then
    call RysEF(Array(jxyz),nT,nTc,nRys,nabMin,nabMax,ncdMin,ncdMax,Array(ipAC+s),mabMin,mabMax,mcdMin,mcdMax, &
               Array(ipScr+nRys*s),Array(ipFact+s),AeqB,CeqD)
  else
    ! r12**2 = sum over Cartesian directions of (x1-x2)**2
    call F12_R2_EF(Array(jxyz),nRys,nT,nTc,nabMin,nabMax,ncdMin,ncdMax,CoorAC,Array(ipAC+s),mabMin,mabMax,mcdMin,mcdMax, &
                   Array(ipFact+s))
  end if

end subroutine Chunk

end subroutine Rys_F12
