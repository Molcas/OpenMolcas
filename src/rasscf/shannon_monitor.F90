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

!> SHANnon: record of the compactness of the CI vector along the CASSCF
!> macro-iterations (I_tot(CSF), H = -sum C^2 ln C^2, N99), printed at the end;
!> the orbitals of the last tracking step (CMOTrk), the start of the final
!> ShaOrb optimization, and the statistics of the last step (StepStat).
module Shannon_Monitor

use CI_Lib_Info, only: CI_Lib_Space
use CI_Lib_States, only: CI_Walk_Next
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
private

integer(kind=iwp), parameter :: MxMon = 1000
!> weights below WZero are taken as zero in -w ln w; F99, F999: the fractions of N(99%) and N(99.9%)
real(kind=wp), parameter :: WZero = 1.0e-14_wp, WTiny = 1.0e-300_wp, F99 = 0.99_wp, F999 = 0.999_wp
integer(kind=iwp) :: nMon = 0, MonIter(MxMon), MonN99(MxMon)
real(kind=wp) :: MonVal(2,MxMon)
character(len=40) :: MonTag(MxMon)
!> tracked active orbitals (full CMO) of the last macro-iteration
logical(kind=iwp) :: HaveTrk = .false.
real(kind=wp), allocatable :: CMOTrk(:)
!> last Shannon_Core call: I_tot before, after, number of rotations, max |angle| (deg)
real(kind=wp) :: StepStat(4) = Zero
!> CASSCF energy at the previous tracking step
real(kind=wp) :: EPrev = Zero
!> an orbital exchange was applied: the quasi-Newton history of the orbital
!> step (labelled by the old orbitals) must be restarted (sxctl)
logical(kind=iwp) :: ResetQN = .false.
!> the Pipek-Mezey + Shannon start has been made
logical(kind=iwp) :: Started = .false.
!> TRACk: tracking only (no start, no exchanges, no TRACI); TrkConv: last step below ThrTrk
logical(kind=iwp) :: TrackOnly = .false., TrkConv = .true.
!> TRACk schedule: 3 (default) no SHANnon steps in the macro-iterations, the final step an RDM-only
!> spatial-entropy rotation from the orbitals of the last macro-iteration (one TRACI); 1 (TRPOlish)
!> no steps in the macro-iterations, the final CSF optimization starts from the orbitals of the last
!> macro-iteration and stops once a sweep lowers I_tot by less than 0.2 % (loose stop); 0 (TRSWeeps,
!> or no TRACk) the steps of the macro-iterations as described above
integer(kind=iwp) :: ShanMode = 0
!> Orbital_Entropy without the determinant analysis and the gradient (natural-orbital analysis, TRACk)
logical(kind=iwp) :: EntBrief = .false.
!> the analysis is in the orbitals of the final CI (natural orbitals, or for CIONLY the input orbitals, which may be
!> the natural orbitals of an earlier run): when two of them in the same symmetry and RAS/GAS space have degenerate
!> occupations (e.g. dissociated N2) the values depend on the arbitrary mixing of the two and are not recorded as
!> check values
logical(kind=iwp) :: EntNO = .false.
!> SHMAsk: CSFs with all |c|,|A^k c| below MaskThr are left out of the label-resolved products of
!> the line searches (0: no mask; set in proc_inp); the reported I_tot values are always exact
real(kind=wp), parameter :: MaskDef = 1.0e-7_wp
real(kind=wp) :: MaskThr = MaskDef
!> TRACk default: active 1-RDM and spin-free 2-RDM (pyscf convention, Gamma_pqrs =
!> <E_pq E_rs> - delta_qr D_ps) of the current CI vector, for the RDM-only spatial-entropy rotation
real(kind=wp), allocatable :: SpD(:,:), SpG(:,:,:,:)
!> wall time (s) of the SHANnon steps inside the macro-iterations
real(kind=wp) :: TShan = Zero
!> CITRuncation: numbers of CSFs of the truncated CI tests (Shannon_Trunc)
integer(kind=iwp), allocatable :: TrN(:)
!> CITRuncation: rotated CI vector (file order) and rotation of the ShaOrb optimum
real(kind=wp), allocatable :: CISha(:), USha(:)

public :: Shan_Pairs, Shan_Sort_Desc, Shan_xln, Shan_xlnx
public :: CISha, CMOTrk, EntBrief, EntNO, EPrev, F99, F999, HaveTrk, MaskDef, MaskThr, nMon, ResetQN, Shannon_Print, &
          Shannon_Record, &
          ShanMode, SpD, SpG, Started, StepStat, TrackOnly, TrkConv, TrN, TShan, USha

contains

!> Record the CI vector CI (file order) of macro-iteration Iter.
subroutine Shannon_Record(iState,ISYCI,CI,nConf,Iter,Tag)
  integer(kind=iwp), intent(in) :: iState, ISYCI, nConf, Iter
  real(kind=wp), intent(in) :: CI(nConf)
  character(len=*), intent(in) :: Tag
  integer(kind=iwp) :: iC, it(4), Lev, nLev, n99
  real(kind=wp) :: rNorm, H, w, cum
  integer(kind=iwp), allocatable :: ICS(:)
  real(kind=wp), allocatable :: Wt(:,:), W2(:)
  if (nMon >= MxMon) return
  nLev = CI_Lib_Space(iState)%nLev
  call mma_allocate(ICS,max(1,nLev),Label='ICS')
  call mma_allocate(Wt,[0,3],[1,max(1,nLev)],Label='Wt')
  call mma_allocate(W2,nConf,Label='W2')
  rNorm = sum(CI(:)**2)
  Wt(:,:) = Zero
  H = Zero
  it(:) = 1
  do iC=1,nConf
    call CI_Walk_Next(iState,ISYCI,it,ICS)
    w = CI(iC)**2/rNorm
    W2(iC) = w
    if (w > WZero) H = H-w*log(w)
    do Lev=1,nLev
      Wt(ICS(Lev),Lev) = Wt(ICS(Lev),Lev)+w
    end do
  end do
  nMon = nMon+1
  MonIter(nMon) = Iter
  MonTag(nMon) = Tag
  MonVal(1,nMon) = -sum(merge(Wt*log(max(Wt,WTiny)),Zero,Wt > WZero))
  MonVal(2,nMon) = H
  call Shan_Sort_Desc(nConf,W2)
  cum = Zero
  n99 = nConf
  do iC=1,nConf
    cum = cum+W2(iC)
    if (cum >= F99) then
      n99 = iC
      exit
    end if
  end do
  MonN99(nMon) = n99
  call mma_deallocate(W2)
  call mma_deallocate(Wt)
  call mma_deallocate(ICS)
end subroutine Shannon_Record

subroutine Shannon_Print()
  integer(kind=iwp) :: i
  if (nMon == 0) return
  write(u6,*)
  write(u6,'(6X,A)') 'SHANnon: compactness of the CI vector along the CASSCF macro-iterations'
  write(u6,'(6X,A)') '(each in the orbitals of its own iteration; N99 = number of CSFs for 99 % of the weight)'
  write(u6,'(6X,A)') ' Iter      I_tot(CSF)        H(CSF)      N99   orbitals (I_tot before the tracking step, max angle;'
  write(u6,'(6X,A)') '                                                  +x: exchanges tested, near convergence)'
  do i=1,nMon
    write(u6,'(6X,I5,2F16.8,I9,3X,A)') MonIter(i),MonVal(1,i),MonVal(2,i),MonN99(i),trim(MonTag(i))
  end do
  write(u6,'(6X,A,F12.1)') 'wall time of the SHANnon steps in the macro-iterations (s):',TShan
  nMon = 0
end subroutine Shannon_Print

subroutine Shan_Sort_Desc(n,A)
  integer(kind=iwp), intent(in) :: n
  real(kind=wp), intent(inout) :: A(n)
  integer(kind=iwp) :: i
  real(kind=wp) :: x
  do i=n/2,1,-1
    call Sift(n,A,i,n)
  end do
  do i=n,2,-1
    x = A(1)
    A(1) = A(i)
    A(i) = x
    call Sift(n,A,1,i-1)
  end do
end subroutine Shan_Sort_Desc

! min-heap sift (gives descending order after the sort)
subroutine Sift(n,A,iTop,iEnd)
  integer(kind=iwp), intent(in) :: n, iTop, iEnd
  real(kind=wp), intent(inout) :: A(n)
  integer(kind=iwp) :: i, j
  real(kind=wp) :: x
  i = iTop
  x = A(i)
  do
    j = 2*i
    if (j > iEnd) exit
    if ((j < iEnd) .and. (A(j+1) < A(j))) j = j+1
    if (A(j) >= x) exit
    A(i) = A(j)
    i = j
  end do
  A(i) = x
end subroutine Sift

!> The energy-invariant rotations of the active orbitals (levels 1..nLev of the CI space iState): for each level
!> its symmetry SymA, its orbital number in the symmetry block OrbA (frozen and inactive included) and its RAS/GAS
!> space Part; nPair: the number of level pairs in the same symmetry and the same space.
subroutine Shan_Pairs(iState,nLev,SymA,OrbA,Part,nPair)
  use CI_Input, only: iDoGas, NGAS, NGSSH, NRS1, NRS2
  use Orbital_Spaces, only: NFRO, NISH
  use Molcas, only: MxSym
  integer(kind=iwp), intent(in) :: iState, nLev
  integer(kind=iwp), intent(out) :: SymA(nLev), OrbA(nLev), Part(nLev), nPair
  integer(kind=iwp) :: iA, iP, iSym, jA, jP, kAct(MxSym)
  kAct(:) = 0
  do iA=1,nLev
    iSym = CI_Lib_Space(iState)%ISm(CI_Lib_Space(iState)%Level(iA))
    kAct(iSym) = kAct(iSym)+1
    SymA(iA) = iSym
    OrbA(iA) = NFRO(iSym)+NISH(iSym)+kAct(iSym)
    if (iDoGas) then
      Part(iA) = NGAS
      jP = 0
      do iP=1,NGAS
        jP = jP+NGSSH(iP,iSym)
        if (kAct(iSym) <= jP) then
          Part(iA) = iP
          exit
        end if
      end do
    else if (kAct(iSym) <= NRS1(iSym)) then
      Part(iA) = 1
    else if (kAct(iSym) <= NRS1(iSym)+NRS2(iSym)) then
      Part(iA) = 2
    else
      Part(iA) = 3
    end if
  end do
  nPair = 0
  do iA=2,nLev
    do jA=1,iA-1
      if ((SymA(iA) == SymA(jA)) .and. (Part(iA) == Part(jA))) nPair = nPair+1
    end do
  end do
end subroutine Shan_Pairs

!> ln(x), zero for x <= WZero (x ln x -> 0 and dw = 0 there).
pure function Shan_xln(x)
  real(kind=wp) :: Shan_xln
  real(kind=wp), intent(in) :: x
  if (x > WZero) then
    Shan_xln = log(x)
  else
    Shan_xln = Zero
  end if
end function Shan_xln

!> x ln(x), zero for x <= WZero.
pure function Shan_xlnx(x)
  real(kind=wp) :: Shan_xlnx
  real(kind=wp), intent(in) :: x
  if (x > WZero) then
    Shan_xlnx = x*log(x)
  else
    Shan_xlnx = Zero
  end if
end function Shan_xlnx

end module Shannon_Monitor
