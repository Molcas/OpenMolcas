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

subroutine Mk_Union_acCD(iCnttp,ABS_Name,BasLib,LuRd)
!***********************************************************************
!                                                                      *
!    Objective: generate the aCD auxiliary basis of the valence        *
!               basis set iCnttp from the products of the union of its *
!               shells and those of its F12 auxiliary basis (ABS)      *
!               (GATEWAY keyword ABSCholesky), so that the RI basis    *
!               also spans occupied x CABS products (F12 density       *
!               fitting).                                              *
!                                                                      *
!    The ABS (Atom.<ABS_Name>) is read into a temporary dbsc, and a    *
!    temporary valence-like dbsc with the merged shells (unique        *
!    exponents per angular momentum, OBS and ABS contractions side by  *
!    side) is passed to Mk_aCD_acCD_Shells; the auxiliary sets it      *
!    generates are then attached to iCnttp and the two temporary dbsc  *
!    are removed from the list (their shells stay unused in Shells).   *
!    The ABS proper is attached later by Mk_ABS_Shells, as usual.      *
!                                                                      *
! Called from: Mk_RICD_Shells                                          *
!                                                                      *
!***********************************************************************

use Basis_Info, only: dbsc, Distinct_Basis_set_centers, Extend_Shells, Max_Shells, nCnttp, Shells
use Sizes_of_Seward, only: S
use Real_Spherical, only: Sphere, Sphere_Free
use Gateway_Info, only: UnNorm
use Gateway_global, only: ExtBasDir
use Molcas, only: Mxdbsc
use RICD_Info, only: Do_acCD_Basis
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: iCnttp, LuRd
character(len=*), intent(in) :: ABS_Name, BasLib
integer(kind=iwp) :: BasisTypes(4), i, iABS, iShll, iSrc, iT, j, jShll, k, l, lMax, lSTDINP, nB, nBs, nE, nEs, nOld, Src(2)
logical(kind=iwp) :: acCD_Save, Found, Hit
character(len=256) :: Fname
character(len=180) :: Ref(2)
character(len=80) :: atom, btype
type(Distinct_Basis_set_centers) :: Empty
integer(kind=iwp), allocatable :: Map(:)
real(kind=wp), allocatable :: E(:)
character(len=180), allocatable :: STDINP(:)

nOld = nCnttp

! temporary copy of the ABS of this atom (as in Mk_ABS_Shells)
iABS = nCnttp+1
iT = nCnttp+2
if (iT > Mxdbsc) then
  call WarningMessage(2,'Mk_Union_acCD: Increase Mxdbsc')
  call Abend()
end if
Hit = .true.
call Decode(dbsc(iCnttp)%Bsl_old,atom,1,Hit)
Hit = .true.
call Decode(dbsc(iCnttp)%Bsl_old,btype,2,Hit)
call mma_allocate(STDINP,2,label='STDINP')
lSTDINP = 0
BasisTypes(:) = 0
dbsc(iABS) = Empty
if (ABS_Name == '*') then
  ! default: the OptRI set of the valence basis (keyword F12)
  dbsc(iABS)%Bsl = trim(atom)//'.'//trim(btype)//'-OPTRI'
else
  dbsc(iABS)%Bsl = trim(atom)//'.'//trim(ABS_Name)
end if
do i=len_trim(dbsc(iABS)%Bsl,kind=iwp)+1,80
  dbsc(iABS)%Bsl(i:i) = '.'
end do
call UpCase(dbsc(iABS)%Bsl)
dbsc(iABS)%Bsl_old = dbsc(iABS)%Bsl
Fname = BasLib
iShll = S%Mx_Shll-1
jShll = iShll
nCnttp = iABS
call GetBS(Fname,dbsc(iABS)%Bsl,iShll,Ref,UnNorm,LuRd,BasisTypes,STDINP,lSTDINP,.false.,.true.,ExtBasDir)
call mma_deallocate(STDINP)
Shells(jShll+1)%Transf = .false.
Shells(jShll+1)%Prjct = .false.
Shells(jShll+2)%Transf = .false.
Shells(jShll+2)%Prjct = .false.
do i=jShll+1,iShll
  Shells(i)%nBasis = Shells(i)%nBasis_c
  call mma_deallocate(Shells(i)%pCff)
  call mma_allocate(Shells(i)%pCff,Shells(i)%nExp,Shells(i)%nBasis,Label='pCff')
  Shells(i)%pCff(:,:) = Shells(i)%Cff_c(:,:,1)
end do
S%Mx_Shll = iShll+1
Max_Shells = S%Mx_Shll

lMax = max(dbsc(iCnttp)%nVal,dbsc(iABS)%nVal)-1
! the ABS may carry higher angular momenta than the OBS: the spherical
! transformation and the Rys/Hermite tables (set up by Mk_RICD_Shells_Union
! for the OBS) must cover the union, else the aCD integrals need more roots
! than the tables hold
if (lMax > S%iAngMx) then
  S%iAngMx = lMax
  call Sphere_Free()
  call Sphere(S%iAngMx)
  call CloseR()
  call SetUp_RW(.true.,0)
end if

! temporary dbsc on the centres of iCnttp
dbsc(iT) = Empty
dbsc(iT)%Bsl = trim(atom)//'.'//trim(btype)//'+ABS'
do i=len_trim(dbsc(iT)%Bsl,kind=iwp)+1,80
  dbsc(iT)%Bsl(i:i) = '.'
end do
dbsc(iT)%Bsl_old = dbsc(iT)%Bsl
dbsc(iT)%AtmNr = dbsc(iCnttp)%AtmNr
dbsc(iT)%aCD_Thr = dbsc(iCnttp)%aCD_Thr
dbsc(iT)%pChrg = dbsc(iCnttp)%pChrg
dbsc(iT)%Fixed = dbsc(iCnttp)%Fixed
dbsc(iT)%fMass = dbsc(iCnttp)%fMass
dbsc(iT)%Charge = Zero
dbsc(iT)%mdci = dbsc(iCnttp)%mdci
dbsc(iT)%nCntr = dbsc(iCnttp)%nCntr
dbsc(iT)%Coor => dbsc(iCnttp)%Coor(1:3,1:dbsc(iCnttp)%nCntr)
dbsc(iT)%iVal = iShll+1
dbsc(iT)%nVal = lMax+1
dbsc(iT)%nShells = lMax+1

! merged shells
do l=0,lMax
  iShll = iShll+1
  if (iShll > size(Shells,kind=iwp)) call Extend_Shells()
  Src(1) = 0
  Src(2) = 0
  if (l < dbsc(iCnttp)%nVal) Src(1) = dbsc(iCnttp)%iVal+l
  if (l < dbsc(iABS)%nVal) Src(2) = dbsc(iABS)%iVal+l
  ! unique exponents
  nE = 0
  do k=1,2
    if (Src(k) > 0) nE = nE+Shells(Src(k))%nExp
  end do
  call mma_allocate(E,max(nE,1),label='E')
  nE = 0
  nB = 0
  do k=1,2
    iSrc = Src(k)
    if (iSrc == 0) cycle
    if (Shells(iSrc)%nExp*Shells(iSrc)%nBasis_c == 0) cycle
    nB = nB+Shells(iSrc)%nBasis_c
    do i=1,Shells(iSrc)%nExp
      Found = .false.
      do j=1,nE
        if (abs(E(j)-Shells(iSrc)%Expn(i)) <= 1.0e-10_wp*E(j)) Found = .true.
      end do
      if (.not. Found) then
        nE = nE+1
        E(nE) = Shells(iSrc)%Expn(i)
      end if
    end do
  end do
  Shells(iShll)%nExp = nE
  Shells(iShll)%nBasis = nB
  Shells(iShll)%nBasis_c = nB
  Shells(iShll)%Aux = .false.
  Shells(iShll)%ABS = .false.
  Shells(iShll)%Transf = .true.
  Shells(iShll)%Prjct = .true.
  if (allocated(Shells(iShll)%Expn)) call mma_deallocate(Shells(iShll)%Expn)
  if (allocated(Shells(iShll)%Cff_c)) call mma_deallocate(Shells(iShll)%Cff_c)
  if (allocated(Shells(iShll)%Cff_p)) call mma_deallocate(Shells(iShll)%Cff_p)
  if (allocated(Shells(iShll)%pCff)) call mma_deallocate(Shells(iShll)%pCff)
  call mma_allocate(Shells(iShll)%Expn,nE,label='Exp')
  call mma_allocate(Shells(iShll)%Cff_c,nE,nB,2,label='Cff_c')
  call mma_allocate(Shells(iShll)%Cff_p,nE,nE,2,label='Cff_p')
  call mma_allocate(Shells(iShll)%pCff,nE,nB,label='pCff')
  Shells(iShll)%Expn(:) = E(1:nE)
  Shells(iShll)%Cff_c(:,:,:) = Zero
  Shells(iShll)%Cff_p(:,:,:) = Zero
  Shells(iShll)%pCff(:,:) = Zero
  nB = 0
  Found = .false.
  do k=1,2
    iSrc = Src(k)
    if (iSrc == 0) cycle
    nEs = Shells(iSrc)%nExp
    nBs = Shells(iSrc)%nBasis_c
    if (nEs*nBs == 0) cycle
    ! the spherical/cartesian choice must agree
    if (Found .and. ((Shells(iShll)%Transf .neqv. Shells(iSrc)%Transf) .or. (Shells(iShll)%Prjct .neqv. Shells(iSrc)%Prjct))) then
      call WarningMessage(2,'Mk_Union_acCD: OBS and ABS differ in spherical/cartesian functions')
      call Abend()
    end if
    Shells(iShll)%Transf = Shells(iSrc)%Transf
    Shells(iShll)%Prjct = Shells(iSrc)%Prjct
    Found = .true.
    call mma_allocate(Map,nEs,label='Map')
    do i=1,nEs
      Map(i) = 0
      do j=1,nE
        if (abs(E(j)-Shells(iSrc)%Expn(i)) <= 1.0e-10_wp*E(j)) then
          Map(i) = j
          exit
        end if
      end do
    end do
    do j=1,nBs
      do i=1,nEs
        Shells(iShll)%Cff_c(Map(i),nB+j,:) = Shells(iSrc)%Cff_c(i,j,:)
        Shells(iShll)%pCff(Map(i),nB+j) = Shells(iSrc)%pCff(i,j)
      end do
    end do
    ! primitive normalization (diagonal)
    do j=1,nEs
      do i=1,nEs
        if ((i /= j) .and. any(Shells(iSrc)%Cff_p(i,j,:) /= Zero)) then
          call WarningMessage(2,'Mk_Union_acCD: non-diagonal primitive coefficients')
          call Abend()
        end if
      end do
      Shells(iShll)%Cff_p(Map(j),Map(j),:) = Shells(iSrc)%Cff_p(j,j,:)
    end do
    call mma_deallocate(Map)
    nB = nB+nBs
  end do
  call mma_deallocate(E)
end do
S%Mx_Shll = iShll+1
Max_Shells = S%Mx_Shll
nCnttp = iT

! aCD: the primitive compaction of acCD assumes that the contracted
! products do not outnumber the one-centre primitive products, which
! fails for OBS+ABS (many contractions over shared exponents)
acCD_Save = Do_acCD_Basis
! AO offsets (kOffAO) of the new shells
call Setup_OffAO()
Do_acCD_Basis = .false.
call Mk_aCD_acCD_Shells(iT,.false.)
Do_acCD_Basis = acCD_Save

! attach the generated sets to iCnttp and remove the two temporary dbsc
do k=iT+1,nCnttp
  dbsc(k)%Parent_iCnttp = iCnttp
  dbsc(k-2) = dbsc(k)
end do
dbsc(nCnttp-1) = Empty
dbsc(nCnttp) = Empty
nCnttp = nCnttp-2
write(u6,'(1x,a,a,a,i3,a)') 'ABSCholesky: RI basis for ',trim(atom),' generated (aCD) from OBS+ABS products (',nCnttp-nOld, &
                            ' sets)'

end subroutine Mk_Union_acCD
