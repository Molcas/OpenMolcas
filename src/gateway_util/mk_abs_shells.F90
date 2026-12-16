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

subroutine Mk_ABS_Shells(ABS_Name,BasLib,LuRd)
!***********************************************************************
!                                                                      *
!    Objective: add the F12 auxiliary basis set (ABS), from which the  *
!               CABS is constructed, to every valence basis set.       *
!                                                                      *
!    For each valence dbsc with label  Atom.xxx  the set               *
!    Atom.<ABS_Name>.....  is read from the basis library (or BASDIR)  *
!    and attached to the same centres, as done for RI auxiliary sets   *
!    in Mk_RI_Shells: the ABS dbsc has no nuclear charge, points to    *
!    the coordinates of its parent dbsc (Parent_iCnttp, mdci) and has  *
!    Aux = ABS = .true.; its shells have ABS = .true. but Aux = .false.*
!    so that they pair like valence shells in the integral codes.      *
!                                                                      *
! Called from: RdCtl_Seward                                            *
!                                                                      *
! Calling    : GetBS                                                   *
!                                                                      *
!***********************************************************************

use Basis_Info, only: dbsc, Max_Shells, nCnttp, Shells
use Sizes_of_Seward, only: S
use Gateway_Info, only: UnNorm
use Gateway_global, only: ExtBasDir
use PrintLevel, only: nPrint, Show
use Molcas, only: MxAtom, Mxdbsc
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: iwp, u6

implicit none
character(len=*), intent(in) :: ABS_Name, BasLib
integer(kind=iwp), intent(in) :: LuRd
integer(kind=iwp) :: BasisTypes(4), i, iCnttp, iSh, iShll, jShll, lAng, lSTDINP, mCnttp, n, nCnt
logical(kind=iwp) :: Hit
character(len=256) :: Fname
character(len=180) :: Ref(2)
character(len=80) :: atom, btype
character(len=180), allocatable :: STDINP(:)

call mma_allocate(STDINP,MxAtom*2,label='STDINP')
lSTDINP = 0
BasisTypes(:) = 0

iShll = S%Mx_Shll-1
mCnttp = nCnttp

do iCnttp=1,mCnttp
  ! only genuine valence basis sets get an ABS
  if (dbsc(iCnttp)%Aux .or. dbsc(iCnttp)%Frag .or. dbsc(iCnttp)%pChrg .or. (dbsc(iCnttp)%nVal == 0)) cycle

  nCnttp = nCnttp+1
  if (nCnttp > Mxdbsc) then
    call WarningMessage(2,'Error in Mk_ABS_Shells')
    write(u6,*) 'Mk_ABS_Shells: Increase Mxdbsc'
    call Abend()
  end if

  ! Label of the ABS: Atom.ABS_Name.....
  Hit = .true.
  call Decode(dbsc(iCnttp)%Bsl_old,atom,1,Hit)
  if (ABS_Name == '*') then
    ! default: the OptRI set of the valence basis (keyword F12)
    Hit = .true.
    call Decode(dbsc(iCnttp)%Bsl_old,btype,2,Hit)
    dbsc(nCnttp)%Bsl = trim(atom)//'.'//trim(btype)//'-OPTRI'
  else
    dbsc(nCnttp)%Bsl = trim(atom)//'.'//trim(ABS_Name)
  end if
  n = len_trim(dbsc(nCnttp)%Bsl,kind=iwp)
  do i=n+1,80
    dbsc(nCnttp)%Bsl(i:i) = '.'
  end do
  call UpCase(dbsc(nCnttp)%Bsl)
  dbsc(nCnttp)%Bsl_old = dbsc(nCnttp)%Bsl
  Fname = BasLib

  if (Show .and. (nPrint(2) >= 6)) then
    write(u6,*)
    write(u6,'(1X,A,I5,A,A)') 'ABS Basis Set ',nCnttp,' Label: ',trim(dbsc(nCnttp)%Bsl)
  end if

  jShll = iShll
  call GetBS(Fname,dbsc(nCnttp)%Bsl,iShll,Ref,UnNorm,LuRd,BasisTypes,STDINP,lSTDINP,.false.,.true.,ExtBasDir)

  dbsc(nCnttp)%Aux = .true.
  dbsc(nCnttp)%ABS = .true.
  dbsc(nCnttp)%Charge = Zero
  dbsc(nCnttp)%ECP = dbsc(nCnttp)%nPrj+dbsc(nCnttp)%nSRO+dbsc(nCnttp)%nSOC+dbsc(nCnttp)%nPP+dbsc(nCnttp)%nM1+dbsc(nCnttp)%nM2 /= 0
  if (dbsc(nCnttp)%ECP) then
    call WarningMessage(2,'Mk_ABS_Shells: the ABS must not contain ECP data: '//trim(dbsc(nCnttp)%Bsl))
    call Abend()
  end if

  lAng = dbsc(nCnttp)%nVal-1
  S%iAngMx = max(S%iAngMx,lAng)
  ! No transformation needed for s and p shells
  Shells(jShll+1)%Transf = .false.
  Shells(jShll+1)%Prjct = .false.
  Shells(jShll+2)%Transf = .false.
  Shells(jShll+2)%Prjct = .false.
  dbsc(nCnttp)%pChrg = dbsc(iCnttp)%pChrg
  dbsc(nCnttp)%Fixed = dbsc(iCnttp)%Fixed
  dbsc(nCnttp)%Parent_iCnttp = iCnttp
  dbsc(nCnttp)%nShells = dbsc(nCnttp)%nVal

  do iSh=jShll+1,iShll
    Shells(iSh)%nBasis = Shells(iSh)%nBasis_c
    call mma_deallocate(Shells(iSh)%pCff)
    call mma_allocate(Shells(iSh)%pCff,Shells(iSh)%nExp,Shells(iSh)%nBasis,Label='pCff')
    Shells(iSh)%pCff(:,:) = Shells(iSh)%Cff_c(:,:,1)
    Shells(iSh)%Aux = .false.
    Shells(iSh)%ABS = .true.
  end do

  ! Same centres as the parent: share mdci and point to its coordinates
  nCnt = dbsc(iCnttp)%nCntr
  dbsc(nCnttp)%nCntr = nCnt
  dbsc(nCnttp)%mdci = dbsc(iCnttp)%mdci
  dbsc(nCnttp)%Coor => dbsc(iCnttp)%Coor(1:3,1:nCnt)

  S%Mx_Shll = iShll+1
  Max_Shells = S%Mx_Shll
end do

call mma_deallocate(STDINP)

end subroutine Mk_ABS_Shells
