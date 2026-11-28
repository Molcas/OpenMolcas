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
!----------------------------------------------------------------------*
!                                                                      *
!     Define the vocabulary (ComTab) :                                 *
!                                                                      *
!     Command        1st Subcom.  2nd Subcom.  Parameters              *
!     TITL              --           --        Text (10*72 Characters) *
!     FFPT             DIPO         COMP       X=xx,Y=yy,Z=zz          *
!                      EFLD         COMP       X=xx,Y=yy,Z=zz          *
!                                   ORIG       N=i,X=xx,Y=yy,Z=zz      *
!                      QUDR         COMP       XX=xx,YY=yy,ZZ=zz       *
!                                              XY=xy,XZ=xz,YZ=yz,RR=rr *
!                                   ORIG       N=i,X=xx,Y=yy,Z=zz      *
!                      OCTU         COMP       XXX=xxx,XYY=xyy,XZZ=xzz *
!                                              XXY=xxy,YYY=yyy,YZZ=yzz *
!                                              XXZ=xxz,YYZ=yyz,ZZZ=zzz *
!                                              XYZ=xyz                 *
!                                   ORIG       N=i,X=xx,Y=yy,Z=zz      *
!                      EFGR         COMP       XX=xx,YY=yy,ZZ=zz       *
!                                              XY=xy,XZ=xz,YZ=yz,RR=rr *
!                                   ORIG       N=i,X=xx,Y=yy,Z=zz      *
!                      RELA          --        W=ww                    *
!     END               --           --        --                      *
!                                                                      *
!     Define also the command read control tables:                     *
!     ComCtl : Count the number of entries for each hierarchy          *
!              level of the vocabulary                                 *
!     ComStk : flag for each command which has been entered            *
!     ComVal : parameter values read in                                *
!                                                                      *
!----------------------------------------------------------------------*

module FFPT_global

use Molcas, only: MxSym
use Definitions, only: wp, iwp

implicit none
private

!----------------------------------------------------------------------*
!                                                                      *
!     Allocate space to store general perturbation labels, components  *
!     and weights                                                      *
!     gLblN : general label name                                       *
!     gLblW : general label weight                                     *
!     gLblC : general label component                                  *
!                                                                      *
!----------------------------------------------------------------------*
!                                                                      *
!     Define the length of the recognition area for:                   *
!     Commands, 1st level - and 2nd level subcommands                  *
!     lCom, lSub, lParm                                                *
!                                                                      *
!----------------------------------------------------------------------*
!                                                                      *
!     Allocate space to store the title                                *
!     Title                                                            *
!                                                                      *
!----------------------------------------------------------------------*
!                                                                      *
!     Allocate space to store the header of the one-electron           *
!     integral file.                                                   *
!     Header                                                           *
!                                                                      *
!----------------------------------------------------------------------*
!     An input vector for the SELEctive keyword.                       *
!     iSelection                                                       *
!----------------------------------------------------------------------*

integer(kind=iwp), parameter :: lCom = 4, lParm = 3, lSub = 4, mxLbl = 20, MxParm = 10, MxSub1 = 6, MxSub2 = 2, MxTitL = 10, &
                                nCom = 5

integer(kind=iwp) :: ComCtl(nCom,0:MxSub1,0:MxSub2), gLblC(mxLbl), mLbl, mTit, nAtoms, nBas(MxSym), nSets, nSym
real(kind=wp) :: ComVal(nCom,0:MxSub1,0:MxSub2,0:MxParm), gLblW(mxLbl), TranCoo(3)
logical(kind=iwp) :: ComStk(nCom,0:MxSub1,0:MxSub2,0:MxParm), LCumulate
character(len=72) :: Title(MxTitL)
character(len=8) :: gLblN(mxLbl)
character(len=4) :: ComTab(nCom,0:MxSub1,0:MxSub2,0:MxParm)
character :: Header(144)
integer(kind=iwp), allocatable :: iSelection(:,:)
real(kind=wp), allocatable :: Coor(:,:)
logical(kind=iwp), allocatable :: Atoms(:), Bonds(:,:)

public :: Atoms, Bonds, Cleanup, ComCtl, ComStk, ComTab, ComVal, Coor, gLblC, gLblN, gLblW, Header, iSelection, LCumulate, mLbl, &
          mTit, MxLbl, MxTitL, nAtoms, nBas, nCom, nSets, nSym, Title, TranCoo

contains

subroutine Cleanup()
  use stdalloc, only: mma_deallocate
  call mma_deallocate(Coor,safe='*')
  call mma_deallocate(iSelection,safe='*')
  call mma_deallocate(Atoms,safe='*')
  call mma_deallocate(Bonds,safe='*')
end subroutine Cleanup

end module FFPT_global
