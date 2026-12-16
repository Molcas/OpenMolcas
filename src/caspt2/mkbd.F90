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
! Copyright (C) 1998, Per Ake Malmqvist                                *
!***********************************************************************
!--------------------------------------------*
! 1998  PER-AAKE MALMQUIST                   *
! DEPARTMENT OF THEORETICAL CHEMISTRY        *
! UNIVERSITY OF LUND                         *
! SWEDEN                                     *
!--------------------------------------------*

subroutine MKBD(DREF,NDREF,PREF,NPREF,FD,FP)

use Index_Functions, only: iTri, nTri_Elem
use SUPERINDEX, only: MTU
use EQSOLV, only: IDBMAT, IDSMAT
use caspt2_global, only: ipea_shift, LUSBT
use caspt2_module, only: EASUM, EPSA, NASHT, NINDEP, NSYM, NTU, NTUES
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Two, Four, Half
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: NDREF, NPREF
real(kind=wp), intent(in) :: DREF(NDREF), PREF(NPREF), FD(NDREF), FP(NPREF)
integer(kind=iwp) :: I, IB11, IB12, IB21, IB22, ID, IDIAG, IDISK, IDS, IDT, IDU, IP, ISYM, ITABS, ITU, ITU2, ITUABS, IUABS, IUTP, &
                     IUYP, IXABS, IXTP, IXY, IXY2, IXYABS, IXYP, IYABS, NAS, NAS2, NBD, NIN
real(kind=wp) :: B11, B22, DUY, ET, ETX, EX, FUY
real(kind=wp), allocatable :: BD(:), S(:), SD(:)

! Set up the matrix BD(tuP,xyQ),P and Q are 1 or 2,
! Formulae used:
!    BD(tu1,xy1)=
!      2*Futxy + 2*(Ex+Et-A)*Gutxy + 2*dxt (Fuy + (Et-A)*Duy)
!    BD(tu2,xy1)= -BD(tu1,xy1)/2
!    BD(tu2,xy2)=
!       -Fxtuy - (Ex+Et-A)*Gxtuy + 2*dxt (Fuy + (Ex-A)*Duy)
! where A=EASUM=Sum(w) of (Ew*Dww)

! Loop over superindex symmetry.
do ISYM=1,NSYM
  NIN = NINDEP(ISYM,5)
  if (NIN == 0) cycle
  NAS = NTU(ISYM)
  NBD = nTri_Elem(2*NAS)
  if (NBD > 0) then
    call mma_allocate(BD,NBD,Label='BD')
    !GG.Nov03  Load in SD the diagonal elements of SD matrix:
    NAS2 = 2*NAS
    call mma_allocate(S,NBD,Label='S')
    call mma_allocate(SD,NAS2,Label='SD')
    IDS = IDSMAT(ISYM,5)
    call DDAFILE(LUSBT,2,S,NBD,IDS)
    IDIAG = 0
    do I=1,NAS2
      IDIAG = IDIAG+I
      SD(I) = S(IDIAG)
    end do
    call mma_deallocate(S)
    !GG End
  end if
  do ITU=1,NAS
    ITU2 = ITU+NAS
    ITUABS = ITU+NTUES(ISYM)
    ITABS = MTU(1,ITUABS)
    IUABS = MTU(2,ITUABS)
    ET = EPSA(ITABS)
    do IXY=1,ITU
      IXY2 = IXY+NAS
      IXYABS = IXY+NTUES(ISYM)
      IXABS = MTU(1,IXYABS)
      IYABS = MTU(2,IXYABS)
      EX = EPSA(IXABS)
      IB11 = iTri(ITU,IXY)
      IB21 = iTri(ITU2,IXY)
      IB12 = iTri(ITU,IXY2)
      IB22 = iTri(ITU2,IXY2)
      IUTP = IUABS+NASHT*(ITABS-1)
      IXYP = IXABS+NASHT*(IYABS-1)
      IP = iTri(IUTP,IXYP)
      ETX = ET+EX
      B11 = Four*(FP(IP)+(ETX-EASUM)*PREF(IP))
      IXTP = IXABS+NASHT*(ITABS-1)
      IUYP = IUABS+NASHT*(IYABS-1)
      IP = iTri(IXTP,IUYP)
      B22 = -Two*(FP(IP)+(ETX-EASUM)*PREF(IP))
      if (IXABS == ITABS) then
        ID = iTri(IUABS,IYABS)
        FUY = FD(ID)
        DUY = DREF(ID)
        B11 = B11+Two*(FUY+(ET-EASUM)*DUY)
        B22 = B22+Two*(FUY+(EX-EASUM)*DUY)
      end if
      BD(IB11) = B11
      BD(IB21) = -Half*B11
      BD(IB12) = -Half*B11
      BD(IB22) = B22
      !GG.Nov03
      if (ITU == IXY) then
        IDT = nTri_Elem(ITABS)
        IDU = nTri_Elem(IUABS)
        BD(IB11) = BD(IB11)+ipea_shift*Half*(Two-DREF(IDU)+DREF(IDT))*SD(ITU)
        BD(IB22) = BD(IB22)+ipea_shift*Half*(Two-DREF(IDU)+DREF(IDT))*SD(ITU+NAS)
      end if
      !GG End
    end do
  end do

  ! Write to disk
  if ((NBD > 0) .and. (NINDEP(ISYM,5) > 0)) then
    IDISK = IDBMAT(ISYM,5)
    call DDAFILE(LUSBT,1,BD,NBD,IDISK)
    call mma_deallocate(BD)
    !GG.Nov03 DisAlloc SD
    call mma_deallocate(SD)
    !GG End
  end if
end do

end subroutine MKBD
