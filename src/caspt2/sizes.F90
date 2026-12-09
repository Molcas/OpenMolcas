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
! Copyright (C) 1994, Per Ake Malmqvist                                *
!***********************************************************************
!--------------------------------------------*
! 1994  PER-AAKE MALMQUIST                   *
! DEPARTMENT OF THEORETICAL CHEMISTRY        *
! UNIVERSITY OF LUND                         *
! SWEDEN                                     *
!--------------------------------------------*

subroutine SIZES()

use CI_Lib_Info, only: CI_Lib_Space
use Index_Functions, only: nTri_Elem, nTri3_Elem
use Symmetry_Info, only: Mul
#ifdef _MOLCAS_MPP_
use Para_Info, only: Is_Real_Par
#endif
use PrintLevel, only: USUAL
use SUPERINDEX, only: SUPINI
use Cholesky, only: NumCho
use ChoCASPT2, only: iALGO
use Case_Pairs, only: Cpl_Block, Cpl_N1
use EQSOLV, only: IFCOUP, NLIST, NLSTOT
use caspt2_global, only: do_csf, do_grad, do_lindep, do_nac, if_equalW, if_invar, if_invaria, if_SSDM, ipea_shift, iPrGlb, &
                         nAmp_OLagNS, NCMO, NTAT, NTORB
use Orbital_Spaces, only: nAsh
use caspt2_module, only: HZero, IfChol, IfDW, IfMSCoup, IfProp, IfRMS, IfXMS, iSCF, MaxIt, MxCI, nAshT, nASup, nBasT, nBSqT, &
                         nBTri, nCases, nConf, nDelT, nFroT, nG1, nG2, nG3Tot, nIMx, nInDep, nISh, nIshT, nISup, nOrb, nOSqT, &
                         nOTri, nSMx, nSsh, nSshT, nState, nSym, nTGTU, nTU, nTUV, Zeta
use SC_NEVPT2, only: SC_Prop
#ifdef _DEBUGPRINT_
use caspt2_module, only: NAMX
#endif
use stdalloc, only: mma_MaxDBLE
use Constants, only: Zero, Half
use Definitions, only: wp, iwp, u6

implicit none
#include "warnings.h"
integer(kind=iwp) :: ICASE, ICASE1, ICASE2, ISL1, ISL2, ISL3, ISYM, ISYM1, ISYM2, M, M11, M12, M21, M22, MAXAIS, MEMBASE, MINBUF, &
                     MINPIQK, MMX, MRHS, MXLeft, MXLFT, N, NAS, NAS1, NAS2, NBOTTOM, NCH, nCLag, NCX, NDD, nDens, NEED, NEED0, &
                     NFIA, NFIT, NFTA, NG02, NG10, NG12, NG20, NG30, NGARR, ngrad, ngrad1, ngrad10, ngrad11, ngrad2, ngrad2_1, &
                     ngrad2_2, ngrad3, ngrad4, ngrad5, ngrad6, ngrad6_1, ngrad6_2, ngrad6_3, ngrad6_4, ngrad7, ngrad7_1, ngrad7_2, &
                     ngrad8, ngrad9, NIN, NIN1, NIN2, NIS, NIS1, NIS2, NMKRHS, nMS_Res, NMX, NNEVE4, nOcc, nOLag, nOLagFro4, &
                     nOMax, NPLBUF, NPoly, nPrp, nPrp1, nPrp2, nRHSP, nSgm1, nSgm2, nSigma, nSigma_inner, nSigma_outer, NSLag, &
                     nTG1, nTG2, nTG3, NumChT, nV, nVCUtil, nWLag, NX, NXA, NXS
real(kind=wp) :: XX, YY
integer(kind=iwp), parameter :: iState = 1, Magic = 119000
integer(kind=iwp), external :: iParDiv

! Available workspace right now:
call mma_MaxDBLE(MXLEFT)
! 250000 words margin, for various purposes.
NBOTTOM = 250000
! POLY package:
! MINBUF=Min acceptable nr of buffers in POLY3 for efficiency.
MINBUF = 1
NPOLY = NBOTTOM
! Sizes of G10,G20,G02,G12,G30: Faked, since no more used.
NG10 = 1
NG20 = 1
NG02 = 1
NG30 = 1
NG12 = 1

if (CI_Lib_Space(iState)%nActEl > 0) then
  NGARR = 2*(NG10+NG20+NG02+NG30+NG12)
  NPOLY = NPOLY+NGARR+5*MXCI
  MXLFT = MXLEFT-NPOLY
  XX = Half*real(3*MXCI+3,kind=wp)
  YY = real(MXLFT,kind=wp)
  ! Allowed by memory:
  NPLBUF = int(sqrt(YY+XX**2)-XX,kind=iwp)
  ! Preferred size for efficiency:
  NPLBUF = max(MINBUF,NPLBUF)
  ! Actual max needed in-core:
  NPLBUF = min(NPLBUF,nTri_Elem(NASHT))
  NPOLY = NPOLY+NPLBUF*(NPLBUF+3+3*MXCI)
  !write(u6,*) ' Memory requirements for POLY3 (Above SGUGA):'
  !write(u6,*) '   CI vector                      :',MXCI
  !write(u6,*) '   Extra margin for small scratch :',NBOTTOM
  !write(u6,*) '   Ten arrays G10,G20..F12        :',NGARR
  !write(u6,*) '   H0,SGM0,C1,C2                  :',4*MXCI
  !write(u6,*) '   VXYZB,TUBUF,DTUB               :',3*NPLBUF
  !write(u6,*) '   A,B1,B2                        :',3*NPLBUF*MXCI
  !write(u6,*) '   SCR                            :',NPLBUF**2
  !write(u6,*)
  !write(u6,*) ' Total, for POLY3                 :',NPOLY
  !write(u6,*)
  ! For NEVPT2 (MKNEVE4)
  if (HZERO == 'DYALL') then
    N = CI_Lib_Space(iState)%nLev
    NNEVE4 = NBOTTOM+NCONF+MXCI+(2*MXCI+3*N**2+2)*N+2*N**6+2*N**4
    NPOLY = max(NPOLY,NNEVE4)
  end if
end if

! Precompute sizes, offsets etc.
call SUPINI()

! SBMAT need:
!NG3C = 0
!do ISYM=1,NSYM
!  N = NTUV(ISYM)
!  NG3C = NG3C+nTri_Elem(N)
!end do
!NG3C = iPARDIV(NG3TOT,NG2)

! Sizes and addresses to lists:
do ISL1=1,NSYM
  do ISL3=1,NSYM
    ISL2 = Mul(ISL1,ISL3)
    NLIST(ISL1,ISL3,1) = NASH(ISL2)*NTU(ISL3)*2
    NLIST(ISL1,ISL3,2) = NLIST(ISL1,ISL3,1)
    NLIST(ISL1,ISL3,3) = NASH(ISL2)*NTU(ISL3)
    NLIST(ISL1,ISL3,4) = NASH(ISL2)*NTGTU(ISL3)*2
    NLIST(ISL1,ISL3,5) = NLIST(ISL1,ISL3,3)
    NLIST(ISL1,ISL3,6) = NLIST(ISL1,ISL3,4)
    NLIST(ISL1,ISL3,7) = NASH(ISL2)*NASH(ISL3)*2
    NLIST(ISL1,ISL3,8) = NLIST(ISL1,ISL3,7)
    NLIST(ISL1,ISL3,9) = NASH(ISL2)*NASH(ISL3)
    NLIST(ISL1,ISL3,10) = NLIST(ISL1,ISL3,9)
    if (ISL1 == 1) NLIST(ISL1,ISL3,10) = NLIST(ISL1,ISL3,10)-NASH(ISL2)
    NLIST(ISL1,ISL3,12) = NASH(ISL1)*NASH(ISL2)
    NLIST(ISL1,ISL3,13) = NLIST(ISL1,ISL3,12)
    if (ISL3 == 1) NLIST(ISL1,ISL3,13) = NLIST(ISL1,ISL3,13)-NASH(ISL1)
    NLIST(ISL1,ISL3,11) = NLIST(ISL1,ISL3,12)
    if (ISL3 == 1) NLIST(ISL1,ISL3,11) = NLIST(ISL1,ISL3,11)+NASH(ISL1)*NASHT
    NLIST(ISL1,ISL3,14) = NISH(ISL1)*NISH(ISL2)
    NLIST(ISL1,ISL3,15) = NLIST(ISL1,ISL3,14)
    if (ISL3 == 1) NLIST(ISL1,ISL3,15) = NLIST(ISL1,ISL3,15)-NISH(ISL1)
    NLIST(ISL1,ISL3,16) = NSSH(ISL1)*NSSH(ISL2)
    NLIST(ISL1,ISL3,17) = NLIST(ISL1,ISL3,16)
    if (ISL3 == 1) NLIST(ISL1,ISL3,17) = NLIST(ISL1,ISL3,17)-NSSH(ISL1)
  end do
end do
NLSTOT = 4*sum(NLIST(1:NSYM,1:NSYM,:))

! maximum orbitals in an irrep
NOMAX = maxval(NORB(1:NSYM))
if (.not. IFCHOL) then
  ! MKRHS needs:
  NMKRHS = 2*NOMAX**2
  NMX = 0
  do ICASE=1,13
    do ISYM=1,NSYM
      NIN = NINDEP(ISYM,ICASE)
      if (NIN == 0) cycle
      NAS = NASUP(ISYM,ICASE)
      NIS = NISUP(ISYM,ICASE)
      NV = NAS*NIS
      if (NV == 0) cycle
      if (ICASE > 11) then
        N = NV
      else
        N = 2*NV+nTri_Elem(NAS)
      end if
      NMX = max(N,NMX)
    end do
  end do
  NMKRHS = NMKRHS+NMX
  !if (MAXIT == 0) then
  !  NSIGMA = 0
  !else
  !  NSIGMA = NBOTTOM+NLSTOT+MMX
  !end if
else
  ! RHSALL2 and ADDRHS needs:
  NMKRHS = maxval(NASUP(1:NSYM,:)*NISUP(1:NSYM,:))
  NMKRHS = 2*iPARDIV(NMKRHS,2*NOMAX**2)
end if
NMKRHS = NMKRHS+NBOTTOM

! PCG/(new)SIGMA routine needs: twice a global array RHS size for
! transformations (overrides NSIGMA computed above)
NSIGMA_OUTER = 0
NSIGMA_INNER = 0
NVCUTIL = 0
do ICASE=1,13
  do ISYM=1,NSYM
    NAS = NASUP(ISYM,ICASE)
    NIS = NISUP(ISYM,ICASE)
    NRHSP = iPARDIV(NAS*NIS,0)
    if (ICASE > 11) then
      NSIGMA_INNER = max(NSIGMA_INNER,NRHSP)
    else
      NSIGMA_INNER = max(NSIGMA_INNER,NAS*NIS+NRHSP)
      NSIGMA_OUTER = max(NSIGMA_OUTER,NAS*NIS+NRHSP)
    end if
    NVCUTIL = max(NVCUTIL,2*NRHSP)
  end do
end do
NSIGMA = max(NSIGMA_INNER+NSIGMA_OUTER,NVCUTIL)+NBOTTOM

! PRPCTL needs:
! In DIADNS alone, NDD words are needed:
#ifdef _DEBUGPRINT_
write(u6,*) ' Memory requirements for PRPCTL (Above SGUGA).'
write(u6,*)
write(u6,*) ' PRP1) First phase of PRPCTL.'
write(u6,*)
write(u6,*) '    A) DIADNS alone, broken up in case/symm:'
#endif
MMX = 0
do ICASE=1,13
  do ISYM=1,NSYM
    NIN = NINDEP(ISYM,ICASE)
    if (SC_prop) NIN = NASUP(ISYM,ICASE)
    if (NIN == 0) cycle
    NAS = NASUP(ISYM,ICASE)
    NIS = NISUP(ISYM,ICASE)
    NV = NAS*NIS
    if (NV == 0) cycle
#   ifdef _MOLCAS_MPP_
    if (Is_Real_Par()) then
      M = 0
      if (SC_Prop .and. (.not. do_grad) .and. (ICASE <= 11)) M = nTri_Elem(NAS)
    else if (ICASE > 11) then
#   else
    if (ICASE > 11) then
#   endif
      M = 2*NV
    else
      M = 3*NV+nTri_Elem(NAS)
    end if
    MMX = max(M,MMX)
  end do
end do

NDD = 0
NXA = 0
NXS = 0
do ICASE=1,13
  do ISYM=1,NSYM
    NX = 0
    NIN = NINDEP(ISYM,ICASE)
    if (SC_prop) NIN = NASUP(ISYM,ICASE)
    if (NIN > 0) then
      NIS = NISUP(ISYM,ICASE)
      if (NIS > 0) then
        NAS = NASUP(ISYM,ICASE)
#       ifdef _DEBUGPRINT_
        write(u6,*) ' Case, Symm:',ICASE,ISYM
        write(u6,*) ' NIN,NAS,NIS:',NIN,NAS,NIS
        write(u6,*) ' NIMX,NSMX:',NIMX,NAMX
#       endif
        if ((ICASE == 2) .or. (ICASE == 3)) NX = iPARDIV(NIN,0)*NIMX**2
        if ((ICASE == 6) .or. (ICASE == 7)) NX = iPARDIV(NIN,0)*NSMX*NIMX**2
        if ((ICASE == 8) .or. (ICASE == 9)) NX = iPARDIV(NIN,0)*NSMX**2
        if ((ICASE == 10) .or. (ICASE == 11)) NX = iPARDIV(NIN,0)*NIMX*NSMX**2
        if ((ICASE == 12) .or. (ICASE == 13)) NX = max(iPARDIV(NAS,0)*NIMX**2,iPARDIV(NIS,0)*NSMX**2)
        NXA = max(NXA,iPARDIV(NIN,0)*NIS)
        NXS = max(NXS,NIN*iPARDIV(NIS,0))
      end if
    end if
#   ifdef _DEBUGPRINT_
    write(u6,'(1x,a,2i4,5x,i8)') '      Case, symm:',ICASE,ISYM,2*NX
#   endif
    NDD = max(2*NX,NDD)
  end do
end do

! diadns_mpp holds the row stripes of the two amplitudes (NXA each) with the send buffer of the redistribution (NXS) or DIADNS
#ifdef _MOLCAS_MPP_
if (Is_Real_Par()) NDD = 2*NXA+max(NDD,NXS)
#endif

#ifdef _DEBUGPRINT_
write(u6,*) '       DIADNS needs the maximum, or NDD=',NDD
#endif
NCMO = NBSQT
NPRP1 = NBOTTOM+NCMO+notri+NLSTOT+2*NOSQT+MMX+NDD

#ifdef _DEBUGPRINT_
write(u6,*)
write(u6,*) '    B) Also needed, for 1st phase of PRPCTL:'
write(u6,'(1x,a,i8)') '       NBOTTOM:',NBOTTOM
write(u6,'(1x,a,i8)') '       NCMO   :',NCMO
write(u6,'(1x,a,i8)') '       notri :',notri
write(u6,'(1x,a,i8)') '       NLSTOT :',NLSTOT
write(u6,'(1x,a,i8)') '     2*NOSQT  :',2*NOSQT
write(u6,'(1x,a,i8)') '       MMX    :',MMX
#endif
NPRP2 = NBOTTOM+2*NCMO+notri+NBAST*(NBAST+1)

#ifdef _DEBUGPRINT_
write(u6,*) ' PRP2) Second phase of PRPCTL.'
write(u6,*)
write(u6,'(1x,a,i8)') '       NBOTTOM:',NBOTTOM
write(u6,'(1x,a,i8)') '     2*NCMO   :',2*NCMO
write(u6,'(1x,a,i8)') '       notri :',notri
write(u6,'(1x,a,i8)') 'NBAST*(NBAST+1)',NBAST*(NBAST+1)
#endif

! (rough) memory estimation for gradients
! Cholesky vectors try to use all the available memory, so the
! memory used for them are not counted (as in other steps)
ngrad = 0
if (do_grad) then
  ! RHS_ALLO arrays are mma only in serial runs
  MRHS = 1
# ifdef _MOLCAS_MPP_
  if (Is_Real_Par()) MRHS = 0
# endif

  ! memory in caspt2_grad
  nCLag = nConf*nState
  nOLag = NBSQT
  NSLag = nState*nState
  nWLag = NBTRI
  ngrad1 = NCMO+NTORB+NTAT+NBSQT*4+nCLag*2+nOLag*2+nSLag+nWLag+NBSQT*2
  if (IFXMS .or. IFRMS) ngrad1 = ngrad1+NBSQT
  if (IFDW .and. (zeta >= Zero)) ngrad1 = ngrad1+nState**2
  if (do_nac) ngrad1 = ngrad1+NBSQT
  if (nFroT /= 0) ngrad1 = ngrad1+nFroT**2
  if (if_SSDM) ngrad1 = ngrad1+nAshT**2
  if (((nFroT /= 0) .or. (nDelT /= 0)) .and. IfChol) ngrad1 = ngrad1+nAshT**2

  ! memory in the whole dens (DMAT, LISTS, DPT, DSUM, VECROT)
  ngrad2_1 = NOTRI+NLSTOT+2*NOSQT+nState
  ! "base" memory in dens
  nch = 0
  !if (IfChol) nch = nvloc_chobatch(1)
  ngrad2 = ngrad2_1+NBSQT*9+2*max(nbast**2,nch)+3*nAshT**2
  if (do_csf) ngrad2 = ngrad2+NBSQT
  if (.not. if_invar) ngrad2 = ngrad2+2*nAshT**2
  ! DIA, DI (until the frozen part)
  ngrad2_2 = 0
  if ((nFroT /= 0) .or. (nDelT /= 0) .or. (.not. if_invaria)) ngrad2_2 = 2*NBSQT

  membase = MXLEFT-ngrad1-ngrad2-ngrad2_2-NBOTTOM

  NFIT = sum(NASH(1:NSYM)*NISH(1:NSYM))+1
  NFIA = sum(NSSH(1:NSYM)*NISH(1:NSYM))+1
  NFTA = sum(NSSH(1:NSYM)*NASH(1:NSYM))+1

  ! MS_Res
  nMS_Res = 0
  if (IFMSCOUP) nMS_Res = NG1+NG2+NG3TOT+max(5*MXCI+NASHT**4+3*NASHT**2,MRHS*NVCUTIL)

  ! gradient: residual
  ngrad3 = NSIGMA-NBOTTOM
  if (MAXIT /= 0) ngrad3 = ngrad3+2*(NFIT+NFIA+NFTA)
  ngrad3 = max(ngrad3,nMS_Res)

  ! gradient: density (trdns2o)
  ngrad4 = 0
  if (MAXIT /= 0) then
    do ICASE1=1,13
      do ISYM1=1,NSYM
        if (.not. Cpl_Block(ICASE1,ISYM1,NAS1,NIS1)) cycle
        NSGM2 = NIS1*NAS1
        NSGM1 = max(1,Cpl_N1(ICASE1,ISYM1,NIS1))
        M = 2*MRHS*NSGM2
        if (ICASE1 <= 11) M = max(3*MRHS*NSGM2,M+nTri_Elem(NAS1))
        ngrad4 = max(ngrad4,M)
        do ICASE2=ICASE1+1,13
          if (IFCOUP(ICASE2,ICASE1) == 0) cycle
          do ISYM2=1,NSYM
            if (.not. Cpl_Block(ICASE2,ISYM2,NAS2,NIS2)) cycle
            NCX = NIS2*NAS2
            ngrad4 = max(ngrad4,NSGM2+NSGM1+(1+MRHS)*NCX)
          end do
        end do
      end do
    end do
  end if

  ! gradient: off-diagonal derivatives (sigder)
  ngrad5 = 0
  if (MAXIT /= 0) then
    MMX = 0
    do ICASE1=1,11
      do ISYM1=1,NSYM
        if (.not. Cpl_Block(ICASE1,ISYM1,NAS1,NIS1)) cycle
        NIN1 = NINDEP(ISYM1,ICASE1)
        NSGM2 = NIS1*NAS1
        NSGM1 = max(1,Cpl_N1(ICASE1,ISYM1,NIS1))
        M11 = NSGM2+NSGM1
        ! C1S1DER
        M = MRHS*NSGM2
        M12 = max(NSGM2+M,3*M,2*M+nTri_Elem(NAS1),2*M+NAS1**2+MRHS*NIN1*NIS1+NAS1*NIN1)
        MMX = max(MMX,M12)
        do ICASE2=ICASE1+1,NCASES
          ! All couplings: the memory estimate must cover every use, whatever Cpl_Code excludes
          if (IFCOUP(ICASE2,ICASE1) == 0) cycle
          do ISYM2=1,NSYM
            if (.not. Cpl_Block(ICASE2,ISYM2,NAS2,NIS2)) cycle
            NIN2 = NINDEP(ISYM2,ICASE2)
            NCX = NIS2*NAS2
            ! first loop
            M = NCX
            if (ICASE2 > 11) M = MRHS*NCX
            M21 = M11+MRHS*NCX+M
            ! second loop (C2DER)
            M22 = 0
            if (ICASE2 <= 11) M22 = M11+NCX+2*NAS2**2+MRHS*NCX+max(MRHS*NCX,MRHS*NIN2*NIS2+NAS2*NIN2)
            MMX = max(MMX,M21,M22)
          end do
        end do
      end do
    end do
    ngrad5 = max(NFIT*2+NFIA*2+NFTA*2+MMX,maxval(NASUP(1:NSYM,1:11)**2))
  end if

  ! gradient: CI derivatives (clagx)
  ngrad6 = NG1*4+NG2*4+iPARDIV(NG3TOT,NG2)*2
  ! BDerNEV (before CLagX)
  ngrad6_4 = 0
  if (HZERO == 'DYALL') then
    ngrad6 = NG1*3+NG2*3+iPARDIV(NG3TOT,NG2)
    ngrad6_4 = 6*NASHT**2+2*NASHT**4+2*sum(NTUV(1:NSYM)**2)
  end if
  ngrad6 = ngrad6+ngrad6_4
  ! CLagD
  MMX = 0
  do ICASE=1,11
    do ISYM=1,NSYM
      NIS = NISUP(ISYM,ICASE)
      NAS = NASUP(ISYM,ICASE)
      NIN = NINDEP(ISYM,ICASE)
      if (NIN == 0) cycle
      if ((MRHS == 0) .and. ((ICASE == 1) .or. (ICASE == 4))) cycle
      ! inside CLagDX
      M = NIN+NIN**2+2*NAS**2+NAS*NIN+MRHS*(NIN+NAS)*NIS
      if (do_lindep .and. (NAS /= NIN)) then
        if (IFMSCOUP) M = M+NIN*NAS
        M = max(M,NIN+5*NAS**2+2*NAS+nTri_Elem(NAS))
      end if
      N = 0
      if (IPEA_SHIFT /= Zero) N = nTri_Elem(NAS)
      select case (ICASE)
        case (1,4)
          N = nTri_Elem(NAS)+3*iPARDIV(NG3TOT,NG2)/4
        case (2,3)
          N = N+2*NASHT**4
      end select
      M = 2*NAS**2+max(M,N)
      MMX = max(M,MMX)
    end do
  end do
  ngrad6_1 = MMX+iPARDIV(NG3TOT,NG2)
  ! BDN_YD (at the end of CLagD)
  if (HZERO == 'DYALL') ngrad6_1 = max(ngrad6_1,3*iPARDIV(NG3TOT,NG2)/4+NASHT**6+NASHT**5+11*NASHT**4+2*NASHT**2)
  ! CnstCLag (derfg3)
  ngrad6_2 = NCONF+3*iPARDIV(NG3TOT,NG2)/4
  if ((ISCF == 0) .and. (NASHT > 0)) then
    ngrad6_2 = ngrad6_2+MXCI*(NASHT+3)
    MXLFT = membase-ngrad6-ngrad6_2
    MXLFT = max(3*(MXCI+NASHT),min(3*(MXCI+NASHT)*NASHT**2,MXLFT))
    ngrad6_2 = ngrad6_2+MXLFT
  end if
  ngrad6 = ngrad6+max(ngrad6_1,ngrad6_2)
  ! For NEVPT2
  if (HZERO == 'DYALL') then
    ! DERE4 (inside CLagX)
    N = MXCI+(NASHT+1)*(4*MXCI+3*NASHT**2+nTri_Elem(NASHT**2))
    ngrad6_3 = 3*NASHT**2+N+(N+18)/19+1
    ngrad6 = max(ngrad6,ngrad6_3+ngrad6_4)
  end if

  ! gradient: effective Hamiltonian (DerHEff)
  ngrad7 = 0
  if (IFMSCOUP) then
    NTG1 = NASHT**2
    NTG2 = NASHT**4
    NTG3 = nTri3_Elem(NTG1)
    ngrad7 = NTG1+NTG2+NTG3
    ! DerHeffX
    MAXAIS = 0
    do ICASE=1,13
      do ISYM=1,NSYM
        NIS = NISUP(ISYM,ICASE)
        NAS = NASUP(ISYM,ICASE)
        M = 2*MRHS*NAS*NIS
        MAXAIS = max(M,MAXAIS)
      end do
    end do
    ngrad7_1 = MAXAIS
    ! DERTG3
    ngrad7_2 = 3*MXCI
    if ((ISCF == 0) .and. (NASHT > 0)) then
      ngrad7_2 = ngrad7_2+NASHT*(MXCI+NASHT**2+2)+3*NASHT**2
      MXLFT = membase-ngrad7-ngrad7_2
      MXLFT = max(4*MXCI,min(4*MXCI*NASHT**2,MXLFT))
      ngrad7_2 = ngrad7_2+MXLFT
    end if
    ngrad7 = max(ngrad7+max(ngrad7_1,ngrad7_2),nMS_Res)
  end if

  ! OLagFro4 for one density (EigDer2)
  nOcc = nFroT+nIshT+nAshT
  nOLagFro4 = 0
  if (IFCHOL) then
    nOLagFro4 = 2*nBasT**2
    if (6*nOcc < 4*nBasT) nOLagFro4 = 3*nBasT*nOcc
    nOLagFro4 = nOLagFro4+nBasT**2+nTri_Elem(nBasT)
  end if

  ! gradient: CI derivatives (CLagEig, DEPSAOff)
  ngrad8 = NCONF+NASHT**2
  if (.not. if_invar) then
    M = NBSQT
    if (IFCHOL) M = 3*NBSQT+nOLagFro4
    ngrad8 = NCONF*NROOTS+NASHT**2+max(ngrad8,2*NCONF+2*NASHT**2,M)
  end if

  ! gradient: kappa (orbital) derivatives
  !           (OLagNS_RI, OLagNS2, OLagVVVO)
  NumChT = 0
  nAmp_OLagNS = 0
  if (IFCHOL) then
    call Get_iArray('NumCho',NumCho,nSym)
    NumChT = sum(NumCho(1:nSym))
    ! Largest amplitude array of one case.
    nAmp_OLagNS = maxval(NASUP(1:NSYM,:)*NISUP(1:NSYM,:))
    if (do_csf) nAmp_OLagNS = max(nAmp_OLagNS,2*maxval(NASUP(1:NSYM,[1,4,5])*NISUP(1:NSYM,[1,4,5])))
  end if
  if (IFCHOL .and. (iALGO == 1)) then
    ! MEMORY_ESTIMATE
    MINPIQK = max(NASHT**3*max(NASHT,NISHT,NSSHT),(NASHT*max(NISHT,NSSHT))**2,NISHT**2*NSSHT*NASHT,NSSHT**2*max(NISHT,NASHT))
    ngrad9 = nAmp_OLagNS+MINPIQK+2+4*max(NISHT,NASHT)*max(NASHT,NSSHT)
#   ifdef _MOLCAS_MPP_
    if (Is_Real_Par()) ngrad9 = ngrad9+iPARDIV(nAmp_OLagNS,maxval(NASUP(1:NSYM,:)))
#   endif
    N = 1
  else
    ! OLagNS2
    ngrad9 = 5*nBasT**2+MRHS*max(maxval(NASUP(1:NSYM,[1,4,5])*NISUP(1:NSYM,[1,4,5])), &
                                 maxval(NASUP(1:NSYM,[2,6,8,10,12])*NISUP(1:NSYM,[2,6,8,10,12])+ &
                                        NASUP(1:NSYM,[3,7,9,11,13])*NISUP(1:NSYM,[3,7,9,11,13])))
    N = (NISHT+NASHT)**2*nBasT**2
  end if
  ! OLagVVVO
  M = 3*nBasT**2+1
  if (IFCHOL) M = M+nBasT**2+nTri_Elem(nBasT)
  if (IFCHOL .and. IFMSCOUP) M = max(M,NumChT**2)
  ngrad9 = max(1,NumChT**2)+N+max(ngrad9,2*nBasT**2+M)
  ! Fock transformation of the frozen-inactive and secondary-deleted density
  if (IFCHOL .and. ((nFroT /= 0) .or. (nDelT /= 0) .or. (.not. if_invaria))) then
    nDens = 2
    if ((nFroT /= 0) .or. (nDelT /= 0)) nDens = 4
    M = nBasT**2*(nDens+1)
    if (nDelT /= 0) nOcc = nBasT
    if ((2+4*nDens)*nOcc < 4*nDens*nBasT) M = nBasT*nOcc*(nDens+2)
    M = 2*nDens*NBSQT+M+nBasT**2+nTri_Elem(nBasT)
    if ((nFroT /= 0) .or. (nDelT /= 0)) M = M+2*NBSQT
    ngrad9 = max(ngrad9,M)
  end if

  ! gradient: state-specific density matrix
  ngrad10 = 0
  ! IFCHOL is always true
  if (IFCHOL) ngrad10 = NumChT**2+2*nBasT**2+2*NumChT+NASHT+nBasT*NASHT*(NumChT+2)+nTri_Elem(nBasT)

  ! memory in XMS (XMS_Grad)
  ngrad11 = 0
  if (IFXMS .or. IFRMS) then
    M = NBSQT
    if (IFCHOL) M = 3*NBSQT+nOLagFro4
    if (.not. if_equalW) M = max(M,NBSQT+ngrad10)
    ngrad11 = 3*NASHT**2+max(3*NCONF+MXCI,4*NBSQT+max(NCONF,M))
  end if
  if (.not. if_SSDM) ngrad10 = 0

  !! NPRP1 corresponds to trdns2d
  ngrad = NBOTTOM+ngrad1+max(ngrad2_1+max(ngrad3,ngrad4),NPRP1-NBOTTOM-NCMO+nState, &
                             ngrad2+max(ngrad2_2+max(ngrad5,ngrad6,ngrad7,ngrad9),ngrad8,ngrad10),ngrad11)

# ifdef _DEBUGPRINT_
  write(u6,*) ' PRP3) Gradient.'
  write(u6,*)
  write(u6,'(1x,a,i12,a)') 'NBOTTOM        :',NBOTTOM,' (essential)'
  write(u6,'(1x,a,i12,a)') 'caspt2_grad    :',ngrad1,' (essential)'
  write(u6,'(1x,a,i12)') 'dens           :',ngrad2
  write(u6,'(1x,a,i12)') '(Part of) PRP1 :',NPRP1-NBOTTOM-NCMO+nState
  write(u6,'(1x,a,i12)') 'caspt2_res     :',ngrad3
  write(u6,'(1x,a,i12)') 'trnds2o        :',ngrad4
  write(u6,'(1x,a,i12)') 'sigder         :',ngrad5
  write(u6,'(1x,a,i12)') 'clagx          :',ngrad6
  write(u6,'(1x,a,i12)') 'derheff        :',ngrad7
  write(u6,'(1x,a,i12)') 'DEPSAOff       :',ngrad8
  write(u6,'(1x,a,i12)') 'OLagNS/OLagVVVO:',ngrad9
  write(u6,'(1x,a,i12)') 'CnstAB_SSDM    :',ngrad10
  write(u6,'(1x,a,i12)') 'XMS_Grad       :',ngrad11
  write(u6,'(1x,a,a )') '----------------','------------'
  write(u6,'(1x,a,i12)') 'Total Estimate :',ngrad
# endif
end if

NPRP = 0
if (IFPROP .or. do_grad) NPRP = max(NPRP1,NPRP2,ngrad)
if (IPRGLB >= USUAL) then
  write(u6,'(A)') repeat('-',80)
  write(u6,*) 'Estimated memory requirements:'
  write(u6,'(a,i12)') '  POLY3 :             ',NPOLY
  write(u6,'(a,i12)') '  RHS:                ',NMKRHS
  write(u6,'(a,i12)') '  SIGMA :             ',NSIGMA
  write(u6,'(a,i12)') '  PRPCTL:             ',NPRP
  !SVC: NPRP includes NDD if it is needed, so this is confusing
  !write(u6,'(a,i12)') '  DIADNS:             ',NDD
  write(u6,'(a,i12)') ' Available workspace: ',MXLEFT
  write(u6,*)
end if

NEED0 = max(NPOLY,NMKRHS,NSIGMA)
NEED = max(NEED0,NPRP)
if (NEED > MXLEFT) then
  if (NEED0 <= MXLEFT) then
    write(u6,'(5X,A)') repeat('*',26)
    write(u6,'(5X,A)') ' Memory problem!! The memory is insufficient'
    write(u6,'(5X,A)') ' for the property section.'
    write(u6,'(5X,A,I5,A)') '* Need at least ',2+NEED/Magic,' MB *'
    if (do_grad) then
      write(u6,'(5X,A)') ' The property (including gradient) section will be skipped.'
      write(u6,'(5X,A)') ' If you cannot increase the memory, consider using numerical gradients'
      if (IFPROP) write(u6,'(5X,A)') ' (without PROPerty keyword)'
    else
      write(u6,'(5X,A)') ' The property section will be skipped.'
    end if
    write(u6,'(5X,A)') repeat('*',26)
    if (do_grad) call Quit(_RC_MEMORY_ERROR_)
    NEED = NEED0
    IFPROP = .false.
  else if (.not. IFCHOL) then
    ! not a Cholesky calculation, keep old memory requirements
    write(u6,'(5X,A)') repeat('*',26)
    write(u6,'(5X,A)') '* Insufficient memory !! *'
    write(u6,'(5X,A,I5,A)') '* Need at least ',2+NEED0/Magic,' MB *'
    write(u6,'(5X,A)') repeat('*',26)
    write(u6,*)
    write(u6,*) ' Program execution stops -- sorry!'
    write(u6,*)
    call Quit(_RC_MEMORY_ERROR_)
  else if (max(NPOLY,NSIGMA) <= MXLEFT) then
    ! This is a Cholesky calculation, only give recommended amount
    write(u6,'(5X,A)') repeat('*',40)
    write(u6,'(5X,A,I5,A)') '* Below comfortable memory of ',2+NEED0/Magic,' MB *'
    write(u6,'(5X,A)') repeat('*',40)
    write(u6,*)
    write(u6,*) ' Program will try to adapt'
    write(u6,*) ' If it fails, please raise the memory to at least',2+max(NPOLY,int(0.55_wp*NMKRHS,kind=iwp),NSIGMA)/Magic,' MB'
    write(u6,*) ' (Maybe more, this aint rocket science)'
    write(u6,*)
    write(u6,*) ' With print level DEBUG you will get some more'
    write(u6,*) ' informative memory estimates during computation'
    write(u6,*)
  else
    write(u6,'(5X,A)') repeat('*',26)
    write(u6,'(5X,A)') '* Insufficient memory... *'
    write(u6,'(5X,A)') repeat('*',26)
    write(u6,*)
    write(u6,'(A,I6,A)') ' If possible, I would like to have   ',NEED0/Magic,' MB'
    write(u6,'(A,I6,A)') ' Please raise the memory to at least ',max(NPOLY,int(0.55_wp*NMKRHS,kind=iwp),NSIGMA)/Magic,' MB'
    write(u6,*) ' (Maybe more, this aint rocket science)'
    write(u6,*)
    call Quit(_RC_MEMORY_ERROR_)
  end if
end if

end subroutine SIZES
