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
! Copyright (C) 2021, Yoshio Nishimoto                                 *
!***********************************************************************
! based on rhsall2
!
! In principle, For E = T_{ij}^{ab}*(ia|jb).
! With p and q for general orbitals,
! L_{pq} = (pa|jb)*T_{qj}^{ab} + (ip|jb)*T_{ij}^{qb}
!        + (ia|pb)*T_{iq}^{ab} + (ia|jp)*T_{ij}^{aq}
! For the first term, with P and Q for auxiliary orbitals
! L_{pq}(1) = (pa|jb)*T_{qj}^{ab}
!           = (pa|P)*(P|jb) * T_{qj}^{ab} (2c-2e is omitted?)
!           = (pa|P) * tilde{T}_{qa}^P
!           = C_{mu p}*C_{nu a}*(mu nu|P) * tilde{T}_{qa}^P
!           = C_{mu p} * (mu nu|P) * V_{nu q}^P
! where
! tilde{T}_{ia}^P = T_{ij}^{ab} * (P|jb)
! V_{mu p}^P      = tilde{T}_{pa}^P * C_{mu a}
!
! Dimension of tilde{T} will be the same as that of (ia|P) in MO,
! where (i,a) = (inact,active), (inact,virtual), (active,virtual)
!
! tilde{T} is constructed in this file.
! tilde{T} -> V_{mu p}^P transformations, contraction with 3c-2e,
! and construction of the orbital Lagrangian (L_{pq}) is elsewhere
! ... maybe in OLagVVVO
!
!-----------------------------------------------------------------------
!
! For the ERI derivative calculation,
! d(mu nu|rho sigma)/da
! = d/da (mu nu|P) (P|Q)^-1 (Q|rho sigma)
! = d(mu nu|P)/da (P|Q)^-1 (Q|rho sigma)
!   + (mu nu|P) d(P|Q)^-1/da (Q|rho sigma)
!   + (mu nu|P) (P|Q)^-1 d(Q|rho sigma)/da
! = d(mu nu|P)/da (P|Q)^-1 (Q|rho sigma)
!   - (mu nu|P) (P|R)^-1 d(R|S)/da (S|Q)^-1 (Q|rho sigma)
!   + (mu nu|P) (P|Q)^-1 d(Q|rho sigma)/da
! = d(mu nu|P)/da (tP|rho sigma)
!   - (mu nu|tP) d(P|Q)/da (tQ|rho sigma)
!   + (mu nu|tP) d(P|rho sigma)/da
! where (mu nu|tP) = (mu nu|Q)*(Q|P)^-1
!
! D_{mu nu rho sigma}*d(mu nu|rho sigma)/da
! = d(mu nu|P)/da (tP|rho sigma) * D_{mu nu rho sigma}
!   - (mu nu|tP) d(P|Q)/da (tQ|rho sigma) * D_{mu nu rho sigma}
!   + (mu nu|tP) d(P|rho sigma)/da * D_{mu nu rho sigma}
! = d(mu nu|P)/da tD_{mu nu}^tP
!   - (mu nu|tP) d(P|Q)/da tD_{mu nu}^tQ
!   + tD_{rho sigma}^tP d(P|rho sigma)/da
! where tD_{mu nu}^tP = D_{mu nu rho sigma} * (rho sigma|tP)
! In practice, tD_{pq}^tP is constructed and saved in disk.
! This will be read when 3c-2e ERI derivatives are concerned,
! and MO->AO transformations will be done on-the-fly.
! Note that MO coefficients of CASPT2 have to be used.
!
! For 2c-2e ERI derivatives,
! D(tP,tQ) = tD_{pq} * C_{mu p} C_{nu q} * (mu nu|tP)
! then saved.

subroutine OLagNS_RI(iSym0,NBSQT,MaxVec_PT2,DPT2C,DPT2Canti,A_PT2)

use CI_Lib_Info, only: CI_Lib_Space
use Symmetry_Info, only: Mul
use CHOVEC_IO, only: NVLOC_CHOBATCH
use Cholesky_Vectors, only: Get_Cholesky_Vectors, Get_Cholesky_VectorsD, Put_Cholesky_VectorsD
use PrintLevel, only: DEBUG, VERBOSE
use EQSOLV, only: HOnDisk, IVECC, IVECC2, IVECR
use ADDRHS, only: H_J_Range
use Schur_Solver, only: DirectH_Chunks, DirectH_Grad, MSComb, Schur_H_Chunk, Schur_H_Get, Schur_H_Get_Begin, Schur_H_Get_Free, &
                        Schur_H_Handle, Schur_H_nBatch
use fake_GA, only: Allocate_GA_Array, Deallocate_GA_Array, GA_Arrays
#ifdef _MOLCAS_MPP_
use, intrinsic :: iso_c_binding, only: c_int
use allgather_wrapper, only: allgather
use GA_Wrapper, only: GA_NNodes, GA_NodeId
use Para_Info, only: Is_Real_Par
use Definitions, only: RtoB
#endif
use caspt2_global, only: do_csf, iPrGlb, iStpGrd
use Orbital_Spaces, only: NASH
use caspt2_module, only: HZERO, NAES, NAGEB, NAGEBES, NAGTB, NAGTBES, NASUP, NBAS, NBTCH, NBTCHES, NFRO, NIES, NIGEJ, NIGEJES, &
                         NIGTJ, NIGTJES, NINABX, NINDEP, NISH, NISUP, NSECBX, NSES, NSSH, NSYM, NTGEU, NTGEUES, NTGTU, NTGTUES, &
                         NTU, NTUES, NTUV, NTUVES
use SUPERINDEX, only: KAGEB, KAGTB, KIGEJ, KIGEJ, KIGEJ, KIGTJ, KTGEU, KTGTU, KTU, KTUV
use SC_NEVPT2, only: SC_NEVPT2_NINDEP, SC_Prop
use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate, mma_MaxDBLE
use Constants, only: Zero, One, Two, Three, Half, Quart, OneHalf
use Definitions, only: wp, iwp, u6

#include "macros.fh"

implicit none
integer(kind=iwp), intent(in) :: iSym0, NBSQT, MaxVec_PT2
real(kind=wp), intent(inout) :: DPT2C(NBSQT), DPT2Canti(NBSQT), A_PT2(MaxVec_PT2,MaxVec_PT2)
integer(kind=iwp) :: IAABS, IAEND, IAGEC, IAGTC, IAJ, IAJSTA, iAtot, IB, IB1, IB2, IBEND, IBGRP, IBSTA, ICABS, ICASE, ICEND, ICL, &
                     ICLSTA, IJABS, IJEND, IJGEL, IJGTL, iJtot, ILABS, ILEND, ILMAX, IO, IO1, IO2, IOFFCV, ipT, ipTanti, ipTM, &
                     ipTP, ISAB, ISI, ISIJ, iStpGrd_sav, ISYA, ISYAC, ISYC, ISYII, ISYJ, ISYJL, ISYL, iSym, ISYT, ISYU, ISYV, &
                     ISYX, ITABS, iTtot, IUABS, iUtot, IVABS, IVMAX, iVtot, IW, IW1, IW2, IXABS, IXMAX, iXtot, JBEND, JBGRP, &
                     JBSTA, JGEL, JGTL, JOFFCV, JSYM, KAJ, KCL, MXBGRP, MXPIQK, NADDBUF, NAS, NAS1, NASM, NASP, NASZ, nBasA, &
                     NBGRP, nBra, NBXSZA, NBXSZC, NBXSZJ, NBXSZL, NCHOBUF, NCSZ, NIN, NINM, NINP, NIS, NISM, NISP, NJSZ, nKet, &
                     NLSZ, nSh(8,3), NV, NVEC, NVI, NVJ, NW, NWA, NWBM, NWBP, NWC, NWD, NWEM, NWEP, NWFM, NWFP, NWGM, NWGP, NWHM, &
                     NWHP
real(kind=wp) :: SCL, SCL1, SCLNEL
logical(kind=iwp) :: HChunkPass, HChunks
integer(kind=iwp), allocatable :: BGRP(:,:)
real(kind=wp), allocatable :: BRA(:), BRAD(:), KET(:), KETD(:), PIQK(:)
integer(kind=iwp), parameter :: Inactive = 1, Active = 2, Virtual = 3, iState = 1
real(kind=wp), parameter :: SQ2 = sqrt(Two), SQ3 = sqrt(Three), SQ05 = sqrt(Half), SQ32 = sqrt(OneHalf)
#ifdef _MOLCAS_MPP_
integer(kind=iwp) :: myRank, NPROCS
integer(kind=iwp), allocatable :: NVRank(:,:)
! MAXRECV: largest element count passing the 2 GB byte check in ALLGATHER_R
integer(kind=iwp), parameter :: MAXRECV = (huge(1_c_int)-mod(int(huge(1_c_int),kind=iwp),RtoB))/RtoB
interface
  subroutine RHS_Slot_IO( &
#                        define _CALLING_
#                        include "rhs_slot_io_interface.fh"
                        )
    import :: wp, iwp
#   include "rhs_slot_io_interface.fh"
  end subroutine RHS_Slot_IO
end interface
#endif

nSh(1:nSym,Inactive) = NISH(1:nSym)
nSh(1:nSym,Active) = NASH(1:nSym)
nSh(1:nSym,Virtual) = NSSH(1:nSym)

if (IPRGLB >= VERBOSE) write(u6,'(1X,A)') ' Using RHSALL2+ADDRHS algorithm'
if (SC_Prop) call SC_NEVPT2_NINDEP(1)

!iVec = iVecX
iSym = iSym0
! With direct case H in chunks (analytic gradient, Schur_Solver) the case-H term of BRAD(Inactive,Virtual) is formed
! batch by batch for all JSYM before the loop over JSYM (OLagNS_RI_HPass) and stored with the other D vectors; the loop
! then starts BRAD(Inactive,Virtual) from them and skips the case-H term
HChunks = DirectH_Chunks .and. DirectH_Grad
HChunkPass = .false.
SCLNEL = One/real(max(1,CI_Lib_Space(iState)%nActEl),kind=wp)
!                                                                      *
!***********************************************************************
!                                                                      *
if (HChunks) call OLagNS_RI_HPass()
do JSYM=1,NSYM

  if (.not. Grp_Setup(.true.)) cycle

  ! Loop over groups of batches of Cholesky vectors

  IOFFCV = 1
  do IBGRP=1,NBGRP

    IBSTA = BGRP(1,IBGRP)
    IBEND = BGRP(2,IBGRP)

    NV = sum(NVLOC_CHOBATCH(IBSTA:IBEND))

    if (IPRGLB > VERBOSE) then
      write(u6,'(A,I12)') '  Cholesky vectors in this group = ',NV
      write(u6,*)
    end if

    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! Read kets (Cholesky vectors) in the form L(VX), all symmetries:

    call Get_Cholesky_Vectors(Active,Active,JSYM,KET,size(KET,kind=iwp),nKet,IBSTA,IBEND)
    KETD(1:nKet) = Zero

    if (HZERO == 'DYALL') call OLagNS_RI2(Active,Active,Active,Active,'N ',size(KET,kind=iwp),size(KET,kind=iwp),KET,KET,KETD,KETD)
    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! Read bra (Cholesky vectors) in the form L(TJ): All symmetries

    call Get_Cholesky_Vectors(Inactive,Active,JSYM,BRA,size(BRA,kind=iwp),nBra,IBSTA,IBEND)
    BRAD(1:nBra) = Zero
    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! Assemble contributions to TJVX
    ! Loop over the bras and kets, form <A|0>

    call OLagNS_RI2(Inactive,Active,Active,Active,'A ',size(BRA,kind=iwp),size(KET,kind=iwp),BRA,KET,BRAD,KETD)
    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! TJVL RHSB
    ! TJVL: Use TJ buffer as if it was VL, form <B|0>

    !nKet = nBra
    call OLagNS_RI2(Inactive,Active,Inactive,Active,'B ',size(BRA,kind=iwp),size(BRA,kind=iwp),BRA,BRA,BRAD,BRAD)
    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! Read bra (Cholesky vectors) in the form L(AJ), form <D1|0>
    ! We still have L(VX) vectors in core, at KETS.

    call Put_Cholesky_VectorsD(Inactive,Active,JSYM,BRAD,size(BRAD,kind=iwp),nBra,IBSTA,IBEND)
    call Get_Cholesky_Vectors(Inactive,Virtual,JSYM,BRA,size(BRA,kind=iwp),nBra,IBSTA,IBEND)
    if (HChunks) then
      ! The case-H term, formed before the loop
      call Get_Cholesky_VectorsD(Inactive,Virtual,JSYM,BRAD,size(BRAD,kind=iwp),nBra,IBSTA,IBEND)
    else
      BRAD(1:nBra) = Zero
    end if
    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! AJVX RHSD1
    ! Loop over the bra and ket vectors.

    call OLagNS_RI2(Inactive,Virtual,Active,Active,'D1',size(BRA,kind=iwp),size(KET,kind=iwp),BRA,KET,BRAD,KETD)
    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! AJCL RHSH
    ! AJCL: Use AJ buffer still in core as if it was CL, form <H|0>

    !nKet = nBra
    if (.not. HChunks) call OLagNS_RI2(Inactive,Virtual,Inactive,Virtual,'H ',size(BRA,kind=iwp),size(BRA,kind=iwp),BRA,BRA, &
                                       BRAD,BRAD)
    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! Read Bra (Cholesky vectors)= L(AU)

    call Put_Cholesky_VectorsD(Inactive,Virtual,JSYM,BRAD,size(BRAD,kind=iwp),nBra,IBSTA,IBEND)
    call Get_Cholesky_Vectors(Active,Virtual,JSYM,BRA,size(BRA,kind=iwp),nBra,IBSTA,IBEND)
    BRAD(1:nBra) = Zero
    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! AUVX RHSC
    ! AUVX: Loop over the bras and kets

    call OLagNS_RI2(Active,Virtual,Active,Active,'C ',size(BRA,kind=iwp),size(KET,kind=iwp),BRA,KET,BRAD,KETD)
    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! AUCX RHSF
    ! AUCX: Use AU buffer still in core as if it was CX, form <F|0>

    !     nKet = nBra
    call OLagNS_RI2(Active,Virtual,Active,Virtual,'F ',size(BRA,kind=iwp),size(BRA,kind=iwp),BRA,BRA,BRAD,BRAD)
    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! Read kets (Cholesky vectors) in the form L(VL), all symmetries:

    call Put_Cholesky_VectorsD(Active,Active,JSYM,KETD,size(KETD,kind=iwp),nKet,IBSTA,IBEND)
    call Get_Cholesky_Vectors(Inactive,Active,JSYM,KET,size(KET,kind=iwp),nKet,IBSTA,IBEND)
    call Get_Cholesky_VectorsD(Inactive,Active,JSYM,KETD,size(KETD,kind=iwp),nKet,IBSTA,IBEND)
    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! AUVL RHSD2
    ! Loop over bras and kets, form <D2|0>.

    call OLagNS_RI2(Active,Virtual,Inactive,Active,'D2',size(BRA,kind=iwp),size(KET,kind=iwp),BRA,KET,BRAD,KETD)
    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! Read kets (Cholesky vectors) in the form L(CL), all symmetries:

    call Put_Cholesky_VectorsD(Inactive,Active,JSYM,KETD,size(KETD,kind=iwp),nKet,IBSTA,IBEND)
    call Get_Cholesky_Vectors(Inactive,Virtual,JSYM,KET,size(KET,kind=iwp),nKet,IBSTA,IBEND)
    call Get_Cholesky_VectorsD(Inactive,Virtual,JSYM,KETD,size(KETD,kind=iwp),nKet,IBSTA,IBEND)
    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! AUCL RHSG
    ! Loop over bras and kets, form  <G|0>

    call OLagNS_RI2(Active,Virtual,Inactive,Virtual,'G ',size(BRA,kind=iwp),size(KET,kind=iwp),BRA,KET,BRAD,KETD)
    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! Read bra vectors AJ

    call Put_Cholesky_VectorsD(Active,Virtual,JSYM,BRAD,size(BRAD,kind=iwp),nBra,IBSTA,IBEND)
    call Get_Cholesky_Vectors(Inactive,Virtual,JSYM,BRA,size(BRA,kind=iwp),nBra,IBSTA,IBEND)
    BRAD(1:nBra) = KETD(1:nBra)
    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! Read kets in the form L(VL)

    call Get_Cholesky_Vectors(Inactive,Active,JSYM,KET,size(KET,kind=iwp),nKet,IBSTA,IBEND)
    call Get_Cholesky_VectorsD(Inactive,Active,JSYM,KETD,size(KETD,kind=iwp),nKet,IBSTA,IBEND)
    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! AJVL RHSE
    ! AJVL: Loop over bras and kets. Form <E|0>

    call OLagNS_RI2(Inactive,Virtual,Inactive,Active,'E ',size(BRA,kind=iwp),size(KET,kind=iwp),BRA,KET,BRAD,KETD)
    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! End of loop over batches, IB
    call Put_Cholesky_VectorsD(Inactive,Virtual,JSYM,BRAD,size(BRAD,kind=iwp),nBra,IBSTA,IBEND)
    call Put_Cholesky_VectorsD(Inactive,Active,JSYM,KETD,size(KETD,kind=iwp),nKet,IBSTA,IBEND)
    !! Construct A_PT2
    NVI = NV
    JOFFCV = 1
    do JBGRP=1,NBGRP

      JBSTA = BGRP(1,JBGRP)
      JBEND = BGRP(2,JBGRP)

      NVJ = sum(NVLOC_CHOBATCH(JBSTA:JBEND))

      !! BraAI
      call Cnst_A_PT2(Inactive,Active)

      !! BraSI
      call Cnst_A_PT2(Inactive,Virtual)

      !! BraSA
      call Cnst_A_PT2(Active,Virtual)

      !! BraAA
      call Cnst_A_PT2(Active,Active)
      JOFFCV = JOFFCV+NVJ
    end do !! end of JBGRP loop
    IOFFCV = IOFFCV+NVI
  end do !! end of IBGRP loop
  !                                                                    *
  !*********************************************************************
  !                                                                    *
  call Grp_Free()
  !                                                                    *
  !*********************************************************************
  !                                                                    *
  ! End of loop over JSYM
end do
!                                                                      *
!***********************************************************************
!                                                                      *
! Synchronized add RHS partial arrays from all nodes into each node.

!-SVC: read the DRA's from disk and copy them all to LUSOLV to continue
!      in serial mode.  FIXME: this call has to be removed when we reach
!      full parallel capabilities
!call SYNRHS(IVEC)
!-SVC: at this point, the RHS elements are on disk, both in LUSOLV and
!      as DRAs with the name RHS_XX_XX_XX with XX a number representing
!      the case, symmetry, and rhs vector respectively.

A_PT2(:,:) = Two*A_PT2(:,:)

DPT2C(1:NBSQT) = DPT2C(1:NBSQT)*SCLNEL
if (do_csf) DPT2Canti(1:NBSQT) = DPT2Canti(1:NBSQT)*SCLNEL
if (SC_Prop) call SC_NEVPT2_NINDEP(2)

#ifdef _MOLCAS_MPP_
if (is_real_par()) call GADGOP(A_PT2,MaxVec_PT2**2,'+')
#endif

contains

subroutine OLagNS_RI2(ITI,ITP,ITK,ITQ,iCase,nBra,nKet,Cho_Bra,Cho_Ket,Cho_BraD,Cho_KetD)

  integer(kind=iwp), intent(in) :: ITI, ITP, ITK, ITQ, nBra, nKet
  character(len=2), intent(in) :: iCase
  real(kind=wp), intent(in) :: Cho_Bra(nBra), Cho_Ket(nKet)
  real(kind=wp), intent(inout) :: Cho_BraD(nBra), Cho_KetD(nKet)
  integer(kind=iwp) :: ISYI, ISYK, ISYP, ISYQ, KPI, KQK, LBRASM, LKETSM, NBRASM, NI, NK, NKETSM, NP, NPI, NPIQK, NQ, NQK
  real(kind=wp) :: TotCPU0, TotCPU1, TotWall0, TotWall1

  if (iPrGlb >= DEBUG) write(u6,*) 'Processing RHS block '//iCase

  LBRASM = 1
  call CWTime(TotCPU0,TotWall0)
  do ISYI=1,NSYM
    NI = NSH(ISYI,ITI)
    if (NI == 0) cycle
    ISYP = Mul(ISYI,JSYM)
    NP = NSH(ISYP,ITP)
    if (NP == 0) cycle
    NPI = NP*NI
    NBRASM = NPI*NV

    LKETSM = 1
    do ISYK=1,NSYM
      NK = NSH(ISYK,ITK)
      if (NK == 0) cycle
      ISYQ = Mul(ISYK,JSYM)
      NQ = NSH(ISYQ,ITQ)
      if (NQ == 0) cycle
      NQK = NQ*NK
      NKETSM = NQK*NV

      ! SVC: we need an NPI*NQK to store the 2-electron integrals, and 2
      ! buffers (values+indices) for sorting them.  Later, we can try to get
      ! rid of the buffer that stores the values and only use an index buffer
      ! and the two-electron integrals for the scatter operation.  For the
      ! buffer, any size can be taken, but assuming there is enough memory
      ! available, it's set to the size of the two-electron integrals unless
      ! larger than some predefined maximum buffer size.
      NPIQK = NPI*NQK
      if (NPIQK > MXPIQK) then
        if (iCase == 'H') then
          KPI = MXPIQK/NQK
          NPIQK = KPI*NQK
        else if (iCase == 'G') then
          KQK = MXPIQK/NPI
          NPIQK = NPI*KQK
        else
          write(u6,*) ' NPIQK > MXPIQK and case != G or H'
          write(u6,'(A,A2)') ' CASE =   ',iCase
          write(u6,'(A,I12)') ' NPIQK =  ',NPIQK
          write(u6,'(A,I12)') ' MXPIQK = ',MXPIQK
          write(u6,*) ' This should not happen, please report.'
          call AbEnd()
        end if
      end if

      if (NPIQK <= 0) then
        write(u6,'(1X,A)') ' ADDRHS: zero-sized NPIQK'
        call AbEnd()
      end if

      !! NBUFF(=nAddBuf) is removed
      select case (iCase)
        case ('A')
          call OLagNS_RI_A(ISYI,ISYK,NP,NI,NQ,NK,PIQK,Cho_Bra(LBRASM),Cho_Ket(LKETSM),Cho_BraD(LBRASM),Cho_KetD(LKETSM),NV)
        case ('B')
          call OLagNS_RI_B(ISYI,ISYK,NP,NI,NQ,NK,PIQK,Cho_Bra(LBRASM),Cho_Ket(LKETSM),Cho_BraD(LBRASM),Cho_KetD(LKETSM),NV)
        case ('D1')
          call OLagNS_RI_D1(ISYI,ISYK,NP,NI,NQ,NK,PIQK,Cho_Bra(LBRASM),Cho_Ket(LKETSM),Cho_BraD(LBRASM),Cho_KetD(LKETSM),NV)
        case ('H')
          call OLagNS_RI_H(ISYI,ISYK,NP,NI,NQ,NK,PIQK,NPIQK,Cho_Bra(LBRASM),Cho_Ket(LKETSM),Cho_BraD(LBRASM),Cho_KetD(LKETSM),NV)
        case ('C')
          call OLagNS_RI_C(ISYI,ISYK,NP,NI,NQ,NK,PIQK,Cho_Bra(LBRASM),Cho_Ket(LKETSM),Cho_BraD(LBRASM),Cho_KetD(LKETSM),NV)
        case ('F')
          call OLagNS_RI_F(ISYI,ISYK,NP,NI,NQ,NK,PIQK,Cho_Bra(LBRASM),Cho_Ket(LKETSM),Cho_BraD(LBRASM),Cho_KetD(LKETSM),NV)
        case ('D2')
          call OLagNS_RI_D2(ISYI,ISYK,NP,NI,NQ,NK,PIQK,Cho_Bra(LBRASM),Cho_Ket(LKETSM),Cho_BraD(LBRASM),Cho_KetD(LKETSM),NV)
        case ('G')
          call OLagNS_RI_G(ISYI,ISYK,NP,NI,NQ,NK,PIQK,NPIQK,Cho_Bra(LBRASM),Cho_Ket(LKETSM),Cho_BraD(LBRASM),Cho_KetD(LKETSM),NV)
        case ('E')
          call OLagNS_RI_E(ISYI,ISYK,NP,NI,NQ,NK,PIQK,Cho_Bra(LBRASM),Cho_Ket(LKETSM),Cho_BraD(LBRASM),Cho_KetD(LKETSM),NV)
        case ('N')
          call OLagNS_RI_N(ISYI,ISYK,NP,NI,NQ,NK,Cho_Bra(LBRASM),Cho_Ket(LKETSM),Cho_BraD(LBRASM),Cho_KetD(LKETSM),NV)
        case default
          call Abend()
      end select

      LKETSM = LKETSM+NKETSM
    end do
    LBRASM = LBRASM+NBRASM
  end do
  call CWTime(TotCPU1,TotWall1)
  if (IPRGLB >= VERBOSE) write(u6,'(" CPU/Wall Time (Case ",A2,"):",2f10.2)') iCase,totcpu1-totcpu0,totwall1-totwall0

end subroutine OLagNS_RI2

subroutine OLagNS_RI_A(ISYI,ISYK,NT,NJ,NV,NX,TJVX,Cho_Bra,Cho_Ket,Cho_BraD,Cho_KetD,NCHO)

  integer(kind=iwp), intent(in) :: ISYI, ISYK, NT, NJ, NV, NX, NCHO
  real(kind=wp), intent(out) :: TJVX(NT,NJ,NV,NX)
  real(kind=wp), intent(in) :: Cho_Bra(NT,NJ,NCHO), Cho_Ket(NV,NX,NCHO)
  real(kind=wp), intent(inout) :: Cho_BraD(NT,NJ,NCHO), Cho_KetD(NV,NX,NCHO)
  integer(kind=iwp) :: IJ, IT, IV, IX

  ISYJ = ISYI
  ISYX = ISYK

  ISYT = Mul(JSYM,ISYJ)
  ISYV = Mul(JSYM,ISYX)
  ISYM = ISYJ
  if (NINDEP(ISYM,1) == 0) return
  NAS = NTUV(ISYM)
  NIS = NISH(ISYM)
  NWA = NAS*NIS
  if (NWA == 0) return

  ! ---- A

  !! Read the T-amplitude
  ICASE = 1
  nIN = nINDEP(iSym,iCase)
  nAS = nASup(iSym,iCase)
  if (nIN == 0) return
  nIS = nISup(iSym,iCase)
  nVec = nAS*nIS
  if (nVec /= 0) then
    call Read_T(nAS,nIS,ipT,iCase,iSym,iVecC2)
    if (do_csf) call Read_T(nAS,nIS,ipTanti,iCase,iSym,7)
  end if

  TJVX(:,:,:,:) = Zero

  do IT=1,NT
    ITABS = IT+NAES(ISYT)
    iTtot = iT+nFro(iSyT)+nIsh(iSyT)
    do IJ=1,NJ
      !IJABS = IJ+NIES(ISYJ)
      iJtot = iJ+nFro(iSyJ)

      do IV=1,NV
        IVABS = IV+NAES(ISYV)
        if ((ISYV == ISYX) .and. (IBGRP == 1)) then !! not sure
          !! ONEADD contributions
          IW1 = KTUV(ITABS,IVABS,IVABS)-NTUVES(ISYM)
          IW2 = IJ
          IW = IW1+NAS*(IW2-1)

          DPT2C(iTtot+nBas(iSyT)*(iJtot-1)) = DPT2C(iTtot+nBas(iSyT)*(iJtot-1))+Two*GA_Arrays(ipT)%A(IW)
          if (do_csf) DPT2Canti(iTtot+nBas(iSyT)*(iJtot-1)) = DPT2Canti(iTtot+nBas(iSyT)*(iJtot-1))+Two*GA_Arrays(ipTanti)%A(IW)
        end if
        do IX=1,NX
          IXABS = IX+NAES(ISYX)
          IW1 = KTUV(ITABS,IVABS,IXABS)-NTUVES(ISYM)
          IW2 = IJ
          IW = IW1+NAS*(IW2-1)
          TJVX(IT,IJ,IV,IX) = GA_Arrays(ipT)%A(IW)
        end do
      end do
    end do
  end do

  call DGEMM_('T','N',NV*NX,NCHO,NT*NJ,One,TJVX,NT*NJ,Cho_Bra,NT*NJ,One,Cho_KetD,NV*NX)
  call DGEMM_('N','N',NT*NJ,NCHO,NV*NX,One,TJVX,NT*NJ,Cho_Ket,NV*NX,One,Cho_BraD,NT*NJ)

  call Deallocate_GA_Array(ipT)
  if (do_csf) call Deallocate_GA_Array(ipTanti)

end subroutine OLagNS_RI_A

subroutine OLagNS_RI_B(ISYI,ISYK,NT,NJ,NV,NL,TJVL,Cho_Bra,Cho_Ket,Cho_BraD,Cho_KetD,NCHO)

  integer(kind=iwp), intent(in) :: ISYI, ISYK, NT, NJ, NV, NL, NCHO
  real(kind=wp), intent(out) :: TJVL(NT,NJ,NV,NL)
  real(kind=wp), intent(in) :: Cho_Bra(NT,NJ,NCHO), Cho_Ket(NV,NL,NCHO)
  real(kind=wp), intent(inout) :: Cho_BraD(NT,NJ,NCHO), Cho_KetD(NV,NL,NCHO)
  integer(kind=iwp) :: IJ, IL, IT, IV

  ISYJ = ISYI
  ISYL = ISYK

  ISYT = Mul(JSYM,ISYJ)
  ISYV = Mul(JSYM,ISYL)
  if (ISYT < ISYV) return
  ISYM = Mul(ISYJ,ISYL) !!

  nINP = nINDEP(iSym,2)
  nINM = nINDEP(iSym,3)
  if (nINP > 0) then
    ! The plus combination:
    ICASE = 2
    NASP = NTGEU(ISYM)
    NISP = NIGEJ(ISYM)
    NWBP = NASP*NISP
  else
    NWBP = 0
  end if
  if (nINM > 0) then
    ! The minus combination:
    ICASE = 3
    NASM = NTGTU(ISYM)
    NISM = NIGTJ(ISYM)
    NWBM = NASM*NISM
  else
    NWBM = 0
  end if
  if (max(NWBP,NWBM) <= 0) return

  TJVL(:,:,:,:) = Zero

  if ((NWBP > 0) .and. (NINDEP(ISYM,2) > 0)) then
    !! Read the T-amplitude
    ICASE = 2
    nASP = nASup(iSym,iCase)
    if (nINP /= 0) then
      nISP = nISup(iSym,iCase)
      nVec = nASP*nISP
      if (nVec /= 0) call Read_T(nASP,nISP,ipTP,iCase,iSym,iVecC2)

      do IT=1,NT
        ITABS = IT+NAES(ISYT)
        IVMAX = NV
        if (ISYV == ISYT) IVMAX = IT
        do IV=1,IVMAX
          IVABS = IV+NAES(ISYV)
          SCL1 = Half
          IW1 = KTGEU(ITABS,IVABS)-NTGEUES(ISYM)
          if (ITABS == IVABS) SCL1 = Quart
          do IJ=1,NJ
            IJABS = IJ+NIES(ISYJ)
            do IL=1,NL
              ILABS = IL+NIES(ISYL)
              SCL = SCL1
              if (IJABS >= ILABS) then
                IW2 = KIGEJ(IJABS,ILABS)-NIGEJES(ISYM)
                if (IJABS == ILABS) SCL = SQ2*SCL1
              else
                IW2 = KIGEJ(ILABS,IJABS)-NIGEJES(ISYM)
              end if
              IW = IW1+NASP*(IW2-1)
              TJVL(IT,IJ,IV,IL) = SCL*GA_Arrays(ipTP)%A(IW)
            end do
          end do
        end do
      end do

      call Deallocate_GA_Array(ipTP)
    end if
  end if

  if (NINDEP(ISYM,3) > 0) then
    !! Read the T-amplitude
    ICASE = 3
    nASM = nASup(iSym,iCase)
    if (nINM /= 0) then
      nISM = nISup(iSym,iCase)
      nVec = nASM*nISM
      if (nVec /= 0) call Read_T(nASM,nISM,ipTM,iCase,iSym,iVecC2)

      do IT=1,NT
        ITABS = IT+NAES(ISYT)
        IVMAX = NV
        if (ISYV == ISYT) IVMAX = IT-1
        do IV=1,IVMAX
          IVABS = IV+NAES(ISYV)
          IW1 = KTGTU(ITABS,IVABS)-NTGTUES(ISYM)
          do IJ=1,NJ
            IJABS = IJ+NIES(ISYJ)
            do IL=1,NL
              ILABS = IL+NIES(ISYL)
              if (IJABS > ILABS) then
                IW2 = KIGTJ(IJABS,ILABS)-NIGTJES(ISYM)
                SCL = Half
              else if (IJABS < ILABS) then
                IW2 = KIGTJ(ILABS,IJABS)-NIGTJES(ISYM)
                SCL = -Half
              else
                cycle
              end if
              IW = IW1+NASM*(IW2-1)
              TJVL(IT,IJ,IV,IL) = TJVL(IT,IJ,IV,IL)+SCL*GA_Arrays(ipTM)%A(IW)
            end do
          end do
        end do
      end do

      call Deallocate_GA_Array(ipTM)
    end if
  end if

  if ((nINP > 0) .or. (nINM > 0)) then
    call DGEMM_('T','N',NV*NL,NCHO,NT*NJ,One,TJVL,NT*NJ,Cho_Bra,NT*NJ,One,Cho_KetD,NV*NL)
    call DGEMM_('N','N',NT*NJ,NCHO,NV*NL,One,TJVL,NT*NJ,Cho_Ket,NV*NL,One,Cho_BraD,NT*NJ)
  end if

end subroutine OLagNS_RI_B

subroutine OLagNS_RI_C(ISYI,ISYK,NA,NU,NV,NX,AUVX,Cho_Bra,Cho_Ket,Cho_BraD,Cho_KetD,NCHO)

  integer(kind=iwp), intent(in) :: ISYI, ISYK, NA, NU, NV, NX, NCHO
  real(kind=wp), intent(out) :: AUVX(NA,NU,NV,NX)
  real(kind=wp), intent(in) :: Cho_Bra(NA,NU,NCHO), Cho_Ket(NV,NX,NCHO)
  real(kind=wp), intent(inout) :: Cho_BraD(NA,NU,NCHO), Cho_KetD(NV,NX,NCHO)
  integer(kind=iwp) :: IA, IU, IV, IX
  real(kind=wp) :: ValCF

  ISYU = ISYI
  ISYX = ISYK

  ISYA = Mul(JSYM,ISYU)
  ISYV = Mul(JSYM,ISYX)
  ISYM = ISYA !!
  if (NINDEP(ISYM,4) == 0) return
  NAS = NTUV(ISYM)
  NIS = NSSH(ISYM)
  NWC = NAS*NIS
  if (NWC == 0) return

  ! ---- C

  !! Read the T-amplitude
  ICASE = 4
  nIN = nINDEP(iSym,iCase)
  nAS = nASup(iSym,iCase)
  if (nIN == 0) return
  nIS = nISup(iSym,iCase)
  nVec = nIN*nIS
  if (nVec /= 0) then
    call Read_T(nAS,nIS,ipT,iCase,iSym,iVecC2)
    if (do_csf) call Read_T(nAS,nIS,ipTanti,iCase,iSym,7)
  end if

  AUVX(:,:,:,:) = Zero

  nBasA = nBas(iSyA)
  do IA=1,NA
    iAtot = iA+nFro(iSyA)+nIsh(iSyA)+nAsh(iSyA)
    do IU=1,NU
      IUABS = IU+NAES(ISYU)
      iUtot = iU+nFro(iSyU)+nIsh(iSyU)
      do IV=1,NV
        IVABS = IV+NAES(ISYV)
        ValCF = Zero
        if (ISYV == ISYX) then !! not sure
          !! ONEADD contributions
          IW1 = KTUV(IUABS,IVABS,IVABS)-NTUVES(ISYM)
          IW2 = IA
          IW = IW1+NAS*(IW2-1)

          ValCF = GA_Arrays(ipT)%A(IW)*Two
          if (IBGRP == 1) then
            DPT2C(iAtot+nBasA*(iUtot-1)) = DPT2C(iAtot+nBasA*(iUtot-1))+ValCF
            if (do_csf) DPT2Canti(iAtot+nBasA*(iUtot-1)) = DPT2Canti(iAtot+nBasA*(iUtot-1))+Two*GA_Arrays(ipTanti)%A(IW)
          end if
          ValCF = ValCF*SCLNEL
        end if
        do IX=1,NX
          IXABS = IX+NAES(ISYX)
          IW1 = KTUV(IUABS,IVABS,IXABS)-NTUVES(ISYM)
          IW2 = IA
          IW = IW1+NAS*(IW2-1)

          AUVX(IA,IU,IV,IX) = AUVX(IA,IU,IV,IX)+GA_Arrays(ipT)%A(IW)
          AUVX(IA,IX,IU,IX) = AUVX(IA,IX,IU,IX)-ValCF*Half
        end do
      end do
    end do
  end do

  call DGEMM_('T','N',NV*NX,NCHO,NA*NU,One,AUVX,NA*NU,Cho_Bra,NA*NU,One,Cho_KetD,NV*NX)
  call DGEMM_('N','N',NA*NU,NCHO,NV*NX,One,AUVX,NA*NU,Cho_Ket,NV*NX,One,Cho_BraD,NA*NU)

  call Deallocate_GA_Array(ipT)
  if (do_csf) call Deallocate_GA_Array(ipTanti)

end subroutine OLagNS_RI_C

subroutine OLagNS_RI_D1(ISYI,ISYK,NA,NJ,NV,NX,AJVX,Cho_Bra,Cho_Ket,Cho_BraD,Cho_KetD,NCHO)

  integer(kind=iwp), intent(in) :: ISYI, ISYK, NA, NJ, NV, NX, NCHO
  real(kind=wp), intent(out) :: AJVX(NV,NX,NA*NJ)
  real(kind=wp), intent(in) :: Cho_Bra(NA*NJ,NCHO), Cho_Ket(NV,NX,NCHO)
  real(kind=wp), intent(inout) :: Cho_BraD(NA*NJ,NCHO), Cho_KetD(NV,NX,NCHO)
  integer(kind=iwp) :: IA, IASTA, IJ, IJSTA, IOFFD(8,8), ISA, ISW, IV, IX

  ISYJ = ISYI
  ISYX = ISYK

  do ISW=1,NSYM
    IO = 0
    do ISA=1,NSYM
      IOFFD(ISA,ISW) = IO
      ISI = Mul(ISA,ISW)
      IO = IO+NSSH(ISA)*NISH(ISI)
    end do
  end do

  ISYA = Mul(JSYM,ISYJ)
  ISYV = Mul(JSYM,ISYX)
  ISYM = JSYM !!!
  if (NINDEP(ISYM,5) == 0) return
  NAS1 = NTU(ISYM)
  NAS = 2*NAS1
  NIS = NISUP(ISYM,5)
  NWD = NAS*NIS
  if (NWD == 0) return

  ! ---- D1

  !! Read the T-amplitude
  ICASE = 5
  nIN = nINDEP(iSym,iCase)
  nAS = nASup(iSym,iCase)
  if (nIN /= 0) then
    nIS = nISup(iSym,iCase)
    nVec = nAS*nIS
    if (nVec /= 0) then
      call Read_T(nAS,nIS,ipT,iCase,iSym,iVecC2)
      if (do_csf) call Read_T(nAS,nIS,ipTanti,iCase,iSym,7)
    end if
  end if

  NBXSZA = NSECBX
  NBXSZJ = NINABX

  do IASTA=1,NA,NBXSZA
    IAEND = min(IASTA-1+NBXSZA,NA)
    NASZ = IAEND-IASTA+1
    do IJSTA=1,NJ,NBXSZJ
      IJEND = min(IJSTA-1+NBXSZJ,NJ)
      NJSZ = IJEND-IJSTA+1

      IAJSTA = 1+NJ*(IASTA-1)+NASZ*(IJSTA-1)
      AJVX(:,:,1:NASZ*NJSZ) = Zero

      nBasA = nBas(iSyA)
      IAJ = 0
      do IJ=IJSTA,IJEND
        iJtot = iJ+nFro(iSyJ)
        do IA=IASTA,IAEND
          iAtot = iA+nFro(iSyA)+nIsh(iSyA)+nAsh(iSyA)
          IAJ = IAJ+1
          do IX=1,NX
            IXABS = IX+NAES(ISYX)
            iXtot = iX+nFro(iSyX)+nIsh(iSyX)
            do IV=1,NV
              IVABS = IV+NAES(ISYV)
              iVtot = iV+nFro(iSyV)+nIsh(iSyV)
              IW1 = KTU(IVABS,IXABS)-NTUES(ISYM)
              IW2 = IOFFD(ISYA,ISYM)+IJ+NJ*(IA-1)
              IW = IW1+NAS*(IW2-1)

              if ((iVtot == iXtot) .and. (IBGRP == 1)) then
                DPT2C(iAtot+nBasA*(iJtot-1)) = DPT2C(iAtot+nBasA*(iJtot-1))+Two*GA_Arrays(ipT)%A(IW)
                if (do_csf) DPT2Canti(iAtot+nBasA*(iJtot-1)) = DPT2Canti(iAtot+nBasA*(iJtot-1))+Two*GA_Arrays(ipTanti)%A(IW)
              end if
              AJVX(IV,IX,IAJ) = GA_Arrays(ipT)%A(IW)
            end do
          end do
        end do
      end do

      call DGEMM_('T','N',NASZ*NJSZ,NCHO,NV*NX,One,AJVX,NV*NX,Cho_Ket,NV*NX,One,Cho_BraD(IAJSTA,1),NA*NJ)
      call DGEMM_('N','N',NV*NX,NCHO,NASZ*NJSZ,One,AJVX,NV*NX,Cho_Bra(IAJSTA,1),NA*NJ,One,Cho_KetD,NV*NX)

    end do
  end do

  call Deallocate_GA_Array(ipT)
  if (do_csf) call Deallocate_GA_Array(ipTanti)

end subroutine OLagNS_RI_D1

subroutine OLagNS_RI_D2(ISYI,ISYK,NA,NU,NV,NL,AUVL,Cho_Bra,Cho_Ket,Cho_BraD,Cho_KetD,NCHO)

  integer(kind=iwp), intent(in) :: ISYI, ISYK, NA, NU, NV, NL, NCHO
  real(kind=wp), intent(out) :: AUVL(NA,NU,NV,NL)
  real(kind=wp), intent(in) :: Cho_Bra(NA,NU,NCHO), Cho_Ket(NV,NL,NCHO)
  real(kind=wp), intent(inout) :: Cho_BraD(NA,NU,NCHO), Cho_KetD(NV,NL,NCHO)
  integer(kind=iwp) :: IA, IL, IOFFD(8,8), ISYA, ISYW, IU, IV

  ISYU = ISYI
  ISYL = ISYK

  do ISYW=1,NSYM
    IO = 0
    do ISYA=1,NSYM
      IOFFD(ISYA,ISYW) = IO
      ISYII = Mul(ISYA,ISYW)
      IO = IO+NSSH(ISYA)*NISH(ISYII)
    end do
  end do

  ISYA = Mul(JSYM,ISYU)
  ISYV = Mul(JSYM,ISYL)
  ISYM = Mul(ISYU,ISYV)
  if (NINDEP(ISYM,5) == 0) return
  NAS1 = NTU(ISYM)
  NAS = 2*NAS1
  NIS = NISUP(ISYM,5)
  NWD = NAS*NIS
  if (NWD == 0) return

  ! ---- D2

  !! Read the T-amplitude
  ICASE = 5
  nIN = nINDEP(iSym,iCase)
  nAS = nASup(iSym,iCase)
  if (nIN /= 0) then
    nIS = nISup(iSym,iCase)
    nVec = nAS*nIS
    if (nVec /= 0) then
      call Read_T(nAS,nIS,ipT,iCase,iSym,iVecC2)
      if (do_csf) call Read_T(nAS,nIS,ipTanti,iCase,iSym,7)
    end if
  end if

  AUVL(:,:,:,:) = Zero

  do IA=1,NA
    do IU=1,NU
      IUABS = IU+NAES(ISYU)
      do IV=1,NV
        IVABS = IV+NAES(ISYV)
        do IL=1,NL
          IW1 = NAS1+KTU(IVABS,IUABS)-NTUES(ISYM)
          IW2 = IOFFD(ISYA,ISYM)+IL+NL*(IA-1)
          IW = IW1+NAS*(IW2-1)
          AUVL(IA,IU,IV,IL) = GA_Arrays(ipT)%A(IW)
        end do
      end do
    end do
  end do

  call DGEMM_('T','N',NV*NL,NCHO,NA*NU,One,AUVL,NA*NU,Cho_Bra,NA*NU,One,Cho_KetD,NV*NL)
  call DGEMM_('N','N',NA*NU,NCHO,NV*NL,One,AUVL,NA*NU,Cho_Ket,NV*NL,One,Cho_BraD,NA*NU)

  if ((nIN /= 0) .and. (nVec /= 0)) then
    call Deallocate_GA_Array(ipT)
    if (do_csf) call Deallocate_GA_Array(ipTanti)
  end if

end subroutine OLagNS_RI_D2

subroutine OLagNS_RI_E(ISYI,ISYK,NA,NJ,NV,NL,AJVL,Cho_Bra,Cho_Ket,Cho_BraD,Cho_KetD,NCHO)

  integer(kind=iwp), intent(in) :: ISYI, ISYK, NA, NJ, NV, NL, NCHO
  real(kind=wp), intent(out) :: AJVL(NV,NL,NA*NJ)
  real(kind=wp), intent(in) :: Cho_Bra(NA*NJ,NCHO), Cho_Ket(NV,NL,NCHO)
  real(kind=wp), intent(inout) :: Cho_BraD(NA*NJ,NCHO), Cho_KetD(NV,NL,NCHO)
  integer(kind=iwp) :: IA, IASTA, IJ, IJSTA, IL, IOFF1(8), IOFF2(8), ISA, IV

  ISYJ = ISYI
  ISYL = ISYK

  ISYA = Mul(JSYM,ISYJ)
  ISYV = Mul(JSYM,ISYL)
  ISYM = ISYV
  ISYJL = Mul(ISYJ,ISYL)

  ! Set up offset table:
  IO1 = 0
  IO2 = 0
  do ISA=1,NSYM
    IOFF1(ISA) = IO1
    IOFF2(ISA) = IO2
    ISIJ = Mul(ISA,ISYM)
    IO1 = IO1+NSSH(ISA)*NIGEJ(ISIJ)
    IO2 = IO2+NSSH(ISA)*NIGTJ(ISIJ)
  end do

  NAS = NASH(ISYM)
  NISP = NISUP(ISYM,6)
  NISM = NISUP(ISYM,7)
  !NIS = NISP+NISM
  NWEP = NAS*NISP
  NWEM = NAS*NISM
  NW = NWEP+NWEM
  if (NW == 0) return

  ! ---- EP

  if (NWEP > 0) then
    !! Read the T-amplitude
    ICASE = 6
    nINP = nINDEP(iSym,iCase)
    nASP = nASup(iSym,iCase)
    if (nINP /= 0) then
      nISP = nISup(iSym,iCase)
      nVec = nINP*nISP
      if (nVec /= 0) call Read_T(nASP,nISP,ipTP,iCase,iSym,iVecC2)

      NBXSZA = NSECBX
      NBXSZJ = NINABX

      do IASTA=1,NA,NBXSZA
        IAEND = min(IASTA-1+NBXSZA,NA)
        NASZ = IAEND-IASTA+1
        do IJSTA=1,NJ,NBXSZJ
          IJEND = min(IJSTA-1+NBXSZJ,NJ)
          NJSZ = IJEND-IJSTA+1

          IAJSTA = 1+NJ*(IASTA-1)+NASZ*(IJSTA-1)
          AJVL(:,:,1:NASZ*NJSZ) = Zero

          IAJ = 0
          do IJ=IJSTA,IJEND
            IJABS = IJ+NIES(ISYJ)
            do IA=IASTA,IAEND
              !IAABS = IA+NSES(ISYA)
              IAJ = IAJ+1

              do IV=1,NV
                !IVABS = IV+NAES(ISYV)
                do IL=1,NL
                  ILABS = IL+NIES(ISYL)
                  SCL = SQ05
                  if (IJABS >= ILABS) then
                    JGEL = KIGEJ(IJABS,ILABS)-NIGEJES(ISYJL)
                    if (IJABS == ILABS) SCL = One
                  else
                    JGEL = KIGEJ(ILABS,IJABS)-NIGEJES(ISYJL)
                  end if
                  IW1 = IV
                  IW2 = IA+NA*(JGEL-1)+IOFF1(ISYA)
                  IW = IW1+NAS*(IW2-1)

                  AJVL(IV,IL,IAJ) = SCL*GA_Arrays(ipTP)%A(IW)
                end do
              end do
            end do
          end do

          call DGEMM_('T','N',NASZ*NJSZ,NCHO,NV*NL,One,AJVL,NV*NL,Cho_Ket,NV*NL,One,Cho_BraD(IAJSTA,1),NA*NJ)
          call DGEMM_('N','N',NV*NL,NCHO,NASZ*NJSZ,One,AJVL,NV*NL,Cho_Bra(IAJSTA,1),NA*NJ,One,Cho_KetD,NV*NL)

        end do
      end do

      call Deallocate_GA_Array(ipTP)
    end if
  end if

  ! ---- EM

  if (NWEM > 0) then
    !! Read the T-amplitude
    ICASE = 7
    nINM = nINDEP(iSym,iCase)
    nASM = nASup(iSym,iCase)
    if (nINM /= 0) then
      nISM = nISup(iSym,iCase)
      nVec = nINM*nISM
      if (nVec /= 0) call Read_T(nASM,nISM,ipTM,iCase,iSym,iVecC2)

      NBXSZA = NSECBX
      NBXSZJ = NINABX

      do IASTA=1,NA,NBXSZA
        IAEND = min(IASTA-1+NBXSZA,NA)
        NASZ = IAEND-IASTA+1
        do IJSTA=1,NJ,NBXSZJ
          IJEND = min(IJSTA-1+NBXSZJ,NJ)
          NJSZ = IJEND-IJSTA+1

          IAJSTA = 1+NJ*(IASTA-1)+NASZ*(IJSTA-1)
          AJVL(:,:,1:NASZ*NJSZ) = Zero

          IAJ = 0
          do IJ=IJSTA,IJEND
            IJABS = IJ+NIES(ISYJ)
            do IA=IASTA,IAEND
              !IAABS = IA+NSES(ISYA)
              IAJ = IAJ+1

              do IV=1,NV
                !IVABS = IV+NAES(ISYV)
                do IL=1,NL
                  ILABS = IL+NIES(ISYL)
                  if (IJABS /= ILABS) then
                    if (IJABS > ILABS) then
                      SCL = SQ32
                      JGTL = KIGTJ(IJABS,ILABS)-NIGTJES(ISYJL)
                    else
                      SCL = -SQ32
                      JGTL = KIGTJ(ILABS,IJABS)-NIGTJES(ISYJL)
                    end if
                    IW1 = IV
                    IW2 = IA+NA*(JGTL-1)+IOFF2(ISYA)
                    IW = IW1+NAS*(IW2-1)

                    AJVL(IV,IL,IAJ) = SCL*GA_Arrays(ipTM)%A(IW)
                  end if
                end do
              end do
            end do
          end do

          call DGEMM_('T','N',NASZ*NJSZ,NCHO,NV*NL,One,AJVL,NV*NL,Cho_Ket,NV*NL,One,Cho_BraD(IAJSTA,1),NA*NJ)
          call DGEMM_('N','N',NV*NL,NCHO,NASZ*NJSZ,One,AJVL,NV*NL,Cho_Bra(IAJSTA,1),NA*NJ,One,Cho_KetD,NV*NL)

        end do
      end do

      call Deallocate_GA_Array(ipTM)
    end if
  end if

end subroutine OLagNS_RI_E

subroutine OLagNS_RI_F(ISYI,ISYK,NA,NU,NC,NX,AUCX,Cho_Bra,Cho_Ket,Cho_BraD,Cho_KetD,NCHO)

  integer(kind=iwp), intent(in) :: ISYI, ISYK, NA, NU, NC, NX, NCHO
  real(kind=wp), intent(out) :: AUCX(NA,NU,NC,NX)
  real(kind=wp), intent(in) :: Cho_Bra(NA,NU,NCHO), Cho_Ket(NC,NX,NCHO)
  real(kind=wp), intent(inout) :: Cho_BraD(NA,NU,NCHO), Cho_KetD(NC,NX,NCHO)
  integer(kind=iwp) :: IA, IC, IU, IX

  ISYU = ISYI
  ISYX = ISYK

  if (ISYU < ISYX) return

  ISYA = Mul(JSYM,ISYU)
  ISYC = Mul(JSYM,ISYX)
  ISYM = Mul(ISYU,ISYX) !!

  nINP = NINDEP(ISYM,8)
  nINM = NINDEP(ISYM,9)
  if (nINP > 0) then
    ! The plus combination:
    NASP = NTGEU(ISYM)
    NISP = NAGEB(ISYM)
    NWFP = NASP*NISP
  else
    NWFP = 0
  end if
  if (nINM > 0) then
    ICASE = 9
    ! The minus combination:
    NASM = NTGTU(ISYM)
    NISM = NAGTB(ISYM)
    NWFM = NASM*NISM
  else
    NWFM = 0
  end if
  if (NWFP+NWFM <= 0) return

  AUCX(:,:,:,:) = Zero

  ! ---- FP

  if ((NWFP > 0) .and. (NINDEP(ISYM,8) > 0)) then
    !! Read the T-amplitude
    ICASE = 8
    nASP = nASup(iSym,iCase)
    if (nINP /= 0) then
      nISP = nISup(iSym,iCase)
      nVec = nINP*nISP
      if (nVec /= 0) call Read_T(nASP,nISP,ipTP,iCase,iSym,iVecC2)

      do IU=1,NU
        IUABS = IU+NAES(ISYU)
        IXMAX = NX
        if (ISYU == ISYX) IXMAX = IU
        do IX=1,IXMAX
          IXABS = IX+NAES(ISYX)
          SCL1 = Half
          if (IUABS == IXABS) SCL1 = Quart
          IW1 = KTGEU(IUABS,IXABS)-NTGEUES(ISYM)
          do IA=1,NA
            IAABS = IA+NSES(ISYA)
            do IC=1,NC
              ICABS = IC+NSES(ISYC)
              SCL = SCL1
              if (IAABS >= ICABS) then
                IW2 = KAGEB(IAABS,ICABS)-NAGEBES(ISYM)
                if (IAABS == ICABS) SCL = SQ2*SCL1
              else
                IW2 = KAGEB(ICABS,IAABS)-NAGEBES(ISYM)
              end if
              IW = IW1+NASP*(IW2-1)
              AUCX(IA,IU,IC,IX) = SCL*GA_Arrays(ipTP)%A(IW)
            end do
          end do
        end do
      end do

      call Deallocate_GA_Array(ipTP)
    end if
  end if

  ! ---- FM

  if ((NWFM > 0) .and. (NINDEP(ISYM,9) > 0)) then
    !! Read the T-amplitude
    ICASE = 9
    nASM = nASup(iSym,iCase)
    if (nINM /= 0) then
      nISM = nISup(iSym,iCase)
      nVec = nINM*nISM
      if (nVec /= 0) call Read_T(nASM,nISM,ipTM,iCase,iSym,iVecC2)

      do IU=1,NU
        IUABS = IU+NAES(ISYU)
        IXMAX = NX
        if (ISYU == ISYX) IXMAX = IU-1
        do IX=1,IXMAX
          IXABS = IX+NAES(ISYX)
          IW1 = KTGTU(IUABS,IXABS)-NTGTUES(ISYM)
          do IA=1,NA
            IAABS = IA+NSES(ISYA)
            do IC=1,NC
              ICABS = IC+NSES(ISYC)
              if (IAABS > ICABS) then
                IW2 = KAGTB(IAABS,ICABS)-NAGTBES(ISYM)
                SCL = -Half
              else if (IAABS < ICABS) then
                IW2 = KAGTB(ICABS,IAABS)-NAGTBES(ISYM)
                SCL = Half
              else
                cycle
              end if
              IW = IW1+NASM*(IW2-1)
              AUCX(IA,IU,IC,IX) = AUCX(IA,IU,IC,IX)+SCL*GA_Arrays(ipTM)%A(IW)
            end do
          end do
        end do
      end do

      call Deallocate_GA_Array(ipTM)
    end if
  end if

  if ((nINP > 0) .or. (nINM > 0)) then
    call DGEMM_('T','N',NC*NX,NCHO,NA*NU,One,AUCX,NA*NU,Cho_Bra,NA*NU,One,Cho_KetD,NC*NX)
    call DGEMM_('N','N',NA*NU,NCHO,NC*NX,One,AUCX,NA*NU,Cho_Ket,NC*NX,One,Cho_BraD,NA*NU)
  end if

end subroutine OLagNS_RI_F

subroutine OLagNS_RI_G(ISYI,ISYK,NA,NU,NC,NL,AUCL,NAUCL,Cho_Bra,Cho_Ket,Cho_BraD,Cho_KetD,NCHO)

  integer(kind=iwp), intent(in) :: ISYI, ISYK, NA, NU, NC, NL, NAUCL, NCHO
  real(kind=wp), intent(out) :: AUCL(NA,NU,NAUCL/(NA*NU))
  real(kind=wp), intent(in) :: Cho_Bra(NA,NU,NCHO), Cho_Ket(NC*NL,NCHO)
  real(kind=wp), intent(inout) :: Cho_BraD(NA,NU,NCHO), Cho_KetD(NC*NL,NCHO)
  integer(kind=iwp) :: IA, IC, ICSTA, IL, ILSTA, IOFF1(8), IOFF2(8), iPass, ISI, IU, nPass
  logical(kind=iwp) :: DoM, DoP

  ISYU = ISYI
  ISYL = ISYK

  ISYA = Mul(JSYM,ISYU)
  ISYC = Mul(JSYM,ISYL)
  ISYM = ISYU
  ISYAC = Mul(ISYA,ISYC)
  ! Set up offset table:
  IO1 = 0
  IO2 = 0
  do ISI=1,NSYM
    IOFF1(ISI) = IO1
    IOFF2(ISI) = IO2
    ISAB = Mul(ISI,ISYM)
    IO1 = IO1+NISH(ISI)*NAGEB(ISAB)
    IO2 = IO2+NISH(ISI)*NAGTB(ISAB)
  end do

  ! Allocate W with parts WP,WM
  NAS = NASH(ISYM)
  NISP = NISUP(ISYM,10)
  NISM = NISUP(ISYM,11)
  !NIS = NISP+NISM
  NWGP = NAS*NISP
  NWGM = NAS*NISM
  !NWG = NWGP+NWGM

  !LDGP = NAS
  !LDGM = NAS

  ! ---- GP and GM
  ! Both are scattered into the same AUCL block, which is contracted once if they fit in memory, otherwise one after the other.

  if (nINDEP(ISYM,10)*NISP+nINDEP(ISYM,11)*NISM == 0) return

  nPass = 1
  if (NWGP > 0) then
    if (NWGM > 0) then
      if (.not. T_Fits(NAS,NISP,NAS,NISM)) nPass = 2
    end if
  end if

  NBXSZC = NSECBX
  KCL = NAUCL/(NA*NU)
  NBXSZL = KCL/NC
  if (NBXSZL <= 0) then
    write(u6,*) 'Not enough memory in ADDRHSG, I give up'
    call Abend()
  end if

  do iPass=1,nPass

    !! Read the T-amplitudes
    ICASE = 10
    nINP = nINDEP(iSym,iCase)
    nASP = nASup(iSym,iCase)
    DoP = .false.
    if ((nINP /= 0) .and. ((nPass == 1) .or. (iPass == 1))) then
      nISP = nISup(iSym,iCase)
      DoP = nINP*nISP /= 0
      if (DoP) call Read_T(nASP,nISP,ipTP,iCase,iSym,iVecC2)
    end if

    ICASE = 11
    nINM = nINDEP(iSym,iCase)
    nASM = nASup(iSym,iCase)
    DoM = .false.
    if ((nINM /= 0) .and. ((nPass == 1) .or. (iPass == 2))) then
      nISM = nISup(iSym,iCase)
      DoM = nINM*nISM /= 0
      if (DoM) call Read_T(nASM,nISM,ipTM,iCase,iSym,iVecC2)
    end if

    if (DoP .or. DoM) then

      do ICSTA=1,NC,NBXSZC
        ICEND = min(ICSTA-1+NBXSZC,NC)
        NCSZ = ICEND-ICSTA+1
        do ILSTA=1,NL,NBXSZL
          ILEND = min(ILSTA-1+NBXSZL,NL)
          NLSZ = ILEND-ILSTA+1

          ICLSTA = 1+NL*(ICSTA-1)+NCSZ*(ILSTA-1)
          !! GP fills the whole block
          if (.not. DoP) AUCL(:,:,1:NCSZ*NLSZ) = Zero

          !! GP
          if (DoP) then
            ICL = 0
            do IL=ILSTA,ILEND
              do IC=ICSTA,ICEND
                ICABS = IC+NSES(ISYC)
                ICL = ICL+1

                do IA=1,NA
                  IAABS = IA+NSES(ISYA)
                  SCL = SQ05
                  if (IAABS >= ICABS) then
                    IAGEC = KAGEB(IAABS,ICABS)-NAGEBES(ISYAC)
                    if (IAABS == ICABS) SCL = One
                  else
                    IAGEC = KAGEB(ICABS,IAABS)-NAGEBES(ISYAC)
                  end if
                  IW2 = IL+NL*(IAGEC-1)+IOFF1(ISYL)
                  IW = 1+NAS*(IW2-1)
                  do IU=1,NU
                    AUCL(IA,IU,ICL) = SCL*GA_Arrays(ipTP)%A(IW+IU-1)
                  end do
                end do
              end do
            end do
          end if

          !! GM
          if (DoM) then
            ICL = 0
            do IL=ILSTA,ILEND
              do IC=ICSTA,ICEND
                ICABS = IC+NSES(ISYC)
                ICL = ICL+1

                do IA=1,NA
                  IAABS = IA+NSES(ISYA)
                  if (IAABS > ICABS) then
                    IAGTC = KAGTB(IAABS,ICABS)-NAGTBES(ISYAC)
                    SCL = SQ32
                  else if (IAABS < ICABS) then
                    IAGTC = KAGTB(ICABS,IAABS)-NAGTBES(ISYAC)
                    SCL = -SQ32
                  else
                    cycle
                  end if
                  IW2 = IL+NL*(IAGTC-1)+IOFF2(ISYL)
                  IW = 1+NAS*(IW2-1)
                  do IU=1,NU
                    AUCL(IA,IU,ICL) = AUCL(IA,IU,ICL)+SCL*GA_Arrays(ipTM)%A(IW+IU-1)
                  end do
                end do
              end do
            end do
          end if

          call DGEMM_('N','N',NA*NU,NCHO,ICL,One,AUCL,NA*NU,Cho_Ket(ICLSTA,1),NC*NL,One,Cho_BraD,NA*NU)
          call DGEMM_('T','N',ICL,NCHO,NA*NU,One,AUCL,NA*NU,Cho_Bra,NA*NU,One,Cho_KetD(ICLSTA,1),NC*NL)

        end do
      end do

    end if

    if (DoP) call Deallocate_GA_Array(ipTP)
    if (DoM) call Deallocate_GA_Array(ipTM)

  end do

end subroutine OLagNS_RI_G

!! ADDRHSH
subroutine OLagNS_RI_H(ISYI,ISYK,NA,NJ,NC,NL,AJCL,NAJCL,Cho_Bra,Cho_Ket,Cho_BraD,Cho_KetD,NCHO)

  integer(kind=iwp), intent(in) :: ISYI, ISYK, NA, NJ, NC, NL, NAJCL, NCHO
  real(kind=wp), intent(out) :: AJCL(NC*NL,NAJCL/(NC*NL))
  real(kind=wp), intent(in) :: Cho_Bra(NA*NJ,NCHO), Cho_Ket(NC*NL,NCHO)
  real(kind=wp), intent(inout) :: Cho_BraD(NA*NJ,NCHO), Cho_KetD(NC*NL,NCHO)
  integer(kind=iwp) :: IA, IASTA, IC, ICSTA, IJ, IJHI, IJHIM, IJHIP, IJLO, IJLOM, IJLOP, IJSTA, IL, ILSTA, iPass, IWM0, IWP0, &
                       JHIM, JHIP, JLOM, JLOP, lgDum, nPass
  real(kind=wp) :: SCLM, SCLM1, SCLP, SCLP1
  logical(kind=iwp) :: DoM, DoP, Sym_AJCL, ViewM, ViewP

  ISYJ = ISYI
  ISYL = ISYK

  if (ISYJ < ISYL) return
  ISYA = Mul(JSYM,ISYJ)
  ISYC = Mul(JSYM,ISYL)
  ISYM = Mul(ISYA,ISYC)
  ISYAC = ISYM
  ISYJL = ISYM

  NASP = NAGEB(ISYM)
  NISP = NIGEJ(ISYM)
  NWHP = NASP*NISP
  if (NWHP == 0) return
  NASM = NAGTB(ISYM)
  NISM = NIGTJ(ISYM)
  NWHM = NASM*NISM

  !LDHP = NASP
  !LDHM = NASM

  ! Columns of the blocks: all, or with case H in chunks (OLagNS_RI_HPass) those of the batch (T + lambda/2 of them in
  ! the arrays of Schur_H_Get), and then the range of j (the larger index of the pair jl) occurring in them (H_J_Range)
  JLOP = 1
  JHIP = NISP
  JLOM = 1
  JHIM = NISM
  IJLO = 1
  IJHI = NJ
  if (HChunkPass) then
    call Schur_H_Chunk(ISYM,12,ipTP,lgDum,JLOP,JHIP)
    call Schur_H_Chunk(ISYM,13,ipTM,lgDum,JLOM,JHIM)
    if (NWHM == 0) ipTM = 0
    if ((ipTP == 0) .and. (ipTM == 0)) return
    IJLOP = NJ+1
    IJHIP = 0
    IJLOM = NJ+1
    IJHIM = 0
    if (ipTP /= 0) call H_J_Range(.true.,ISYJ,ISYL,ISYJL,NJ,NL,JLOP,JHIP,IJLOP,IJHIP)
    if (ipTM /= 0) call H_J_Range(.false.,ISYJ,ISYL,ISYJL,NJ,NL,JLOM,JHIM,IJLOM,IJHIM)
    IJLO = min(IJLOP,IJLOM)
    IJHI = max(IJHIP,IJHIM)
    if (IJLO > IJHI) return
  end if

  ! ---- HP and HM
  ! Both are scattered into the same AJCL block, which is contracted once if they fit in memory, otherwise one after the other.

  nPass = 1
  !! (with case H held in memory, HDIRect in serial runs, the amplitudes are read in place: nothing to fit)
  if ((NWHM > 0) .and. (.not. T_Held()) .and. (.not. HChunkPass)) then
    if (.not. T_Fits(NASP,NISP,NASM,NISM)) nPass = 2
  end if

  NBXSZA = NSECBX
  KAJ = NAJCL/(NC*NL)
  NBXSZJ = KAJ/NA
  if (NBXSZJ <= 0) then
    write(u6,*) 'Not enough memory in ADDRHSH, I give up'
    call Abend()
  end if

  NBXSZC = NSECBX
  NBXSZL = NINABX

  do iPass=1,nPass

    !! Read the T-amplitudes
    ICASE = 12
    nINP = nINDEP(iSym,iCase)
    nASP = nASup(iSym,iCase)
    DoP = .false.
    ViewP = .false.
    if (HChunkPass) then
      DoP = ipTP /= 0
      ViewP = .true.
    else if ((nINP /= 0) .and. ((nPass == 1) .or. (iPass == 1))) then
      nISP = nISup(iSym,iCase)
      DoP = nINP*nISP /= 0
      if (DoP) call Get_T_H(nASP,nISP,ipTP,iCase,iSym,iVecC2,ViewP)
    end if

    ICASE = 13
    nINM = nINDEP(iSym,iCase)
    nASM = nASup(iSym,iCase)
    DoM = .false.
    ViewM = .false.
    if (HChunkPass) then
      DoM = ipTM /= 0
      ViewM = .true.
    else if ((nINM /= 0) .and. ((nPass == 1) .or. (iPass == 2))) then
      nISM = nISup(iSym,iCase)
      DoM = nINM*nISM /= 0
      if (DoM) call Get_T_H(nASM,nISM,ipTM,iCase,iSym,iVecC2,ViewM)
    end if

    !! With ISYJ = ISYL the two contractions are (T+T^t)*L: scatter the symmetrized amplitude and contract once (not for
    !! a chunk: there the loop over j is that of the larger index of the pair, as below)
    Sym_AJCL = (ISYJ == ISYL) .and. DoP .and. DoM .and. (.not. HChunkPass)

    do IASTA=1,NA,NBXSZA
      IAEND = min(IASTA-1+NBXSZA,NA)
      NASZ = IAEND-IASTA+1
      do IJSTA=IJLO,IJHI,NBXSZJ
        IJEND = min(IJSTA-1+NBXSZJ,IJHI)
        NJSZ = IJEND-IJSTA+1

        IAJSTA = 1+NJ*(IASTA-1)+NASZ*(IJSTA-1)
        if (.not. Sym_AJCL) AJCL(:,1:NASZ*NJSZ) = Zero

        do ICSTA=1,NC,NBXSZC
          ICEND = min(ICSTA-1+NBXSZC,NC)
          NCSZ = ICEND-ICSTA+1
          do ILSTA=1,NL,NBXSZL
            ILEND = min(ILSTA-1+NBXSZL,NL)

            ICLSTA = 1+NL*(ICSTA-1)+NCSZ*(ILSTA-1)

            if (Sym_AJCL) then

              IAJ = 0
              do IJ=IJSTA,IJEND
                IJABS = IJ+NIES(ISYJ)
                do IA=IASTA,IAEND
                  IAABS = IA+NSES(ISYA)
                  IAJ = IAJ+1

                  ICL = 0
                  do IL=ILSTA,ILEND
                    ILABS = IL+NIES(ISYL)
                    SCLP1 = One
                    if (IJABS > ILABS) then
                      IJGEL = KIGEJ(IJABS,ILABS)-NIGEJES(ISYJL)
                      IJGTL = KIGTJ(IJABS,ILABS)-NIGTJES(ISYJL)
                      SCLM1 = SQ3
                    else if (IJABS < ILABS) then
                      IJGEL = KIGEJ(ILABS,IJABS)-NIGEJES(ISYJL)
                      IJGTL = KIGTJ(ILABS,IJABS)-NIGTJES(ISYJL)
                      SCLM1 = -SQ3
                    else
                      IJGEL = KIGEJ(IJABS,ILABS)-NIGEJES(ISYJL)
                      IJGTL = 1 !! dummy index (SCLM = 0), avoids an out-of-range access
                      SCLP1 = SQ2
                      SCLM1 = Zero
                    end if
                    IWP0 = NAGEB(ISYM)*(IJGEL-1)
                    IWM0 = NAGTB(ISYM)*(IJGTL-1)
                    do IC=ICSTA,ICEND
                      ICABS = IC+NSES(ISYC)
                      ICL = ICL+1

                      if (IAABS > ICABS) then
                        IAGEC = KAGEB(IAABS,ICABS)-NAGEBES(ISYAC)
                        IAGTC = KAGTB(IAABS,ICABS)-NAGTBES(ISYAC)
                        SCLP = SCLP1
                        SCLM = SCLM1
                      else if (IAABS < ICABS) then
                        IAGEC = KAGEB(ICABS,IAABS)-NAGEBES(ISYAC)
                        IAGTC = KAGTB(ICABS,IAABS)-NAGTBES(ISYAC)
                        SCLP = SCLP1
                        SCLM = -SCLM1
                      else
                        IAGEC = KAGEB(IAABS,ICABS)-NAGEBES(ISYAC)
                        IAGTC = 1 !! dummy index (SCLM = 0), avoids an out-of-range access
                        SCLP = SQ2*SCLP1
                        SCLM = Zero
                      end if

                      AJCL(ICLSTA+ICL-1,IAJ) = SCLP*GA_Arrays(ipTP)%A(IAGEC+IWP0)+SCLM*GA_Arrays(ipTM)%A(IAGTC+IWM0)
                    end do
                  end do
                end do
              end do

            else

              !! HP
              if (DoP) then
                IAJ = 0
                do IJ=IJSTA,IJEND
                  IJABS = IJ+NIES(ISYJ)
                  ILMAX = NL
                  if (ISYJ == ISYL) ILMAX = IJ
                  do IA=IASTA,IAEND
                    IAABS = IA+NSES(ISYA)
                    IAJ = IAJ+1

                    ICL = 0
                    do IL=ILSTA,min(ILEND,ILMAX)
                      ILABS = IL+NIES(ISYL)
                      SCL1 = One
                      IJGEL = KIGEJ(IJABS,ILABS)-NIGEJES(ISYJL)
                      if ((IJGEL < JLOP) .or. (IJGEL > JHIP)) then
                        ! (not in the chunk: skip as the IC loop would, which advances ICL by one per IC before any cycle)
                        ICL = ICL+ICEND-ICSTA+1
                        cycle
                      end if
                      if (IJABS == ILABS) SCL1 = SQ05
                      do IC=ICSTA,ICEND
                        ICABS = IC+NSES(ISYC)
                        ICL = ICL+1

                        SCL = SCL1
                        if (IAABS >= ICABS) then
                          IAGEC = KAGEB(IAABS,ICABS)-NAGEBES(ISYAC)
                          if (IAABS == ICABS) SCL = SQ2*SCL1
                        else
                          IAGEC = KAGEB(ICABS,IAABS)-NAGEBES(ISYAC)
                        end if
                        IW = IAGEC+NAGEB(ISYM)*(IJGEL-JLOP)

                        AJCL(ICLSTA+ICL-1,IAJ) = SCL*GA_Arrays(ipTP)%A(IW)
                      end do
                    end do
                  end do
                end do
              end if

              !! HM
              if (DoM) then
                IAJ = 0
                do IJ=IJSTA,IJEND
                  IJABS = IJ+NIES(ISYJ)
                  ILMAX = NL
                  if (ISYJ == ISYL) ILMAX = IJ-1
                  do IA=IASTA,IAEND
                    IAABS = IA+NSES(ISYA)
                    IAJ = IAJ+1

                    ICL = 0
                    do IL=ILSTA,min(ILMAX,ILEND)
                      ILABS = IL+NIES(ISYL)
                      IJGTL = KIGTJ(IJABS,ILABS)-NIGTJES(ISYJL)
                      if ((IJGTL < JLOM) .or. (IJGTL > JHIM)) then
                        ! (not in the chunk: skip as the IC loop would, which advances ICL by one per IC before any cycle)
                        ICL = ICL+ICEND-ICSTA+1
                        cycle
                      end if
                      do IC=ICSTA,ICEND
                        ICABS = IC+NSES(ISYC)
                        ICL = ICL+1

                        if (IAABS > ICABS) then
                          IAGTC = KAGTB(IAABS,ICABS)-NAGTBES(ISYAC)
                          SCL = SQ3
                        else if (IAABS < ICABS) then
                          IAGTC = KAGTB(ICABS,IAABS)-NAGTBES(ISYAC)
                          SCL = -SQ3
                        else
                          cycle
                        end if
                        IW = IAGTC+NAGTB(ISYM)*(IJGTL-JLOM)

                        AJCL(ICLSTA+ICL-1,IAJ) = AJCL(ICLSTA+ICL-1,IAJ)+SCL*GA_Arrays(ipTM)%A(IW)
                      end do
                    end do
                  end do
                end do
              end if

            end if

          end do
        end do
        call DGEMM_('T','N',NASZ*NJSZ,NCHO,NC*NL,One,AJCL,NC*NL,Cho_Ket,NC*NL,One,Cho_BraD(IAJSTA,1),NA*NJ)
        ! Ket-side update through the bra/ket alias of case H (OLagNS_RI2 gets the same arrays for both): valid only for
        ! ISYI = ISYK (always, gradients need nSym = 1); with symmetry it must read Cho_Bra(IAJSTA,1) and update Cho_KetD
        if (.not. Sym_AJCL) call DGEMM_('N','N',NC*NL,NCHO,NASZ*NJSZ,One,AJCL,NC*NL,Cho_Ket(IAJSTA,1),NC*NL,One,Cho_BraD,NA*NJ)

      end do
    end do

    if (DoP .and. (.not. ViewP)) call Deallocate_GA_Array(ipTP)
    if (DoM .and. (.not. ViewM)) call Deallocate_GA_Array(ipTM)

  end do

  unused_var(cho_bra)
  unused_var(cho_ketd)

end subroutine OLagNS_RI_H

function Grp_Setup(Prt) result(OK)
  !! For Cholesky vector symmetry JSYM: the groups of batches of Cholesky vectors (BGRP, NBGRP, from MEMORY_ESTIMATE
  !! with the memory available now) and the buffers of the loop over them; .false. if JSYM has no Cholesky vectors.
  !! Freed by Grp_Free. Used by the loop over JSYM and by OLagNS_RI_HPass.
  !! Prt  in  print the numbers of batches and groups (DEBUG)

  logical(kind=iwp) :: OK
  logical(kind=iwp), intent(in) :: Prt
# ifdef _MOLCAS_MPP_
  integer(kind=iwp) :: kGrp
# endif

  IB1 = NBTCHES(JSYM)+1
  IB2 = NBTCHES(JSYM)+NBTCH(JSYM)

  MXBGRP = IB2-IB1+1
  OK = MXBGRP > 0
  if (.not. OK) return
  call mma_allocate(BGRP,2,MXBGRP,Label='BGRP')
  BGRP(1,1:IB2-IB1+1) = [(IB,IB=IB1,IB2)]
  BGRP(2,1:IB2-IB1+1) = [(IB,IB=IB1,IB2)]
  NBGRP = MXBGRP

  !! With iStpGrd = -1, we try to allocate 4 large arrays
  iStpGrd_sav = iStpGrd
  iStpGrd = -1
  call MEMORY_ESTIMATE(JSYM,BGRP,NBGRP,NCHOBUF,MXPIQK,NADDBUF)
  iStpGrd = iStpGrd_sav
  if (Prt .and. (IPRGLB > VERBOSE)) then
    write(u6,*)
    write(u6,'(A,I12)') '  Number of Cholesky batches: ',IB2-IB1+1
    write(u6,'(A,I12)') '  Number of batch groups:     ',NBGRP
    write(u6,*)
  end if
  ! buffers are kept allocated until Grp_Free
  call mma_allocate(PIQK,MXPIQK,Label='PIQK')
  call mma_allocate(BRA,NCHOBUF,Label='BRABUF')
  call mma_allocate(KET,NCHOBUF,Label='KETBUF')
  call mma_allocate(BRAD,NCHOBUF,Label='BRAD')
  call mma_allocate(KETD,NCHOBUF,Label='KETD')
# ifdef _MOLCAS_MPP_
  if (Is_Real_Par()) then
    myRank = GA_NodeID()
    NPROCS = GA_nNodes()
    ! NVRank(r,g): number of the Cholesky vectors of rank r-1 in the batch group g
    call mma_allocate(NVRank,NPROCS,NBGRP,Label='NVRank')
    NVRank(:,:) = 0
    do kGrp=1,NBGRP
      NVRank(myRank+1,kGrp) = sum(NVLOC_CHOBATCH(BGRP(1,kGrp):BGRP(2,kGrp)))
    end do
    call GAIGOP(NVRank,NPROCS*NBGRP,'+')
  end if
# endif

end function Grp_Setup

subroutine Grp_Free()
  !! Frees what Grp_Setup allocated.

  call mma_deallocate(BRA)
  call mma_deallocate(KET)
  call mma_deallocate(BRAD)
  call mma_deallocate(KETD)
  call mma_deallocate(PIQK)
  call mma_deallocate(BGRP)
# ifdef _MOLCAS_MPP_
  if (Is_Real_Par()) call mma_deallocate(NVRank)
# endif

end subroutine Grp_Free

subroutine OLagNS_RI_HPass()
  !! With direct case H in chunks (analytic gradient, serial): the case-H term of BRAD(Inactive,Virtual) for every
  !! symmetry JSYM and all groups of batches of Cholesky vectors, stored as their D vectors (Put_Cholesky_VectorsD),
  !! which the loop over JSYM and the groups then starts from. Called before that loop. Per batch of case H
  !! (Schur_H_Get, once per batch for all JSYM), the amplitudes of case H of IVECC2, T + lambda/2 (DENS), are formed
  !! again as x_H + lambda_H/2 from IVECC (T in the contravariant representation, as at the end of CASPT2_Res) and IVECR
  !! (lambda), and the term is formed per JSYM and group (OLagNS_RI_H with the columns of the batch; the groups from
  !! Grp_Setup with the memory left besides the batch, read and written with the same groups, the D vectors being
  !! stored per Cholesky batch). The first batch overwrites the stored vectors, the next ones add to them. Each batch
  !! reads the Cholesky vectors (Inactive,Virtual) once more, and their D vectors twice (but the first).

  integer(kind=iwp) :: iB, iCH, iSH, jHi, jLo, kGrp, kSym, lgL, lgX, nB

  nB = Schur_H_nBatch()
  call Schur_H_Get_Begin(IVECR)
  do iB=1,nB
    call Schur_H_Get(iB,IVECC)
    ! x_H + lambda_H/2 in place (multi-state: Schur_H_Get formed a x_H + b lambda_H in place of lambda_H, MSComb, which
    ! is copied): the arrays of the batch are spoiled for any later reader, but every Schur_H_Get forms its batch anew
    do iCH=12,13
      do iSH=1,nSym
        call Schur_H_Chunk(iSH,iCH,lgX,lgL,jLo,jHi)
        if (lgX == 0) cycle
        if (MSComb) call RHS_SCAL(nASup(iSH,iCH),jHi-jLo+1,lgX,Zero)
        call RHS_DAXPY(nASup(iSH,iCH),jHi-jLo+1,merge(One,Half,MSComb),lgL,lgX)
      end do
    end do
    HChunkPass = .true.
    ! Grp_Setup and OLagNS_RI2 read JSYM of the host
    do kSym=1,NSYM
      JSYM = kSym
      if (.not. Grp_Setup(.false.)) cycle
      do kGrp=1,NBGRP
        IBSTA = BGRP(1,kGrp)
        IBEND = BGRP(2,kGrp)
        NV = sum(NVLOC_CHOBATCH(IBSTA:IBEND))
        call Get_Cholesky_Vectors(Inactive,Virtual,JSYM,BRA,size(BRA,kind=iwp),nBra,IBSTA,IBEND)
        if (iB == 1) then
          BRAD(1:nBra) = Zero
        else
          call Get_Cholesky_VectorsD(Inactive,Virtual,JSYM,BRAD,size(BRAD,kind=iwp),nBra,IBSTA,IBEND)
        end if
        call OLagNS_RI2(Inactive,Virtual,Inactive,Virtual,'H ',size(BRA,kind=iwp),size(BRA,kind=iwp),BRA,BRA,BRAD,BRAD)
        call Put_Cholesky_VectorsD(Inactive,Virtual,JSYM,BRAD,size(BRAD,kind=iwp),nBra,IBSTA,IBEND)
      end do
      call Grp_Free()
    end do
    HChunkPass = .false.
  end do
  call Schur_H_Get_Free()

end subroutine OLagNS_RI_HPass

subroutine OLagNS_RI_N(ISYI,ISYK,NT,NU,NV,NX,Cho_Bra,Cho_Ket,Cho_BraD,Cho_KetD,NCHO)

  use BDerNEV, only: Gder

  integer(kind=iwp), intent(in) :: ISYI, ISYK, NT, NU, NV, NX, NCHO
  real(kind=wp), intent(in) :: Cho_Bra(NT,NU,NCHO), Cho_Ket(NV,NX,NCHO)
  real(kind=wp), intent(inout) :: Cho_BraD(NT,NU,NCHO), Cho_KetD(NV,NX,NCHO)
  integer(kind=iwp) :: ISYU, ISYX

  ISYU = ISYI
  ISYX = ISYK
  if (ISYU < ISYX) return

  ! here, the contribution is halved, because bra/ket vectors are
  ! multiplied by two later
  call DGEMM_('T','N',NV*NX,NCHO,NT*NU,Half,Gder(:,:,:,:),NT*NU,Cho_Bra(:,:,:),NT*NU,One,Cho_KetD(:,:,:),NV*NX)
  call DGEMM_('N','N',NT*NU,NCHO,NV*NX,Half,Gder(:,:,:,:),NT*NU,Cho_Ket(:,:,:),NV*NX,One,Cho_BraD(:,:,:),NT*NU)

end subroutine OLagNS_RI_N

subroutine Cnst_A_PT2(block1,block2)

  integer(kind=iwp), intent(in) :: block1, block2
  integer(kind=iwp) :: ndim1
# ifdef _MOLCAS_MPP_
  integer(kind=iwp) :: ICOL, iRank, IROW, iVecSTA, NVCHUNK, NVCMAX, NVR
# endif

  ndim1 = nSh(iSym0,block1)*nSh(iSym0,block2)
  if (ndim1 == 0) return

  call Get_Cholesky_VectorsD(block1,block2,JSYM,BRA,size(BRA,kind=iwp),nBra,IBSTA,IBEND)
  ! ket is ndim1*NVJ dimension
  call Get_Cholesky_Vectors(block1,block2,JSYM,KET,size(KET,kind=iwp),nKet,JBSTA,JBEND)

# ifdef _MOLCAS_MPP_
  if (is_real_par()) then
    ! Send the BRAD vectors (in BRA) of one process at a time to all the others.
    ICOL = sum(NVRank(1:myRank,:))+sum(NVRank(myRank+1,1:JBGRP-1))+1
    do iRank=0,NPROCS-1
      NVR = NVRank(iRank+1,IBGRP)
      if (NVR == 0) cycle
      IROW = sum(NVRank(1:iRank,:))+sum(NVRank(iRank+1,1:IBGRP-1))+1
      NVCMAX = max(1,MAXRECV/ndim1)
      do iVecSTA=0,NVR-1,NVCMAX
        NVCHUNK = min(NVCMAX,NVR-iVecSTA)
        if (iRank == myRank) then
          call allgather(BRA(1+ndim1*iVecSTA:),ndim1*NVCHUNK,BRAD,ndim1*NVCHUNK)
        else
          call allgather(BRA,0,BRAD,ndim1*NVCHUNK)
        end if
        call DGEMM_('T','N',NVCHUNK,NVJ,ndim1,One,BRAD,ndim1,KET,ndim1,One,A_PT2(IROW+iVecSTA,ICOL),MaxVec_PT2)
      end do
    end do
  else
# endif
    ! NVI and NVJ: number of local Cholesky vectors for BRA(:) and KET(:)
    call DGEMM_('T','N',NVI,NVJ,ndim1,One,BRA,ndim1,KET,ndim1,One,A_PT2(IOFFCV,JOFFCV),MaxVec_PT2)
# ifdef _MOLCAS_MPP_
  end if
# endif

end subroutine Cnst_A_PT2

subroutine Read_T(NAS,NIS,ipT,iCASE,iSYM,iVEC)

# ifdef _MOLCAS_MPP_
  use EQSOLV, only: HOnDisk, iCaseH1
# endif

  integer(kind=iwp), intent(in) :: NAS, NIS, iCASE, iSYM, iVEC
  integer(kind=iwp), intent(out) :: ipT
# ifdef _MOLCAS_MPP_
  integer(kind=iwp) :: IHI, ILO, IOFF, JEND, JHI, JLO, JSTA, lg_H, NCOLMX, NLOC, NSEND
  real(kind=wp), allocatable :: TLOC(:)
# endif

  !! Read an amplitude array and replicate it on every process

  ipT = Allocate_GA_Array(NAS*NIS,'ipT')

# ifdef _MOLCAS_MPP_
  if (Is_Real_Par() .and. (iCASE >= iCaseH1) .and. (.not. HOnDisk)) then
    !! Case H kept in memory only (HDIRect): replicate the global array (one-sided get)
    lg_H = Schur_H_Handle(iSYM,iCASE,iVEC)
    if (lg_H /= 0) call RHS_GET(NAS,NIS,lg_H,GA_Arrays(ipT)%A)
    !! all processes wait until every one-sided get is complete (the targets must make progress)
    call GASync()
  else if (Is_Real_Par()) then
    !! Each process has its own columns JLO:JHI on disk
    call RHS_DISTRIBUTION(NAS,NIS,ILO,IHI,JLO,JHI)
    NLOC = NAS*(JHI-JLO+1)
    call mma_allocate(TLOC,max(NLOC,1),Label='TLOC')
    if (NLOC > 0) call RHS_Slot_IO(iVEC,2,TLOC,NLOC,iSYM,iCASE)

    !! gather in chunks of columns to stay under 2 GB
    NCOLMX = max(MAXRECV/NAS,1)
    do JSTA=1,NIS,NCOLMX
      JEND = min(JSTA+NCOLMX-1,NIS)
      NSEND = NAS*max(min(JEND,JHI)-max(JSTA,JLO)+1,0)
      IOFF = 0
      if (NSEND > 0) IOFF = NAS*(max(JSTA,JLO)-JLO)
      call allgather(TLOC(IOFF+1:),NSEND,GA_Arrays(ipT)%A(NAS*(JSTA-1)+1:),NAS*(JEND-JSTA+1))
    end do
    call mma_deallocate(TLOC)
  else
# endif
    call RHS_READ(NAS,NIS,ipT,iCASE,iSYM,iVEC)
# ifdef _MOLCAS_MPP_
  end if
# endif

end subroutine Read_T

function T_Held()

  !! Case H (cases 12, 13) of the amplitudes is held in memory as one array per block, which can be read in place:
  !! direct case H (HDIRect) in a serial run (in parallel runs the blocks are distributed and Read_T replicates them)

  logical(kind=iwp) :: T_Held

  T_Held = .not. HOnDisk
# ifdef _MOLCAS_MPP_
  if (Is_Real_Par()) T_Held = .false.
# endif

end function T_Held

subroutine Get_T_H(NAS,NIS,ipT,iCASE,iSYM,iVEC,View)

  !! Case-H block of the amplitudes for OLagNS_RI_H, which only reads it. With T_Held: the handle of the block held in
  !! memory (View, nothing allocated). It is the array that Read_T would copy (RHS_READ -> Schur_H_Read), so the values
  !! are the same. Otherwise a copy (Read_T), which the caller deallocates.

  integer(kind=iwp), intent(in) :: NAS, NIS, iCASE, iSYM, iVEC
  integer(kind=iwp), intent(out) :: ipT
  logical(kind=iwp), intent(out) :: View

  View = .false.
  if (T_Held()) then
    ipT = Schur_H_Handle(iSYM,iCASE,iVEC)
    View = ipT /= 0
  end if
  if (.not. View) call Read_T(NAS,NIS,ipT,iCASE,iSYM,iVEC)

end subroutine Get_T_H

function T_Fits(NASP,NISP,NASM,NISM)

  logical(kind=iwp) :: T_Fits
  integer(kind=iwp), intent(in) :: NASP, NISP, NASM, NISM
  integer(kind=iwp) :: memmax, NTLOC

  !! Check that both amplitude arrays and the buffer of Read_T fit in memory

  NTLOC = 0
# ifdef _MOLCAS_MPP_
  if (Is_Real_Par()) NTLOC = max(NASP*(NISP/NPROCS+1),NASM*(NISM/NPROCS+1))
# endif
  call mma_MaxDBLE(memmax)
  T_Fits = NASP*NISP+NASM*NISM+NTLOC <= memmax

end function T_Fits

end subroutine OLagNS_RI
