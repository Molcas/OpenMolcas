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
! Copyright (C) 2014, Naoki Nakatani                                   *
!***********************************************************************

#include "compiler_features.h"
#ifdef _ENABLE_BLOCK_DMRG_

!> Block-DMRG interface (BLOCK=ON): RASSCF control, densities, and the Block library routines
module Block_Interface

use Block_Data, only: Do3RDM, Energy, HFOCC, iOrbTyp, ISPIN, lRoots, MxDMRG, NAC, NACPAR, NACPR2, NACTEL, NASH, NRS2T, NSYM, &
                      ROTMAX, STSYM, THRE
use Constants, only: Zero, Five, Ten, Half
use Definitions, only: wp, iwp

implicit none
private

! Routines of the Block library (libqcdmrg), not part of OpenMolcas
interface
  subroutine block_load1pdm(N,P,iRoot,jRoot)
    import :: wp, iwp
    integer(kind=iwp), intent(in) :: N, iRoot, jRoot
    real(kind=wp), intent(out) :: P(*)
  end subroutine block_load1pdm
  subroutine block_load2pdm(N,P,iRoot,jRoot)
    import :: wp, iwp
    integer(kind=iwp), intent(in) :: N, iRoot, jRoot
    real(kind=wp), intent(out) :: P(*)
  end subroutine block_load2pdm
  subroutine block_load3pdm2f(N,P,iRoot,jRoot,iY,iZ)
    import :: wp, iwp
    integer(kind=iwp), intent(in) :: N, iRoot, jRoot, iY, iZ
    real(kind=wp), intent(out) :: P(*)
  end subroutine block_load3pdm2f
  subroutine block_tran2pdm(N,X,iRoot,jRoot)
    import :: wp, iwp
    integer(kind=iwp), intent(in) :: N, iRoot, jRoot
    real(kind=wp), intent(in) :: X(*)
  end subroutine block_tran2pdm
  subroutine block_tran3pdm(N,X,iRoot,jRoot)
    import :: wp, iwp
    integer(kind=iwp), intent(in) :: N, iRoot, jRoot
    real(kind=wp), intent(in) :: X(*)
  end subroutine block_tran3pdm
end interface

public :: BLOCK_DENSI_RASSCF, block_load1pdm, block_load2pdm, block_load3pdm2f, block_tran2pdm, block_tran3pdm, BlockCtl

contains

subroutine BlockCtl(LW1,TUVX,IFINAL,IRST)
  !***********************************************************************
  !                                                                      *
  !     Description                                                      *
  !                                                                      *
  !     This is an alternative of DavCtl for DMRG-CASSCF in DMRGCtl      *
  !                                                                      *
  !***********************************************************************
  !                                                                      *
  !     DMRG control section                                             *
  !                                                                      *
  !     calling arguments:                                               *
  !     LW1     : array of real                                          *
  !               Memory pointer to active Fock matrix                   *
  !     TUVX    : array of real                                          *
  !               two-electron integrals (tu!vx)                         *
  !     IFINAL  : integer                                                *
  !               termination flag                                       *
  !     IRST    : integer                                                *
  !               restart flag of DMRG                                   *
  !                                                                      *
  !----------------------------------------------------------------------*
  !                                                                      *
  !     written by:                                                      *
  !     N. Nakatani, Hokkaido University, Japan, 2014                    *
  !                                                                      *
  !***********************************************************************

  use stdalloc, only: mma_allocate, mma_deallocate

  real(kind=wp), intent(inout) :: LW1(*), TUVX(*)
  integer(kind=iwp), intent(in) :: IFINAL, IRST
  integer(kind=iwp) :: iChMolpro(8), iOper, iOrb, iSigma, iSym, jOrb, JRST, lSymMolpro, nIrrep, NRDM_ORDER
  real(kind=wp) :: ThDMRG, ThNoise
  character(len=3) :: Label
  integer(kind=iwp), allocatable :: OrbSym(:)

  ! Load symmetry info from RunFile
  call Get_iScalar('NSYM',nIrrep)
  call Get_iArray('Symmetry operations',iOper,nIrrep)
  call Get_iScalar('Rotational Symmetry Number',iSigma)

  ! Get character table to convert MOLPRO symmetry format
  call MOLPRO_ChTab(nSym,Label,iChMolpro)

  ! Convert orbital symmetry into MOLPRO format
  call mma_allocate(OrbSym,NAC,label='OrbSym')
  iOrb = 1
  do iSym=1,nSym
    do jOrb=1,NASH(iSym)
      OrbSym(iOrb) = iChMolpro(iSym)
      iOrb = iOrb+1
    end do
  end do
  lSymMolpro = iChMolpro(stSym)

  NRDM_ORDER = 2
  if (NACTEL == 1) NRDM_ORDER = 1

  ! Default setting for the first iteraction
  JRST = IRST
  ThDMRG = THRE*Ten
  ThNoise = 1.0e-4_wp

  if (JRST /= 0) then
    if (IFINAL == 0) then
      if (abs(ROTMAX) >= 1.0e-1_wp) then
        ! No restart
        JRST = 0
        ThDMRG = THRE*Ten
        ThNoise = 1.0e-4_wp
      else if (abs(ROTMAX) >= 0.5e-1_wp) then
        ! Full-restart with noise
        JRST = 2
        ThDMRG = THRE*Five
        ThNoise = 1.0e-5_wp
      else if (abs(ROTMAX) >= 1.0e-2_wp) then
        ! Full-restart with smaller noise
        JRST = 2
        ThDMRG = THRE
        ThNoise = 1.0e-6_wp
      else
        ! Restart without noise
        JRST = 1
        ThDMRG = THRE
        ThNoise = Zero
      end if
    else if (IFINAL == 1) then
      ! Full-restart for CI-only
      JRST = 2
      ThDMRG = THRE
      ThNoise = 1.0e-6_wp
    else
      ! Full-restart for the final wavefunction
      if (iOrbTyp == 2) then
        ! with OutOrb = Canonical, this will be problematic for LMO-DMRG calc.
        JRST = 2
        ThDMRG = THRE
        ThNoise = 1.0e-6_wp
      else
        ! by default, just restarting
        JRST = 1
        ThDMRG = THRE
        ThNoise = Zero
      end if
    end if
  end if

  ! In the following calls the extra array HFOCC has been passed
  ! from Molcas to Block to have a user customized reference det.
  ! This change must be done accordingly into the block code.
  ! In particular, in file molcas/block_calldmrg.C:
  ! line~23:  const char* hf_occ)
  ! line~24:  block_calldmrg(*Restart, *N_roots, *N_act, *N_elec, *M_s, Sym, *iSym, OrbSym, *E_core, h0, tuvx, *M_state, *N_pdm, *T_sweep, *T_noise, E_sweep, hf_occ);
  ! line~63:  const char* hf_occ)
  ! line~186: fcon << "hf_occ " << hf_occ << endl;
  !
  ! In molcas/block_calldmrg.h:
  ! line~25:  const char* hf_occ);
  ! line~46:  const char* hf_occ);

  ! Compute DMRG
  call block_calldmrg(JRST,lRoots,NAC,NACTEL,ISPIN-1,Label,lSymMolpro,OrbSym,Zero,LW1,TUVX,MxDMRG,NRDM_ORDER,ThDMRG, &
                      ThNoise,Energy(1),HFOCC,NRS2T)

  ! Compute 3RDM for DMRG-cu4-CASPT2
  if ((IFINAL == 2) .and. Do3RDM .and. (NACTEL > 2)) call block_calldmrg(1,lRoots,NAC,NACTEL,ISPIN-1,Label,lSymMolpro,OrbSym,Zero, &
                                                                         LW1,TUVX,MxDMRG,3,THRE,Zero,Energy(1),HFOCC,NRS2T)

  call mma_deallocate(OrbSym)

end subroutine BlockCtl

subroutine BLOCK_DENSI_RASSCF(jRoot,D,DS,PS,PA,PT)
  ! Load 2RDM from Block DMRG and compute D, DS, PS, and PA
  ! Written by N. Nakatani, Oct. 2014
  !
  ! D   : 1-El density matrix
  !
  ! DS  : spin density matrix
  !
  ! PS  : symmetrized 2-El density matrix
  !
  ! PA  : anti-symmetrized 2-El density matrix
  !
  ! PT  : working space for 2-El density matrix (NAC**4)

  integer(kind=iwp), intent(inout) :: jRoot
  real(kind=wp), intent(out) :: D(NACPAR), DS(NACPAR), PS(NACPR2), PA(NACPR2)
  real(kind=wp), intent(inout) :: PT(NAC,NAC,NAC,NAC)
  integer(kind=iwp) :: I, IJ_pack, IJKL_pack, J, K, L, LLIM
  real(kind=wp) :: D1sum

  D(:) = Zero
  DS(:) = Zero
  PS(:) = Zero
  PA(:) = Zero

  if (NACTEL > 1) then
    call block_load2pdm(NAC,PT,jRoot,jRoot)
    ! No spin density is obtained from Spin-adapted DMRG (Block's default)
    ! TODO: 1-El density matrix should be computed with spin-orbital index
    !       to store spin density with Block code...
    IJ_pack = 1
    do J=1,NAC
      do I=1,J
        D1sum = Zero
        do K=1,NAC
          D1sum = D1sum+PT(K,K,I,J)
        end do
        D(IJ_pack) = D1sum/(NACTEL-1)
        !DS(IJ_pack) = Zero
        IJ_pack = IJ_pack+1
      end do
    end do

    IJKL_pack = 0
    do I=1,NAC
      do J=1,I
        do K=1,I
          LLIM = K
          if (K == I) LLIM = J
          do L=1,LLIM
            IJKL_pack = IJKL_pack+1
            if (K == L) then
              PS(IJKL_pack) = Half*PT(L,K,J,I)
              !PA(IJKL_pack) = Zero
            else
              PS(IJKL_pack) = Half*(PT(L,K,J,I)+PT(K,L,J,I))
              PA(IJKL_pack) = Half*(PT(L,K,J,I)-PT(K,L,J,I))
            end if
          end do
        end do
      end do
    end do
  else
    ! special case for NACTEL = 1
    call block_load1pdm(NAC,PT,jRoot,jRoot)
    IJ_pack = 1
    do J=1,NAC
      do I=1,J
        D(IJ_pack) = PT(I,J,1,1)
        IJ_pack = IJ_pack+1
      end do
    end do
  end if

end subroutine BLOCK_DENSI_RASSCF

end module Block_Interface

#elif ! defined (EMPTY_FILES)

! Some compilers do not like empty files
#include "macros.fh"
dummy_empty_procedure(Block_Interface)

#endif
