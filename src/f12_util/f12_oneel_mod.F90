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
!
module F12_OneEl_Mod

use Integral_interfaces, only: int_kernel, int_mem, OneEl_IJ
use F12_Union, only: iUnion, nUT
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp

implicit none
private

public :: F12_OneEl, F12_Union_OneEl_CABS

contains

! One-electron integrals of a totally symmetric operator over the shells
! of the current basis mode (e.g. WithABS), as full matrix Mat(nUT,nUT)
! in the union indexing of F12_Union. Mirrors OneEl_Inner (serial, no
! property-label kernels) with SOSctt replaced by a scatter through
! iUnion. The caller sets the basis mode and calls Setup_iSD before.
!
! Kernel/KrnlMm/nOrdOp as in Drv1El, e.g.
!   overlap : MltInt, MltMem, 'Mltpl  0', 0
!   kinetic : KnEInt, KnEMem, 'Kinetic ', 2
!   attract : NAInt,  NAMem,  'Attract ', 0
subroutine F12_OneEl(Kernel,KrnlMm,Label,nOrdOp,Mat)

  use Index_Functions, only: nTri_Elem1
  use iSD_data, only: iSD
  use Basis_Info, only: dbsc
  use Sizes_of_Seward, only: S
  use SOAO_Info, only: iAOtSO
  use Symmetry_Info, only: iChBas, nIrrep
  use rmat, only: RMat_Type_Integrals
  use property_label, only: PLabel
  use Constants, only: Zero

  procedure(int_kernel) :: Kernel
  procedure(int_mem) :: KrnlMm
  character(len=8), intent(in) :: Label
  integer(kind=iwp), intent(in) :: nOrdOp
  real(kind=wp), intent(out) :: Mat(nUT,nUT)
  integer(kind=iwp) :: i1, i2, ia, iAng, iAO, iBas, iChO(1), iCmp, iCnttp, iPrim, iS, iShell, iStabO(0:7), j1, jAng, jAO, jb, &
                       jBas, jCmp, jCnttp, jjMx, jPrim, jS, jShell, l_SOInt, lFinal, lOper(1), lScrt1, lScrt2, lSO, MemKer, &
                       MemKrn, nIC, nOrder, nSkal, nSO, nStabO, u1, u2
  real(kind=wp) :: CoorO(3,1), PtChrg(1)
  logical(kind=iwp) :: Do_PGamma
  real(kind=wp), allocatable :: FArray(:), Kappa(:), Kern(:), PCoor(:), ScrSph(:), Scrtch(:), SOInt(:), Zeta(:), ZI(:)
  integer(kind=iwp), external :: MemSO1

  Mat(:,:) = Zero
  RMat_type_integrals = .false.
  PLabel = ''
  lOper(1) = 1
  iChO(1) = iChBas(1)
  CoorO(:,1) = Zero
  PtChrg(1) = Zero
  nIC = 1
  call SOS(iStabO,nStabO,lOper(1))
  Do_PGamma = .true.

  call mma_allocate(Zeta,S%m2Max,label='Zeta')
  call mma_allocate(ZI,S%m2Max,label='ZI')
  call mma_allocate(Kappa,S%m2Max,label='Kappa')
  call mma_allocate(PCoor,S%m2Max*3,label='PCoor')
  call Nr_Shells(nSkal)

  ! memory, as in OneEl_Inner
  lFinal = 1
  lScrt1 = 1
  lScrt2 = 1
  MemKrn = 1
  do iS=1,nSkal
    do jS=1,iS
      iPrim = iSD(5,iS)
      jPrim = iSD(5,jS)
      iBas = iSD(3,iS)
      jBas = iSD(3,jS)
      iAng = iSD(1,iS)
      jAng = iSD(1,jS)
      lFinal = max(lFinal,nIC*iPrim*jPrim*nTri_Elem1(iAng)*nTri_Elem1(jAng))
      lScrt1 = max(lScrt1,nIC*max(iPrim,jBas)*max(iBas,jPrim)*nTri_Elem1(iAng)*nTri_Elem1(jAng))
      lScrt2 = max(lScrt2,nIC*iBas*jBas*nTri_Elem1(iAng)*nTri_Elem1(jAng))
      call KrnlMm(nOrder,MemKer,iAng,jAng,nOrdOp)
      MemKrn = max(MemKer*iPrim*jPrim,MemKrn)
    end do
  end do
  call mma_allocate(FArray,lFinal,label='Final')
  call mma_allocate(Scrtch,lScrt1,label='Scrtch')
  call mma_allocate(ScrSph,lScrt2,label='ScrSph')
  call mma_allocate(Kern,MemKrn,label='Kern')

  ! the shell-pair loop and the kernel call follow OneEl_Inner
  ! (integral_util/oneel_inner.F90): carry upstream fixes over
  do iS=1,nSkal
    do jS=1,iS
      iCmp = iSD(2,iS)
      iBas = iSD(3,iS)
      iAO = iSD(7,iS)
      iShell = iSD(11,iS)
      iCnttp = iSD(13,iS)
      jCmp = iSD(2,jS)
      jBas = iSD(3,jS)
      jAO = iSD(7,jS)
      jShell = iSD(11,jS)
      jCnttp = iSD(13,jS)
      nSO = MemSO1(lOper(1),iCmp,jCmp,iShell,jShell,iAO,jAO)
      if ((nSO == 0) .or. (dbsc(iCnttp)%fMass /= dbsc(jCnttp)%fMass)) cycle
      l_SOInt = iBas*jBas*nSO
      call mma_allocate(SOInt,l_SOInt,label='SOInt')
      SOInt(:) = Zero
      call OneEl_IJ(iS,jS,5,Do_PGamma,Zeta,ZI,Kappa,PCoor,Kernel,KrnlMm,Label,lOper,1,CoorO,nOrdOp,iChO,iStabO,nStabO,nIC,PtChrg, &
                    1,0,SOInt,l_SOInt,FArray,lFinal,Scrtch,lScrt1,ScrSph,lScrt2,Kern,MemKrn)
      ! scatter, SO block order as in SOSctt (totally symmetric: j2 = j1)
      lSO = 0
      do j1=0,nIrrep-1
        do i1=1,iCmp
          if (iAOtSO(iAO+i1,j1) < 0) cycle
          jjMx = jCmp
          if (iShell == jShell) jjMx = i1
          do i2=1,jjMx
            if (iAOtSO(jAO+i2,j1) < 0) cycle
            lSO = lSO+1
            do jb=0,jBas-1
              u2 = iUnion(j1,iAOtSO(jAO+i2,j1)+jb)
              do ia=0,iBas-1
                u1 = iUnion(j1,iAOtSO(iAO+i1,j1)+ia)
                Mat(u1,u2) = SOInt(jb*iBas+ia+1+(lSO-1)*iBas*jBas)
                Mat(u2,u1) = Mat(u1,u2)
              end do
            end do
          end do
        end do
      end do
      call mma_deallocate(SOInt)
    end do
  end do

  call mma_deallocate(Kern)
  call mma_deallocate(ScrSph)
  call mma_deallocate(Scrtch)
  call mma_deallocate(FArray)
  call mma_deallocate(PCoor)
  call mma_deallocate(Kappa)
  call mma_deallocate(ZI)
  call mma_deallocate(Zeta)

end subroutine F12_OneEl

! Overlap SU, kinetic TU and nuclear attraction VU over the union OBS+ABS
! basis (nUT x nUT, F12_Union indexing; allocated here) and the CABS from
! SU (F12_Make_CABS, linear-dependence threshold 1e-8 on the OBS+ABS
! overlap): the common first step of MP2-F12 and CASPT2-F12. SigMin,
! SigMax, LamMin: diagnostics of F12_Make_CABS
subroutine F12_Union_OneEl_CABS(SU,TU,VU,SigMin,SigMax,LamMin)

  use F12_CABS, only: F12_Make_CABS

  real(kind=wp), allocatable, intent(out) :: SU(:,:), TU(:,:), VU(:,:)
  real(kind=wp), intent(out) :: SigMin, SigMax, LamMin
  procedure(int_kernel) :: KnEInt, MltInt, NAInt
  procedure(int_mem) :: KnEMem, MltMem, NAMem

  call mma_allocate(SU,nUT,nUT,label='SU')
  call mma_allocate(TU,nUT,nUT,label='TU')
  call mma_allocate(VU,nUT,nUT,label='VU')
  call Set_Basis_Mode('WithABS')
  call Setup_iSD()
  call F12_OneEl(MltInt,MltMem,'Mltpl  0',0,SU)
  call F12_OneEl(KnEInt,KnEMem,'Kinetic ',2,TU)
  call F12_OneEl(NAInt,NAMem,'Attract ',0,VU)
  call Free_iSD()
  call Set_Basis_Mode('Valence')
  call F12_Make_CABS(SU,1.0e-8_wp,SigMin,SigMax,LamMin)

end subroutine F12_Union_OneEl_CABS

end module F12_OneEl_Mod
