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

! Run Seward's two-electron machinery (Eval_IJKL over all canonical
! shell quartets) in basis mode Mode ('Valence' or 'WithABS') with the
! output routine PostProc (Int_PostProcess). UseF12: the F12 kernel of
! F12_Kernel_Data via F12_Hooks, else Coulomb. Screening is switched
! off (the Coulomb-based estimates are not bounds for F12 kernels).
subroutine F12_Eval_All(UseF12,Mode,PostProc,Distribute)

use F12_DF, only: F12_DF_CloseK2, F12_Int_Close, F12_Int_Open
use F12_Hooks_Mod, only: F12_Hooks
use Index_Functions, only: nTri_Elem
use Integral_interfaces, only: int_wrout
use Para_Info, only: Is_Real_Par, MyRank, nProcs
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
! Distribute: MPI, the canonical shell quartets round robin over the
! processes (the caller sums its results; duplicates of an integral only
! occur within one quartet)
logical(kind=iwp), intent(in) :: UseF12, Distribute
character(len=*), intent(in) :: Mode
procedure(int_wrout) :: PostProc
integer(kind=iwp) :: ijS, iS, iTsk, jS, klS, kS, lS, nSkal
real(kind=wp) :: CutSav(2), TInt(1)
logical(kind=iwp) :: Par

! the DF passes may keep their integral environment (other basis mode)
call F12_DF_CloseK2()
call F12_Int_Open(PostProc,Mode,CutSav)
call Setup_Ints(nSkal,.false.,Zero,.false.,.false.)
! hooks after Setup_Ints: k2 data with the Coulomb kernel (no screening at CutInt = 1e-30)
if (UseF12) call F12_Hooks(.true.)
Par = Distribute .and. Is_Real_Par() .and. (nProcs > 1)
iTsk = -1
do iS=1,nSkal
  do jS=1,iS
    ijS = nTri_Elem(iS-1)+jS
    do kS=1,iS
      do lS=1,kS
        klS = nTri_Elem(kS-1)+lS
        if (klS > ijS) cycle
        iTsk = iTsk+1
        if (Par .and. (mod(iTsk,nProcs) /= MyRank)) cycle
        TInt(1) = Zero
        call Eval_IJKL(iS,jS,kS,lS,TInt,1)
      end do
    end do
  end do
end do
call Term_Ints()
call F12_Int_Close(UseF12,CutSav)

end subroutine F12_Eval_All
