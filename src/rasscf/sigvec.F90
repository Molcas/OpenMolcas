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

subroutine SIGVEC(CIN,HC,HD,BM,SXN,nSXS,G,H,DIA,F1,F2,X,C,NTRIAL)
! RASSCF Program version IBM-3090: SX section
!
! Purpose: Calculation of the SIGMA vector HC for a super-CI
! Hamiltonian.
! called from HMAT
!PAM01 Added miniscule constant times CIN to HC.
!
! ********** IBM-3090 Release 88 09 01 **********

use Index_Functions, only: nTri_Elem
use rasscf_global, only: ENER, ICICP, IROOT, ITER, NDIMSX, NROOT, SXDAMP, SXSHFT
use PrintLevel, only: DEBUG
use output_ras, only: IPRLOC
use Orbital_Spaces, only: NSYM, NASH, NISH, NSSH
use BLAS_wrappers, only: dgemm_, dgemv_
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

#include "intent.fh"

implicit none
integer(kind=iwp), intent(in) :: nSXS
real(kind=wp), intent(in) :: CIN(*), HD(*), BM(nSXS), SXN(nSXS), G(*), H(*), DIA(*), F1(*), F2(*)
real(kind=wp), intent(_OUT_) :: HC(*), X(*), C(*)
integer(kind=iwp) :: NTRIAL
integer(kind=iwp) :: I, iPrLev, ISTAE, ISTBM, ISTH, ISTIA, ISTZ, ISYM, ITRIAL, NAE, NAO, NEO, NIA, NIO, NNST, NST

! Local print level (if any)
IPRLEV = IPRLOC(4)
if (IPRLEV >= DEBUG) write(u6,*) ' Entering SIGVEC'
NST = 0
do ITRIAL=1,NTRIAL
  NNST = NROOT+NST

  ! renormalize the C vector

  C(1:NSXS) = SXN(1:NSXS)*CIN(NNST+1:NNST+NSXS)

  ! Remove any unwanted rotations from C:
  do I=1,NSXS
    if (HD(I+NROOT) > 1.0e20_wp) C(I) = Zero
  end do

  ! Initialize sigma vector to zero.
  HC(NST+1:NST+NROOT+NSXS) = Zero

  ISTIA = 1
  ISTAE = 1
  ISTBM = 1
  ISTH = 1
  ISTZ = 0
  do ISYM=1,NSYM
    NIO = NISH(ISYM)
    NAO = NASH(ISYM)
    NEO = NSSH(ISYM)
    NIA = NIO+NAO
    NAE = NAO+NEO

    if ((NIA /= 0) .and. (NAE /= 0)) then
      ! G-matrix contribution to HC (G*C)

      call DGEMM_('N','N',NIA,NAE,NIA,One,G(ISTIA),NIA,C(ISTBM+NST),NIA,One,HC(ISTBM+NNST),NIA)

      ! H-matrix contribution to HC (-C*H)

      if (NAO /= 0) call DGEMM_('N','N',NIA,NAO,NAE,-One,C(ISTBM+NST),NIA,H(ISTH),NAE,One,HC(ISTBM+NNST),NIA)
      if (NAO*NEO /= 0) call DGEMM_('N','T',NIA,NEO,NAO,-One,C(ISTBM+NST),NIA,H(ISTH+NAO),NAE,One,HC(ISTBM+NAO*NIA+NNST),NIA)

      ! First Fock matrix contribution D*C*FP

      call DGEMM_('N','N',NIA,NAE,NAE,One,C(ISTBM+NST),NIA,F2(ISTAE),NAE,Zero,X,NIA)
      call DGEMM_('N','N',NIA,NAE,NIA,One,DIA(ISTIA),NIA,X,NIA,One,HC(ISTBM+NNST),NIA)

      ! Second Fock matrix contribution FP*C*D

      if (NAO /= 0) then
        call DGEMM_('N','N',NIA,NAO,NIA,One,F1(ISTIA),NIA,C(ISTBM+NST),NIA,Zero,X,NIA)
        call DGEMM_('N','N',NIA,NAO,NAO,One,X,NIA,DIA(ISTIA+NIA*NIO+NIO),NIA,One,HC(ISTBM+NNST),NIA)
      end if
    end if

    ISTIA = ISTIA+NIA**2
    ISTAE = ISTAE+NAE**2
    ISTBM = ISTBM+NIA*NAE
    ISTH = ISTH+NAO*NAE
    ISTZ = ISTZ+nTri_Elem(NAO-1)
  end do

  ! Add diagonal contributions to the CI part

  if (ICICP /= 0) HC(NST+1:NST+NROOT) = HC(NST+1:NST+NROOT)+CIN(NST+1:NST+NROOT)*(ENER(1:NROOT,ITER)-ENER(IROOT(1),ITER))

  if (NSXS /= 0) then

    ! BM contributions to CI part of sigma

    !call DGEMTX(NSXS,NROOT,One,BM,NSXS,C,1,HC(NST+1),1)
    call DGEMV_('T',NSXS,NROOT,One,BM,NSXS,C,1,One,HC(NST+1),1)

    ! BM contributions to SX part of sigma

    HC(NNST+1:NNST+NSXS) = HC(NNST+1:NNST+NSXS)+CIN(NST+1)*BM(1:NSXS)

  end if

  ! Remove any unwanted rotations:
  do I=1,NSXS
    if (HD(I+NROOT) > 1.0e20_wp) HC(I+NNST) = Zero
  end do

  ! Adding a constant times C to the HC vectors at this point
  ! is equivalent to modifying the underlying minimization problem
  ! by adding a penalty for orbital rotations.
  ! This should be large enough that rotations get confined to values
  ! for which the Taylor expansion of rotations (which underlies the
  ! orbital optimization theory) is not too unrealistic.
  ! Example: if SXDAMP=0.0001, then a total rotation 'angle' of 0.1
  ! radians is penalized as an energy increase of 0.0001*(0.1)**2
  ! i.e., 10**(-6) a.u.
  ! Larger SXDAMP may make iterations sluggier.
  ! Too low SXDAMP may give erratic convergence in some exceptional
  ! cases.
  ! SXDAMP is set in READIN.
  HC(NNST+1:NNST+NSXS) = HC(NNST+1:NNST+NSXS)+SXDAMP*C(1:NSXS)

  ! Renormalize the sigma vector

  HC(NNST+1:NNST+NSXS) = SXN(1:NSXS)*HC(NNST+1:NNST+NSXS)

  ! Add Level shift part of the diagonal

  HC(NNST+1:NNST+NSXS) = HC(NNST+1:NNST+NSXS)+SXSHFT*CIN(NNST+1:NNST+NSXS)
  NST = NST+NDIMSX
end do

! Test print out of the sigma vector

if (IPRLEV >= DEBUG) write(u6,1000) (HC(I),I=1,NDIMSX)

1000 format(/1X,'Sigma vector in SIGVEC'/(1X,10F11.6))

return

end subroutine SIGVEC
