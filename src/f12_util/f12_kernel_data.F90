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
! Global description of the two-electron kernel used by Rys_F12.
!
! The correlation factor is a contracted Gaussian geminal
!
!     f12(r12) = sum_i Coef(i) * exp(-Omega(i)*r12**2),  i = 1..nGem
!
! iKernel selects the operator whose integrals are evaluated:
!
!     Kernel_GG    : sum_i Coef(i) exp(-Omega(i) r12**2)
!                    (f12, or f12**2 via Set_Geminal_Squared)
!     Kernel_GG_R  : sum_i Coef(i) exp(-Omega(i) r12**2)/r12          (f12/r12)
!     Kernel_R2_GG : sum_i Coef(i) r12**2 exp(-Omega(i) r12**2)
!                    (|grad_1 f12|**2 via Set_Geminal_DComm)
!
! F12_nRys/F12_nRaise give the number of "roots" per primitive quartet
! and the raise in angular momentum needed for the 2D integrals.

module F12_Kernel_Data

use Index_Functions, only: nTri3_Elem1, nTri_Elem
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, Two, Four
use Definitions, only: wp, iwp

implicit none
private

integer(kind=iwp), parameter :: Kernel_None = 0, Kernel_GG = 1, Kernel_GG_R = 2, Kernel_R2_GG = 3

integer(kind=iwp) :: iKernel = Kernel_None, nGem = 0
! Omega(nGem), Coef(nGem): exponents and coefficients of the current geminal
real(kind=wp), allocatable :: Coef(:), Omega(:)

! STG-nG fits of exp(-r) = sum_i c_i exp(-a_i r^2), n = 6, 8, 10, least
! squares with weight r^2 exp(-3r) (supplement f12int/tests/stg_fit.py). Error of the
! MP2-F12 energy vs the exact Slater geminal, H2O/cc-pVDZ-F12, gamma 0.9:
! 6G 2.0e-5, 8G 1.2e-6, 10G 7e-8 Eh. Default: 10G.
real(kind=wp), parameter :: STG6G_a(6) = [1.505966383488867e-01_wp,5.598953725758551e-01_wp,1.968556310599016e+00_wp, &
                                          7.013568066839178e+00_wp,2.851617559059653e+01_wp,1.689932947921730e+02_wp], &
                            STG6G_c(6) = [1.867258802026442e-01_wp,3.085713387592099e-01_wp,2.209642741654999e-01_wp, &
                                          1.348875502986378e-01_wp,7.996616699166313e-02_wp,4.699309787726073e-02_wp]
real(kind=wp), parameter :: STG8G_a(8) = [1.227170119111833e-01_wp,3.901391784743883e-01_wp,1.156264945835289e+00_wp, &
                                          3.315665595915764e+00_wp,9.710504645581198e+00_wp,3.091239993173965e+01_wp, &
                                          1.173820558954973e+02_wp,6.667419939145819e+02_wp], &
                            STG8G_c(8) = [1.263068489346103e-01_wp,2.659550979241267e-01_wp,2.243509331805110e-01_wp, &
                                          1.515013535585837e-01_wp,9.745653196232114e-02_wp,6.168443535659784e-02_wp, &
                                          3.829911582368017e-02_wp,2.331326426180539e-02_wp]
real(kind=wp), parameter :: STG10G_a(10) = [1.049993078660924e-01_wp,3.003020755944575e-01_wp,7.986348169502645e-01_wp, &
                                            2.028012772507887e+00_wp,5.092769603661804e+00_wp,1.309839882524463e+01_wp, &
                                            3.578534265773449e+01_wp,1.089396991292292e+02_wp,4.018673552814508e+02_wp, &
                                            2.239867666514419e+03_wp], &
                            STG10G_c(10) = [8.859221063870179e-02_wp,2.263336023370021e-01_wp,2.191695787034730e-01_wp, &
                                            1.611678850785879e-01_wp,1.103222773179359e-01_wp,7.404641569956329e-02_wp, &
                                            4.914344783448230e-02_wp,3.208779312421827e-02_wp,2.040460696314779e-02_wp, &
                                            1.263044509272871e-02_wp]
integer(kind=iwp) :: STG_nGauss = 10

! Compressed |grad f12|**2 for the 10G fit (gamma = 1 units): the 55
! unique terms of
!   |grad f10|**2/r**2 = sum_ij 4 c_i c_j a_i a_j exp(-(a_i+a_j) r**2)
! re-expanded in 28 Gaussians: the 10 terms with i, j <= 4 (long range)
! exactly, the rest by 18 Gaussians (nonlinear least squares, exponents
! above the smallest remaining one, residual weight r dr^(1/2);
! supplement f12int/tests/stg_compress.py). Kernel errors (relative): volume-integrated
! 5.3e-9, maximum 5.6e-8. A fit of the squared FITTED f12, hence consistent
! with it (unlike STG_Direct). Effect: E(F12) 1e-10 Eh (H2O DZ-F12),
! the |grad f12|^2 pass about 2x cheaper. f12**2 is NOT compressed: B is
! much more sensitive to it (20-24 term fits of the same quality changed
! E(F12) by 1e-9 (H2O) to 5e-9 Eh (benzene)). Used by Set_STG_GradSq for
! the built-in 10G fit unless MOLCAS_F12_NOCOMPRESS=1 (exact products).
real(kind=wp), parameter :: STG10G_GR_a(28) = [ &
                            2.099986157321848e-01_wp,4.053013834605499e-01_wp,6.006041511889150e-01_wp, &
                            9.036341248163569e-01_wp,1.098936892544722e+00_wp,1.597269633900529e+00_wp, &
                            2.133012080373979e+00_wp,2.328314848102345e+00_wp,2.826647589458152e+00_wp, &
                            4.056025545015774e+00_wp,5.475958634191524e+00_wp,6.604376290913299e+00_wp, &
                            8.751954943139184e+00_wp,1.320738720750135e+01_wp,1.788639895552380e+01_wp, &
                            2.964027439238151e+01_wp,4.361316406456700e+01_wp,6.984919516883018e+01_wp, &
                            1.212775768934402e+02_wp,1.793896225997787e+02_wp,2.803212669746607e+02_wp, &
                            4.579349608086235e+02_wp,7.698906786725848e+02_wp,1.312272259247851e+03_wp, &
                            1.923752369790269e+03_wp,2.042044600840185e+03_wp,2.588717460558644e+03_wp, &
                            4.479758447093773e+03_wp]
real(kind=wp), parameter :: STG10G_GR_c(28) = [ &
                            3.461178054658325e-04_wp,5.058005901146060e-03_wp,1.847884108533234e-02_wp, &
                            1.302568209152748e-02_wp,9.517565384526622e-02_wp,1.225510442327480e-01_wp, &
                            2.432322486686492e-02_wp,1.777241924117801e-01_wp,4.576860675082984e-01_wp, &
                            4.273250744264865e-01_wp,6.722854005036745e-01_wp,1.502329567374213e+00_wp, &
                            1.115951716732050e+00_wp,3.541173901986896e+00_wp,6.329747540515957e+00_wp, &
                            6.531082440485533e+00_wp,2.428746478746003e+01_wp,1.530810221638017e+01_wp, &
                            8.321448002751947e+01_wp,5.252931569885990e+01_wp,3.849176920050206e+01_wp, &
                            4.320067774923393e+02_wp,2.866109770506757e+02_wp,5.067817125143120e+01_wp, &
                            -1.120830541191113e+03_wp,1.984392988419675e+03_wp,2.623535927867488e+03_wp, &
                            3.202002581386850e+03_wp]
logical(kind=iwp) :: STG_Table10 = .false.

! Slater geminal: f12^2 and |grad f12|^2 as products of the f12 fit
! (nGauss(nGauss+1)/2 terms, r12^2 factor; default) or, with STG_Direct,
! fitted directly (exp(-2 gamma r), nGauss terms, ~5x cheaper). The direct
! fits are NOT consistent with the fitted f12 used elsewhere: H2O
! cc-pVDZ-F12 E(F12) error 7e-4 Eh (vs 6e-8 for products), so off.
logical(kind=iwp) :: STG_Direct = .false.

public :: Coef, F12_nRaise, F12_nRys, Free_Geminal, iKernel, Kernel_GG, Kernel_GG_R, Kernel_None, Kernel_R2_GG, Mem_Rys_F12, nGem, &
          Omega, Set_Geminal, Set_Geminal_DComm, Set_Geminal_Squared, Set_STG, Set_STG_GradSq, Set_STG_Squared, STG_Coef, &
          STG_Direct, STG_nGauss

contains

! define the current two-electron kernel: geminal sum_k Cffs(k) exp(-Exps(k) r12^2)
! (n terms) of kind iKer (Kernel_GG, Kernel_GG_R, Kernel_R2_GG); replaces
! the previous one
subroutine Set_Geminal(n,Exps,Cffs,iKer)

  integer(kind=iwp), intent(in) :: n, iKer
  real(kind=wp), intent(in) :: Exps(n), Cffs(n)

  call Free_Geminal()
  nGem = n
  call mma_allocate(Omega,n,label='F12Omega')
  call mma_allocate(Coef,n,label='F12Coef')
  Omega(:) = Exps(:)
  Coef(:) = Cffs(:)
  iKernel = iKer

end subroutine Set_Geminal

! Slater-type correlation factor f12 = -(1/gamma) exp(-gamma r12),
! represented by the STG-6G fit, with kernel iKer (Kernel_GG for f12,
! Kernel_GG_R for f12/r12)
! Development aid: if the environment variable MOLCAS_F12_FIT names a
! file with "n" followed by n lines "a_i c_i" (fit of exp(-r)), that fit
! is used instead of STG-6G.
subroutine Set_STG(Gamma,iKer)

  real(kind=wp), intent(in) :: Gamma
  integer(kind=iwp), intent(in) :: iKer
  integer(kind=iwp) :: i, Lu, n
  logical(kind=iwp) :: Found
  character(len=256) :: FName
  real(kind=wp), allocatable :: a(:), c(:)
  integer(kind=iwp), external :: IsFreeUnit

  STG_Table10 = .false.
  FName = ''
  call get_environment_variable('MOLCAS_F12_FIT',FName)
  if (FName /= '') then
    call f_Inquire(trim(FName),Found)
    if (Found) then
      Lu = IsFreeUnit(44)
      call molcas_open(Lu,trim(FName))
      read(Lu,*) n
      call mma_allocate(a,n,label='STGa')
      call mma_allocate(c,n,label='STGc')
      do i=1,n
        read(Lu,*) a(i),c(i)
      end do
      close(Lu)
      call Set_Geminal(n,a*Gamma**2,-c/Gamma,iKer)
      call mma_deallocate(a)
      call mma_deallocate(c)
      return
    end if
  end if
  select case (STG_nGauss)
    case (6)
      call Set_Geminal(6,STG6G_a*Gamma**2,-STG6G_c/Gamma,iKer)
    case (8)
      call Set_Geminal(8,STG8G_a*Gamma**2,-STG8G_c/Gamma,iKer)
    case default
      call Set_Geminal(10,STG10G_a*Gamma**2,-STG10G_c/Gamma,iKer)
      STG_Table10 = .true.
  end select

end subroutine Set_STG

! f12^2 = exp(-2 gamma r12)/gamma^2 (Slater geminal), kernel Kernel_GG
subroutine Set_STG_Squared(Gamma)
  real(kind=wp), intent(in) :: Gamma
  if (STG_Direct) then
    call Set_STG(Two*Gamma,Kernel_GG)
    ! Set_STG gives -(1/(2g)) exp(-2g r): scale to exp(-2g r)/g^2
    Coef(:) = -Coef(:)*Two/Gamma
  else
    call Set_STG(Gamma,Kernel_GG)
    call Set_Geminal_Squared()
  end if
end subroutine Set_STG_Squared

! |grad_1 f12|^2 = exp(-2 gamma r12) (Slater geminal)
subroutine Set_STG_GradSq(Gamma)
  real(kind=wp), intent(in) :: Gamma
  if (STG_Direct) then
    call Set_STG(Two*Gamma,Kernel_GG)
    Coef(:) = -Coef(:)*Two*Gamma
  else
    call Set_STG(Gamma,Kernel_GG)
    if (Compressed()) then
      ! 4 (c/gamma)**2 (a gamma**2)**2 = 4 c**2 a**2 gamma**2
      call Set_Geminal(28,STG10G_GR_a*Gamma**2,STG10G_GR_c*Gamma**2,Kernel_R2_GG)
    else
      call Set_Geminal_DComm()
    end if
  end if
end subroutine Set_STG_GradSq

! use the compressed |grad f12|**2 table (built-in 10G fit, not switched off)?
function Compressed()
  logical(kind=iwp) :: Compressed
  character(len=8) :: Val
  Val = ''
  call get_environment_variable('MOLCAS_F12_NOCOMPRESS',Val)
  Compressed = STG_Table10 .and. (Val(1:1) /= '1')
end function Compressed

! the fit of exp(-r) in use (n, a, c), e.g. for external checks
subroutine STG_Coef(n,a,c)

  integer(kind=iwp), intent(out) :: n
  real(kind=wp), intent(out) :: a(10), c(10)

  a(:) = Zero
  c(:) = Zero
  select case (STG_nGauss)
    case (6)
      n = 6
      a(1:6) = STG6G_a(:)
      c(1:6) = STG6G_c(:)
    case (8)
      n = 8
      a(1:8) = STG8G_a(:)
      c(1:8) = STG8G_c(:)
    case default
      n = 10
      a(1:10) = STG10G_a(:)
      c(1:10) = STG10G_c(:)
  end select

end subroutine STG_Coef

! Replace the current geminal by its square,
!   f12**2 = sum_ij c_i c_j exp(-(w_i+w_j) r12**2),
! keeping only the n(n+1)/2 unique terms.
subroutine Set_Geminal_Squared()

  integer(kind=iwp) :: i, ij, iKer, j, n
  real(kind=wp), allocatable :: C2(:), W2(:)

  n = nGem
  iKer = iKernel ! local copy: Set_Geminal resets iKernel
  call mma_allocate(W2,nTri_Elem(n),label='F12W2')
  call mma_allocate(C2,nTri_Elem(n),label='F12C2')
  ij = 0
  do i=1,n
    do j=1,i
      ij = ij+1
      W2(ij) = Omega(i)+Omega(j)
      C2(ij) = Coef(i)*Coef(j)
      if (i /= j) C2(ij) = Two*C2(ij)
    end do
  end do
  call Set_Geminal(ij,W2,C2,iKer)
  call mma_deallocate(W2)
  call mma_deallocate(C2)

end subroutine Set_Geminal_Squared

! Replace the current geminal f12 by the double-commutator kernel
!   [[T1+T2,f12],f12] -> |grad_1 f12|**2 + |grad_2 f12|**2 = 2 |grad_1 f12|**2
! returning here |grad_1 f12|**2 = sum_ij 4 c_i c_j w_i w_j r12**2 exp(-(w_i+w_j) r12**2)
! (unique pairs only); the factor relating it to the commutator is
! left to the caller.
subroutine Set_Geminal_DComm()

  integer(kind=iwp) :: i, ij, j, n
  real(kind=wp), allocatable :: C2(:), W2(:)

  n = nGem
  call mma_allocate(W2,nTri_Elem(n),label='F12W2')
  call mma_allocate(C2,nTri_Elem(n),label='F12C2')
  ij = 0
  do i=1,n
    do j=1,i
      ij = ij+1
      W2(ij) = Omega(i)+Omega(j)
      C2(ij) = Four*Coef(i)*Coef(j)*Omega(i)*Omega(j)
      if (i /= j) C2(ij) = Two*C2(ij)
    end do
  end do
  call Set_Geminal(ij,W2,C2,Kernel_R2_GG)
  call mma_deallocate(W2)
  call mma_deallocate(C2)

end subroutine Set_Geminal_DComm

! Number of "roots" per primitive quartet for total angular momentum lTot
function F12_nRys(lTot)

  integer(kind=iwp) :: F12_nRys
  integer(kind=iwp), intent(in) :: lTot

  select case (iKernel)
    case (Kernel_GG,Kernel_R2_GG)
      F12_nRys = nGem
    case (Kernel_GG_R)
      F12_nRys = nGem*((lTot+2)/2)
    case default
      F12_nRys = 0
  end select

end function F12_nRys

! Raise of nabMax and ncdMax needed for the 2D integrals
function F12_nRaise()

  integer(kind=iwp) :: F12_nRaise

  if (iKernel == Kernel_R2_GG) then
    F12_nRaise = 2
  else
    F12_nRaise = 0
  end if

end function F12_nRaise

! no F12 kernel (iKernel = Kernel_None): the Rys hooks refuse to switch on
subroutine Free_Geminal()

  call mma_deallocate(Omega,safe='*')
  call mma_deallocate(Coef,safe='*')
  nGem = 0
  iKernel = Kernel_None

end subroutine Free_Geminal

! Size of the work array needed by Rys_F12 for nT primitive quartets
! (must mirror the memory layout in Rys_F12). The output block is sized
! for the full range of Cartesian components (mabMin = mcdMin = 0).
function Mem_Rys_F12(iAnga,nT)

  integer(kind=iwp) :: Mem_Rys_F12
  integer(kind=iwp), intent(in) :: iAnga(4), nT
  integer(kind=iwp) :: labMax, mOut, nabcdX, nabMax, nabX, ncdMax, ncdX, nRaise, nRys, nTR

  nRys = F12_nRys(sum(iAnga))
  nRaise = F12_nRaise()
  nabMax = iAnga(1)+iAnga(2)
  ncdMax = iAnga(3)+iAnga(4)
  nabX = nabMax+nRaise
  ncdX = ncdMax+nRaise
  nabcdX = (nabX+1)*(ncdX+1)
  nTR = nT*nRys
  labMax = min(nabX,ncdX)
  mOut = nT*nTri3_Elem1(nabMax)*nTri3_Elem1(ncdMax)

  Mem_Rys_F12 = mOut & ! output
                +nT & ! Fact
                +nabcdX*3*nTR & ! xyz2D
                +2*3*nTR & ! PAQP, QCPQ
                +3*nTR*(max(min(nabX-1,1),0)+max(min(labMax,1),0)+max(min(ncdX-1,1),0)) & ! B10, B00, B01
                +nTR & ! U2
                +12*nT & ! Zeta, Eta, ZInv, EInv, P, Q, Kappas
                +nTR & ! RysEF scratch
                +nT*nGem & ! Boys arguments (Kernel_GG_R)
                +1

end function Mem_Rys_F12

end module F12_Kernel_Data
