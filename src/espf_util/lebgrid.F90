!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but    *
! it is provided "as is" and without any express or implied warranties.*
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!***********************************************************************

subroutine LebGrid(natom,Cord,AN,iRMax,DeltaR,nLebPt,IsMM,nGrdPt,Grid,DGrid,nAtQM,DoDeriv,Process)
!***********************************************************************
!                                                                      *
!     Builds an atom-centered Lebedev grid for the ESPF method,        *
!     following M. Huix-Rotllant and N. Ferre, J. Chem. Theory         *
!     Comput. 17, 538 (2021) [hal-03015736]: each QM atom A carries    *
!     iRMax concentric spheres of radius RvdW(A)+j*DeltaR              *
!     (j=1,...,iRMax), each discretized with a Lebedev angular grid    *
!     of (approximately) nLebPt points. All grid points lying inside   *
!     the van der Waals radius of any QM atom are discarded.           *
!     All the grid weights are set to 1, so their derivatives are 0.   *
!                                                                      *
!     If DoDeriv, the derivatives of the grid points with respect to   *
!     the Cartesian coordinates of the QM atoms are returned in        *
!     DGrid(iPnt,jQM,i,j) = d Grid(i,iPnt) / d Cord(j,QM atom jQM).    *
!     Each grid point sits on a sphere centered on one single QM       *
!     atom, hence DGrid(iPnt,jQM,:,:) is the 3x3 unit matrix if jQM    *
!     is the atom at the center of the sphere, and zero otherwise.     *
!                                                                      *
!***********************************************************************

use, intrinsic :: iso_c_binding, only: c_double
use Lebedev_quadrature, only: available_table, ld_by_rule, order_table, rule_max
use espf_global, only: LebW, LebDW, GridSmoothSigma, GridWMin
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Angstrom, Pi
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: natom, iRMax, nLebPt, AN(natom), IsMM(natom), nAtQM
real(kind=wp), intent(in) :: Cord(3,natom), DeltaR
integer(kind=iwp), intent(inout) :: nGrdPt
real(kind=wp), intent(out) :: Grid(3,nGrdPt)
real(kind=wp), intent(out) :: DGrid(nGrdPt,nAtQM,3,3)
logical(kind=iwp), intent(in) :: DoDeriv, Process
integer(kind=iwp) :: iAt, iAtC, iBest, iCar, iPt, iQM, iSet, jAt, jSh, jQM, l, mPt, nLeb, iPL
real(kind=wp) :: BestDiff, d, dFdd, deltaC, dx, dy, dz, dvec(3), F, Px, Py, Pz, R2, RA, Rj, Rtmp, Wgt, xarg
logical(kind=iwp) :: Keep
real(kind=wp), allocatable :: LX(:), LY(:), LZ(:), LW(:)
integer(kind=iwp), allocatable :: QMAt(:)
integer(kind=iwp), external :: iPL_espf

! erf (error function) is not accepted implicitly by all compilers, so
! bind it explicitly to the C library function
interface
  function erf_c(x) bind(C,name='erf')
    use, intrinsic :: iso_c_binding, only: c_double
    real(kind=c_double), value :: x
    real(kind=c_double) :: erf_c
  end function erf_c
end interface
real(kind=wp), parameter :: RVDW(0:54) = [2.00_wp, &                                                                    ! X
                                          1.20_wp,1.40_wp, &                                                            ! H-He
                                          1.82_wp,Zero,Zero,1.70_wp,1.55_wp,1.50_wp,1.47_wp,1.54_wp, &                  ! Li-Ne
                                          2.27_wp,1.73_wp,2.30_wp,2.10_wp,1.80_wp,1.80_wp,1.75_wp,1.88_wp, &            ! Na-Ar
                                          2.75_wp,Zero,Zero,Zero,1.22_wp,Zero,Zero,Zero,Zero,1.63_wp,1.40_wp,1.39_wp, & ! K-Zn
                                            1.87_wp,Zero,1.85_wp,1.90_wp,1.85_wp,2.02_wp, &                             ! Ga-Kr
                                          Zero,Zero,Zero,Zero,Zero,Zero,Zero,Zero,Zero,1.63_wp,1.72_wp,1.58_wp, &       ! Rb-Cd
                                            1.93_wp,2.17_wp,Zero,2.06_wp,1.98_wp,2.16_wp]                               ! In-Xe

iPL = iPL_espf()

! Smooth grid weights are stored in espf_global. Reset them here so that
! repeated MkGrid calls in the same process do not leak memory.

if (allocated(LebW)) call mma_deallocate(LebW)
if (allocated(LebDW)) call mma_deallocate(LebDW)
call mma_allocate(QMAt,nAtQM,label='ESPF_QMAtoms')
iQM = 0
do iAt=1,natom
  if (IsMM(iAt) /= 0) cycle
  iQM = iQM+1
  QMAt(iQM) = iAt
end do
if (Process) then
  call mma_allocate(LebW,nGrdPt,label='ESPF_LebW')
  if (DoDeriv) call mma_allocate(LebDW,nGrdPt,3,nAtQM,label='ESPF_LebDW')
end if

! Select the available full (sym=0) Lebedev rule closest to nLebPt points

iBest = 0
nLeb = 0
BestDiff = huge(One)
do iSet=1,rule_max
  if (available_table(iSet) == 1) then
    mPt = order_table(0,iSet)
    if (abs(mPt-nLebPt) < BestDiff) then
      BestDiff = abs(real(mPt-nLebPt,kind=wp))
      iBest = iSet
      nLeb = mPt
    end if
  end if
end do
if (iBest == 0) then
  write(u6,'(A)') ' Error in espf/lebgrid: no available Lebedev rule!'
  call Quit_OnUserError()
end if
mPt = order_table(0,iBest)
call mma_allocate(LX,mPt,label='LebX')
call mma_allocate(LY,mPt,label='LebY')
call mma_allocate(LZ,mPt,label='LebZ')
call mma_allocate(LW,mPt,label='LebW')
call ld_by_rule(0,iBest,LX,LY,LZ,LW)

if (Process .and. (iPL >= 3)) then
  write(u6,'(A,I5,A,I2,A)') ' LEBEDEV grid: ',mPt,' angular points per sphere, ',iRMax,' spheres per QM atom'
  write(u6,'(A,F8.4,A)') ' ... radial spacing of ',DeltaR*Angstrom,' angstrom beyond the van der Waals radii.'
end if

! Loop over the QM atoms, the radial shells and the Lebedev points

iPt = 0
iQM = 0
do iAt=1,natom
  if (IsMM(iAt) /= 0) cycle
  iQM = iQM+1
  RA = RVDW(AN(iAt))/Angstrom
  do jSh=1,iRMax
    Rj = RA+real(jSh,kind=wp)*DeltaR
    do l=1,mPt
      Px = Cord(1,iAt)+Rj*LX(l)
      Py = Cord(2,iAt)+Rj*LY(l)
      Pz = Cord(3,iAt)+Rj*LZ(l)

      ! Smooth vdW cutoff: w_p = prod_A F((|r_p-r_A|-R_A)/sigma), with
      ! F(x)=0.5*(1+erf(x)). Points with w_p <= GridWMin are still removed,
      ! but the removed contribution is below GridWMin.

      Wgt = One
      do jAt=1,natom
        if (IsMM(jAt) /= 0) cycle
        dx = Px-Cord(1,jAt)
        dy = Py-Cord(2,jAt)
        dz = Pz-Cord(3,jAt)
        R2 = dx*dx+dy*dy+dz*dz
        Rtmp = RVDW(AN(jAt))/Angstrom
        d = sqrt(R2)
        xarg = (d-Rtmp)/GridSmoothSigma
        if (xarg < -8.0_wp) then
          F = Zero
        else
          F = 0.5_wp*(One+erf_c(xarg))
        end if
        Wgt = Wgt*F
      end do
      Keep = (Wgt > GridWMin)

      if (Keep) then
        iPt = iPt+1
        if (Process) then
          Grid(1,iPt) = Px
          Grid(2,iPt) = Py
          Grid(3,iPt) = Pz
          LebW(iPt) = Wgt
          if (DoDeriv) then
            DGrid(iPt,:,:,:) = Zero
            DGrid(iPt,iQM,1,1) = One
            DGrid(iPt,iQM,2,2) = One
            DGrid(iPt,iQM,3,3) = One

            ! d w_p / d Cord(l, QM atom jQM). The product rule is written as
            ! (w/F_jAt)*F'_jAt so that no division by a vanishing F occurs
            ! for points that are actually kept.

            LebDW(iPt,:,:) = Zero
            do jQM=1,nAtQM
              iAtC = QMAt(jQM)
              do jAt=1,natom
                if (IsMM(jAt) /= 0) cycle
                dx = Px-Cord(1,jAt)
                dy = Py-Cord(2,jAt)
                dz = Pz-Cord(3,jAt)
                R2 = dx*dx+dy*dy+dz*dz
                Rtmp = RVDW(AN(jAt))/Angstrom
                d = sqrt(R2)
                if (d <= Zero) cycle
                xarg = (d-Rtmp)/GridSmoothSigma
                if (xarg < -8.0_wp) then
                  F = Zero
                else
                  F = 0.5_wp*(One+erf_c(xarg))
                end if
                if (F <= Zero) cycle
                dFdd = exp(-xarg*xarg)/(GridSmoothSigma*sqrt(Pi))
                deltaC = Zero
                if (iAt == iAtC) deltaC = deltaC+One
                if (jAt == iAtC) deltaC = deltaC-One
                if (deltaC == Zero) cycle
                dvec(1) = dx
                dvec(2) = dy
                dvec(3) = dz
                do iCar=1,3
                  LebDW(iPt,iCar,jQM) = LebDW(iPt,iCar,jQM)+(Wgt/F)*dFdd*(dvec(iCar)/d)*deltaC
                end do
              end do
            end do
          end if
        end if
      end if
    end do
  end do
end do
if (iQM /= nAtQM) then
  write(u6,'(A)') ' Error in espf/lebgrid: iQM != nAtQM!'
  call Abend()
end if
nGrdPt = iPt

if (Process .and. (iPL >= 4)) then
  write(u6,'(A)') ' LEBEDEV grid (in angstrom) '
  do iPt=1,nGrdPt
    write(u6,'(A4,3F15.6)') ' X  ',Grid(1,iPt)*Angstrom,Grid(2,iPt)*Angstrom,Grid(3,iPt)*Angstrom
  end do
end if

call mma_deallocate(LX)
call mma_deallocate(LY)
call mma_deallocate(LZ)
call mma_deallocate(LW)
call mma_deallocate(QMAt)

return

end subroutine LebGrid
