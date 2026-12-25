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

! First-order part of a CASPT2 transition density matrix, per case:
!   XC(p,q,iC) = <Bra|E_pq|Psi1>, the contribution of case iC = A, C, D
! where Psi1 = sum_P T_P |P> is the first-order wave function of the
! state Ket, with T in the contravariant representation (IVEC = IVECC)
! and the excitation basis built on |Ket>:
!   case A:  |tuv,i>  = E_ti E_uv |Ket>
!   case C:  |tuv,a>  = E_at E_uv |Ket>
!   case D:  |tu1,ai> = E_ai E_tu |Ket>,  |tu2,ai> = E_ti E_au |Ket>
! Only these cases give non-zero one-electron matrix elements with a
! CAS bra, for (p,q) = (i,t), (t,a) and (i,a):
!   <Bra|E_it|Psi1> = sum_xyz T(xyz,i) (2 d_tx <E_yz> - <E_xt E_yz>)
!   <Bra|E_ta|Psi1> = sum_xyz T(xyz,a) <E_tx E_yz>
!   <Bra|E_ia|Psi1> = sum_tu (2 T(tu1,ai) - T(tu2,ai)) <E_tu>
! with <...> = <Bra|...|Ket> (TG1, and TG2 normal ordered as from MKTG3).
! XC is square, NO x NO, in the CASPT2 orbital numbering (inactive,
! active, secondary; no frozen or deleted orbitals). C1 only.
! Parallel: every process works on the columns (inactive or secondary
! super-index) of the RHS arrays it holds; XC is summed at the end.
! The case D pair index is i+NI*(a-1) in C1.

subroutine TRDNS1T(IVEC,TG1,TG2,NASHT,NO,XC)

use SUPERINDEX, only: KTU, KTUV
#ifdef _MOLCAS_MPP_
use Para_Info, only: Is_Real_Par
use GA_Wrapper, only: DBL_MB
#endif
use fake_GA, only: GA_Arrays
use caspt2_module, only: nASup, nInDep, nIsh, nISup, nSym
use BLAS_wrappers, only: dgemm_, dgemv_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: IVEC, NASHT, NO
real(kind=wp), intent(in) :: TG1(NASHT,NASHT), TG2(NASHT,NASHT,NASHT,NASHT)
real(kind=wp), intent(out) :: XC(NO,NO,3)
integer(kind=iwp) :: iC, ICASE, iHi, iLo, IU, jHi, jLo, lVec, MV, NA, NAS, NCol, NI, NIS
real(kind=wp), allocatable :: G2(:,:,:,:)
integer(kind=iwp), parameter :: ICases(3) = [1,4,5]

if (nSym /= 1) then
  write(u6,*) 'TRDNS1T: only C1 is implemented'
  call Abend()
end if
NI = nIsh(1)
NA = NASHT
XC(:,:,:) = Zero

! G2(t,u,v,x) = <E_tu E_vx>
call mma_allocate(G2,NA,NA,NA,NA,Label='G2')
G2(:,:,:,:) = TG2(:,:,:,:)
do IU=1,NA
  G2(:,IU,IU,:) = G2(:,IU,IU,:)+TG1(:,:)
end do

do iC=1,3
  ICASE = ICases(iC)
  NAS = nASup(1,ICASE)
  NIS = nISup(1,ICASE)
  if ((nInDep(1,ICASE) == 0) .or. (NAS*NIS == 0)) cycle
  call RHS_ALLO(NAS,NIS,lVec)
  call RHS_READ(NAS,NIS,lVec,ICASE,1,IVEC)
  call RHS_ACCESS(NAS,NIS,lVec,iLo,iHi,jLo,jHi,MV)
  NCol = jHi-jLo+1
  if ((jLo > 0) .and. (NCol > 0)) then
#   ifdef _MOLCAS_MPP_
    if (Is_Real_Par()) then
      call TRDNS1T_Blk(DBL_MB(MV:MV+NAS*NCol-1))
    else
#   endif
      call TRDNS1T_Blk(GA_Arrays(MV)%A)
#   ifdef _MOLCAS_MPP_
    end if
#   endif
  end if
  call RHS_RELEASE(lVec,iLo,iHi,jLo,jHi)
  call RHS_FREE(lVec)
end do

call mma_deallocate(G2)

call GADGOP(XC,3*NO*NO,'+')

contains

! the columns jLo..jHi of case ICASE, T(NAS,NCol)
subroutine TRDNS1T_Blk(T)

  real(kind=wp), intent(in) :: T(NAS,*)
  integer(kind=iwp) :: IA, II, IS, IT, IX, IY, IZ, K, NTU
  real(kind=wp), allocatable :: MAt(:,:), W(:), Y(:,:)

  select case (ICASE)
    case (1)
      ! X(i,t) = sum_xyz T(xyz,i) MAt(xyz,t), MAt(xyz,t) = 2 d_tx <E_yz> - <E_xt E_yz>
      call mma_allocate(MAt,NAS,NA,Label='MAt')
      call mma_allocate(Y,NCol,NA,Label='Y')
      MAt(:,:) = Zero
      do IT=1,NA
        do IZ=1,NA
          do IY=1,NA
            do IX=1,NA
              K = KTUV(IX,IY,IZ)
              MAt(K,IT) = -G2(IX,IT,IY,IZ)
              if (IX == IT) MAt(K,IT) = MAt(K,IT)+Two*TG1(IY,IZ)
            end do
          end do
        end do
      end do
      call dgemm_('T','N',NCol,NA,NAS,One,T,NAS,MAt,NAS,Zero,Y,NCol)
      XC(jLo:jHi,NI+1:NI+NA,1) = Y(:,:)
      call mma_deallocate(MAt)
      call mma_deallocate(Y)
    case (4)
      ! X(t,a) = sum_xyz MAt(t,xyz) T(xyz,a), MAt(t,xyz) = <E_tx E_yz>
      call mma_allocate(MAt,NA,NAS,Label='MAt')
      call mma_allocate(Y,NA,NCol,Label='Y')
      MAt(:,:) = Zero
      do IZ=1,NA
        do IY=1,NA
          do IX=1,NA
            MAt(:,KTUV(IX,IY,IZ)) = G2(:,IX,IY,IZ)
          end do
        end do
      end do
      call dgemm_('N','N',NA,NCol,NAS,One,MAt,NA,T,NAS,Zero,Y,NA)
      XC(NI+1:NI+NA,NI+NA+jLo:NI+NA+jHi,2) = Y(:,:)
      call mma_deallocate(MAt)
      call mma_deallocate(Y)
    case (5)
      ! X(i,a) = sum_tu (2 T(tu1,ai) - T(tu2,ai)) <E_tu>, column IS = i+NI*(a-1)
      NTU = NA**2
      call mma_allocate(W,NAS,Label='W')
      call mma_allocate(Y,NCol,1,Label='Y')
      W(:) = Zero
      do IX=1,NA
        do IT=1,NA
          W(KTU(IT,IX)) = Two*TG1(IT,IX)
          W(KTU(IT,IX)+NTU) = -TG1(IT,IX)
        end do
      end do
      call dgemv_('T',NAS,NCol,One,T,NAS,W,1,Zero,Y,1)
      do IS=jLo,jHi
        II = mod(IS-1,NI)+1
        IA = (IS-1)/NI+1
        XC(II,NI+NA+IA,3) = Y(IS-jLo+1,1)
      end do
      call mma_deallocate(W)
      call mma_deallocate(Y)
    case default
  end select

end subroutine TRDNS1T_Blk

end subroutine TRDNS1T
