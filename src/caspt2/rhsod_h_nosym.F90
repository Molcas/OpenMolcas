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
! Copyright (C) Steven Vancoillie                                      *
!***********************************************************************

subroutine RHSOD_H_NOSYM(IVEC)

use SUPERINDEX, only: MAGEB, MAGTB, MIGEJ, MIGTJ
use CHOVEC_IO, only: ChoVec_Read, ChoVec_Size, NVTOT_CHOSYM
use PrintLevel, only: DEBUG
use Sigma_Passes, only: iVecHCore, Sgm_HCore_Block
#ifdef _MOLCAS_MPP_
use GA_Wrapper, only: DBL_MB
#else
use fake_GA, only: GA_Arrays
#endif
use caspt2_global, only: iPrGlb
use caspt2_module, only: NAGEB, NAGTB, NIGEJ, NIGTJ, NSSHT
use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Three, Half
use Definitions, only: wp, iwp, u6

implicit none
! IVEC  in  vector receiving case H, or iVecHCore: the in-core case-H blocks of Sigma_Passes (HDIRect)
integer(kind=iwp), intent(in) :: IVEC
integer(kind=iwp) :: IA, IAEND, IAGEB, IAGTB, IASTA, IC, iCASE, IDX, IIEND, IISTA, IJ, IJGEL, IJGTL, IL, IOSYM(8,8), lg_W, LIJOFF, &
                     LILOFF, MW, NAS, NBLOCK, NCHOBUF, NIS, NV, NW
real(kind=wp) :: AJCL, ALCJ, HMACJL, HPACJL, SCL
real(kind=wp), allocatable :: AIBJ(:,:), CHOBUF(:)
integer(kind=iwp), parameter :: NOSYM = 1
real(kind=wp), parameter :: SQRT3 = sqrt(Three), SQRTH = sqrt(Half)

if (iPrGlb >= DEBUG) write(u6,*) 'RHS on demand: case H'

!***********************************************************************
! Case H:
!   WP(jl,ac)=((ajcl)+(alcj))/SQRT((1+Kron(jl))*(1+Kron(ac))
!   WM(jl,ac)=((ajcl)-(alcj))*SQRT(Three)
!***********************************************************************

NV = NVTOT_CHOSYM(NOSYM)
call mma_ALLOCATE(AIBJ,NSSHT,NSSHT,Label='AIBJ')
NBLOCK = NV*NSSHT

!***********************************************************************
!SVC: read in all the cholesky vectors (need all symmetries)
!***********************************************************************
call CHOVEC_SIZE(4,NCHOBUF,IOSYM)

call mma_allocate(CHOBUF,NCHOBUF,Label='CHOBUF')

call CHOVEC_READ(4,CHOBUF,NCHOBUF)

iCASE = 12

NAS = NAGEB(NOSYM)
NIS = NIGEJ(NOSYM)
NW = NAS*NIS

if (NW /= 0) then

  if (IVEC == iVecHCore) then
    lg_W = Sgm_HCore_Block(NOSYM,iCASE)
  else
    call RHS_ALLO(NAS,NIS,lg_W)
  end if
  call RHS_ACCESS(NAS,NIS,lg_W,IASTA,IAEND,IISTA,IIEND,MW)
  NW = NAS*(IIEND-IISTA+1)

  do IJGEL=IISTA,IIEND
    IJ = MIGEJ(1,IJGEL)
    IL = MIGEJ(2,IJGEL)
    LIJOFF = 1+NBLOCK*(IJ-1)
    LILOFF = 1+NBLOCK*(IL-1)
    ! precompute integral blocks
    call DGEMM_('T','N',NSSHT,NSSHT,NV,One,CHOBUF(LIJOFF),NV,CHOBUF(LILOFF),NV,Zero,AIBJ,NSSHT)
    do IAGEB=IASTA,IAEND ! these are always all elements
      IA = MAGEB(1,IAGEB)
      IC = MAGEB(2,IAGEB)
      AJCL = AIBJ(IA,IC)
      ALCJ = AIBJ(IC,IA)
      ! HP(ac,jl)=((ajcl)+(alcj))/SQRT((1+Kron(jl))*(1+Kron(ac))
      SCL = One
      if (IA == IC) SCL = SCL*SQRTH
      if (IL == IJ) SCL = SCL*SQRTH
      HPACJL = SCL*(AJCL+ALCJ)
      ! write element HP(ac,jl)
      IDX = IAGEB+NAS*(IJGEL-IISTA)
#     ifdef _MOLCAS_MPP_
      DBL_MB(MW+IDX-1) = HPACJL
#     else
      GA_Arrays(lg_w)%A(IDX) = HPACJL
#     endif
    end do
  end do
  !*********************************************************************
  call RHS_RELEASE_UPDATE(lg_W,IASTA,IAEND,IISTA,IIEND)
  if (IVEC /= iVecHCore) then
    call RHS_SAVE(NAS,NIS,lg_W,iCASE,NOSYM,iVEC)
    call RHS_FREE(lg_W)
  end if
  !*********************************************************************
end if

iCASE = 13

NAS = NAGTB(NOSYM)
NIS = NIGTJ(NOSYM)
NW = NAS*NIS

if (NW /= 0) then

  if (IVEC == iVecHCore) then
    lg_W = Sgm_HCore_Block(NOSYM,iCASE)
  else
    call RHS_ALLO(NAS,NIS,lg_W)
  end if
  call RHS_ACCESS(NAS,NIS,lg_W,IASTA,IAEND,IISTA,IIEND,MW)
  NW = NAS*(IIEND-IISTA+1)

  do IJGTL=IISTA,IIEND
    IJ = MIGTJ(1,IJGTL)
    IL = MIGTJ(2,IJGTL)
    LIJOFF = 1+NBLOCK*(IJ-1)
    LILOFF = 1+NBLOCK*(IL-1)
    ! precompute integral blocks
    call DGEMM_('T','N',NSSHT,NSSHT,NV,One,CHOBUF(LIJOFF),NV,CHOBUF(LILOFF),NV,Zero,AIBJ,NSSHT)
    do IAGTB=IASTA,IAEND ! these are always all elements
      IA = MAGTB(1,IAGTB)
      IC = MAGTB(2,IAGTB)
      AJCL = AIBJ(IA,IC)
      ALCJ = AIBJ(IC,IA)
      ! HM(ac,jl)=((ajcl)-(alcj))/SQRT((1+Kron(jl))*(1+Kron(ac))
      SCL = SQRT3
      HMACJL = SCL*(AJCL-ALCJ)
      ! write element HM(ac,jl)
      IDX = IAGTB+NAS*(IJGTL-IISTA)
#     ifdef _MOLCAS_MPP_
      DBL_MB(MW+IDX-1) = HMACJL
#     else
      GA_Arrays(lg_W)%A(IDX) = HMACJL
#     endif
    end do
  end do
  !*********************************************************************

  call RHS_RELEASE_UPDATE(lg_W,IASTA,IAEND,IISTA,IIEND)
  if (IVEC /= iVecHCore) then
    call RHS_SAVE(NAS,NIS,lg_W,iCASE,NOSYM,iVEC)
    call RHS_FREE(lg_W)
  end if
end if
!***********************************************************************

call mma_deallocate(CHOBUF)

call mma_DEALLOCATE(AIBJ)

end subroutine RHSOD_H_NOSYM
