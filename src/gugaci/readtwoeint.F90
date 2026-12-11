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
! Copyright (C) 2007, Bingbing Suo                                     *
!***********************************************************************

subroutine readtwoeint(nft,norb,ngsm,multab,maporb,noidx)

use Index_Functions, only: nTri_Elem
use gugaci_global, only: lenintegral, max_orb, ntrabuf, ntratoc
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: nft, norb(8), ngsm, multab(8,8), maporb(max_orb), noidx(8)
integer(kind=iwp) :: idisk, idx, iout, lenrd, li, lj, lk, ll, lri, lrj, lrk, lrl, nbpq, nbrs, nintb, nop, noq, nor, nos, nsp, &
                     nspq, nspqr, nsq, nsr, nss, nssm, ntj, ntk, numax, numin
real(kind=wp) :: val
integer(kind=iwp), allocatable :: itratoc(:)
real(kind=wp), allocatable :: buff(:)

idisk = 0
lenrd = ntratoc*lenintegral
write(u6,*) lenrd
call mma_allocate(itratoc,ntratoc,label='itratoc')
!call idatard(nft,itratoc,lenrd,idisk)
call idafile(nft,2,itratoc,ntratoc,idisk)
!write(u6,'(10(1x,i8))') itratoc(1:10)
call mma_deallocate(itratoc)
call mma_allocate(buff,ntrabuf,label='buff')
write(u6,2000)
do nsp=1,ngsm
  nop = norb(nsp)
  do nsq=1,nsp
    noq = norb(nsq)
    nspq = multab(nsp,nsq)
    do nsr=1,nsp
      nor = norb(nsr)
      nspqr = multab(nspq,nsr)
      nssm = nsr
      if (nsr == nsp) nssm = nsq
      do nss=1,nssm
        if (nspqr /= nss) cycle
        nos = norb(nss)

        if (nsr == nss) then
          nbpq = nTri_Elem(nop)
          nbrs = nTri_Elem(nos)
          if (nsp == nsr) then
            ! (ii|ii) type 1 int
            nintb = nTri_Elem(nbpq)
          else
            ! (ii|jj) type 3 int
            nintb = nbpq*nbrs
          end if
        else
          nbpq = nop*noq
          nbrs = nor*nos
          if (nsp == nsr) then
            ! (ij|ij) type 2 int
            nintb = nTri_Elem(nbpq)
          else
            ! (ij|kl) type 4 int
            nintb = nbpq*nbrs
          end if
        end if

        if (nintb == 0) cycle
        write(u6,2100) nsp,nsq,nsr,nss,nop,noq,nor,nos,nintb

        idx = 0
        iout = 0
        !call ddatard(nft,buff,ntrabuf,idisk)
        call ddafile(nft,2,buff,ntrabuf,idisk)

        do li=1,nor
          ntj = nos
          if (nsr == nss) ntj = li
          do lj=1,ntj
            ntk = 1
            if (nsp == nsr) ntk = li
            do lk=ntk,nop
              numin = 1
              if ((nsp == nsr) .and. (lk == li)) numin = lj
              numax = noq
              if (nsp == nsq) numax = lk
              do ll=numin,numax
                iout = iout+1
                if (iout > ntrabuf) then
                  !call ddatard(nft,buff,ntrabuf,idisk)
                  call ddafile(nft,2,buff,ntrabuf,idisk)
                  iout = 1
                end if
                idx = idx+1
                val = buff(iout)
                lri = maporb(lk+noidx(nsp))
                lrj = maporb(ll+noidx(nsq))
                lrk = maporb(li+noidx(nsr))
                lrl = maporb(lj+noidx(nss))
                !write(u6,'(9(1x,i2),1x,f18.9)') li,lj,lk,ll,lri,lrj,lrk,lrl,iout,val
                call intrw_mol(lri,lrj,lrk,lrl,val)
              end do
            end do
          end do
        end do

      end do
    end do
  end do
end do
call mma_deallocate(buff)

2000 format(/7x,'symmetry',6x,' orbitals',8x,'integrals')
2100 format(7x,4i2,1x,4i4,2x,3x,i9)

end subroutine readtwoeint
