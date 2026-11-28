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
! Copyright (C) 2007,2009, Bingbing Suo                                *
!***********************************************************************

! Jul. 3, 2009 -bsuo- subroutines are used in davidson diagonalization

subroutine cidiagonalize(mxvec)
!******************************************************
! this subroutine does diagonalization of
! ci matrix for multi-root mrci program
! 26 feb 2007 - write by suo bing
!------------------------------------------------------

use Index_Functions, only: nTri_Elem
use gugaci_global, only: indx, LuCiDia, LuCiTv1, LuCiTv2, LuCiVec, max_iter, max_kspace, max_root, maxciiter, mcroot, mjn, mroot, &
                         mth_eigen, nci_dim, vd, ve, vector1, vector2, vint_ci, vp, vthrealp, vthreen, vthreresid, vu
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: mxvec
integer(kind=iwp) :: i, iciter, id, iiter, irot, irset, irte, irts, itidx, jiter, kval, l, m, mi, mid, mn, mt, mtid, mtidx, mtsta, &
                     mtsta0, nd, nda, ni, numroot
real(kind=wp) :: depff, sc0, sc1, sct, scvp, sechc, valpha_criterion, venergy, venergy_criterion, vet, vresid_criterion, vuim
logical(kind=iwp) :: log_convergence, log_muliter, restart
integer(kind=iwp), allocatable :: idxvec(:)
real(kind=wp), allocatable :: difeci(:), valpha(:), vcien(:), vcienold(:), vresid(:)
real(kind=wp), parameter :: depc = 1.0e-7_wp
real(kind=wp), external :: c_time

venergy_criterion = vthreen
valpha_criterion = vthrealp
vresid_criterion = vthreresid
write(u6,*) ' threshold for convergence is set as'
write(u6,*) venergy_criterion,valpha_criterion,vresid_criterion

!write(u6,*) vthreen,vthrealp,vthreresid
log_convergence = .false.
log_muliter = .false.
if (mroot*nci_dim <= mxvec) log_muliter = .true.
mcroot = mroot
!*********************************************************************
! for debug use only

id = 1
if (id == 2) then

  indx(1) = 0
  indx(2) = nci_dim
  !vector1(1:nci_dim) = Zero
  !vector2(1:nci_dim) = Zero
  !call cielement()
  vector1(:) = Zero
  vector2(:) = Zero
  vector1(55) = One
  call readint(2,vint_ci)
  call vd_drt_ci_new()
  call dv_drt_ci_new()
  !call matrix_vector_multi_parallel_drt(sechc)
  do i=1,3450
    write(11,'(i8,1x,f18.8)') i,vector2(i)
  end do
  call abend()
end if
!***********************************************************************

mth_eigen = 0
numroot = mroot
call mma_allocate(idxvec,max_iter,label='idxvec')
call mma_allocate(difeci,max_root,label='difeci')
call mma_allocate(valpha,max_root,label='valpha')
call mma_allocate(vcien,max_root,label='vcien')
call mma_allocate(vcienold,max_root,label='vcienold')
call mma_allocate(vresid,max_root,label='vresid')
outer: do
  restart = .false.
  sc0 = c_time()
  vector1(:) = Zero
  vector2(:) = Zero
  if (log_muliter) then
    mcroot = mroot
    call mrcibasis(nci_dim,mroot,mjn,indx,vector1,vector2,vcien,mth_eigen,mroot)
    !call mrcibasis_init(nci_dim,mroot,mjn,indx,vector1,vector2,vcien,mth_eigen,mroot)
  else
    mcroot = 1
    if (mth_eigen == 0) then
      mth_eigen = 1
    else
      mth_eigen = mth_eigen+1
    end if
    if (mth_eigen == 1) then
      call mrcibasis(nci_dim,mroot,mjn,indx,vector1,vector2,vcien,mth_eigen,1)
    else
      mcroot = 1
      call mrcibasis_rest(nci_dim,numroot,mjn,indx,vector1,vector2,vcien,mth_eigen,1)
    end if
  end if
  !call abend()
  sc1 = c_time()
  sct = sc1-sc0
  write(u6,890) 2*mroot,sct

  idxvec(1) = mroot
  idxvec(2) = 2*mroot
  idxvec(3:max_iter) = 0
  vcienold(1:max_root) = Zero
  vresid(1:max_root) = Zero
  valpha(1:max_root) = Zero
  iiter = 2
  kval = 2*mroot
  mcroot = mroot
  mtsta = 1
  iciter = 0
  irset = 0

  write(u6,901)
  do while (.not. log_convergence)
    iciter = iciter+1
    sc0 = c_time()
    call matrmkmul(mtsta,iiter,idxvec,irset)
    call hotred(max_kspace,kval,vp,vd,ve,vu)
    call qlcm(max_kspace,kval,vd,ve,vu)
    !if (iciter == 3) call abend()

    vcienold(1:mroot) = vcien(1:mroot)
    valpha(mtsta:mroot) = Zero
    do m=mtsta,mroot
      vcien(m) = vd(m)
      valpha(m) = abs(vu(kval,m))
      difeci(m) = abs(vcien(m)-vcienold(m))
    end do

    call compute_residual_vector_mroot(mtsta,iiter,idxvec,vresid,vcien)
    !write(u6,900) iciter
    !write(u6,901)
    if (iciter == 1) then
      sechc = Zero
      scvp = Zero
    end if
    do mt=1,mroot
      write(u6,902) iciter,mt,vcien(mt),difeci(mt),valpha(mt),vresid(mt),sechc,scvp
    end do
    call xflush(u6)

    !write(u6,903) sechc,scvp
    !write(nf2,903) sechc,scvp
    mtsta0 = mtsta
    do mt=mtsta0,mroot
      if (((valpha(mt) < valpha_criterion) .or. (vresid(mt) < vresid_criterion)) .and. (abs(difeci(mt)) < venergy_criterion)) then
        if (mt == mtsta) then
          mtsta = mtsta+1
          mcroot = mcroot-1
        end if
        if (mtsta == mroot+1) then
          if (log_muliter) then
            log_convergence = .true.
            call get_eigvector(mtsta0,vcien,log_muliter)
            exit outer
          else
            if (mth_eigen < numroot) then
              call get_eigvector(mtsta0,vcien,log_muliter)
              log_convergence = .false.
              restart = .true.
            else
              log_convergence = .true.
              call get_eigvector(mtsta0,vcien,log_muliter)
              exit outer
            end if
          end if
        end if
      end if
    end do

    if (iciter > maxciiter) then
      write(u6,*) ' warning! mrci fail to converged! program stop!'
      write(u6,'(a30,1x,i3)') ' number of converged roots is=',mtsta0
      mtsta0 = mroot
      call get_eigvector(mtsta0,vcien,log_muliter)
      exit outer
    end if

    if (mtsta /= mtsta0) then
      nd = nci_dim*(mroot-mtsta0+1)
      call read_ml(lucidia,vector2,nd,2)
      ! write converged cm into file 7
      do mt=mtsta0,mtsta-1
        mtidx = indx(mt-mtsta0+1)
        call write_ml(lucivec,vector2(mtidx+1:mtidx+nci_dim),nci_dim,mt)
      end do
      nd = (mroot-mtsta0+1)*nci_dim
      vector2(1:nd) = vector1(1:nd)
      vector1(1:nd) = Zero
      mi = indx(mtsta-mtsta0+1)
      nd = (mroot-mtsta+1)*nci_dim
      do i=1,nd
        vector1(i) = vector2(i+mi)
      end do
    end if
    !write(u6,910) mtsta-1

    !*******************************************************************
    ! reset kspace

    if (kval+mcroot > max_kspace-1) then
      write(u6,911)

      nd = mroot*nci_dim
      vector1(1:nd) = Zero
      nd = (mroot-mtsta0+1)*nci_dim
      call read_ml(lucidia,vector2,nd,2)
      nda = nci_dim*mroot
      call read_ml(lucitv1,vector1,nda,1)
      !rewind(7)
      do mt=1,mtsta-1
        mtidx = indx(mt)
        call read_ml(lucivec,vector1(mtidx+1:mtidx+nci_dim),nci_dim,mt)
        !read(7) vector1(mtidx+1:mtidx+nci_dim)
      end do

      nda = nci_dim*mroot
      nd = (mroot-mtsta+1)*nci_dim
      mtidx = indx(mtsta)
      mid = indx(mtsta-mtsta0+1)
      vector1(mtidx+1:mtidx+nd) = vector2(mid+1:mid+nd)
      call write_ml(lucitv1,vector1,nda,1)
      do mt=1,mtsta-1
        vet = vcien(mt)
        mtidx = indx(mt)
        do l=1,nci_dim
          vector1(l+mtidx) = vet*vector1(l+mtidx)
        end do
      end do

      nda = mroot*nci_dim
      vector1(1:nda) = Zero
      do jiter=1,iiter
        if (jiter == 1) then
          irts = 1
        else
          irts = idxvec(jiter-1)+1
        end if
        irte = idxvec(jiter)
        nd = (irte-irts+1)*nci_dim
        call read_ml(lucitv2,vector2,nd,jiter)
        do mt=mtsta,mroot
          mtidx = indx(mt)
          do irot=irts,irte
            itidx = indx(irot-irts+1)
            vuim = vu(irot,mt)
            do l=1,nci_dim
              vector1(mtidx+l) = vector1(mtidx+l)+vuim*vector2(itidx+l)
            end do
          end do
        end do
      end do

      nda = mroot*nci_dim
      vector2(1:nda) = vector1(1:nda)
      call write_ml(lucitv2,vector2,nda,1)

      ! start new trial vector
      nda = nci_dim*mroot
      nd = nci_dim*(mroot-mtsta+1)
      mtidx = indx(mtsta)
      vector2(1:nda) = Zero
      vector2(1:nd) = vector1(mtidx+1:mtidx+nd)

      nd = (mroot-mtsta0+1)*nci_dim
      call read_ml(lucidia,vector1,nd,2)
      !rewind(nf22)
      !read(nf22) vector1(1:nd)
      do mt=mtsta,mroot
        mtidx = indx(mt-mtsta+1)
        mtid = indx(mt-mtsta0+1)
        do l=1,nci_dim
          vector1(l+mtidx) = vector1(mtid+l)
        end do
      end do

      do mt=mtsta,mroot
        mtidx = indx(mt-mtsta+1)
        venergy = vcien(mt)
        do l=1,nci_dim
          vector1(mtidx+l) = venergy*vector1(mtidx+l)-vector2(mtidx+l)
        end do
      end do

      !call read_ml(nf8,vector2,nci_dim,1)
      call read_ml(lucidia,vector2,nci_dim,1)
      do mt=mtsta,mroot
        mtidx = indx(mt-mtsta+1)
        do l=1,nci_dim
          depff = vector2(l)-vcien(mt)
          if (abs(depff) <= depc) depff = depc
          vector1(mtidx+l) = vector1(mtidx+l)/depff
        end do
      end do

      iiter = 1
      kval = mroot
      mcroot = mroot-mtsta+1
      call orthog(kval,iiter,mtsta,idxvec)

      idxvec(iiter) = kval

      mcroot = mroot-mtsta+1
      iiter = 2
      if (.not. log_muliter) then
        if (mth_eigen > 1) call orthogwconvec()
      end if
      nd = (mroot-mtsta+1)*nci_dim
      call write_ml(lucitv1,vector1,nd,iiter)
      idxvec(iiter) = kval
      mn = nTri_Elem(mroot)
      vp(1:mn) = Zero
      mn = 0
      do m=1,mroot
        mn = mn+m
        vp(mn) = vcien(m)
      end do
      irset = 1
    else

      !*****************************************************************
      ! compute revised new appoximate vector
      !
      !call read_ml(lucidia,vector2,nci_dim,1)
      !irset=1
      !do mt=mtsta,mroot
      !  mtidx = indx(mt-mtsta+1)
      !  !logic_tdav = .false.
      !  if (logic_tdav) then
      !    ! traditional davidson diagonalization method is used
      !    do l=1,nci_dim
      !      depff = vector2(l)-vcien(mt)
      !      !if (abs(depff) <= depc) depff = depc
      !      vector1(mtidx+l) = vector1(mtidx+l)/depff
      !    end do
      !  else
      !    ! generalized davidson diagonalization method is used
      !    call gdavdiag(mt,mtidx,vcien(mt))
      !  end if
      !end do

      mcroot = mroot-mtsta+1
      call orthog(kval,iiter,mtsta,idxvec)
      if (.not. log_muliter) then
        if (mth_eigen > 1) call orthogwconvec()
      end if
      idxvec(iiter) = kval
      nd = (mroot-mtsta+1)*nci_dim
      call write_ml(lucitv1,vector1,nd,iiter)
    end if

    sc1 = c_time()
    scvp = sc1-sc0

    nd = nci_dim*mroot
    vector2(1:nd) = Zero
    ! start h*c

    call read_ml(lucidia,vector2,nci_dim,1)
    do mt=mtsta+1,mroot
      mtidx = indx(mt-mtsta+1)
      do l=1,nci_dim
        vector2(mtidx+l) = vector2(l)
      end do
    end do

    do mt=mtsta,mroot
      mtidx = indx(mt-mtsta+1)
      do l=1,nci_dim
        ni = mtidx+l
        vector2(ni) = vector2(ni)*vector1(ni)
      end do
    end do

    call matrix_vector_multi_parallel_drt(sechc)
    nd = nci_dim*(mroot-mtsta+1)
    call write_ml(lucitv2,vector2,nd,iiter)

  end do
  if (.not. restart) exit
end do outer
call mma_deallocate(idxvec)
call mma_deallocate(difeci)
call mma_deallocate(valpha)
call mma_deallocate(vcien)
call mma_deallocate(vcienold)
call mma_deallocate(vresid)

890 format(/,1x,'number of initial trial vectors is',i3,/,1x,'total wall clock time=',f9.2,' seconds')
!900 format(/,1x,'no.',i3,1x,'iter',/)
901 format(2x,'NITER',1x,'NROOT',3x,'TOTAL ENERGY',4x,'ENERGY DIFF',4x,'VALPHA',6x,'VRESIDUE',1x,'T HC(s)',1x,'T KSPACE(s)')
902 format(2(2x,i3),2x,f16.9,1x,f12.9,1x,f12.8,1x,f12.8,1x,2(f8.2,1x))
!903 format(/,1x,'total wall time for h*c=',f8.2,1x,'seconds',/1x,'total wall time for k space calculation=',f8.2,1x,'seconds')
!910   format(/,1x,'number of converged roots is ',i4)
911 format(/,1x,'number of kspace exceeds maximum kspace dimension,',/,1x,'kspace is reset',/)
!...end of dav_diagonalize

end subroutine cidiagonalize
