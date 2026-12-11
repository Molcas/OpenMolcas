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

subroutine cipro()

use Index_Functions, only: nTri_Elem
use gugaci_global, only: denm1, LuCiDen, LuCiMO, max_root, mroot, ng_sm, nlsm_all, nlsm_bas, pror
use OneDat, only: sNoNuc, sNoOri, sOpSiz, sRdFst
use Molcas, only: MxSym
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp) :: i, icall, icomp, idisk, idummy(1), idx_idisk0(64), iend, im, iopt, ipc, iprop, irec, iroot, irtc, ista, &
                     isymlb, nc, nc0, nc1, nc2, nlsm_del(mxSym), nmo, npro, nsiz
character(len=8) :: label
integer(kind=iwp), allocatable :: idx_idisk1(:), ipcom(:)
real(kind=wp), allocatable :: cmo(:), cno(:), denao(:), occ(:), omat(:), pgauge(:,:), pnuc(:), vprop(:,:,:)
character(len=8), allocatable :: pname(:), ptyp(:)
character, allocatable :: bsbl(:)
integer(kind=iwp), parameter :: maxmolcasorb = 5000, maxpro = 50

! mrci nature orbital
idisk = 0
call idafile(lucimo,2,idx_idisk0,64,idisk)
!write(u6,*) 'read head'
idisk = idx_idisk0(2)
nc = 2*4*maxmolcasorb
call mma_allocate(bsbl,nc,label='bsbl')
call cdafile(lucimo,2,bsbl,nc,idisk)

!open(100,file='dat1')
nc0 = 0
nc1 = 0
nc2 = 0
nmo = 0
do im=1,ng_sm
  nc0 = nc0+nlsm_bas(im)**2
  nc1 = nc1+nTri_Elem(nlsm_all(im))
  nc2 = nc2+nTri_Elem(nlsm_bas(im))
  nmo = nmo+nlsm_bas(im)
end do
! read property labels
iopt = ibset(0,sRdFst)
npro = 0
call mma_allocate(ipcom,maxpro,label='ipcom')
call mma_allocate(pname,maxpro,label='pname')
call mma_allocate(ptyp,maxpro,label='ptyp')
do i=1,100
  label = 'undef'
  call irdone(irec,ibset(iopt,sOpSiz),label,ipc,idummy,isymlb)
  if (irec /= 0) exit
  iopt = 16
  if (mod(isymlb,2) == 0) cycle
  npro = npro+1
  pname(npro) = label
  ipcom(npro) = ipc
  ptyp(npro) = 'HERM'
  if (label == 'VELOCITY') ptyp(npro) = 'ANTI'
  if (label == 'ANGMOM') ptyp(npro) = 'ANTI'
  if (label(1:5) == 'MLTPV') ptyp(npro) = 'ANTI'
  if (npro >= maxpro) exit
end do

!write(u6,'(10(1X,a8))') pname(1:npro)
!write(u6,*) ipcom(1:npro)
!write(u6,*) ptyp(1:npro)

call mma_allocate(omat,nc2,label='omat')
call mma_allocate(denao,nc0,label='denao')
call mma_allocate(vprop,mroot,mroot,npro,label='vprop')
!call mma_allocate(denao,nmo,nmo,label='denao')
call mma_allocate(cmo,nc0,label='cmo')
call mma_allocate(cno,nc0,label='cno')
call mma_allocate(occ,nmo,label='occ')
idisk = idx_idisk0(3)
call ddafile(lucimo,2,cmo,nc0,idisk)
! read overlap matrix
iopt = ibset(ibset(0,sNoOri),sNoNuc)
label = 'MLTPL  0'
icomp = 1
call rdone(irec,iopt,label,icomp,omat,idummy(1))
idisk = 0
call mma_allocate(idx_idisk1,max_root+1,label='idx_idisk1')
call idafile(luciden,2,idx_idisk1,max_root+1,idisk)

icall = 0
nlsm_del(:) = 0
call mma_allocate(pgauge,3,maxpro,label='pgauge')
call mma_allocate(pnuc,maxpro,label='pnuc')
do iroot=1,mroot
  ! read density matrix
  idisk = idx_idisk1(iroot)
  call ddafile(luciden,2,denm1,nc1,idisk)
  call natureorb(nlsm_bas,nlsm_all,nlsm_del,ng_sm,denm1,nc1,cmo,nc0,bsbl,nc,cno,occ,nmo,pror)

  ! mulliken population
  call xflush(u6)
  write(u6,'(a,i2)') ' mulliken charges for state nr ',iroot
  !call charge(nsym,nbas,name,cno,occ,smat,2,.true.,.true.)
  call charge(ng_sm,nlsm_bas,bsbl,cno,occ,omat,2,.true.,.false.)
  write(u6,*) ' ',repeat('*',70)
  call xflush(u6)
  ! transform mo density matrix to ao basis
  !write(u6,'(10i8)') nc0,nmo,nlsm_bas
  call transden(ng_sm,nlsm_bas,denao,cno,nc0,occ,nmo)

  ! calculated properties
  call calprop(ng_sm,nlsm_bas,mroot,iroot,iroot,nc2,npro,pname,ipcom,ptyp,denao,nc0,vprop,pgauge,pnuc,icall)
  ! print property
end do
call mma_deallocate(idx_idisk1)
call mma_deallocate(bsbl)
call mma_deallocate(cmo)
call mma_deallocate(cno)
call mma_deallocate(occ)
!close(100)

! this code copy from molcas
if (npro > 0) then
  ! write expectation values:
  write(u6,*)
  write(u6,*) ' expectation values of various operators:'
  write(u6,*) '(note: electronic multipoles include a negative sign.)'
  do iprop=1,npro
    if (ptyp(iprop) == 'ANTI') cycle
    do ista=1,mroot,4
      iend = min(ista+3,mroot)
      write(u6,*)
      write(u6,'(1x,a,a8,a,i4)') '   property: ',pname(iprop),'   component:',ipcom(iprop)
      write(u6,'(1x,a,3f16.8)') '    gauge origin:',(pgauge(i,iprop),i=1,3)
      write(u6,'(1x,a,i8,3i16)') '            root:',(i,i=ista,iend)
      write(u6,'(1x,a,4f16.8)') '      electronic:',(vprop(i,i,iprop),i=ista,iend)
      write(u6,'(1x,a,4f16.8)') '         nuclear:',(pnuc(iprop),i=ista,iend)
      write(u6,'(1x,a,4f16.8)') '           total:',(pnuc(iprop)+vprop(i,i,iprop),i=ista,iend)
    end do
  end do
  write(u6,*)
end if
call mma_deallocate(pgauge)
call mma_deallocate(pnuc)

iopt = ibset(0,sRdFst)
npro = 0
do i=1,100
  label = 'undef'
  call irdone(irec,ibset(iopt,sOpSiz),label,ipc,idummy,isymlb)
  if (irec /= 0) exit
  iopt = 16
  !if (mod(isymlb,2) == 0) cycle
  npro = npro+1
  pname(npro) = label
  ipcom(npro) = ipc
  ptyp(npro) = 'HERM'
  if (label == 'VELOCITY') ptyp(npro) = 'ANTI'
  if (label == 'ANGMOM') ptyp(npro) = 'ANTI'
  if (label(1:5) == 'MLTPV') ptyp(npro) = 'ANTI'
  if (npro >= maxpro) exit
end do

!write(u6,'(10(1x,a8))') pname(1:npro)
!write(u6,'(10i4)') ipcom(1:npro)
!write(u6,'(10(1x,a8))') ptyp(1:npro)

iopt = 0
nsiz = 0
call Molcas_BinaryOpen_Vanilla(110,'soint.dat')
do i=1,npro
  if (pname(i)(1:4) /= 'AMFI') cycle
  omat(:) = Zero
  call irdone(irtc,ibset(iopt,sOpSiz),pname(i),ipcom(i),idummy,isymlb)
  if (irtc == 0) nsiz = idummy(1)
  call rdone(irtc,iopt,pname(i),ipcom(i),omat,isymlb)
  if (nsiz > nc2) then
    write(u6,*) 'in subroutine cipro, read so int error'
    call abend()
  end if
  write(u6,'(a8,1x,2i4)') 'nsiz=',i,nsiz
  write(u6,'(5(1x,f12.8))') omat(1:nsiz)
  write(110) nsiz
  write(110) omat(1:nsiz)
end do
close(110)
call mma_deallocate(ipcom)
call mma_deallocate(pname)
call mma_deallocate(ptyp)
call mma_deallocate(omat)
call mma_deallocate(denao)
call mma_deallocate(vprop)

end subroutine cipro
