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

subroutine espf_grad(natom,nGrdPt,nAtQM,Ext,Grid,B,DB,IsMM,DoTinker,iGrdTyp,DGrid)
! Gradient due to the external potential

use espf_global, only: MxExtPotComp, DoQCon, PhiAv, N_el, DoCEFld
use Data_Structures, only: Alloc4DArray_Type
use Index_Functions, only: nTri_Elem
use Basis_Info, only: nBas
use OneDat, only: sOpSiz
use Disp, only: lDisp
use NAC, only: isNAC
use Grd_interface, only: grd_kernel, grd_mem
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Angstrom, auTokcalmol
use Definitions, only: wp, iwp, u6
use BLAS_wrappers, only: dgemv_, ddot_

implicit none
integer(kind=iwp), intent(in) :: natom, nGrdPt, nAtQM, IsMM(natom), iGrdTyp
real(kind=wp), intent(in) :: Ext(MxExtPotComp,natom), Grid(3,nGrdPt), B(nGrdPt), DB(nGrdPt,3,nAtQM)
logical(kind=iwp), intent(in) :: DoTinker
type(Alloc4DArray_Type), intent(in) :: DGrid
integer(kind=iwp) :: iAddPot, iAt, iAtom, iBla, iComp, iCur, idum(1), iIrrep, iNumb, iOpt, iPL, iPnt, iQM, iRc, iStep, &
                     iSyLbl, ITkQMMM, iXYZ, jAtom, jPnt, jXYZ, nAtMM, ncmp, nData, nDiff, nGrad, nInts, nOrdOp, nSym, ntdg
real(kind=wp) :: FX(4), MTot = Zero, opnuc(1), wC, XCExt(3)
logical(kind=iwp) :: DiffOp, DoRys, Exists, isNAC_tmp, lMMGrd, lMMHess
character(len=180) :: Line
character(len=8) :: Label
character(len=80) :: LabelG
real(kind=wp), allocatable :: Coor(:,:), D1ao(:), D2(:), Fld(:,:), Grad(:,:), GrdI(:,:), HC(:), Mass(:), Mat(:,:), MMGrd(:,:,:), &
                              Sovl(:), Temp(:), TempS(:), XC(:)
integer(kind=iwp), allocatable :: lOper(:)
procedure(grd_kernel) :: OvrGrd
procedure(grd_mem) :: OvrMmG
integer(kind=iwp), external :: iPL_espf, IsFreeUnit, LHR
character(len=180), external :: Get_Ln

! Need to save isNAC here because IniSew (calling init_seward) resets isNAC .to False.
isNAC_tmp = isNAC
iPL = iPL_espf()
DoRys = .true.
nDiff = 3
call IniSew(DoRys,nDiff)

call mma_allocate(Grad,3,nAtom,Label='Grad')
nGrad = 3*nAtom
call Get_dArray_chk('GRAD',Grad,nGrad)
lMMHess = .false.
if (iPL >= 2) call PrGrad(' Molecular gradients, entering ESPF',Grad,lDisp(0))

! Recover MM gradient and hessian, if any, in QMMM file

call F_Inquire('QMMM',Exists)
nAtMM = 0
if ((Exists .and. DoTinker) .and. (.not. isNAC)) then
  call mma_allocate(MMGrd,3,natom,2,label='MMGrd')
  call Qpg_dArray('MM Grad',lMMGrd,nData)
  if (lMMGrd) then
    call Get_dArray('MM Grad',MMGrd,6*natom)
    MMGrd(:,:,1) = MMGrd(:,:,2)
    MMGrd(:,:,2) = Zero
  else
    MMGrd(:,:,:) = Zero
  end if
end if

if (Exists .and. DoTinker .and. (.not. isNAC)) then
  call mma_allocate(HC,nTri_Elem(3*natom),label='Hess')
  HC(:) = Zero
end if

if (Exists .and. DoTinker .and. (.not. isNAC)) then
  ITkQMMM = IsFreeUnit(15)
  call Molcas_Open(ITkQMMM,'QMMM')
  Line = ' '
  do while (index(Line,'TheEnd ') == 0)
    Line = Get_Ln(ITkQMMM)
    if (index(Line,'NMM') /= 0) then
      call Get_I1(2,nAtMM)
    else if (index(Line,'MMGradient') /= 0) then
      call Get_I1(2,iAtom)
      call Get_F(3,FX,3)
      MMGrd(:,iAtom,2) = FX(1:3)*Angstrom/auTokcalmol
      Grad(:,iAtom) = Grad(:,iAtom)+MMGrd(:,iAtom,2)
    else if (index(Line,'MMHDiag') /= 0) then
      lMMHess = .true.
      call Get_I1(2,iAtom)
      call Get_F(3,FX,3)
      do iXYZ=1,3
        HC(LHR(iXYZ,iAtom,iXYZ,iAtom)) = FX(iXYZ)*Angstrom**2/auTokcalmol
      end do
    else if (index(Line,'MMHOff') /= 0) then
      lMMHess = .true.
      call Get_I1(2,iAtom)
      call Get_I1(3,iXYZ)
      call Get_I1(4,iNumb)
      !write(u6,*) 'HOff read ',iAtom,iXYZ,iNumb
      iCur = 0
      jAtom = iAtom
      jXYZ = iXYZ
      do
        iStep = min(4,iNumb-iCur)
        Line = Get_Ln(ITkQMMM)
        call Get_F(1,FX,iStep)
        !write(u6,'(A,4f10.5)') 'HOff read ',(FX(j),j=1,iStep)
        do iBla=1,iStep
          jXYZ = jXYZ+1
          if (jXYZ == 4) then
            jXYZ = 1
            jAtom = jAtom+1
            if (jAtom > natom) call Abend()
          end if
          HC(LHR(iXYZ,iAtom,jXYZ,jAtom)) = FX(iBla)*Angstrom**2/auTokcalmol
        end do
        iCur = iCur+4
        if (iCur >= iNumb) exit
      end do
    end if
  end do
  close(ITkQMMM)
end if

if ((Exists .and. DoTinker) .and. (.not. isNAC)) then
  if (iPL >= 4) then
    call RecPrt('Old MM Grad:',' ',MMGrd(:,:,1),3,natom)
    call RecPrt('New MM Grad:',' ',MMGrd(:,:,2),3,natom)
  end if
  if (nAtMM > 0) call Put_dArray('MM Grad',MMGrd,6*natom)
  call mma_deallocate(MMGrd)
end if

if (Exists .and. DoTinker .and. (.not. isNAC)) then
  if (lMMHess .and. iPL >= 4) call TriPrt(' In ESPF_grad: MM Hessian','(12f12.7)',HC,3*natom)
  if (lMMHess) call Put_dArray('MMHessian',HC,nTri_Elem(3*natom))
  call mma_deallocate(HC)
end if

if ((Exists .and. DoTinker) .and. (.not. isNAC)) then
  call Put_iScalar('No of Internal coordinates',3*natom)
  if (iPL >= 2) call PrGrad(' Molecular gradients, after MM',Grad,lDisp(0))
end if

! For a constant electric field the external potential is referenced to the
! center of mass (see espf_cefld), which moves together with the nuclei, so that
! dExt(1,A)/dq_(l,C) = Ext(l+1,A)*(delta_AC - m_C/M)

if (DoCEFld) then
  call mma_allocate(Mass,nAtom,label='ESPFMass')
  call Get_Mass(Mass,nAtom)
  MTot = sum(Mass(:))
end if

! External field acting on nuclear charges

if (isNac) then
  write(u6,*) 'ESPF: Skipping nuclear-external field contribution'
else
  call mma_allocate(XC,nAtom,label='XCharge')
  call Get_dArray('Effective nuclear Charge',XC,nAtom)
  XCExt(:) = Zero
  do jAtom=1,nAtom
    XCExt(:) = XCExt(:)+XC(jAtom)*Ext(2:4,jAtom)
  end do
  do iAt=1,nAtom
    Grad(:,iAt) = Grad(:,iAt)+XC(iAt)*Ext(2:4,iAt)
    if (DoCEFld) Grad(:,iAt) = Grad(:,iAt)-Mass(iAt)/MTot*XCExt(:)
  end do
  call mma_deallocate(XC)
  if (iPL >= 2) call PrGrad(' Molecular gradients, after nuclear-external field',Grad,lDisp(0))
end if

! Here I need the integral derivatives, weighted by B and contracted
! with the density matrix: B * Sum_mu,nu P_mu,nu*d/dq(<mu|1/R_grid|nu>)
!
! Basically, it should work like the following lines ... but it can't.
!
!  opnuc = Zero
!  ncmp = 3
!  iAddPot = -1
!  call mma_allocate(D1,nGrdPt,3*natom,label='D1')
!  call DrvPot(Grid,opnuc,ncmp,D1,nGrdPt,iAddPot)
!  call mma_deallocate(D1)
!
! Now I try another thing, following the way derivatives with respect to point
! charges are computed in alaska. I just copied 2 files from alaska: drvh1 and
! xfdgrd then renamed them drvespf and bdvgrd.

call mma_allocate(Temp,3*natom,label='Temp')
call mma_allocate(GrdI,4,nGrdPt,label='GridInfo')
call Prepare(nGrdPt,Grid,B,GrdI)
call Drvespf(Grad,Temp,3*natom,GrdI)
call mma_deallocate(GrdI)
if (iPL >= 2) call PrGrad(' Molecular gradients, after ESPF P*B*dV contribution',Grad,lDisp(0))
call mma_deallocate(Temp)

! Here I need the integrals contracted with the density matrix and weighted
! by the derivatives of B: dB/dq * Sum_mu,nu P_mu,nu*(<mu|1/R_grid|nu>)

opnuc = Zero
ncmp = 1
! iAddPot = -1: use the variational density (D1aoVar) like the rest of the
! one-electron gradient in alaska; -2 would use the plain state-specific D1ao
iAddPot = -1
call mma_allocate(D2,nGrdPt,label='D2')
call DrvPot(Grid,opnuc,ncmp,D2,nGrdPt,iAddPot,0)
if (iPL >= 4) then
  write(u6,'(/,A,/)') ' PV = '
  do iPnt=1,nGrdPt
    write(u6,*) D2(iPnt)
  end do
end if
iQM = 0
do iAt=1,natom
  if (IsMM(iAt) == 1) cycle
  iQM = iQM+1
  do jPnt=1,NGrdPt
    Grad(:,iAt) = Grad(:,iAt)+DB(jPnt,:,iQM)*D2(jPnt)
  end do
end do
call mma_deallocate(D2)

! Contribution of the grid derivatives (LEBEDEV grid): the grid points move
! together with the QM nuclei, so that
! dE/dq += Sum_p B_p * (dV_p/dr_p) . (dr_p/dq)
! where dV_p/dr_p is the electric field on grid point p due to the electron
! density (nOrdOp = 1) and dr_p/dq = DGrid

if ((iGrdTyp == 3) .and. allocated(DGrid%A)) then
  ncmp = 3
  nOrdOp = 1
  iAddPot = -1
  call mma_allocate(Fld,ncmp,nGrdPt,label='ESPF_Fld')
  call DrvPot(Grid,opnuc,ncmp,Fld,nGrdPt,iAddPot,nOrdOp)
  call mma_allocate(Mat,3,3,label='ESPF_Mat')
  iQM = 0
  do iAt=1,natom
    if (IsMM(iAt) == 1) cycle
    iQM = iQM+1
    do jPnt=1,NGrdPt
      ! copy to a contiguous array: passing a non-contiguous array section to
      ! dgemv_ makes the compiler create a temporary (flagged by verify)
      Mat(:,:) = DGrid%A(jPnt,iQM,:,:)
      call dgemv_('T',3,3,-B(jPnt),Mat,3,Fld(:,jPnt),1,One,Grad(:,iAt),1)
    end do
  end do
  call mma_deallocate(Mat)
  call mma_deallocate(Fld)
  if (iPL >= 2) call PrGrad(' Molecular gradients, after ESPF grid-point derivatives',Grad,lDisp(0))
end if

! Total charge enforcement (QCON): derivative of the -PhiAv*S term present
! in the ESPF one-electron operator (eq. 28, 33 and 34 of Huix-Rotllant &
! Ferre, JCTC 17, 538 (2021)):
!   d/dq[-PhiAv*Tr(P S)] = -PhiAv*Tr(P dS/dq) - (dPhiAv/dq)*N_el
!                          - PhiAv*Tr(dP/dq S)
! with dPhiAv/dq_(l,C) = Ext(l+1,C)*(1/N_QM - m_C/M) (constant field
! referenced to the center of mass) and N_el = Tr(P S).  The wavefunction
! response -PhiAv*Tr(dP/dq S) is already contained in the variational
! density D1aoVar (the wave function is optimized with the ESPF-modified
! one-electron operator, which contains -PhiAv*S), so only the explicit
! terms -PhiAv*Tr(P dS/dq) (eq. 34 contains -PhiAv*S^x_C) and
! -(dPhiAv/dq)*N_el are added here.

if (DoQCon) then
  call Get_iScalar('nSym',nSym)
  call Get_iArray('nBas',nBas,nSym)
  ntdg = 0
  do iIrrep=0,nSym-1
    ntdg = ntdg+nTri_Elem(nBas(iIrrep))
  end do
  call mma_allocate(D1ao,ntdg,label='D1ao')
  call Get_D1ao_Var(D1ao,ntdg)

  ! N_el = Tr(P S), reading the AO overlap matrix from ONEINT

  Label = 'Mltpl  0'
  iComp = 1
  iSyLbl = 1
  iRc = -1
  iOpt = ibset(0,sOpSiz)
  call iRdOne(iRc,iOpt,Label,iComp,idum,iSyLbl)
  nInts = idum(1)
  if (iRc /= 0) then
    write(u6,'(A)') ' ESPF: Error reading ONEINT'
    write(u6,'(A,A8)') ' Label = ',Label
    call Abend()
  end if
  if (nInts /= ntdg) then
    write(u6,'(A,2I6)') ' ESPF: nInts /= ntdg',nInts,ntdg
    call Abend()
  end if
  call mma_allocate(Sovl,ntdg+4,label='Sovl')
  iOpt = 0
  call RdOne(iRc,iOpt,Label,iComp,Sovl,iSyLbl)
  N_el = ddot_(ntdg,D1ao,1,Sovl,1)
  call mma_deallocate(Sovl)

  ! Explicit -PhiAv*Tr(P dS/dq) term: overlap-derivative integrals contracted
  ! with the variational density (same pattern as the renormalization term in
  ! alaska/drvh1, but contracted with D1aoVar instead of the Fock matrix)

  ncmp = 1
  nOrdOp = 0
  call mma_allocate(Coor,3,ncmp,label='Coor')
  Coor(:,:) = Zero
  call mma_allocate(lOper,ncmp,label='lOper')
  lOper(:) = 1
  call mma_allocate(TempS,nGrad,label='TempS')
  DiffOp = .false.
  LabelG = ' ESPF QCON: Tr(P dS/dq)'
  call OneEl_g(OvrGrd,OvrMmG,TempS,nGrad,DiffOp,Coor,D1ao,ntdg,lOper,ncmp,nOrdOp,LabelG)

  ! Explicit -(dPhiAv/dq)*N_el term together with -PhiAv*Tr(P dS/dq)

  do iAt=1,natom
    if (IsMM(iAt) == 1) cycle
    wC = Zero
    if (DoCEFld) wC = Mass(iAt)/MTot
    do iXYZ=1,3
      Grad(iXYZ,iAt) = Grad(iXYZ,iAt)-PhiAv*TempS(3*(iAt-1)+iXYZ)-Ext(iXYZ+1,iAt)*(One/real(nAtQM,kind=wp)-wC)*N_el
    end do
  end do
  call mma_deallocate(TempS)
  call mma_deallocate(lOper)
  call mma_deallocate(Coor)
  call mma_deallocate(D1ao)
  if (iPL >= 2) call PrGrad(' Molecular gradients, after ESPF charge-conservation PhiAv and overlap derivatives',Grad,lDisp(0))
end if

if (DoCEFld) call mma_deallocate(Mass)

! Apply Morokuma's scheme if needed

if (Exists .and. DoTinker) call LA_Morok(natom,Grad,1)

! Finally

call Put_dArray('GRAD',Grad,3*natom)
if (iPL >= 2) call PrGrad(' Molecular gradients, after ESPF',Grad,lDisp(0))
call Add_Info('Grad',Grad,3*natom,6)
call mma_deallocate(Grad)
isNAC = isNAC_tmp

return

end subroutine espf_grad
