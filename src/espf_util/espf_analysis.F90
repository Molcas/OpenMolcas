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

subroutine espf_analysis(lSave,UseD1aoVar)

use espf_global, only: MxExtPotComp, nLebPt, MltOrd, nMult, iGrdTyp, iRMax, DeltaR, nGrdPt, nAtMM, nAtQM, DoTinker, lMorok, &
                       DoCEFld, DoQCon, lESPFDataRead, LebW, LebDW
use Index_Functions, only: nTri_Elem1
use Data_Structures, only: Alloc2DArray_Type, Alloc4DArray_Type
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
logical(kind=iwp), intent(in) :: lSave, UseD1aoVar
integer(kind=iwp) :: iAt, ibla, ii, iPL, IPotFl, jAt, MltOrdRaw, nChg, natom
logical(kind=iwp) :: Exists, UseVar
character(len=180) :: ESPFLine
character(len=10) :: ESPFKey
type(Alloc2DArray_Type) :: Grid
type(Alloc4DArray_Type) :: DGrid
integer(kind=iwp), allocatable :: IsMM(:)
real(kind=wp), allocatable :: B(:), Cord(:,:), Ext(:,:), Mltp(:), T(:,:), TT(:,:), TTT(:,:)
integer(kind=iwp), external :: iPL_espf, IsFreeUnit
character(len=180), external :: Get_Ln

iPL = iPL_espf()

! UseD1aoVar=.true.: take the AO density from D1aoVar (generalized/variational
! density, e.g. the MP2 density in mbpt2) instead of the state-specific D1ao
UseVar = UseD1aoVar

if (iPL >= 2) then
  write(u6,*)
  call CollapseOutput(1,'   ESPF analysis')
  write(u6,'(3X,A)') '   -------------'
end if

! Recover some ESPF data. The run settings are read from ESPF.DATA only
! once per process and then cached in the espf_global module variables
! (lESPFDataRead)

call F_Inquire('ESPF.DATA',Exists)
if (Exists) then
  IPotFl = IsFreeUnit(1)
  call Molcas_Open(IPotFl,'ESPF.DATA')
  do
    ESPFLine = Get_Ln(IPotFl)
    ESPFKey = ESPFLine(1:10)
    if (ESPFKey == 'MLTORD') then
      if (.not. lESPFDataRead) then
        call Get_I1(2,MltOrdRaw)
        ibla = 0
        do ii=0,MltOrdRaw
          ibla = ibla+nTri_Elem1(ii)
        end do
        MltOrd = ibla
      end if
    else if (ESPFKey == 'IRMAX') then
      if (.not. lESPFDataRead) call Get_I1(2,iRMax)
    else if (ESPFKey == 'DELTAR') then
      if (.not. lESPFDataRead) call Get_F1(2,DeltaR)
    else if (ESPFKey == 'GRIDTYPE') then
      if (.not. lESPFDataRead) call Get_I1(2,iGrdTyp)
    else if (ESPFKey == 'LEBORD') then
      if (.not. lESPFDataRead) call Get_I1(2,nLebPt)
    else if (ESPFKey == 'GRID') then
      if (.not. lESPFDataRead) call Get_I1(2,nGrdPt)
    else if (ESPFKey == 'TINKER') then
      if (.not. lESPFDataRead) DoTinker = .true.
    else if (ESPFKey == 'LA_MOROK') then
      if (.not. lESPFDataRead) lMorok = .true.
    else if (ESPFKey == 'CEFLD') then
      if (.not. lESPFDataRead) DoCEFld = .true.
    else if (ESPFKey == 'QCON') then
      if (.not. lESPFDataRead) DoQCon = .true.
    else if (ESPFKey == 'NOQCON') then
      if (.not. lESPFDataRead) DoQCon = .false.
    else if (ESPFKey == 'ENDOFESPF') then
      exit
    end if
  end do
  close(IPotFl)
  lESPFDataRead = .true.
else
  write(u6,*) 'No ESPF.DATA file. Abort'
  call Quit_OnUserError()
end if

call Get_iScalar('Unique atoms',natom)
call mma_allocate(Cord,3,natom,label='AtomCoord')
call Get_dArray('Unique Coordinates',Cord,3*natom)
call mma_allocate(IsMM,natom,label='IsMM for atoms')
call mma_allocate(Ext,MxExtPotComp,natom,label='ExtPot')
Ext(:,:) = Zero
call MMCount(natom,nAtMM,IsMM)
nAtQM = natom-nAtMM
nMult = MltOrd*nAtQM

! Read the ESPF potential (and derivatives) from PotFile

IPotFl = IsFreeUnit(33)
IPotFl = IsFreeUnit(IPotFl)
call Molcas_Open(IPotFl,'ESPF.EXTPOT')
ESPFLine = Get_Ln(IPotFl)
call Get_I1(1,nChg)
if (nChg /= 0) then
  write(u6,*) 'ESPF: nChg /= 0 in espf_analysis'
  call Abend()
end if
do iAt=1,natom
  ESPFLine = Get_Ln(IPotFl)
  call Get_I1(1,jAt)
  call Get_F(2,Ext(:,jAt),MxExtPotComp)
end do
close(IPotFl)

! Compute the grid around the molecule

!nGrdPt = 0
call MkGrid(natom,Cord,Grid,nGrdPt,iRMax,DeltaR,.false.,IsMM,iGrdTyp,DGrid,nAtQM)

! Compute the cartesian tensor T, TtT^-1, [TtT^-1]Tt
! and B=ExtPot[TtT^-1]Tt
! Tt means the transpose of T

call mma_allocate(T,nMult,nGrdPt,label='CartTensor')
call mma_allocate(TT,nMult,nMult,label='TT')
call mma_allocate(TTT,nGrdPt,nMult,label='TTT')
call mma_allocate(B,nGrdPt,label='ExtPot*TTT')
call InitB(nMult,natom,nAtQM,nGrdPt,Cord,Grid%A,T,TT,TTT,Ext,B,IsMM)

! Now the analysis

call mma_allocate(Mltp,nMult,label='ESPFMltp')
call espf_mltp(natom,MltOrd,nMult,nGrdPt,TTT,Mltp,Grid%A,IsMM,Ext,iPL+1,Cord,UseVar)
call Add_Info('ESPF multipoles',Mltp,nMult,6)

! Save some data

if (lSave) call espf_write(Mltp,nMult,IsMM,natom)

! The end

if (iPL >= 2) then
  call CollapseOutput(0,'   ESPF analysis')
  write(u6,*)
end if
call mma_deallocate(T)
call mma_deallocate(TT)
call mma_deallocate(TTT)
call mma_deallocate(B)
call mma_deallocate(Cord)
call mma_deallocate(IsMM)
call mma_deallocate(Ext)
call mma_deallocate(Mltp)
call mma_deallocate(Grid%A)
call mma_deallocate(DGrid%A,safe='*')
if (allocated(LebW)) call mma_deallocate(LebW)
if (allocated(LebDW)) call mma_deallocate(LebDW)

! Note: no ClsSew here. espf_analysis is called once per CI root (rasscf/outctl,
! caspt2/prpctl) or from scf/prfin, i.e. possibly several times per process, and
! the module drivers (rasscf, scf, caspt2) call ClsSew themselves at the end of
! the module. Calling ClsSew here would free the SEWARD globals (Basis_Info,
! runfile) while the module is still running, crashing on the next root.

return

end subroutine espf_analysis
