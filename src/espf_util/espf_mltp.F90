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

subroutine espf_mltp(natom,MltOrd,nMult,nGrdPt,TTT,Mltp,Grid,IsMM,Ext,iPL,Cord,UseD1aoVar)
! Compute the expected values of the ESPF operators
! i.e. charges or charges+dipoles
! UseD1aoVar=.true.: contract with the generalized/variational AO density
! (D1aoVar, falling back to D1ao) instead of the state-specific D1ao

use espf_global, only: MxExtPotComp, DoQCon, N_el, dQ
use Molcas, only: LenIn
use Index_Functions, only: nTri_Elem
use Basis_Info, only: nBas
use OneDat, only: sOpSiz
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, Debye
use Definitions, only: wp, iwp, u6
use BLAS_wrappers, only: ddot_

implicit none
integer(kind=iwp), intent(in) :: natom, MltOrd, nMult, nGrdPt, IsMM(natom), iPL
logical(kind=iwp), intent(in) :: UseD1aoVar
real(kind=wp), intent(in) :: TTT(nGrdPt,nMult), Grid(3,nGrdPt), Ext(MxExtPotComp,natom), Cord(3,natom)
real(kind=wp), intent(out) :: Mltp(nMult)
integer(kind=iwp) :: iAddPot, iAtom, iComp, idum(1), iIrrep, iMult, iOpt, iRc, iSyLbl, jMlt, kOrd, kPnt, nAtQM, ncmp, &
                     nInts, nSym, ntdg
logical(kind=iwp) :: UseVar
real(kind=wp) :: CoM(3), molecular_dipole(3), opnuc(1), SumOfChg, TotElecInt, Ztot
character(len=8) :: Label
real(kind=wp), allocatable :: Charge(:), D1ao(:), D2(:), EI(:), Sovl(:)
character(len=LenIn), allocatable :: CName(:)
character(len=*), parameter :: Axis(3) = [' x ',' y ',' z ']

if (iPL >= 5) then
  write(u6,*) ' In espf_mltp:',MltOrd,nMult,nGrdPt
  call RecPrt('TTT',' ',TTT,nGrdPt,nMult)
end if
call mma_allocate(Charge,natom,label='Charge')
call Get_Nuc_Charge_All(Charge,natom)
iMult = 1
do iAtom=1,natom
  if (IsMM(iAtom) == 0) then
    Mltp(iMult) = Charge(iAtom)
    if (MltOrd /= 1) Mltp(iMult+1:iMult+MltOrd-1) = Zero
    iMult = iMult+MltOrd
  end if
end do
call mma_deallocate(Charge)
opnuc(1) = Zero
molecular_dipole(:) = Zero
ncmp = 1
UseVar = UseD1aoVar
! iAddPot = -1: contract with D1aoVar (Get_D1ao_Var falls back to D1ao if
! undefined); iAddPot = -2: state-specific D1ao
iAddPot = -2
if (UseVar) iAddPot = -1
call mma_allocate(D2,nGrdPt,label='dESPF2')
call DrvPot(Grid,opnuc,ncmp,D2,nGrdPt,iAddPot,0)
if (iPL >= 5) call RecPrt('PV',' ',D2,nGrdPt,1)
do jMlt=1,nMult
  do kPnt=1,nGrdPt
    Mltp(jMlt) = Mltp(jMlt)+D2(kPnt)*TTT(kPnt,jMlt)
  end do
end do
call mma_deallocate(D2)

! Total charge enforcement (eq. 24 of Huix-Rotllant & Ferre, JCTC 17, 538
! (2021)): the spurious charge is shared equally between all the QM atoms,
! q'_A = q_A - (sum_B q_B - (Z_tot - N_el))/N_QM, so that the total ESPF
! charge is exactly Z_tot - N_el

if (DoQCon) then
  call mma_allocate(Charge,natom,label='Charge')
  call Get_Nuc_Charge_All(Charge,natom)
  nAtQM = 0
  SumOfChg = Zero
  Ztot = Zero
  iMult = 1
  do iAtom=1,natom
    if (IsMM(iAtom) == 0) then
      nAtQM = nAtQM+1
      SumOfChg = SumOfChg+Mltp(iMult)
      Ztot = Ztot+Charge(iAtom)
      iMult = iMult+MltOrd
    end if
  end do
  call mma_deallocate(Charge)

  ! N_el = Tr(P S), reading the AO density and overlap matrix

  call Get_iScalar('nSym',nSym)
  call Get_iArray('nBas',nBas,nSym)
  ntdg = 0
  do iIrrep=0,nSym-1
    ntdg = ntdg+nTri_Elem(nBas(iIrrep))
  end do
  call mma_allocate(D1ao,ntdg,label='D1ao')
  if (UseVar) then
    call Get_D1ao_Var(D1ao,ntdg)
  else
    call Get_dArray_chk('D1ao',D1ao,ntdg)
  end if
  Label = 'Mltpl  0'
  iComp = 1
  iSyLbl = 1
  iRc = -1
  iOpt = ibset(0,sOpSiz)
  call iRdOne(iRc,iOpt,Label,iComp,idum,iSyLbl)
  nInts = idum(1)
  if ((iRc /= 0) .or. (nInts /= ntdg)) then
    write(u6,'(A,A8,2I6)') ' ESPF: Error reading ONEINT; Label, nInts, ntdg = ',Label,nInts,ntdg
    call Abend()
  end if
  call mma_allocate(Sovl,ntdg+4,label='Sovl')
  iOpt = 0
  call RdOne(iRc,iOpt,Label,iComp,Sovl,iSyLbl)
  N_el = ddot_(ntdg,D1ao,1,Sovl,1)
  call mma_deallocate(Sovl)
  call mma_deallocate(D1ao)

  dQ = (SumOfChg-(Ztot-N_el))/real(nAtQM,kind=wp)
  iMult = 1
  do iAtom=1,natom
    if (IsMM(iAtom) == 0) then
      Mltp(iMult) = Mltp(iMult)-dQ
      iMult = iMult+MltOrd
    end if
  end do
  if (iPL >= 2) write(u6,'(A,F14.8,A,F14.8)') ' Charge conservation (QCON): charge correction per QM atom = ',dQ, &
                                              ', new total ESPF charge = ',SumOfChg-real(nAtQM,kind=wp)*dQ
end if

if (iPL >= 3) then
  write(u6,'(/,A,/)') '      Expectation values of the ESPF operators:'
  call mma_allocate(EI,natom,label='ElecInt')
  call mma_allocate(CName,natom,label='CName')
  call Get_CArray('Unique Atom Names',CName,LenIn*natom)
  SumOfChg = Zero
  jMlt = 1
  TotElecInt = Zero
  call Get_dArray('Center of Mass',CoM,3)
  do iAtom=1,natom
    EI(iAtom) = Zero
    if (IsMM(iAtom) == 1) cycle
    do kOrd=0,MltOrd-1
      if (kOrd == 0) then
        write(u6,1000) CName(iAtom),Mltp(jMlt)
        SumOfChg = SumOfChg+Mltp(jMlt)
        molecular_dipole(:) = molecular_dipole(:)+Mltp(jMlt)*(Cord(:,iAtom)-CoM(:))
      else
        write(u6,1001) Axis(kOrd),Mltp(jMlt+kOrd)
        molecular_dipole(kOrd) = molecular_dipole(kOrd)+Mltp(jMlt+kOrd)
      end if
      EI(iAtom) = EI(iAtom)+Mltp(jMlt+kOrd)*Ext(kOrd+1,iAtom)
    end do
    jMlt = jMlt+MltOrd
    TotElecInt = TotElecInt+EI(iAtom)
  end do
  write(u6,1002) SumOfChg
  write(u6,1005) molecular_dipole(:)*Debye,sqrt(sum(molecular_dipole(:)**2))*Debye
  write(u6,1003) TotElecInt
  do iAtom=1,natom
    if (IsMM(iAtom) == 0) write(u6,1004) CName(iAtom),EI(iAtom)
  end do
  call mma_deallocate(EI)
  call mma_deallocate(CName)
end if

1000 format('        Charge on ',A,'      = ',F10.4)
1001 format('        + Dipole component ',A3,'= ',F10.4)
1002 format(/,'      Total ESPF charge     = ',F10.4)
1003 format(/,'      Total ESPF QM/MM interaction energy = ',F10.6,/)
1004 format('        ',A,' individual contribution =',F10.6)
1005 format(/,'      Total ESPF dipole moment (debye):'/, &
            4X,'           X=',ES12.4,'           Y=',ES12.4,'           Z=',ES12.4,'           Total=',ES12.4)

end subroutine espf_mltp
