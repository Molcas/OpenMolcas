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
! Copyright (C) 1993, Markus P. Fuelscher                              *
!***********************************************************************

subroutine InpPri(lOPTO)
!***********************************************************************
!                                                                      *
!     Echo input                                                       *
!                                                                      *
!----------------------------------------------------------------------*
!                                                                      *
!     written by:                                                      *
!     M.P. Fuelscher                                                   *
!     University of Lund, Sweden, 1993                                 *
!                                                                      *
!----------------------------------------------------------------------*
!                                                                      *
!     history: none                                                    *
!                                                                      *
!***********************************************************************

use OneDat, only: sNoOri
use fcidump, only: DumpOnly
use CI_Lib_Core, only: CI_Lucia_Active
use Fock_util_global, only: DoLocK
use Functionals, only: Init_Funcs, Print_Info
use KSDFT_Info, only: CoefR, CoefX
use rctfld_module, only: lRF
use CI_Input, only: HEXS_DEXS_Inp, iDoGAS, IGSOCCX, ISPIN, NACTEL, NELEC3, NGAS, NGSSH, NHOLE1, NRS1, NRS2, NRS3, STSYM
use rasscf_global, only: cCI, Header, iCI, ICICH, ICIRST, iPCMRoot, iRLXRoot, iRoot, iSupSM, ITMAX, ixSym, KSDFT, l_casdft, &
                         lRoots, lSquare, LvShft, MAXIT, n_Det, NAC, NFR, NIN, NONEQ, NQUNE, NROOTS, NSEC, NSEL, nTit, RFPert, &
                         ThrE, ThrSX, ThrTE, Title, Tot_Charge, Tot_El_Charge, Tot_Nuc_Charge, Weight
use RAS_Solver, only: Solver_Has_CI_Vectors, Solver_Label, Solver_Print_Settings
use PrintLevel, only: SILENT, USUAL
use input_ras, only: Key
use output_ras, only: IPRLOC
use Orbital_Spaces, only: NASH, NBAS, NDEL, NFRO, NISH, NSSH, NSYM, NTOT1
use MCSCF_Optimizer, only: Optimizer_Type, Second_Order
use SO_WMK_Step, only: WMK_Print_Settings
use SX_SGEK, only: SX_SGEK_On
use CI_Lib_Info, only: CI_Lib_Space
use CI_Space_Def, only: Space_Removals
use DWSol, only: DWSol_fixed, DWSolv, W_SOLV
use RASDim, only: MxRef
use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
use Constants, only: Zero, Two, Six, Half, OneHalf
use Definitions, only: wp, iwp, u6, RtoB

implicit none
logical(kind=iwp), intent(in) :: lOPTO
integer(kind=iwp) :: i, iCharge, iComp, iDoRI, iEnd, iGAS, iOpt, iPrLev, iRC, iRef, iStart, iSyLbl, iSym, iTemp, j, left, lLine, &
                     lPaper, MaxRem, n_paired_elec, n_unpaired_elec, nLine
real(kind=wp) :: AvailMB, WillNeedMB
logical(kind=iwp) :: DoCholesky
character(len=120) :: Line
character(len=80) :: KSDFT2
character(len=8) :: Fmt1, Fmt2, Label, Label_CI
character(len=3) :: lIrrep(8)
character(len=2) :: GASidx
real(kind=wp), allocatable :: Tmp0(:)
integer(kind=iwp), parameter :: iState = 1

! Print level:
IPRLEV = IPRLOC(1)
!----------------------------------------------------------------------*
!     Start and define the paper width                                 *
!----------------------------------------------------------------------*
lPaper = 132
!----------------------------------------------------------------------*
!     Initialize blank and header lines                                *
!----------------------------------------------------------------------*
lLine = len(Line,kind=iwp)
lPaper = 132
left = (lPaper-lLine)/2
write(Fmt1,'(A,I3.3,A)') '(',left,'X,A)'
write(Fmt2,'(A,I3.3,A)') '(',left,'X,'
if (IPRLEV > SILENT) then
  !--------------------------------------------------------------------*
  !     Print the project title                                        *
  !--------------------------------------------------------------------*
  if (IPRLEV >= USUAL) then
    if (nTit > 0) then
      write(u6,*)
      nLine = nTit+5
      do i=1,nLine
        Line = ''
        if ((i == 1) .or. (i == nLine)) Line = repeat('*',lLine)
        if (i == 3) Line = 'Project:'
        if ((i >= 4) .and. (i <= nLine-2)) write(Line,'(A72)') Title(i-3)
        call Center_Text(Line)
        write(u6,Fmt1) '*'//Line//'*'
      end do
      write(u6,*)
    end if
  end if
  !--------------------------------------------------------------------*
  !     Print the ONEINT file identifier                               *
  !--------------------------------------------------------------------*
  if ((IPRLEV >= USUAL) .and. (.not. lOPTO)) then
    write(u6,*)
    write(u6,Fmt1) 'Header of the ONEINT file:'
    write(u6,Fmt1) '--------------------------'
    write(Line,'(36A2)') (Header(i),i=1,36)
    write(u6,Fmt1) trim(adjustl(Line))
    write(Line,'(36A2)') (Header(i),i=37,72)
    write(u6,Fmt1) trim(adjustl(Line))
    write(u6,*)
    !------------------------------------------------------------------*
    !     Print the status of ORDINT                                   *
    !------------------------------------------------------------------*
    write(u6,*)
    if (lSquare) then
      write(u6,Fmt1) 'OrdInt status: squared'
    else
      write(u6,Fmt1) 'OrdInt status: non-squared'
    end if
    write(u6,*)
    !------------------------------------------------------------------*
    !     Print cartesian coordinates of the system                    *
    !------------------------------------------------------------------*
    call PrCoor()
  end if
  !--------------------------------------------------------------------*
  !     Print orbital and wavefunction specifications                  *
  !--------------------------------------------------------------------*
  if ((IPRLEV >= USUAL) .and. (.not. lOPTO)) then
    write(u6,*)
    Line = ''
    write(Line(left-2:),'(A)') 'Wave function specifications:'
    call CollapseOutput(1,Line)
    write(u6,Fmt1) '-----------------------------'
    write(u6,*)
    if (NFR > 0) write(u6,Fmt2//'A,T45,I6)') 'Number of frozen shell electrons',2*NFR
    write(u6,Fmt2//'A,T45,I6)') 'Number of closed shell electrons',2*NIN
    write(u6,Fmt2//'A,T45,I6)') 'Number of electrons in active shells',NACTEL
    if (.not. idogas) then
      !.. for RAS
      write(u6,Fmt2//'A,T45,I6)') 'Max number of holes in RAS1 space',NHOLE1
      write(u6,Fmt2//'A,T45,I6)') 'Max nr of electrons in RAS3 space',NELEC3
    else
      !.. for GAS
      do IGAS=1,NGAS
        write(GASidx,'(i0)') IGAS
        write(u6,Fmt2//'A,A,A,T45,2I6)') 'Min/Max nr of electrons up to GAS',GASidx,' sp.',igsoccx(igas,1),igsoccx(igas,2)
      end do
    end if

    if (NFR > 0) write(u6,Fmt2//'A,T45,I6)') 'Number of frozen orbitals',NFR
    write(u6,Fmt2//'A,T45,I6)') 'Number of inactive orbitals',NIN
    write(u6,Fmt2//'A,T45,I6)') 'Number of active orbitals',NAC
    write(u6,Fmt2//'A,T45,I6)') 'Number of secondary orbitals',NSEC
    write(u6,Fmt2//'A,T45,F6.1)') 'Spin quantum number',Half*real(ISPIN-1,kind=wp)
    write(u6,Fmt2//'A,T45,I6)') 'State symmetry',STSYM
    call CollapseOutput(0,'Wave function specifications:')

    call Get_cArray('Irreps',lIrrep,24)
    lIrrep(1:nSym) = adjustr(lIrrep(1:nSym))

    write(u6,*)
    Line = ''
    write(Line(left-2:),'(A)') 'Orbital specifications:'
    call CollapseOutput(1,Line)
    write(u6,Fmt1) '-----------------------'
    write(u6,*)
    write(u6,Fmt2//'A,T47,8I4)') 'Symmetry species',(iSym,iSym=1,nSym)
    write(u6,Fmt2//'A,T47,8(1X,A))') '                ',(lIrrep(iSym),iSym=1,nSym)
    write(u6,Fmt2//'A,T47,8I4)') 'Frozen orbitals',(nFro(iSym),iSym=1,nSym)
    write(u6,Fmt2//'A,T47,8I4)') 'Inactive orbitals',(nIsh(iSym),iSym=1,nSym)
    write(u6,Fmt2//'A,T47,8I4)') 'Active orbitals',(nAsh(iSym),iSym=1,nSym)
    if (.not. iDoGas) then
      write(u6,Fmt2//'A,T47,8I4)') 'RAS1 orbitals',(nRs1(iSym),iSym=1,nSym)
      write(u6,Fmt2//'A,T47,8I4)') 'RAS2 orbitals',(nRs2(iSym),iSym=1,nSym)
      write(u6,Fmt2//'A,T47,8I4)') 'RAS3 orbitals',(nRs3(iSym),iSym=1,nSym)
    else
      do IGAS=1,NGAS
        write(u6,Fmt2//'A,I1,A,T47,8I4)') 'GAS',IGAS,' orbitals',(ngssh(igas,iSym),iSym=1,nSym)
      end do
    end if

    write(u6,Fmt2//'A,T47,8I4)') 'Secondary orbitals',(nSsh(iSym),iSym=1,nSym)
    write(u6,Fmt2//'A,T47,8I4)') 'Deleted orbitals',(nDel(iSym),iSym=1,nSym)
    write(u6,Fmt2//'A,T47,8I4)') 'Number of basis functions',(nBas(iSym),iSym=1,nSym)
    call CollapseOutput(0,'Orbital specifications:')
    write(u6,*)

    Label_CI = Solver_Label()
    Line = ''
    if (Label_CI == 'CI') then
      write(Line(left-2:),'(A)') 'CI expansion specifications:'
    else
      write(Line(left-2:),'(A)') trim(Label_CI)//' specifications:'
    end if
    call CollapseOutput(1,Line)
    write(u6,Fmt1) '----------------------------'
    write(u6,*)

    if (Label_CI == 'CI') then
      write(u6,Fmt2//'A,T40,I11)') 'Number of CSFs',CI_Lib_Space(iState)%nCSF(STSYM)
      if (Space_Removals(HEXS_DEXS_Inp)) &
        write(u6,Fmt2//'A,T40,I11)') 'Number of highly excited CSFs',CI_Lib_Space(iState)%nCSF_Kept
      ! (no determinants without Lucia, SGCI)
      if (.not. CI_Lucia_Active()) then
      else if (CI_Lib_Space(iState)%Spin_Comb) then
        write(u6,Fmt2//'A,T40,I11)') 'Number of spin combinations',CI_Lib_Space(iState)%nDet(STSYM)
        write(u6,Fmt2//'A,T40,I11)') 'Number of determinants',CI_Lib_Space(iState)%nSD(STSYM)
      else
        write(u6,Fmt2//'A,T40,I11)') 'Number of determinants',CI_Lib_Space(iState)%nSD(STSYM)
      end if
    else
      ! The solver's own settings
      call Solver_Print_Settings(u6)
    end if
    n_Det = 2
    n_unpaired_elec = (iSpin-1)
    n_paired_elec = nActEl-n_unpaired_elec
    if ((n_unpaired_elec+n_paired_elec/2 == nac) .or. (CI_Lib_Space(iState)%nDet(STSYM) == 1)) n_Det = 1
    if (KSDFT == 'DIFF') n_Det = 1
    if (KSDFT == 'ROKS') n_Det = 1

    write(u6,Fmt2//'A,T45,I6)') 'Number of root(s) required',NROOTS
    call Print_Relaxed_Root()
    if (ICICH == 0) then

      if (nRoots == 1) then
        write(u6,Fmt2//'A,(T45,10I6))') trim(Label_CI)//' root used',IROOT(1)
        write(u6,Fmt1) ''
      else
        write(u6,Fmt2//'A,(T45,10I6))') trim(Label_CI)//' roots used',(IROOT(i),i=1,nRoots)
        write(u6,Fmt2//'A,(T45,10F6.3))') 'weights',(Weight(i),i=1,nRoots)
      end if

    else
      do i=1,nRoots
        write(u6,Fmt2//'A,T45,I6)') 'selected root',iRoot(i)
        write(u6,Fmt2//'A,T45,10I6)') 'Reference configurations',(iCI(i,iRef),iRef=1,mxRef)
        write(u6,Fmt2//'A,T45,10F6.3)') 'CI-coeff',(cCI(i,iRef),iRef=1,mxRef)
      end do
    end if
    if (Label_CI == 'CI') then
      write(u6,Fmt2//'A,T45,I6)') 'highest root included in the CI',LROOTS
      write(u6,Fmt2//'A,T45,I6)') 'max. size of the explicit Hamiltonian',NSEL
    end if
    call CollapseOutput(0,'CI expansion specifications:')

  end if
  if (lOPTO) then
    write(u6,*)
    Line = ''
    write(Line(left-2:),'(A)') 'RASSCF input specifications:'
    call CollapseOutput(1,Line)
    write(u6,Fmt1) '----------------------------'
    write(u6,Fmt2//'A,T45,I6)') 'Number of root(s) required',NROOTS
    call Print_Relaxed_Root()
    if (ICICH == 0) then
      if (nRoots == 1) then
        write(u6,Fmt2//'A,(T45,10I6))') 'CI root used',IROOT(1)
      else
        write(u6,Fmt2//'A,(T45,10I6))') 'CI roots used',(IROOT(i),i=1,nRoots)
        write(u6,Fmt2//'A,(T45,10F6.3))') 'weights',(Weight(i),i=1,nRoots)
      end if
    else
      do i=1,nRoots
        write(u6,Fmt2//'A,T45,I6)') 'selected root',iRoot(i)
        write(u6,Fmt2//'A,T45,10I6)') 'Reference configurations',(iCI(i,iRef),iRef=1,mxRef)
        write(u6,Fmt2//'A,T45,10F6.3)') 'CI-coeff',(cCI(i,iRef),iRef=1,mxRef)
      end do
    end if
    call CollapseOutput(0,'RASSCF input specifications:')
  end if
  ! Check that the user doesn't try to calculate more roots than it's possible
  ! NN.14 FIXME: in DMRG-CASSCF, skip this check for the time
  !              since Block DMRG code will check this internally
  !if (NROOTS > CI_Lib_Space(1)%nCSF(STSYM)) then
  if (Solver_Has_CI_Vectors() .and. (.not. DumpOnly) .and. (NROOTS > CI_Lib_Space(iState)%nCSF(STSYM))) then
    write(u6,*) '************ ERROR ***********'
    write(u6,*) ' You can''t ask for more roots'
    write(u6,*) ' than there are configurations'
    write(u6,*) '******************************'
    write(u6,*)
    call Quit_OnUserError()
  end if
  ! If the calculation will be too big:
  call mma_MaxDBLE(MaxRem)
  WillNeedMB = OneHalf*Six*CI_Lib_Space(iState)%nDet(STSYM)*RtoB/Two**20
  AvailMB = MaxRem*RtoB/Two**20
  if (WillNeedMB > AvailMB) then
    write(u6,*)
    write(u6,*) ' *************************************************'
    write(u6,*) ' Sorry, but your calculation will probably be too'
    write(u6,*) ' large for the available memory.'
    write(u6,*) ' The number of determinants is ',CI_Lib_Space(iState)%nDet(STSYM)
    write(u6,*) ' During CI equation solution, there will be'
    write(u6,*) ' up to six vectors of this size in memory.'
    write(u6,*) ' We estimate an additional 50% for other stuff.'
    write(u6,*)
    write(u6,'(A,F9.1,A)') ' This alone will need at least ',WillNeedMB,' MB.'
    write(u6,'(A,F9.1,A)') ' Available at this point is ',AvailMB,' MB.'
    write(u6,*) ' Please increase MOLCAS_MEM, and try again.'
    write(u6,*) ' *************************************************'
    write(u6,*)
    call Quit_OnUserError()
  end if

  if ((IPRLEV >= USUAL) .and. (.not. lOPTO)) then
    write(u6,*)
    Line = ''
    write(Line(left-2:),'(A)') 'Optimization specifications:'
    call CollapseOutput(1,Line)
    write(u6,Fmt1) '----------------------------'
    write(u6,*)
    call DecideOnCholesky(DoCholesky)
    if (DoCholesky) then
      call Get_iScalar('System BitSwitch',iDoRI)
      if (btest(iDoRI,10)) then
        if (DoLocK) then
          write(u6,Fmt2//'A,T45,I6)') 'RASSCF algorithm: LK RI/DF'
        else
          write(u6,Fmt2//'A,T45,I6)') 'RASSCF algorithm: RI/DF'
        end if
      else
        if (DoLocK) then
          write(u6,Fmt2//'A,T45,I6)') 'RASSCF algorithm: LK Cholesky'
        else
          write(u6,Fmt2//'A,T45,I6)') 'RASSCF algorithm: Cholesky'
        end if
      end if
    else
      write(u6,Fmt2//'A,T45,I6)') 'RASSCF algorithm: Conventional'
    end if
    !*******************************************************************
    ! Some printout for mcpdft method
    !*******************************************************************
    KSDFT2 = KSDFT
    if (l_casdft) then
      KSDFT2 = KSDFT(index(KSDFT,'T:',kind=iwp)+2:)
      write(u6,Fmt2//'A)') 'This is a MC-PDFT calculation with functional: '//KSDFT
      write(u6,Fmt2//'A,T45,ES10.3)') 'Exchange scaling factor',CoefX
      write(u6,Fmt2//'A,T45,ES10.3)') 'Correlation scaling factor',CoefR
    end if
    !*******************************************************************

    write(u6,Fmt2//'A,T45,I6)') 'Maximum number of macro iterations',MAXIT
    write(u6,Fmt2//'A,T45,I6)') 'Maximum number of SX iterations',ITMAX
    write(u6,Fmt2//'A,T45,ES10.3)') 'Threshold for RASSCF energy',THRE
    call Put_dScalar('EThr',ThrE)
    write(u6,Fmt2//'A,T45,ES10.3)') 'Threshold for max MO rotation',THRTE
    write(u6,Fmt2//'A,T45,ES10.3)') 'Threshold for max BLB element',THRSX
    write(u6,Fmt2//'A,T45,ES10.3)') 'Level shift parameter',LVSHFT
    if (NQUNE /= 0) write(u6,Fmt1) 'Make Quasi-Newton update'
    if (Optimizer_Type == Second_Order) then
      call WMK_Print_Settings(left)
    else
      if (SX_SGEK_On) then
        write(u6,Fmt1) 'Optimizer: two-step (S-GEK orbital step at fixed CI, quasi-Newton update)'
      else
        write(u6,Fmt1) 'Optimizer: two-step (super-CI)'
      end if
    end if
    if (ISUPSM /= 0) then
      write(u6,Fmt1) 'Supersymmetry is used to disable selected orbital rotations'
      iEnd = 0
      do iSym=1,nSym
        iStart = iEnd+1
        iEnd = iEnd+nBas(iSym)
        iTemp = sum(IXSYM(iStart:iEnd))
        if (iTemp > 0) then
          write(u6,Fmt2//'A,I3)') 'Supersymmetry vector for symmetry species',iSym
          write(u6,Fmt2//'30I3)') (IXSYM(i),i=iStart,iEnd)
        end if
      end do
    end if
    if (lRF) then
      call mma_allocate(Tmp0,nTot1+4,Label='Tmp0')
      iRc = -1
      iOpt = ibset(0,sNoOri)
      iComp = 1
      iSyLbl = 1
      Label = 'Mltpl  0'
      call RdOne(iRc,iOpt,Label,iComp,Tmp0,iSyLbl)
      Tot_Nuc_Charge = Tmp0(nTot1+4)
      if (iRc /= 0) then
        write(u6,*) 'InpPri: iRc from Call RdOne not 0'
        write(u6,*) 'Label = ',Label
        write(u6,*) 'iRc = ',iRc
        call Abend()
      end if
      call mma_deallocate(Tmp0)
      Tot_El_Charge = -Two*sum(nFro(1:nSym)+nIsh(1:nSym))
      Tot_El_Charge = Tot_El_Charge-real(nActEl,kind=wp)
      Tot_Charge = Tot_Nuc_Charge+Tot_El_Charge
      iCharge = int(Tot_Charge,kind=iwp)
      call PrRF(.false.,NonEq,iCharge,2)

      if (DWSolv%DWZeta == -12345.0_wp) then
        write(u6,Fmt2//'A)') 'Weights of the reaction field are specified by RFROOT'
        write(u6,Fmt2//'(T45,10F6.3))') (W_SOLV(i),i=1,nRoots)
      else if (DWSolv%DWZeta < Zero) then
        call DWSol_fixed(i,j)
        if ((i == 0) .and. (j == 0)) then
          write(u6,Fmt2//'A)') 'Unrecognized negative DWZeta (DWSOl)'
          write(u6,Fmt2//'A,T51,A)') 'Dynamically weighted solvation is ','automatically turned off!'
        else
          write(u6,Fmt2//'A,T45,I2,X,I2)') 'Reaction field from states:',i,j
          if (max(i,j) > nRoots) then
            write(u6,Fmt2//'A)') 'The specified state is too high! Cannot proceed...'
            call Quit_OnUserError()
          end if
        end if
      else if (IPCMROOT <= 0) then
        write(u6,Fmt2//'A,T44,A)') 'Reaction field from state:',' State-Averaged'
        if (DWSolv%DWZeta /= Zero) then
          write(u6,Fmt2//'A,T51,A)') 'Dynamically weighted solvation is ','automatically turned off!'
          DWSolv%DWZeta = Zero
        end if
      else
        write(u6,Fmt2//'A,T44,I2)') 'Reaction field from state:',IPCMROOT
        if (DWSolv%DWZeta > Zero) write(u6,Fmt2//'A,ES10.3,A,I1,A)') 'Dynamically weighted solvation is used with DWSOlv = ', &
                                                                     DWSolv%DWZeta,' (DWTYpe = ',DWSolv%DWType,')'
      end if
    end if
    !if (DWSCF%do_DW) then
    !  write(u6,Fmt2//'A)') 'Dynamically weighted MCSCF is enabled'
    !  write(u6,Fmt2//'A,T44,I2)') 'Target state:', DWSCF%DWRoot
    !  write(u6,Fmt2//'A,ES10.3,A,I1,A)') 'Dynamically weighted MCSCF is used with DWZEta = ',DWSCF%DWZeta,' (DWTYpe = ', &
    !                                     DWSCF%DWType,')'
    !end if
    call CollapseOutput(0,'Optimization specifications:')
    if (RFpert) then
      write(u6,*)
      write(u6,Fmt1) 'Reaction field specifications:'
      write(u6,Fmt1) '------------------------------'
      write(u6,*)
      write(u6,'(6X,A)') 'The Reaction field is added as a perturbation and has been determined in a previous calculation'
      write(u6,*)
    end if
    if (ICIRST == 1) write(u6,Fmt1) 'Starting CI array(s) will be read from file'
    call Put_dScalar('EThr',ThrE)

    ! Print out grid information in case of DFT

    if (KSDFT /= 'SCF') then
      call Put_dScalar('DFT exch coeff',CoefX)
      call Put_dScalar('DFT corr coeff',CoefR)
      call Funi_Print()
      if (IPRLEV >= USUAL) then
        write(u6,*)
        write(u6,'(6X,A)') 'DFT functional specifications'
        write(u6,'(6X,A)') '-----------------------------'
        call libxc_version()
        call Init_Funcs(KSDFT2)
        call Print_Info()
        write(u6,*)
      end if
    end if
  end if
  write(u6,*)
end if

call XFlush(u6)
!----------------------------------------------------------------------*
!     Exit                                                             *
!----------------------------------------------------------------------*

contains

!> The root whose gradient is computed (geometry optimization), with a note
!> if the input does not name it. iRlxRoot = 0: RASSCF takes the first root.
subroutine Print_Relaxed_Root()
  integer(kind=iwp) :: iR
  logical(kind=iwp) :: Chosen
  Chosen = (NROOTS > 1) .and. (.not. (Key('RLXR') .or. Key('MDRL')))
  iR = iRlxRoot
  if (Chosen .and. (iR == 0)) iR = iRoot(1)
  if (iR /= 0) write(u6,Fmt2//'A,T45,I6)') 'Root chosen for geometry opt.',iR
  if (Chosen) write(u6,Fmt2//'A)') '(this root was chosen by the program; use RLXROOT to select another one)'
end subroutine Print_Relaxed_Root

end subroutine InpPri
