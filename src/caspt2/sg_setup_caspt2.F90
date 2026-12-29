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
! Copyright (C) 1994, Per Ake Malmqvist                                *
!***********************************************************************

subroutine SG_SETUP_CASPT2()

use Molcas, only: MxLev
use caspt2_qmc_interface, only: DoFCIQMC
use RefWfn, only: L2Act, Level, Ref_Space
use CI_Lib_Core, only: CI_Lib_Prod_State, CI_Lib_Setup_Space
use CI_Lib_Defs, only: CI_Lib_Select, CI_Lib_Set_GPU, CI_Lib_SGUGA
use Para_Info, only: nProcs
use CI_Lib_Info, only: CI_Lib_Space
use CI_Lib_States, only: CI_Setup_RAS, CI_Space_Free
use Orbital_Spaces, only: nAsh
use CI_Input, only: iSpin, nActel, nElec3, nHole1, nLev, STSym
use caspt2_module, only: DMRG, DoCumulant, GASREF, HZERO, iSCF, MxCI, nConf, nRas1, nRas2, nRas3, nSym
use stdalloc, only: mma_MaxDBLE
use Definitions, only: iwp, u6

implicit none
integer(kind=iwp) :: iGPU, ISM(MxLev), ISYM, IT, MemAv, MXP
logical(kind=iwp) :: Found
integer(kind=iwp), parameter :: istate = 1

ISM(:) = 0
nLEV = 0
do ISYM=1,NSYM
  do IT=1,NASH(ISYM)
    nLEV = nLEV+1
    ISM(LEVEL(nLEV)) = ISYM
  end do
end do

! the CI library of CASPT2 (CI_Lib_Epq_Psi): the split-graph UGA
call CI_Lib_Select(CI_Lib_SGUGA)
! it may use the GPU for the G3/F3 densities (MKFG3; builds with CUDA, serial
! runs) if RASSCF did (no NOGPu there; off if RASSCF left no choice on the
! runfile), as MCLR
call Qpg_iScalar('CI library GPU',Found)
iGPU = 0
if (Found) call Get_iScalar('CI library GPU',iGPU)
call CI_Lib_Set_GPU((nProcs == 1) .and. (iGPU == 1))

! GAS reference (GASPT2): the graph of the CI-space record and its relaxed
! space (bounds widened by one electron), in which MKFG3/MKTG3 evaluate their
! products exactly (CI_Lib_Prod_State; NEVPT2, which needs two, stops in
! ProcInp_Caspt2)
if (GASREF) then

  call CI_Lib_Setup_Space(iState,Ref_Space,STSym,Level,L2Act,ISM,1)
  if (CI_Lib_Space(iState)%nCSF(STSym) /= nConf) &
    call SysAbendMsg('SG_SETUP_CASPT2','the GAS graph does not reproduce the CI length of the reference','')
  ! MKFG3/MKTG3 need at least about six vectors of the relaxed space
  MXP = maxval(CI_Lib_Space(CI_Lib_Prod_State(iState))%nCSF(1:nSym))
  write(u6,'(6X,A,I12,A,I12,A)') 'GAS reference:',nConf,' CSFs; products in a space of',MXP,' CSFs'
  call mma_MaxDBLE(MemAv)
  if (6*MXP > MemAv) then
    call WarningMessage(2,'CASPT2 with a GAS reference: not enough memory for the products in the relaxed space.')
    write(u6,'(6X,A,I14,A,I14)') 'words needed at least:',6*MXP,', available:',MemAv
    call Quit_OnUserError()
  end if

! NEVPT2 applies E_pq to the reference also for a single determinant (MKNEVE4).
else if ((.not. DoCumulant) .and. (nactel > 0) .and. ((iscf == 0) .or. (HZERO == 'DYALL')) .and. (.not. DoFCIQMC) .and. &
         (.not. DMRG)) then

  call CI_Setup_RAS(iState,nSym,nActEl,iSpin,STSym,nRas1(1:nSym),nRas2(1:nSym),nRas3(1:nSym),nHole1,nElec3,.false.,nLev, &
                    Level(1:nLev),L2Act(1:nLev),ISM(1:nLev),'FULL')

else

  call CI_Setup_RAS(iState,nSym,nActEl,iSpin,STSym,nRas1(1:nSym),nRas2(1:nSym),nRas3(1:nSym),nHole1,nElec3,.false.,nLev, &
                    Level(1:nLev),L2Act(1:nLev),ISM(1:nLev),'NONE',LSM_Single=STSYM)
end if

call CI_Space_Free(Ref_Space)

MXCI = maxval(CI_Lib_Space(iState)%nCSF(1:NSYM))

! NOTE: AT THIS POINT, WE HAVE ALLOCATED MEMORY SPACE FOR SGUGA USE:
! MVL,MVR,NOW,IOW,NOCP,IOCP,NOCSF,IOCSF,ICASE,ICOUP,VTAB,TMP.

end subroutine SG_SETUP_CASPT2
