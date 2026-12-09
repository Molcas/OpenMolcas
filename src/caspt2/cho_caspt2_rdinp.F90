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

subroutine CHO_CASPT2_RDINP(DFonly,LuSpool)
!***********************************************************************
!
!  Purpose:   If DFonly, use defaults only.
!             Else, read and process input for Cholesky section
!             in CASPt2
!
!***********************************************************************

use Fock_util_global, only: ALGO, Deco, DensityCheck, REORD
use Cholesky, only: timings
use ChoCASPT2, only: iALGO
use Definitions, only: iwp, u6

implicit none
logical(kind=iwp), intent(in) :: DFonly
integer(kind=iwp), intent(in) :: LuSpool
integer(kind=iwp) :: iChrct, Last
character(len=180) :: Key, KWord
integer(kind=iwp), external :: iCLast
character(len=180), external :: Get_Ln

!                                                                      *
!***********************************************************************
!                                                                      *
! Algorithms for generating MO integrals in CASPT2
!
!    iALGO :
!           1  --> Only the "Exchange" integrals are computed and
!                  combined directly in order to compute the RHS
!                  of the caspt2 equations. The latter is then
!                  stored on disk. The AO Fock matrix is
!                  computed during the MO transformation of the
!                  vectors and it is stored on disk
!
!           Only 1 is available. The former 0 (MOLINT file generated
!           from the transformed Cholesky vectors) gave wrong energies
!           and is refused as an input error.
!
!***********************************************************************
!
!**** Algorithms for using Cholesky vectors in Fock matrix generation **
!
!   ALGO:
!      0  --->  Integrals are regenerated on the fly
!               from a set of Cholesky vectors resorted on disk
!
!      1  --->  The resorted Cholesky vectors are used directly
!               by the Fock matrix builder routines and contracted
!               with the proper density matrices. Uses
!               vectors resorted either on disk or on the fly
!
!      2  --->  As in option 1 but using the MO-basis transformed
!               vectors for computing the exchange term
!
!                                                                      *
!***********************************************************************
!                                                                      *
! Default  parameters

if (DFonly) then
  iALGO = 1
  ALGO = 2
  REORD = .false.
  DECO = .true.
  DensityCheck = .false.
  timings = .false.
  return
end if

! set some parameters if not specified in ChoInput section
iALGO = 1
ALGO = 2
REORD = .false.
DECO = .true.
DensityCheck = .false.
timings = .false.
!                                                                      *
!***********************************************************************
!                                                                      *
! Process the input

!----------------------------------------------------------------------*
! The big turning point.                                               *
!----------------------------------------------------------------------*
do
  !--------------------------------------------------------------------*
  ! Use Get_Ln to read the lines.                                      *
  !--------------------------------------------------------------------*
  Key = Get_Ln(LuSpool)
  Kword = Key
  call UpCase(Kword)
  !--------------------------------------------------------------------*
  ! The keywords and their labels.                                     *
  !--------------------------------------------------------------------*

  if (KWord(1:1) == '*') cycle
  if (KWord == '') cycle

  select case (KWord(1:4))

    case ('ALGO')
      ! Read Cholesky algorithm parameters
      read(LuSpool,*) ALGO

    case ('IALG')
      read(LuSpool,*) iALGO
      if (iALGO /= 1) then
        write(u6,*) 'CHO_CASPT2_RDINP: IALGorithm ',iALGO,' is not available; only IALGorithm 1 is available.'
        call Quit_OnUserError()
      end if

    case ('REOR')
      REORD = .true.
      write(u6,*) 'Vectors reordered on FILE'
      write(u6,*)

    case ('DECO')
      DECO = .true.
      write(u6,*) 'Decomposed densty matrix'
      write(u6,*)

    case ('TIME')
      timings = .true.

    case ('DCHK')
      DensityCheck = .true.

    case ('END','ENDC','ENDO')
      ! End of input (End, EndChoinput, EndOfChoinput)
      return
    case default
      !----------------------------------------------------------------*
      ! Control section                                                *
      !----------------------------------------------------------------*
      iChrct = len(KWord,kind=iwp)
      Last = iCLast(KWord,iChrct)
      write(u6,'(1X,A,A)') KWord(1:Last),' is not a keyword!'
      write(u6,*) 'CHO_CASPT2_RDINP Error in keyword.'
      call ABEND()
  end select
end do
!                                                                      *
!***********************************************************************
!                                                                      *

end subroutine CHO_CASPT2_RDINP
