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

! 28 dec 2007 -bsuo- the initial vectors for davidson diagonalization are
!                    the vectors obtained by diagnal h0 space will be us
!                    initial vector for mrci calculation.
! 18 jul 2007 -bsuo- multi-root calculation is revised to perform calcul
!                    nci_dim*mroot>max_civector, the roots are calculated
!                    by one, old subroutine for davidson diagonalization
!                    deleted. the subroutines to init the initial vector
!                    revised.
! 15 mar 2007 -bsuo- new method for multi-root calculation finished
! 23 feb 2007 -bsuo- revised by suo bing for multi-root calculation

subroutine mole_inf()

use gugaci_global, only: cm_cri, logic_calpro, logic_inivec_read, maxciiter, mroot, pror, vthrealp, vthreen, vthreresid
use Definitions, only: wp, iwp, u5, u6

implicit none
integer(kind=iwp), parameter :: ncmd = 9
integer(kind=iwp) :: icmd, istatus, jcmd, ntit
logical(kind=iwp) :: skip
character(len=72) :: line
character(len=4) :: command
#ifndef MOLPRO
# define _END_ 'END '
#endif
#ifdef _XIANEST_
# define _END_ '$END'
#endif
character(len=*), parameter :: cmd(ncmd) = ['TITL','NRRO','MAXI','CPRO','PTHR','CONV','PROR','REST',_END_]

#ifndef MOLPRO
call rdnlst(u5,'GUGACI')
#endif

! init some program control logic variables
! traditional davidson diagonalization method is used
!logic_tdav = .true.
logic_inivec_read = .false.
logic_calpro = .false.
cm_cri = 0.05_wp
pror = 1.0e-4_wp
! set the default convergence threshold
vthreen = 1.0e-8_wp
vthrealp = 1.0e-6_wp
vthreresid = 1.0e-8_wp
mroot = 1
maxciiter = 30
ntit = 0
skip = .false.
jcmd = 0
do
  if (.not. skip) then
    read(u5,'(a)',iostat=istatus) line
    if (istatus < 0) call error(istatus)
    command = line(1:8)
    call upcase(command)
    if (command(1:1) == '*') cycle
#   ifdef _XIANEST_
    if (command(1:4) == '$MRC') cycle
#   endif
    if (command == '') cycle
    jcmd = 0
    do icmd=1,ncmd
      if (command == cmd(icmd)) jcmd = icmd
    end do
  end if
  skip = .false.
  select case (jcmd)
    case (1)
      !---  process title    command -----------------------------------
      do
        read(u5,'(a)',iostat=istatus) line
        if (istatus < 0) call error(istatus)
        command = line(1:8)
        call upcase(command)
        if (command(1:1) == '*') cycle
        jcmd = 0
        do icmd=1,ncmd
          if (command == cmd(icmd)) jcmd = icmd
        end do
        if (jcmd /= 0) then
          skip = .true.
          exit
        end if
        ntit = ntit+1
      end do

    case (2)
      !---  process nrroot command -------------------------------------
      do
        read(u5,'(a)',iostat=istatus) line
        if (istatus < 0) call error(istatus)
        if (line(1:1) /= '*') exit
      end do
      read(line,*,iostat=istatus) mroot
      if (istatus > 0) call error(istatus)

    case (3)
      !---  process Maxiterations command ------------------------------
      do
        read(u5,'(a)',iostat=istatus) line
        if (istatus < 0) call error(istatus)
        if (line(1:1) /= '*') exit
      end do
      read(line,*,iostat=istatus) maxciiter
      if (istatus > 0) call error(istatus)

    case (4)
      !---  process Calculate property command -------------------------
      logic_calpro = .true.

    case (5)
      !---  process Thresh print command -------------------------------
      do
        read(u5,'(a)',iostat=istatus) line
        if (istatus < 0) call error(istatus)
        if (line(1:1) /= '*') exit
      end do
      read(line,*,iostat=istatus) cm_cri
      if (istatus > 0) call error(istatus)

    case (6)
      !---  process Convergence threshold command ----------------------
      do
        read(u5,'(a)',iostat=istatus) line
        if (istatus < 0) call error(istatus)
        if (line(1:1) /= '*') exit
      end do
      read(line,*,iostat=istatus) vthreen,vthrealp,vthreresid
      if (istatus > 0) call error(istatus)

    case (7)
      !---  process print orbital command ------------------------------
      do
        read(u5,'(a)',iostat=istatus) line
        if (istatus < 0) call error(istatus)
        if (line(1:1) /= '*') exit
      end do
      read(line,*,iostat=istatus) pror
      if (istatus > 0) call error(istatus)

    case (8)
      !---  process restart command ------------------------------------

    case (9)
      !--- End of GUGACI input -----------------------------------------
      exit

    case default
      write(u6,*) 'input: illegal keyword'
      write(u6,'(a,a)') 'command=',command
#     ifndef MOLPRO
      call abend()
#     endif
  end select

end do

call mole_inf_molcas()

contains

subroutine error(code)

  integer(kind=iwp), intent(in) :: code

  if (code < 0) then
    write(u6,*) 'input: end of input file encountered'
  else
    write(u6,*) 'input: error while reading input!'
  end if
  write(u6,'(a,a)') 'last command: ',command
# ifndef MOLPRO
  call abend()
# endif

end subroutine error

end subroutine mole_inf
