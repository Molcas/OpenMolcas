************************************************************************
* This file is part of OpenMolcas.                                     *
*                                                                      *
* OpenMolcas is free software; you can redistribute it and/or modify   *
* it under the terms of the GNU Lesser General Public License, v. 2.1. *
* OpenMolcas is distributed in the hope that it will be useful, but it *
* is provided "as is" and without any express or implied warranties.   *
* For more details see the full text of the license in the file        *
* LICENSE or in <http://www.gnu.org/licenses/>.                        *
************************************************************************

      module LAPACK_MOD

      use LAPACK_MOD_F90

      implicit none
      private

      public ::
     &          dbdsdc,                                                 &
     &          dbdsqr,                                                 &
     &          dgebak,                                                 &
     &          dgebal,                                                 &
     &          dgebd2,                                                 &
     &          dgebrd,                                                 &
     &          dgecon,                                                 &
     &          dgees,                                                  &
     &          dgeev,                                                  &
     &          dgehd2,                                                 &
     &          dgehrd,                                                 &
     &          dgelq2,                                                 &
     &          dgelqf,                                                 &
     &          dgels,                                                  &
     &          dgeqr2,                                                 &
     &          dgeqrf,                                                 &
     &          dgesdd,                                                 &
     &          dgesv,                                                  &
     &          dgesvd,                                                 &
     &          dgetrf,                                                 &
     &          dgetrf2,                                                &
     &          dgetri,                                                 &
     &          dgetrs,                                                 &
     &          dhseqr,                                                 &
     &          disnan,                                                 &
     &          dlabad,                                                 &
     &          dlabrd,                                                 &
     &          dlacn2,                                                 &
     &          dlacpy,                                                 &
     &          dladiv, dladiv1, dladiv2,                               &
     &          dlae2,                                                  &
     &          dlaebz,                                                 &
     &          dlaed0,                                                 &
     &          dlaed1,                                                 &
     &          dlaed2,                                                 &
     &          dlaed3,                                                 &
     &          dlaed4,                                                 &
     &          dlaed5,                                                 &
     &          dlaed6,                                                 &
     &          dlaed7,                                                 &
     &          dlaed8,                                                 &
     &          dlaed9,                                                 &
     &          dlaeda,                                                 &
     &          dlaev2,                                                 &
     &          dlaexc,                                                 &
     &          dlagtf,                                                 &
     &          dlagts,                                                 &
     &          dlahqr,                                                 &
     &          dlahr2,                                                 &
     &          dlaisnan,                                               &
     &          dlaln2,                                                 &
     &          dlamch, dlamc3,                                         &
     &          dlamrg,                                                 &
     &          dlaneg,                                                 &
     &          dlange,                                                 &
     &          dlansp,                                                 &
     &          dlanst,                                                 &
     &          dlansy,                                                 &
     &          dlanv2,                                                 &
     &          dlapy2,                                                 &
     &          dlapy3,                                                 &
     &          dlaqr0,                                                 &
     &          dlaqr1,                                                 &
     &          dlaqr2,                                                 &
     &          dlaqr3,                                                 &
     &          dlaqr4,                                                 &
     &          dlaqr5,                                                 &
     &          dlar1v,                                                 &
     &          dlarf,                                                  &
     &          dlarfb,                                                 &
     &          dlarfg,                                                 &
     &          dlarft,                                                 &
     &          dlarfx,                                                 &
     &          dlarnv,                                                 &
     &          dlarra,                                                 &
     &          dlarrb,                                                 &
     &          dlarrc,                                                 &
     &          dlarrd,                                                 &
     &          dlarre,                                                 &
     &          dlarrf,                                                 &
     &          dlarrj,                                                 &
     &          dlarrk,                                                 &
     &          dlarrr,                                                 &
     &          dlarrv,                                                 &
     &          dlartg,                                                 &
     &          dlaruv,                                                 &
     &          dlas2,                                                  &
     &          dlascl,                                                 &
     &          dlasd0,                                                 &
     &          dlasd1,                                                 &
     &          dlasd2,                                                 &
     &          dlasd3,                                                 &
     &          dlasd4,                                                 &
     &          dlasd5,                                                 &
     &          dlasd6,                                                 &
     &          dlasd7,                                                 &
     &          dlasd8,                                                 &
     &          dlasda,                                                 &
     &          dlasdq,                                                 &
     &          dlasdt,                                                 &
     &          dlaset,                                                 &
     &          dlasq1,                                                 &
     &          dlasq2,                                                 &
     &          dlasq3,                                                 &
     &          dlasq4,                                                 &
     &          dlasq5,                                                 &
     &          dlasq6,                                                 &
     &          dlasr,                                                  &
     &          dlasrt,                                                 &
     &          dlassq,                                                 &
     &          dlasv2,                                                 &
     &          dlaswp,                                                 &
     &          dlasy2,                                                 &
     &          dlatrd,                                                 &
     &          dlatrs,                                                 &
     &          dopgtr,                                                 &
     &          dopmtr,                                                 &
     &          dorg2l,                                                 &
     &          dorg2r,                                                 &
     &          dorgbr,                                                 &
     &          dorghr,                                                 &
     &          dorgl2,                                                 &
     &          dorglq,                                                 &
     &          dorgql,                                                 &
     &          dorgqr,                                                 &
     &          dorgtr,                                                 &
     &          dorm2l,                                                 &
     &          dorm2r,                                                 &
     &          dormbr,                                                 &
     &          dormhr,                                                 &
     &          dorml2,                                                 &
     &          dormlq,                                                 &
     &          dormql,                                                 &
     &          dormqr,                                                 &
     &          dormtr,                                                 &
     &          dposv,                                                  &
     &          dpotrf,                                                 &
     &          dpotrf2,                                                &
     &          dpotrs,                                                 &
     &          dpptrf,                                                 &
     &          dpstf2,                                                 &
     &          dpstrf,                                                 &
     &          droundup_lwork,                                         &
     &          drscl,                                                  &
     &          dspev,                                                  &
     &          dspgst,                                                 &
     &          dspgv,                                                  &
     &          dsptrd,                                                 &
     &          dstebz,                                                 &
     &          dstedc,                                                 &
     &          dstein,                                                 &
     &          dstev,                                                  &
     &          dstemr,                                                 &
     &          dsteqr,                                                 &
     &          dsterf,                                                 &
     &          dstevr,                                                 &
     &          dsyev,                                                  &
     &          dsyevd,                                                 &
     &          dsyevr,                                                 &
     &          dsygs2,                                                 &
     &          dsygst,                                                 &
     &          dsygv,                                                  &
     &          dsyevx,                                                 &
     &          dsytd2,                                                 &
     &          dsytrd,                                                 &
     &          dtrevc3,                                                &
     &          dtrexc,                                                 &
     &          dtrsen,                                                 &
     &          dtrsyl,                                                 &
     &          dtrti2,                                                 &
     &          dtrtri,                                                 &
     &          dtrtrs,                                                 &
     &          ieeeck,                                                 &
     &          iladlc,                                                 &
     &          iladlr,                                                 &
     &          ilaenv,                                                 &
     &          ilazlc,                                                 &
     &          ilazlr,                                                 &
     &          iparam2stage,                                           &
     &          iparmq,                                                 &
     &          zbdsqr,                                                 &
     &          zdrot,                                                  &
     &          zgebd2,                                                 &
     &          zgebrd,                                                 &
     &          zgelq2,                                                 &
     &          zgelqf,                                                 &
     &          zgels,                                                  &
     &          zgeqr2,                                                 &
     &          zgeqrf,                                                 &
     &          zgesvd,                                                 &
     &          zheev,                                                  &
     &          zheevd,                                                 &
     &          zheevx,                                                 &
     &          zhetd2,                                                 &
     &          zhetrd,                                                 &
     &          zhpev,                                                  &
     &          zhptrd,                                                 &
     &          zlabrd,                                                 &
     &          zlacgv,                                                 &
     &          zlacpy,                                                 &
     &          zlacrm,                                                 &
     &          zladiv,                                                 &
     &          zlaed0,                                                 &
     &          zlaed7,                                                 &
     &          zlaed8,                                                 &
     &          zlange,                                                 &
     &          zlanhe,                                                 &
     &          zlanhp,                                                 &
     &          zlarf,                                                  &
     &          zlarfb,                                                 &
     &          zlarfg,                                                 &
     &          zlarft,                                                 &
     &          zlascl,                                                 &
     &          zlaset,                                                 &
     &          zlasr,                                                  &
     &          zlassq,                                                 &
     &          zlatrd,                                                 &
     &          zstedc,                                                 &
     &          zstein,                                                 &
     &          zsteqr,                                                 &
     &          ztrtrs,                                                 &
     &          zung2l,                                                 &
     &          zung2r,                                                 &
     &          zungql,                                                 &
     &          zungqr,                                                 &
     &          zunglq,                                                 &
     &          zungl2,                                                 &
     &          zungbr,                                                 &
     &          zungtr,                                                 &
     &          zunm2r,                                                 &
     &          zunm2l,                                                 &
     &          zunmqr,                                                 &
     &          zunmbr,                                                 &
     &          zunmql,                                                 &
     &          zunml2,                                                 &
     &          zunmlq,                                                 &
     &          zunmtr,                                                 &
     &          zupgtr

      contains

#     include "lapack.fh"

      end module LAPACK_MOD
