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

subroutine lp_ar_coe_calcuvalue_G(idtu,isma,lri,lrj,nlp_value,lpcoe,nlp_value1)

use gugaci_global, only: ibsm_ext, ican_a, index_lpext3, index_lpext4, index_lpext5, jb_sys, logic_dh, nlsm_ext, norb_dz, &
                         norb_inn, norb_number, value_lpext3, value_lpext4, value_lpext5, w0_sdplp, w0_sdplp25, w0g25
use Constants, only: Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: idtu, isma, lri, lrj, lpcoe(norb_dz+1:norb_inn)
integer(kind=iwp), intent(out) :: nlp_value, nlp_value1
integer(kind=iwp) :: icoe, idorb, ilpvalue, ilpvalue1, iorb, iorbs, ira, kcoe, lend, lra, lsta, m_ia, ndorb, next_sta, nia, nocc, &
                     nsorb, nxo
real(kind=wp) :: tcoe

next_sta = ibsm_ext(isma)-1
w0_sdplp25 = w0_sdplp*w0g25
ilpvalue = 0

if (idtu == 100) then
  lsta = lri
  lend = norb_inn
  ilpvalue1 = 0
  do m_ia=1,nlsm_ext(isma)
    ira = m_ia+next_sta
    lra = norb_number(ira)
    NIA = ICAN_A(LRA)+LRI
    ilpvalue = ilpvalue+1
    index_lpext5(ilpvalue) = NIA
    value_lpext5(ilpvalue) = w0_sdplp25

    ilpvalue1 = 0
    do iorb=lsta,lend
      KCOE = lpcoe(iorb)
      call NEOC(KCOE,NOCC,TCOE)

      ilpvalue1 = ilpvalue1+1
      call TRANS_IJKL_INTPOS(LRA,iorb,LRI,iorb,NXO)
      index_lpext3(ilpvalue,ilpvalue1) = NXO
      value_lpext3(ilpvalue,ilpvalue1) = w0_sdplp25*nocc*tcoe
      call TRANS_IJKL_INTPOS(LRA,LRI,iorb,iorb,NXO)
      index_lpext4(ilpvalue,ilpvalue1) = NXO
      value_lpext4(ilpvalue,ilpvalue1) = w0_sdplp25*nocc

    end do
  end do
  nlp_value = nlsm_ext(isma)
  nlp_value1 = ilpvalue1
  return
end if

if (idtu == 51) then
  lsta = lri
  lend = norb_DZ
  ilpvalue1 = 0
  do m_ia=1,nlsm_ext(isma)
    ira = m_ia+next_sta
    lra = norb_number(ira)
    NIA = ICAN_A(LRA)+LRI
    ilpvalue = ilpvalue+1
    index_lpext5(ilpvalue) = NIA
    value_lpext5(ilpvalue) = w0_sdplp25

    ilpvalue1 = 0
    if (LOGIC_DH) then
      ilpvalue1 = ilpvalue1+1
      call TRANS_IJKL_INTPOS(LRA,LRI,LRI,LRI,NXO)
      index_lpext3(ilpvalue,ilpvalue1) = NXO
      value_lpext3(ilpvalue,ilpvalue1) = w0_sdplp25
      index_lpext4(ilpvalue,ilpvalue1) = 0

      do idorb=lsta+1,lend
        ilpvalue1 = ilpvalue1+1
        call TRANS_IJKL_INTPOS(LRA,idorb,LRI,idorb,NXO)
        index_lpext3(ilpvalue,ilpvalue1) = NXO
        value_lpext3(ilpvalue,ilpvalue1) = -w0_sdplp25
        call TRANS_IJKL_INTPOS(LRA,LRI,idorb,idorb,NXO)
        index_lpext4(ilpvalue,ilpvalue1) = NXO
        value_lpext4(ilpvalue,ilpvalue1) = w0_sdplp25*Two

      end do
    end if
    iorbs = max(norb_dz+1,lri)
    do iorb=iorbs,norb_inn
      Kcoe = lpcoe(iorb)
      call NEOC(KCOE,NOCC,TCOE)
      ilpvalue1 = ilpvalue1+1
      call TRANS_IJKL_INTPOS(LRA,iorb,LRI,iorb,NXO)
      index_lpext3(ilpvalue,ilpvalue1) = NXO
      value_lpext3(ilpvalue,ilpvalue1) = w0_sdplp25*nocc*tcoe
      call TRANS_IJKL_INTPOS(LRA,LRI,iorb,iorb,NXO)
      index_lpext4(ilpvalue,ilpvalue1) = NXO
      value_lpext4(ilpvalue,ilpvalue1) = w0_sdplp25*nocc
    end do
  end do
  nlp_value = nlsm_ext(isma)
  nlp_value1 = ilpvalue1
  return
end if

if ((idtu == 25) .or. (idtu == 43)) then
  ilpvalue1 = 0
  do m_ia=1,nlsm_ext(isma)
    ira = m_ia+next_sta
    lra = norb_number(ira)
    NIA = ICAN_A(LRA)+LRI
    ilpvalue = ilpvalue+1
    index_lpext5(ilpvalue) = NIA
    value_lpext5(ilpvalue) = w0_sdplp25

    ilpvalue1 = 0

    ilpvalue1 = ilpvalue1+1
    call TRANS_IJKL_INTPOS(LRA,LRI,LRI,LRI,NXO)
    index_lpext3(ilpvalue,ilpvalue1) = NXO
    value_lpext3(ilpvalue,ilpvalue1) = w0_sdplp25
    index_lpext4(ilpvalue,ilpvalue1) = 0

    do idorb=lri+1,norb_dz
      ilpvalue1 = ilpvalue1+1
      call TRANS_IJKL_INTPOS(LRA,idorb,LRI,idorb,NXO)
      index_lpext3(ilpvalue,ilpvalue1) = NXO
      value_lpext3(ilpvalue,ilpvalue1) = -w0_sdplp25
      call TRANS_IJKL_INTPOS(LRA,LRI,idorb,idorb,NXO)
      index_lpext4(ilpvalue,ilpvalue1) = NXO
      value_lpext4(ilpvalue,ilpvalue1) = w0_sdplp25*Two
    end do
    iorbs = max(norb_dz+1,lri)
    do iorb=iorbs,norb_inn
      Kcoe = lpcoe(iorb)
      call NEOC(KCOE,NOCC,TCOE)
      ilpvalue1 = ilpvalue1+1
      call TRANS_IJKL_INTPOS(LRA,iorb,LRI,iorb,NXO)
      index_lpext3(ilpvalue,ilpvalue1) = NXO
      value_lpext3(ilpvalue,ilpvalue1) = w0_sdplp25*nocc*tcoe
      call TRANS_IJKL_INTPOS(LRA,LRI,iorb,iorb,NXO)
      index_lpext4(ilpvalue,ilpvalue1) = NXO
      value_lpext4(ilpvalue,ilpvalue1) = w0_sdplp25*nocc
    end do
  end do
  nlp_value = nlsm_ext(isma)
  nlp_value1 = ilpvalue1
  return
end if

if (idtu == 26) then
  lsta = lri
  lend = norb_DZ
  ilpvalue1 = 0
  do m_ia=1,nlsm_ext(isma)
    ira = m_ia+next_sta
    lra = norb_number(ira)
    NIA = ICAN_A(LRA)+LRI
    ilpvalue = ilpvalue+1
    index_lpext5(ilpvalue) = NIA
    value_lpext5(ilpvalue) = w0_sdplp25

    ilpvalue1 = 0

    if (LOGIC_DH) then
      do idorb=lsta+1,lend
        ilpvalue1 = ilpvalue1+1
        call TRANS_IJKL_INTPOS(LRA,idorb,LRI,idorb,NXO)
        index_lpext3(ilpvalue,ilpvalue1) = NXO
        value_lpext3(ilpvalue,ilpvalue1) = -w0_sdplp25
        call TRANS_IJKL_INTPOS(LRA,LRI,idorb,idorb,NXO)
        index_lpext4(ilpvalue,ilpvalue1) = NXO
        value_lpext4(ilpvalue,ilpvalue1) = w0_sdplp25*Two
      end do
    end if
    do iorb=norb_dz+1,norb_inn
      Kcoe = lpcoe(iorb)
      call NEOC(KCOE,NOCC,TCOE)
      ilpvalue1 = ilpvalue1+1
      call TRANS_IJKL_INTPOS(LRA,iorb,LRI,iorb,NXO)
      index_lpext3(ilpvalue,ilpvalue1) = NXO
      value_lpext3(ilpvalue,ilpvalue1) = w0_sdplp25*nocc*tcoe
      call TRANS_IJKL_INTPOS(LRA,LRI,iorb,iorb,NXO)
      index_lpext4(ilpvalue,ilpvalue1) = NXO
      value_lpext4(ilpvalue,ilpvalue1) = w0_sdplp25*nocc
    end do
  end do
  nlp_value = nlsm_ext(isma)
  nlp_value1 = ilpvalue1
  return
end if
if ((idtu == 28) .or. (idtu == 46)) then
  nsorb = 1
  ndorb = norb_DZ-lri-1
  icoe = 0
  if (ndorb > 0) nsorb = 1
  if (idtu == 28) icoe = -(JB_SYS+2)
  if (idtu == 46) icoe = 0
  ilpvalue1 = 0
  do m_ia=1,nlsm_ext(isma)
    ira = m_ia+next_sta
    lra = norb_number(ira)
    NIA = ICAN_A(LRA)+LRI
    ilpvalue = ilpvalue+1
    index_lpext5(ilpvalue) = NIA
    value_lpext5(ilpvalue) = w0_sdplp25

    ilpvalue1 = 0

    ilpvalue1 = ilpvalue1+1
    call TRANS_IJKL_INTPOS(LRA,LRI,LRI,LRI,NXO)
    index_lpext3(ilpvalue,ilpvalue1) = NXO
    value_lpext3(ilpvalue,ilpvalue1) = w0_sdplp25
    index_lpext4(ilpvalue,ilpvalue1) = 0

    if (nsorb > 0) then
      do iorb=lri+1,norb_dz
        if (iorb == lrj) then
          ilpvalue1 = ilpvalue1+1
          call TRANS_IJKL_INTPOS(LRA,iorb,LRI,iorb,NXO)
          index_lpext3(ilpvalue,ilpvalue1) = NXO
          value_lpext3(ilpvalue,ilpvalue1) = w0_sdplp25*icoe
          call TRANS_IJKL_INTPOS(LRA,LRI,iorb,iorb,NXO)
          index_lpext4(ilpvalue,ilpvalue1) = NXO
          value_lpext4(ilpvalue,ilpvalue1) = w0_sdplp25
        end if
        if (iorb /= lrj) then
          ilpvalue1 = ilpvalue1+1
          call TRANS_IJKL_INTPOS(LRA,iorb,LRI,iorb,NXO)
          index_lpext3(ilpvalue,ilpvalue1) = NXO
          value_lpext3(ilpvalue,ilpvalue1) = -w0_sdplp25
          call TRANS_IJKL_INTPOS(LRA,LRI,iorb,iorb,NXO)
          index_lpext4(ilpvalue,ilpvalue1) = NXO
          value_lpext4(ilpvalue,ilpvalue1) = w0_sdplp25*Two
        end if
      end do
    end if
    do iorb=norb_dz+1,norb_inn
      Kcoe = lpcoe(iorb)
      call NEOC(KCOE,NOCC,TCOE)
      ilpvalue1 = ilpvalue1+1
      call TRANS_IJKL_INTPOS(LRA,iorb,LRI,iorb,NXO)
      index_lpext3(ilpvalue,ilpvalue1) = NXO
      value_lpext3(ilpvalue,ilpvalue1) = w0_sdplp25*nocc*tcoe
      call TRANS_IJKL_INTPOS(LRA,LRI,iorb,iorb,NXO)
      index_lpext4(ilpvalue,ilpvalue1) = NXO
      value_lpext4(ilpvalue,ilpvalue1) = w0_sdplp25*nocc
    end do
  end do
  nlp_value = nlsm_ext(isma)
  nlp_value1 = ilpvalue1
  return
end if
if ((idtu == 57) .or. (idtu == 29)) then
  nsorb = 1
  ndorb = norb_DZ-lri-1
  if (ndorb > 0) nsorb = 1
  if (idtu == 29) then
    icoe = JB_SYS
  else ! if (idtu == 57)
    icoe = -1
  end if
  ilpvalue1 = 0
  do m_ia=1,nlsm_ext(isma)
    ira = m_ia+next_sta
    lra = norb_number(ira)
    NIA = ICAN_A(LRA)+LRI
    ilpvalue = ilpvalue+1
    index_lpext5(ilpvalue) = NIA
    value_lpext5(ilpvalue) = w0_sdplp25

    ilpvalue1 = 0

    ilpvalue1 = ilpvalue1+1
    call TRANS_IJKL_INTPOS(LRA,LRI,LRI,LRI,NXO)
    index_lpext3(ilpvalue,ilpvalue1) = NXO
    value_lpext3(ilpvalue,ilpvalue1) = w0_sdplp25
    index_lpext4(ilpvalue,ilpvalue1) = 0

    if (nsorb > 0) then
      do iorb=lri+1,norb_dz
        if (iorb == lrj) then
          ilpvalue1 = ilpvalue1+1
          call TRANS_IJKL_INTPOS(LRA,iorb,LRI,iorb,NXO)
          index_lpext3(ilpvalue,ilpvalue1) = NXO
          value_lpext3(ilpvalue,ilpvalue1) = w0_sdplp25*icoe
          call TRANS_IJKL_INTPOS(LRA,LRI,iorb,iorb,NXO)
          index_lpext4(ilpvalue,ilpvalue1) = NXO
          value_lpext4(ilpvalue,ilpvalue1) = w0_sdplp25
        end if
        if (iorb /= lrj) then
          ilpvalue1 = ilpvalue1+1
          call TRANS_IJKL_INTPOS(LRA,iorb,LRI,iorb,NXO)
          index_lpext3(ilpvalue,ilpvalue1) = NXO
          value_lpext3(ilpvalue,ilpvalue1) = -w0_sdplp25
          call TRANS_IJKL_INTPOS(LRA,LRI,iorb,iorb,NXO)
          index_lpext4(ilpvalue,ilpvalue1) = NXO
          value_lpext4(ilpvalue,ilpvalue1) = w0_sdplp25*Two
        end if
      end do
    end if

    do iorb=norb_dz+1,norb_inn
      Kcoe = lpcoe(iorb)
      call NEOC(KCOE,NOCC,TCOE)
      ilpvalue1 = ilpvalue1+1
      call TRANS_IJKL_INTPOS(LRA,iorb,LRI,iorb,NXO)
      index_lpext3(ilpvalue,ilpvalue1) = NXO
      value_lpext3(ilpvalue,ilpvalue1) = w0_sdplp25*nocc*tcoe
      call TRANS_IJKL_INTPOS(LRA,LRI,iorb,iorb,NXO)
      index_lpext4(ilpvalue,ilpvalue1) = NXO
      value_lpext4(ilpvalue,ilpvalue1) = w0_sdplp25*nocc
    end do
  end do
  nlp_value = nlsm_ext(isma)
  nlp_value1 = ilpvalue1
  return
end if
!=======================================================================
if ((idtu == 55) .or. (idtu == 73)) then    !(11)(23)=55 (11)(13)=75
  ilpvalue1 = 0
  do m_ia=1,nlsm_ext(isma)
    ira = m_ia+next_sta
    lra = norb_number(ira)
    NIA = ICAN_A(LRA)+LRI
    ilpvalue = ilpvalue+1
    index_lpext5(ilpvalue) = NIA
    value_lpext5(ilpvalue) = w0_sdplp25

    ilpvalue1 = 0

    ilpvalue1 = ilpvalue1+1
    call TRANS_IJKL_INTPOS(LRA,LRI,LRI,LRI,NXO)
    index_lpext3(ilpvalue,ilpvalue1) = NXO
    value_lpext3(ilpvalue,ilpvalue1) = w0_sdplp25
    index_lpext4(ilpvalue,ilpvalue1) = 0
    do idorb=lri+1,norb_dz
      ilpvalue1 = ilpvalue1+1
      call TRANS_IJKL_INTPOS(LRA,idorb,LRI,idorb,NXO)
      index_lpext3(ilpvalue,ilpvalue1) = NXO
      value_lpext3(ilpvalue,ilpvalue1) = -w0_sdplp25
      call TRANS_IJKL_INTPOS(LRA,LRI,idorb,idorb,NXO)
      index_lpext4(ilpvalue,ilpvalue1) = NXO
      value_lpext4(ilpvalue,ilpvalue1) = w0_sdplp25*Two
    end do
    iorbs = max(norb_dz+1,lri)
    do iorb=iorbs,norb_inn
      Kcoe = lpcoe(iorb)
      call NEOC(KCOE,NOCC,TCOE)
      ilpvalue1 = ilpvalue1+1
      call TRANS_IJKL_INTPOS(LRA,iorb,LRI,iorb,NXO)
      index_lpext3(ilpvalue,ilpvalue1) = NXO
      value_lpext3(ilpvalue,ilpvalue1) = w0_sdplp25*nocc*tcoe
      call TRANS_IJKL_INTPOS(LRA,LRI,iorb,iorb,NXO)
      index_lpext4(ilpvalue,ilpvalue1) = NXO
      value_lpext4(ilpvalue,ilpvalue1) = w0_sdplp25*nocc
    end do
  end do
  nlp_value = nlsm_ext(isma)
  nlp_value1 = ilpvalue1
  return
end if

end subroutine lp_ar_coe_calcuvalue_G
