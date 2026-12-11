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

subroutine lp_ar_coe_calcuvalue_wyb(idtu,isma,lri,lrj,nlp_value,lpcoe)

use gugaci_global, only: ibsm_ext, intind_iaqq, jb_sys, logic_dh, nlsm_ext, norb_dz, norb_ext, norb_inn, norb_number, value_lpext, &
                         vint_ci, voint, w0_sdplp, w0_sdplp25, w0g25
use Constants, only: Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: idtu, isma, lri, lrj, lpcoe(norb_dz+1:norb_inn)
integer(kind=iwp), intent(out) :: nlp_value
integer(kind=iwp) :: ia, ia0, icoe, idorb, idorbint, ilpvalue, intpos, intposbase, iorb, iorbs, ira, kcoe, lend, lra, lsta, m_ia, &
                     ndorb, next_sta, nocc, nsorb
real(kind=wp) :: tcoe, valuetmp

! idtu=25,26,28,25(43),46,51,100(in act_space)

next_sta = ibsm_ext(isma)-1
w0_sdplp25 = w0_sdplp*w0g25
ia0 = (lri-1)*norb_ext
!idorbint = lri*2-2
!intpos = intposbase+idorbint
ilpvalue = 0
!intposbase = intentry

if (idtu == 100) then
  lsta = lri
  lend = norb_inn
  do m_ia=1,nlsm_ext(isma)
    ira = m_ia+next_sta
    lra = norb_number(ira)
    valuetmp = voint(lri,lra)
    !valuetmp = Zero
    ia = ia0+ira
    intposbase = intind_iaqq(ia)
    do iorb=lsta,lend
      kcoe = lpcoe(iorb)
      call neoc(kcoe,nocc,tcoe)
      idorbint = (iorb-1)*2
      intpos = intposbase+idorbint
      valuetmp = valuetmp+nocc*(vint_ci(intpos+1)+tcoe*vint_ci(intpos))
      !wl = wl+neoc(k)*vlop0*(vint(list+2)+coe(k)*vint(list+1))
    end do
    ilpvalue = ilpvalue+1
    value_lpext(ilpvalue) = w0_sdplp25*valuetmp
  end do
  nlp_value = nlsm_ext(isma)
  return
end if

if (idtu == 51) then
  ndorb = norb_dz-lri
  do m_ia=1,nlsm_ext(isma)
    ira = m_ia+next_sta
    lra = norb_number(ira)
    valuetmp = voint(lri,lra)
    !valuetmp = Zero
    ia = ia0+ira
    intposbase = intind_iaqq(ia)
    idorbint = -2
    if (logic_dh) then
      idorbint = lri*2-2
      intpos = intposbase+idorbint
      valuetmp = valuetmp+vint_ci(intpos)
      do idorb=1,ndorb
        idorbint = idorbint+2
        intpos = intposbase+idorbint
        valuetmp = valuetmp+Two*vint_ci(intpos+1)-vint_ci(intpos)
      end do
    end if
    iorbs = max(norb_dz+1,lri)
    do iorb=iorbs,norb_inn
      kcoe = lpcoe(iorb)
      call neoc(kcoe,nocc,tcoe)
      idorbint = iorb*2-2
      intpos = intposbase+idorbint
      valuetmp = valuetmp+nocc*(vint_ci(intpos+1)+tcoe*vint_ci(intpos))
      !wl = wl+neoc(k)*vlop0*(vint(list+2)+coe(k)*vint(list+1))
    end do
    ilpvalue = ilpvalue+1
    value_lpext(ilpvalue) = w0_sdplp25*valuetmp
  end do
  nlp_value = nlsm_ext(isma)
  return
end if

if ((idtu == 25) .or. (idtu == 43)) then
  do m_ia=1,nlsm_ext(isma)
    ira = m_ia+next_sta
    lra = norb_number(ira)
    valuetmp = voint(lri,lra)
    !valuetmp = Zero
    ia = ia0+ira
    intposbase = intind_iaqq(ia)
    idorbint = lri*2-2
    intpos = intposbase+idorbint
    valuetmp = valuetmp+vint_ci(intpos)
    do idorb=lri+1,norb_dz
      idorbint = idorbint+2
      intpos = intposbase+idorbint
      valuetmp = valuetmp+Two*vint_ci(intpos+1)-vint_ci(intpos)
    end do
    iorbs = max(norb_dz+1,lri)
    do iorb=iorbs,norb_inn
      kcoe = lpcoe(iorb)
      call neoc(kcoe,nocc,tcoe)
      idorbint = iorb*2-2
      intpos = intposbase+idorbint
      valuetmp = valuetmp+nocc*(vint_ci(intpos+1)+tcoe*vint_ci(intpos))
      !wl = wl+neoc(k)*vlop0*(vint(list+2)+coe(k)*vint(list+1))
    end do
    ilpvalue = ilpvalue+1
    value_lpext(ilpvalue) = w0_sdplp25*valuetmp
  end do
  nlp_value = nlsm_ext(isma)
  return
end if

if (idtu == 26) then
  ndorb = norb_dz-lri
  do m_ia=1,nlsm_ext(isma)
    ira = m_ia+next_sta
    lra = norb_number(ira)
    valuetmp = voint(lri,lra)              !310
    ia = ia0+ira
    intposbase = intind_iaqq(ia)
    idorbint = lri*2-2
    if (logic_dh) then
      do idorb=1,ndorb
        idorbint = idorbint+2
        intpos = intposbase+idorbint
        valuetmp = valuetmp+Two*vint_ci(intpos+1)-vint_ci(intpos)
      end do
    end if
    do iorb=norb_dz+1,norb_inn
      kcoe = lpcoe(iorb)
      call neoc(kcoe,nocc,tcoe)
      idorbint = idorbint+2
      intpos = intposbase+idorbint
      valuetmp = valuetmp+nocc*(vint_ci(intpos+1)+tcoe*vint_ci(intpos))
      !wl = wl+neoc(k)*vlop0*(vint(list+2)+coe(k)*vint(list+1))
    end do

    ilpvalue = ilpvalue+1
    value_lpext(ilpvalue) = w0_sdplp25*valuetmp
  end do
  nlp_value = nlsm_ext(isma)
  return
end if

if ((idtu == 28) .or. (idtu == 46)) then
  nsorb = 1
  ndorb = norb_dz-lri-1
  if (ndorb > 0) nsorb = 1
  if (idtu == 28) then
    icoe = -(jb_sys+2)
  else !if (idtu == 46)
    icoe = 0
  end if
  do m_ia=1,nlsm_ext(isma)
    ira = m_ia+next_sta
    lra = norb_number(ira)
    ia = ia0+ira
    intposbase = intind_iaqq(ia)
    idorbint = lri*2-2
    intpos = intposbase+idorbint
    valuetmp = voint(lri,lra)+vint_ci(intpos)        ! 310+710
    if (nsorb > 0) then
      do iorb=lri+1,norb_dz
        idorbint = idorbint+2
        intpos = intposbase+idorbint
        if (iorb == lrj) valuetmp = valuetmp+vint_ci(intpos+1)+icoe*vint_ci(intpos)
        if (iorb /= lrj) valuetmp = valuetmp+Two*vint_ci(intpos+1)-vint_ci(intpos)
      end do
    end if
    do iorb=norb_dz+1,norb_inn
      kcoe = lpcoe(iorb)
      call neoc(kcoe,nocc,tcoe)
      idorbint = idorbint+2
      intpos = intposbase+idorbint
      valuetmp = valuetmp+nocc*(vint_ci(intpos+1)+tcoe*vint_ci(intpos))
      !wl = wl+neoc(k)*vlop0*(vint(list+2)+coe(k)*vint(list+1))
    end do

    ilpvalue = ilpvalue+1
    value_lpext(ilpvalue) = w0_sdplp25*valuetmp
    intposbase = intposbase+norb_inn*2
  end do
  nlp_value = nlsm_ext(isma)
  return
end if

if ((idtu == 57) .or. (idtu == 29)) then
  nsorb = 1
  ndorb = norb_dz-lri-1
  if (ndorb > 0) nsorb = 1
  if (idtu == 29) then
    icoe = jb_sys
  else !if (idtu == 57)
    icoe = -1
  end if
  do m_ia=1,nlsm_ext(isma)
    ira = m_ia+next_sta
    lra = norb_number(ira)
    ia = ia0+ira
    intposbase = intind_iaqq(ia)
    idorbint = lri*2-2
    intpos = intposbase+idorbint
    valuetmp = voint(lri,lra)+vint_ci(intpos)        ! 310+710
    if (nsorb > 0) then
      do iorb=lri+1,norb_dz
        idorbint = idorbint+2
        intpos = intposbase+idorbint
        if (iorb == lrj) valuetmp = valuetmp+vint_ci(intpos+1)+icoe*vint_ci(intpos)
        if (iorb /= lrj) valuetmp = valuetmp+Two*vint_ci(intpos+1)-vint_ci(intpos)
      end do
    end if
    do iorb=norb_dz+1,norb_inn
      kcoe = lpcoe(iorb)
      call neoc(kcoe,nocc,tcoe)
      idorbint = idorbint+2
      intpos = intposbase+idorbint
      valuetmp = valuetmp+nocc*(vint_ci(intpos+1)+tcoe*vint_ci(intpos))
      !wl = wl+neoc(k)*vlop0*(vint(list+2)+coe(k)*vint(list+1))
    end do

    ilpvalue = ilpvalue+1
    value_lpext(ilpvalue) = w0_sdplp25*valuetmp
    intposbase = intposbase+norb_inn*2
  end do
  nlp_value = nlsm_ext(isma)
  return
end if
!=======================================================================
if ((idtu == 55) .or. (idtu == 73)) then    !(11)(23)=55 (11)(13)=75
  do m_ia=1,nlsm_ext(isma)
    ira = m_ia+next_sta
    lra = norb_number(ira)
    valuetmp = voint(lri,lra)
    !valuetmp = Zero
    ia = ia0+ira
    intposbase = intind_iaqq(ia)
    idorbint = lri*2-2
    intpos = intposbase+idorbint
    valuetmp = valuetmp+vint_ci(intpos)
    do idorb=lri+1,norb_dz
      idorbint = idorbint+2
      intpos = intposbase+idorbint
      valuetmp = valuetmp+Two*vint_ci(intpos+1)-vint_ci(intpos)
    end do
    iorbs = max(norb_dz+1,lri)
    do iorb=iorbs,norb_inn
      kcoe = lpcoe(iorb)
      call neoc(kcoe,nocc,tcoe)
      idorbint = iorb*2-2
      intpos = intposbase+idorbint
      valuetmp = valuetmp+nocc*(vint_ci(intpos+1)+tcoe*vint_ci(intpos))
      !wl = wl+neoc(k)*vlop0*(vint(list+2)+coe(k)*vint(list+1))
    end do
    ilpvalue = ilpvalue+1
    value_lpext(ilpvalue) = w0_sdplp25*valuetmp
  end do
  nlp_value = nlsm_ext(isma)
  return
end if

end subroutine lp_ar_coe_calcuvalue_wyb
