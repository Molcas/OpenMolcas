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
! Copyright (C) 2009, Bingbing Suo                                     *
!***********************************************************************

subroutine determine_para_array_for_int1ind()

use gugaci_global, only: ng_sm, ngw2, ngw3, nlsm_ext, norb_ext
use Symmetry_Info, only: Mul
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: isma, ismab, ismabc, ismb, ismc, nintcount, numa, numb, numc, numint

do ismabc=1,ng_sm
  nintcount = 0
  do ismc=1,ng_sm
    ismab = Mul(ismabc,ismc)
    numc = nlsm_ext(ismc)
    do ismb=1,ismc
      isma = Mul(ismab,ismb)
      if (isma > ismb) cycle
      numb = nlsm_ext(ismb)
      numa = nlsm_ext(isma)
      numint = 0
      if (isma == ismc) then         !aaa
        !numint = numa-2+ip2(numb-1)+ip3(numc)
        if (numb > 1) numint = numa-2+ngw2(numb-1)+ngw3(numc)
      else if (isma == ismb) then      !aac
        !numint = (numa-1+ip2(numb))*numc
        if (numb > 0) then
          if ((numa-1+ngw2(numb)) > 0) numint = (numa-1+ngw2(numb))*numc
        end if
      else if (ismb == ismc) then      !acc
        !numint = (numb-1+ip2(numc))*numa
        if (numc > 0) then
          if ((numb-1+ngw2(numc)) > 0) numint = (numb-1+ngw2(numc))*numa
        end if
      else                        !abc
        numint = numa*numb*numc
      end if
      if (numint <= 0) cycle            !severe_new_error
      numint = numint*3
      nintcount = nintcount+numint
    end do
  end do
  numint = nlsm_ext(ismabc)*norb_ext*2
  nintcount = nintcount+numint
  numint = nlsm_ext(ismabc)
end do

end subroutine determine_para_array_for_int1ind
