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

subroutine Get_MpProp(nPrim,nAtoms,nMltPl,D_p,ECENTX,ECENTY,ECENTZ,LNearestAtom,LFirstRun,LLumOrb)
! nOcOb,oNum,nOrb,oCof

use Index_Functions, only: iTri, nTri_Elem
use MPProp_globals, only: AtBoMltPl, AtBoMltPlCopy, AtMltPl, BondMat, Cor, CordMltPl, Frac, iAtPrTab, Labe, Method, MltPl, &
                          nAtomPBas, Qnuc
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: nPrim, nAtoms, nMltPl
real(kind=wp), intent(in) :: D_p(nTri_Elem(nPrim)), ECENTX(nTri_Elem(nPrim)), ECENTY(nTri_Elem(nPrim)), ECENTZ(nTri_Elem(nPrim)) !, oNum(nOrb), oCof(nBas,nPrim)
logical(kind=iwp), intent(in) :: LNearestAtom, LFirstRun, LLumOrb
integer(kind=iwp) :: i, iA, iComp, ij, il, iMltpl, ip, iPBas, iq, iStdout, j, jPBas, k, nA, nAB, nB, nl, np, nq
real(kind=wp) :: CorN(3), CorP(3), FracA, FracB, FracN, FracP, Qn, Qp, Qs, R, RA, RB, rnloveril, rnPoveriP, rnqoveriq, rsum, Rtot, &
                 Rwei, Smallest, sum_a, sum_b, xfac, xfac_a, xfac_b, yfac, yfac_a, yfac_b, zfac, zfac_a, zfac_b
integer(kind=iwp), allocatable :: iCompMat(:,:,:)
real(kind=wp), allocatable :: Qexp(:,:) !, DenMat(:,:)

call mma_allocate(iCompMat,[0,nMltPl],[0,nMltPl],[0,nMltPl],label='iCompMat')
call mma_allocate(Qexp,nPrim,nPrim,label='Qexp')
!call mma_allocate(DenMat,nPrim,nPrim,label='DenMat')

!                                                                      *
!***********************************************************************
!                                                                      *
! SOME KIND OF PROLOG

iStdout = u6
write(iStdOut,*)
if (LLumOrb) then
  write(iStdOut,*) ' Using the INPORB file'
  if (LFirstRun) then
    write(iStdOut,*) ' This is first run of Get_MpProp'
    !write(iStdOut,*)
    !if (Method == 'UHF-SCF') then
    !  write(iStdOut,*) ' Number of alpha electrons',nOcOB
    !else
    !  write(iStdOut,*) ' Occupation Number ',nOcOB
    !end if
    !write(iStdOut,*) ' Number of Orbitals' ,nOrb
  else
    write(iStdOut,*) ' Running Get_MpProp for the second time'
    !write(iStdOut,*)
    !write(iStdOut,*) ' Number beta electrons ',nOcOB
    !write(iStdOut,*) ' Number of Orbitals' ,nOrb
  end if
else
  write(iStdOut,*) ' Using the densities from a Molcas calculation'
end if
write(iStdOut,*)
! Set the variable that knows the component
do iMltpl=0,nMltPl
  iComp = 0
  do np=iMltpl,0,-1
    do nq=iMltpl-np,0,-1
      nl = iMltpl-np-nq
      iComp = iComp+1
      iCompMat(np,nq,nl) = iComp
    end do
  end do
end do
! Translate dipoles to the center for the quadrupoles
if (LFirstRun) then
  !do iMltpl=0,1
  ! An error written by me DH
  ij = 0
  do i=1,nPrim
    do j=1,i
      ij = ij+1
      do k=1,3
        MltPl(1)%A(ij,k) = MltPl(1)%A(ij,k)+(CordMltPl(k,0)-CordMltPl(k,2))*MltPl(0)%A(ij,1)
      end do
    end do
  end do
  CordMltPl(:,0) = CordMltPl(:,2)
  CordMltPl(:,1) = CordMltPl(:,2)
end if
!                                                                      *
!***********************************************************************
!                                                                      *
! GET THE DENSITY MATRIX
!
!if (LLumOrb) then
!  DenMat(:,:) = Zero
!  do K=1,nPrim
!    do L=1,K
!      do i=1,nOcOb
!        DenMat(K,L) = DenMat(K,L)+oNum(I)*oCof(I,K)*oCof(I,L)
!      end do
!      DenMat(L,K) = DenMat(K,L)
!    end do
!  end do
!else
!  KL = 0
!  do K=1,nPrim
!    do L=1,K
!      KL = KL+1
!      DenMat(L,K) = D_p(KL)
!      if (K /= L) then
!        DenMat(K,L) = DenMat(L,K)
!      end if
!    end do
!  end do
!end if
!                                                                      *
!***********************************************************************
!                                                                      *
! GET THE INTERACTION SITES
ij = 0
do i=1,nPrim
  do j=1,i
    ij = ij+1
    Qexp(i,j) = MltPl(0)%A(ij,1)*D_p(ij)
    Qexp(j,i) = Qexp(i,j)
  end do
end do

iA = -99
nAB = 0
do nA=1,nAtoms

  ! NOW SUM UP THE OTHER MULTIPOLE MOMENTS

  do iMltpl=0,nMltPl
    iComp = 0
    do np=iMltpl,0,-1
      do nq=iMltpl-np,0,-1
        nl = iMltpl-np-nq
        iComp = iComp+1
        rsum = Zero
        do ip=0,np
          call NoverP(np,ip,rnPoveriP)
          if (np == ip) then
            xfac = rnpoverip
          else
            xfac = rnPoveriP*(CordMltPl(1,ip)-Cor(1,nA,nA))**(np-ip)
          end if
          do iq=0,nq
            call NoverP(nq,iq,rnqoveriq)
            if (nq == iq) then
              yfac = rnqoveriq
            else
              yfac = rnqoveriq*(CordMltPl(2,iq)-Cor(2,nA,nA))**(nq-iq)
            end if
            do il=0,nl
              call NoverP(nl,il,rnloveril)
              if (nl == il) then
                zfac = rnloveril
              else
                zfac = rnloveril*(CordMltPl(3,il)-Cor(3,nA,nA))**(nl-il)
              end if
              if ((xfac == Zero) .or. (yfac == Zero) .or. (zfac == Zero)) cycle
              do iPBas=1,nAtomPBas(nA)
                i = iAtPrTab(iPBas,nA)
                do jPBas=1,nAtomPBas(nA)
                  ij = iTri(i,iAtPrTab(jPBas,nA))
                  rsum = rsum+xfac*yfac*zfac*D_p(ij)*MltPl(ip+iq+il)%A(ij,iCompMat(ip,iq,il))
                end do
              end do
            end do
          end do
        end do
        ! minus from the negative sign of the electron
        AtBoMltPl(iMltpl)%A(iComp,nTri_Elem(nA)) = AtBoMltPl(iMltpl)%A(iComp,nTri_Elem(nA))-rsum
        AtBoMltPlCopy(iMltpl)%A(iComp,nTri_Elem(nA)) = AtBoMltPl(iMltpl)%A(iComp,nTri_Elem(nA))
        AtMltPl(iMltPl)%A(iComp,nA) = AtMltPl(iMltPl)%A(iComp,nA)-rsum
      end do
    end do
  end do

  ! THE NUCLEAR CHARGE IS ADDED ON

  if (LFirstRun) then
    AtMltPl(0)%A(1,nA) = AtMltPl(0)%A(1,nA)+Qnuc(nA)
    AtBoMltPl(0)%A(1,nTri_Elem(nA)) = AtBoMltPl(0)%A(1,nTri_Elem(nA))+Qnuc(nA)
    AtBoMltPlCopy(0)%A(1,nTri_Elem(nA)) = AtBoMltPlCopy(0)%A(1,nTri_Elem(nA))+Qnuc(nA)
  end if

  do nB=1,nA-1
    nAB = nAB+1

    ! MULTIPOLE BETWEEN NA,NB

    Qp = Zero
    Qn = Zero
    CorP(:) = Zero
    CorN(:) = Zero
    do iPBas=1,nAtomPBas(NA)
      i = iAtPrTab(iPBas,NA)
      do jPBas=1,nAtomPBas(NB)
        j = iAtPrTab(jPBas,NB)
        ij = iTri(i,j)
        if (Qexp(i,j) > Zero) then
          Qp = Qp+Qexp(i,j)
          CorP(1) = CorP(1)+QEXP(I,J)*ECENTX(ij)
          CorP(2) = CorP(2)+QEXP(I,J)*ECENTY(ij)
          CorP(3) = CorP(3)+QEXP(I,J)*ECENTZ(ij)
        else
          Qn = Qn+Qexp(i,j)
          CorN(1) = CorN(1)+QEXP(I,J)*ECENTX(ij)
          CorN(2) = CorN(2)+QEXP(I,J)*ECENTY(ij)
          CorN(3) = CorN(3)+QEXP(I,J)*ECENTZ(ij)
        end if
      end do
    end do

    if (Qp /= Zero) CorP(:) = CorP(:)/Qp
    if (Qn /= Zero) CorN(:) = CorN(:)/Qn
    Qs = Qp-Qn
    if (Qs /= Zero) then
      FracP = Qp/Qs
      FracN = One-FracP
    else
      FracP = Zero
      FracN = Zero
    end if
    Cor(:,nA,nB) = CorP(:)*FracP+CorN(:)*FracN

    ! CALCULATE THE WEIGHT OF EACH ATOMIC CENTER BY A SIMPLE GEOMETRIC RATIO

    Rwei = sqrt((Cor(1,nA,nA)-Cor(1,nA,nB))**2+(Cor(2,nA,nA)-Cor(2,nA,nB))**2+(Cor(3,nA,nA)-Cor(3,nA,nB))**2)
    Rtot = sqrt((Cor(1,nA,nA)-Cor(1,nB,nB))**2+(Cor(2,nA,nA)-Cor(2,nB,nB))**2+(Cor(3,nA,nA)-Cor(3,nB,nB))**2)

    ! FRACTION OF MULTIPOLE EXPANSION TO BE RELATED TO THE PAIR ATOMS

    FracB = Rwei/Rtot
    FracA = One-FracB
    Frac(nA,nB) = FracA

    ! Find the closest atom
    if (LNearestAtom .and. (.not. BondMat(nA,nB))) then
      Smallest = huge(Smallest)
      do i=1,nAtoms
        R = sqrt((Cor(1,nA,nB)-Cor(1,i,i))**2+(Cor(2,nA,nB)-Cor(2,i,i))**2+(Cor(3,nA,nB)-Cor(3,i,i))**2)
        if (R < Smallest) then
          Smallest = R
          iA = i
        end if
      end do
      RA = sqrt((Cor(1,nA,nB)-Cor(1,nA,nA))**2+(Cor(2,nA,nB)-Cor(2,nA,nA))**2+(Cor(3,nA,nB)-Cor(3,nA,nA))**2)
      RB = sqrt((Cor(1,nA,nB)-Cor(1,nB,nB))**2+(Cor(2,nA,nB)-Cor(2,nB,nB))**2+(Cor(3,nA,nB)-Cor(3,nB,nB))**2)
      if (((iA /= nA) .and. (iA /= nB)) .and. ((Smallest < RA) .and. (Smallest < RB))) then
        iA = iA
        FracA = One
        FracB = Zero
        write(iStdOut,*)
        write(iStdOut,*) ' Moving bond between the atoms  ',Labe(nA),Labe(nB)
        write(iStdOut,*) ' to the atom                    ',Labe(iA)
        write(iStdOut,*)
      else
        iA = nA
      end if
    else
      iA = nA
    end if

    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! TRANSFORM THE MULTIPOLES TO BONDS AND ATOMS
    !
    ! Do multipoles

    do iMltpl=0,nMltPl
      iComp = 0
      do np=iMltpl,0,-1
        do nq=iMltpl-np,0,-1
          nl = iMltpl-np-nq
          iComp = iComp+1
          rsum = Zero
          do ip=0,np
            call NoverP(np,ip,rnPoveriP)
            if (np == ip) then
              xfac = rnpoverip
            else
              xfac = rnPoveriP*(CordMltPl(1,ip)-Cor(1,nA,nB))**(np-ip)
            end if
            do iq=0,nq
              call NoverP(nq,iq,rnqoveriq)
              if (nq == iq) then
                yfac = rnqoveriq
              else
                yfac = rnqoveriq*(CordMltPl(2,iq)-Cor(2,nA,nB))**(nq-iq)
              end if
              do il=0,nl
                call NoverP(nl,il,rnloveril)
                if (nl == il) then
                  zfac = rnloveril
                else
                  zfac = rnloveril*(CordMltPl(3,il)-Cor(3,nA,nB))**(nl-il)
                end if
                if ((xfac == Zero) .or. (yfac == Zero) .or. (zfac == Zero)) cycle
                do iPBas=1,nAtomPBas(nA)
                  i = iAtPrTab(iPBas,nA)
                  do jPBas=1,nAtomPBas(nB)
                    ij = iTri(i,iAtPrTab(jPBas,nB))
                    rsum = rsum+xfac*yfac*zfac*Two*D_p(ij)*MltPl(ip+iq+il)%A(ij,iCompMat(ip,iq,il))
                  end do
                end do
              end do
            end do
          end do
          ! minus from the negative sign of the electron
          AtBoMltPl(iMltpl)%A(iComp,nAB) = AtBoMltPl(iMltpl)%A(iComp,nAB)-rsum
          ! Copy the multipole arrays
          AtBoMltPlCopy(iMltpl)%A(iComp,nAB) = AtBoMltPl(iMltpl)%A(iComp,nAB)
        end do
      end do
    end do

    ! If one should move the bond to the closest atom iA would be equal to
    ! that otherwise iA should be equal to nA

    if (((Method == 'UHF-SCF') .and. (.not. LFirstRun)) .or. ((Method /= 'UHF-SCF') .and. LFirstRun)) then
      do iMltpl=0,nMltPl
        iComp = 0
        do np=iMltpl,0,-1
          do nq=iMltpl-np,0,-1
            nl = iMltpl-np-nq
            iComp = iComp+1
            sum_a = Zero
            sum_b = Zero
            do ip=0,np
              call NoverP(np,ip,rnPoveriP)
              if (np == ip) then
                xfac_a = rnPoveriP
                xfac_b = rnPoveriP
              else
                xfac_a = (Cor(1,nA,nB)-Cor(1,iA,iA))**(np-ip)*rnPoveriP
                xfac_b = (Cor(1,nA,nB)-Cor(1,nB,nB))**(np-ip)*rnPoveriP
              end if
              do iq=0,nq
                call NoverP(nq,iq,rnqoveriq)
                if (nq == iq) then
                  yfac_a = rnqoveriq
                  yfac_b = rnqoveriq
                else
                  yfac_a = (Cor(2,nA,nB)-Cor(2,iA,iA))**(nq-iq)*rnqoveriq
                  yfac_b = (Cor(2,nA,nB)-Cor(2,nB,nB))**(nq-iq)*rnqoveriq
                end if
                do il=0,nl
                  call NoverP(nl,il,rnloveril)
                  if (nl == il) then
                    zfac_a = rnloveril
                    zfac_b = rnloveril
                  else
                    zfac_a = (Cor(3,nA,nB)-Cor(3,iA,iA))**(nl-il)*rnloveril
                    zfac_b = (Cor(3,nA,nB)-Cor(3,nB,nB))**(nl-il)*rnloveril
                  end if
                  sum_a = sum_a+xfac_a*yfac_a*zfac_a*FracA*AtBoMltPl(ip+iq+il)%A(iCompMat(ip,iq,il),nAB)
                  sum_b = sum_b+xfac_b*yfac_b*zfac_b*FracB*AtBoMltPl(ip+iq+il)%A(iCompMat(ip,iq,il),nAB)
                end do
              end do
            end do
            if (BondMat(nA,nB)) then
              ! If bonding
              ! Do atoms
              AtMltPl(iMltpl)%A(iComp,iA) = AtMltPl(iMltpl)%A(iComp,iA)+sum_a
              AtMltPl(iMltpl)%A(iComp,nB) = AtMltPl(iMltpl)%A(iComp,nB)+sum_b
            else
              ! If not bonding
              ! Do atoms
              AtMltPl(iMltpl)%A(iComp,iA) = AtMltPl(iMltpl)%A(iComp,iA)+sum_a
              AtMltPl(iMltpl)%A(iComp,nB) = AtMltPl(iMltpl)%A(iComp,nB)+sum_b
              ! Do bonds
              AtBoMltPl(iMltpl)%A(iComp,nTri_Elem(iA)) = AtBoMltPl(iMltpl)%A(iComp,nTri_Elem(iA))+sum_a
              AtBoMltPl(iMltpl)%A(iComp,nTri_Elem(nB)) = AtBoMltPl(iMltpl)%A(iComp,nTri_Elem(nB))+sum_b
            end if
          end do
        end do
      end do
    end if
  end do
  nAB = nAB+1
end do

!call mma_deallocate(DenMat)
call mma_deallocate(Qexp)
call mma_deallocate(iCompMat)

end subroutine Get_MpProp
