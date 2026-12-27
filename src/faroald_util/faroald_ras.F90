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
! Copyright (C) 2026, Roland Lindh                                     *
!***********************************************************************

#include "compiler_features.h"

module Faroald_RAS
! String-driven RAS/GAS for Faroald (Olsen et al., J. Chem. Phys. 89, 2185
! (1988)): the alpha and beta strings are grouped in occupation classes
! (n_1,..,n_np), the numbers of electrons in the partitions (RAS1/2/3, or
! the GAS spaces); the CI vector holds only the blocks (alpha class, beta
! class) of the space, where the partitions 1..k hold ras_mn(k) to
! ras_mx(k) electrons. No string or determinant outside the space is ever
! addressed.
!
! The orbitals are those of Faroald, the levels of the split graph,
! partition by partition (contiguous bit ranges ras_pos(k)+1..
! ras_pos(k)+ras_o(k)). Within a class a string is addressed by the
! lexical ranks of its substrings, the first partition fastest. The
! element of determinant
! |alpha beta> is that of Faroald's determinant matrix psi(ia,ib), same
! phase convention; block (ca,cb) is stored column-major, na(ca) x nb(cb).
!
! H = sum_tu h_tu E_tu + 1/2 sum_tuvx g_tuvx (E_tu E_vx - delta_uv E_tx),
! g_tuvx = (tu|vx), is applied as
!   same spin:     sum_tu h_tu a+_t a_u
!                  + sum_{t>v,u>x} (g_tuvx-g_txvu) a+_t a+_v a_x a_u
!   opposite spin: sum_tuvx g_tuvx a+_ta a_ua a+_vb a_xb
! so that no intermediate string outside the RAS space is needed.
!
! A CAS space is the special case of one partition (one class per spin).
!
! Vectors of every symmetry (determinants sym(alpha) x sym(beta) = isym)
! share the strings and the excitation lists; blk_sym(:,:,isym) gives their
! block offsets. The operators of sigma and of the transition densities
! between symmetries iC and iS have the symmetry iC x iS: the pairs (p,q)
! of that symmetry (exs_off segments), the same-spin double excitations of
! that symmetry (dx for the totally symmetric ones, dxo for one other,
! built on demand), and in the alpha-beta parts the orbital symmetries
! follow from those of the strings.
!
! Singlets (spin_flip, Faro_nela = Faro_nelb, M_S = S = 0): the vectors are
! symmetric under the exchange of the alpha and beta strings,
! C(Ia,Ib) = C(Ib,Ia) (Faroald's phase convention, as in Faro_sigma_update).
! Then the alpha and beta strings are the same, block (ga,gb) is the
! transpose of block (gb,ga), and sigma = X + X^T with X = the beta-beta
! part plus half of the alpha-beta part (pairs tu >= vx of
! g_tuvx a+_ta a_ua a+_vb a_xb, tu = vx with weight 1/2); the alpha-alpha
! density equals the beta-beta one and the spin density is zero.

#ifdef _CUDA_BLAS_
use, intrinsic :: iso_c_binding, only: c_int64_t
use Faroald_CUDA_Interface, only: faro_cuda_ab_pdm2, faro_cuda_ab_sigma, faro_cuda_release, faro_cuda_setup, faro_cuda_ss_pdm2, &
                                  faro_cuda_ss_sigma
#endif
use Faroald_SecQuant, only: Faro_ann, Faro_ann2, Faro_Binom, Faro_cre, Faro_cre2, Faro_ex1, Faro_fase, Faro_lex_init, &
                            Faro_lex_next, Faro_lexrank
use Symmetry_Info, only: Mul
use Molcas, only: MxGAS
! with CUDA, dgemm_ of the generic wrapper may go to cuBLAS (fortran_thunking,
! which returns without C when its allocation fails); the CPU work of Faroald
! stays on the CPU. Interim: to go when blas_wrappers is fixed.
#ifdef _CUDA_BLAS_
use BLAS_wrappers, only: dgemm_ => dgemm_cpu_, dnrm2_
#else
use BLAS_wrappers, only: dgemm_, dnrm2_
#endif
use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
use Constants, only: Zero, One, Two, Three, Eight, Half
use Definitions, only: wp, iwp, u6

implicit none
private

! same-spin double excitations J = a+_t a+_v a_x a_u I (t > v, u > x) with
! sym(t) x sym(u) x sym(v) x sym(x) = sym: entries off(I)+1..off(I+1): J,
! sign, (t,u,v,x) packed (pack4); has = .false. if they did not fit in
! memory (generated on the fly); sym = 0 not set up
type dex_list
  logical(kind=iwp) :: has = .false.
  integer(kind=iwp) :: n = 0, sym = 0
  integer(kind=iwp), allocatable :: off(:), j(:), sgn(:), tuvx(:)
end type dex_list

type ras_spin
  integer(kind=iwp) :: nel = 0, nocc = 0, ncls = 0, nstr = 0, nex = 0
  ! occupation classes: electrons in the partitions, numbers of substrings,
  ! number of strings and offset in the rank order (0-based); occ_skey
  ! the packed occupations (occ_key) sorted, occ_sidx their classes
  integer(kind=iwp), allocatable :: occ_n(:,:), occ_cnt(:,:), occ_nstr(:), occ_off(:), occ_skey(:), occ_sidx(:)
  ! the groups (the blocks of the CI layout): occupation class and string
  ! symmetry; per group: electrons in the partitions (cls_n), symmetry (cls_sym),
  ! number of strings, offset of its strings in the global string list
  ! (0-based). The strings are numbered group by group.
  integer(kind=iwp), allocatable :: cls_n(:,:), cls_sym(:), cls_nstr(:), cls_off(:)
  ! perm(k): the global string of rank address k (occ_off+ranks)
  integer(kind=iwp), allocatable :: perm(:)
  ! per global string: bit string, group, index within the group
  integer(kind=iwp), allocatable :: str(:), str_cls(:), str_idx(:)
  ! single excitations J = a+_p a_q I (sign sgn), I = 1..nstr, entries
  ! ex_off(I)+1..ex_off(I+1); only J of this spin's classes
  integer(kind=iwp), allocatable :: ex_off(:), ex_p(:), ex_q(:), ex_sgn(:), ex_j(:)
  ! the entries of string I sorted by the symmetry k of the pair (p,q)
  ! (stable: ascending pair key (q-1)*norb+p within each symmetry): those of
  ! symmetry k are exs_off(k,I)+1..exs_off(k+1,I), k = 1..ras_nsym
  integer(kind=iwp), allocatable :: exs_off(:,:)
  ! the same-spin double excitations: totally symmetric (dx), of one other
  ! operator symmetry (dxo, on demand)
  type(dex_list) :: dx, dxo
end type ras_spin

! partitions: number, orbitals, first orbital - 1, cumulative bounds on
! the electrons in the partitions 1..k; ras_rdx the radices of occ_key
integer(kind=iwp) :: ras_lsym = 1, ras_mn(MxGAS) = 0, ras_mx(MxGAS) = 0, ras_norb = 0, ras_np = 0, ras_nsym = 1, ras_o(MxGAS) = 0, &
                     ras_osym(30) = 1, ras_pos(MxGAS) = 0, ras_rdx(MxGAS) = 0
! the beta single excitations Jb -> Ib = a+_v a_x Jb in batches, one per
! beta group of Jb and (v,x): batch b holds the entries
! bat_off(b)+1..bat_off(b+1) (Jb and Ib as indices within their groups,
! sign); bat_cj/bat_ci the groups of Jb/Ib; mxbat the largest batch
integer(kind=iwp) :: mxbat = 0, nbat = 0
! the number of RAS determinants of the CI symmetry and the RAS setup is
! active (read-only outside this module)
integer(kind=iwp), protected :: Faro_n_ras = 0
logical(kind=iwp), protected :: Faro_RAS_active = .false.
type(ras_spin) :: sa, sb
! The determinant block layout (built in Faro_RAS_Init): a vector of
! symmetry isym holds the blocks (alpha group ca, beta group cb) with
! sym(ca) x sym(cb) = isym and allowed occupations, beta group outer, alpha
! group inner; block (ca,cb) is na(ca) x nb(cb), column-major, from offset
! blk_sym(ca,cb,isym) (0-based; -1: not in the vector). blk_symT: the same
! blocks transposed (nb x na, alpha group outer), the layout in which the
! alpha strings run over the columns (alpha-alpha terms).
integer(kind=iwp), allocatable :: blk_sym(:,:,:), blk_symT(:,:,:)
! the number of determinants of the vectors of symmetry isym
integer(kind=iwp) :: ras_nsv(8) = 0
! blk_sym(:,:,ras_lsym), blk_symT(:,:,ras_lsym): the CI symmetry, kept as
! separate copies for the callers of the CI symmetry only (the cost
! estimates, Faro_RAS_from_full, Faro_RAS_to_full)
integer(kind=iwp), allocatable :: blk_off(:,:), blk_offT(:,:)
! (N-1)-string resolution of the alpha-beta sigma (Olsen; Lucia's rsbb2bn):
! <Ia|a+_t a_u|Ja> = sum_K <Ia|a+_t|K> <K|a_u|Ja> over the alpha strings K
! with one electron less that occur (nres_k), grouped in blocks of equal
! occupation of the partitions and symmetry (res_nblk; block B: K
! res_boff(B)+1..res_boff(B+1), symmetry res_bsym(B), occupations res_bocc(:,B)).
! res_cre(t,K) = +-(global alpha string a+_t K), 0 if t is occupied in K or
! a+_t K is not an alpha string. The orbitals sorted by symmetry: res_ord
! (sorted -> orbital), res_soff/res_ns (offset and number per symmetry).
! Coarse blocks (res_ncb): the fine blocks of one symmetry together.
! res_okb(B,cb) / res_cokb: the K of (fine/coarse) block B couple with the beta
! strings of group cb. res_mode: 0 the direct loops (opposite_spin), 1 the
! resolution with the fine blocks, 2 with the coarse blocks, -1 not yet
! chosen: the candidates res_try are timed in the first sigma calls and the
! fastest is used from then on (see res_choose).
! the number of K strings, of fine blocks and of coarse blocks
integer(kind=iwp) :: nres_k = 0, res_nblk = 0, res_ncb = 0
! the path of the alpha-beta sigma (0, 1, 2; -1 while timing)
integer(kind=iwp) :: res_mode = 0
! the candidates to time (res_try(1:res_ntry)) and the next one (res_itry)
integer(kind=iwp) :: res_itry = 0, res_ntry = 0, res_try(3) = 0
! the path of the cheapest estimate: for the vectors of other symmetries
! while the timing (in the CI symmetry) is not done
integer(kind=iwp) :: res_est = 0
! the CPU time per sigma of each path tried
real(kind=wp) :: res_tim(0:2) = Zero
! all vectors are singlets with the spin-flip symmetry (see the header)
logical(kind=iwp) :: ras_singlet = .false.
integer(kind=iwp), allocatable :: res_bocc(:,:), res_boff(:), res_bsym(:), res_cboff(:), res_cbsym(:), res_cre(:,:), res_ns(:), &
                                  res_ord(:), res_soff(:)
integer(kind=iwp), allocatable :: bat_ci(:), bat_cj(:), bat_off(:), bat_v(:), bat_x(:), be_i(:), be_j(:), be_sgn(:)
! the work arrays of the resolution, kept between the calls (no new pages
! per sigma); used with the current block size as leading dimension
real(kind=wp), allocatable :: res_Sw(:), res_Xw(:)
logical(kind=iwp), allocatable :: res_cokb(:,:), res_okb(:,:)
! the cost model of res_choose, in units of one element of a vector update
! of the direct loops: per update (Cost_Op), per gathered or scattered
! element (Cost_GS), per DGEMM call (Cost_Call) and multiply-add (Cost_Flop);
! fitted to the timings of CAS/RAS/GAS cases with and without symmetry
! (gfortran, MKL, one thread; right within a factor 3)
! the strings per chunk of the same-spin coefficient block (same_spin)
integer(kind=iwp), parameter :: ss_chunk = 64
#ifdef _CUDA_BLAS_
! the alpha-beta sigma on the GPU (builds with CUDA): 0 not tried yet, 1 the
! tables are on the device, -1 not used (see opposite_spin_gpu)
integer(kind=iwp) :: gpu_state = 0
! the GPU may be used, for at least gpu_min determinants (Faro_RAS_GPU_Config)
integer(kind=iwp) :: gpu_min = 20000
logical(kind=iwp) :: gpu_on = .false.
logical(kind=iwp) :: gpu_told = .false., gpu_told_d = .false., gpu_told_f = .false., gpu_told_s = .false.
#endif
real(kind=wp), parameter :: Cost_Call = 78.0_wp, Cost_Flop = 0.35_wp, Cost_GS = 6.0_wp, Cost_Op = 56.0_wp

public :: Faro_n_ras, Faro_RAS_active, Faro_RAS_addr, Faro_RAS_check_size, Faro_RAS_count_dets, Faro_RAS_det_occ, Faro_RAS_Free, &
          Faro_RAS_from_full, Faro_RAS_GPU_Config, Faro_RAS_Init, Faro_RAS_ndet, Faro_RAS_sigma, Faro_RAS_to_full, Faro_RAS_traci, &
          Faro_RAS_trans_one_pdm, Faro_RAS_trans_two_pdm

contains

!> Set up the string groups, the single-excitation lists and the CI layout
!> for Faro_nela/Faro_nelb electrons in norb orbitals, o(k) of them in partition k
!> (np partitions, RAS: 3), the partitions 1..k holding mn(k) to mx(k)
!> electrons; the orbitals have the symmetries osym (nsym irreps), the CI
!> space the symmetry lsym (determinants sym(alpha) x sym(beta) = lsym
!> only). spin_flip: all vectors are singlets (Faro_nela = Faro_nelb), symmetric
!> under the exchange of the alpha and beta strings.
!> ab_timed: the path of the alpha-beta sigma is the fastest of the first
!> sigma calls, else (the default, reproducible) the cheapest by the cost
!> estimate (see res_choose).
subroutine Faro_RAS_Init(Faro_nela,Faro_nelb,norb,np,o,mn,mx,nsym,osym,lsym,spin_flip,ab_timed)
  integer(kind=iwp), intent(in) :: Faro_nela, Faro_nelb, norb, np, o(np), mn(np), mx(np), nsym, osym(norb), lsym
  logical(kind=iwp), intent(in) :: spin_flip, ab_timed
  integer(kind=iwp) :: ca, cb, isym, k, n

  call Faro_RAS_Free()
  if (sum(o) /= norb) then
    write(u6,*) 'faroald_ras_init: the orbitals of the partitions /= norb',o,norb
    call Abend()
  end if
  if (norb > 30) then
    write(u6,*) 'faroald_ras_init: at most 30 orbitals',norb
    call Abend()
  end if
  if ((np < 1) .or. (np > MxGAS)) then
    write(u6,*) 'faroald_ras_init: illegal number of partitions',np
    call Abend()
  end if
  ras_norb = norb
  ras_np = np
  ras_o(:) = 0
  ras_o(1:np) = o(:)
  ras_mn(1:np) = mn(:)
  ras_mx(1:np) = mx(:)
  ras_pos(1) = 0
  ras_rdx(1) = 1
  do k=2,np
    ras_pos(k) = ras_pos(k-1)+o(k-1)
    ras_rdx(k) = ras_rdx(k-1)*(o(k-1)+1)
  end do
  ras_nsym = nsym
  ras_lsym = lsym
  ras_osym(:) = 1
  ras_osym(1:norb) = osym(1:norb)
  if (spin_flip .and. (Faro_nela /= Faro_nelb)) then
    write(u6,*) 'faroald_ras_init: spin-flip symmetry needs nela = nelb',Faro_nela,Faro_nelb
    call Abend()
  end if
  ras_singlet = spin_flip

  call mk_classes(sa,Faro_nela,Faro_nelb)
  call mk_classes(sb,Faro_nelb,Faro_nela)
  call mk_strings(sa)
  call mk_strings(sb)
  call mk_singles(sa)
  call mk_doubles(sa,1,sa%dx)
  if (Faro_nela == Faro_nelb) then
    ! the same classes and strings for both spins: copy the excitation lists
    call copy_excitations(sa,sb)
  else
    call mk_singles(sb)
    call mk_doubles(sb,1,sb%dx)
  end if
  call mk_batches()
  call mk_resolution()

  call mma_allocate(blk_sym,sa%ncls,sb%ncls,ras_nsym,label='blk_sym')
  call mma_allocate(blk_symT,sb%ncls,sa%ncls,ras_nsym,label='blk_symT')
  blk_sym(:,:,:) = -1
  blk_symT(:,:,:) = -1
  ras_nsv(:) = 0
  do isym=1,ras_nsym
    n = 0
    do cb=1,sb%ncls
      do ca=1,sa%ncls
        if (allowed(sa%cls_n(:,ca),sb%cls_n(:,cb)) .and. (Mul(sa%cls_sym(ca),sb%cls_sym(cb)) == isym)) then
          blk_sym(ca,cb,isym) = n
          n = n+sa%cls_nstr(ca)*sb%cls_nstr(cb)
        end if
      end do
    end do
    ras_nsv(isym) = n
    n = 0
    do ca=1,sa%ncls
      do cb=1,sb%ncls
        if (blk_sym(ca,cb,isym) >= 0) then
          blk_symT(cb,ca,isym) = n
          n = n+sa%cls_nstr(ca)*sb%cls_nstr(cb)
        end if
      end do
    end do
  end do
  call mma_allocate(blk_off,sa%ncls,sb%ncls,label='blk_off')
  call mma_allocate(blk_offT,sb%ncls,sa%ncls,label='blk_offT')
  blk_off(:,:) = blk_sym(:,:,ras_lsym)
  blk_offT(:,:) = blk_symT(:,:,ras_lsym)
  Faro_n_ras = ras_nsv(ras_lsym)
  call res_choose(ab_timed)
  Faro_RAS_active = .true.

end subroutine Faro_RAS_Init

!> The GPU may be used (On) for RAS spaces of at least nMin determinants: set
!> by the CI library (CI_Lib_Initialize).
subroutine Faro_RAS_GPU_Config(On,nMin)
  logical(kind=iwp), intent(in) :: On
  integer(kind=iwp), intent(in) :: nMin
# ifdef _CUDA_BLAS_
  gpu_on = On
  gpu_min = nMin
# else
# include "macros.fh"
  unused_var(On)
  unused_var(nMin)
# endif
end subroutine Faro_RAS_GPU_Config

subroutine Faro_RAS_Free()
# ifdef _CUDA_BLAS_
  if (gpu_state == 1) call faro_cuda_release()
  gpu_state = 0
# endif
  call free_spin(sa)
  call free_spin(sb)
  call mma_deallocate(bat_cj,safe='*')
  call mma_deallocate(bat_ci,safe='*')
  call mma_deallocate(bat_v,safe='*')
  call mma_deallocate(bat_x,safe='*')
  call mma_deallocate(bat_off,safe='*')
  call mma_deallocate(be_j,safe='*')
  call mma_deallocate(be_i,safe='*')
  call mma_deallocate(be_sgn,safe='*')
  nbat = 0
  mxbat = 0
  call mma_deallocate(res_cre,safe='*')
  call mma_deallocate(res_boff,safe='*')
  call mma_deallocate(res_bsym,safe='*')
  call mma_deallocate(res_bocc,safe='*')
  call mma_deallocate(res_cboff,safe='*')
  call mma_deallocate(res_cbsym,safe='*')
  call mma_deallocate(res_okb,safe='*')
  call mma_deallocate(res_cokb,safe='*')
  call mma_deallocate(res_Xw,safe='*')
  call mma_deallocate(res_Sw,safe='*')
  res_nblk = 0
  res_ncb = 0
  res_mode = 0
  res_ntry = 0
  res_itry = 0
  call mma_deallocate(res_ord,safe='*')
  call mma_deallocate(res_soff,safe='*')
  call mma_deallocate(res_ns,safe='*')
  nres_k = 0
  call mma_deallocate(blk_off,safe='*')
  call mma_deallocate(blk_offT,safe='*')
  call mma_deallocate(blk_sym,safe='*')
  call mma_deallocate(blk_symT,safe='*')
  ras_nsv(:) = 0
  Faro_n_ras = 0
  Faro_RAS_active = .false.
  ras_singlet = .false.
end subroutine Faro_RAS_Free

subroutine free_spin(s)
  type(ras_spin), intent(inout) :: s
  call mma_deallocate(s%occ_n,safe='*')
  call mma_deallocate(s%occ_cnt,safe='*')
  call mma_deallocate(s%occ_nstr,safe='*')
  call mma_deallocate(s%occ_off,safe='*')
  call mma_deallocate(s%occ_skey,safe='*')
  call mma_deallocate(s%occ_sidx,safe='*')
  call mma_deallocate(s%cls_n,safe='*')
  call mma_deallocate(s%cls_sym,safe='*')
  call mma_deallocate(s%cls_nstr,safe='*')
  call mma_deallocate(s%cls_off,safe='*')
  call mma_deallocate(s%perm,safe='*')
  call mma_deallocate(s%str,safe='*')
  call mma_deallocate(s%str_cls,safe='*')
  call mma_deallocate(s%str_idx,safe='*')
  call mma_deallocate(s%ex_off,safe='*')
  call mma_deallocate(s%ex_p,safe='*')
  call mma_deallocate(s%ex_q,safe='*')
  call mma_deallocate(s%ex_sgn,safe='*')
  call mma_deallocate(s%ex_j,safe='*')
  call mma_deallocate(s%exs_off,safe='*')
  call free_dex(s%dx)
  call free_dex(s%dxo)
  s%nel = 0
  s%nocc = 0
  s%ncls = 0
  s%nstr = 0
  s%nex = 0
end subroutine free_spin

subroutine free_dex(dl)
  type(dex_list), intent(inout) :: dl
  call mma_deallocate(dl%off,safe='*')
  call mma_deallocate(dl%j,safe='*')
  call mma_deallocate(dl%sgn,safe='*')
  call mma_deallocate(dl%tuvx,safe='*')
  dl%has = .false.
  dl%n = 0
  dl%sym = 0
end subroutine free_dex

!> The number of determinants of the vectors of symmetry isym.
function Faro_RAS_ndet(isym) result(n)
  integer(kind=iwp), intent(in) :: isym
  integer(kind=iwp) :: n
  n = ras_nsv(isym)
end function Faro_RAS_ndet

!> The occupations of the determinants of a RAS vector of symmetry isym (n =
!> Faro_RAS_ndet(isym)): da(k), db(k) the alpha and beta strings of element
!> k as bit strings over Faroald's orbitals (bit p-1: orbital p). The
!> element is the coefficient of a+_a1 a+_a2 .. a+_b1 a+_b2 .. |0> (the
!> alpha orbitals ascending, then the beta ones ascending).
subroutine Faro_RAS_det_occ(isym,n,da,db)
  integer(kind=iwp), intent(in) :: isym, n
  integer(kind=iwp), intent(out) :: da(n), db(n)
  integer(kind=iwp) :: ca, cb, ia, ib, k, na
  if (n /= ras_nsv(isym)) call SysAbendMsg('Faro_RAS_det_occ','n is not the number of determinants of the symmetry','')
  do cb=1,sb%ncls
    do ca=1,sa%ncls
      if (blk_sym(ca,cb,isym) < 0) cycle
      na = sa%cls_nstr(ca)
      do ib=1,sb%cls_nstr(cb)
        do ia=1,na
          k = blk_sym(ca,cb,isym)+ia+(ib-1)*na
          da(k) = sa%str(sa%cls_off(ca)+ia)
          db(k) = sb%str(sb%cls_off(cb)+ib)
        end do
      end do
    end do
  end do
end subroutine Faro_RAS_det_occ

!> The same-spin double excitations of the operator symmetry op (dxo of
!> both spins; dx for the totally symmetric ones is always there).
subroutine need_dex(op)
  integer(kind=iwp), intent(in) :: op
  if (op == 1) return
  if (sa%dxo%sym == op) return
  call free_dex(sa%dxo)
  call free_dex(sb%dxo)
  call mk_doubles(sa,op,sa%dxo)
  if (sa%nel == sb%nel) then
    call copy_dex(sa,sa%dxo,sb%dxo)
  else
    call mk_doubles(sb,op,sb%dxo)
  end if
end subroutine need_dex

!> A determinant of the classes with electrons n_a, n_b in the partitions
!> is in the space: the partitions 1..k hold ras_mn(k) to ras_mx(k)
!> electrons.
pure function allowed(n_a,n_b) result(ok)
  integer(kind=iwp), intent(in) :: n_a(:), n_b(:)
  logical(kind=iwp) :: ok
  integer(kind=iwp) :: k, ne
  ok = .false.
  ne = 0
  do k=1,ras_np
    ne = ne+n_a(k)+n_b(k)
    if ((ne < ras_mn(k)) .or. (ne > ras_mx(k))) return
  end do
  ok = .true.
end function allowed

!> The packed occupation of a class (mixed radix ras_rdx).
pure function occ_key(n) result(key)
  integer(kind=iwp), intent(in) :: n(:)
  integer(kind=iwp) :: key
  key = sum(n(1:ras_np)*ras_rdx(1:ras_np))
end function occ_key

!> All distributions V(1:np,i) of nel electrons of one spin over the np
!> partitions with capacities o (at most o(k) in partition k), nv of them.
subroutine occ_vectors(np,o,nel,nv,V)
  integer(kind=iwp), intent(in) :: np, o(np), nel
  integer(kind=iwp), intent(out) :: nv
  integer(kind=iwp), allocatable, intent(out) :: V(:,:)
  integer(kind=iwp) :: j, pass_, w(MxGAS)
  logical(kind=iwp) :: more
  do pass_=1,2
    nv = 0
    w(:) = 0
    do
      w(np) = nel-sum(w(1:np-1))
      if ((w(np) >= 0) .and. (w(np) <= o(np))) then
        nv = nv+1
        if (pass_ == 2) V(1:np,nv) = w(1:np)
      end if
      more = .false.
      do j=1,np-1
        if ((w(j) < o(j)) .and. (sum(w(1:np-1)) < nel)) then
          w(j) = w(j)+1
          more = .true.
          exit
        end if
        w(j) = 0
      end do
      if (.not. more) exit
    end do
    if (pass_ == 1) call mma_allocate(V,np,max(1,nv),label='ras_occv')
  end do
end subroutine occ_vectors

!> The occupation classes of a spin with nel electrons (the other spin has
!> nelo): all occupation vectors that occur in at least one determinant of
!> the space; occ_skey/occ_sidx the sorted packed occupations.
subroutine mk_classes(s,nel,nelo)
  type(ras_spin), intent(inout) :: s
  integer(kind=iwp), intent(in) :: nel, nelo
  integer(kind=iwp) :: iv, iw, j, k, kk, np, nv, nw, t
  integer(kind=iwp), allocatable :: V(:,:), W(:,:)
  logical(kind=iwp), allocatable :: keep(:)

  s%nel = nel
  np = ras_np
  call occ_vectors(np,ras_o(1:np),nel,nv,V)
  call occ_vectors(np,ras_o(1:np),nelo,nw,W)
  call mma_allocate(keep,max(1,nv),label='ras_keep')
  keep(:) = .false.
  do iv=1,nv
    do iw=1,nw
      if (allowed(V(:,iv),W(:,iw))) then
        keep(iv) = .true.
        exit
      end if
    end do
  end do
  k = count(keep(1:nv),kind=iwp)
  s%nocc = k
  call mma_allocate(s%occ_n,np,max(1,k),label='occ_n')
  call mma_allocate(s%occ_cnt,np,max(1,k),label='occ_cnt')
  call mma_allocate(s%occ_nstr,max(1,k),label='occ_nstr')
  call mma_allocate(s%occ_off,max(1,k),label='occ_off')
  call mma_allocate(s%occ_skey,max(1,k),label='occ_skey')
  call mma_allocate(s%occ_sidx,max(1,k),label='occ_sidx')
  k = 0
  do iv=1,nv
    if (.not. keep(iv)) cycle
    k = k+1
    s%occ_n(:,k) = V(:,iv)
    do j=1,np
      s%occ_cnt(j,k) = Faro_Binom(V(j,iv),ras_o(j))
    end do
    s%occ_nstr(k) = product(s%occ_cnt(:,k))
    s%occ_skey(k) = occ_key(V(:,iv))
    s%occ_sidx(k) = k
  end do
  ! sort the keys (insertion sort, few classes)
  do k=2,s%nocc
    kk = k
    do while (kk > 1)
      if (s%occ_skey(kk-1) <= s%occ_skey(kk)) exit
      t = s%occ_skey(kk)
      s%occ_skey(kk) = s%occ_skey(kk-1)
      s%occ_skey(kk-1) = t
      t = s%occ_sidx(kk)
      s%occ_sidx(kk) = s%occ_sidx(kk-1)
      s%occ_sidx(kk-1) = t
      kk = kk-1
    end do
  end do
  s%nstr = 0
  do k=1,s%nocc
    s%occ_off(k) = s%nstr
    s%nstr = s%nstr+s%occ_nstr(k)
  end do
  call mma_deallocate(keep)
  call mma_deallocate(V)
  call mma_deallocate(W)
end subroutine mk_classes

!> The class with the packed occupation key (0 if none).
function occ_find(s,key) result(k)
  type(ras_spin), intent(in) :: s
  integer(kind=iwp), intent(in) :: key
  integer(kind=iwp) :: iHi, iLo, iMid, k
  k = 0
  iLo = 1
  iHi = s%nocc
  do while (iLo <= iHi)
    iMid = (iLo+iHi)/2
    if (s%occ_skey(iMid) == key) then
      k = s%occ_sidx(iMid)
      return
    else if (s%occ_skey(iMid) < key) then
      iLo = iMid+1
    else
      iHi = iMid-1
    end if
  end do
end function occ_find

!> The strings of all occupation classes, grouped by class and symmetry:
!> the groups (cls_*), the bit strings in group order and the map perm
!> from the rank address to the group order.
subroutine mk_strings(s)
  type(ras_spin), intent(inout) :: s
  integer(kind=iwp) :: c, g, gnew, ip(MxGAS), isym, j, k, ng, pt(MxGAS)
  logical(kind=iwp) :: more
  integer(kind=iwp), allocatable :: bits(:), cnt(:,:), pos(:,:), sym(:)

  ! the strings in rank order and their symmetries
  call mma_allocate(bits,max(1,s%nstr),label='ras_bits')
  call mma_allocate(sym,max(1,s%nstr),label='ras_sym')
  call mma_allocate(cnt,ras_nsym,max(1,s%nocc),label='ras_cnt')
  cnt(:,:) = 0
  g = 0
  do k=1,s%nocc
    ! odometer over the substrings of the partitions, the first fastest
    do j=1,ras_np
      ip(j) = 1
      pt(j) = Faro_lex_init(s%occ_n(j,k),ras_o(j))
    end do
    do
      g = g+1
      bits(g) = 0
      do j=1,ras_np
        bits(g) = ior(bits(g),ishft(pt(j),ras_pos(j)))
      end do
      sym(g) = str_sym(bits(g))
      cnt(sym(g),k) = cnt(sym(g),k)+1
      more = .false.
      do j=1,ras_np
        if (ip(j) < s%occ_cnt(j,k)) then
          ip(j) = ip(j)+1
          pt(j) = Faro_lex_next(pt(j))
          more = .true.
          exit
        end if
        ip(j) = 1
        pt(j) = Faro_lex_init(s%occ_n(j,k),ras_o(j))
      end do
      if (.not. more) exit
    end do
  end do

  ! the groups: (class, symmetry) with strings
  ng = count(cnt(:,:) > 0,kind=iwp)
  s%ncls = ng
  call mma_allocate(s%cls_n,ras_np,max(1,ng),label='cls_n')
  call mma_allocate(s%cls_sym,max(1,ng),label='cls_sym')
  call mma_allocate(s%cls_nstr,max(1,ng),label='cls_nstr')
  call mma_allocate(s%cls_off,max(1,ng),label='cls_off')
  call mma_allocate(pos,ras_nsym,max(1,s%nocc),label='ras_pos')
  pos(:,:) = 0
  c = 0
  g = 0
  do k=1,s%nocc
    do isym=1,ras_nsym
      if (cnt(isym,k) == 0) cycle
      c = c+1
      s%cls_n(:,c) = s%occ_n(:,k)
      s%cls_sym(c) = isym
      s%cls_nstr(c) = cnt(isym,k)
      s%cls_off(c) = g
      pos(isym,k) = c
      g = g+cnt(isym,k)
    end do
  end do

  ! the strings in group order
  call mma_allocate(s%str,max(1,s%nstr),label='ras_str')
  call mma_allocate(s%str_cls,max(1,s%nstr),label='ras_str_cls')
  call mma_allocate(s%str_idx,max(1,s%nstr),label='ras_str_idx')
  call mma_allocate(s%perm,max(1,s%nstr),label='ras_perm')
  cnt(:,:) = 0
  do k=1,s%nocc
    do g=s%occ_off(k)+1,s%occ_off(k)+s%occ_nstr(k)
      c = pos(sym(g),k)
      cnt(sym(g),k) = cnt(sym(g),k)+1
      gnew = s%cls_off(c)+cnt(sym(g),k)
      s%perm(g) = gnew
      s%str(gnew) = bits(g)
      s%str_cls(gnew) = c
      s%str_idx(gnew) = cnt(sym(g),k)
    end do
  end do
  do g=1,s%nstr
    if (str_index(s,s%str(g)) /= g) then
      write(u6,*) 'faroald_ras: inconsistent string address',g,str_index(s,s%str(g))
      call Abend()
    end if
  end do
  call mma_deallocate(bits)
  call mma_deallocate(sym)
  call mma_deallocate(cnt)
  call mma_deallocate(pos)
end subroutine mk_strings

!> The symmetry of a string (product of the symmetries of its orbitals).
function str_sym(c) result(isym)
  integer(kind=iwp), intent(in) :: c
  integer(kind=iwp) :: isym
  integer(kind=iwp) :: iorb
  isym = 0
  do iorb=1,ras_norb
    if (btest(c,iorb-1)) isym = ieor(isym,ras_osym(iorb)-1)
  end do
  isym = isym+1
end function str_sym

!> Bits pos+1..pos+len of c (0 for len = 0).
pure function sub_bits(c,pos,length) result(d)
  integer(kind=iwp), intent(in) :: c, pos, length
  integer(kind=iwp) :: d
  if (length == 0) then
    d = 0
  else
    d = ibits(c,pos,length)
  end if
end function sub_bits

!> Global address of the string with bits c (sign bit ignored) among the
!> strings of spin s, 0 if its class is not one of s.
!> (recursive with gfortran only because of _BUGGY_GCC_RECURSION_CHECK_, see
!> compiler_features.h: Faro_RAS_addr calls it twice.)
#ifdef _BUGGY_GCC_RECURSION_CHECK_
recursive function str_index(s,c) result(g)
#else
function str_index(s,c) result(g)
#endif
  type(ras_spin), intent(in) :: s
  integer(kind=iwp), intent(in) :: c
  integer(kind=iwp) :: g
  integer(kind=iwp) :: b(MxGAS), Faro_mult, idx, j, k, n(MxGAS)

  g = 0
  do j=1,ras_np
    b(j) = sub_bits(c,ras_pos(j),ras_o(j))
    n(j) = popcnt(b(j))
  end do
  if (sum(n(1:ras_np)) /= s%nel) return
  k = occ_find(s,occ_key(n(1:ras_np)))
  if (k == 0) return
  ! the rank address, the first partition fastest
  idx = 0
  Faro_mult = 1
  do j=1,ras_np
    idx = idx+(Faro_lexrank(b(j))-1)*Faro_mult
    Faro_mult = Faro_mult*s%occ_cnt(j,k)
  end do
  g = s%perm(s%occ_off(k)+idx+1)
end function str_index

!> Single excitations a+_p a_q of each string within the strings of s.
subroutine mk_singles(s)
  type(ras_spin), intent(inout) :: s
  integer(kind=iwp) :: d, g, j, n, p, pass_, q

  call mma_allocate(s%ex_off,s%nstr+1,label='ras_ex_off')
  do pass_=1,2
    n = 0
    do g=1,s%nstr
      s%ex_off(g) = n
      do q=1,ras_norb
        if (.not. btest(s%str(g),q-1)) cycle
        do p=1,ras_norb
          d = Faro_ex1(p,q,s%str(g))
          if (d == -1) cycle
          j = str_index(s,ibits(d,0,31))
          if (j == 0) cycle
          n = n+1
          if (pass_ == 2) then
            s%ex_p(n) = p
            s%ex_q(n) = q
            s%ex_sgn(n) = Faro_fase(d)
            s%ex_j(n) = j
          end if
        end do
      end do
    end do
    s%ex_off(s%nstr+1) = n
    if (pass_ == 1) then
      s%nex = n
      call mma_allocate(s%ex_p,max(1,n),label='ras_ex_p')
      call mma_allocate(s%ex_q,max(1,n),label='ras_ex_q')
      call mma_allocate(s%ex_sgn,max(1,n),label='ras_ex_sgn')
      call mma_allocate(s%ex_j,max(1,n),label='ras_ex_j')
    end if
  end do
  call sort_singles(s)
end subroutine mk_singles

!> The single excitations of each string sorted by the symmetry of the pair
!> (stable), and the segment offsets exs_off.
subroutine sort_singles(s)
  type(ras_spin), intent(inout) :: s
  integer(kind=iwp) :: e, g, k, m, n
  integer(kind=iwp), allocatable :: tj(:), tp(:), tq(:), tsg(:)
  call mma_allocate(s%exs_off,ras_nsym+1,max(1,s%nstr),label='ras_exs_off')
  n = 0
  do g=1,s%nstr
    n = max(n,s%ex_off(g+1)-s%ex_off(g))
  end do
  call mma_allocate(tp,max(1,n),label='ras_tp')
  call mma_allocate(tq,max(1,n),label='ras_tq')
  call mma_allocate(tsg,max(1,n),label='ras_tsg')
  call mma_allocate(tj,max(1,n),label='ras_tj')
  do g=1,s%nstr
    m = 0
    do k=1,ras_nsym
      s%exs_off(k,g) = s%ex_off(g)+m
      do e=s%ex_off(g)+1,s%ex_off(g+1)
        if (ieor(ras_osym(s%ex_p(e))-1,ras_osym(s%ex_q(e))-1)+1 /= k) cycle
        m = m+1
        tp(m) = s%ex_p(e)
        tq(m) = s%ex_q(e)
        tsg(m) = s%ex_sgn(e)
        tj(m) = s%ex_j(e)
      end do
    end do
    s%exs_off(ras_nsym+1,g) = s%ex_off(g)+m
    s%ex_p(s%ex_off(g)+1:s%ex_off(g)+m) = tp(1:m)
    s%ex_q(s%ex_off(g)+1:s%ex_off(g)+m) = tq(1:m)
    s%ex_sgn(s%ex_off(g)+1:s%ex_off(g)+m) = tsg(1:m)
    s%ex_j(s%ex_off(g)+1:s%ex_off(g)+m) = tj(1:m)
  end do
  call mma_deallocate(tp)
  call mma_deallocate(tq)
  call mma_deallocate(tsg)
  call mma_deallocate(tj)
end subroutine sort_singles

!> The batches of the beta single excitations (bat_*, be_*): per beta
!> group and pair (v,x), in the order of the pair key (x-1)*norb+v.
subroutine mk_batches()
  integer(kind=iwp) :: b, c, e, gb, k, n, pass_
  integer(kind=iwp), allocatable :: cnt(:), pos(:)

  call mma_allocate(cnt,ras_norb**2,label='ras_bcnt')
  call mma_allocate(pos,ras_norb**2,label='ras_bpos')
  do pass_=1,2
    b = 0
    n = 0
    do c=1,sb%ncls
      cnt(:) = 0
      do gb=sb%cls_off(c)+1,sb%cls_off(c)+sb%cls_nstr(c)
        do e=sb%ex_off(gb)+1,sb%ex_off(gb+1)
          k = (sb%ex_q(e)-1)*ras_norb+sb%ex_p(e)
          cnt(k) = cnt(k)+1
        end do
      end do
      do k=1,ras_norb**2
        if (cnt(k) == 0) cycle
        b = b+1
        if (pass_ == 2) then
          bat_cj(b) = c
          bat_ci(b) = 0
          bat_v(b) = mod(k-1,ras_norb)+1
          bat_x(b) = (k-1)/ras_norb+1
          bat_off(b) = n
          mxbat = max(mxbat,cnt(k))
        end if
        pos(k) = b
        n = n+cnt(k)
      end do
      if (pass_ == 1) cycle
      do gb=sb%cls_off(c)+1,sb%cls_off(c)+sb%cls_nstr(c)
        do e=sb%ex_off(gb)+1,sb%ex_off(gb+1)
          k = pos((sb%ex_q(e)-1)*ras_norb+sb%ex_p(e))
          bat_off(k) = bat_off(k)+1
          be_j(bat_off(k)) = sb%str_idx(gb)
          be_i(bat_off(k)) = sb%str_idx(sb%ex_j(e))
          be_sgn(bat_off(k)) = sb%ex_sgn(e)
          if (bat_ci(k) == 0) bat_ci(k) = sb%str_cls(sb%ex_j(e))
          if (bat_ci(k) /= sb%str_cls(sb%ex_j(e))) then
            write(u6,*) 'faroald_ras: beta excitation batch with two target groups',k
            call Abend()
          end if
        end do
      end do
    end do
    if (pass_ == 1) then
      nbat = b
      mxbat = 0
      call mma_allocate(bat_cj,max(1,b),label='ras_bat_cj')
      call mma_allocate(bat_ci,max(1,b),label='ras_bat_ci')
      call mma_allocate(bat_v,max(1,b),label='ras_bat_v')
      call mma_allocate(bat_x,max(1,b),label='ras_bat_x')
      call mma_allocate(bat_off,b+1,label='ras_bat_off')
      call mma_allocate(be_j,max(1,n),label='ras_be_j')
      call mma_allocate(be_i,max(1,n),label='ras_be_i')
      call mma_allocate(be_sgn,max(1,n),label='ras_be_sgn')
    end if
  end do
  ! bat_off(b) was advanced to the end of batch b: shift back
  do b=nbat,1,-1
    bat_off(b+1) = bat_off(b)
  end do
  bat_off(1) = 0
  call mma_deallocate(cnt)
  call mma_deallocate(pos)
end subroutine mk_batches

!> Number of beta excitations per chunk of a batch for the gathered
!> work arrays (kc x nstr alpha, two of them, at most a quarter of the
!> available memory).
!> The (N-1)-string resolution tables of the alpha strings: the K strings
!> that occur (a_u Ja for some alpha string Ja), grouped by symmetry, and
!> res_cre. Not set up (nres_k = 0) if the full K space is too large for
!> the rank table.
subroutine mk_resolution()
  use sorting, only: argsort
  use sorting_funcs, only: leq_i
  integer(kind=iwp) :: cb, d, ga, i, j, k, kbits, kc, km, nb, nfull, nk, sym, t, u
  integer(kind=iwp), allocatable :: kb(:), key(:), kocc(:,:), ksym(:), na(:), ordk(:), r2c(:)
  integer(kind=iwp), parameter :: MaxRank = 50000000
  nres_k = 0
  if (sa%nel < 1) return
  nfull = Faro_Binom(sa%nel-1,ras_norb)
  if (nfull > MaxRank) return
  ! the K that occur, in order of first appearance
  call mma_allocate(r2c,nfull,label='res_r2c')
  call mma_allocate(kb,nfull,label='res_kb')
  r2c(:) = 0
  nk = 0
  do ga=1,sa%nstr
    do u=1,ras_norb
      d = Faro_ann(u,sa%str(ga))
      if (d == -1) cycle
      kbits = ibclr(d,31)
      k = Faro_lexrank(kbits)
      if (r2c(k) /= 0) cycle
      nk = nk+1
      r2c(k) = nk
      kb(nk) = kbits
    end do
  end do
  call mma_deallocate(r2c)
  ! occupations and symmetry of each K, and the order by block (occupation, symmetry)
  call mma_allocate(ksym,nk,label='res_ksym')
  call mma_allocate(kocc,ras_np,nk,label='res_kocc')
  call mma_allocate(key,nk,label='res_key')
  do kc=1,nk
    sym = 1
    do u=1,ras_norb
      if (btest(kb(kc),u-1)) sym = Mul(sym,ras_osym(u))
    end do
    ksym(kc) = sym
    do j=1,ras_np
      kocc(j,kc) = popcnt(sub_bits(kb(kc),ras_pos(j),ras_o(j)))
    end do
  end do
  km = 0
  do kc=1,nk
    km = max(km,occ_key(kocc(:,kc)))
  end do
  do kc=1,nk
    key(kc) = (ksym(kc)-1)*(km+1)+occ_key(kocc(:,kc))
  end do
  call mma_allocate(ordk,nk,label='res_ordk')
  ordk(:) = argsort(key,leq_i)
  nb = 0
  do i=1,nk
    if (i == 1) then
      nb = 1
    else if (key(ordk(i)) /= key(ordk(i-1))) then
      nb = nb+1
    end if
  end do
  call mma_allocate(res_boff,nb+1,label='res_boff')
  call mma_allocate(res_bsym,nb,label='res_bsym')
  call mma_allocate(res_bocc,ras_np,nb,label='res_bocc')
  nb = 0
  do i=1,nk
    if ((i == 1) .or. (key(ordk(max(1,i-1))) /= key(ordk(i)))) then
      nb = nb+1
      res_boff(nb) = i-1
      res_bsym(nb) = ksym(ordk(i))
      res_bocc(:,nb) = kocc(:,ordk(i))
    end if
  end do
  res_boff(nb+1) = nk
  res_nblk = nb
  ! the coarse blocks: the fine blocks of one symmetry
  call mma_allocate(res_cboff,ras_nsym+1,label='res_cboff')
  call mma_allocate(res_cbsym,ras_nsym,label='res_cbsym')
  res_ncb = 0
  do i=1,nb
    if ((i == 1) .or. (res_bsym(max(1,i-1)) /= res_bsym(i))) then
      res_ncb = res_ncb+1
      res_cboff(res_ncb) = res_boff(i)
      res_cbsym(res_ncb) = res_bsym(i)
    end if
  end do
  res_cboff(res_ncb+1) = nk
  ! okb: the K of block B couple with beta group cb if an alpha class
  ! a+_u K (u in some partition) is allowed with cb
  call mma_allocate(res_okb,nb,sb%ncls,label='res_okb')
  call mma_allocate(res_cokb,res_ncb,sb%ncls,label='res_cokb')
  call mma_allocate(na,ras_np,label='res_na')
  res_okb(:,:) = .false.
  do i=1,nb
    do j=1,ras_np
      if (res_bocc(j,i) >= ras_o(j)) cycle
      na(:) = res_bocc(:,i)
      na(j) = na(j)+1
      if (occ_find(sa,occ_key(na)) == 0) cycle
      do cb=1,sb%ncls
        if (allowed(na,sb%cls_n(:,cb))) res_okb(i,cb) = .true.
      end do
    end do
  end do
  call mma_deallocate(na)
  res_cokb(:,:) = .false.
  j = 0
  do i=1,nb
    if ((i == 1) .or. (res_bsym(max(1,i-1)) /= res_bsym(i))) j = j+1
    res_cokb(j,:) = res_cokb(j,:) .or. res_okb(i,:)
  end do
  ! res_cre in the symmetry order of K
  call mma_allocate(res_cre,ras_norb,max(1,nk),label='res_cre')
  res_cre(:,:) = 0
  do i=1,nk
    kbits = kb(ordk(i))
    do t=1,ras_norb
      d = Faro_cre(t,kbits)
      if (d == -1) cycle
      res_cre(t,i) = Faro_fase(d)*str_index(sa,ibclr(d,31))
    end do
  end do
  call mma_deallocate(ordk)
  call mma_deallocate(key)
  call mma_deallocate(kocc)
  call mma_deallocate(ksym)
  call mma_deallocate(kb)
  ! the orbitals sorted by symmetry
  call mma_allocate(res_ord,ras_norb,label='res_ord')
  call mma_allocate(res_soff,ras_nsym,label='res_soff')
  call mma_allocate(res_ns,ras_nsym,label='res_ns')
  i = 0
  do sym=1,ras_nsym
    res_soff(sym) = i
    do u=1,ras_norb
      if (ras_osym(u) /= sym) cycle
      i = i+1
      res_ord(i) = u
    end do
    res_ns(sym) = i-res_soff(sym)
  end do
  nres_k = nk
end subroutine mk_resolution

!> The path of the alpha-beta sigma (res_mode): the direct loops, or the
!> resolution with fine or coarse blocks. timed: the candidates (within a
!> factor 8 of the cheapest estimate) are timed in the first sigma calls and
!> the fastest is used (different paths differ by round-off, so the results
!> are not reproducible to the last digit); else
!> the cheapest by an estimate of the cost (dir_counts, res_counts; ties in
!> the order direct, fine, coarse), which depends on the CI space only.
subroutine res_choose(timed)
  logical(kind=iwp), intent(in) :: timed
  real(kind=wp) :: c_call, c_coarse, c_dir, c_fine, c_fl, c_gs, cmin, d_el, d_gs, d_op, f_call, f_fl, f_gs, one_val(1)
  logical(kind=iwp) :: coarse
  character(len=*), parameter :: Path(0:2) = ['direct loops               ','resolution, fine blocks    ', &
                                              'resolution, coarse blocks  ']
  res_mode = 0
  res_est = 0
  res_ntry = 0
  res_itry = 0
  res_tim(:) = Zero
  if (nres_k == 0) return
  call dir_counts(d_el,d_op,d_gs)
  call res_counts(res_nblk,res_boff,res_bsym,res_okb,f_gs,f_call,f_fl)
  call res_counts(res_ncb,res_cboff,res_cbsym,res_cokb,c_gs,c_call,c_fl)
  c_dir = d_el+Cost_Op*d_op+Cost_GS*d_gs
  c_fine = Cost_GS*f_gs+Cost_Call*f_call+Cost_Flop*f_fl
  c_coarse = Cost_GS*c_gs+Cost_Call*c_call+Cost_Flop*c_fl
  ! (CAS: the coarse blocks are the fine ones)
  coarse = res_ncb /= res_nblk
  if (.not. coarse) c_coarse = c_fine
  cmin = min(c_dir,c_fine,c_coarse)
  if (c_dir <= cmin) then
    res_est = 0
  else if (c_fine <= cmin) then
    res_est = 1
  else
    res_est = 2
  end if
  if (timed) then
    ! the candidates within a factor 8 of the cheapest estimate
    res_ntry = 0
    if (c_dir <= Eight*cmin) then
      res_ntry = res_ntry+1
      res_try(res_ntry) = 0
    end if
    if (c_fine <= Eight*cmin) then
      res_ntry = res_ntry+1
      res_try(res_ntry) = 1
    end if
    if (coarse .and. (c_coarse <= Eight*cmin)) then
      res_ntry = res_ntry+1
      res_try(res_ntry) = 2
    end if
    res_mode = merge(-1,res_try(1),res_ntry > 1)
  else
    res_mode = res_est
  end if
  write(u6,'(1X,A,3ES11.3)') 'Faroald alpha-beta sigma, cost estimate (direct, resolution fine, coarse):',c_dir,c_fine,c_coarse
  if (res_mode >= 0) then
    write(u6,'(1X,2A)') 'Faroald alpha-beta sigma uses: ',trim(Path(res_mode))
  else
    write(u6,'(1X,A)') 'Faroald alpha-beta sigma: path timed in the first sigma calls'
  end if
  ! for the verification: whether the timed choice was requested (FATImed),
  ! not which path it picks (that depends on the machine)
  if (timed) then
    one_val(1) = One
    call Add_Info('FARO_TIMED',one_val,1,1)
  end if
end subroutine res_choose

!> The work of the direct loops (opposite_spin_dir): el the elements of the
!> vector updates, op their number (one per alpha excitation whose integral
!> is allowed by symmetry, for singlets only ka >= kb), gs the gathered and
!> scattered elements
subroutine dir_counts(el,op,gs)
  real(kind=wp), intent(out) :: el, op, gs
  integer(kind=iwp) :: b, ca, ea, ga, ka, kb, kc, n2, nch, nk, sk
  real(kind=wp) :: na
  integer(kind=iwp), allocatable :: psym(:)
  real(kind=wp), allocatable :: h(:,:), m(:,:)
  n2 = ras_norb**2
  call mma_allocate(psym,n2,label='res_psym')
  do kb=1,n2
    psym(kb) = ieor(ras_osym(mod(kb-1,ras_norb)+1)-1,ras_osym((kb-1)/ras_norb+1)-1)
  end do
  ! h(ka,ca): the alpha excitations of pair ka of the strings of group ca;
  ! m(kb,ca): those that couple with the beta pair kb
  call mma_allocate(h,n2,sa%ncls,label='res_h')
  call mma_allocate(m,n2,sa%ncls,label='res_m')
  h(:,:) = Zero
  do ca=1,sa%ncls
    do ga=sa%cls_off(ca)+1,sa%cls_off(ca)+sa%cls_nstr(ca)
      do ea=sa%ex_off(ga)+1,sa%ex_off(ga+1)
        ka = (sa%ex_q(ea)-1)*ras_norb+sa%ex_p(ea)
        h(ka,ca) = h(ka,ca)+One
      end do
    end do
  end do
  m(:,:) = Zero
  do ca=1,sa%ncls
    do kb=1,n2
      sk = psym(kb)
      do ka=merge(kb,1,ras_singlet),n2
        if (psym(ka) == sk) m(kb,ca) = m(kb,ca)+h(ka,ca)
      end do
    end do
  end do
  kc = chunk_size()
  el = Zero
  op = Zero
  gs = Zero
  do b=1,nbat
    kb = (bat_x(b)-1)*ras_norb+bat_v(b)
    nk = bat_off(b+1)-bat_off(b)
    nch = (nk+kc-1)/kc
    na = Zero
    do ca=1,sa%ncls
      if (blk_off(ca,bat_cj(b)) >= 0) then
        na = na+m(kb,ca)
        gs = gs+real(nk,kind=wp)*real(sa%cls_nstr(ca),kind=wp)
      end if
      if (blk_off(ca,bat_ci(b)) >= 0) gs = gs+real(2*nk,kind=wp)*real(sa%cls_nstr(ca),kind=wp)
    end do
    el = el+real(nk,kind=wp)*na
    op = op+real(nch,kind=wp)*na
  end do
  call mma_deallocate(m)
  call mma_deallocate(h)
  call mma_deallocate(psym)
end subroutine dir_counts

!> The work of the resolution with the blocks boff/bsym/okb
!> (opposite_spin_res): gs the gathered and scattered elements, nc the
!> DGEMM calls, fl their multiply-adds
subroutine res_counts(nb,boff,bsym,okb,gs,nc,fl)
  integer(kind=iwp), intent(in) :: nb, boff(nb+1), bsym(nb)
  logical(kind=iwp), intent(in) :: okb(nb,sb%ncls)
  real(kind=wp), intent(out) :: gs, nc, fl
  integer(kind=iwp) :: cbj, e, ib, iblk, jb, nk, nt, nu, tsym, usym
  gs = Zero
  nc = Zero
  fl = Zero
  do iblk=1,nb
    nk = boff(iblk+1)-boff(iblk)
    do jb=1,sb%nstr
      cbj = sb%str_cls(jb)
      if (.not. okb(iblk,cbj)) cycle
      usym = ieor(ieor(ras_lsym-1,sb%cls_sym(cbj)-1),bsym(iblk)-1)+1
      nu = res_ns(usym)
      if (nu == 0) cycle
      ! gather and scatter (the scatter of Ib = jb's share: n per K)
      gs = gs+real(nk,kind=wp)*real(nu+2*ras_norb,kind=wp)
      do e=sb%ex_off(jb)+1,sb%ex_off(jb+1)
        ib = sb%ex_j(e)
        if (.not. okb(iblk,sb%str_cls(ib))) cycle
        tsym = ieor(ieor(usym-1,ras_osym(sb%ex_p(e))-1),ras_osym(sb%ex_q(e))-1)+1
        nt = res_ns(tsym)
        if (nt == 0) cycle
        nc = nc+One
        fl = fl+real(nk,kind=wp)*real(nu,kind=wp)*real(nt,kind=wp)
      end do
    end do
  end do
end subroutine res_counts

function chunk_size() result(kc)
  integer(kind=iwp) :: kc
  integer(kind=iwp) :: mxmem
  call mma_maxDBLE(mxmem)
  kc = max(1,min(mxbat,512,mxmem/(8*max(1,sa%nstr))))
end function chunk_size

!> The same-spin double excitations of each string within the strings of s
!> (lists, if they fit in a quarter of the available memory).
!> The class of J follows from that of I: occ_key is linear in the electrons
!> of the partitions, key(J) = key(I)+r(t)+r(v)-r(u)-r(x) with r(p) the
!> radix of the partition of orbital p, so the candidates without a class
!> of s are skipped before the address lookup.
!> Only the quadruples (t,u,v,x) of the operator symmetry op are kept
!> (op = 1 for dx, see below; another one for dxo): the lists serve
!> the sigma and the densities within the CI symmetry, where same-spin
!> excitations couple strings of the same symmetry only.
subroutine mk_doubles(s,op,dl)
  type(ras_spin), intent(in) :: s
  integer(kind=iwp), intent(in) :: op
  type(dex_list), intent(inout) :: dl
  integer(kind=iwp) :: d, dd, g, j, k, key_d, key_i, key_t, kmax, mxmem, n, p, pass_, r_orb(30), stux, sux, t, u, v, x
  logical(kind=iwp), allocatable :: key_ok(:)

  ! r_orb(p): the radix of the partition of orbital p; key_ok(key): a class
  ! of s has the packed occupation key
  do k=1,ras_np
    do p=ras_pos(k)+1,ras_pos(k)+ras_o(k)
      r_orb(p) = ras_rdx(k)
    end do
  end do
  kmax = sum(ras_o(1:ras_np)*ras_rdx(1:ras_np))
  call mma_allocate(key_ok,[0,kmax],label='ras_key_ok')
  key_ok(:) = .false.
  do k=1,s%nocc
    key_ok(s%occ_skey(k)) = .true.
  end do
  call mma_allocate(dl%off,s%nstr+1,label='ras_dex_off')
  do pass_=1,2
    n = 0
    do g=1,s%nstr
      dl%off(g) = n
      key_i = occ_key(s%cls_n(:,s%str_cls(g)))
      do u=2,ras_norb
        if (.not. btest(s%str(g),u-1)) cycle
        do x=1,u-1
          d = Faro_ann2(x,u,s%str(g))
          if (d == -1) cycle
          key_d = key_i-r_orb(u)-r_orb(x)
          sux = ieor(ras_osym(u)-1,ras_osym(x)-1)
          do t=2,ras_norb
            if (btest(d,t-1)) cycle
            key_t = key_d+r_orb(t)
            stux = ieor(sux,ras_osym(t)-1)
            do v=1,t-1
              if (ras_osym(v) /= Mul(stux+1,op)) cycle
              k = key_t+r_orb(v)
              if ((k < 0) .or. (k > kmax)) cycle
              if (.not. key_ok(k)) cycle
              dd = Faro_cre2(t,v,d)
              if (dd == -1) cycle
              j = str_index(s,ibits(dd,0,31))
              if (j == 0) cycle
              n = n+1
              if (pass_ == 2) then
                dl%j(n) = j
                dl%sgn(n) = Faro_fase(dd)
                dl%tuvx(n) = pack4(t,u,v,x)
              end if
            end do
          end do
        end do
      end do
    end do
    dl%off(s%nstr+1) = n
    if (pass_ == 1) then
      call mma_maxDBLE(mxmem)
      if (3*n > mxmem/4) then
        call mma_deallocate(dl%off)
        call mma_deallocate(key_ok)
        dl%has = .false.
        dl%sym = op
        return
      end if
      dl%n = n
      call mma_allocate(dl%j,max(1,n),label='ras_dex_j')
      call mma_allocate(dl%sgn,max(1,n),label='ras_dex_sgn')
      call mma_allocate(dl%tuvx,max(1,n),label='ras_dex_tuvx')
    end if
  end do
  call mma_deallocate(key_ok)
  dl%has = .true.
  dl%sym = op
end subroutine mk_doubles

!> The single and double excitation lists of s copied to d (the same
!> classes and strings: equal numbers of alpha and beta electrons).
subroutine copy_excitations(s,d)
  type(ras_spin), intent(in) :: s
  type(ras_spin), intent(inout) :: d
  integer(kind=iwp) :: n
  if ((d%nstr /= s%nstr) .or. (d%ncls /= s%ncls)) then
    write(u6,*) 'faroald_ras: alpha and beta strings differ',s%nstr,d%nstr,s%ncls,d%ncls
    call Abend()
  end if
  if (any(d%str(1:d%nstr) /= s%str(1:s%nstr))) then
    write(u6,*) 'faroald_ras: alpha and beta strings differ'
    call Abend()
  end if
  n = s%nex
  d%nex = n
  call mma_allocate(d%ex_off,s%nstr+1,label='ras_ex_off')
  call mma_allocate(d%ex_p,max(1,n),label='ras_ex_p')
  call mma_allocate(d%ex_q,max(1,n),label='ras_ex_q')
  call mma_allocate(d%ex_sgn,max(1,n),label='ras_ex_sgn')
  call mma_allocate(d%ex_j,max(1,n),label='ras_ex_j')
  d%ex_off(:) = s%ex_off(:)
  d%ex_p(:) = s%ex_p(:)
  d%ex_q(:) = s%ex_q(:)
  d%ex_sgn(:) = s%ex_sgn(:)
  d%ex_j(:) = s%ex_j(:)
  call mma_allocate(d%exs_off,ras_nsym+1,max(1,s%nstr),label='ras_exs_off')
  d%exs_off(:,:) = s%exs_off(:,:)
  call copy_dex(s,s%dx,d%dx)
end subroutine copy_excitations

!> A list of double excitations of the strings of s copied (to the other
!> spin with the same strings).
subroutine copy_dex(s,a,b)
  type(ras_spin), intent(in) :: s
  type(dex_list), intent(in) :: a
  type(dex_list), intent(inout) :: b
  integer(kind=iwp) :: n
  b%has = a%has
  b%sym = a%sym
  if (.not. a%has) return
  n = a%n
  b%n = n
  call mma_allocate(b%off,s%nstr+1,label='ras_dex_off')
  call mma_allocate(b%j,max(1,n),label='ras_dex_j')
  call mma_allocate(b%sgn,max(1,n),label='ras_dex_sgn')
  call mma_allocate(b%tuvx,max(1,n),label='ras_dex_tuvx')
  b%off(:) = a%off(:)
  b%j(:) = a%j(:)
  b%sgn(:) = a%sgn(:)
  b%tuvx(:) = a%tuvx(:)
end subroutine copy_dex

!> (t,u,v,x) packed into one integer, and back.
pure function pack4(t,u,v,x) result(k)
  integer(kind=iwp), intent(in) :: t, u, v, x
  integer(kind=iwp) :: k
  k = (t-1)+ras_norb*((u-1)+ras_norb*((v-1)+ras_norb*(x-1)))
end function pack4

pure subroutine unpack4(k,t,u,v,x)
  integer(kind=iwp), intent(in) :: k
  integer(kind=iwp), intent(out) :: t, u, v, x
  integer(kind=iwp) :: r
  r = k
  t = mod(r,ras_norb)+1
  r = r/ras_norb
  u = mod(r,ras_norb)+1
  r = r/ras_norb
  v = mod(r,ras_norb)+1
  x = r/ras_norb+1
end subroutine unpack4

!> Position (1-based) of the determinant |deta detb> in the RAS vector of
!> its symmetry, 0 if it is not in the RAS space.
function Faro_RAS_addr(deta,detb) result(k)
  integer(kind=iwp), intent(in) :: deta, detb
  integer(kind=iwp) :: ca, cb, ga, gb, isym, k
  k = 0
  ga = str_index(sa,deta)
  if (ga == 0) return
  gb = str_index(sb,detb)
  if (gb == 0) return
  ca = sa%str_cls(ga)
  cb = sb%str_cls(gb)
  isym = Mul(sa%cls_sym(ca),sb%cls_sym(cb))
  if (blk_sym(ca,cb,isym) < 0) return
  k = blk_sym(ca,cb,isym)+sa%str_idx(ga)+(sb%str_idx(gb)-1)*sa%cls_nstr(ca)
end function Faro_RAS_addr

!> The RAS vector from Faroald's full determinant matrix psi(Faro_ndeta,Faro_ndetb)
!> (lexical ranks of the whole strings); for verification.
subroutine Faro_RAS_from_full(psi,vec)
  real(kind=wp), intent(in) :: psi(:,:)
  real(kind=wp), intent(out) :: vec(Faro_n_ras)
  integer(kind=iwp) :: ca, cb, ia, ib, k
  do cb=1,sb%ncls
    do ca=1,sa%ncls
      if (blk_off(ca,cb) < 0) cycle
      k = blk_off(ca,cb)
      do ib=1,sb%cls_nstr(cb)
        do ia=1,sa%cls_nstr(ca)
          k = k+1
          vec(k) = psi(Faro_lexrank(sa%str(sa%cls_off(ca)+ia)),Faro_lexrank(sb%str(sb%cls_off(cb)+ib)))
        end do
      end do
    end do
  end do
end subroutine Faro_RAS_from_full

!> Faroald's full determinant matrix from the RAS vector (zero outside the
!> RAS space); for verification.
subroutine Faro_RAS_to_full(vec,psi)
  real(kind=wp), intent(in) :: vec(Faro_n_ras)
  real(kind=wp), intent(out) :: psi(:,:)
  integer(kind=iwp) :: ca, cb, ia, ib, k
  psi(:,:) = Zero
  do cb=1,sb%ncls
    do ca=1,sa%ncls
      if (blk_off(ca,cb) < 0) cycle
      k = blk_off(ca,cb)
      do ib=1,sb%cls_nstr(cb)
        do ia=1,sa%cls_nstr(ca)
          k = k+1
          psi(Faro_lexrank(sa%str(sa%cls_off(ca)+ia)),Faro_lexrank(sb%str(sb%cls_off(cb)+ib))) = vec(k)
        end do
      end do
    end do
  end do
end subroutine Faro_RAS_to_full

!> sgm = H vec in the RAS space, no core energy:
!> H = sum_tu h_tu E_tu + 1/2 sum_tuvx g_tuvx (E_tu E_vx - delta_uv E_tx)
!> (string-driven, Olsen et al., J. Chem. Phys. 89, 2185 (1988); see the
!> module header for the same-spin/opposite-spin split).
!> h(norb,norb), g(norb,norb,norb,norb) (in): the integrals over the
!> orbitals of Faroald, chemists' notation, of the symmetry iCSym x iSSym,
!> g(t,u,v,x) = g(v,x,t,u); Hermitian (h(p,q) = h(q,p), g(t,u,v,x) =
!> g(u,t,x,v)) unless NonHerm.
!> vec (in): the RAS vector of symmetry iCSym, at least Faro_RAS_ndet(iCSym)
!> elements in the block layout of blk_sym; sgm (out): that of symmetry
!> iSSym, at least Faro_RAS_ndet(iSSym) elements (the rest is not set).
!> iCSym, iSSym (in, optional): default the CI symmetry.
!> NonHerm (in, optional): h and g are not Hermitian (default .false.).
!> The same-spin loops apply the adjoint of the excitation they generate
!> (h(p,q) to J = a+_p a_q I gives sgm(I) += h(p,q) <I|a+_q a_p|J> vec(J)),
!> the alpha-beta ones the excitation itself: for a non-Hermitian operator
!> the same-spin part gets h(q,p) and g(u,t,x,v) (hs, gs), else h and g.
subroutine Faro_RAS_sigma(h,g,vec,sgm,iCSym,iSSym,NonHerm)
  real(kind=wp), intent(in) :: h(ras_norb,ras_norb), g(ras_norb,ras_norb,ras_norb,ras_norb), vec(:)
  real(kind=wp), intent(out) :: sgm(:)
  integer(kind=iwp), intent(in), optional :: iCSym, iSSym
  logical(kind=iwp), intent(in), optional :: NonHerm
  integer(kind=iwp) :: op, sc, ss, t, u, v, x
  logical(kind=iwp) :: nh
  real(kind=wp), allocatable :: gs(:,:,:,:), hs(:,:), sT(:), vT(:)

  sc = ras_lsym
  ss = ras_lsym
  if (present(iCSym)) sc = iCSym
  if (present(iSSym)) ss = iSSym
  nh = .false.
  if (present(NonHerm)) nh = NonHerm
  call Faro_RAS_check_size('Faro_RAS_sigma: vec',size(vec,kind=iwp),ras_nsv(sc))
  call Faro_RAS_check_size('Faro_RAS_sigma: sgm',size(sgm,kind=iwp),ras_nsv(ss))
  op = Mul(sc,ss)
  call need_dex(op)
  if (nh) then
    call mma_allocate(hs,ras_norb,ras_norb,label='ras_hs')
    call mma_allocate(gs,ras_norb,ras_norb,ras_norb,ras_norb,label='ras_gs')
    hs(:,:) = transpose(h(:,:))
    do x=1,ras_norb
      do v=1,ras_norb
        do u=1,ras_norb
          do t=1,ras_norb
            gs(t,u,v,x) = g(u,t,x,v)
          end do
        end do
      end do
    end do
  end if
  sgm(1:ras_nsv(ss)) = Zero
  ! beta-beta: the columns of the blocks
  if (nh) then
    call same_spin_op(sa,sb,blk_sym(:,:,ss),blk_sym(:,:,sc),op,hs,gs,vec,sgm)
  else
    call same_spin_op(sa,sb,blk_sym(:,:,ss),blk_sym(:,:,sc),op,h,g,vec,sgm)
  end if
  if (ras_singlet) then
    ! half of alpha-beta, then sgm := sgm + sgm^T. Also for vec and sgm of
    ! different symmetries: the spin-adapted singlet vectors of every
    ! spatial symmetry are symmetric under the exchange of the alpha and
    ! beta strings, H is spin-free and g(t,u,v,x) = g(v,x,t,u), so the
    ! alpha-alpha part is the transpose of the beta-beta part and the
    ! alpha-beta pairs tu < vx the transpose of those with tu > vx
    call opposite_spin(g,vec,sgm,sc,ss)
    call sym_add(sgm,ss)
  else
    ! alpha-alpha: the columns of the transposed blocks
    call mma_allocate(vT,max(1,ras_nsv(sc),ras_nsv(ss)),label='ras_vT')
    call mma_allocate(sT,max(1,ras_nsv(ss)),label='ras_sT')
    call transpose_blocks(vec,vT,.true.,sc)
    sT(:) = Zero
    if (nh) then
      call same_spin_op(sb,sa,blk_symT(:,:,ss),blk_symT(:,:,sc),op,hs,gs,vT,sT)
    else
      call same_spin_op(sb,sa,blk_symT(:,:,ss),blk_symT(:,:,sc),op,h,g,vT,sT)
    end if
    call transpose_blocks(sT,vT,.false.,ss)
    sgm(1:ras_nsv(ss)) = sgm(1:ras_nsv(ss))+vT(1:ras_nsv(ss))
    call mma_deallocate(vT)
    call mma_deallocate(sT)
    ! alpha-beta
    call opposite_spin(g,vec,sgm,sc,ss)
  end if
  call mma_deallocate(hs,safe='*')
  call mma_deallocate(gs,safe='*')

end subroutine Faro_RAS_sigma

!> Abend unless an array of n elements holds the nmin of a RAS vector
!> (what: the routine and argument, for the message).
subroutine Faro_RAS_check_size(what,n,nmin)
  character(len=*), intent(in) :: what
  integer(kind=iwp), intent(in) :: n, nmin
  if (n >= nmin) return
  write(u6,*) trim(what)//': array too short',n,nmin
  call Abend()
end subroutine Faro_RAS_check_size

!> same_spin with the same-spin doubles of the operator symmetry op (those
!> of the column spin c: dx for op = 1, dxo else; see need_dex).
subroutine same_spin_op(r,c,offI,offJ,op,h,g,vec,sgm)
  type(ras_spin), intent(in) :: r, c
  integer(kind=iwp), intent(in) :: offI(:,:), offJ(:,:), op
  real(kind=wp), intent(in) :: h(ras_norb,ras_norb), g(ras_norb,ras_norb,ras_norb,ras_norb), vec(:)
  real(kind=wp), intent(inout) :: sgm(:)
  if (op == 1) then
    call same_spin(r,c,offI,offJ,op,c%dx,h,g,vec,sgm)
  else
    call same_spin(r,c,offI,offJ,op,c%dxo,h,g,vec,sgm)
  end if
end subroutine same_spin_op

!> Singlets: v := v + v^T (v^T: alpha and beta strings exchanged).
subroutine sym_add(v,isym)
  real(kind=wp), intent(inout) :: v(:)
  integer(kind=iwp), intent(in) :: isym
  integer(kind=iwp) :: ca, cb, ia, ib, na, nb, o, oT
  real(kind=wp) :: w
  do cb=1,sb%ncls
    do ca=cb,sa%ncls
      if (blk_sym(ca,cb,isym) < 0) cycle
      na = sa%cls_nstr(ca)
      nb = sb%cls_nstr(cb)
      o = blk_sym(ca,cb,isym)
      oT = blk_sym(cb,ca,isym)
      if (ca == cb) then
        do ib=1,nb
          v(o+ib+(ib-1)*na) = Two*v(o+ib+(ib-1)*na)
          do ia=ib+1,na
            w = v(o+ia+(ib-1)*na)+v(o+ib+(ia-1)*na)
            v(o+ia+(ib-1)*na) = w
            v(o+ib+(ia-1)*na) = w
          end do
        end do
      else
        do ib=1,nb
          do ia=1,na
            w = v(o+ia+(ib-1)*na)+v(oT+ib+(ia-1)*nb)
            v(o+ia+(ib-1)*na) = w
            v(oT+ib+(ia-1)*nb) = w
          end do
        end do
      end if
    end do
  end do
end subroutine sym_add

!> forward: v (blocks na x nb) -> w (blocks nb x na); backward the inverse;
!> the vectors of symmetry isym.
subroutine transpose_blocks(v,w,forward,isym)
  real(kind=wp), intent(in) :: v(:)
  real(kind=wp), intent(out) :: w(:)
  logical(kind=iwp), intent(in) :: forward
  integer(kind=iwp), intent(in) :: isym
  integer(kind=iwp) :: ca, cb, ia, ib, na, nb, o, oT
  do cb=1,sb%ncls
    do ca=1,sa%ncls
      if (blk_sym(ca,cb,isym) < 0) cycle
      na = sa%cls_nstr(ca)
      nb = sb%cls_nstr(cb)
      o = blk_sym(ca,cb,isym)
      oT = blk_symT(cb,ca,isym)
      do ib=1,nb
        do ia=1,na
          if (forward) then
            w(oT+ib+(ia-1)*nb) = v(o+ia+(ib-1)*na)
          else
            w(o+ia+(ib-1)*na) = v(oT+ib+(ia-1)*nb)
          end if
        end do
      end do
    end do
  end do
end subroutine transpose_blocks

!> The same-spin part of sigma for the column spin c (row spin r): for each
!> column string I the coefficients f(J) = <I|H_c|J> (one-electron and
!> normal-ordered two-electron same-spin terms), then
!> sgm(:,I) += f(J) vec(:,J) over the row classes of both blocks: for a
!> chunk of ss_chunk strings I of a column group at a time, per group of J
!> one DGEMM if at least an eighth of that block of f is filled, else per
!> element. offI,
!> offJ are the block offsets (row class, column class) of sgm and vec, op
!> the symmetry of the operator, dl the same-spin doubles of that symmetry.
!> comp(cj,ci): some row class cr is allowed with both column classes ci
!> (offI >= 0) and cj (offJ >= 0), i.e. an excitation between strings of ci and cj of
!> the column spin can contribute; the rest is skipped by the same-spin
!> loops (RAS: most pairs of occupation classes have no common partner).
subroutine col_pairs(r,c,offI,offJ,comp)
  type(ras_spin), intent(in) :: r, c
  integer(kind=iwp), intent(in) :: offI(:,:), offJ(:,:)
  logical(kind=iwp), allocatable, intent(out) :: comp(:,:)
  integer(kind=iwp) :: ci, cj, cr
  call mma_allocate(comp,max(1,c%ncls),max(1,c%ncls),label='ras_comp')
  comp(:,:) = .false.
  do ci=1,c%ncls
    do cj=1,c%ncls
      do cr=1,r%ncls
        if ((offI(cr,ci) >= 0) .and. (offJ(cr,cj) >= 0)) then
          comp(cj,ci) = .true.
          exit
        end if
      end do
    end do
  end do
end subroutine col_pairs

subroutine same_spin(r,c,offI,offJ,op,dl,h,g,vec,sgm)
  type(ras_spin), intent(in) :: r, c
  integer(kind=iwp), intent(in) :: offI(:,:), offJ(:,:), op
  type(dex_list), intent(in) :: dl
  real(kind=wp), intent(in) :: h(ras_norb,ras_norb), g(ras_norb,ras_norb,ras_norb,ras_norb), vec(:)
  real(kind=wp), intent(inout) :: sgm(:)
  integer(kind=iwp) :: ci, cj, cr, d, dd, e, gi, gj, i0, ii, ij, mxmem, n_i, n_j, nch, nmax, nr, ntl, o0, oi, oj, t, u, v, x
  real(kind=wp) :: fv
  logical(kind=iwp) :: done
  integer(kind=iwp), allocatable :: cnt(:), tl(:), tp(:)
  real(kind=wp), allocatable :: F(:,:)
  logical(kind=iwp), allocatable :: comp(:,:), dense(:), mark(:)

  ! on the GPU if there is one
  call same_spin_gpu(r,c,offI,offJ,op,dl,h,g,vec,sgm,done)
  if (done) return
  call col_pairs(r,c,offI,offJ,comp)
  ! F(J,I) = <I|H_c|J> for the strings I of a chunk of a column group (all
  ! J). The chunk is a fixed number of strings (ss_chunk), so that the
  ! summation order (and the choice between DGEMM and the element path)
  ! depends on the input only, not on the free memory. F needs nstr*ss_chunk
  ! words; a CI vector holds at least nstr determinants per string of the
  ! other spin, so a space whose vectors fit never needs more than a small
  ! part of the memory here: if F does not fit, the space cannot be handled
  ! anyway. Only the elements touched (tl, per string I of the chunk
  ! tl(tp(ii-1)+1:tp(ii))) are reset after use.
  nmax = 0
  do ci=1,c%ncls
    if (any(comp(:,ci))) nmax = max(nmax,c%cls_nstr(ci))
  end do
  nch = max(1,min(nmax,ss_chunk))
  call mma_maxDBLE(mxmem)
  if (Three*real(c%nstr,kind=wp)*real(nch,kind=wp) > Half*real(mxmem,kind=wp)) &
    call SysAbendMsg('same_spin','Faroald: not enough memory','for the same-spin coefficient block')
  call mma_allocate(F,max(1,c%nstr),nch,label='ras_F')
  call mma_allocate(tl,max(1,c%nstr*nch),label='ras_tl')
  call mma_allocate(tp,[0,nch],label='ras_tp')
  call mma_allocate(mark,max(1,c%nstr),label='ras_mark')
  call mma_allocate(cnt,max(1,c%ncls),label='ras_cnt')
  call mma_allocate(dense,max(1,c%ncls),label='ras_dense')
  F(:,:) = Zero
  mark(:) = .false.
  do ci=1,c%ncls
    ! (no row class allowed with the class of I: no contribution)
    if (.not. any(comp(:,ci))) cycle
    do i0=0,c%cls_nstr(ci)-1,nch
      n_i = min(nch,c%cls_nstr(ci)-i0)
      cnt(:) = 0
      ntl = 0
      tp(0) = 0
      do ii=1,n_i
        gi = c%cls_off(ci)+i0+ii
        ! one-electron: J = a+_p a_q I (the pairs of the operator symmetry)
        do e=c%exs_off(op,gi)+1,c%exs_off(op+1,gi)
          gj = c%ex_j(e)
          if (.not. comp(c%str_cls(gj),ci)) cycle
          call ss_add(F(:,ii),mark,cnt,c%str_cls(gj),gj,c%ex_sgn(e)*h(c%ex_p(e),c%ex_q(e)),tl,ntl)
        end do
        ! two-electron, same spin: J = a+_t a+_v a_x a_u I, t > v, u > x
        if (dl%has) then
          do e=dl%off(gi)+1,dl%off(gi+1)
            gj = dl%j(e)
            if (.not. comp(c%str_cls(gj),ci)) cycle
            call unpack4(dl%tuvx(e),t,u,v,x)
            call ss_add(F(:,ii),mark,cnt,c%str_cls(gj),gj,dl%sgn(e)*(g(t,u,v,x)-g(t,x,v,u)),tl,ntl)
          end do
        else
          do u=2,ras_norb
            if (.not. btest(c%str(gi),u-1)) cycle
            do x=1,u-1
              d = Faro_ann2(x,u,c%str(gi))
              if (d == -1) cycle
              do t=2,ras_norb
                if (btest(d,t-1)) cycle
                do v=1,t-1
                  dd = Faro_cre2(t,v,d)
                  if (dd == -1) cycle
                  gj = str_index(c,ibits(dd,0,31))
                  if (gj == 0) cycle
                  if (.not. comp(c%str_cls(gj),ci)) cycle
                  call ss_add(F(:,ii),mark,cnt,c%str_cls(gj),gj,Faro_fase(dd)*(g(t,u,v,x)-g(t,x,v,u)),tl,ntl)
                end do
              end do
            end do
          end do
        end if
        tp(ii) = ntl
        mark(tl(tp(ii-1)+1:ntl)) = .false.
      end do
      ! sigma update, sgm(:,I) += vec(:,J) F(J,I) over the row classes
      ! allowed with both: per group cj of J one DGEMM if at least an eighth
      ! of the block F(J of cj, I of the chunk) is touched, else per element
      do cj=1,c%ncls
        dense(cj) = (cnt(cj) > 0) .and. (Eight*real(cnt(cj),kind=wp) >= real(n_i,kind=wp)*real(c%cls_nstr(cj),kind=wp))
        if (.not. dense(cj)) cycle
        n_j = c%cls_nstr(cj)
        o0 = c%cls_off(cj)
        do cr=1,r%ncls
          if ((offI(cr,ci) < 0) .or. (offJ(cr,cj) < 0)) cycle
          nr = r%cls_nstr(cr)
          if (nr == 0) cycle
          oj = offJ(cr,cj)
          oi = offI(cr,ci)+i0*nr
          call DGEMM_('N','N',nr,n_i,n_j,One,vec(oj+1:oj+nr*n_j),nr,F(o0+1,1),c%nstr,One,sgm(oi+1:oi+nr*n_i),nr)
        end do
      end do
      do ii=1,n_i
        do e=tp(ii-1)+1,tp(ii)
          gj = tl(e)
          cj = c%str_cls(gj)
          fv = F(gj,ii)
          F(gj,ii) = Zero
          if (dense(cj) .or. (fv == Zero)) cycle
          ij = c%str_idx(gj)
          do cr=1,r%ncls
            if ((offI(cr,ci) < 0) .or. (offJ(cr,cj) < 0)) cycle
            nr = r%cls_nstr(cr)
            oi = offI(cr,ci)+(i0+ii-1)*nr
            oj = offJ(cr,cj)+(ij-1)*nr
            sgm(oi+1:oi+nr) = sgm(oi+1:oi+nr)+fv*vec(oj+1:oj+nr)
          end do
        end do
      end do
    end do
  end do
  call mma_deallocate(dense)
  call mma_deallocate(cnt)
  call mma_deallocate(mark)
  call mma_deallocate(tp)
  call mma_deallocate(tl)
  call mma_deallocate(F)
  call mma_deallocate(comp)

end subroutine same_spin

!> same_spin on the GPU (faro_cuda_ss_sigma): the elements F(J,I) of every
!> column string I as a list (the one-electron and the same-spin two-electron
!> terms of same_spin), and sgm(:,I) += sum_J F(J,I) vec(:,J) over the row
!> groups allowed with both, on the device (not in the order of the CPU sums:
!> the same to round-off). Only with the doubles listed (dl%has). done =
!> .false.: nothing was done (sgm is not changed).
subroutine same_spin_gpu(r,c,offI,offJ,op,dl,h,g,vec,sgm,done)
  type(ras_spin), intent(in) :: r, c
  integer(kind=iwp), intent(in) :: offI(:,:), offJ(:,:), op
  type(dex_list), intent(in) :: dl
  real(kind=wp), intent(in) :: h(ras_norb,ras_norb), g(ras_norb,ras_norb,ras_norb,ras_norb), vec(:)
  real(kind=wp), intent(inout) :: sgm(:)
  logical(kind=iwp), intent(out) :: done
# ifdef _CUDA_BLAS_
  integer(kind=iwp) :: e, gi, n, t, u, v, x
  integer(kind=c_int64_t), allocatable :: ej(:), ptr(:)
  real(kind=wp), allocatable :: ev(:)
# endif

  done = .false.
# ifdef _CUDA_BLAS_
  if (.not. dl%has) return
  call gpu_setup()
  if (gpu_state /= 1) return
  n = 0
  do gi=1,c%nstr
    n = n+(c%exs_off(op+1,gi)-c%exs_off(op,gi))+(dl%off(gi+1)-dl%off(gi))
  end do
  call mma_allocate(ptr,c%nstr+1,label='ras_g_ptr')
  call mma_allocate(ej,max(1,n),label='ras_g_ej')
  call mma_allocate(ev,max(1,n),label='ras_g_ev')
  n = 0
  ptr(1) = 0
  do gi=1,c%nstr
    ! one-electron: J = a+_p a_q I (the pairs of the operator symmetry)
    do e=c%exs_off(op,gi)+1,c%exs_off(op+1,gi)
      n = n+1
      ej(n) = c%ex_j(e)
      ev(n) = c%ex_sgn(e)*h(c%ex_p(e),c%ex_q(e))
    end do
    ! two-electron, same spin: J = a+_t a+_v a_x a_u I, t > v, u > x
    do e=dl%off(gi)+1,dl%off(gi+1)
      call unpack4(dl%tuvx(e),t,u,v,x)
      n = n+1
      ej(n) = dl%j(e)
      ev(n) = dl%sgn(e)*(g(t,u,v,x)-g(t,x,v,u))
    end do
    ptr(gi+1) = n
  end do
  done = faro_cuda_ss_sigma(int(c%nstr,kind=c_int64_t),ptr,ej,ev,int(c%str_cls(1:c%nstr),kind=c_int64_t), &
                            int(c%str_idx(1:c%nstr),kind=c_int64_t),int(r%ncls,kind=c_int64_t), &
                            int(r%cls_nstr(1:r%ncls),kind=c_int64_t),int(c%ncls,kind=c_int64_t), &
                            int(offI(1:r%ncls,1:c%ncls),kind=c_int64_t),int(offJ(1:r%ncls,1:c%ncls),kind=c_int64_t), &
                            int(size(vec,kind=iwp),kind=c_int64_t),vec,int(size(sgm,kind=iwp),kind=c_int64_t),sgm) == 1
  call mma_deallocate(ev)
  call mma_deallocate(ej)
  call mma_deallocate(ptr)
  if (.not. done) call gpu_fallback('same-spin sigma')
  if (done .and. (.not. gpu_told_s)) then
    write(u6,'(A)') ' Faroald: the same-spin sigma is computed on the GPU'
    gpu_told_s = .true.
  end if
# else
# include "macros.fh"
  unused_var(r)
  unused_var(c)
  unused_var(offI)
  unused_var(offJ)
  unused_var(op)
  unused_var(dl)
  unused_var(h)
  unused_var(g)
  unused_var(vec)
  unused_var(sgm)
# endif
end subroutine same_spin_gpu

!> same_spin: Fc(k) += val for the string k of group cj; the first touch of
!> k (mark) counts it in cnt(cj) and appends it to tl(1:ntl).
subroutine ss_add(Fc,mark,cnt,cj,k,val,tl,ntl)
  real(kind=wp), intent(inout) :: Fc(:)
  logical(kind=iwp), intent(inout) :: mark(:)
  integer(kind=iwp), intent(inout) :: cnt(:), tl(:), ntl
  integer(kind=iwp), intent(in) :: cj, k
  real(kind=wp), intent(in) :: val
  if (.not. mark(k)) then
    mark(k) = .true.
    cnt(cj) = cnt(cj)+1
    ntl = ntl+1
    tl(ntl) = k
  end if
  Fc(k) = Fc(k)+val
end subroutine ss_add

!> The alpha-beta part: sgm(Ia,Ib) += sum_tuvx g_tuvx <Ia|e^a_tu|Ja>
!> <Ib|e^b_vx|Jb> vec(Ja,Jb), over the determinants of the RAS space only.
!> Per batch of beta excitations Jb_k -> Ib_k (one group, one (v,x)):
!> Cp(k,Ja) = sgn_k vec(Ja,Jb_k) over the alpha strings allowed with Jb,
!> Vw(:,Ia) += sgn g_tuvx Cp(:,Ja) over the alpha excitations Ja -> Ia
!> (vector loops over k), sgm(Ia,Ib_k) += Vw(k,Ia). Singlets: only the
!> pairs tu >= vx (pair key (u-1)*norb+t, the order of the excitation
!> lists), tu = vx with weight 1/2.
!> The alpha-beta part of sigma (as opposite_spin) through the (N-1)-string
!> resolution, in Lucia's loop order: for each batch of K strings (of one
!> symmetry), gather X(K,u) = <K|a_u|Ja> C(Ja,Jb) once per beta string Jb,
!> S(K,t,Ib) += sgn(Ib<-Jb) X G(vx) for every beta excitation Ib = a+_v a_x Jb
!> (one DGEMM over the orbitals u and t of the allowed symmetries), then
!> sigma(a+_t K,Ib) += <Ia|a+_t|K> S(K,t,Ib). done = .false. if not even one
!> K per batch fits in memory (then opposite_spin does it directly).
subroutine opposite_spin_res(mode,g,vec,sgm,done,sc,ss)
  integer(kind=iwp), intent(in) :: mode, sc, ss
  real(kind=wp), intent(in) :: g(ras_norb,ras_norb,ras_norb,ras_norb), vec(:)
  real(kind=wp), intent(inout) :: sgm(:)
  logical(kind=iwp), intent(out) :: done
  integer(kind=iwp) :: ka, kb, maxkb, mxmem, n, nsb, t, tl, u, ul, v, x
  real(kind=wp) :: w
  real(kind=wp), allocatable :: Gp(:,:,:,:)

  done = .false.
  n = ras_norb
  nsb = sb%nstr
  call mma_maxDBLE(mxmem)
  maxkb = int((real(mxmem,kind=wp)/Three-real(n,kind=wp)**4)/(real(n,kind=wp)*real(nsb+1,kind=wp)),kind=iwp)
  if (maxkb < 1) return
  done = .true.
  ! Gp(u',t',v,x): the weight of a+_t a_u a+_v a_x (u', t' in the symmetry order)
  call mma_allocate(Gp,n,n,n,n,label='res_Gp')
  Gp(:,:,:,:) = Zero
  do x=1,n
    do v=1,n
      kb = (x-1)*n+v
      do tl=1,n
        t = res_ord(tl)
        do ul=1,n
          u = res_ord(ul)
          ka = (u-1)*n+t
          if (ras_singlet .and. (ka < kb)) cycle
          w = g(t,u,v,x)
          if (ras_singlet .and. (ka == kb)) w = Half*w
          Gp(ul,tl,v,x) = w
        end do
      end do
    end do
  end do
  if (mode == 1) then
    maxkb = min(maxkb,maxval(res_boff(2:res_nblk+1)-res_boff(1:res_nblk)))
  else
    maxkb = min(maxkb,maxval(res_cboff(2:res_ncb+1)-res_cboff(1:res_ncb)))
  end if
  if (allocated(res_Sw)) then
    if (size(res_Sw,kind=iwp) < maxkb*n*nsb) call mma_deallocate(res_Sw)
  end if
  if (.not. allocated(res_Sw)) call mma_allocate(res_Sw,maxkb*n*nsb,label='res_Sw')
  if (allocated(res_Xw)) then
    if (size(res_Xw,kind=iwp) < maxkb*n) call mma_deallocate(res_Xw)
  end if
  if (.not. allocated(res_Xw)) call mma_allocate(res_Xw,maxkb*n,label='res_Xw')
  if (mode == 1) then
    call res_blocks(res_nblk,res_boff,res_bsym,res_okb,Gp,size(res_Xw,kind=iwp),res_Xw,size(res_Sw,kind=iwp),res_Sw,maxkb,vec,sgm, &
                    sc,ss)
  else
    call res_blocks(res_ncb,res_cboff,res_cbsym,res_cokb,Gp,size(res_Xw,kind=iwp),res_Xw,size(res_Sw,kind=iwp),res_Sw,maxkb,vec, &
                    sgm,sc,ss)
  end if
  call mma_deallocate(Gp)
end subroutine opposite_spin_res

!> The orbitals u with a_u (alpha string of the beta group cb in a vector
!> of symmetry isym) in a K block of symmetry ks: those of symmetry
!> isym x sym(cb) x ks (usym), nu of them from res_soff(usym)+1 (u0) in
!> res_ord.
subroutine res_u_range(isym,cb,ks,usym,nu,u0)
  integer(kind=iwp), intent(in) :: isym, cb, ks
  integer(kind=iwp), intent(out) :: usym, nu, u0
  usym = Mul(Mul(isym,sb%cls_sym(cb)),ks)
  nu = res_ns(usym)
  u0 = res_soff(usym)
end subroutine res_u_range

!> The blocks of K of opposite_spin_res (fine or coarse, see res_mode).
subroutine res_blocks(nb,boff,bsym,okb,Gp,nX,Xs,nS,S,maxkb,vec,sgm,sc,ss)
  integer(kind=iwp), intent(in) :: nb, boff(nb+1), bsym(nb), nX, nS, maxkb, sc, ss
  logical(kind=iwp), intent(in) :: okb(nb,sb%ncls)
  real(kind=wp), intent(in) :: Gp(ras_norb,ras_norb,ras_norb,ras_norb), vec(:)
  ! X(kk,ul) at kk+(ul-1)*nkb, S(kk,t',ib) at kk+(t'-1)*nkb+(ib-1)*nkb*norb
  real(kind=wp), intent(inout) :: Xs(nX), S(nS), sgm(:)
  integer(kind=iwp) :: ca, cbi, cbj, e, ia, ib, iblk, jb, k0, k1, kc, kk, ks, n, nkb, nsb, nt, nu, o, op, r, t, t0, tl, tsym, u, &
                       u0, ul, usym, v, x
  logical(kind=iwp) :: any_x
  n = ras_norb
  nsb = sb%nstr
  ! the symmetry of the operator: sym(t) = sym(u) x sym(v) x sym(x) x op
  op = Mul(sc,ss)
  do iblk=1,nb
    ks = bsym(iblk)
    do k0=boff(iblk)+1,boff(iblk+1),maxkb
      k1 = min(k0+maxkb-1,boff(iblk+1))
      nkb = k1-k0+1
      do ib=1,nsb
        if (okb(iblk,sb%str_cls(ib))) S((ib-1)*nkb*n+1:ib*nkb*n) = Zero
      end do
      do jb=1,nsb
        cbj = sb%str_cls(jb)
        if (.not. okb(iblk,cbj)) cycle
        call res_u_range(sc,cbj,ks,usym,nu,u0)
        if (nu == 0) cycle
        ! X(K,u) = <K|a_u|Ja> C(Ja,Jb), Ja = a+_u K
        any_x = .false.
        do ul=1,nu
          u = res_ord(u0+ul)
          do kk=1,nkb
            kc = k0+kk-1
            r = res_cre(u,kc)
            Xs(kk+(ul-1)*nkb) = Zero
            if (r == 0) cycle
            ia = abs(r)
            ca = sa%str_cls(ia)
            if (blk_sym(ca,cbj,sc) < 0) cycle
            o = blk_sym(ca,cbj,sc)+sa%str_idx(ia)+(sb%str_idx(jb)-1)*sa%cls_nstr(ca)
            if (r > 0) then
              Xs(kk+(ul-1)*nkb) = vec(o)
            else
              Xs(kk+(ul-1)*nkb) = -vec(o)
            end if
            any_x = .true.
          end do
        end do
        if (.not. any_x) cycle
        ! S(:,t,Ib) += sgn X G(u,t;vx) for each beta excitation Ib = a+_v a_x Jb
        do e=sb%ex_off(jb)+1,sb%ex_off(jb+1)
          ib = sb%ex_j(e)
          v = sb%ex_p(e)
          x = sb%ex_q(e)
          tsym = Mul(Mul(Mul(usym,ras_osym(v)),ras_osym(x)),op)
          nt = res_ns(tsym)
          if (nt == 0) cycle
          t0 = res_soff(tsym)
          if (.not. okb(iblk,sb%str_cls(ib))) cycle
          call DGEMM_('N','N',nkb,nt,nu,real(sb%ex_sgn(e),kind=wp),Xs,nkb,Gp(u0+1,t0+1,v,x),n,One,S(1+t0*nkb+(ib-1)*nkb*n),nkb)
        end do
      end do
      ! sigma(Ia,Ib) += <Ia|a+_t|K> S(K,t,Ib)
      do ib=1,nsb
        cbi = sb%str_cls(ib)
        if (.not. okb(iblk,cbi)) cycle
        do tl=1,n
          t = res_ord(tl)
          do kk=1,nkb
            r = res_cre(t,k0+kk-1)
            if (r == 0) cycle
            ia = abs(r)
            ca = sa%str_cls(ia)
            if (blk_sym(ca,cbi,ss) < 0) cycle
            o = blk_sym(ca,cbi,ss)+sa%str_idx(ia)+(sb%str_idx(ib)-1)*sa%cls_nstr(ca)
            if (r > 0) then
              sgm(o) = sgm(o)+S(kk+(tl-1)*nkb+(ib-1)*nkb*n)
            else
              sgm(o) = sgm(o)-S(kk+(tl-1)*nkb+(ib-1)*nkb*n)
            end if
          end do
        end do
      end do
    end do
  end do
end subroutine res_blocks

subroutine opposite_spin(g,vec,sgm,sc,ss)
  real(kind=wp), intent(in) :: g(ras_norb,ras_norb,ras_norb,ras_norb), vec(:)
  real(kind=wp), intent(inout) :: sgm(:)
  integer(kind=iwp), intent(in) :: sc, ss
  integer(kind=iwp) :: k, m
  real(kind=wp) :: c0, c1
  logical(kind=iwp) :: done

  ! on the GPU if there is one (the direct loops)
  call opposite_spin_gpu(g,vec,sgm,sc,ss,done)
  if (done) return

  ! vectors of other symmetries: the path chosen, or (still timing in the
  ! CI symmetry) that of the cheapest estimate
  if ((sc /= ras_lsym) .or. (ss /= ras_lsym)) then
    m = res_mode
    if (m < 0) m = res_est
    done = .false.
    if (m > 0) call opposite_spin_res(m,g,vec,sgm,done,sc,ss)
    if (.not. done) call opposite_spin_dir(g,vec,sgm,sc,ss)
    return
  end if

  ! the method: chosen (res_mode >= 0), or the next candidate to be timed
  ! (CPU time of the intrinsic clock: CWTime has a resolution of 10 ms,
  ! too coarse for small CI spaces)
  if (res_mode < 0) then
    res_itry = res_itry+1
    m = res_try(res_itry)
    call cpu_time(c0)
  else
    m = res_mode
  end if
  done = .false.
  if (m > 0) call opposite_spin_res(m,g,vec,sgm,done,sc,ss)
  if (.not. done) call opposite_spin_dir(g,vec,sgm,sc,ss)
  if (res_mode < 0) then
    call cpu_time(c1)
    res_tim(m) = c1-c0
    if (res_itry == res_ntry) then
      ! every process computes the whole sigma: all must take the same path
      ! (different paths differ by round-off, and the processes would then
      ! hold different CI vectors), so the choice uses the sum of the timings
      call gadgop(res_tim,3,'+')
      res_mode = res_try(1)
      do k=2,res_ntry
        if (res_tim(res_try(k)) < res_tim(res_mode)) res_mode = res_try(k)
      end do
      write(u6,'(1X,A,3ES11.3)') 'Faroald alpha-beta sigma, s per call (direct, resolution fine, coarse; 0 = not tried):', &
                                 res_tim(0:2)
      write(u6,'(1X,A,I0,A)') 'Faroald alpha-beta sigma uses path ',res_mode,' (0 direct, 1 fine, 2 coarse)'
    end if
  end if

end subroutine opposite_spin

#ifdef _CUDA_BLAS_
!> The tables of the alpha-beta sigma and 2-RDM on the GPU, at the first use
!> (builds with CUDA, allowed by Faro_RAS_GPU_Config, at least gpu_min
!> determinants): gpu_state 1 if they are there, -1 if the GPU is not used.
subroutine gpu_setup()
  integer(kind=iwp) :: ea, ga, ia, n, nbe
  integer(kind=c_int64_t), allocatable :: eka(:), eoff(:), esgn(:), esrc(:), esym(:), pos(:)

  if (gpu_state /= 0) return
  gpu_state = -1
  if ((.not. gpu_on) .or. (Faro_n_ras < gpu_min)) return
  ! the alpha excitations by target string Ia, for each Ia in the order of
  ! opposite_spin_dir: source string Ja ascending, then (the diagonal ones,
  ! Ja = Ia) the pair key descending
  n = sa%ex_off(sa%nstr+1)
  nbe = bat_off(nbat+1)
  call mma_allocate(eoff,sa%nstr+1,label='ras_g_eoff')
  call mma_allocate(pos,sa%nstr,label='ras_g_pos')
  call mma_allocate(esrc,max(1,n),label='ras_g_esrc')
  call mma_allocate(eka,max(1,n),label='ras_g_eka')
  call mma_allocate(esgn,max(1,n),label='ras_g_esgn')
  call mma_allocate(esym,max(1,n),label='ras_g_esym')
  eoff(:) = 0
  do ea=1,n
    eoff(sa%ex_j(ea)+1) = eoff(sa%ex_j(ea)+1)+1
  end do
  do ia=1,sa%nstr
    eoff(ia+1) = eoff(ia+1)+eoff(ia)
  end do
  pos(:) = eoff(1:sa%nstr)
  do ga=1,sa%nstr
    do ea=sa%ex_off(ga+1),sa%ex_off(ga)+1,-1
      ia = sa%ex_j(ea)
      pos(ia) = pos(ia)+1
      esrc(pos(ia)) = ga
      eka(pos(ia)) = (sa%ex_q(ea)-1)*ras_norb+sa%ex_p(ea)
      esgn(pos(ia)) = sa%ex_sgn(ea)
      esym(pos(ia)) = Mul(ras_osym(sa%ex_p(ea)),ras_osym(sa%ex_q(ea)))
    end do
  end do
  if (faro_cuda_setup(int(ras_norb,kind=c_int64_t),int(sa%nstr,kind=c_int64_t),int(sa%ncls,kind=c_int64_t), &
                      int(sa%cls_off(1:sa%ncls),kind=c_int64_t),int(sa%cls_nstr(1:sa%ncls),kind=c_int64_t), &
                      int(sa%str_cls(1:sa%nstr),kind=c_int64_t),eoff,int(n,kind=c_int64_t),esrc,eka,esgn,esym, &
                      int(sb%ncls,kind=c_int64_t),int(nbat,kind=c_int64_t),int(bat_cj(1:max(1,nbat)),kind=c_int64_t), &
                      int(bat_ci(1:max(1,nbat)),kind=c_int64_t),int(bat_v(1:max(1,nbat)),kind=c_int64_t), &
                      int(bat_x(1:max(1,nbat)),kind=c_int64_t),int(bat_off(1:nbat+1),kind=c_int64_t),int(nbe,kind=c_int64_t), &
                      int(be_j(1:max(1,nbe)),kind=c_int64_t),int(be_i(1:max(1,nbe)),kind=c_int64_t), &
                      int(be_sgn(1:max(1,nbe)),kind=c_int64_t)) == 1) gpu_state = 1
  call mma_deallocate(eoff)
  call mma_deallocate(pos)
  call mma_deallocate(esrc)
  call mma_deallocate(eka)
  call mma_deallocate(esgn)
  call mma_deallocate(esym)
end subroutine gpu_setup

!> Report (once) that work the GPU was to do is done on the CPU (the tables
!> are on the device, but a call failed): the results are the same, only
!> slower, but a fallback must not go unnoticed.
subroutine gpu_fallback(what)
  character(len=*), intent(in) :: what
  if (gpu_told_f) return
  write(u6,'(1X,3A)') 'Faroald: the GPU could not do the ',what,'; it is computed on the CPU'
  gpu_told_f = .true.
end subroutine gpu_fallback

!> The block offsets of the vectors of symmetries s1 and s2 (b1, b2) and the
!> pair symmetry of the alpha excitations of every batch for the operator
!> symmetry s1 x s2 (ks), for the GPU.
subroutine gpu_blocks(s1,s2,b1,b2,ks)
  integer(kind=iwp), intent(in) :: s1, s2
  integer(kind=c_int64_t), allocatable, intent(out) :: b1(:,:), b2(:,:), ks(:)
  integer(kind=iwp) :: b
  call mma_allocate(b1,sa%ncls,sb%ncls,label='ras_g_b1')
  call mma_allocate(b2,sa%ncls,sb%ncls,label='ras_g_b2')
  call mma_allocate(ks,max(1,nbat),label='ras_g_ks')
  b1(:,:) = blk_sym(1:sa%ncls,1:sb%ncls,s1)
  b2(:,:) = blk_sym(1:sa%ncls,1:sb%ncls,s2)
  ks(:) = 1
  do b=1,nbat
    ks(b) = Mul(Mul(ras_osym(bat_v(b)),ras_osym(bat_x(b))),Mul(s1,s2))
  end do
end subroutine gpu_blocks
#endif

!> The alpha-beta part of sigma as opposite_spin_dir, on the GPU (see
!> gpu_setup). The result is the same, bit for bit, as that of
!> opposite_spin_dir. done = .false.: nothing was done (sgm is not changed).
subroutine opposite_spin_gpu(g,vec,sgm,sc,ss,done)
  real(kind=wp), intent(in) :: g(ras_norb,ras_norb,ras_norb,ras_norb), vec(:)
  real(kind=wp), intent(inout) :: sgm(:)
  integer(kind=iwp), intent(in) :: sc, ss
  logical(kind=iwp), intent(out) :: done
# ifdef _CUDA_BLAS_
  integer(kind=c_int64_t), allocatable :: bc(:,:), bs(:,:), ks(:)
# endif

  done = .false.
# ifdef _CUDA_BLAS_
  call gpu_setup()
  if (gpu_state /= 1) return
  call gpu_blocks(sc,ss,bc,bs,ks)
  done = faro_cuda_ab_sigma(int(ras_norb,kind=c_int64_t),g,int(ras_nsv(sc),kind=c_int64_t),vec, &
                            int(ras_nsv(ss),kind=c_int64_t),sgm,bc,bs,ks,merge(1_c_int64_t,0_c_int64_t,ras_singlet)) == 1
  call mma_deallocate(bc)
  call mma_deallocate(bs)
  call mma_deallocate(ks)
  if (.not. done) call gpu_fallback('alpha-beta sigma')
  if (done .and. (.not. gpu_told)) then
    write(u6,'(A)') ' Faroald: the alpha-beta sigma is computed on the GPU'
    gpu_told = .true.
  end if
# else
# include "macros.fh"
  unused_var(g)
  unused_var(vec)
  unused_var(sgm)
  unused_var(sc)
  unused_var(ss)
# endif
end subroutine opposite_spin_gpu

!> The alpha-beta part of the 2-RDM as ab_two_pdm, on the GPU (see
!> gpu_setup); p2 is the same, bit for bit, as that of ab_two_pdm.
!> done = .false.: nothing was done (p2 is not changed).
subroutine ab_two_pdm_gpu(bra,ket,p2,sbr,sk,done)
  real(kind=wp), intent(in) :: bra(:), ket(:)
  real(kind=wp), intent(inout) :: p2(ras_norb,ras_norb,ras_norb,ras_norb)
  integer(kind=iwp), intent(in) :: sbr, sk
  logical(kind=iwp), intent(out) :: done
# ifdef _CUDA_BLAS_
  integer(kind=c_int64_t), allocatable :: bb(:,:), bk(:,:), ks(:)
# endif

  done = .false.
# ifdef _CUDA_BLAS_
  call gpu_setup()
  if (gpu_state /= 1) return
  call gpu_blocks(sbr,sk,bb,bk,ks)
  done = faro_cuda_ab_pdm2(int(ras_norb,kind=c_int64_t),int(ras_nsv(sbr),kind=c_int64_t),bra,int(ras_nsv(sk),kind=c_int64_t), &
                           ket,p2,bb,bk,ks,merge(1_c_int64_t,0_c_int64_t,ras_singlet),int(chunk_size(),kind=c_int64_t)) == 1
  call mma_deallocate(bb)
  call mma_deallocate(bk)
  call mma_deallocate(ks)
  if (.not. done) call gpu_fallback('alpha-beta 2-RDM')
  if (done .and. (.not. gpu_told_d)) then
    write(u6,'(A)') ' Faroald: the alpha-beta 2-RDM is computed on the GPU'
    gpu_told_d = .true.
  end if
# else
# include "macros.fh"
  unused_var(bra)
  unused_var(ket)
  unused_var(p2)
  unused_var(sbr)
  unused_var(sk)
# endif
end subroutine ab_two_pdm_gpu

!> The alpha-beta part of sigma by the direct loops over the beta and alpha
!> excitations (batched over beta excitations).
subroutine opposite_spin_dir(g,vec,sgm,sc,ss)
  real(kind=wp), intent(in) :: g(ras_norb,ras_norb,ras_norb,ras_norb), vec(:)
  real(kind=wp), intent(inout) :: sgm(:)
  integer(kind=iwp), intent(in) :: sc, ss
  integer(kind=iwp) :: b, cai, caj, cbi, cbj, ea, ga, ia, k, k0, ka, kb, kc, ks, nai, naj, nk, o, v, x
  real(kind=wp) :: w
  real(kind=wp), allocatable :: Cp(:,:), Vw(:,:)

  kc = chunk_size()
  call mma_allocate(Cp,kc,max(1,sa%nstr),label='ras_Cp')
  call mma_allocate(Vw,kc,max(1,sa%nstr),label='ras_Vw')
  do b=1,nbat
    cbj = bat_cj(b)
    cbi = bat_ci(b)
    v = bat_v(b)
    x = bat_x(b)
    kb = (x-1)*ras_norb+v
    ! the alpha pairs (t,u) of the symmetry of (v,x) x op: g(t,u,v,x) /= 0
    ks = Mul(Mul(ras_osym(v),ras_osym(x)),Mul(sc,ss))
    do k0=bat_off(b),bat_off(b+1)-1,kc
      nk = min(kc,bat_off(b+1)-k0)
      ! gather
      do caj=1,sa%ncls
        if (blk_sym(caj,cbj,sc) < 0) cycle
        naj = sa%cls_nstr(caj)
        do k=1,nk
          o = blk_sym(caj,cbj,sc)+(be_j(k0+k)-1)*naj
          Cp(k,sa%cls_off(caj)+1:sa%cls_off(caj)+naj) = be_sgn(k0+k)*vec(o+1:o+naj)
        end do
      end do
      do cai=1,sa%ncls
        if (blk_sym(cai,cbi,ss) < 0) cycle
        Vw(1:nk,sa%cls_off(cai)+1:sa%cls_off(cai)+sa%cls_nstr(cai)) = Zero
      end do
      ! alpha excitations
      do caj=1,sa%ncls
        if (blk_sym(caj,cbj,sc) < 0) cycle
        do ga=sa%cls_off(caj)+1,sa%cls_off(caj)+sa%cls_nstr(caj)
          do ea=sa%exs_off(ks+1,ga),sa%exs_off(ks,ga)+1,-1
            ka = (sa%ex_q(ea)-1)*ras_norb+sa%ex_p(ea)
            if (ras_singlet .and. (ka < kb)) exit
            w = g(sa%ex_p(ea),sa%ex_q(ea),v,x)
            if (w == Zero) cycle
            ia = sa%ex_j(ea)
            if (blk_sym(sa%str_cls(ia),cbi,ss) < 0) cycle
            w = sa%ex_sgn(ea)*w
            if (ras_singlet .and. (ka == kb)) w = Half*w
            Vw(1:nk,ia) = Vw(1:nk,ia)+w*Cp(1:nk,ga)
          end do
        end do
      end do
      ! scatter
      do cai=1,sa%ncls
        if (blk_sym(cai,cbi,ss) < 0) cycle
        nai = sa%cls_nstr(cai)
        do k=1,nk
          o = blk_sym(cai,cbi,ss)+(be_i(k0+k)-1)*nai
          sgm(o+1:o+nai) = sgm(o+1:o+nai)+Vw(k,sa%cls_off(cai)+1:sa%cls_off(cai)+nai)
        end do
      end do
    end do
  end do
  call mma_deallocate(Cp)
  call mma_deallocate(Vw)

end subroutine opposite_spin_dir

!> Transition one-particle densities between RAS vectors:
!> da(p,q) = <bra|a+_pa a_qa|ket>, db(p,q) = <bra|a+_pb a_qb|ket>.
!> bra, ket (in): RAS vectors of the symmetries iBSym and iKSym (in,
!> optional, default the CI symmetry), at least Faro_RAS_ndet(iBSym) and
!> Faro_RAS_ndet(iKSym) elements in the block layout of blk_sym.
!> d, sd (out, norb x norb over the orbitals of Faroald): d = da+db, sd =
!> da-db; only the pairs (p,q) of the symmetry iBSym x iKSym are nonzero.
subroutine Faro_RAS_trans_one_pdm(bra,ket,d,sd,iBSym,iKSym)
  real(kind=wp), intent(in) :: bra(:), ket(:)
  real(kind=wp), intent(out) :: d(ras_norb,ras_norb), sd(ras_norb,ras_norb)
  integer(kind=iwp), intent(in), optional :: iBSym, iKSym
  integer(kind=iwp) :: op, sbr, sk
  real(kind=wp), allocatable :: bt(:), da(:,:), db(:,:), kt(:)

  sbr = ras_lsym
  sk = ras_lsym
  if (present(iBSym)) sbr = iBSym
  if (present(iKSym)) sk = iKSym
  call Faro_RAS_check_size('Faro_RAS_trans_one_pdm: bra',size(bra,kind=iwp),ras_nsv(sbr))
  call Faro_RAS_check_size('Faro_RAS_trans_one_pdm: ket',size(ket,kind=iwp),ras_nsv(sk))
  op = Mul(sbr,sk)
  call mma_allocate(da,ras_norb,ras_norb,label='ras_da')
  call mma_allocate(db,ras_norb,ras_norb,label='ras_db')
  call mma_allocate(bT,max(1,ras_nsv(sbr)),label='ras_bT')
  call mma_allocate(kT,max(1,ras_nsv(sk)),label='ras_kT')
  da(:,:) = Zero
  db(:,:) = Zero
  call col_one_pdm(sa,sb,blk_sym(:,:,sbr),blk_sym(:,:,sk),op,bra,ket,db)
  if (ras_singlet) then
    ! alpha = beta
    d(:,:) = Two*db(:,:)
    sd(:,:) = Zero
    call mma_deallocate(da)
    call mma_deallocate(db)
    call mma_deallocate(bT)
    call mma_deallocate(kT)
    return
  end if
  call transpose_blocks(bra,bT,.true.,sbr)
  call transpose_blocks(ket,kT,.true.,sk)
  call col_one_pdm(sb,sa,blk_symT(:,:,sbr),blk_symT(:,:,sk),op,bT,kT,da)
  d(:,:) = da(:,:)+db(:,:)
  sd(:,:) = da(:,:)-db(:,:)
  call mma_deallocate(da)
  call mma_deallocate(db)
  call mma_deallocate(bT)
  call mma_deallocate(kT)
end subroutine Faro_RAS_trans_one_pdm

!> dm(p,q) += <bra|a+_p a_q|ket> for the column spin c (row spin r); offB,
!> offK the block offsets of bra and ket, op the symmetry of the pairs.
subroutine col_one_pdm(r,c,offB,offK,op,bra,ket,dm)
  type(ras_spin), intent(in) :: r, c
  integer(kind=iwp), intent(in) :: offB(:,:), offK(:,:), op
  real(kind=wp), intent(in) :: bra(:), ket(:)
  real(kind=wp), intent(inout) :: dm(ras_norb,ras_norb)
  integer(kind=iwp) :: ci, cj, cr, e, gi, gj, nr, oi, oj
  logical(kind=iwp), allocatable :: comp(:,:)
  ! only the pairs (p,q) of the symmetry op (segment op) between classes
  ! with a common row class contribute
  call col_pairs(r,c,offK,offB,comp)
  do gi=1,c%nstr
    ci = c%str_cls(gi)
    if (.not. any(comp(:,ci))) cycle
    do e=c%exs_off(op,gi)+1,c%exs_off(op+1,gi)
      gj = c%ex_j(e)
      cj = c%str_cls(gj)
      if (.not. comp(cj,ci)) cycle
      do cr=1,r%ncls
        if ((offK(cr,ci) < 0) .or. (offB(cr,cj) < 0)) cycle
        nr = r%cls_nstr(cr)
        oi = offK(cr,ci)+(c%str_idx(gi)-1)*nr
        oj = offB(cr,cj)+(c%str_idx(gj)-1)*nr
        dm(c%ex_p(e),c%ex_q(e)) = dm(c%ex_p(e),c%ex_q(e))+c%ex_sgn(e)*dot_product(bra(oj+1:oj+nr),ket(oi+1:oi+nr))
      end do
    end do
  end do
  call mma_deallocate(comp)
end subroutine col_one_pdm

!> Spin-free transition two-particle density between RAS vectors,
!> p2(t,u,v,x) = <bra|E_tu E_vx - delta_uv E_tx|ket>
!>             = sum_{s,s'} <bra|a+_ts a+_vs' a_xs' a_us|ket>.
!> bra, ket (in): RAS vectors of the symmetries iBSym and iKSym (in,
!> optional, default the CI symmetry), sized as for Faro_RAS_trans_one_pdm.
!> p2 (out, norb**4 over the orbitals of Faroald): all index orders, the
!> quadruples of the symmetry iBSym x iKSym nonzero.
subroutine Faro_RAS_trans_two_pdm(bra,ket,p2,iBSym,iKSym)
  real(kind=wp), intent(in) :: bra(:), ket(:)
  real(kind=wp), intent(out) :: p2(ras_norb,ras_norb,ras_norb,ras_norb)
  integer(kind=iwp), intent(in), optional :: iBSym, iKSym
  integer(kind=iwp) :: op, sbr, sk
  real(kind=wp), allocatable :: bT(:), kT(:)

  sbr = ras_lsym
  sk = ras_lsym
  if (present(iBSym)) sbr = iBSym
  if (present(iKSym)) sk = iKSym
  call Faro_RAS_check_size('Faro_RAS_trans_two_pdm: bra',size(bra,kind=iwp),ras_nsv(sbr))
  call Faro_RAS_check_size('Faro_RAS_trans_two_pdm: ket',size(ket,kind=iwp),ras_nsv(sk))
  op = Mul(sbr,sk)
  call need_dex(op)
  p2(:,:,:,:) = Zero
  ! same spin
  if (op == 1) then
    call col_two_pdm(sa,sb,blk_sym(:,:,sbr),blk_sym(:,:,sk),sb%dx,bra,ket,p2)
  else
    call col_two_pdm(sa,sb,blk_sym(:,:,sbr),blk_sym(:,:,sk),sb%dxo,bra,ket,p2)
  end if
  if (ras_singlet) then
    ! alpha-alpha = beta-beta; alpha-beta only for the pairs tu >= vx
    p2(:,:,:,:) = Two*p2(:,:,:,:)
    call ab_two_pdm_any(bra,ket,p2,sbr,sk)
    return
  end if
  call mma_allocate(bT,max(1,ras_nsv(sbr)),label='ras_bT')
  call mma_allocate(kT,max(1,ras_nsv(sk)),label='ras_kT')
  call transpose_blocks(bra,bT,.true.,sbr)
  call transpose_blocks(ket,kT,.true.,sk)
  if (op == 1) then
    call col_two_pdm(sb,sa,blk_symT(:,:,sbr),blk_symT(:,:,sk),sa%dx,bT,kT,p2)
  else
    call col_two_pdm(sb,sa,blk_symT(:,:,sbr),blk_symT(:,:,sk),sa%dxo,bT,kT,p2)
  end if
  call mma_deallocate(bT)
  call mma_deallocate(kT)
  ! opposite spin
  call ab_two_pdm_any(bra,ket,p2,sbr,sk)
end subroutine Faro_RAS_trans_two_pdm

!> The alpha-beta part of the 2-RDM: through the (N-1)-string resolution
!> with the blocks the sigma uses (res_mode 1/2), else (direct loops chosen
!> or not enough memory) by ab_two_pdm.
subroutine ab_two_pdm_any(bra,ket,p2,sbr,sk)
  real(kind=wp), intent(in) :: bra(:), ket(:)
  real(kind=wp), intent(inout) :: p2(ras_norb,ras_norb,ras_norb,ras_norb)
  integer(kind=iwp), intent(in) :: sbr, sk
  logical(kind=iwp) :: done
  call ab_two_pdm_gpu(bra,ket,p2,sbr,sk,done)
  if (done) return
  if (res_mode > 0) call ab_two_pdm_res(res_mode,bra,ket,p2,done,sbr,sk)
  if (.not. done) call ab_two_pdm(bra,ket,p2,sbr,sk)
end subroutine ab_two_pdm_any

!> The alpha-beta part of the 2-RDM (as ab_two_pdm) through the
!> (N-1)-string resolution: per batch of K strings, X(K,u,Jb) =
!> <K|a_u|Ja> ket(Ja,Jb) and Y(K,t,Ib) = <K|a_t|Ia> bra(Ia,Ib) for all beta
!> strings, M(t,u,vx) += sgn Y(:,:,Ib)^T X(:,:,Jb) for every beta excitation
!> Ib = a+_v a_x Jb (one DGEMM over the orbitals of the allowed symmetries),
!> and p2(t,u,v,x) += M(t,u,v,x) + M(v,x,t,u) (for singlets M is symmetric
!> under the exchange of the pairs, which ab_two_pdm uses instead).
!> done = .false. if not even one K per batch fits.
subroutine ab_two_pdm_res(mode,bra,ket,p2,done,sbr,sk)
  integer(kind=iwp), intent(in) :: mode, sbr, sk
  real(kind=wp), intent(in) :: bra(:), ket(:)
  real(kind=wp), intent(inout) :: p2(ras_norb,ras_norb,ras_norb,ras_norb)
  logical(kind=iwp), intent(out) :: done
  integer(kind=iwp) :: maxkb, mxmem, n, nsb, t, tl, u, ul, v, x
  real(kind=wp), allocatable :: M(:,:,:,:)
  done = .false.
  n = ras_norb
  nsb = sb%nstr
  call mma_maxDBLE(mxmem)
  if (allocated(res_Xw)) mxmem = mxmem+size(res_Xw,kind=iwp)
  if (allocated(res_Sw)) mxmem = mxmem+size(res_Sw,kind=iwp)
  maxkb = int((real(mxmem,kind=wp)/Three-real(n,kind=wp)**4)/(Two*real(n,kind=wp)*real(nsb+1,kind=wp)),kind=iwp)
  if (maxkb < 1) return
  done = .true.
  if (mode == 1) then
    maxkb = min(maxkb,maxval(res_boff(2:res_nblk+1)-res_boff(1:res_nblk)))
  else
    maxkb = min(maxkb,maxval(res_cboff(2:res_ncb+1)-res_cboff(1:res_ncb)))
  end if
  if (allocated(res_Sw)) then
    if (size(res_Sw,kind=iwp) < maxkb*n*nsb) call mma_deallocate(res_Sw)
  end if
  if (.not. allocated(res_Sw)) call mma_allocate(res_Sw,maxkb*n*nsb,label='res_Sw')
  if (allocated(res_Xw)) then
    if (size(res_Xw,kind=iwp) < maxkb*n*nsb) call mma_deallocate(res_Xw)
  end if
  if (.not. allocated(res_Xw)) call mma_allocate(res_Xw,maxkb*n*nsb,label='res_Xw')
  ! M(t',u',v,x), t' and u' in the symmetry order of the orbitals
  call mma_allocate(M,n,n,n,n,label='res_M')
  M(:,:,:,:) = Zero
  if (mode == 1) then
    call ab_res_blocks(res_nblk,res_boff,res_bsym,res_okb,size(res_Xw,kind=iwp),res_Xw,size(res_Sw,kind=iwp),res_Sw,maxkb,bra,ket, &
                       M,sbr,sk)
  else
    call ab_res_blocks(res_ncb,res_cboff,res_cbsym,res_cokb,size(res_Xw,kind=iwp),res_Xw,size(res_Sw,kind=iwp),res_Sw,maxkb,bra, &
                       ket,M,sbr,sk)
  end if
  do x=1,n
    do v=1,n
      do ul=1,n
        u = res_ord(ul)
        do tl=1,n
          t = res_ord(tl)
          p2(t,u,v,x) = p2(t,u,v,x)+M(tl,ul,v,x)
          p2(v,x,t,u) = p2(v,x,t,u)+M(tl,ul,v,x)
        end do
      end do
    end do
  end do
  call mma_deallocate(M)
end subroutine ab_two_pdm_res

!> The blocks of K of ab_two_pdm_res (fine or coarse).
subroutine ab_res_blocks(nb,boff,bsym,okb,nX,Xk,nY,Yb,maxkb,bra,ket,M,sbr,sk)
  integer(kind=iwp), intent(in) :: nb, boff(nb+1), bsym(nb), nX, nY, maxkb, sbr, sk
  logical(kind=iwp), intent(in) :: okb(nb,sb%ncls)
  ! Xk(kk,u',jb) at kk+(u'-1)*nkb+(jb-1)*nkb*norb (ket), Yb(kk,t',ib) likewise (bra)
  real(kind=wp), intent(inout) :: Xk(nX), Yb(nY), M(ras_norb,ras_norb,ras_norb,ras_norb)
  real(kind=wp), intent(in) :: bra(:), ket(:)
  integer(kind=iwp) :: ca, cb, e, ia, ib, iblk, iv, jb, k0, k1, kk, ks, n, nkb, nsb, nt, nu, o, op, r, ss, t0, tsym, u, u0, ul, &
                       usym, v, x
  n = ras_norb
  nsb = sb%nstr
  ! the symmetry of the operator: sym(t) = sym(u) x sym(v) x sym(x) x op
  op = Mul(sbr,sk)
  do iblk=1,nb
    ks = bsym(iblk)
    do k0=boff(iblk)+1,boff(iblk+1),maxkb
      k1 = min(k0+maxkb-1,boff(iblk+1))
      nkb = k1-k0+1
      ! the gathers of ket (Xk, iv = 1) and bra (Yb, iv = 2) for the beta
      ! strings that couple (the same orbitals if bra and ket are of one
      ! symmetry)
      do iv=1,2
        ss = merge(sk,sbr,iv == 1)
        if ((iv == 2) .and. (sbr == sk)) cycle
        do jb=1,nsb
          cb = sb%str_cls(jb)
          if (.not. okb(iblk,cb)) cycle
          call res_u_range(ss,cb,ks,usym,nu,u0)
          if (nu == 0) cycle
          do ul=1,nu
            u = res_ord(u0+ul)
            do kk=1,nkb
              o = kk+(u0+ul-1)*nkb+(jb-1)*nkb*n
              if ((iv == 1) .or. (sbr == sk)) Xk(o) = Zero
              if ((iv == 2) .or. (sbr == sk)) Yb(o) = Zero
              r = res_cre(u,k0+kk-1)
              if (r == 0) cycle
              ia = abs(r)
              ca = sa%str_cls(ia)
              if (blk_sym(ca,cb,ss) < 0) cycle
              if ((iv == 1) .or. (sbr == sk)) Xk(o) = sign(One,real(r,kind=wp))* &
                                                      ket(blk_sym(ca,cb,sk)+sa%str_idx(ia)+(sb%str_idx(jb)-1)*sa%cls_nstr(ca))
              if ((iv == 2) .or. (sbr == sk)) Yb(o) = sign(One,real(r,kind=wp))* &
                                                      bra(blk_sym(ca,cb,sbr)+sa%str_idx(ia)+(sb%str_idx(jb)-1)*sa%cls_nstr(ca))
            end do
          end do
        end do
      end do
      ! M(t',u',v,x) += sgn Yb(:,t',Ib)^T Xk(:,u',Jb)
      do jb=1,nsb
        cb = sb%str_cls(jb)
        if (.not. okb(iblk,cb)) cycle
        call res_u_range(sk,cb,ks,usym,nu,u0)
        if (nu == 0) cycle
        do e=sb%ex_off(jb)+1,sb%ex_off(jb+1)
          ib = sb%ex_j(e)
          if (.not. okb(iblk,sb%str_cls(ib))) cycle
          v = sb%ex_p(e)
          x = sb%ex_q(e)
          tsym = Mul(Mul(Mul(usym,ras_osym(v)),ras_osym(x)),op)
          nt = res_ns(tsym)
          if (nt == 0) cycle
          t0 = res_soff(tsym)
          call DGEMM_('T','N',nt,nu,nkb,real(sb%ex_sgn(e),kind=wp),Yb(1+t0*nkb+(ib-1)*nkb*n),nkb,Xk(1+u0*nkb+(jb-1)*nkb*n), &
                      nkb,One,M(t0+1,u0+1,v,x),n)
        end do
      end do
    end do
  end do
end subroutine ab_res_blocks

!> The alpha-beta part of Faro_RAS_trans_two_pdm, <bra|a+_ta a_ua a+_vb a_xb|ket>
!> added to (t,u,v,x) and (v,x,t,u), batched as opposite_spin:
!> Kp(k,Ja) = sgn_k ket(Ja,Jb_k), Bp(k,Ia) = bra(Ia,Ib_k), val = sgn
!> Bp(:,Ia).Kp(:,Ja). Singlets: P_ab(tuvx) = P_ab(vxtu), only the pairs
!> tu >= vx, 2 val to (t,u,v,x) and (v,x,t,u) (once for tu = vx).
subroutine ab_two_pdm(bra,ket,p2,sbr,sk)
  real(kind=wp), intent(in) :: bra(:), ket(:)
  real(kind=wp), intent(inout) :: p2(ras_norb,ras_norb,ras_norb,ras_norb)
  integer(kind=iwp), intent(in) :: sbr, sk
  integer(kind=iwp) :: b, cai, caj, cbi, cbj, ea, ga, ia, k, k0, ka, kb, kc, ks, nai, naj, nk, o, t, u, v, x
  real(kind=wp) :: val
  real(kind=wp), allocatable :: Bp(:,:), Kp(:,:)

  kc = chunk_size()
  call mma_allocate(Kp,kc,max(1,sa%nstr),label='ras_Kp')
  call mma_allocate(Bp,kc,max(1,sa%nstr),label='ras_Bp')
  do b=1,nbat
    cbj = bat_cj(b)
    cbi = bat_ci(b)
    v = bat_v(b)
    x = bat_x(b)
    kb = (x-1)*ras_norb+v
    ! only the alpha pairs (t,u) of the symmetry of (v,x) x sym(bra) x
    ! sym(ket) contribute
    ks = Mul(Mul(ras_osym(v),ras_osym(x)),Mul(sbr,sk))
    do k0=bat_off(b),bat_off(b+1)-1,kc
      nk = min(kc,bat_off(b+1)-k0)
      do caj=1,sa%ncls
        if (blk_sym(caj,cbj,sk) < 0) cycle
        naj = sa%cls_nstr(caj)
        do k=1,nk
          o = blk_sym(caj,cbj,sk)+(be_j(k0+k)-1)*naj
          Kp(k,sa%cls_off(caj)+1:sa%cls_off(caj)+naj) = be_sgn(k0+k)*ket(o+1:o+naj)
        end do
      end do
      do cai=1,sa%ncls
        if (blk_sym(cai,cbi,sbr) < 0) cycle
        nai = sa%cls_nstr(cai)
        do k=1,nk
          o = blk_sym(cai,cbi,sbr)+(be_i(k0+k)-1)*nai
          Bp(k,sa%cls_off(cai)+1:sa%cls_off(cai)+nai) = bra(o+1:o+nai)
        end do
      end do
      do caj=1,sa%ncls
        if (blk_sym(caj,cbj,sk) < 0) cycle
        do ga=sa%cls_off(caj)+1,sa%cls_off(caj)+sa%cls_nstr(caj)
          do ea=sa%exs_off(ks+1,ga),sa%exs_off(ks,ga)+1,-1
            t = sa%ex_p(ea)
            u = sa%ex_q(ea)
            ka = (u-1)*ras_norb+t
            if (ras_singlet .and. (ka < kb)) exit
            ia = sa%ex_j(ea)
            if (blk_sym(sa%str_cls(ia),cbi,sbr) < 0) cycle
            val = sa%ex_sgn(ea)*dot_product(Bp(1:nk,ia),Kp(1:nk,ga))
            if (ras_singlet) then
              val = Two*val
              p2(t,u,v,x) = p2(t,u,v,x)+val
              if (ka /= kb) p2(v,x,t,u) = p2(v,x,t,u)+val
            else
              p2(t,u,v,x) = p2(t,u,v,x)+val
              p2(v,x,t,u) = p2(v,x,t,u)+val
            end if
          end do
        end do
      end do
    end do
  end do
  call mma_deallocate(Kp)
  call mma_deallocate(Bp)

end subroutine ab_two_pdm

!> p2 += <bra|a+_t a+_v a_x a_u|ket> (all index orders) for the column
!> spin c (row spin r); J = a+_t a+_v a_x a_u I with t > v, u > x; offB,
!> offK the block offsets of bra and ket, dl the doubles of their symmetry
!> product.
subroutine col_two_pdm(r,c,offB,offK,dl,bra,ket,p2)
  type(ras_spin), intent(in) :: r, c
  integer(kind=iwp), intent(in) :: offB(:,:), offK(:,:)
  type(dex_list), intent(in) :: dl
  real(kind=wp), intent(in) :: bra(:), ket(:)
  real(kind=wp), intent(inout) :: p2(ras_norb,ras_norb,ras_norb,ras_norb)
  integer(kind=iwp) :: d, dd, e, gi, gj, t, u, v, x
  real(kind=wp) :: val
  logical(kind=iwp) :: done
  real(kind=wp), allocatable :: vals(:)
  logical(kind=iwp), allocatable :: comp(:,:)
  call col_pairs(r,c,offK,offB,comp)
  ! the overlaps from the GPU if there is one (the sums as in put)
  call col_two_pdm_gpu(r,c,offB,offK,dl,bra,ket,vals,done)
  if (done) then
    do gi=1,c%nstr
      if (.not. any(comp(:,c%str_cls(gi)))) cycle
      do e=dl%off(gi)+1,dl%off(gi+1)
        gj = dl%j(e)
        if (.not. comp(c%str_cls(gj),c%str_cls(gi))) cycle
        val = vals(e)
        if (val == Zero) cycle
        call unpack4(dl%tuvx(e),t,u,v,x)
        val = dl%sgn(e)*val
        p2(t,u,v,x) = p2(t,u,v,x)+val
        p2(v,x,t,u) = p2(v,x,t,u)+val
        p2(t,x,v,u) = p2(t,x,v,u)-val
        p2(v,u,t,x) = p2(v,u,t,x)-val
      end do
    end do
    call mma_deallocate(vals)
    call mma_deallocate(comp)
    return
  end if
  do gi=1,c%nstr
    if (.not. any(comp(:,c%str_cls(gi)))) cycle
    if (dl%has) then
      do e=dl%off(gi)+1,dl%off(gi+1)
        gj = dl%j(e)
        if (.not. comp(c%str_cls(gj),c%str_cls(gi))) cycle
        call unpack4(dl%tuvx(e),t,u,v,x)
        call put(gi,gj,dl%sgn(e),t,u,v,x)
      end do
    else
      do u=2,ras_norb
        if (.not. btest(c%str(gi),u-1)) cycle
        do x=1,u-1
          d = Faro_ann2(x,u,c%str(gi))
          if (d == -1) cycle
          do t=2,ras_norb
            if (btest(d,t-1)) cycle
            do v=1,t-1
              dd = Faro_cre2(t,v,d)
              if (dd == -1) cycle
              gj = str_index(c,ibits(dd,0,31))
              if (gj == 0) cycle
              if (.not. comp(c%str_cls(gj),c%str_cls(gi))) cycle
              call put(gi,gj,Faro_fase(dd),t,u,v,x)
            end do
          end do
        end do
      end do
    end if
  end do
  call mma_deallocate(comp)

  contains

  ! the contribution of J = a+_t a+_v a_x a_u I (sign sg) in all index orders
  subroutine put(gi,gj,sg,t,u,v,x)
    integer(kind=iwp), intent(in) :: gi, gj, sg, t, u, v, x
    integer(kind=iwp) :: cr, nr, oi, oj
    real(kind=wp) :: val
    val = Zero
    do cr=1,r%ncls
      if ((offK(cr,c%str_cls(gi)) < 0) .or. (offB(cr,c%str_cls(gj)) < 0)) cycle
      nr = r%cls_nstr(cr)
      oi = offK(cr,c%str_cls(gi))+(c%str_idx(gi)-1)*nr
      oj = offB(cr,c%str_cls(gj))+(c%str_idx(gj)-1)*nr
      val = val+dot_product(bra(oj+1:oj+nr),ket(oi+1:oi+nr))
    end do
    if (val == Zero) return
    val = sg*val
    p2(t,u,v,x) = p2(t,u,v,x)+val
    p2(v,x,t,u) = p2(v,x,t,u)+val
    p2(t,x,v,u) = p2(t,x,v,u)-val
    p2(v,u,t,x) = p2(v,u,t,x)-val
  end subroutine put

end subroutine col_two_pdm

!> The overlaps of col_two_pdm (the sums of put) for all double excitations
!> e of the list dl on the GPU (see gpu_setup): vals(e), allocated here if
!> done. done = .false.: not done (no list, no GPU).
subroutine col_two_pdm_gpu(r,c,offB,offK,dl,bra,ket,vals,done)
  type(ras_spin), intent(in) :: r, c
  integer(kind=iwp), intent(in) :: offB(:,:), offK(:,:)
  type(dex_list), intent(in) :: dl
  real(kind=wp), intent(in) :: bra(:), ket(:)
  real(kind=wp), allocatable, intent(out) :: vals(:)
  logical(kind=iwp), intent(out) :: done

  done = .false.
# ifdef _CUDA_BLAS_
  if (.not. dl%has) return
  call gpu_setup()
  if (gpu_state /= 1) return
  call mma_allocate(vals,max(1,dl%off(c%nstr+1)),label='ras_g_vals')
  done = faro_cuda_ss_pdm2(int(c%nstr,kind=c_int64_t),int(dl%off(1:c%nstr+1),kind=c_int64_t), &
                           int(dl%j(1:max(1,dl%off(c%nstr+1))),kind=c_int64_t),int(c%str_cls(1:c%nstr),kind=c_int64_t), &
                           int(c%str_idx(1:c%nstr),kind=c_int64_t),int(r%ncls,kind=c_int64_t), &
                           int(r%cls_nstr(1:r%ncls),kind=c_int64_t),int(c%ncls,kind=c_int64_t), &
                           int(offB(1:r%ncls,1:c%ncls),kind=c_int64_t),int(offK(1:r%ncls,1:c%ncls),kind=c_int64_t), &
                           int(size(bra,kind=iwp),kind=c_int64_t),bra,int(size(ket,kind=iwp),kind=c_int64_t),ket,vals) == 1
  if (.not. done) then
    call mma_deallocate(vals)
    call gpu_fallback('same-spin 2-RDM')
  end if
# else
# include "macros.fh"
  unused_var(r)
  unused_var(c)
  unused_var(offB)
  unused_var(offK)
  unused_var(dl)
  unused_var(bra)
  unused_var(ket)
  unused_proc(mma_allocate(vals,[0,0]))
# endif
end subroutine col_two_pdm_gpu

!> out = sum_pq h1(p,q) E_pq vin (both spins); h1 totally symmetric, the
!> vectors of symmetry isym.
subroutine ras_apply_1e(h1,vin,vout,isym)
  real(kind=wp), intent(in) :: h1(ras_norb,ras_norb), vin(:)
  real(kind=wp), intent(out) :: vout(:)
  integer(kind=iwp), intent(in) :: isym
  real(kind=wp), allocatable :: iT(:), oT(:)
  vout(:) = Zero
  call col_apply_1e(sa,sb,blk_sym(:,:,isym),h1,vin,vout)
  call mma_allocate(iT,max(1,ras_nsv(isym)),label='ras_iT')
  call mma_allocate(oT,max(1,ras_nsv(isym)),label='ras_oT')
  call transpose_blocks(vin,iT,.true.,isym)
  oT(:) = Zero
  call col_apply_1e(sb,sa,blk_symT(:,:,isym),h1,iT,oT)
  call transpose_blocks(oT,iT,.false.,isym)
  vout(:) = vout(:)+iT(1:ras_nsv(isym))
  call mma_deallocate(iT)
  call mma_deallocate(oT)
end subroutine ras_apply_1e

!> vout(:,J) += h1(p,q) <J|a+_p a_q|I> vin(:,I) for the column spin c.
subroutine col_apply_1e(r,c,off,h1,vin,vout)
  type(ras_spin), intent(in) :: r, c
  integer(kind=iwp), intent(in) :: off(:,:)
  real(kind=wp), intent(in) :: h1(ras_norb,ras_norb), vin(:)
  real(kind=wp), intent(inout) :: vout(:)
  integer(kind=iwp) :: cr, e, gi, gj, nr, oi, oj
  real(kind=wp) :: f
  do gi=1,c%nstr
    do e=c%ex_off(gi)+1,c%ex_off(gi+1)
      f = c%ex_sgn(e)*h1(c%ex_p(e),c%ex_q(e))
      if (f == Zero) cycle
      gj = c%ex_j(e)
      do cr=1,r%ncls
        if ((off(cr,c%str_cls(gi)) < 0) .or. (off(cr,c%str_cls(gj)) < 0)) cycle
        nr = r%cls_nstr(cr)
        oi = off(cr,c%str_cls(gi))+(c%str_idx(gi)-1)*nr
        oj = off(cr,c%str_cls(gj))+(c%str_idx(gj)-1)*nr
        vout(oj+1:oj+nr) = vout(oj+1:oj+nr)+f*vin(oi+1:oi+nr)
      end do
    end do
  end do
end subroutine col_apply_1e

!> The CI transformation for a non-unitary orbital transformation T, one
!> orbital at a time (P.-A. Malmqvist, Int. J. Quantum Chem. 30, 479
!> (1986)), in the RAS space. T (norb x norb over the orbitals of Faroald)
!> may couple the RAS partitions only one way: T(p,k) /= 0 for p in an
!> earlier partition than k (RAS1 < RAS2 < RAS3). This is the block upper
!> triangular form of RASSI's biorthonormalization (PART, Malmqvist,
!> IJQC 30, 479 (1986)); E_pk then moves an electron into an earlier
!> partition (fills a RAS1 hole or empties RAS3), so every step stays in the
!> RAS space and the transformation is exact there. This needs RAS limits
!> (minimum electrons in RAS1, maximum in RAS3); it does not hold for
!> cumulative upper bounds of GAS (RASSI stops on GAS wave functions).
!> Elements of the other direction must be zero: up to ThrMix (rounding
!> noise) they are set to zero in a local copy Tc, larger ones are an
!> error. T must not mix the symmetries.
!> T(nT) (in): norb x norb, column-major, nT = norb**2.
!> vec (inout): the RAS vector of symmetry iSym (in, optional, default the
!> CI symmetry), at least Faro_RAS_ndet(iSym) elements.
!> Cancel (out, optional): the largest cancellation in the sum of a step,
!> max_k (||v0|| + ||vec_k - v0||)/||vec_k|| (vec_k the result of step k), at
!> least 1. epsilon(1.0) * Cancel estimates the relative error of the result,
!> log10(Cancel) the digits lost; Cancel >= 1/epsilon(1.0) means that all
!> digits are lost (a caller should stop), huge(1.0) if a step cancels
!> exactly to a zero vector from nonzero terms. The
!> growth of the vector by H and its later return lose no digits and do not
!> count; neither does a cancellation inside the application of E_pk (alpha
!> and beta excitations of the determinants of one CSF), nor the loss from
!> the rounding of T itself (about epsilon(1.0)/|t_kk|).
subroutine Faro_RAS_traci(T,nT,vec,iSym,Cancel)
  integer(kind=iwp), intent(in) :: nT
  real(kind=wp), intent(in) :: T(nT)
  real(kind=wp), intent(inout) :: vec(:)
  integer(kind=iwp), intent(in), optional :: iSym
  real(kind=wp), intent(out), optional :: Cancel
  integer(kind=iwp) :: ca, cb, ia, ib, k, ls, nk, nv, o, p, prt(30)
  real(kind=wp) :: fac(0:2), NormOut, Terms, tkk
  character(len=40) :: Msg
  real(kind=wp), allocatable :: h1(:,:), Tc(:), v0(:), v1(:), v2(:)
  real(kind=wp), parameter :: ThrMix = 1.0e-10_wp

  ls = ras_lsym
  if (present(iSym)) ls = iSym
  nv = ras_nsv(ls)
  call Faro_RAS_check_size('Faro_RAS_traci: vec',size(vec,kind=iwp),nv)
  do k=1,ras_np
    prt(ras_pos(k)+1:ras_pos(k)+ras_o(k)) = k
  end do
  call mma_allocate(Tc,nT,label='ras_Tc')
  Tc(:) = T(:)
  do k=1,ras_norb
    do p=1,ras_norb
      if (prt(p) <= prt(k)) cycle
      if (abs(Tc((k-1)*ras_norb+p)) > ThrMix) then
        write(Msg,'(A,2I4,ES12.4)') 'T(p,k):',p,k,Tc((k-1)*ras_norb+p)
        call SysAbendMsg('Faro_RAS_traci','the transformation couples a RAS partition to an earlier one',Msg)
      end if
      Tc((k-1)*ras_norb+p) = Zero
    end do
  end do

  call mma_allocate(h1,ras_norb,ras_norb,label='ras_h1')
  call mma_allocate(v0,max(1,nv),label='ras_v0')
  call mma_allocate(v1,max(1,nv),label='ras_v1')
  call mma_allocate(v2,max(1,nv),label='ras_v2')
  if (present(Cancel)) Cancel = One
  do k=1,ras_norb
    tkk = Tc((k-1)*ras_norb+k)
    if (tkk == Zero) then
      write(Msg,'(A,I4)') 'T(k,k) = 0 for k =',k
      call SysAbendMsg('Faro_RAS_traci','the factorized single-orbital step divides by T(k,k)',Msg)
    end if
    h1(:,:) = Zero
    do p=1,ras_norb
      if (p /= k) h1(p,k) = Tc((k-1)*ras_norb+p)/tkk
    end do
    fac(0) = One
    fac(1) = tkk
    fac(2) = tkk*tkk
    ! v0 = tkk^n_k vec
    do cb=1,sb%ncls
      do ca=1,sa%ncls
        if (blk_sym(ca,cb,ls) < 0) cycle
        o = blk_sym(ca,cb,ls)
        do ib=1,sb%cls_nstr(cb)
          do ia=1,sa%cls_nstr(ca)
            o = o+1
            nk = 0
            if (btest(sa%str(sa%cls_off(ca)+ia),k-1)) nk = nk+1
            if (btest(sb%str(sb%cls_off(cb)+ib),k-1)) nk = nk+1
            v0(o) = fac(nk)*vec(o)
          end do
        end do
      end do
    end do
    call ras_apply_1e(h1,v0,v1,ls)
    call ras_apply_1e(h1,v1,v2,ls)
    vec(1:nv) = v0(1:nv)+v1(1:nv)+Half*v2(1:nv)
    if (present(Cancel)) then
      ! (||v0|| + ||vec - v0||)/||vec||, v2 reused for vec - v0
      v2(1:nv) = vec(1:nv)-v0(1:nv)
      Terms = dnrm2_(nv,v0,1)+dnrm2_(nv,v2,1)
      NormOut = dnrm2_(nv,vec,1)
      if (NormOut > Zero) then
        Cancel = max(Cancel,Terms/NormOut)
      else if (Terms > Zero) then
        Cancel = huge(Cancel)
      end if
    end if
  end do
  call mma_deallocate(Tc)
  call mma_deallocate(h1)
  call mma_deallocate(v0)
  call mma_deallocate(v1)
  call mma_deallocate(v2)
end subroutine Faro_RAS_traci

!> The number of determinants of the RAS/GAS space (all symmetries),
!> without setting anything up: Faro_nela/Faro_nelb electrons, o(k) orbitals in
!> partition k (np partitions), mn(k) to mx(k) electrons in the partitions
!> 1..k; in floating point (no overflow), for the memory estimate of RASSCF.
function Faro_RAS_count_dets(Faro_nela,Faro_nelb,np,o,mn,mx) result(n)
  real(kind=wp) :: n
  integer(kind=iwp), intent(in) :: Faro_nela, Faro_nelb, np, o(np), mn(np), mx(np)
  integer(kind=iwp) :: ia, ib, k, ne, nva, nvb
  real(kind=wp) :: fa
  logical(kind=iwp) :: ok
  integer(kind=iwp), allocatable :: VA(:,:), VB(:,:)
  n = Zero
  call occ_vectors(np,o,Faro_nela,nva,VA)
  call occ_vectors(np,o,Faro_nelb,nvb,VB)
  do ia=1,nva
    fa = One
    do k=1,np
      fa = fa*bin_r(VA(k,ia),o(k))
    end do
    do ib=1,nvb
      ok = .true.
      ne = 0
      do k=1,np
        ne = ne+VA(k,ia)+VB(k,ib)
        if ((ne < mn(k)) .or. (ne > mx(k))) ok = .false.
      end do
      if (.not. ok) cycle
      do k=1,np
        fa = fa*bin_r(VB(k,ib),o(k))
      end do
      n = n+fa
      fa = One
      do k=1,np
        fa = fa*bin_r(VA(k,ia),o(k))
      end do
    end do
  end do
  call mma_deallocate(VA)
  call mma_deallocate(VB)

  contains

  pure function bin_r(k,m) result(b)
    integer(kind=iwp), intent(in) :: k, m
    real(kind=wp) :: b
    integer(kind=iwp) :: i
    b = Zero
    if ((k < 0) .or. (k > m)) return
    b = One
    do i=1,min(k,m-k)
      b = b*real(m-min(k,m-k)+i,kind=wp)/real(i,kind=wp)
    end do
  end function bin_r

end function Faro_RAS_count_dets

end module Faroald_RAS
