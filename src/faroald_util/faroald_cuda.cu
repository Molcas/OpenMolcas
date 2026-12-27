/***********************************************************************
 * This file is part of OpenMolcas.                                     *
 *                                                                      *
 * OpenMolcas is free software; you can redistribute it and/or modify   *
 * it under the terms of the GNU Lesser General Public License, v. 2.1. *
 * OpenMolcas is distributed in the hope that it will be useful, but it *
 * is provided "as is" and without any express or implied warranties.   *
 * For more details see the full text of the license in the file        *
 * LICENSE or in <http://www.gnu.org/licenses/>.                        *
 ***********************************************************************/

/* The alpha-beta part of the Faroald RAS sigma (opposite_spin_dir of faroald_ras.F90) on the GPU, and its
 * same-spin part (same_spin, faro_cuda_ss_sigma; not in the order of the CPU sums) and 2-RDM overlaps.
 *
 * For every beta excitation batch b (beta groups cbj -> cbi, orbitals v,x; entries Jb_k -> Ib_k with sign),
 * as on the CPU, first Cp(k,Ja) = sgn_k vec(Ja,Jb_k), then for every alpha string Ia of a group allowed with
 * cbi and every k
 *   sgm(Ia,Ib_k) += sum over the alpha excitations Ja -> Ia (a+_t a_u, pair ka, sign s) of the symmetry ks
 *                   w Cp(k,Ja),  w = s g(t,u,v,x) (half for ka = kb in the singlet case)
 * in the order of the CPU loops (Ja ascending, ka descending for the diagonal ones of Ja = Ia), with separate
 * multiplications and additions (no fused multiply-add). A warp takes one Ia and 4 x 32 k (the excitation list
 * is the same in all lanes, Cp is read along k). The Ib_k of a batch are distinct, the batches run in order:
 * sgm is the same, bit for bit, as that of the CPU loops (compiled without fused multiply-add). The tables
 * live on the device from faro_cuda_setup to faro_cuda_release; vec, sgm and g are sent with every call and
 * the device memory for them is freed after it. */

#include <cuda_runtime.h>

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace {

struct Tables {
  bool ok = false;
  int nstr = 0, ncls_a = 0, ncls_b = 0, nbat = 0;
  std::vector<int> bat_cj, bat_ci, bat_v, bat_x;
  std::vector<std::int64_t> bat_off;
  int *str_cls = nullptr, *cls_off = nullptr, *cls_nstr = nullptr, *eoff = nullptr, *esrc = nullptr, *eka = nullptr;
  signed char *esgn = nullptr, *esym = nullptr;
  int *be_j = nullptr, *be_i = nullptr;
  signed char *be_sgn = nullptr;
  /* the 2-RDM: the alpha excitations sorted by (pair symmetry, pair key, source string); on the host
   * also their sign and pair key, and the first entry of symmetry s with a pair key >= ka: rng[s][ka] */
  int norb = 0;
  int *p_src = nullptr, *p_tgt = nullptr;
  std::vector<int> h_src, h_tgt, h_ka, h_cls;
  std::vector<signed char> h_sgn;
  std::vector<std::int64_t> rng;
};

Tables tab;
bool tried = false, dev_ok = false, warned = false, debug = false;
cudaStream_t stream = nullptr;

void warn(const char *what) {
  if (!warned) {
    std::printf(" Faroald GPU: %s; the work is done on the CPU\n", what);
    std::fflush(stdout);
    warned = true;
  }
}

bool init_device() {
  if (tried) return dev_ok;
  tried = true;
  /* development settings of the executor (documented in environment.rst, not for users; the
   * use of the GPU itself is decided by the program, see CI_Lib_Set_GPU) */
  debug = std::getenv("MOLCAS_FARO_GPU_DEBUG") != nullptr;
  int n = 0;
  if (cudaGetDeviceCount(&n) != cudaSuccess || n < 1) {
    cudaGetLastError();
    return false;
  }
  if (cudaStreamCreate(&stream) != cudaSuccess) {
    cudaGetLastError();
    return false;
  }
  dev_ok = true;
  return true;
}

template <typename T, typename S>
bool upload(T **d, const S *h, std::int64_t n, std::int64_t shift) {
  std::vector<T> v(static_cast<std::size_t>(n > 0 ? n : 1));
  for (std::int64_t i = 0; i < n; ++i) v[i] = static_cast<T>(h[i] - shift);
  if (cudaMalloc(reinterpret_cast<void **>(d), v.size() * sizeof(T)) != cudaSuccess) {
    cudaGetLastError();
    *d = nullptr;
    return false;
  }
  return cudaMemcpy(*d, v.data(), v.size() * sizeof(T), cudaMemcpyHostToDevice) == cudaSuccess;
}

void free_tables() {
  cudaFree(tab.str_cls);
  cudaFree(tab.cls_off);
  cudaFree(tab.cls_nstr);
  cudaFree(tab.eoff);
  cudaFree(tab.esrc);
  cudaFree(tab.eka);
  cudaFree(tab.esgn);
  cudaFree(tab.esym);
  cudaFree(tab.be_j);
  cudaFree(tab.be_i);
  cudaFree(tab.be_sgn);
  cudaFree(tab.p_src);
  cudaFree(tab.p_tgt);
  tab = Tables();
}

struct Args {
  int nstr, ncls_a, norb;
  const int *str_cls, *cls_off, *cls_nstr, *eoff, *esrc, *eka;
  const signed char *esgn, *esym;
  const int *be_j, *be_i;
  const signed char *be_sgn;
  const std::int64_t *blk_c, *blk_s;
  const double *g, *vec;
  double *sgm;
};

/* Cp(k,Ja) = sgn_k vec(Ja,Jb_k) (0 for the groups of Ja not in vec with cbj), k contiguous (leading
 * dimension ldk); through a tile in shared memory: the reads run along Ja, the writes along k. */
__global__ void k_gather(Args a, std::int64_t k0, int nk, int cbj, double *Cp, int ldk) {
  __shared__ double tile[32][33];
  const int ga0 = blockIdx.x * 32, kk0 = blockIdx.y * 32;
  for (int r = threadIdx.y; r < 32; r += blockDim.y) {
    const int k = kk0 + r, ga = ga0 + threadIdx.x;
    double v = 0.0;
    if (k < nk && ga < a.nstr) {
      const int caj = a.str_cls[ga];
      const std::int64_t oc = a.blk_c[caj + static_cast<std::int64_t>(cbj) * a.ncls_a];
      if (oc >= 0)
        v = static_cast<double>(a.be_sgn[k0 + k]) *
            a.vec[oc + static_cast<std::int64_t>(a.be_j[k0 + k]) * a.cls_nstr[caj] + (ga - a.cls_off[caj])];
    }
    tile[r][threadIdx.x] = v;
  }
  __syncthreads();
  for (int r = threadIdx.y; r < 32; r += blockDim.y) {
    const int ga = ga0 + r, k = kk0 + threadIdx.x;
    if (ga < a.nstr) Cp[static_cast<std::int64_t>(ga) * ldk + k] = tile[threadIdx.x][r];
  }
}

/* sgm(Ia,Ib_k) += sum over the alpha excitations Ja -> Ia: w Cp(k,Ja); a warp: one Ia and KPL x 32 k (lane l:
 * k = l, l+32, ..., the excitation data are read once for KPL terms). The skips of the CPU loops (other pair
 * symmetry, ka < kb for singlets, w = 0) are the same in all lanes of a warp; the GPU is limited by the
 * double precision arithmetic, so w = +-g (half for ka = kb in the singlet case, exact) is formed with the
 * sign bit and the only double precision operations are those of the sums. A Ja in a group not in vec has
 * Cp = 0: acc + (+-0) = acc (acc starts at +0 as on the CPU), the sums stay the same bit for bit. */
constexpr int KPL = 4;
__global__ void __launch_bounds__(256) k_ab_batch(Args a, const double *__restrict__ Cp, int ldk, std::int64_t k0, int nk,
                                                  int cbi, int kb, int ks, int singlet) {
  const int kk = blockIdx.y * (32 * KPL) + threadIdx.x;
  const int ia = blockIdx.x * blockDim.y + threadIdx.y;
  if (ia >= a.nstr) return;
  const int cai = a.str_cls[ia];
  const std::int64_t os = a.blk_s[cai + static_cast<std::int64_t>(cbi) * a.ncls_a];
  if (os < 0) return;
  const double *__restrict__ gc = a.g + static_cast<std::int64_t>(kb) * a.norb * a.norb;
  double acc[KPL];
#pragma unroll
  for (int j = 0; j < KPL; ++j) acc[j] = 0.0;
  const int e1 = a.eoff[ia + 1];
  for (int e = a.eoff[ia]; e < e1; ++e) {
    const int ka = __ldg(a.eka + e);
    if (__ldg(a.esym + e) != ks || (singlet && ka < kb)) continue;
    long long wb = __double_as_longlong(__ldg(gc + ka));
    if ((wb & 0x7fffffffffffffffLL) == 0) continue;
    if (singlet && ka == kb) wb = __double_as_longlong(0.5 * __longlong_as_double(wb));
    if (__ldg(a.esgn + e) < 0) wb ^= static_cast<long long>(0x8000000000000000ULL);
    const double w = __longlong_as_double(wb);
    const double *__restrict__ cp = Cp + static_cast<std::int64_t>(__ldg(a.esrc + e)) * ldk + kk;
#pragma unroll
    for (int j = 0; j < KPL; ++j) acc[j] = __dadd_rn(acc[j], __dmul_rn(w, __ldg(cp + 32 * j)));
  }
#pragma unroll
  for (int j = 0; j < KPL; ++j) {
    const int k = kk + 32 * j;
    if (k >= nk) break;
    const std::int64_t o = os + static_cast<std::int64_t>(a.be_i[k0 + k]) * a.cls_nstr[cai] + (ia - a.cls_off[cai]);
    a.sgm[o] = __dadd_rn(a.sgm[o], acc[j]);
  }
}

/* The partial overlaps of the 2-RDM: for the entries e0+i (i < ne) of the sorted list, Ja -> Ia, and the
 * chunks c of kc beta excitations: val(c,i) = sum over the k of the chunk, in order, of
 * bra(Ia,Ib_k) sgn_k ket(Ja,Jb_k) (0 if a block is not in bra or ket). */
__global__ void k_pdm_batch(Args a, const int *src, const int *tgt, std::int64_t e0, int ne, std::int64_t k0, int nk,
                            int kc, int cbj, int cbi, double *val) {
  const std::int64_t t = static_cast<std::int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  const int nc = (nk + kc - 1) / kc;
  if (t >= static_cast<std::int64_t>(ne) * nc) return;
  const int i = static_cast<int>(t % ne), c = static_cast<int>(t / ne);
  const int ga = src[e0 + i], ia = tgt[e0 + i];
  const int caj = a.str_cls[ga], cai = a.str_cls[ia];
  const std::int64_t oc = a.blk_c[caj + static_cast<std::int64_t>(cbj) * a.ncls_a];
  const std::int64_t ob = a.blk_s[cai + static_cast<std::int64_t>(cbi) * a.ncls_a];
  double acc = 0.0;
  if (oc >= 0 && ob >= 0) {
    const int naj = a.cls_nstr[caj], nai = a.cls_nstr[cai];
    const double *kv = a.vec + oc + (ga - a.cls_off[caj]);
    const double *bv = a.sgm + ob + (ia - a.cls_off[cai]);
    const int k1 = min(nk, (c + 1) * kc);
    for (int k = c * kc; k < k1; ++k) {
      const double kk = static_cast<double>(a.be_sgn[k0 + k]) * kv[static_cast<std::int64_t>(a.be_j[k0 + k]) * naj];
      acc = __dadd_rn(acc, __dmul_rn(bv[static_cast<std::int64_t>(a.be_i[k0 + k]) * nai], kk));
    }
  }
  val[t] = acc;
}

/* The overlaps of the same-spin 2-RDM: for the double excitation e (column strings Ic = ci[e] -> Jc = cj[e]),
 * val(e) = sum over the row groups cr, in order, of the sequential dot product of the column Jc of bra and
 * the column Ic of ket in the block (cr, group): as put in col_two_pdm. */
__global__ void k_ss_pdm(std::int64_t ndl, const int *ci, const int *cj, const int *str_cls, const int *str_idx,
                         int r_ncls, const int *r_nstr, const std::int64_t *offB, const std::int64_t *offK,
                         const double *bra, const double *ket, double *val) {
  const std::int64_t e = static_cast<std::int64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (e >= ndl) return;
  const int gi = ci[e], gj = cj[e];
  const int cli = str_cls[gi], clj = str_cls[gj];
  double v = 0.0;
  for (int cr = 0; cr < r_ncls; ++cr) {
    const std::int64_t ok = offK[cr + static_cast<std::int64_t>(cli) * r_ncls];
    const std::int64_t ob = offB[cr + static_cast<std::int64_t>(clj) * r_ncls];
    if (ok < 0 || ob < 0) continue;
    const int nr = r_nstr[cr];
    const double *kv = ket + ok + static_cast<std::int64_t>(str_idx[gi]) * nr;
    const double *bv = bra + ob + static_cast<std::int64_t>(str_idx[gj]) * nr;
    double d = 0.0;
    for (int k = 0; k < nr; ++k) d = __dadd_rn(d, __dmul_rn(bv[k], kv[k]));
    v = __dadd_rn(v, d);
  }
  val[e] = v;
}

/* The same-spin sigma (same_spin): for the column string Ic = blockIdx.x and the row group cr = blockIdx.y,
 * sgm(:,Ic) += sum over the entries e of Ic (target string Jc = ej[e], value ev[e]) of ev(e) vec(:,Jc) in the
 * block (cr, group): the rows k of the block in tiles of SS_RPT x blockDim.x, the entries through shared
 * memory (their offsets in vec, -1 if vec has no block (cr, group of Jc)). Each block owns its segment of sgm
 * and sums in a fixed order: the same result on every run. ej, str_cls and str_idx are 0-based here (upload
 * subtracts 1). */
constexpr int SS_RPT = 8, SS_NT = 128;
__global__ void __launch_bounds__(SS_NT) k_ss_sigma(const std::int64_t *ptr, const int *ej, const double *ev,
                                                     const int *str_cls, const int *str_idx, int r_ncls,
                                                     const int *r_nstr, const std::int64_t *offI,
                                                     const std::int64_t *offJ, const double *vec, double *sgm) {
  __shared__ std::int64_t s_off[SS_NT];
  __shared__ double s_val[SS_NT];
  const int gi = blockIdx.x, cr = blockIdx.y;
  const std::int64_t oi = offI[cr + static_cast<std::int64_t>(str_cls[gi]) * r_ncls];
  const int nr = r_nstr[cr];
  if (oi < 0 || nr == 0) return;
  double *s = sgm + oi + static_cast<std::int64_t>(str_idx[gi]) * nr;
  const std::int64_t e0 = ptr[gi], e1 = ptr[gi + 1];
  for (int k0 = 0; k0 < nr; k0 += SS_RPT * SS_NT) {
    double acc[SS_RPT];
    for (int q = 0; q < SS_RPT; ++q) acc[q] = 0.0;
    for (std::int64_t c0 = e0; c0 < e1; c0 += SS_NT) {
      const int nc = static_cast<int>(min(static_cast<std::int64_t>(SS_NT), e1 - c0));
      __syncthreads();
      if (threadIdx.x < nc) {
        const int gj = ej[c0 + threadIdx.x];
        const std::int64_t oj = offJ[cr + static_cast<std::int64_t>(str_cls[gj]) * r_ncls];
        s_off[threadIdx.x] = oj < 0 ? -1 : oj + static_cast<std::int64_t>(str_idx[gj]) * nr;
        s_val[threadIdx.x] = ev[c0 + threadIdx.x];
      }
      __syncthreads();
      for (int c = 0; c < nc; ++c) {
        const std::int64_t o = s_off[c];
        if (o < 0) continue;
        const double w = s_val[c];
        const double *v = vec + o;
        for (int q = 0; q < SS_RPT; ++q) {
          const int k = k0 + q * SS_NT + static_cast<int>(threadIdx.x);
          if (k < nr) acc[q] += w * v[k];
        }
      }
    }
    for (int q = 0; q < SS_RPT; ++q) {
      const int k = k0 + q * SS_NT + static_cast<int>(threadIdx.x);
      if (k < nr) s[k] += acc[q];
    }
  }
}

} // namespace

extern "C" {

/* The tables (Fortran values: 1-based strings, groups, orbitals and indices within the groups; cls_off,
 * eoff and bat_off 0-based offsets). The alpha excitations by target string: those of Ia are
 * eoff[Ia-1]..eoff[Ia]-1, with source string esrc, pair key eka = (u-1)*norb+t, sign esgn and pair
 * symmetry esym. Returns 1 on success. */
std::int64_t faro_cuda_setup(std::int64_t norb, std::int64_t nstr, std::int64_t ncls_a, const std::int64_t *cls_off,
                             const std::int64_t *cls_nstr, const std::int64_t *str_cls, const std::int64_t *eoff,
                             std::int64_t ne, const std::int64_t *esrc, const std::int64_t *eka,
                             const std::int64_t *esgn, const std::int64_t *esym, std::int64_t ncls_b, std::int64_t nbat,
                             const std::int64_t *bat_cj, const std::int64_t *bat_ci, const std::int64_t *bat_v,
                             const std::int64_t *bat_x, const std::int64_t *bat_off, std::int64_t nbe,
                             const std::int64_t *be_j, const std::int64_t *be_i, const std::int64_t *be_sgn) {
  if (!init_device()) return 0;
  free_tables();
  if (nstr <= 0 || nstr >= (std::int64_t(1) << 31) || ne >= (std::int64_t(1) << 31) || nbe >= (std::int64_t(1) << 31))
    return 0;
  bool ok = upload(&tab.str_cls, str_cls, nstr, 1) && upload(&tab.cls_off, cls_off, ncls_a, 0) &&
            upload(&tab.cls_nstr, cls_nstr, ncls_a, 0) && upload(&tab.eoff, eoff, nstr + 1, 0) &&
            upload(&tab.esrc, esrc, ne, 1) && upload(&tab.eka, eka, ne, 1) && upload(&tab.esgn, esgn, ne, 0) &&
            upload(&tab.esym, esym, ne, 0) && upload(&tab.be_j, be_j, nbe, 1) && upload(&tab.be_i, be_i, nbe, 1) &&
            upload(&tab.be_sgn, be_sgn, nbe, 0);
  if (!ok) {
    free_tables();
    warn("not enough device memory for the tables");
    return 0;
  }
  tab.nstr = static_cast<int>(nstr);
  tab.ncls_a = static_cast<int>(ncls_a);
  tab.ncls_b = static_cast<int>(ncls_b);
  tab.nbat = static_cast<int>(nbat);
  tab.bat_cj.resize(nbat);
  tab.bat_ci.resize(nbat);
  tab.bat_v.resize(nbat);
  tab.bat_x.resize(nbat);
  tab.bat_off.assign(bat_off, bat_off + nbat + 1);
  for (std::int64_t b = 0; b < nbat; ++b) {
    tab.bat_cj[b] = static_cast<int>(bat_cj[b] - 1);
    tab.bat_ci[b] = static_cast<int>(bat_ci[b] - 1);
    tab.bat_v[b] = static_cast<int>(bat_v[b]);
    tab.bat_x[b] = static_cast<int>(bat_x[b]);
  }
  /* the 2-RDM list */
  {
    std::vector<std::int64_t> idx(static_cast<std::size_t>(ne));
    std::vector<int> tgt(static_cast<std::size_t>(ne));
    for (std::int64_t ia = 0; ia < nstr; ++ia)
      for (std::int64_t e = eoff[ia]; e < eoff[ia + 1]; ++e) tgt[e] = static_cast<int>(ia);
    for (std::int64_t e = 0; e < ne; ++e) idx[e] = e;
    std::sort(idx.begin(), idx.end(), [&](std::int64_t p, std::int64_t q) {
      if (esym[p] != esym[q]) return esym[p] < esym[q];
      if (eka[p] != eka[q]) return eka[p] < eka[q];
      return esrc[p] < esrc[q];
    });
    const std::int64_t n2 = norb * norb;
    tab.norb = static_cast<int>(norb);
    tab.h_src.resize(ne);
    tab.h_tgt.resize(ne);
    tab.h_ka.resize(ne);
    tab.h_sgn.resize(ne);
    tab.rng.assign(static_cast<std::size_t>(9 * n2 + 1), ne);
    for (std::int64_t i = ne - 1; i >= 0; --i) {
      const std::int64_t e = idx[i];
      tab.h_src[i] = static_cast<int>(esrc[e] - 1);
      tab.h_tgt[i] = tgt[e];
      tab.h_ka[i] = static_cast<int>(eka[e] - 1);
      tab.h_sgn[i] = static_cast<signed char>(esgn[e]);
      tab.rng[(esym[e] - 1) * n2 + (eka[e] - 1)] = i;
    }
    /* rng[s*n2+ka]: the first entry of symmetry s+1 with a pair key >= ka (or of a later symmetry) */
    for (std::int64_t j = 9 * n2 - 1; j >= 0; --j) tab.rng[j] = std::min(tab.rng[j], tab.rng[j + 1]);
    tab.h_cls.assign(str_cls, str_cls + nstr);
    for (auto &c : tab.h_cls) c -= 1;
    ok = upload(&tab.p_src, tab.h_src.data(), ne, 0) && upload(&tab.p_tgt, tab.h_tgt.data(), ne, 0);
    if (!ok) {
      free_tables();
      warn("not enough device memory for the tables");
      return 0;
    }
  }
  tab.ok = true;
  return 1;
}

/* sgm += the alpha-beta part of H vec (opposite_spin_dir): g(norb,norb,norb,norb) the integrals, blk_c and
 * blk_s the block offsets of vec and sgm (Fortran blk_sym(:,:,isym), ncls_a x ncls_b, -1: no block), ks(b)
 * the pair symmetry of the alpha excitations of batch b. Returns 1 on success (else sgm is not changed). */
std::int64_t faro_cuda_ab_sigma(std::int64_t norb, const double *g, std::int64_t nvec, const double *vec,
                                std::int64_t nsgm, double *sgm, const std::int64_t *blk_c, const std::int64_t *blk_s,
                                const std::int64_t *ks, std::int64_t singlet) {
  if (!tab.ok) return 0;
  const auto t0 = std::chrono::steady_clock::now();
  cudaEvent_t e0 = nullptr, e1 = nullptr;
  if (debug) {
    cudaEventCreate(&e0);
    cudaEventCreate(&e1);
  }
  const std::int64_t ng = norb * norb * norb * norb, nblk = static_cast<std::int64_t>(tab.ncls_a) * tab.ncls_b;
  double *d_g = nullptr, *d_vec = nullptr, *d_sgm = nullptr, *d_cp = nullptr;
  std::int64_t *d_blk = nullptr;
  std::int64_t mxk = 0;
  for (int b = 0; b < tab.nbat; ++b) mxk = std::max(mxk, tab.bat_off[b + 1] - tab.bat_off[b]);
  const int ldk = static_cast<int>((mxk + 32 * KPL - 1) / (32 * KPL) * (32 * KPL));
  auto release = [&]() {
    cudaFree(d_cp);
    cudaFree(d_g);
    cudaFree(d_vec);
    cudaFree(d_sgm);
    cudaFree(d_blk);
  };
  if (cudaMalloc(&d_g, ng * sizeof(double)) != cudaSuccess || cudaMalloc(&d_vec, nvec * sizeof(double)) != cudaSuccess ||
      cudaMalloc(&d_sgm, nsgm * sizeof(double)) != cudaSuccess ||
      cudaMalloc(&d_blk, 2 * nblk * sizeof(std::int64_t)) != cudaSuccess ||
      cudaMalloc(&d_cp, std::max<std::int64_t>(1, static_cast<std::int64_t>(ldk) * tab.nstr) * sizeof(double)) != cudaSuccess) {
    cudaGetLastError();
    release();
    warn("not enough device memory for the vectors");
    return 0;
  }
  bool ok = cudaMemcpyAsync(d_g, g, ng * sizeof(double), cudaMemcpyHostToDevice, stream) == cudaSuccess &&
            cudaMemcpyAsync(d_vec, vec, nvec * sizeof(double), cudaMemcpyHostToDevice, stream) == cudaSuccess &&
            cudaMemcpyAsync(d_sgm, sgm, nsgm * sizeof(double), cudaMemcpyHostToDevice, stream) == cudaSuccess &&
            cudaMemcpyAsync(d_blk, blk_c, nblk * sizeof(std::int64_t), cudaMemcpyHostToDevice, stream) == cudaSuccess &&
            cudaMemcpyAsync(d_blk + nblk, blk_s, nblk * sizeof(std::int64_t), cudaMemcpyHostToDevice, stream) ==
                cudaSuccess;
  Args a{tab.nstr, tab.ncls_a, static_cast<int>(norb), tab.str_cls, tab.cls_off, tab.cls_nstr, tab.eoff, tab.esrc,
         tab.eka, tab.esgn, tab.esym, tab.be_j, tab.be_i, tab.be_sgn, d_blk, d_blk + nblk, d_g, d_vec, d_sgm};
  const int nwarp = 8;
  double t_gather = 0.0;
  if (debug) cudaEventRecord(e0, stream);
  for (int b = 0; ok && b < tab.nbat; ++b) {
    const std::int64_t k0 = tab.bat_off[b];
    const int nk = static_cast<int>(tab.bat_off[b + 1] - k0);
    if (nk <= 0) continue;
    /* no target block of this batch's beta group in sgm: nothing to do */
    bool any = false;
    for (int c = 0; c < tab.ncls_a && !any; ++c) any = blk_s[c + static_cast<std::int64_t>(tab.bat_ci[b]) * tab.ncls_a] >= 0;
    if (!any) continue;
    const int kb = (tab.bat_x[b] - 1) * static_cast<int>(norb) + (tab.bat_v[b] - 1);
    /* Cp up to a multiple of 32 KPL (zero beyond nk) */
    const int nkp = (nk + 32 * KPL - 1) / (32 * KPL) * (32 * KPL);
    k_gather<<<dim3(static_cast<unsigned>((tab.nstr + 31) / 32), static_cast<unsigned>(nkp / 32)), dim3(32, 8), 0, stream>>>(
        a, k0, nk, tab.bat_cj[b], d_cp, ldk);
    if (debug) {
      /* debug: the time of the gathers alone */
      cudaEvent_t g0, g1;
      cudaEventCreate(&g0);
      cudaEventCreate(&g1);
      cudaEventRecord(g0, stream);
      k_gather<<<dim3(static_cast<unsigned>((tab.nstr + 31) / 32), static_cast<unsigned>(nkp / 32)), dim3(32, 8), 0,
                 stream>>>(a, k0, nk, tab.bat_cj[b], d_cp, ldk);
      cudaEventRecord(g1, stream);
      cudaEventSynchronize(g1);
      float ms = 0.0f;
      cudaEventElapsedTime(&ms, g0, g1);
      t_gather += ms * 1e-3;
      cudaEventDestroy(g0);
      cudaEventDestroy(g1);
    }
    k_ab_batch<<<dim3(static_cast<unsigned>((tab.nstr + nwarp - 1) / nwarp), static_cast<unsigned>(nkp / (32 * KPL))),
                 dim3(32, nwarp), 0, stream>>>(a, d_cp, ldk, k0, nk, tab.bat_ci[b], kb, static_cast<int>(ks[b]),
                                               static_cast<int>(singlet));
    ok = cudaGetLastError() == cudaSuccess;
  }
  if (debug) cudaEventRecord(e1, stream);
  /* through a host copy: sgm is changed only if all went well */
  std::vector<double> h_sgm;
  if (ok) h_sgm.resize(static_cast<std::size_t>(nsgm));
  ok = ok && cudaMemcpyAsync(h_sgm.data(), d_sgm, nsgm * sizeof(double), cudaMemcpyDeviceToHost, stream) == cudaSuccess &&
       cudaStreamSynchronize(stream) == cudaSuccess;
  if (ok) {
    std::copy(h_sgm.begin(), h_sgm.end(), sgm);
  } else {
    cudaGetLastError();
    cudaStreamSynchronize(stream);
    warn("a CUDA call failed");
  }
  release();
  if (debug) {
    float ms = 0.0f;
    cudaEventElapsedTime(&ms, e0, e1);
    const double tot = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::fprintf(stderr, "Faroald GPU: ab sigma %.3f s, kernels %.3f s (gathers about %.3f s)\n", tot, ms * 1e-3, t_gather);
    cudaEventDestroy(e0);
    cudaEventDestroy(e1);
  }
  return ok ? 1 : 0;
}

/* p2 += the alpha-beta part of the 2-RDM <bra|...|ket> (ab_two_pdm): blk_b and blk_k the block offsets of bra
 * and ket, ks(b) the pair symmetry of batch b, kc the beta excitations per chunk of ab_two_pdm. The partial
 * overlaps of every (entry, chunk) come from the GPU, the sums into p2 are done here in the order of the CPU
 * loops (per batch and chunk, every element of p2 takes the values of one pair key, in the order of the
 * source strings): p2 is the same, bit for bit. Returns 1 on success (else p2 is not changed). */
std::int64_t faro_cuda_ab_pdm2(std::int64_t norb, std::int64_t nbra, const double *bra, std::int64_t nket,
                               const double *ket, double *p2, const std::int64_t *blk_b, const std::int64_t *blk_k,
                               const std::int64_t *ks, std::int64_t singlet, std::int64_t kc) {
  if (!tab.ok || norb != tab.norb || kc < 1) return 0;
  const std::int64_t n2 = norb * norb, nblk = static_cast<std::int64_t>(tab.ncls_a) * tab.ncls_b;
  /* the entry range and the number of values of every batch */
  std::vector<std::int64_t> be0(tab.nbat), bne(tab.nbat), bnc(tab.nbat);
  std::int64_t mx = 0;
  for (int b = 0; b < tab.nbat; ++b) {
    const std::int64_t kb = (tab.bat_x[b] - 1) * norb + (tab.bat_v[b] - 1), s = ks[b] - 1;
    be0[b] = tab.rng[s * n2 + (singlet ? kb : 0)];
    bne[b] = tab.rng[(s + 1) * n2] - be0[b];
    bnc[b] = (tab.bat_off[b + 1] - tab.bat_off[b] + kc - 1) / kc;
    mx = std::max(mx, bne[b] * bnc[b]);
  }
  const std::int64_t cap = std::max<std::int64_t>(mx, std::int64_t(32) << 20);
  double *d_bra = nullptr, *d_ket = nullptr, *d_val = nullptr;
  std::int64_t *d_blk = nullptr;
  auto release = [&]() {
    cudaFree(d_bra);
    cudaFree(d_ket);
    cudaFree(d_val);
    cudaFree(d_blk);
  };
  if (cudaMalloc(&d_bra, nbra * sizeof(double)) != cudaSuccess || cudaMalloc(&d_ket, nket * sizeof(double)) != cudaSuccess ||
      cudaMalloc(&d_val, cap * sizeof(double)) != cudaSuccess ||
      cudaMalloc(&d_blk, 2 * nblk * sizeof(std::int64_t)) != cudaSuccess) {
    cudaGetLastError();
    release();
    warn("not enough device memory for the 2-RDM");
    return 0;
  }
  bool ok = cudaMemcpyAsync(d_bra, bra, nbra * sizeof(double), cudaMemcpyHostToDevice, stream) == cudaSuccess &&
            cudaMemcpyAsync(d_ket, ket, nket * sizeof(double), cudaMemcpyHostToDevice, stream) == cudaSuccess &&
            cudaMemcpyAsync(d_blk, blk_k, nblk * sizeof(std::int64_t), cudaMemcpyHostToDevice, stream) == cudaSuccess &&
            cudaMemcpyAsync(d_blk + nblk, blk_b, nblk * sizeof(std::int64_t), cudaMemcpyHostToDevice, stream) ==
                cudaSuccess;
  Args a{tab.nstr, tab.ncls_a, static_cast<int>(norb), tab.str_cls, tab.cls_off, tab.cls_nstr, tab.eoff, tab.esrc,
         tab.eka, tab.esgn, tab.esym, tab.be_j, tab.be_i, tab.be_sgn, d_blk, d_blk + nblk, nullptr, d_ket,
         const_cast<double *>(d_bra)};
  /* the sums into a copy of p2 (p2 is changed only if all went well) */
  std::vector<double> q(p2, p2 + n2 * n2), h_val;
  std::vector<int> pend;
  std::vector<std::int64_t> poff;
  std::int64_t off = 0;
  auto flush = [&]() -> bool {
    if (pend.empty()) return true;
    h_val.resize(static_cast<std::size_t>(off));
    if (cudaMemcpyAsync(h_val.data(), d_val, off * sizeof(double), cudaMemcpyDeviceToHost, stream) != cudaSuccess ||
        cudaStreamSynchronize(stream) != cudaSuccess)
      return false;
    for (std::size_t j = 0; j < pend.size(); ++j) {
      const int b = pend[j];
      const std::int64_t kb = (tab.bat_x[b] - 1) * norb + (tab.bat_v[b] - 1);
      const std::int64_t cbj = tab.bat_cj[b], cbi = tab.bat_ci[b];
      const std::int64_t e0 = be0[b], ne = bne[b];
      for (std::int64_t c = 0; c < bnc[b]; ++c) {
        const double *v = h_val.data() + poff[j] + c * ne;
        for (std::int64_t i = 0; i < ne; ++i) {
          const std::int64_t e = e0 + i;
          if (blk_k[tab.h_cls[tab.h_src[e]] + cbj * tab.ncls_a] < 0 || blk_b[tab.h_cls[tab.h_tgt[e]] + cbi * tab.ncls_a] < 0)
            continue;
          const std::int64_t ka = tab.h_ka[e];
          double val = static_cast<double>(tab.h_sgn[e]) * v[i];
          if (singlet) {
            val = 2.0 * val;
            q[ka + kb * n2] += val;
            if (ka != kb) q[kb + ka * n2] += val;
          } else {
            q[ka + kb * n2] += val;
            q[kb + ka * n2] += val;
          }
        }
      }
    }
    pend.clear();
    poff.clear();
    off = 0;
    return true;
  };
  for (int b = 0; ok && b < tab.nbat; ++b) {
    const std::int64_t nv = bne[b] * bnc[b];
    if (nv == 0) continue;
    if (off + nv > cap) ok = flush();
    if (!ok) break;
    const std::int64_t k0 = tab.bat_off[b];
    const int nk = static_cast<int>(tab.bat_off[b + 1] - k0);
    const int nthr = 128;
    k_pdm_batch<<<static_cast<unsigned>((nv + nthr - 1) / nthr), nthr, 0, stream>>>(
        a, tab.p_src, tab.p_tgt, be0[b], static_cast<int>(bne[b]), k0, nk, static_cast<int>(kc), tab.bat_cj[b],
        tab.bat_ci[b], d_val + off);
    ok = cudaGetLastError() == cudaSuccess;
    pend.push_back(b);
    poff.push_back(off);
    off += nv;
  }
  ok = ok && flush();
  if (ok) {
    std::copy(q.begin(), q.end(), p2);
  } else {
    cudaGetLastError();
    cudaStreamSynchronize(stream);
    warn("a CUDA call failed");
  }
  release();
  return ok ? 1 : 0;
}

/* The overlaps val(e) of the same-spin 2-RDM (col_two_pdm) for the double excitations e of the column spin:
 * those of string Ic are off[Ic-1]..off[Ic]-1 (0-based), with target string cj (1-based); str_cls and str_idx
 * the group and index in the group (1-based) of the column strings, r_nstr the strings of the row groups,
 * offB and offK the block offsets of bra and ket (r_ncls x c_ncls, -1: no block). Returns 1 on success. */
std::int64_t faro_cuda_ss_pdm2(std::int64_t nstr, const std::int64_t *off, const std::int64_t *cj,
                               const std::int64_t *str_cls, const std::int64_t *str_idx, std::int64_t r_ncls,
                               const std::int64_t *r_nstr, std::int64_t c_ncls, const std::int64_t *offB,
                               const std::int64_t *offK, std::int64_t nbra, const double *bra, std::int64_t nket,
                               const double *ket, double *val) {
  if (!init_device()) return 0;
  const std::int64_t ndl = off[nstr], nblk = r_ncls * c_ncls;
  if (ndl <= 0) return 1;
  if (ndl >= (std::int64_t(1) << 31)) return 0;
  std::vector<std::int64_t> ci(static_cast<std::size_t>(ndl));
  for (std::int64_t g = 0; g < nstr; ++g)
    for (std::int64_t e = off[g]; e < off[g + 1]; ++e) ci[e] = g + 1;
  int *d_ci = nullptr, *d_cj = nullptr, *d_cls = nullptr, *d_idx = nullptr, *d_rn = nullptr;
  std::int64_t *d_blk = nullptr;
  double *d_bra = nullptr, *d_ket = nullptr, *d_val = nullptr;
  auto release = [&]() {
    cudaFree(d_ci);
    cudaFree(d_cj);
    cudaFree(d_cls);
    cudaFree(d_idx);
    cudaFree(d_rn);
    cudaFree(d_blk);
    cudaFree(d_bra);
    cudaFree(d_ket);
    cudaFree(d_val);
  };
  bool ok = upload(&d_ci, ci.data(), ndl, 1) && upload(&d_cj, cj, ndl, 1) && upload(&d_cls, str_cls, nstr, 1) &&
            upload(&d_idx, str_idx, nstr, 1) && upload(&d_rn, r_nstr, r_ncls, 0);
  ok = ok && cudaMalloc(&d_blk, 2 * nblk * sizeof(std::int64_t)) == cudaSuccess &&
       cudaMalloc(&d_bra, nbra * sizeof(double)) == cudaSuccess && cudaMalloc(&d_ket, nket * sizeof(double)) == cudaSuccess &&
       cudaMalloc(&d_val, ndl * sizeof(double)) == cudaSuccess;
  if (!ok) {
    cudaGetLastError();
    release();
    warn("not enough device memory for the 2-RDM");
    return 0;
  }
  ok = cudaMemcpyAsync(d_blk, offB, nblk * sizeof(std::int64_t), cudaMemcpyHostToDevice, stream) == cudaSuccess &&
       cudaMemcpyAsync(d_blk + nblk, offK, nblk * sizeof(std::int64_t), cudaMemcpyHostToDevice, stream) == cudaSuccess &&
       cudaMemcpyAsync(d_bra, bra, nbra * sizeof(double), cudaMemcpyHostToDevice, stream) == cudaSuccess &&
       cudaMemcpyAsync(d_ket, ket, nket * sizeof(double), cudaMemcpyHostToDevice, stream) == cudaSuccess;
  if (ok) {
    const int nthr = 128;
    k_ss_pdm<<<static_cast<unsigned>((ndl + nthr - 1) / nthr), nthr, 0, stream>>>(
        ndl, d_ci, d_cj, d_cls, d_idx, static_cast<int>(r_ncls), d_rn, d_blk, d_blk + nblk, d_bra, d_ket, d_val);
    ok = cudaGetLastError() == cudaSuccess &&
         cudaMemcpyAsync(val, d_val, ndl * sizeof(double), cudaMemcpyDeviceToHost, stream) == cudaSuccess &&
         cudaStreamSynchronize(stream) == cudaSuccess;
  }
  if (!ok) {
    cudaGetLastError();
    cudaStreamSynchronize(stream);
    warn("a CUDA call failed");
  }
  release();
  return ok ? 1 : 0;
}

/* sgm += the same-spin part of sigma of one spin (same_spin of faroald_ras.F90), with the column strings of
 * that spin: the entries of string Ic are ptr[Ic-1]..ptr[Ic]-1 (0-based), with target string ej (1-based) and
 * value ev; str_cls, str_idx the group and index in the group (1-based) of the column strings, r_nstr the
 * strings of the row groups, offI and offJ the block offsets of sgm and vec (r_ncls x c_ncls, -1: no block).
 * The sums are in another order than on the CPU (the same to round-off). Returns 1 on success (else sgm is
 * not changed). */
std::int64_t faro_cuda_ss_sigma(std::int64_t nstr, const std::int64_t *ptr, const std::int64_t *ej, const double *ev,
                                const std::int64_t *str_cls, const std::int64_t *str_idx, std::int64_t r_ncls,
                                const std::int64_t *r_nstr, std::int64_t c_ncls, const std::int64_t *offI,
                                const std::int64_t *offJ, std::int64_t nvec, const double *vec, std::int64_t nsgm,
                                double *sgm) {
  if (!init_device()) return 0;
  const std::int64_t ne = ptr[nstr], nblk = r_ncls * c_ncls;
  /* (the grid: nstr x r_ncls blocks) */
  if (ne >= (std::int64_t(1) << 31) || nstr >= (std::int64_t(1) << 31) || r_ncls > 65535) return 0;
  const auto t0 = std::chrono::steady_clock::now();
  int *d_ej = nullptr, *d_cls = nullptr, *d_idx = nullptr, *d_rn = nullptr;
  std::int64_t *d_ptr = nullptr, *d_blk = nullptr;
  double *d_ev = nullptr, *d_vec = nullptr, *d_sgm = nullptr;
  auto release = [&]() {
    cudaFree(d_ej);
    cudaFree(d_cls);
    cudaFree(d_idx);
    cudaFree(d_rn);
    cudaFree(d_ptr);
    cudaFree(d_blk);
    cudaFree(d_ev);
    cudaFree(d_vec);
    cudaFree(d_sgm);
  };
  bool ok = upload(&d_ej, ej, std::max<std::int64_t>(ne, 1), 1) && upload(&d_cls, str_cls, nstr, 1) &&
            upload(&d_idx, str_idx, nstr, 1) && upload(&d_rn, r_nstr, r_ncls, 0) && upload(&d_ptr, ptr, nstr + 1, 0);
  ok = ok && cudaMalloc(&d_blk, 2 * nblk * sizeof(std::int64_t)) == cudaSuccess &&
       cudaMalloc(&d_ev, std::max<std::int64_t>(ne, 1) * sizeof(double)) == cudaSuccess &&
       cudaMalloc(&d_vec, nvec * sizeof(double)) == cudaSuccess && cudaMalloc(&d_sgm, nsgm * sizeof(double)) == cudaSuccess;
  if (!ok) {
    cudaGetLastError();
    release();
    warn("not enough device memory for the same-spin sigma");
    return 0;
  }
  ok = cudaMemcpyAsync(d_blk, offI, nblk * sizeof(std::int64_t), cudaMemcpyHostToDevice, stream) == cudaSuccess &&
       cudaMemcpyAsync(d_blk + nblk, offJ, nblk * sizeof(std::int64_t), cudaMemcpyHostToDevice, stream) == cudaSuccess &&
       (ne == 0 || cudaMemcpyAsync(d_ev, ev, ne * sizeof(double), cudaMemcpyHostToDevice, stream) == cudaSuccess) &&
       cudaMemcpyAsync(d_vec, vec, nvec * sizeof(double), cudaMemcpyHostToDevice, stream) == cudaSuccess &&
       cudaMemcpyAsync(d_sgm, sgm, nsgm * sizeof(double), cudaMemcpyHostToDevice, stream) == cudaSuccess;
  std::vector<double> h_sgm;
  if (ok && nstr > 0 && r_ncls > 0) {
    k_ss_sigma<<<dim3(static_cast<unsigned>(nstr), static_cast<unsigned>(r_ncls)), SS_NT, 0, stream>>>(
        d_ptr, d_ej, d_ev, d_cls, d_idx, static_cast<int>(r_ncls), d_rn, d_blk, d_blk + nblk, d_vec, d_sgm);
    ok = cudaGetLastError() == cudaSuccess;
  }
  if (ok) h_sgm.resize(static_cast<std::size_t>(nsgm));
  ok = ok && cudaMemcpyAsync(h_sgm.data(), d_sgm, nsgm * sizeof(double), cudaMemcpyDeviceToHost, stream) == cudaSuccess &&
       cudaStreamSynchronize(stream) == cudaSuccess;
  if (ok) {
    std::copy(h_sgm.begin(), h_sgm.end(), sgm);
  } else {
    cudaGetLastError();
    cudaStreamSynchronize(stream);
    warn("a CUDA call failed");
  }
  release();
  if (debug)
    std::fprintf(stderr, "Faroald GPU: same-spin sigma %.3f s, %lld entries\n",
                 std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(), static_cast<long long>(ne));
  return ok ? 1 : 0;
}

/* Free the tables (end of the RAS setup). */
void faro_cuda_release() {
  if (dev_ok) free_tables();
}

} // extern "C"
