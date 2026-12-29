/***********************************************************************
* This file is part of OpenMolcas.                                     *
*                                                                      *
* OpenMolcas is free software; you can redistribute it and/or modify   *
* it under the terms of the GNU Lesser General Public License, v. 2.1. *
* OpenMolcas is distributed in the hope that it will be useful, but it *
* is provided "as is" and without any express or implied warranties.   *
* For more details see the full text of the license in the file        *
* LICENSE or in <http://www.gnu.org/licenses/>.                        *
*                                                                      *
* Copyright (C) 2026, Roland Lindh                                     *
***********************************************************************/

/* SGUGA on the GPU: executor of the plans recorded from SG_Epq_Psi (see sguga_gpu_rec.F90) and the
 * sigma vector H|Psi> of a split graph (sg_h_psi, sguga_sigma_gpu.F90) with the vectors on the device.
 *
 * A plan is the list of block operations of a set of E_pq applications, each labelled with an item
 * (the orbital pair). Its coupling blocks are stored once on the device as compressed rows by target
 * walk (stable: the couplings of one target keep the order of the CPU code). Operations whose outputs
 * may overlap are executed in successive waves (no atomics: the result does not depend on the
 * scheduling).
 *
 * Every entry point returns 1 on success and 0 if the GPU cannot do the work (no device, not enough
 * memory, a CUDA error): the caller then does the work on the CPU. Nothing in the host vectors is
 * changed before a complete success. */

#include <cuda_runtime.h>
#include <cublas_v2.h>

#include <algorithm>
#include <climits>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <chrono>
#include <map>
#include <tuple>
#include <vector>

namespace {

/* record layout (see sguga_gpu_rec.F90) */
constexpr int kNI = 14;
enum Kind { kCol = 1, kRow = 2, kCross = 3, kDiagU = 4, kDiagL = 5 };

/* a coupling block as compressed rows by target */
struct BlockDesc {
  std::int64_t seg;   /* offset of its ntgt+1 segment pointers in seg_ */
  std::int32_t ntgt;  /* number of targets */
};

/* one operation of a plan (host) */
struct Op {
  int kind, item;
  std::int64_t in_off, out_off;
  int nri, nci, nro, nco;
  int blk1, blk2;  /* row stage (Row, Cross), column stage (Col, Cross) */
  std::int64_t fac;
  double cpq;
};

/* one operation as executed (device) */
struct OpDev {
  const double *in;
  double *out;
  const double *fac;
  std::int32_t ldi, ldo, nrows, blk;
  double scale;
  std::int32_t assign, diag_rows;
};

struct Plan {
  std::vector<Op> ops;
  std::vector<std::int64_t> item_start; /* ops of item i: [item_start[i], item_start[i+1]) */
  int nitems = 0;
  std::vector<BlockDesc> blocks;
  std::int32_t *seg = nullptr, *src = nullptr;
  double *val = nullptr, *fac = nullptr;
  std::size_t bytes = 0;
  std::int64_t fp = 0; /* fingerprint of the pair list it was recorded for (Get_Plan) */
};

struct Device {
  bool tried = false, ok = false, warned = false;
  cublasHandle_t blas = nullptr;
  cudaStream_t stream = nullptr;
};

Device dev;
std::map<std::tuple<std::int64_t, std::int64_t, std::int64_t>, Plan *> plans;

/* device buffers, grown on demand */
struct Buf {
  void *p = nullptr;
  std::size_t n = 0;
  bool reserve(std::size_t bytes) {
    if (bytes <= n && p) return true;
    if (p) cudaFree(p);
    p = nullptr;
    n = 0;
    if (cudaMalloc(&p, std::max<std::size_t>(bytes, 256)) != cudaSuccess) {
      cudaGetLastError();
      return false;
    }
    n = std::max<std::size_t>(bytes, 256);
    return true;
  }
  void release() {
    if (p) cudaFree(p);
    p = nullptr;
    n = 0;
  }
};

Buf b_psi, b_sig, b_D, b_W, b_tmp, b_G, b_h1, b_ops, b_lops, b_pref;
std::int64_t n_psi = 0, n_sig = 0;
/* the work matrix V (v_ld x v_ncol) of the work entry points (sguga_cuda_work_*), with its own small buffers
 * (the shifts of work_dmul, the result of work_dot): the H|Psi> and density sessions keep theirs */
Buf b_V, b_Vs, b_R, b_M;
std::int64_t v_ld = 0, v_ncol = 0;
bool session = false;
bool debug = false;
std::size_t mem_cap = 0; /* MOLCAS_SGUGA_GPU_MEM (MiB): the most device memory to use, 0 = no limit */
long work_fail_at = 0;   /* MOLCAS_SGUGA_GPU_FAIL: the call of sguga_cuda_work_epq, _epq_acc or _gemm that fails (test of the
                            CPU fallback), 0 = none */
long work_epq_calls = 0; /* the calls of sguga_cuda_work_epq, _epq_acc and _gemm so far */

/* Device memory (bytes) that the large buffers D, W and the temporaries may take, counting the memory these
 * buffers hold now: the free memory less a reserve (cuBLAS workspace, other users), within mem_cap. */
std::size_t mem_for_work() {
  std::size_t free_b = 0, total_b = 0;
  if (cudaMemGetInfo(&free_b, &total_b) != cudaSuccess) return 0;
  const std::size_t held = b_D.n + b_W.n + b_tmp.n;
  const std::size_t keep = total_b / 20 + (std::size_t(256) << 20);
  std::size_t have = free_b + held > keep ? free_b + held - keep : 0;
  if (mem_cap > 0) {
    std::size_t other = b_psi.n + b_sig.n + b_G.n + b_h1.n + b_ops.n + b_lops.n + b_pref.n + b_V.n + b_Vs.n + b_R.n +
                        b_M.n;
    for (const auto &kv : plans) other += kv.second->bytes;
    const std::size_t cap = mem_cap > other ? mem_cap - other : 0;
    have = std::min(have, cap);
  }
  return have;
}

void warn(const char *what) {
  if (!dev.warned) {
    std::printf(" SGUGA GPU: %s; the work is done on the CPU\n", what);
    std::fflush(stdout);
    dev.warned = true;
  }
}

bool init_device() {
  if (dev.tried) return dev.ok;
  dev.tried = true;
  int n = 0;
  if (cudaGetDeviceCount(&n) != cudaSuccess || n < 1) {
    cudaGetLastError();
    return false;
  }
  if (cudaStreamCreate(&dev.stream) != cudaSuccess) return false;
  if (cublasCreate(&dev.blas) != CUBLAS_STATUS_SUCCESS) return false;
  cublasSetStream(dev.blas, dev.stream);
  /* development settings of the executor (documented in environment.rst, not for users; the
   * use of the GPU itself is decided by the program, see CI_Lib_Set_GPU) */
  debug = std::getenv("MOLCAS_SGUGA_GPU_DEBUG") != nullptr;
  const char *cap = std::getenv("MOLCAS_SGUGA_GPU_MEM");
  if (cap) mem_cap = static_cast<std::size_t>(std::max(0LL, std::atoll(cap))) << 20;
  const char *fail = std::getenv("MOLCAS_SGUGA_GPU_FAIL");
  if (fail) work_fail_at = std::max(0L, std::atol(fail));
  dev.ok = true;
  return true;
}

void free_plan(Plan *p) {
  if (!p) return;
  cudaFree(p->seg);
  cudaFree(p->src);
  cudaFree(p->val);
  cudaFree(p->fac);
  delete p;
}

/* ---------------------------------------------------------------------------------------------- kernels */

__device__ __forceinline__ int find_op(const std::int64_t *pref, int n, std::int64_t task) {
  int lo = 0, hi = n - 1;
  while (lo < hi) {
    int mid = (lo + hi + 1) >> 1;
    if (pref[mid] <= task)
      lo = mid;
    else
      hi = mid - 1;
  }
  return lo;
}

/* Out(t,j) (+)= scale sum_{c in seg(t)} val(c) In(src(c),j): one task per column j */
__global__ void k_row(const OpDev *ops, const std::int32_t *lops, const std::int64_t *pref, int nl, std::int64_t ntask,
                      const BlockDesc *blks, const std::int32_t *seg, const std::int32_t *src, const double *val) {
  for (std::int64_t task = blockIdx.x; task < ntask; task += gridDim.x) {
    const int k = find_op(pref, nl, task);
    const OpDev op = ops[lops[k]];
    const std::int64_t j = task - pref[k];
    const BlockDesc b = blks[op.blk];
    const double *in = op.in + j * op.ldi;
    double *out = op.out + j * op.ldo;
    const std::int32_t *sg = seg + b.seg;
    for (int t = threadIdx.x; t < b.ntgt; t += blockDim.x) {
      const int c0 = sg[t], c1 = sg[t + 1];
      double s = 0.0;
      for (int c = c0; c < c1; ++c) s += val[c] * in[src[c]];
      if (op.assign)
        out[t] = op.scale * s;
      else if (c1 > c0)
        out[t] += op.scale * s;
    }
  }
}

/* Out(:,t) += scale sum_{c in seg(t)} val(c) In(:,src(c)): one task per target column t */
__global__ void k_col(const OpDev *ops, const std::int32_t *lops, const std::int64_t *pref, int nl, std::int64_t ntask,
                      const BlockDesc *blks, const std::int32_t *seg, const std::int32_t *src, const double *val) {
  for (std::int64_t task = blockIdx.x; task < ntask; task += gridDim.x) {
    const int k = find_op(pref, nl, task);
    const OpDev op = ops[lops[k]];
    const std::int64_t t = task - pref[k];
    const BlockDesc b = blks[op.blk];
    const int c0 = seg[b.seg + t], c1 = seg[b.seg + t + 1];
    if (c1 == c0) continue;
    double *out = op.out + t * op.ldo;
    for (int r = threadIdx.x; r < op.nrows; r += blockDim.x) {
      double s = 0.0;
      for (int c = c0; c < c1; ++c) s += val[c] * op.in[r + static_cast<std::int64_t>(src[c]) * op.ldi];
      out[r] += op.scale * s;
    }
  }
}

/* Out(:,j) += scale F In(:,j), F per row (diag_rows) or per column: one task per column j */
__global__ void k_diag(const OpDev *ops, const std::int32_t *lops, const std::int64_t *pref, int nl, std::int64_t ntask) {
  for (std::int64_t task = blockIdx.x; task < ntask; task += gridDim.x) {
    const int k = find_op(pref, nl, task);
    const OpDev op = ops[lops[k]];
    const std::int64_t j = task - pref[k];
    const double *in = op.in + j * op.ldi;
    double *out = op.out + j * op.ldo;
    if (op.diag_rows) {
      for (int r = threadIdx.x; r < op.nrows; r += blockDim.x) out[r] += op.scale * op.fac[r] * in[r];
    } else {
      const double f = op.scale * op.fac[j];
      if (f == 0.0) continue;
      for (int r = threadIdx.x; r < op.nrows; r += blockDim.x) out[r] += f * in[r];
    }
  }
}

/* Out(r,j) = (D(r) - shift(j)) In(r,j), r < n: the columns j < ncol (leading dimension ld) */
__global__ void k_dmul(const double *D, const double *in, double *out, const double *shift, std::int64_t n, int ncol,
                       std::int64_t ld) {
  for (int j = blockIdx.y; j < ncol; j += gridDim.y) {
    const double s = shift[j];
    for (std::int64_t r = blockIdx.x * static_cast<std::int64_t>(blockDim.x) + threadIdx.x; r < n;
         r += static_cast<std::int64_t>(gridDim.x) * blockDim.x)
      out[r + j * ld] = (D[r] - s) * in[r + j * ld];
  }
}

/* ---------------------------------------------------------------------------------------------- plans */

bool build_plan(Plan *p, std::int64_t nrec, const std::int64_t *ri, const double *rr, std::int64_t nfac, const double *fac,
                const std::int64_t *icoup, std::int64_t nicoup, const double *vtab, std::int64_t nvtab, std::int64_t nitems) {
  /* unique (couplings, role, targets) -> block */
  std::map<std::tuple<std::int64_t, std::int64_t, int, int, int>, int> bmap;
  std::vector<std::int32_t> h_seg, h_src;
  std::vector<double> h_val;
  auto get_block = [&](std::int64_t licp, std::int64_t ncp, int swap, int role, int ntgt, int nsrc) -> int {
    /* role 0: targets are rows (Row, first stage of Cross), 1: targets are columns (Col, second stage) */
    auto key = std::make_tuple(licp, ncp, swap, role, ntgt);
    auto it = bmap.find(key);
    if (it != bmap.end()) return it->second;
    if (licp < 0 || ncp < 0 || licp + ncp > nicoup || ntgt < 0) return -1;
    BlockDesc b;
    b.seg = static_cast<std::int64_t>(h_seg.size());
    b.ntgt = ntgt;
    const std::int64_t base = static_cast<std::int64_t>(h_src.size());
    std::vector<std::int32_t> cnt(ntgt + 1, 0);
    for (std::int64_t c = 0; c < ncp; ++c) {
      const std::int64_t *cp = icoup + 3 * (licp + c);
      const std::int64_t s = (swap ? cp[1] : cp[0]) - 1, t = (swap ? cp[0] : cp[1]) - 1;
      if (s < 0 || s >= nsrc || t < 0 || t >= ntgt || cp[2] < 1 || cp[2] > nvtab) return -1;
      cnt[t + 1]++;
    }
    for (int t = 0; t < ntgt; ++t) cnt[t + 1] += cnt[t];
    for (int t = 0; t <= ntgt; ++t) h_seg.push_back(static_cast<std::int32_t>(base + cnt[t]));
    h_src.resize(base + ncp);
    h_val.resize(base + ncp);
    std::vector<std::int32_t> pos(cnt.begin(), cnt.end() - 1);
    for (std::int64_t c = 0; c < ncp; ++c) {
      const std::int64_t *cp = icoup + 3 * (licp + c);
      const std::int64_t s = (swap ? cp[1] : cp[0]) - 1, t = (swap ? cp[0] : cp[1]) - 1;
      const std::int64_t at = base + pos[t]++;
      h_src[at] = static_cast<std::int32_t>(s);
      h_val[at] = vtab[cp[2] - 1];
    }
    if (h_src.size() > 0x7fffffff) return -1;
    p->blocks.push_back(b);
    const int id = static_cast<int>(p->blocks.size()) - 1;
    bmap[key] = id;
    return id;
  };

  p->nitems = static_cast<int>(nitems);
  p->item_start.assign(nitems + 1, 0);
  p->ops.reserve(nrec);
  for (std::int64_t k = 0; k < nrec; ++k) {
    const std::int64_t *r = ri + kNI * k;
    Op op;
    op.kind = static_cast<int>(r[0]);
    op.item = static_cast<int>(r[1]) - 1;
    op.in_off = r[2];
    op.out_off = r[3];
    op.nri = static_cast<int>(r[4]);
    op.nci = static_cast<int>(r[5]);
    op.nro = static_cast<int>(r[6]);
    op.nco = static_cast<int>(r[7]);
    op.blk1 = op.blk2 = -1;
    op.fac = r[13];
    op.cpq = rr[k];
    if (op.item < 0 || op.item >= nitems) return false;
    if (!p->ops.empty() && op.item < p->ops.back().item) return false; /* items in order */
    switch (op.kind) {
      case kCol:
        op.blk2 = get_block(r[8], r[9], static_cast<int>(r[10]), 1, op.nco, op.nci);
        if (op.blk2 < 0) return false;
        break;
      case kRow:
        op.blk1 = get_block(r[8], r[9], static_cast<int>(r[10]), 0, op.nro, op.nri);
        if (op.blk1 < 0) return false;
        break;
      case kCross:
        op.blk1 = get_block(r[8], r[9], static_cast<int>(r[10]), 0, op.nro, op.nri);
        op.blk2 = get_block(r[11], r[12], static_cast<int>(r[10]), 1, op.nco, op.nci);
        if (op.blk1 < 0 || op.blk2 < 0) return false;
        break;
      case kDiagU:
        if (op.fac < 0 || op.fac + op.nro > nfac) return false;
        break;
      case kDiagL:
        if (op.fac < 0 || op.fac + op.nco > nfac) return false;
        break;
      default:
        return false;
    }
    p->ops.push_back(op);
  }
  /* item ranges */
  {
    std::size_t k = 0;
    for (int i = 0; i <= p->nitems; ++i) {
      while (k < p->ops.size() && p->ops[k].item < i) ++k;
      p->item_start[i] = static_cast<std::int64_t>(k);
    }
  }
  /* upload */
  auto up = [&](auto **d, const auto &h) -> bool {
    using T = typename std::remove_reference<decltype(h)>::type::value_type;
    const std::size_t bytes = std::max<std::size_t>(1, h.size()) * sizeof(T);
    if (cudaMalloc(reinterpret_cast<void **>(d), bytes) != cudaSuccess) {
      cudaGetLastError();
      *d = nullptr;
      return false;
    }
    p->bytes += bytes;
    if (!h.empty() && cudaMemcpy(*d, h.data(), h.size() * sizeof(T), cudaMemcpyHostToDevice) != cudaSuccess) return false;
    return true;
  };
  std::vector<double> h_fac(fac, fac + nfac);
  return up(&p->seg, h_seg) && up(&p->src, h_src) && up(&p->val, h_val) && up(&p->fac, h_fac);
}

/* ---------------------------------------------------------------------------------------------- execution */

/* The doubles of crossing temporaries that run_plan needs for the items [lo,hi) (the same waves: by output
 * block, and by item if the items write separate columns). */
std::int64_t tmp_need(const Plan *p, int lo, int hi, bool by_item) {
  if (lo >= hi) return 0;
  std::map<std::pair<int, std::int64_t>, int> seen;
  std::vector<std::int64_t> wave_tmp;
  for (std::int64_t k = p->item_start[lo]; k < p->item_start[hi]; ++k) {
    const Op &op = p->ops[k];
    int &w = seen[{by_item ? op.item : -1, op.out_off}];
    const int wv = w++;
    if (op.kind != kCross) continue;
    if (static_cast<int>(wave_tmp.size()) <= wv) wave_tmp.resize(wv + 1, 0);
    wave_tmp[wv] += static_cast<std::int64_t>(op.nro) * op.nci;
  }
  return wave_tmp.empty() ? 0 : *std::max_element(wave_tmp.begin(), wave_tmp.end());
}

/* Execute the operations of the items [lo,hi) of a plan.
 * in_base/out_base: the input/output vectors; with in_col (out_col) > 0 item i reads (writes) the column
 * i-col0 of a matrix with that leading dimension instead. Operations that may write the same block (the
 * same output block of the same output vector) go to successive waves. */
bool run_plan(const Plan *p, int lo, int hi, const double *in_base, std::int64_t in_col, double *out_base,
              std::int64_t out_col, int col0) {
  if (lo >= hi) return true;
  const std::int64_t k0 = p->item_start[lo], k1 = p->item_start[hi];
  const std::int64_t nop = k1 - k0;
  if (nop == 0) return true;

  /* waves */
  std::vector<int> wave(nop);
  int nwave = 0;
  {
    std::map<std::pair<int, std::int64_t>, int> seen;
    for (std::int64_t k = 0; k < nop; ++k) {
      const Op &op = p->ops[k0 + k];
      const int okey = out_col > 0 ? op.item : -1;
      int &w = seen[{okey, op.out_off}];
      wave[k] = w++;
      nwave = std::max(nwave, w);
    }
  }

  /* device descriptors; the temporaries of the crossing operations, per wave */
  std::vector<OpDev> h_ops(nop);
  std::vector<std::int64_t> tmp_off(nop, -1);
  std::vector<std::int64_t> wave_tmp(nwave, 0);
  for (std::int64_t k = 0; k < nop; ++k) {
    const Op &op = p->ops[k0 + k];
    if (op.kind == kCross) {
      tmp_off[k] = wave_tmp[wave[k]];
      wave_tmp[wave[k]] += static_cast<std::int64_t>(op.nro) * op.nci;
    }
  }
  const std::int64_t tmp_max = nwave ? *std::max_element(wave_tmp.begin(), wave_tmp.end()) : 0;
  if (!b_tmp.reserve(static_cast<std::size_t>(tmp_max) * sizeof(double))) return false;
  double *tmp = static_cast<double *>(b_tmp.p);

  /* per operation two descriptors: [2k] the (first) stage, [2k+1] the second stage of a crossing */
  h_ops.assign(2 * nop, OpDev{});
  for (std::int64_t k = 0; k < nop; ++k) {
    const Op &op = p->ops[k0 + k];
    const double *in = in_base + (in_col > 0 ? (op.item - col0) * in_col : 0) + op.in_off;
    double *out = out_base + (out_col > 0 ? (op.item - col0) * out_col : 0) + op.out_off;
    OpDev &a = h_ops[2 * k], &b = h_ops[2 * k + 1];
    switch (op.kind) {
      case kRow:
        a = OpDev{in, out, nullptr, op.nri, op.nro, op.nro, op.blk1, op.cpq, 0, 0};
        break;
      case kCol:
        a = OpDev{in, out, nullptr, op.nri, op.nro, op.nro, op.blk2, op.cpq, 0, 0};
        break;
      case kCross:
        a = OpDev{in, tmp + tmp_off[k], nullptr, op.nri, op.nro, op.nro, op.blk1, 1.0, 1, 0};
        b = OpDev{tmp + tmp_off[k], out, nullptr, op.nro, op.nro, op.nro, op.blk2, op.cpq, 0, 0};
        break;
      case kDiagU:
        a = OpDev{in, out, p->fac + op.fac, op.nro, op.nro, op.nro, -1, op.cpq, 0, 1};
        break;
      case kDiagL:
        a = OpDev{in, out, p->fac + op.fac, op.nro, op.nro, op.nro, -1, op.cpq, 0, 0};
        break;
    }
  }
  if (!b_ops.reserve(h_ops.size() * sizeof(OpDev))) return false;
  OpDev *d_ops = static_cast<OpDev *>(b_ops.p);
  if (cudaMemcpyAsync(d_ops, h_ops.data(), h_ops.size() * sizeof(OpDev), cudaMemcpyHostToDevice, dev.stream) != cudaSuccess)
    return false;

  /* launch lists: per wave, three launches (row stage + diagonal, column stage) */
  std::vector<std::int32_t> h_l;
  std::vector<std::int64_t> h_pref;
  struct Launch {
    int kernel; /* 0 row, 1 col, 2 diag */
    std::int64_t l0, nl, p0, ntask;
  };
  std::vector<Launch> launches;
  std::vector<std::vector<std::int64_t>> by_wave(nwave);
  for (std::int64_t k = 0; k < nop; ++k) by_wave[wave[k]].push_back(k);
  for (int w = 0; w < nwave; ++w) {
    for (int kern = 0; kern < 3; ++kern) {
      Launch L{kern, static_cast<std::int64_t>(h_l.size()), 0, static_cast<std::int64_t>(h_pref.size()), 0};
      for (std::int64_t k : by_wave[w]) {
        const Op &op = p->ops[k0 + k];
        std::int64_t nt = 0;
        int desc = -1;
        if (kern == 0 && (op.kind == kRow || op.kind == kCross)) {
          desc = static_cast<int>(2 * k);
          nt = op.kind == kRow ? op.nco : op.nci;
        } else if (kern == 1 && (op.kind == kCol || op.kind == kCross)) {
          desc = static_cast<int>(op.kind == kCol ? 2 * k : 2 * k + 1);
          nt = op.nco;
        } else if (kern == 2 && (op.kind == kDiagU || op.kind == kDiagL)) {
          desc = static_cast<int>(2 * k);
          nt = op.nco;
        }
        if (desc < 0 || nt <= 0) continue;
        h_l.push_back(desc);
        h_pref.push_back(L.ntask);
        L.ntask += nt;
        L.nl++;
      }
      if (L.nl > 0) launches.push_back(L);
    }
  }
  if (!b_lops.reserve(std::max<std::size_t>(1, h_l.size()) * sizeof(std::int32_t)) ||
      !b_pref.reserve(std::max<std::size_t>(1, h_pref.size()) * sizeof(std::int64_t)))
    return false;
  std::int32_t *d_l = static_cast<std::int32_t *>(b_lops.p);
  std::int64_t *d_pref = static_cast<std::int64_t *>(b_pref.p);
  if (!h_l.empty()) {
    if (cudaMemcpyAsync(d_l, h_l.data(), h_l.size() * sizeof(std::int32_t), cudaMemcpyHostToDevice, dev.stream) !=
            cudaSuccess ||
        cudaMemcpyAsync(d_pref, h_pref.data(), h_pref.size() * sizeof(std::int64_t), cudaMemcpyHostToDevice, dev.stream) !=
            cudaSuccess)
      return false;
  }
  /* the block table of the plan */
  static Buf b_blk;
  if (!b_blk.reserve(std::max<std::size_t>(1, p->blocks.size()) * sizeof(BlockDesc))) return false;
  BlockDesc *d_blk = static_cast<BlockDesc *>(b_blk.p);
  if (!p->blocks.empty() && cudaMemcpyAsync(d_blk, p->blocks.data(), p->blocks.size() * sizeof(BlockDesc),
                                            cudaMemcpyHostToDevice, dev.stream) != cudaSuccess)
    return false;

  for (const Launch &L : launches) {
    const unsigned grid = static_cast<unsigned>(std::min<std::int64_t>(L.ntask, 1 << 20));
    const int nl = static_cast<int>(L.nl);
    if (L.kernel == 0)
      k_row<<<grid, 128, 0, dev.stream>>>(d_ops, d_l + L.l0, d_pref + L.p0, nl, L.ntask, d_blk, p->seg, p->src, p->val);
    else if (L.kernel == 1)
      k_col<<<grid, 128, 0, dev.stream>>>(d_ops, d_l + L.l0, d_pref + L.p0, nl, L.ntask, d_blk, p->seg, p->src, p->val);
    else
      k_diag<<<grid, 128, 0, dev.stream>>>(d_ops, d_l + L.l0, d_pref + L.p0, nl, L.ntask);
  }
  /* the host arrays of this call are reused by the next one: wait */
  return cudaStreamSynchronize(dev.stream) == cudaSuccess && cudaGetLastError() == cudaSuccess;
}

} // namespace

/* ---------------------------------------------------------------------------------------------- interface */

extern "C" {

/* Find a plan: 1 if it exists and was recorded for the pair list with fingerprint fp, 2 if it exists for another
 * pair list, 0 otherwise (also if the GPU is not usable: then plans are not built). */
std::int64_t sguga_cuda_plan_find(std::int64_t id, std::int64_t sym, std::int64_t phase, std::int64_t fp) {
  if (!init_device()) return 0;
  auto it = plans.find(std::make_tuple(id, sym, phase));
  if (it == plans.end()) return 0;
  return it->second->fp == fp ? 1 : 2;
}

/* Store a recorded plan under (id, sym, phase). rec_i(14,nrec), rec_r(nrec), fac(nfac), icoup(3,nicoup), vtab(nvtab). */
std::int64_t sguga_cuda_plan_store(std::int64_t id, std::int64_t sym, std::int64_t phase, std::int64_t nrec,
                                   const std::int64_t *rec_i, const double *rec_r, std::int64_t nfac, const double *fac,
                                   const std::int64_t *icoup, std::int64_t nicoup, const double *vtab, std::int64_t nvtab,
                                   std::int64_t nitems, std::int64_t fp) {
  if (!init_device()) return 0;
  const auto key = std::make_tuple(id, sym, phase);
  auto it = plans.find(key);
  if (it != plans.end()) {
    free_plan(it->second);
    plans.erase(it);
  }
  Plan *p = new Plan;
  if (!build_plan(p, nrec, rec_i, rec_r, nfac, fac, icoup, nicoup, vtab, nvtab, nitems)) {
    free_plan(p);
    warn("a plan could not be built or stored");
    return 0;
  }
  p->fp = fp;
  plans[key] = p;
  return 1;
}

/* Release the plans of a graph (id), or all of them (id < 0). */
void sguga_cuda_release(std::int64_t id) {
  for (auto it = plans.begin(); it != plans.end();) {
    if (id < 0 || std::get<0>(it->first) == id) {
      free_plan(it->second);
      it = plans.erase(it);
    } else {
      ++it;
    }
  }
}

/* Start H|Psi>: Psi (n) to the device, Sigma (n) = 0 on the device. */
std::int64_t sguga_cuda_hpsi_begin(const double *psi, std::int64_t n, std::int64_t nsig) {
  session = false;
  if (!init_device() || n <= 0 || nsig <= 0) return 0;
  if (!b_psi.reserve(n * sizeof(double)) || !b_sig.reserve(nsig * sizeof(double))) {
    warn("not enough device memory for the CI vectors");
    return 0;
  }
  if (cudaMemcpyAsync(b_psi.p, psi, n * sizeof(double), cudaMemcpyHostToDevice, dev.stream) != cudaSuccess ||
      cudaMemsetAsync(b_sig.p, 0, nsig * sizeof(double), dev.stream) != cudaSuccess)
    return 0;
  n_psi = n;
  n_sig = nsig;
  session = true;
  return 1;
}

/* One symmetry block of pairs (sg_h_psi): D(:,p) = S_p|Psi> (plan D: items p, Psi -> columns of D, mCSF rows),
 * Sigma += D h1 (if do1e: D and Sigma of the same symmetry), W = D G^T, Sigma += S_q W(:,q) (plan S: items q,
 * columns of W -> Sigma). G(nq,np) column-major, h1(np). D and W are chunked over the items if they do not fit.
 * The plans of the given phase: 1, items S_p (sg_h_psi); 2, items E_ij and E_ji (sg_h_psi_ras, sg_h_op_core;
 * np, nq = 2 x the pairs). np = nq but for an operator of another symmetry than the totally symmetric one. */
std::int64_t sguga_cuda_hpsi_block(std::int64_t id, std::int64_t sym_d, std::int64_t sym_s, std::int64_t phase,
                                   std::int64_t mcsf, std::int64_t np, std::int64_t nq, const double *G, const double *h1,
                                   std::int64_t do1e) {
  if (!session) return 0;
  auto itd = plans.find(std::make_tuple(id, sym_d, phase));
  auto its = plans.find(std::make_tuple(id, sym_s, phase));
  if (itd == plans.end() || its == plans.end()) return 0;
  const Plan *pd = itd->second, *ps = its->second;
  if (pd->nitems != np || ps->nitems != nq || mcsf <= 0) return 0;

  if (!b_G.reserve(nq * np * sizeof(double)) || !b_h1.reserve(np * sizeof(double))) return 0;
  if (cudaMemcpyAsync(b_G.p, G, nq * np * sizeof(double), cudaMemcpyHostToDevice, dev.stream) != cudaSuccess) return 0;
  if (do1e && cudaMemcpyAsync(b_h1.p, h1, np * sizeof(double), cudaMemcpyHostToDevice, dev.stream) != cudaSuccess) return 0;

  /* the columns of D and W (nc each) that fit with the crossing temporaries of the chunks (exactly as
   * run_plan needs them): all, or the most found by shrinking */
  const std::size_t have = mem_for_work();
  auto need = [&](std::int64_t n) -> std::size_t {
    std::int64_t t = 0;
    for (std::int64_t i = 0; i < np; i += n)
      t = std::max(t, tmp_need(pd, static_cast<int>(i), static_cast<int>(std::min(np, i + n)), true));
    for (std::int64_t i = 0; i < nq; i += n)
      t = std::max(t, tmp_need(ps, static_cast<int>(i), static_cast<int>(std::min(nq, i + n)), false));
    return (2 * static_cast<std::size_t>(n) * mcsf + static_cast<std::size_t>(t)) * sizeof(double);
  };
  std::int64_t nc = std::min<std::int64_t>(std::max(np, nq), static_cast<std::int64_t>(have / (2 * sizeof(double) * mcsf)));
  while (nc > 0 && need(nc) > have) nc = nc > 8 ? (nc * 9) / 10 : nc - 1;
  const std::int64_t nb = nc, tmax = nc > 0 ? static_cast<std::int64_t>(need(nc) / sizeof(double)) - 2 * nc * mcsf : 0;
  std::size_t plan_b = 0;
  for (const auto &kv : plans) plan_b += kv.second->bytes;
  if (debug)
    std::fprintf(stderr, "SGUGA GPU: sym %lld %lld np %lld mcsf %lld tmp %lld have %zu MiB: nc %lld nb %lld plans %zu MiB\n",
                 static_cast<long long>(sym_d), static_cast<long long>(sym_s), static_cast<long long>(np),
                 static_cast<long long>(mcsf), static_cast<long long>(tmax), have >> 20, static_cast<long long>(nc),
                 static_cast<long long>(nb), plan_b >> 20);
  if (nc < 1) {
    warn("not enough device memory for D and W");
    return 0;
  }
  b_tmp.release();
  if (b_D.n > nc * mcsf * sizeof(double)) b_D.release();
  if (b_W.n > nb * mcsf * sizeof(double)) b_W.release();
  if (!b_D.reserve(nc * mcsf * sizeof(double)) || !b_W.reserve(nb * mcsf * sizeof(double))) {
    warn("not enough device memory for D and W");
    return 0;
  }
  double *D = static_cast<double *>(b_D.p), *W = static_cast<double *>(b_W.p);
  const double *Gd = static_cast<const double *>(b_G.p), *h1d = static_cast<const double *>(b_h1.p);
  double *sig = static_cast<double *>(b_sig.p);
  const double *psi = static_cast<const double *>(b_psi.p);
  const double one = 1.0, zero = 0.0;

  for (std::int64_t q0 = 0; q0 < nq; q0 += nb) {
    const std::int64_t nqc = std::min(nb, nq - q0);
    for (std::int64_t p0 = 0; p0 < np; p0 += nc) {
      const std::int64_t npc = std::min(nc, np - p0);
      const bool have_d = (nc >= np) && (q0 > 0);
      if (!have_d) {
        if (cudaMemsetAsync(D, 0, npc * mcsf * sizeof(double), dev.stream) != cudaSuccess) return 0;
        if (!run_plan(pd, static_cast<int>(p0), static_cast<int>(p0 + npc), psi, 0, D, mcsf, static_cast<int>(p0))) return 0;
        if (do1e && q0 == 0) {
          if (cublasDgemv(dev.blas, CUBLAS_OP_N, static_cast<int>(mcsf), static_cast<int>(npc), &one, D,
                          static_cast<int>(mcsf), h1d + p0, 1, &one, sig, 1) != CUBLAS_STATUS_SUCCESS)
            return 0;
        }
      }
      const double beta = p0 == 0 ? zero : one;
      if (cublasDgemm(dev.blas, CUBLAS_OP_N, CUBLAS_OP_T, static_cast<int>(mcsf), static_cast<int>(nqc), static_cast<int>(npc),
                      &one, D, static_cast<int>(mcsf), Gd + q0 + p0 * nq, static_cast<int>(nq), &beta, W,
                      static_cast<int>(mcsf)) != CUBLAS_STATUS_SUCCESS)
        return 0;
    }
    if (!run_plan(ps, static_cast<int>(q0), static_cast<int>(q0 + nqc), W, mcsf, sig, 0, static_cast<int>(q0))) return 0;
  }
  return cudaStreamSynchronize(dev.stream) == cudaSuccess ? 1 : 0;
}

/* End H|Psi>: Sigma to the host if ok (and the previous steps succeeded). */
std::int64_t sguga_cuda_hpsi_end(double *sigma, std::int64_t ok) {
  if (!session) return 0;
  session = false;
  std::int64_t ret = 0;
  if (ok && cudaMemcpyAsync(sigma, b_sig.p, n_sig * sizeof(double), cudaMemcpyDeviceToHost, dev.stream) == cudaSuccess &&
      cudaStreamSynchronize(dev.stream) == cudaSuccess)
    ret = 1;
  /* hold no large device memory between the calls: other GPU code (cuBLAS, Lucia) may need it */
  cudaStreamSynchronize(dev.stream);
  b_D.release();
  b_W.release();
  b_tmp.release();
  return ret;
}

/* Densities of Psi (session vector): C(:,i) = the items i < nbuild of the plan (id, sym, 2) applied to Psi
 * (mcsf rows), then (if want_s; nbuild = 2n, C = [A B]) want_s = 1: the parts of S = C^T C the caller
 * completes from the commutators (SG_GPU_Gram; CAS only): the upper triangles of A^T A in S(0:n-1,0:n-1)
 * and of A^T B in S(0:n-1,n:2n-1); want_s = 2: the upper triangle of all of S (RAS: the vectors E_ij|Psi>
 * are restricted to the space, the commutators do not hold for them). By blocks: some elements below the
 * diagonals too, the rest of S is not set. And d = C(:,1:nd)^T Psi (if nd > 0, only for C in the space of
 * Psi). */
std::int64_t sguga_cuda_gram(std::int64_t id, std::int64_t sym, std::int64_t mcsf, std::int64_t nbuild, std::int64_t want_s,
                             double *S, std::int64_t nd, double *d) {
  if (!session || nbuild <= 0 || mcsf <= 0 || nd > nbuild || (want_s && nbuild % 2 != 0)) return 0;
  auto it = plans.find(std::make_tuple(id, sym, std::int64_t(2)));
  if (it == plans.end()) return 0;
  const Plan *p = it->second;
  if (p->nitems < nbuild) return 0;
  if (nd > 0 && mcsf != n_psi) return 0;
  const std::size_t need =
      (static_cast<std::size_t>(nbuild) * mcsf + static_cast<std::size_t>(tmp_need(p, 0, static_cast<int>(nbuild), true))) *
      sizeof(double);
  if (debug)
    std::fprintf(stderr, "SGUGA GPU gram: sym %lld nbuild %lld mcsf %lld need %zu MiB have %zu MiB\n", static_cast<long long>(sym),
                 static_cast<long long>(nbuild), static_cast<long long>(mcsf), need >> 20, mem_for_work() >> 20);
  if (need > mem_for_work()) {
    warn("not enough device memory for the density intermediates");
    return 0;
  }
  /* C (nbuild columns) in b_D; run_plan takes the crossing temporaries in b_tmp */
  const std::size_t c_bytes = static_cast<std::size_t>(nbuild) * mcsf * sizeof(double);
  b_W.release();
  b_tmp.release();
  if (b_D.n > c_bytes) b_D.release();
  if (!b_D.reserve(c_bytes)) {
    warn("the density intermediates could not be allocated");
    return 0;
  }
  double *C = static_cast<double *>(b_D.p);
  const double *psi = static_cast<const double *>(b_psi.p);
  const double one = 1.0, zero = 0.0;
  if (cudaMemsetAsync(C, 0, c_bytes, dev.stream) != cudaSuccess) return 0;
  const auto t0 = std::chrono::steady_clock::now();
  if (!run_plan(p, 0, static_cast<int>(nbuild), psi, 0, C, mcsf, 0)) {
    warn("the density intermediates could not be built");
    return 0;
  }
  if (debug) cudaStreamSynchronize(dev.stream);
  const auto t1 = std::chrono::steady_clock::now();
  if (want_s) {
    if (!b_G.reserve(static_cast<std::size_t>(nbuild) * nbuild * sizeof(double))) return 0;
    double *Sd = static_cast<double *>(b_G.p);
    /* the upper triangles of A^T A and A^T B by DGEMMs on blocks of 64 columns (half the flops of C^T C;
     * cuBLAS's DSYRK is slow for C this tall, H14 210 x 2.8M: 3.0 s, the blocks 1.1 s; bench/gram_bench.cu) */
    const std::int64_t nb = 64, n = want_s == 2 ? nbuild : nbuild / 2;
    for (std::int64_t ob = 0; ob <= nbuild - n; ob += n)
      for (std::int64_t j = 0; j < n; j += nb)
        for (std::int64_t i = 0; i <= j; i += nb) {
          const int mi = static_cast<int>(std::min(nb, n - i)), mj = static_cast<int>(std::min(nb, n - j));
          if (cublasDgemm(dev.blas, CUBLAS_OP_T, CUBLAS_OP_N, mi, mj, static_cast<int>(mcsf), &one, C + i * mcsf,
                          static_cast<int>(mcsf), C + (ob + j) * mcsf, static_cast<int>(mcsf), &zero,
                          Sd + i + (ob + j) * nbuild, static_cast<int>(nbuild)) != CUBLAS_STATUS_SUCCESS)
            return 0;
        }
    if (cudaMemcpyAsync(S, Sd, static_cast<std::size_t>(nbuild) * nbuild * sizeof(double), cudaMemcpyDeviceToHost,
                        dev.stream) != cudaSuccess)
      return 0;
  }
  if (nd > 0) {
    if (!b_h1.reserve(nd * sizeof(double))) return 0;
    double *dd = static_cast<double *>(b_h1.p);
    if (cublasDgemv(dev.blas, CUBLAS_OP_T, static_cast<int>(mcsf), static_cast<int>(nd), &one, C, static_cast<int>(mcsf), psi, 1,
                    &zero, dd, 1) != CUBLAS_STATUS_SUCCESS)
      return 0;
    if (cudaMemcpyAsync(d, dd, nd * sizeof(double), cudaMemcpyDeviceToHost, dev.stream) != cudaSuccess) return 0;
  }
  const bool ok = cudaStreamSynchronize(dev.stream) == cudaSuccess;
  if (debug)
    std::fprintf(stderr, "SGUGA GPU gram: build %.3f s, syrk/gemv %.3f s\n",
                 std::chrono::duration<double>(t1 - t0).count(),
                 std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count());
  return ok ? 1 : 0;
}

/* Start the transition densities of Bra and Ket (sg_trans_two_pdm): Ket as the session vector, Bra in the place
 * of Sigma; end with sguga_cuda_hpsi_end(.., 0). */
std::int64_t sguga_cuda_trans_begin(const double *bra, std::int64_t nbra, const double *ket, std::int64_t nket) {
  session = false;
  if (!init_device() || nbra <= 0 || nket <= 0) return 0;
  if (!b_psi.reserve(nket * sizeof(double)) || !b_sig.reserve(nbra * sizeof(double))) {
    warn("not enough device memory for the CI vectors");
    return 0;
  }
  if (cudaMemcpyAsync(b_psi.p, ket, nket * sizeof(double), cudaMemcpyHostToDevice, dev.stream) != cudaSuccess ||
      cudaMemcpyAsync(b_sig.p, bra, nbra * sizeof(double), cudaMemcpyHostToDevice, dev.stream) != cudaSuccess)
    return 0;
  n_psi = nket;
  n_sig = nbra;
  session = true;
  return 1;
}

/* One symmetry block of the transition 2-RDM: X(:,p) = item p of the plan (id, sym_x, 2) on Bra, Y(:,q) = item q
 * of the plan (id, sym_y, 2) on Ket (all items, mcsf rows each), M = X^T Y (nx x ny, column-major), and (if
 * do1, then mcsf = the length of Bra) r1 = Y^T Bra. Returns 0 if X and Y do not fit (nothing is chunked). */
std::int64_t sguga_cuda_trans_block(std::int64_t id, std::int64_t sym_x, std::int64_t sym_y, std::int64_t mcsf, std::int64_t nx,
                                    std::int64_t ny, double *M, std::int64_t do1, double *r1) {
  if (!session || mcsf <= 0 || nx <= 0 || ny <= 0) return 0;
  auto itx = plans.find(std::make_tuple(id, sym_x, std::int64_t(2)));
  auto ity = plans.find(std::make_tuple(id, sym_y, std::int64_t(2)));
  if (itx == plans.end() || ity == plans.end()) return 0;
  const Plan *px = itx->second, *py = ity->second;
  if (px->nitems != nx || py->nitems != ny || (do1 && mcsf != n_sig)) return 0;
  const std::int64_t tx = tmp_need(px, 0, static_cast<int>(nx), true), ty = tmp_need(py, 0, static_cast<int>(ny), true);
  const std::size_t need = (static_cast<std::size_t>(nx + ny) * mcsf + static_cast<std::size_t>(std::max(tx, ty))) * sizeof(double);
  if (need > mem_for_work()) {
    warn("not enough device memory for the transition density intermediates");
    return 0;
  }
  const std::size_t x_bytes = static_cast<std::size_t>(nx) * mcsf * sizeof(double),
                    y_bytes = static_cast<std::size_t>(ny) * mcsf * sizeof(double);
  b_tmp.release();
  if (b_D.n > x_bytes) b_D.release();
  if (b_W.n > y_bytes) b_W.release();
  if (!b_D.reserve(x_bytes) || !b_W.reserve(y_bytes) || !b_G.reserve(static_cast<std::size_t>(nx) * ny * sizeof(double)) ||
      !b_h1.reserve(ny * sizeof(double))) {
    warn("the transition density intermediates could not be allocated");
    return 0;
  }
  double *X = static_cast<double *>(b_D.p), *Y = static_cast<double *>(b_W.p), *Md = static_cast<double *>(b_G.p);
  const double *bra = static_cast<const double *>(b_sig.p), *ket = static_cast<const double *>(b_psi.p);
  const double one = 1.0, zero = 0.0;
  if (cudaMemsetAsync(X, 0, x_bytes, dev.stream) != cudaSuccess || cudaMemsetAsync(Y, 0, y_bytes, dev.stream) != cudaSuccess)
    return 0;
  if (!run_plan(px, 0, static_cast<int>(nx), bra, 0, X, mcsf, 0) || !run_plan(py, 0, static_cast<int>(ny), ket, 0, Y, mcsf, 0))
    return 0;
  if (cublasDgemm(dev.blas, CUBLAS_OP_T, CUBLAS_OP_N, static_cast<int>(nx), static_cast<int>(ny), static_cast<int>(mcsf), &one, X,
                  static_cast<int>(mcsf), Y, static_cast<int>(mcsf), &zero, Md, static_cast<int>(nx)) != CUBLAS_STATUS_SUCCESS)
    return 0;
  if (cudaMemcpyAsync(M, Md, static_cast<std::size_t>(nx) * ny * sizeof(double), cudaMemcpyDeviceToHost, dev.stream) != cudaSuccess)
    return 0;
  if (do1) {
    double *rd = static_cast<double *>(b_h1.p);
    if (cublasDgemv(dev.blas, CUBLAS_OP_T, static_cast<int>(mcsf), static_cast<int>(ny), &one, Y, static_cast<int>(mcsf), bra, 1,
                    &zero, rd, 1) != CUBLAS_STATUS_SUCCESS ||
        cudaMemcpyAsync(r1, rd, ny * sizeof(double), cudaMemcpyDeviceToHost, dev.stream) != cudaSuccess)
      return 0;
  }
  return cudaStreamSynchronize(dev.stream) == cudaSuccess ? 1 : 0;
}

/* ------------------------------------------------------------------------------------- work matrix */

/* The work entry points keep a matrix V of ncol columns of length ld on the device (independent of the
 * H|Psi> and density sessions) and apply plans, diagonal scalings and products to its columns; columns are
 * counted from 1, as in the caller. */

/* Allocate V (ld x ncol), set to zero. */
std::int64_t sguga_cuda_work_begin(std::int64_t ld, std::int64_t ncol) {
  v_ld = v_ncol = 0;
  if (!init_device() || ld <= 0 || ncol <= 0) return 0;
  const std::size_t bytes = static_cast<std::size_t>(ld) * ncol * sizeof(double);
  b_V.release();
  if (bytes > mem_for_work() || !b_V.reserve(bytes)) {
    warn("not enough device memory for the work vectors");
    return 0;
  }
  if (cudaMemsetAsync(b_V.p, 0, bytes, dev.stream) != cudaSuccess) return 0;
  v_ld = ld;
  v_ncol = ncol;
  return cudaStreamSynchronize(dev.stream) == cudaSuccess ? 1 : 0;
}

/* V(1:n,col) = x */
std::int64_t sguga_cuda_work_put(std::int64_t col, std::int64_t n, const double *x) {
  if (col < 1 || col > v_ncol || n < 0 || n > v_ld) return 0;
  double *V = static_cast<double *>(b_V.p);
  if (n > 0 && cudaMemcpyAsync(V + (col - 1) * v_ld, x, n * sizeof(double), cudaMemcpyHostToDevice, dev.stream) != cudaSuccess)
    return 0;
  return cudaStreamSynchronize(dev.stream) == cudaSuccess ? 1 : 0;
}

/* V(:,dst+k-k1) = item k of the plan (id, sym, phase) applied to V(:,src), k = k1..k2 (items counted from 1;
 * the columns are set to zero first). The source column must not be among the destination columns. */
std::int64_t sguga_cuda_work_epq(std::int64_t id, std::int64_t sym, std::int64_t phase, std::int64_t k1, std::int64_t k2,
                                 std::int64_t src, std::int64_t dst) {
  if (k2 < k1) return 1;
  /* MOLCAS_SGUGA_GPU_FAIL: this call fails as if the GPU could not do it */
  if (++work_epq_calls == work_fail_at) return 0;
  const std::int64_t n = k2 - k1 + 1;
  if (k1 < 1 || src < 1 || src > v_ncol || dst < 1 || dst + n - 1 > v_ncol || (src >= dst && src < dst + n)) return 0;
  auto it = plans.find(std::make_tuple(id, sym, phase));
  if (it == plans.end()) return 0;
  const Plan *p = it->second;
  if (k2 > p->nitems) return 0;
  double *V = static_cast<double *>(b_V.p);
  if (cudaMemsetAsync(V + (dst - 1) * v_ld, 0, static_cast<std::size_t>(n) * v_ld * sizeof(double), dev.stream) != cudaSuccess)
    return 0;
  /* run_plan takes its temporaries (b_tmp) itself and fails if they do not fit */
  if (!run_plan(p, static_cast<int>(k1 - 1), static_cast<int>(k2), V + (src - 1) * v_ld, 0, V + (dst - 1) * v_ld, v_ld,
                static_cast<int>(k1 - 1))) {
    warn("E_pq could not be applied to the work vectors");
    return 0;
  }
  return 1;
}

/* V(:,dst) += sum_{k=k1..k2} (item k of the plan (id, sym, phase) applied to V(:,src+k-k1)) (items counted from 1).
 * The destination column must not be among the source columns. */
std::int64_t sguga_cuda_work_epq_acc(std::int64_t id, std::int64_t sym, std::int64_t phase, std::int64_t k1, std::int64_t k2,
                                     std::int64_t src, std::int64_t dst) {
  if (k2 < k1) return 1;
  /* MOLCAS_SGUGA_GPU_FAIL */
  if (++work_epq_calls == work_fail_at) return 0;
  const std::int64_t n = k2 - k1 + 1;
  if (k1 < 1 || src < 1 || src + n - 1 > v_ncol || dst < 1 || dst > v_ncol || (dst >= src && dst < src + n)) return 0;
  auto it = plans.find(std::make_tuple(id, sym, phase));
  if (it == plans.end()) return 0;
  const Plan *p = it->second;
  if (k2 > p->nitems) return 0;
  double *V = static_cast<double *>(b_V.p);
  /* item k reads the column src+k-k1; all items write V(:,dst) (one output vector: the waves keep the blocks apart) */
  if (!run_plan(p, static_cast<int>(k1 - 1), static_cast<int>(k2), V + (src - 1) * v_ld, v_ld, V + (dst - 1) * v_ld, 0,
                static_cast<int>(k1 - 1))) {
    warn("E_pq could not be applied to the work vectors");
    return 0;
  }
  return 1;
}

/* V(1:n,c:c+nc-1) = beta V(1:n,c:c+nc-1) + V(1:n,a:a+k-1) op(M), op(M) = M (k x nc, transm = 0) or M^T (M nc x k,
 * transm = 1), M on the host with leading dimension ldm; k = 0: only the scaling by beta. The columns c.. must not
 * overlap the columns a.. */
std::int64_t sguga_cuda_work_gemm(std::int64_t n, std::int64_t a, std::int64_t k, std::int64_t transm, const double *M,
                                  std::int64_t ldm, std::int64_t nc, double beta, std::int64_t c) {
  if (nc <= 0 || n <= 0) return 1;
  /* MOLCAS_SGUGA_GPU_FAIL */
  if (++work_epq_calls == work_fail_at) return 0;
  if (n > v_ld || k < 0 || c < 1 || c + nc - 1 > v_ncol) return 0;
  if (k > 0 && (a < 1 || a + k - 1 > v_ncol || (c < a + k && a < c + nc))) return 0;
  const std::int64_t mr = transm ? nc : k, mc = transm ? k : nc; /* M as stored: mr x mc */
  if (k > 0 && ldm < mr) return 0;
  if (v_ld > INT_MAX || n > INT_MAX || k > INT_MAX || nc > INT_MAX) return 0;
  double *V = static_cast<double *>(b_V.p);
  if (k == 0) {
    if (beta == 0.0) {
      if (cudaMemset2DAsync(V + (c - 1) * v_ld, v_ld * sizeof(double), 0, n * sizeof(double), nc, dev.stream) != cudaSuccess)
        return 0;
    } else if (beta != 1.0) {
      for (std::int64_t j = 0; j < nc; ++j)
        if (cublasDscal(dev.blas, static_cast<int>(n), &beta, V + (c - 1 + j) * v_ld, 1) != CUBLAS_STATUS_SUCCESS) return 0;
    }
    return cudaStreamSynchronize(dev.stream) == cudaSuccess ? 1 : 0;
  }
  if (!b_M.reserve(static_cast<std::size_t>(mr) * mc * sizeof(double))) return 0;
  double *Md = static_cast<double *>(b_M.p);
  if (cudaMemcpy2DAsync(Md, mr * sizeof(double), M, ldm * sizeof(double), mr * sizeof(double), mc, cudaMemcpyHostToDevice,
                        dev.stream) != cudaSuccess)
    return 0;
  const double one = 1.0;
  if (cublasDgemm(dev.blas, CUBLAS_OP_N, transm ? CUBLAS_OP_T : CUBLAS_OP_N, static_cast<int>(n), static_cast<int>(nc),
                  static_cast<int>(k), &one, V + (a - 1) * v_ld, static_cast<int>(v_ld), Md, static_cast<int>(mr), &beta,
                  V + (c - 1) * v_ld, static_cast<int>(v_ld)) != CUBLAS_STATUS_SUCCESS)
    return 0;
  /* M (host) may change after the return: wait */
  return cudaStreamSynchronize(dev.stream) == cudaSuccess ? 1 : 0;
}

/* x = V(1:n,col) */
std::int64_t sguga_cuda_work_get(std::int64_t col, std::int64_t n, double *x) {
  if (col < 1 || col > v_ncol || n < 0 || n > v_ld) return 0;
  const double *V = static_cast<const double *>(b_V.p);
  if (n > 0 && cudaMemcpyAsync(x, V + (col - 1) * v_ld, n * sizeof(double), cudaMemcpyDeviceToHost, dev.stream) != cudaSuccess)
    return 0;
  return cudaStreamSynchronize(dev.stream) == cudaSuccess ? 1 : 0;
}

/* V(1:n,dst+j) = (V(1:n,diag) - shift(j+1)) V(1:n,src+j), j = 0..ncol-1 (src and dst the same or apart) */
std::int64_t sguga_cuda_work_dmul(std::int64_t diag, std::int64_t n, std::int64_t ncol, std::int64_t src, std::int64_t dst,
                                  const double *shift) {
  if (ncol <= 0 || n <= 0) return 1;
  if (n > v_ld || diag < 1 || diag > v_ncol || src < 1 || src + ncol - 1 > v_ncol || dst < 1 || dst + ncol - 1 > v_ncol)
    return 0;
  if ((src != dst && src < dst + ncol && dst < src + ncol) || (diag >= dst && diag < dst + ncol)) return 0;
  if (!b_Vs.reserve(ncol * sizeof(double))) return 0;
  if (cudaMemcpyAsync(b_Vs.p, shift, ncol * sizeof(double), cudaMemcpyHostToDevice, dev.stream) != cudaSuccess) return 0;
  double *V = static_cast<double *>(b_V.p);
  const dim3 grid(static_cast<unsigned>(std::min<std::int64_t>((n + 255) / 256, 1024)),
                  static_cast<unsigned>(std::min<std::int64_t>(ncol, 65535)));
  k_dmul<<<grid, 256, 0, dev.stream>>>(V + (diag - 1) * v_ld, V + (src - 1) * v_ld, V + (dst - 1) * v_ld,
                                       static_cast<const double *>(b_Vs.p), n, static_cast<int>(ncol), v_ld);
  return cudaStreamSynchronize(dev.stream) == cudaSuccess && cudaGetLastError() == cudaSuccess ? 1 : 0;
}

/* R(1:na,1:nb) = V(1:n,ia:ia+na-1)^T V(1:n,ib:ib+nb-1), R on the host with leading dimension ldr */
std::int64_t sguga_cuda_work_dot(std::int64_t n, std::int64_t ia, std::int64_t na, std::int64_t ib, std::int64_t nb,
                                 double *R, std::int64_t ldr) {
  if (na <= 0 || nb <= 0) return 1;
  if (n < 0 || n > v_ld || ia < 1 || ia + na - 1 > v_ncol || ib < 1 || ib + nb - 1 > v_ncol || ldr < na) return 0;
  /* cuBLAS takes int dimensions: larger vectors on the CPU */
  if (v_ld > INT_MAX || na > INT_MAX || nb > INT_MAX) return 0;
  if (!b_R.reserve(static_cast<std::size_t>(na) * nb * sizeof(double))) return 0;
  double *V = static_cast<double *>(b_V.p), *Rd = static_cast<double *>(b_R.p);
  const double one = 1.0, zero = 0.0;
  if (n == 0) {
    if (cudaMemsetAsync(Rd, 0, static_cast<std::size_t>(na) * nb * sizeof(double), dev.stream) != cudaSuccess) return 0;
  } else if (cublasDgemm(dev.blas, CUBLAS_OP_T, CUBLAS_OP_N, static_cast<int>(na), static_cast<int>(nb), static_cast<int>(n),
                         &one, V + (ia - 1) * v_ld, static_cast<int>(v_ld), V + (ib - 1) * v_ld, static_cast<int>(v_ld), &zero, Rd,
                         static_cast<int>(na)) != CUBLAS_STATUS_SUCCESS) {
    return 0;
  }
  if (cudaMemcpy2DAsync(R, ldr * sizeof(double), Rd, na * sizeof(double), na * sizeof(double), nb, cudaMemcpyDeviceToHost,
                        dev.stream) != cudaSuccess)
    return 0;
  return cudaStreamSynchronize(dev.stream) == cudaSuccess ? 1 : 0;
}

/* Free V and the temporaries. */
void sguga_cuda_work_end() {
  cudaStreamSynchronize(dev.stream);
  b_V.release();
  b_Vs.release();
  b_R.release();
  b_M.release();
  b_tmp.release();
  v_ld = v_ncol = 0;
}

/* Release the large device buffers (end of a CI). */
void sguga_cuda_free_buffers() {
  b_D.release();
  b_W.release();
  b_tmp.release();
}

} // extern "C"
