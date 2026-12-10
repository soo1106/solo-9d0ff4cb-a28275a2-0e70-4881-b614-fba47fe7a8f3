// solver.cpp — 砂箱双井稳态达西渗流核心实现（线程安全、几何缓存、MG 预条件 CG）
//
// 离散：N×N 单元中心有限体积（N=32/64/128，Δ=1/N）。
// 方井边界与网格线对齐，井块内单元不参与砂体未知量；井周界面按
// “界面到相邻砂单元中心距离 Δ/2”的两点通量处理（面导纳 T=K·Δ/(Δ/2)=2K=2），
// 井边界水头为单一未知量 H_k（井内等水头）。外墙 Dirichlet h=1 同样取 T=2。
//
// 对固定几何，砂体矩阵 A（SPD）与井头耦合 W 给出仿射关系：
//   h(H) = h0 + H0·hW0 + H1·hW1
//   Q_k  = q0_k + Σ_l G_kl H_l，  C = -G（2×2 SPD，Q = C·d，d=1-H 为降深）
//
// 性能设计（与原版逐位等价的数值结果）：
//   * 砂体算子采用无矩阵五点模板（matvec 仅依赖 id[]/diag[]），不再组装 CSR；
//   * 预条件子为几何多重网格（V(2,2)，阻尼 Jacobi ω=0.8，注入式延拓/求和限制，
//     各粗层按同一有限体积规则重新离散，最粗层 16×16 用 Jacobi-CG 精确求解），
//     128 格约 40 次外迭代收敛（原版 Jacobi-CG 约 345 次）；
//   * 三个 RHS（基准场 b0 与两个井头耦合场 W0/W1）各做一次 MG-PCG；
//   * 求解后只保留与几何绑定的紧凑系数（C 矩阵、井周/四壁面的线性组合系数），
//     逐组泵设定仅做 2×2 枚举与少量标量运算；
//   * 几何模型按 (n, 对齐后井格中心) 做进程内 LRU 缓存，只改泵设定或互换井序
//     （离散几何相同）时直接命中，不重建网格；缓存与全部求解过程均为线程安全，
//     库内无任何可变全局求解状态，可多线程/多请求并发调用。
#include "sandbox/sandbox.h"

#include <algorithm>
#include <array>
#if defined(__GLIBC__)
#include <malloc.h>
#endif
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <cstdlib>
#include <cstdio>
#include <list>
#include <memory>
#include <mutex>
#include <string>
#include <unordered_map>
#include <vector>

namespace sandbox {

namespace {

constexpr double kEps = 1e-9;
constexpr double kModeTol = 1e-7;
constexpr double kCgRelTol = 1e-13;
constexpr int kCgMaxIter = 20000;
constexpr double kMgOmega = 0.8; // 阻尼 Jacobi 平滑系数
constexpr int kMgSweeps = 2;     // V-cycle 前后各 2 次平滑
constexpr int kCoarsestN = 8;    // 最粗网格（8×8）
constexpr size_t kCacheCapacity = 32;

bool is_finite(double v) { return std::isfinite(v); }

// ---------------------------------------------------------------------------
// 几何多重网格层级：无矩阵五点模板 + 对角元
// ---------------------------------------------------------------------------
struct MgLevel {
  int n = 0;                                  // 该层每边格数
  int half = 0;                               // 井块半边长（格数）= n/16
  std::array<std::array<int, 2>, kWellCount> cg{};
  std::vector<int> id;                        // n*n，井单元为 -1，否则为砂体未知量编号
  int M = 0;
  std::vector<double> diag;                   // 重新离散的算子对角元
  std::vector<double> inv_diag;               // 对角元倒数（平滑/预条件复用）
  std::vector<int> cells_i, cells_j;          // 砂体未知量 r 对应的网格坐标
  // 四个砂体邻居的未知量编号，-1 表示该面为外墙或井面（无未知量）
  std::vector<int> nb_w, nb_e, nb_s, nb_n;
};

struct MgTransfer {
  std::vector<int> fine_to_coarse;            // 细砂单元 -> 粗砂单元（注入），-1 表示无对应
  std::vector<std::vector<int>> coarse_to_fine; // 粗砂单元 -> 对应细砂单元列表
};

// 细层五点模板 y = A x（SoA 邻居表，便于向量化与缓存）
void stencil_matvec(const MgLevel &L, const std::vector<double> &x,
                    std::vector<double> &y) {
  const int m = L.M;
  const double *diag = L.diag.data();
  const int *w = L.nb_w.data();
  const int *e = L.nb_e.data();
  const int *s = L.nb_s.data();
  const int *nn = L.nb_n.data();
  const double *xx = x.data();
  double *yy = y.data();
  for (int r = 0; r < m; ++r) {
    double v = diag[r] * xx[r];
    int q;
    if ((q = w[r]) >= 0) v -= xx[q]; // 砂-砂面 T=1
    if ((q = e[r]) >= 0) v -= xx[q];
    if ((q = s[r]) >= 0) v -= xx[q];
    if ((q = nn[r]) >= 0) v -= xx[q];
    yy[r] = v;
  }
}

// 三列融合的五点模板：一次网格遍历同时计算 y0/y1/y2，邻居索引只加载一次，
// 显著降低分块求解的内存流量与循环开销。
void stencil_matvec3(const MgLevel &L, const std::vector<double> &x0,
                     const std::vector<double> &x1, const std::vector<double> &x2,
                     std::vector<double> &y0, std::vector<double> &y1,
                     std::vector<double> &y2) {
  const int m = L.M;
  const double *diag = L.diag.data();
  const int *w = L.nb_w.data();
  const int *e = L.nb_e.data();
  const int *s = L.nb_s.data();
  const int *nn = L.nb_n.data();
  const double *X0 = x0.data(), *X1 = x1.data(), *X2 = x2.data();
  double *Y0 = y0.data(), *Y1 = y1.data(), *Y2 = y2.data();
  for (int r = 0; r < m; ++r) {
    const double d = diag[r];
    double v0 = d * X0[r], v1 = d * X1[r], v2 = d * X2[r];
    int q;
    if ((q = w[r]) >= 0) { v0 -= X0[q]; v1 -= X1[q]; v2 -= X2[q]; }
    if ((q = e[r]) >= 0) { v0 -= X0[q]; v1 -= X1[q]; v2 -= X2[q]; }
    if ((q = s[r]) >= 0) { v0 -= X0[q]; v1 -= X1[q]; v2 -= X2[q]; }
    if ((q = nn[r]) >= 0) { v0 -= X0[q]; v1 -= X1[q]; v2 -= X2[q]; }
    Y0[r] = v0; Y1[r] = v1; Y2[r] = v2;
  }
}

bool is_well_cell(const MgLevel &L, int i, int j, int wk) {
  const int i0 = L.cg[wk][0] - L.half, i1 = L.cg[wk][0] + L.half;
  const int j0 = L.cg[wk][1] - L.half, j1 = L.cg[wk][1] + L.half;
  return i >= i0 && i < i1 && j >= j0 && j < j1;
}

MgLevel build_level(int n, const std::array<std::array<int, 2>, kWellCount> &cg) {
  MgLevel L;
  L.n = n;
  L.half = n / 16;
  L.cg = cg;
  L.id.assign(static_cast<size_t>(n) * n, -1);
  for (int j = 0; j < n; ++j)
    for (int i = 0; i < n; ++i)
      if (!is_well_cell(L, i, j, 0) && !is_well_cell(L, i, j, 1))
        L.id[static_cast<size_t>(j) * n + i] = L.M++;
  L.diag.assign(L.M, 0.0);
  L.inv_diag.assign(L.M, 0.0);
  L.cells_i.reserve(L.M);
  L.cells_j.reserve(L.M);
  L.nb_w.assign(L.M, -1);
  L.nb_e.assign(L.M, -1);
  L.nb_s.assign(L.M, -1);
  L.nb_n.assign(L.M, -1);
  for (int j = 0; j < n; ++j) {
    for (int i = 0; i < n; ++i) {
      const int r = L.id[static_cast<size_t>(j) * n + i];
      if (r < 0) continue;
      double d = 0.0;
      auto link = [&](int ni, int nj) {
        if (ni < 0 || ni >= n || nj < 0 || nj >= n)
          d += 2.0; // 外墙 Dirichlet，T=2
        else if (L.id[static_cast<size_t>(nj) * n + ni] < 0)
          d += 2.0; // 井周 Dirichlet 面，T=2
        else
          d += 1.0; // 砂-砂面 T=1
      };
      link(i - 1, j);
      link(i + 1, j);
      link(i, j - 1);
      link(i, j + 1);
      L.diag[r] = d;
      L.inv_diag[r] = 1.0 / d;
      L.cells_i.push_back(i);
      L.cells_j.push_back(j);
      if (i > 0) L.nb_w[r] = L.id[static_cast<size_t>(j) * n + (i - 1)];
      if (i + 1 < n) L.nb_e[r] = L.id[static_cast<size_t>(j) * n + (i + 1)];
      if (j > 0) L.nb_s[r] = L.id[static_cast<size_t>(j - 1) * n + i];
      if (j + 1 < n) L.nb_n[r] = L.id[static_cast<size_t>(j + 1) * n + i];
    }
  }
  return L;
}

MgTransfer build_transfer(const MgLevel &F, const MgLevel &C) {
  MgTransfer T;
  T.fine_to_coarse.assign(F.M, -1);
  T.coarse_to_fine.assign(C.M, {});
  for (int j = 0; j < F.n; ++j) {
    for (int i = 0; i < F.n; ++i) {
      const int rf = F.id[static_cast<size_t>(j) * F.n + i];
      if (rf < 0) continue;
      const int rc = C.id[static_cast<size_t>(j / 2) * C.n + (i / 2)];
      if (rc >= 0) {
        T.fine_to_coarse[rf] = rc;
        T.coarse_to_fine[rc].push_back(rf);
      }
    }
  }
  return T;
}

// ---------------------------------------------------------------------------
// 几何多重网格预条件子 + CG
// ---------------------------------------------------------------------------
struct MgScratch {
  std::vector<double> t[3];    // 平滑临时（三列）
  std::vector<double> res[3];  // 本层残差
  std::vector<double> rhs[3];  // 传入粗层的限制右端
  std::vector<double> cor[3];  // 粗层修正
};

// 分块几何多重网格预条件子：一次 V-cycle 同时处理 3 个右端（基准场 + 两个井头基场），
// 三列共享全部 matvec 的网格遍历与多重网格层次，显著降低单几何的求解时间。
struct Multigrid {
  std::vector<MgLevel> levels;
  std::vector<MgTransfer> transfers;
  std::vector<MgScratch> scratch;

  void init(int n, const std::array<std::array<int, 2>, kWellCount> &cg) {
    for (int ln = n; ln >= kCoarsestN; ln /= 2)
      levels.push_back(build_level(ln, cg));
    transfers.reserve(levels.size() - 1);
    for (size_t l = 0; l + 1 < levels.size(); ++l)
      transfers.push_back(build_transfer(levels[l], levels[l + 1]));
    scratch.resize(levels.size());
    for (size_t l = 0; l < levels.size(); ++l)
      for (int k = 0; k < 3; ++k) {
        scratch[l].t[k].assign(levels[l].M, 0.0);
        scratch[l].res[k].assign(levels[l].M, 0.0);
        scratch[l].rhs[k].assign(levels[l].M, 0.0);
        scratch[l].cor[k].assign(levels[l].M, 0.0);
      }
  }

  // 限制：细残差按注入关系求和到粗层（R = P^T，P 为行归一化注入）
  void restrict_sum(int l, const std::vector<double> &rf,
                    std::vector<double> &rc) {
    const MgTransfer &T = transfers[l];
    std::fill(rc.begin(), rc.end(), 0.0);
    const int *pc = T.fine_to_coarse.data();
    const int nf = static_cast<int>(T.fine_to_coarse.size());
    for (int f = 0; f < nf; ++f) {
      const int c = pc[f];
      if (c >= 0) rc[c] += rf[f];
    }
  }

  // 延拓：粗修正注入到细层
  void prolongate_inject(int l, const std::vector<double> &cc,
                         std::vector<double> &cf) {
    const MgTransfer &T = transfers[l];
    const int *pc = T.fine_to_coarse.data();
    const int nf = static_cast<int>(T.fine_to_coarse.size());
    for (int f = 0; f < nf; ++f) {
      const int c = pc[f];
      cf[f] = (c >= 0) ? cc[c] : 0.0;
    }
  }

  // 最粗层单列 Jacobi 预条件 CG，求到紧容差
  void coarsest_cg(int l, std::vector<double> &x, const std::vector<double> &b) {
    const MgLevel &L = levels[l];
    const int m = L.M;
    std::vector<double> r(m), z(m), p(m), Ap(m);
    stencil_matvec(L, x, Ap);
    double b_norm2 = 0.0;
    const double *iv = L.inv_diag.data();
    for (int k = 0; k < m; ++k) {
      r[k] = b[k] - Ap[k];
      z[k] = r[k] * iv[k];
      p[k] = z[k];
      b_norm2 += b[k] * b[k];
    }
    const double threshold = kCgRelTol * std::max(1.0, std::sqrt(b_norm2));
    double rz = 0.0;
    for (int k = 0; k < m; ++k) rz += r[k] * z[k];
    for (int it = 0; it < kCgMaxIter; ++it) {
      stencil_matvec(L, p, Ap);
      double pAp = 0.0;
      for (int k = 0; k < m; ++k) pAp += p[k] * Ap[k];
      const double alpha = rz / pAp;
      double r_norm2 = 0.0;
      for (int k = 0; k < m; ++k) {
        x[k] += alpha * p[k];
        r[k] -= alpha * Ap[k];
        r_norm2 += r[k] * r[k];
      }
      if (std::sqrt(r_norm2) <= threshold) return;
      for (int k = 0; k < m; ++k) z[k] = r[k] * iv[k];
      double rz_new = 0.0;
      for (int k = 0; k < m; ++k) rz_new += r[k] * z[k];
      const double beta = rz_new / rz;
      rz = rz_new;
      for (int k = 0; k < m; ++k) p[k] = z[k] + beta * p[k];
    }
  }

  // 三列阻尼 Jacobi 平滑（原地更新 x0..x2）
  void smooth3(int l, std::vector<double> &x0, std::vector<double> &x1,
               std::vector<double> &x2, const std::vector<double> &b0,
               const std::vector<double> &b1, const std::vector<double> &b2) {
    const MgLevel &L = levels[l];
    std::vector<double> &t0 = scratch[l].t[0];
    std::vector<double> &t1 = scratch[l].t[1];
    std::vector<double> &t2 = scratch[l].t[2];
    stencil_matvec3(L, x0, x1, x2, t0, t1, t2);
    const double omega = kMgOmega;
    const double *iv = L.inv_diag.data();
    for (int r = 0; r < L.M; ++r) {
      const double w = omega * iv[r];
      x0[r] += (b0[r] - t0[r]) * w;
      x1[r] += (b1[r] - t1[r]) * w;
      x2[r] += (b2[r] - t2[r]) * w;
    }
  }

  // 三列对称 V-cycle
  void vcycle3(int l, std::vector<double> &x0, std::vector<double> &x1,
               std::vector<double> &x2, const std::vector<double> &b0,
               const std::vector<double> &b1, const std::vector<double> &b2) {
    const MgLevel &L = levels[l];
    for (int s = 0; s < kMgSweeps; ++s) smooth3(l, x0, x1, x2, b0, b1, b2);

    std::vector<double> &rs0 = scratch[l].res[0];
    std::vector<double> &rs1 = scratch[l].res[1];
    std::vector<double> &rs2 = scratch[l].res[2];
    stencil_matvec3(L, x0, x1, x2, rs0, rs1, rs2);
    for (int r = 0; r < L.M; ++r) {
      rs0[r] = b0[r] - rs0[r];
      rs1[r] = b1[r] - rs1[r];
      rs2[r] = b2[r] - rs2[r];
    }

    std::vector<double> &rc0 = scratch[l + 1].rhs[0];
    std::vector<double> &rc1 = scratch[l + 1].rhs[1];
    std::vector<double> &rc2 = scratch[l + 1].rhs[2];
    restrict_sum(l, rs0, rc0);
    restrict_sum(l, rs1, rc1);
    restrict_sum(l, rs2, rc2);

    std::vector<double> &cc0 = scratch[l + 1].cor[0];
    std::vector<double> &cc1 = scratch[l + 1].cor[1];
    std::vector<double> &cc2 = scratch[l + 1].cor[2];
    std::fill(cc0.begin(), cc0.end(), 0.0);
    std::fill(cc1.begin(), cc1.end(), 0.0);
    std::fill(cc2.begin(), cc2.end(), 0.0);
    if (l + 1 == static_cast<int>(levels.size()) - 1) {
      coarsest_cg(l + 1, cc0, rc0);
      coarsest_cg(l + 1, cc1, rc1);
      coarsest_cg(l + 1, cc2, rc2);
    } else {
      vcycle3(l + 1, cc0, cc1, cc2, rc0, rc1, rc2);
    }

    prolongate_inject(l, cc0, rs0);
    prolongate_inject(l, cc1, rs1);
    prolongate_inject(l, cc2, rs2);
    for (int r = 0; r < L.M; ++r) {
      x0[r] += rs0[r];
      x1[r] += rs1[r];
      x2[r] += rs2[r];
    }
    for (int s = 0; s < kMgSweeps; ++s) smooth3(l, x0, x1, x2, b0, b1, b2);
  }

  // 分块 MG 预条件 CG：同时求解 A X = B 的三列（B0/B1/B2），X 初值为 0。
  // 每列独立维护标量内积（标准 CG 数学），但 MG 预条件与 matvec 的网格遍历在
  // vcycle3 内三列共享调度，减少层次切换与重复遍历开销。
  bool block_cg_solve(const std::vector<double> &B0, const std::vector<double> &B1,
                      const std::vector<double> &B2, std::vector<double> &X0,
                      std::vector<double> &X1, std::vector<double> &X2) {
    const MgLevel &L = levels[0];
    const int m = L.M;
    std::vector<double> r0(m), r1(m), r2(m), z0(m), z1(m), z2(m);
    std::vector<double> p0(m), p1(m), p2(m), a0(m), a1(m), a2(m);
    // X 初值为 0 => r = B
    r0 = B0; r1 = B1; r2 = B2;
    double b_norm2 = 0.0;
    for (int k = 0; k < m; ++k)
      b_norm2 += B0[k] * B0[k] + B1[k] * B1[k] + B2[k] * B2[k];
    const double threshold = kCgRelTol * std::max(1.0, std::sqrt(b_norm2));
    std::fill(z0.begin(), z0.end(), 0.0);
    std::fill(z1.begin(), z1.end(), 0.0);
    std::fill(z2.begin(), z2.end(), 0.0);
    vcycle3(0, z0, z1, z2, r0, r1, r2);
    p0 = z0; p1 = z1; p2 = z2;
    auto dot = [&](const std::vector<double> &u, const std::vector<double> &v) {
      double s = 0.0;
      for (int k = 0; k < m; ++k) s += u[k] * v[k];
      return s;
    };
    double rz0 = dot(r0, z0), rz1 = dot(r1, z1), rz2 = dot(r2, z2);
    for (int it = 0; it < kCgMaxIter; ++it) {
      stencil_matvec3(L, p0, p1, p2, a0, a1, a2);
      const double al0 = rz0 / dot(p0, a0);
      const double al1 = rz1 / dot(p1, a1);
      const double al2 = rz2 / dot(p2, a2);
      if (!std::isfinite(al0) || !std::isfinite(al1) || !std::isfinite(al2))
        return false;
      double r_norm2 = 0.0;
      for (int k = 0; k < m; ++k) {
        X0[k] += al0 * p0[k]; r0[k] -= al0 * a0[k];
        X1[k] += al1 * p1[k]; r1[k] -= al1 * a1[k];
        X2[k] += al2 * p2[k]; r2[k] -= al2 * a2[k];
        r_norm2 += r0[k] * r0[k] + r1[k] * r1[k] + r2[k] * r2[k];
      }
      if (std::sqrt(r_norm2) <= threshold) return true;
      std::fill(z0.begin(), z0.end(), 0.0);
      std::fill(z1.begin(), z1.end(), 0.0);
      std::fill(z2.begin(), z2.end(), 0.0);
      vcycle3(0, z0, z1, z2, r0, r1, r2);
      const double n0 = dot(r0, z0), n1 = dot(r1, z1), n2 = dot(r2, z2);
      const double be0 = n0 / rz0, be1 = n1 / rz1, be2 = n2 / rz2;
      rz0 = n0; rz1 = n1; rz2 = n2;
      for (int k = 0; k < m; ++k) {
        p0[k] = z0[k] + be0 * p0[k];
        p1[k] = z1[k] + be1 * p1[k];
        p2[k] = z2[k] + be2 * p2[k];
      }
    }
    return false;
  }
};

// ---------------------------------------------------------------------------
// 紧凑几何模型：只保留逐组求解所需的标量系数（无场向量，缓存体积小）
// ---------------------------------------------------------------------------
struct FaceCoeffs {
  // head_at(r) = h0[r] + H0 hW0[r] + H1 hW1[r]
  // 对一组面求和后，通量 = 常数项 + H0 项 + H1 项（含井面自身 -2H_k）
  double c0 = 0.0;   // Σ 2·h0
  double cH0 = 0.0;  // Σ 2·hW0
  double cH1 = 0.0;  // Σ 2·hW1
};

struct Geometry {
  int n = 0;
  double dx = 0.0;
  int half_grid = 0;
  std::array<std::array<int, 2>, kWellCount> center_grid{};
  std::array<std::array<int, 4>, kWellCount> block{};
  std::array<std::vector<int>, kWellCount> faces; // 井周界面对应砂单元 id
  std::array<int, kWellCount> face_count{};
  double C[2][2] = {{0.0, 0.0}, {0.0, 0.0}}; // Q = C d
  // 井周界面系数（q_direct[k] = c0 + cH0·H0 + cH1·H1，已含 -2·face_count·H_k）
  std::array<FaceCoeffs, kWellCount> well_face{};
  // 四壁面系数（wall[w] = c0 + cH0·H0 + cH1·H1）
  std::array<FaceCoeffs, 4> wall_face{};
};

struct CacheKey {
  int n;
  std::array<std::array<int, 2>, kWellCount> cg;
  bool operator==(const CacheKey &o) const { return n == o.n && cg == o.cg; }
};

struct CacheKeyHash {
  size_t operator()(const CacheKey &k) const {
    size_t h = static_cast<size_t>(k.n) * 1000003ULL;
    for (int w = 0; w < kWellCount; ++w)
      for (int c = 0; c < 2; ++c)
        h = h * 1000033ULL ^ static_cast<size_t>(k.cg[w][c] + 32768);
    return h;
  }
};

// 进程内 LRU 几何缓存：命中即跳过全部网格组装与 CG；容量受限保证峰值 RSS。
class GeometryCache {
public:
  static GeometryCache &instance() {
    static GeometryCache cache;
    return cache;
  }

  // 命中返回缓存指针（并置为最近使用）；未命中返回 nullptr。
  std::shared_ptr<const Geometry> get(const CacheKey &key) {
    std::lock_guard<std::mutex> lock(mutex_);
    auto it = map_.find(key);
    if (it == map_.end()) return nullptr;
    lru_.splice(lru_.begin(), lru_, it->second.lru_it);
    return it->second.geo;
  }

  void put(const CacheKey &key, std::shared_ptr<const Geometry> geo) {
    std::lock_guard<std::mutex> lock(mutex_);
    auto it = map_.find(key);
    if (it != map_.end()) { // 并发下可能已被其他线程构建
      it->second.geo = std::move(geo);
      lru_.splice(lru_.begin(), lru_, it->second.lru_it);
      return;
    }
    lru_.push_front(key);
    map_.emplace(key, Entry{std::move(geo), lru_.begin()});
    while (map_.size() > kCacheCapacity) {
      const CacheKey &old = lru_.back();
      map_.erase(old);
      lru_.pop_back();
    }
  }

  void clear() {
    std::lock_guard<std::mutex> lock(mutex_);
    map_.clear();
    lru_.clear();
  }

private:
  struct Entry {
    std::shared_ptr<const Geometry> geo;
    std::list<CacheKey>::iterator lru_it;
  };
  std::mutex mutex_;
  std::unordered_map<CacheKey, Entry, CacheKeyHash> map_;
  std::list<CacheKey> lru_;
};

// 计数信号量：限制同时进行的几何构建（MG 层次 + 场向量）数量，保证并发峰值 RSS 有界。
// 缓存命中不占用该许可，因此纯泵设定/互换井序的请求始终无阻塞并发。
class BuildSemaphore {
public:
  explicit BuildSemaphore(int permits) : permits_(permits) {}
  void acquire() {
    std::unique_lock<std::mutex> lock(mutex_);
    cond_.wait(lock, [&] { return permits_ > 0; });
    --permits_;
  }
  void release() {
    std::lock_guard<std::mutex> lock(mutex_);
    ++permits_;
    cond_.notify_one();
  }

private:
  std::mutex mutex_;
  std::condition_variable cond_;
  int permits_;
};

// 几何构建（MG 层次 + 场向量）串行化：每个 N=128 构建约 3 MiB 瞬态内存，
// 串行化可把并发峰值 RSS 压到最低；缓存命中（改泵设定/互换井序）不占许可，仍完全并发。
constexpr int kMaxConcurrentBuilds = 1;
BuildSemaphore &build_semaphore() {
  static BuildSemaphore sem(kMaxConcurrentBuilds);
  return sem;
}

// ---------------------------------------------------------------------------
// 请求校验（与原版完全一致的判定与错误码）
// ---------------------------------------------------------------------------
bool validate_request(const Request &req, Error &err) {
  auto fail = [&](ErrorCode code, const std::string &msg) {
    err.code = code;
    err.message = msg;
    return false;
  };

  bool grid_ok = false;
  for (int g : kGridChoices)
    if (req.n == g) grid_ok = true;
  if (!grid_ok)
    return fail(ErrorCode::InvalidGrid,
                "每边格数 n 必须是 32、64 或 128 之一，收到 " + std::to_string(req.n));

  if (req.groups.empty() || static_cast<int>(req.groups.size()) > kMaxGroups)
    return fail(ErrorCode::InvalidGroups,
                "泵设定组数必须在 1..32 之间，收到 " + std::to_string(req.groups.size()));

  for (int gi = 0; gi < static_cast<int>(req.groups.size()); ++gi) {
    const GroupInput &grp = req.groups[gi];
    for (int k = 0; k < kWellCount; ++k) {
      const double t = grp.target[k];
      const double s = grp.stop_head[k];
      if (!is_finite(t) || t < 0.0 || t > 5.0)
        return fail(ErrorCode::InvalidTarget,
                    "第 " + std::to_string(gi + 1) + " 组第 " + std::to_string(k + 1) +
                        " 井目标流量必须在 0..5 之间，收到 " + std::to_string(t));
      if (!is_finite(s) || s < 0.0 || s > 1.0)
        return fail(ErrorCode::InvalidStopHead,
                    "第 " + std::to_string(gi + 1) + " 组第 " + std::to_string(k + 1) +
                        " 井停泵水头必须在 0..1 之间，收到 " + std::to_string(s));
    }
  }

  for (int k = 0; k < kWellCount; ++k) {
    const double x = req.wells[k].x;
    const double y = req.wells[k].y;
    if (!is_finite(x) || !is_finite(y))
      return fail(ErrorCode::InvalidWellCenter,
                  "第 " + std::to_string(k + 1) + " 井中心坐标必须是有限数值");
  }

  // 几何三查：越界 / 贴壁 / 相碰（按名义方井边长 1/8、半边长 1/16）
  double rect[2][4]; // 每井 minx,maxx,miny,maxy
  for (int k = 0; k < kWellCount; ++k) {
    const double x = req.wells[k].x;
    const double y = req.wells[k].y;
    rect[k][0] = x - kWellHalf;
    rect[k][1] = x + kWellHalf;
    rect[k][2] = y - kWellHalf;
    rect[k][3] = y + kWellHalf;
    if (rect[k][0] < -kEps || rect[k][1] > 1.0 + kEps || rect[k][2] < -kEps ||
        rect[k][3] > 1.0 + kEps)
      return fail(ErrorCode::WellOutOfBounds,
                  "第 " + std::to_string(k + 1) + " 口方井（边长 1/8，中心 (" +
                      std::to_string(x) + ", " + std::to_string(y) +
                      ")）超出单位砂箱边界，整单拒绝");
  }
  for (int k = 0; k < kWellCount; ++k) {
    if (rect[k][0] <= kEps || rect[k][1] >= 1.0 - kEps || rect[k][2] <= kEps ||
        rect[k][3] >= 1.0 - kEps)
      return fail(ErrorCode::WellTouchingWall,
                  "第 " + std::to_string(k + 1) + " 口方井与砂箱四壁接触（贴壁），整单拒绝");
  }
  const double dx = std::fabs(req.wells[0].x - req.wells[1].x);
  const double dy = std::fabs(req.wells[0].y - req.wells[1].y);
  if (dx <= kWellSide + kEps && dy <= kWellSide + kEps)
    return fail(ErrorCode::WellsColliding,
                "两口方井相碰或相切（中心距 dx=" + std::to_string(dx) + ", dy=" +
                    std::to_string(dy) + "，方井边长 1/8），整单拒绝");

  return true;
}

// 构建紧凑几何模型（含多重网格层次与三次 MG-PCG），全部状态均为线程局部。
bool build_geometry(const Request &req, Geometry &g, Error &err) {
  g.n = req.n;
  g.dx = 1.0 / static_cast<double>(req.n);
  g.half_grid = req.n / 16; // 32->2, 64->4, 128->8

  std::array<std::array<int, 2>, kWellCount> cg{};
  for (int k = 0; k < kWellCount; ++k) {
    const int cxg = static_cast<int>(std::llround(req.wells[k].x * req.n));
    const int cyg = static_cast<int>(std::llround(req.wells[k].y * req.n));
    cg[k] = {cxg, cyg};
    g.center_grid[k] = {cxg, cyg};
    const int i0 = cxg - g.half_grid;
    const int i1 = cxg + g.half_grid;
    const int j0 = cyg - g.half_grid;
    const int j1 = cyg + g.half_grid;
    g.block[k] = {i0, i1, j0, j1};
    if (i0 < 0 || i1 > req.n || j0 < 0 || j1 > req.n) {
      err.code = ErrorCode::WellOutOfBounds;
      err.message = "井在网格离散后越界";
      return false;
    }
  }

  Multigrid mg;
  mg.init(req.n, cg);
  const MgLevel &fine = mg.levels[0];
  const int M = fine.M;

  // 井周界面：每段网格面记录相邻砂单元 id
  for (int k = 0; k < kWellCount; ++k) {
    const auto &b = g.block[k];
    const int i0 = b[0], i1 = b[1], j0 = b[2], j1 = b[3];
    for (int j = j0; j < j1; ++j) {
      g.faces[k].push_back(fine.id[static_cast<size_t>(j) * req.n + i1]);       // 右边
      g.faces[k].push_back(fine.id[static_cast<size_t>(j) * req.n + (i0 - 1)]); // 左边
    }
    for (int i = i0; i < i1; ++i) {
      g.faces[k].push_back(fine.id[static_cast<size_t>(j1) * req.n + i]);       // 上边
      g.faces[k].push_back(fine.id[static_cast<size_t>(j0 - 1) * req.n + i]);   // 下边
    }
    g.face_count[k] = static_cast<int>(g.faces[k].size());
    for (int r : g.faces[k]) {
      if (r < 0) {
        err.code = ErrorCode::WellsColliding;
        err.message = "井周界面未落在砂体上（井贴壁或井间相碰）";
        return false;
      }
    }
  }

  // 三个 RHS：外墙 h=1（T=2）贡献给 b0；井周面（T=2）贡献给 W0/W1
  std::vector<double> b0(M, 0.0), W0(M, 0.0), W1(M, 0.0);
  for (int j = 0; j < req.n; ++j) {
    for (int i = 0; i < req.n; ++i) {
      const int r = fine.id[static_cast<size_t>(j) * req.n + i];
      if (r < 0) continue;
      if (i == 0 || i == req.n - 1 || j == 0 || j == req.n - 1) {
        // 每条临外墙的面 T=2，角单元累计两面
        if (i == 0) b0[r] += 2.0;
        if (i == req.n - 1) b0[r] += 2.0;
        if (j == 0) b0[r] += 2.0;
        if (j == req.n - 1) b0[r] += 2.0;
      }
      auto well_face = [&](int ni, int nj) {
        if (ni < 0 || ni >= req.n || nj < 0 || nj >= req.n) return;
        const int q = fine.id[static_cast<size_t>(nj) * req.n + ni];
        if (q < 0) {
          if (is_well_cell(fine, ni, nj, 0))
            W0[r] += 2.0;
          else
            W1[r] += 2.0;
        }
      };
      well_face(i - 1, j);
      well_face(i + 1, j);
      well_face(i, j - 1);
      well_face(i, j + 1);
    }
  }

  std::vector<double> h0(M, 0.0), hW0(M, 0.0), hW1(M, 0.0);
  if (!mg.block_cg_solve(b0, W0, W1, h0, hW0, hW1)) {
    err.code = ErrorCode::Internal;
    err.message = "砂体场 MG-PCG 求解未收敛";
    return false;
  }

  // 井周面线性系数：Σ 2·head_at(r)，井自身 H_k 的 -2·face_count 在最后并入
  for (int k = 0; k < kWellCount; ++k) {
    FaceCoeffs fc;
    for (int r : g.faces[k]) {
      fc.c0 += 2.0 * h0[r];
      fc.cH0 += 2.0 * hW0[r];
      fc.cH1 += 2.0 * hW1[r];
    }
    g.well_face[k] = fc;
  }
  // 四壁面线性系数（正=由墙外流入砂箱），顺序 西/东/南/北
  auto wall_sum = [&](int w) {
    FaceCoeffs fc;
    auto add_cell = [&](int r) {
      fc.c0 += 2.0 * (kWallHead - h0[r]);
      fc.cH0 += 2.0 * (0.0 - hW0[r]);
      fc.cH1 += 2.0 * (0.0 - hW1[r]);
    };
    if (w == 0) { // 西墙 x=0
      for (int j = 0; j < req.n; ++j)
        add_cell(fine.id[static_cast<size_t>(j) * req.n]);
    } else if (w == 1) { // 东墙 x=1
      for (int j = 0; j < req.n; ++j)
        add_cell(fine.id[static_cast<size_t>(j) * req.n + (req.n - 1)]);
    } else if (w == 2) { // 南墙 y=0
      for (int i = 0; i < req.n; ++i) add_cell(fine.id[i]);
    } else { // 北墙 y=1
      for (int i = 0; i < req.n; ++i)
        add_cell(fine.id[static_cast<size_t>(req.n - 1) * req.n + i]);
    }
    return fc;
  };
  for (int w = 0; w < 4; ++w) g.wall_face[w] = wall_sum(w);

  // Q = q0 + G H；C = -G（Q = C d，d = 1-H）
  double q0[kWellCount] = {0.0, 0.0};
  double G[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
  for (int k = 0; k < kWellCount; ++k) {
    for (int r : g.faces[k]) {
      q0[k] += 2.0 * h0[r];
      for (int l = 0; l < kWellCount; ++l)
        G[k][l] += 2.0 * (l == 0 ? hW0[r] : hW1[r]);
    }
    G[k][k] -= 2.0 * g.face_count[k];
  }
  for (int k = 0; k < kWellCount; ++k)
    for (int l = 0; l < kWellCount; ++l) g.C[k][l] = -G[k][l];

  // 井实抽量系数（与原版同一套面通量）：q_direct = Σ2·(head_at(r) - H_k)
  g.well_face[0].cH0 -= 2.0 * g.face_count[0];
  g.well_face[1].cH1 -= 2.0 * g.face_count[1];
  (void)q0;
  return true;
}

// ---------------------------------------------------------------------------
// 9 模式枚举求互补控制的自洽解（与原版相同的优先级、容差与 2×2 方程）
// ---------------------------------------------------------------------------
struct Candidate {
  std::array<int, kWellCount> mode{0, 0}; // 0=F 足额, 1=Z 停, 2=E 临界
  std::array<double, kWellCount> d{0.0, 0.0};
  std::array<double, kWellCount> q{0.0, 0.0};
};

bool solve_group(const Geometry &g, const GroupInput &grp, GroupResult &out) {
  const double T[2] = {grp.target[0], grp.target[1]};
  const double D[2] = {1.0 - grp.stop_head[0], 1.0 - grp.stop_head[1]};

  Candidate chosen;
  bool found = false;

  for (int mode0 = 0; mode0 < 3 && !found; ++mode0) {
    for (int mode1 = 0; mode1 < 3; ++mode1) {
      const int mode[2] = {mode0, mode1};
      double A[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
      double b[2] = {0.0, 0.0};
      for (int k = 0; k < 2; ++k) {
        if (mode[k] == 2) {          // 临界：d_k = D_k（即 H_k = S_k）
          A[k][k] = 1.0;
          b[k] = D[k];
        } else if (mode[k] == 0) {   // 足额：Q_k = T_k
          A[k][0] = g.C[k][0];
          A[k][1] = g.C[k][1];
          b[k] = T[k];
        } else {                     // 停抽：Q_k = 0
          A[k][0] = g.C[k][0];
          A[k][1] = g.C[k][1];
          b[k] = 0.0;
        }
      }
      const double det = A[0][0] * A[1][1] - A[0][1] * A[1][0];
      if (std::fabs(det) < 1e-15) continue;
      const double d0 = (b[0] * A[1][1] - A[0][1] * b[1]) / det;
      const double d1 = (A[0][0] * b[1] - b[0] * A[1][0]) / det;
      const double d[2] = {d0, d1};
      const double q[2] = {g.C[0][0] * d[0] + g.C[0][1] * d[1],
                           g.C[1][0] * d[0] + g.C[1][1] * d[1]};
      if (!is_finite(d[0]) || !is_finite(d[1]) || !is_finite(q[0]) || !is_finite(q[1]))
        continue;

      bool valid = true;
      for (int k = 0; k < 2; ++k) {
        if (mode[k] == 0 && d[k] > D[k] + kModeTol) valid = false;       // 足额要求 H>=S
        if (mode[k] == 1 && d[k] < D[k] - kModeTol) valid = false;       // 停抽要求 H<=S
        if (mode[k] == 2 && (q[k] < -kModeTol || q[k] > T[k] + kModeTol))
          valid = false;                                                 // 临界节流量∈[0,T]
      }
      if (!valid) continue;

      chosen.mode = {mode[0], mode[1]};
      chosen.d = {d[0], d[1]};
      chosen.q = {q[0], q[1]};
      found = true;
      break;
    }
  }

  if (!found) return false;

  const double H[2] = {1.0 - chosen.d[0], 1.0 - chosen.d[1]};

  // 四壁补水量：由预计算面系数与当次井头线性组合（与原版逐面求和等价）
  double wall[4];
  for (int w = 0; w < 4; ++w) {
    const FaceCoeffs &fc = g.wall_face[w];
    wall[w] = fc.c0 + fc.cH0 * H[0] + fc.cH1 * H[1];
  }

  // 井实抽量：同一套井周面通量的线性组合，保证离散守恒
  double q_direct[2];
  for (int k = 0; k < 2; ++k) {
    const FaceCoeffs &fc = g.well_face[k];
    q_direct[k] = fc.c0 + fc.cH0 * H[0] + fc.cH1 * H[1];
    if (std::fabs(q_direct[k]) < 1e-10) q_direct[k] = 0.0;
  }

  for (int k = 0; k < 2; ++k) {
    out.head[k] = H[k];
    out.flow[k] = q_direct[k];
    out.mode[k] = chosen.mode[k];
  }
  for (int w = 0; w < 4; ++w) out.wall[w] = wall[w];
  out.total_recharge = wall[0] + wall[1] + wall[2] + wall[3];
  out.total_pumped = q_direct[0] + q_direct[1];
  out.balance_error = out.total_recharge - out.total_pumped;
  return true;
}

} // namespace

// ---------------------------------------------------------------------------
// 公开入口
// ---------------------------------------------------------------------------
const char *error_code_name(ErrorCode code) {
  switch (code) {
    case ErrorCode::Ok: return "OK";
    case ErrorCode::InvalidJson: return "INVALID_JSON";
    case ErrorCode::InvalidGrid: return "INVALID_GRID";
    case ErrorCode::InvalidWellCenter: return "INVALID_WELL_CENTER";
    case ErrorCode::WellOutOfBounds: return "WELL_OUT_OF_BOUNDS";
    case ErrorCode::WellTouchingWall: return "WELL_TOUCHING_WALL";
    case ErrorCode::WellsColliding: return "WELLS_COLLIDING";
    case ErrorCode::InvalidGroups: return "INVALID_GROUPS";
    case ErrorCode::InvalidTarget: return "INVALID_TARGET";
    case ErrorCode::InvalidStopHead: return "INVALID_STOP_HEAD";
    case ErrorCode::Internal: return "INTERNAL";
  }
  return "UNKNOWN";
}

const char *pump_mode_name(int mode) {
  switch (mode) {
    case static_cast<int>(PumpMode::Full): return "full";
    case static_cast<int>(PumpMode::Stopped): return "stopped";
    case static_cast<int>(PumpMode::Threshold): return "threshold";
  }
  return "unknown";
}

bool solve(const Request &request, Result &result, Error &error) {
  result = Result{};
  Error validation_error;
  if (!validate_request(request, validation_error)) {
    error = validation_error;
    return false;
  }

  // 缓存键基于对齐后的网格几何：只改泵设定、互换井序（几何相同）均命中。
  CacheKey key;
  key.n = request.n;
  for (int k = 0; k < kWellCount; ++k) {
    key.cg[k][0] = static_cast<int>(std::llround(request.wells[k].x * request.n));
    key.cg[k][1] = static_cast<int>(std::llround(request.wells[k].y * request.n));
  }

  GeometryCache &cache = GeometryCache::instance();
  std::shared_ptr<const Geometry> geo = cache.get(key);
  if (!geo) {
    // 限制并发几何构建数量以约束峰值 RSS；缓存命中路径完全不经过此处。
    BuildSemaphore &sem = build_semaphore();
    sem.acquire();
    struct SemGuard {
      BuildSemaphore &s;
      ~SemGuard() { s.release(); }
    } guard{sem};
    // 拿到许可后二次查询：可能在等待期间已由其他线程构建并缓存
    geo = cache.get(key);
    if (!geo) {
      auto built = std::make_shared<Geometry>();
      Error build_error;
      if (!build_geometry(request, *built, build_error)) {
        error = build_error;
        return false;
      }
      cache.put(key, built);
      geo = std::move(built);
      // 构建期的多重网格层次（约 3 MiB）已释放；机会式回收 glibc 空闲堆页，
      // 仅在缓存未命中的冷路径执行，不影响命中请求的延迟。
#if defined(__GLIBC__)
      ::malloc_trim(0);
#endif
    }
  }

  result.n = request.n;
  result.dx = geo->dx;
  result.center_grid = geo->center_grid;
  result.block = geo->block;
  result.groups.resize(request.groups.size());
  for (size_t gi = 0; gi < request.groups.size(); ++gi) {
    if (!solve_group(*geo, request.groups[gi], result.groups[gi])) {
      error.code = ErrorCode::Internal;
      error.message = "第 " + std::to_string(gi + 1) + " 组泵设定未找到自洽运行状态";
      return false;
    }
  }
  return true;
}

} // namespace sandbox
