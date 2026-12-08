//
//  This file contains the SIMD kernels for the weights of the sparse
//  matrices of the local parts (src/drivers/drq_near.f90): for one target
//  and the nodes of a rule on a patch or on one of its descendants, the
//  tabulated kernels at the nodes within the cutoff, times the
//  interpolation from the surface nodes of the patch to the nodes of the
//  rule.  The routines are called from Fortran, and the arrays are in
//  Fortran column-major order.  The nodes are given as separate arrays
//  of their coordinates, so that four nodes are processed at once with
//  AVX2; without AVX2, the same sums are formed one node at a time.
//
//  Routines in this file:
//    - l3d_wnear_cpp: adds the weights of the nodes of one rule at one
//        target
//    - drq_any_inside_cpp: tests whether a node lies within a distance
//        of a point
//

#include <cstdint>

#if defined(__AVX2__)
#include <immintrin.h>
#endif

namespace {

// Horner's rule for the polynomial with the coefficients c[0..nord-1],
// constant term first, at t.
inline double horner(const double* c, int64_t nord, double t) {
  double v = c[nord-1];
  for (int64_t i = nord-2; i >= 0; --i) v = v*t + c[i];
  return v;
}

#if defined(__AVX2__)
// The same at the four values in t.
inline __m256d horner4(const double* c, int64_t nord, __m256d t) {
  __m256d v = _mm256_set1_pd(c[nord-1]);
  for (int64_t i = nord-2; i >= 0; --i) {
    v = _mm256_fmadd_pd(v, t, _mm256_set1_pd(c[i]));
  }
  return v;
}
#endif

// w(1:npols) += g*p(1:npols), for the column p = P(:,k) of the
// interpolation matrix.
inline void add_column(int64_t npols, double g, const double* p, double* w) {
  for (int64_t l = 0; l < npols; ++l) w[l] += g*p[l];
}

}  // namespace

// Adds to w(1:npols), for one target x and the nq nodes y_k of a rule
// with the weights w_k and the unit normals n_k,
//
//   sum_k ( fs F_S(t_k) w_k + fd F_D(t_k) n_k.(x - y_k) w_k ) P(:,k)
//
// over the nodes with |x - y_k| < dc, where t_k = 2 |x - y_k|^2/dc^2 - 1,
// F_S and F_D are polynomials of order nord in t (the tables of
// l3d_reg_tabpars and l3d_diffker_tabpars with one interval), and
// P(:,k) is the k-th column of the interpolation matrix pm.
//
// Input arguments:
//   - nq_: integer *8
//       number of nodes of the rule
//   - npols_: integer *8
//       number of surface nodes of the patch
//   - nord_: integer *8
//       order of the tables (number of coefficients)
//   - tab_s: real *8 (nord)
//       coefficients of F_S in t, constant term first
//   - tab_d: real *8 (nord)
//       coefficients of F_D in t, constant term first
//   - x: real *8 (3)
//       the target
//   - px: real *8 (nq)
//       x coordinates of the nodes
//   - py: real *8 (nq)
//       y coordinates of the nodes
//   - pz: real *8 (nq)
//       z coordinates of the nodes
//   - ws: real *8 (nq)
//       weights of the nodes
//   - wnx: real *8 (nq)
//       x components of the unit normals times the weights
//   - wny: real *8 (nq)
//       y components of the unit normals times the weights
//   - wnz: real *8 (nq)
//       z components of the unit normals times the weights
//   - pm: real *8 (npols,nq)
//       interpolation matrix from the surface nodes of the patch to the
//       nodes of the rule
//   - dc_: real *8
//       cutoff of the kernels
//   - fs_: real *8
//       factor of the single layer kernel
//   - fd_: real *8
//       factor of the double layer kernel
//
// Input/output arguments:
//   - w: real *8 (npols)
//       weights of the surface nodes of the patch at x, incremented
extern "C" void l3d_wnear_cpp_(
    const int64_t* nq_, const int64_t* npols_, const int64_t* nord_,
    const double* tab_s, const double* tab_d, const double* x,
    const double* px, const double* py, const double* pz,
    const double* ws, const double* wnx, const double* wny,
    const double* wnz, const double* pm, const double* dc_,
    const double* fs_, const double* fd_, double* w) {
  const int64_t nq = *nq_;
  const int64_t npols = *npols_;
  const int64_t nord = *nord_;
  const double dc = *dc_;
  const double fs = *fs_;
  const double fd = *fd_;
  const double rc2 = dc*dc;
  const double scale2 = 2.0/rc2;
  int64_t k = 0;
#if defined(__AVX2__)
  const __m256d xv = _mm256_set1_pd(x[0]);
  const __m256d yv = _mm256_set1_pd(x[1]);
  const __m256d zv = _mm256_set1_pd(x[2]);
  const __m256d rc2v = _mm256_set1_pd(rc2);
  const __m256d scale2v = _mm256_set1_pd(scale2);
  const __m256d onev = _mm256_set1_pd(1.0);
  const __m256d fsv = _mm256_set1_pd(fs);
  const __m256d fdv = _mm256_set1_pd(fd);
  alignas(32) double g[4];
  for (; k+4 <= nq; k += 4) {
    const __m256d dx = _mm256_sub_pd(xv, _mm256_loadu_pd(px+k));
    const __m256d dy = _mm256_sub_pd(yv, _mm256_loadu_pd(py+k));
    const __m256d dz = _mm256_sub_pd(zv, _mm256_loadu_pd(pz+k));
    __m256d r2 = _mm256_mul_pd(dx, dx);
    r2 = _mm256_fmadd_pd(dy, dy, r2);
    r2 = _mm256_fmadd_pd(dz, dz, r2);
    const __m256d inside = _mm256_cmp_pd(r2, rc2v, _CMP_LT_OQ);
    if (_mm256_movemask_pd(inside) == 0) continue;
    const __m256d t = _mm256_fmsub_pd(r2, scale2v, onev);
    const __m256d vs = horner4(tab_s, nord, t);
    const __m256d vd = horner4(tab_d, nord, t);
    __m256d dot = _mm256_mul_pd(_mm256_loadu_pd(wnx+k), dx);
    dot = _mm256_fmadd_pd(_mm256_loadu_pd(wny+k), dy, dot);
    dot = _mm256_fmadd_pd(_mm256_loadu_pd(wnz+k), dz, dot);
    __m256d gv = _mm256_mul_pd(_mm256_mul_pd(fsv, vs),
                               _mm256_loadu_pd(ws+k));
    gv = _mm256_fmadd_pd(_mm256_mul_pd(fdv, vd), dot, gv);
    _mm256_store_pd(g, _mm256_and_pd(gv, inside));
    // w(1:npols) += g(1) P(:,k) + ... + g(4) P(:,k+3), four entries of w
    // at a time
    const double* p0 = pm + k*npols;
    const double* p1 = p0 + npols;
    const double* p2 = p1 + npols;
    const double* p3 = p2 + npols;
    const __m256d g0 = _mm256_set1_pd(g[0]);
    const __m256d g1 = _mm256_set1_pd(g[1]);
    const __m256d g2 = _mm256_set1_pd(g[2]);
    const __m256d g3 = _mm256_set1_pd(g[3]);
    int64_t l = 0;
    for (; l+4 <= npols; l += 4) {
      __m256d acc = _mm256_loadu_pd(w+l);
      acc = _mm256_fmadd_pd(g0, _mm256_loadu_pd(p0+l), acc);
      acc = _mm256_fmadd_pd(g1, _mm256_loadu_pd(p1+l), acc);
      acc = _mm256_fmadd_pd(g2, _mm256_loadu_pd(p2+l), acc);
      acc = _mm256_fmadd_pd(g3, _mm256_loadu_pd(p3+l), acc);
      _mm256_storeu_pd(w+l, acc);
    }
    for (; l < npols; ++l) {
      w[l] += g[0]*p0[l] + g[1]*p1[l] + g[2]*p2[l] + g[3]*p3[l];
    }
  }
#endif
  // the remaining nodes, one at a time
  for (; k < nq; ++k) {
    const double dx = x[0] - px[k];
    const double dy = x[1] - py[k];
    const double dz = x[2] - pz[k];
    const double r2 = dx*dx + dy*dy + dz*dz;
    if (!(r2 < rc2)) continue;
    const double t = r2*scale2 - 1.0;
    const double dot = wnx[k]*dx + wny[k]*dy + wnz[k]*dz;
    const double g = fs*horner(tab_s, nord, t)*ws[k]
                   + fd*horner(tab_d, nord, t)*dot;
    add_column(npols, g, pm + k*npols, w);
  }
}

// Sets inside = 1 if one of the nodes y_k = (px(k), py(k), pz(k)),
// k = 1,...,nq, lies within the distance dc of x, |x - y_k|^2 < dc^2,
// and inside = 0 otherwise.
//
// Input arguments:
//   - nq_: integer *8
//       number of nodes
//   - x: real *8 (3)
//       the point
//   - px: real *8 (nq)
//       x coordinates of the nodes
//   - py: real *8 (nq)
//       y coordinates of the nodes
//   - pz: real *8 (nq)
//       z coordinates of the nodes
//   - dc_: real *8
//       the distance
//
// Output arguments:
//   - inside: integer *8
//       1 if a node lies within the distance dc of x, 0 otherwise
extern "C" void drq_any_inside_cpp_(
    const int64_t* nq_, const double* x, const double* px,
    const double* py, const double* pz, const double* dc_,
    int64_t* inside) {
  const int64_t nq = *nq_;
  const double rc2 = (*dc_)*(*dc_);
  *inside = 1;
  int64_t k = 0;
#if defined(__AVX2__)
  const __m256d xv = _mm256_set1_pd(x[0]);
  const __m256d yv = _mm256_set1_pd(x[1]);
  const __m256d zv = _mm256_set1_pd(x[2]);
  const __m256d rc2v = _mm256_set1_pd(rc2);
  for (; k+4 <= nq; k += 4) {
    const __m256d dx = _mm256_sub_pd(xv, _mm256_loadu_pd(px+k));
    const __m256d dy = _mm256_sub_pd(yv, _mm256_loadu_pd(py+k));
    const __m256d dz = _mm256_sub_pd(zv, _mm256_loadu_pd(pz+k));
    __m256d r2 = _mm256_mul_pd(dx, dx);
    r2 = _mm256_fmadd_pd(dy, dy, r2);
    r2 = _mm256_fmadd_pd(dz, dz, r2);
    if (_mm256_movemask_pd(_mm256_cmp_pd(r2, rc2v, _CMP_LT_OQ)) != 0) {
      return;
    }
  }
#endif
  for (; k < nq; ++k) {
    const double dx = x[0] - px[k];
    const double dy = x[1] - py[k];
    const double dz = x[2] - pz[k];
    if (dx*dx + dy*dy + dz*dz < rc2) return;
  }
  *inside = 0;
}
