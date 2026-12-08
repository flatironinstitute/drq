//
//  This file contains the SIMD kernels of the direct sums of the local
//  parts (direct.f, onsurf.f, offsurf.f) and the builder of the
//  patch-to-target lists.  The routines are called from Fortran: the
//  arrays are in Fortran column-major order, and the indices that cross
//  the language boundary are one-based.
//
//  The box kernels take sources and targets sorted into the same grid
//  of boxes (binsort3d) and sum the sources of a box at the targets of
//  the box and of its neighbors.  The per-target kernels sort the
//  sources into small cells and sum, for each target, the sources in
//  the cells that meet its ball.  The order of a table is a template
//  parameter, and a switch over the supported orders selects the
//  instance.  A box kernel adds nothing for an order that its switch
//  does not list, so every order listed by the Fortran callers
//  (l3d_loc_box, l3d_off_box) must be a case of the switch; a per-target
//  kernel returns false for such an order, and the caller then uses the
//  box kernel.
//
//  The patch-to-target list is built in two calls on the same thread:
//  drq_near_mem_cpp builds the list and keeps it in thread-local
//  storage, so that the caller can allocate the arrays once it knows the
//  length, and drq_near_copy_cpp copies it.
//
//  Routines in this file:
//    - drq_near_mem_cpp: builds the patch-to-target list and returns
//        its length
//    - drq_near_copy_cpp: copies the list built by drq_near_mem_cpp
//    - l3d_loc_targ_cpp: per-target kernel of a tabulated radial kernel
//    - l3d_off_targ_cpp: per-target kernel of the local regularized
//        kernels off the surface
//    - l3d_loc_box_cpp: box kernel of a tabulated radial kernel
//    - l3d_off_box_cpp: box kernel of the local regularized kernels off
//        the surface
//

#include <unordered_map>
#include <cstdint>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#if defined(__AVX2__)
#include <immintrin.h>
#endif

namespace {

// The potentials to evaluate: the argument iker.
enum KernelMode {
  kSlp = 1,
  kDlp = 2,
  kBoth = 3
};

// Coefficient iord of interval iint of the table iker (0: single layer,
// 1: double layer) in tab(NORD,nint,2); all indices zero-based.
template <int NORD>
inline double coeff(const double* tab, long long nint,
                    long long iord, long long iint,
                    long long iker) {
  return tab[iord + static_cast<long long>(NORD)*iint
             + static_cast<long long>(NORD)*nint*iker];
}

// Horner's rule for the polynomial of interval iint of the table iker
// at x.
template <int NORD>
inline double eval_poly(const double* tab, long long nint,
                        long long iint, long long iker,
                        double x) {
  double v = coeff<NORD>(tab, nint, NORD-1, iint, iker);
  for (long long i = NORD-2; i >= 0; --i) {
    v = v*x + coeff<NORD>(tab, nint, i, iint, iker);
  }
  return v;
}

// Horner's rule for the polynomial of the table iker at x, for tables
// of one interval.
template <int NORD>
inline double eval_poly_global(const double* tab, long long nint,
                               long long iker, double x) {
  const double* p = tab + static_cast<long long>(NORD)*nint*iker;
  double v = p[NORD-1];
  for (long long i = NORD-2; i >= 0; --i) {
    v = v*x + p[i];
  }
  return v;
}

// Horner's rule for the polynomials tab and ptab (one interval each) at
// x at once.
template <int NORD>
inline void eval_poly_pair(const double* tab, const double* ptab,
                                  double x, double& v, double& vp) {
  v = tab[NORD-1];
  vp = ptab[NORD-1];
  for (long long i = NORD-2; i >= 0; --i) {
    v = v*x + tab[i];
    vp = vp*x + ptab[i];
  }
}

// Horner's rule for the polynomial of interval iint of a single table
// tab(NORD,nint) at x.
template <int NORD>
inline double eval_poly_1tab(const double* tab, long long iint,
                             double x) {
  const double* p = tab + static_cast<long long>(NORD)*iint;
  double v = p[NORD-1];
  for (long long i = NORD-2; i >= 0; --i) {
    v = v*x + p[i];
  }
  return v;
}

// Converts the coefficients c of sum_l c_l P*_l(s), with the shifted
// Legendre polynomials P*_0,...,P*_5 on [0,1], to the coefficients q of
// the same polynomial in y = 2s-1, sum_k q_k y^k.
inline void shiftleg6_to_power(const double* c, double* q) {
  q[0] = c[0] - 0.5*c[2] + 0.375*c[4];
  q[1] = c[1] - 1.5*c[3] + 1.875*c[5];
  q[2] = 1.5*c[2] - 3.75*c[4];
  q[3] = 2.5*c[3] - 8.75*c[5];
  q[4] = 4.375*c[4];
  q[5] = 7.875*c[5];
}

// Horner's rule for q_0 + q_1 y + ... + q_5 y^5.
inline double eval_power6(double y, const double* q) {
  double v = q[5];
  for (long long k = 4; k >= 0; --k) v = v*y + q[k];
  return v;
}

// Horner's rule for q_0 + q_1 y + ... + q_4 y^4.
inline double eval_power5(double y, const double* q) {
  double v = q[4];
  for (long long k = 3; k >= 0; --k) v = v*y + q[k];
  return v;
}

#if defined(__AVX2__)
// Coefficient iord of the four intervals iint of the table iker.
template <int NORD>
inline __m256d gather_coeff(const double* tab, __m128i iint,
                            long long nint, long long iord,
                            long long iker) {
  const int base = static_cast<int>(iord
                 + static_cast<long long>(NORD)*nint*iker);
  const __m128i stride = _mm_set1_epi32(NORD);
  const __m128i off0 = _mm_mullo_epi32(iint, stride);
  const __m128i off = _mm_add_epi32(off0, _mm_set1_epi32(base));
  return _mm256_i32gather_pd(tab, off, 8);
}

// eval_poly at four points, each in its own interval.
template <int NORD>
inline __m256d eval_poly_vec(const double* tab, long long nint,
                             __m128i iint, long long iker,
                             __m256d x) {
  __m256d v = gather_coeff<NORD>(tab, iint, nint, NORD-1, iker);
#pragma GCC unroll 64
  for (long long i = NORD-2; i >= 0; --i) {
    v = _mm256_fmadd_pd(v, x, gather_coeff<NORD>(tab, iint,
                                                 nint, i, iker));
  }
  return v;
}

// eval_poly_global at four points.
template <int NORD>
inline __m256d eval_poly_global_vec(const double* tab, long long nint,
                                    long long iker, __m256d x) {
  const double* p = tab + static_cast<long long>(NORD)*nint*iker;
  __m256d v = _mm256_set1_pd(p[NORD-1]);
#pragma GCC unroll 64
  for (long long i = NORD-2; i >= 0; --i) {
    v = _mm256_fmadd_pd(v, x, _mm256_set1_pd(p[i]));
  }
  return v;
}

// eval_poly_pair at four points.
template <int NORD>
inline void eval_poly_pair_vec(const double* tab,
                                      const double* ptab,
                                      __m256d x, __m256d& v,
                                      __m256d& vp) {
  v = _mm256_set1_pd(tab[NORD-1]);
  vp = _mm256_set1_pd(ptab[NORD-1]);
#pragma GCC unroll 64
  for (long long i = NORD-2; i >= 0; --i) {
    v = _mm256_fmadd_pd(v, x, _mm256_set1_pd(tab[i]));
    vp = _mm256_fmadd_pd(vp, x, _mm256_set1_pd(ptab[i]));
  }
}

// shiftleg6_to_power for four sets of coefficients.
inline void shiftleg6_to_power_vec(const __m256d* c, __m256d* q) {
  q[0] = _mm256_fmadd_pd(_mm256_set1_pd(0.375), c[4],
      _mm256_fnmadd_pd(_mm256_set1_pd(0.5), c[2], c[0]));
  q[1] = _mm256_fmadd_pd(_mm256_set1_pd(1.875), c[5],
      _mm256_fnmadd_pd(_mm256_set1_pd(1.5), c[3], c[1]));
  q[2] = _mm256_fmsub_pd(_mm256_set1_pd(1.5), c[2],
                         _mm256_mul_pd(_mm256_set1_pd(3.75), c[4]));
  q[3] = _mm256_fmsub_pd(_mm256_set1_pd(2.5), c[3],
                         _mm256_mul_pd(_mm256_set1_pd(8.75), c[5]));
  q[4] = _mm256_mul_pd(_mm256_set1_pd(4.375), c[4]);
  q[5] = _mm256_mul_pd(_mm256_set1_pd(7.875), c[5]);
}

// eval_power6 at four points.
inline __m256d eval_power6_vec(__m256d y, const __m256d* q) {
  __m256d v = q[5];
  v = _mm256_fmadd_pd(v, y, q[4]);
  v = _mm256_fmadd_pd(v, y, q[3]);
  v = _mm256_fmadd_pd(v, y, q[2]);
  v = _mm256_fmadd_pd(v, y, q[1]);
  return _mm256_fmadd_pd(v, y, q[0]);
}

// eval_power5 at four points.
inline __m256d eval_power5_vec(__m256d y, const __m256d* q) {
  __m256d v = q[4];
  v = _mm256_fmadd_pd(v, y, q[3]);
  v = _mm256_fmadd_pd(v, y, q[2]);
  v = _mm256_fmadd_pd(v, y, q[1]);
  return _mm256_fmadd_pd(v, y, q[0]);
}
#endif

// Indices (zero-based) along x, y, and z of the box ibox (one-based) of
// a grid with nside boxes on each side, x varying fastest.
inline void box_ijk(long long ibox, long long nside,
                    long long& ix, long long& iy, long long& iz) {
  const long long i0 = ibox - 1;
  ix = i0 % nside;
  iy = (i0 / nside) % nside;
  iz = i0 / (nside*nside);
}

// Number (one-based) of the box with the indices ix, iy, iz.
inline long long box_id(long long ix, long long iy, long long iz,
                        long long nside) {
  return 1 + ix + iy*nside + iz*nside*nside;
}

// Adds at the target ipos the local regularized kernels off the surface
// (l3d_off_box), summed over the sources iatadr(sstart+1),...,
// iatadr(sstart+nsrc_box) of one box.  The targets are in box order,
// with their coordinates (tx, ty, tz), their positions in slp and dlp
// (tout, zero-based), d^2 (thsq), 1-d^2 (tslen), the signs of their
// signed distances (thsgn), and their coefficients (coefficient k of the
// target ipos at tcoefs[k*ntarg+ipos] and tcoefh[k*ntarg+ipos]).
template <int MODE, int NORD>
inline void off_box_one(
    const double* srcvals, const double* srcwts,
    const double* srcsig_s, const double* srcsig_d,
    const int64_t* iatadr, long long sstart, long long nsrc_box,
    const double* tx, const double* ty, const double* tz,
    const int64_t* tout, const double* thsq, const double* tslen,
    const double* thsgn, const double* tcoefs, const double* tcoefh,
    long long ntarg, const double* wtab, const double* wptab,
    long long nintw,
    double delta_inv2, double fac_s, double fac_d, double del,
    double rmax2, long long ipos, double* slp, double* dlp) {
  const double slen = tslen[ipos];
  if (slen <= 0.0) return;
  const double invslen = 1.0/slen;
  const double tx0 = tx[ipos];
  const double ty0 = ty[ipos];
  const double tz0 = tz[ipos];
  double scleg[6];
  double hcleg[6];
  double sc[6];
  double hc[6];
  double dc[5];
  for (long long k = 0; k < 6; ++k) {
    scleg[k] = tcoefs[k*ntarg+ipos];
    hcleg[k] = tcoefh[k*ntarg+ipos];
  }
  shiftleg6_to_power(scleg, sc);
  shiftleg6_to_power(hcleg, hc);
  dc[0] = 2.0*sc[1];
  dc[1] = 4.0*sc[2];
  dc[2] = 6.0*sc[3];
  dc[3] = 8.0*sc[4];
  dc[4] = 10.0*sc[5];
  double acc_s = 0.0;
  double acc_d = 0.0;
  for (long long js = 0; js < nsrc_box; ++js) {
    const long long jsrc = iatadr[sstart+js] - 1;
    const double dx = tx0 - srcvals[12*jsrc+0];
    const double dy = ty0 - srcvals[12*jsrc+1];
    const double dz = tz0 - srcvals[12*jsrc+2];
    const double r2 = dx*dx + dy*dy + dz*dz;
    if (r2 >= rmax2) continue;
    const double u = r2*delta_inv2;
    long long iint = 0;
    double xscal = 2.0*u - 1.0;
    if (nintw > 1) {
      const double uscal = u*static_cast<double>(nintw);
      iint = static_cast<long long>(uscal);
      if (iint >= nintw) iint = nintw-1;
      xscal = 2.0*(uscal-static_cast<double>(iint))-1.0;
    }
    double wden;
    double wpt = 0.0;
    if (nintw == 1) {
      if constexpr (MODE == kDlp || MODE == kBoth) {
        eval_poly_pair<NORD>(wtab, wptab, xscal, wden, wpt);
      } else {
        wden = eval_poly_global<NORD>(wtab, nintw, 0, xscal);
      }
    } else {
      wden = eval_poly_1tab<NORD>(wtab, iint, xscal);
      if constexpr (MODE == kDlp || MODE == kBoth) {
        wpt = eval_poly_1tab<NORD>(wptab, iint, xscal);
      }
    }
    double sbase = (u-thsq[ipos])*invslen;
    if (sbase < 0.0) sbase = 0.0;
    if (sbase > 1.0) sbase = 1.0;
    const double tfac = 1.0-u;
    const double ybase = 2.0*sbase - 1.0;
    if constexpr (MODE == kSlp || MODE == kBoth) {
      const double ps = eval_power6(ybase, sc);
      const double sw = fac_s*srcsig_s[jsrc]*srcwts[jsrc];
      acc_s += wden*tfac*ps*sw;
    }
    if constexpr (MODE == kDlp || MODE == kBoth) {
      const double ps = eval_power6(ybase, sc);
      const double dps = eval_power5(ybase, dc);
      const double hp = eval_power6(ybase, hc);
      const double dot = srcvals[12*jsrc+9]*dx
                       + srcvals[12*jsrc+10]*dy
                       + srcvals[12*jsrc+11]*dz;
      const double dg = tfac*dps*invslen - ps;
      const double pd = -wpt*tfac*ps - 2.0*wden*dg;
      const double dw = fac_d*srcsig_d[jsrc]*srcwts[jsrc];
      acc_d += dot*pd*dw;
      acc_d -= thsgn[ipos]*del*wden*tfac*hp*dw;
    }
  }
  const long long out = tout[ipos];
  if constexpr (MODE == kSlp || MODE == kBoth) slp[out] += acc_s;
  if constexpr (MODE == kDlp || MODE == kBoth) dlp[out] += acc_d;
}

#if defined(__AVX2__)
// off_box_one at the four targets ipos,...,ipos+3.
template <int MODE, int NORD>
inline void off_box_four(
    const double* srcvals, const double* srcwts,
    const double* srcsig_s, const double* srcsig_d,
    const int64_t* iatadr, long long sstart, long long nsrc_box,
    const double* tx, const double* ty, const double* tz,
    const int64_t* tout, const double* thsq, const double* tslen,
    const double* thsgn, const double* tcoefs, const double* tcoefh,
    long long ntarg, const double* wtab, const double* wptab,
    long long nintw,
    double delta_inv2, double fac_s, double fac_d, double del,
    double rmax2, long long ipos, double* slp, double* dlp) {
  const __m256d txv = _mm256_loadu_pd(tx+ipos);
  const __m256d tyv = _mm256_loadu_pd(ty+ipos);
  const __m256d tzv = _mm256_loadu_pd(tz+ipos);
  const __m256d thsqv = _mm256_loadu_pd(thsq+ipos);
  const __m256d slenv = _mm256_loadu_pd(tslen+ipos);
  const __m256d invslenv = _mm256_div_pd(
      _mm256_set1_pd(1.0), slenv);
  const __m256d valid = _mm256_cmp_pd(
      slenv, _mm256_setzero_pd(), _CMP_GT_OQ);
  const __m256d rmax2v = _mm256_set1_pd(rmax2);
  const __m256d dinv2v = _mm256_set1_pd(delta_inv2);
  const __m256d nintwv = _mm256_set1_pd(static_cast<double>(nintw));
  __m256d scleg[6];
  __m256d hcleg[6];
  __m256d sc[6];
  __m256d hc[6];
  __m256d dc[5];
  for (long long k = 0; k < 6; ++k) {
    scleg[k] = _mm256_loadu_pd(tcoefs+k*ntarg+ipos);
    hcleg[k] = _mm256_loadu_pd(tcoefh+k*ntarg+ipos);
  }
  shiftleg6_to_power_vec(scleg, sc);
  shiftleg6_to_power_vec(hcleg, hc);
  dc[0] = _mm256_mul_pd(_mm256_set1_pd(2.0), sc[1]);
  dc[1] = _mm256_mul_pd(_mm256_set1_pd(4.0), sc[2]);
  dc[2] = _mm256_mul_pd(_mm256_set1_pd(6.0), sc[3]);
  dc[3] = _mm256_mul_pd(_mm256_set1_pd(8.0), sc[4]);
  dc[4] = _mm256_mul_pd(_mm256_set1_pd(10.0), sc[5]);
  __m256d acc_s = _mm256_setzero_pd();
  __m256d acc_d = _mm256_setzero_pd();
  for (long long js = 0; js < nsrc_box; ++js) {
    const long long jsrc = iatadr[sstart+js] - 1;
    const __m256d dx = _mm256_sub_pd(
        txv, _mm256_set1_pd(srcvals[12*jsrc+0]));
    const __m256d dy = _mm256_sub_pd(
        tyv, _mm256_set1_pd(srcvals[12*jsrc+1]));
    const __m256d dz = _mm256_sub_pd(
        tzv, _mm256_set1_pd(srcvals[12*jsrc+2]));
    __m256d r2 = _mm256_mul_pd(dx, dx);
    r2 = _mm256_fmadd_pd(dy, dy, r2);
    r2 = _mm256_fmadd_pd(dz, dz, r2);
    __m256d mask = _mm256_cmp_pd(r2, rmax2v, _CMP_LT_OQ);
    mask = _mm256_and_pd(mask, valid);
    if (_mm256_movemask_pd(mask) == 0) continue;
    const __m256d u = _mm256_mul_pd(r2, dinv2v);
    __m128i iint = _mm_setzero_si128();
    __m256d xscal;
    __m256d wden;
    __m256d wpt = _mm256_setzero_pd();
    if (nintw == 1) {
      xscal = _mm256_sub_pd(_mm256_add_pd(u, u),
                            _mm256_set1_pd(1.0));
      if constexpr (MODE == kDlp || MODE == kBoth) {
        eval_poly_pair_vec<NORD>(
            wtab, wptab, xscal, wden, wpt);
      } else {
        wden = eval_poly_global_vec<NORD>(wtab, nintw, 0, xscal);
      }
    } else {
      const __m256d uscal = _mm256_mul_pd(u, nintwv);
      iint = _mm256_cvttpd_epi32(uscal);
      iint = _mm_min_epi32(iint, _mm_set1_epi32(
                           static_cast<int>(nintw-1)));
      const __m256d iintd = _mm256_cvtepi32_pd(iint);
      xscal = _mm256_sub_pd(
          _mm256_mul_pd(_mm256_sub_pd(uscal, iintd),
                        _mm256_set1_pd(2.0)),
          _mm256_set1_pd(1.0));
      wden = eval_poly_vec<NORD>(wtab, nintw, iint, 0, xscal);
      if constexpr (MODE == kDlp || MODE == kBoth) {
        wpt = eval_poly_vec<NORD>(wptab, nintw, iint, 0, xscal);
      }
    }
    __m256d sbase = _mm256_mul_pd(_mm256_sub_pd(u, thsqv), invslenv);
    sbase = _mm256_max_pd(sbase, _mm256_setzero_pd());
    sbase = _mm256_min_pd(sbase, _mm256_set1_pd(1.0));
    const __m256d tfac = _mm256_sub_pd(_mm256_set1_pd(1.0), u);
    const __m256d ybase = _mm256_sub_pd(
        _mm256_add_pd(sbase, sbase), _mm256_set1_pd(1.0));
    if constexpr (MODE == kSlp || MODE == kBoth) {
      const __m256d ps = eval_power6_vec(ybase, sc);
      __m256d val = _mm256_mul_pd(wden, tfac);
      val = _mm256_mul_pd(val, ps);
      val = _mm256_mul_pd(val, _mm256_set1_pd(
          fac_s*srcsig_s[jsrc]*srcwts[jsrc]));
      acc_s = _mm256_add_pd(acc_s, _mm256_and_pd(val, mask));
    }
    if constexpr (MODE == kDlp || MODE == kBoth) {
      const __m256d ps = eval_power6_vec(ybase, sc);
      const __m256d dps = eval_power5_vec(ybase, dc);
      const __m256d hp = eval_power6_vec(ybase, hc);
      __m256d dot = _mm256_mul_pd(
          _mm256_set1_pd(srcvals[12*jsrc+9]), dx);
      dot = _mm256_fmadd_pd(
          _mm256_set1_pd(srcvals[12*jsrc+10]), dy, dot);
      dot = _mm256_fmadd_pd(
          _mm256_set1_pd(srcvals[12*jsrc+11]), dz, dot);
      __m256d dg = _mm256_mul_pd(
          _mm256_mul_pd(tfac, dps), invslenv);
      dg = _mm256_sub_pd(dg, ps);
      __m256d pd = _mm256_sub_pd(
          _mm256_setzero_pd(), _mm256_mul_pd(wpt,
              _mm256_mul_pd(tfac, ps)));
      pd = _mm256_fnmadd_pd(_mm256_set1_pd(2.0),
                            _mm256_mul_pd(wden, dg), pd);
      const __m256d dw = _mm256_set1_pd(
          fac_d*srcsig_d[jsrc]*srcwts[jsrc]);
      __m256d val = _mm256_mul_pd(_mm256_mul_pd(dot, pd), dw);
      __m256d hval = _mm256_mul_pd(
          _mm256_loadu_pd(thsgn+ipos), _mm256_set1_pd(del));
      hval = _mm256_mul_pd(hval, wden);
      hval = _mm256_mul_pd(hval, tfac);
      hval = _mm256_mul_pd(hval, hp);
      hval = _mm256_mul_pd(hval, dw);
      val = _mm256_sub_pd(val, hval);
      acc_d = _mm256_add_pd(acc_d, _mm256_and_pd(val, mask));
    }
  }
  alignas(32) double inc[4];
  if constexpr (MODE == kSlp || MODE == kBoth) {
    _mm256_store_pd(inc, acc_s);
    slp[tout[ipos+0]] += inc[0];
    slp[tout[ipos+1]] += inc[1];
    slp[tout[ipos+2]] += inc[2];
    slp[tout[ipos+3]] += inc[3];
  }
  if constexpr (MODE == kDlp || MODE == kBoth) {
    _mm256_store_pd(inc, acc_d);
    dlp[tout[ipos+0]] += inc[0];
    dlp[tout[ipos+1]] += inc[1];
    dlp[tout[ipos+2]] += inc[2];
    dlp[tout[ipos+3]] += inc[3];
  }
}
#endif

// Box kernel of the local regularized kernels off the surface
// (l3d_off_box_cpp): the targets are copied in box order with their
// coefficients, and the sources of each box are summed at the targets
// of the box and of its neighbors, four targets at a time.
template <int MODE, int NORD>
void off_box(const double* delta,
                          const double* srcvals,
                          const double* srcwts,
                          const double* srcsig_s,
                          const double* srcsig_d,
                          const int64_t* ntarg_,
                          const double* targs,
                          const int64_t* itargid,
                          const double* coefs,
                          const double* coefh,
                          const double* hsq,
                          const double* hsgn,
                          const double* rmax2_,
                          const int64_t* iatadr,
                          const int64_t* istart,
                          const int64_t* icnt,
                          const int64_t* iatadrt,
                          const int64_t* istartt,
                          const int64_t* icntt,
                          const int64_t* nside_,
                          const double* wtab,
                          const double* wptab,
                          const int64_t* nintw_,
                          double* slp, double* dlp) {
  const long long nside = *nside_;
  const long long nboxes = nside*nside*nside;
  const long long ntarg = *ntarg_;
  const long long nintw = *nintw_;
  const double del = *delta;
  const double delta_inv2 = 1.0/(del*del);
  const double fac_s = 1.0/del;
  const double fac_d = fac_s*delta_inv2;
  const double rmax2 = *rmax2_;

  static thread_local std::vector<double> tx;
  static thread_local std::vector<double> ty;
  static thread_local std::vector<double> tz;
  static thread_local std::vector<int64_t> tout;
  static thread_local std::vector<double> thsq;
  static thread_local std::vector<double> tslen;
  static thread_local std::vector<double> thsgn;
  static thread_local std::vector<double> tcoefs;
  static thread_local std::vector<double> tcoefh;
  tx.resize(ntarg);
  ty.resize(ntarg);
  tz.resize(ntarg);
  tout.resize(ntarg);
  thsq.resize(ntarg);
  tslen.resize(ntarg);
  thsgn.resize(ntarg);
  tcoefs.resize(6*ntarg);
  tcoefh.resize(6*ntarg);

  for (long long ib = 1; ib <= nboxes; ++ib) {
    const long long ntbox = icntt[ib-1];
    const long long t0 = istartt[ib-1] - 1;
    for (long long it = 0; it < ntbox; ++it) {
      const long long ipos = t0 + it;
      const long long itarg = iatadrt[ipos] - 1;
      const long long out = itargid[itarg] - 1;
      tx[ipos] = targs[3*itarg+0];
      ty[ipos] = targs[3*itarg+1];
      tz[ipos] = targs[3*itarg+2];
      tout[ipos] = out;
      thsq[ipos] = hsq[out];
      tslen[ipos] = 1.0 - thsq[ipos];
      thsgn[ipos] = hsgn[out];
      for (long long k = 0; k < 6; ++k) {
        tcoefs[k*ntarg+ipos] = coefs[6*out+k];
        tcoefh[k*ntarg+ipos] = coefh[6*out+k];
      }
    }
  }

  const double* txp = tx.data();
  const double* typ = ty.data();
  const double* tzp = tz.data();
  const int64_t* toutp = tout.data();
  const double* thsqp = thsq.data();
  const double* tslenp = tslen.data();
  const double* thsgnp = thsgn.data();
  const double* tscp = tcoefs.data();
  const double* tdcp = tcoefh.data();

  for (long long isbox = 1; isbox <= nboxes; ++isbox) {
    const long long nsrc_box = icnt[isbox-1];
    if (nsrc_box <= 0) continue;

    long long ix, iy, iz;
    box_ijk(isbox, nside, ix, iy, iz);
    const long long ix0 = ix > 0 ? ix-1 : ix;
    const long long iy0 = iy > 0 ? iy-1 : iy;
    const long long iz0 = iz > 0 ? iz-1 : iz;
    const long long ix1 = ix+1 < nside ? ix+1 : ix;
    const long long iy1 = iy+1 < nside ? iy+1 : iy;
    const long long iz1 = iz+1 < nside ? iz+1 : iz;

    const long long sstart = istart[isbox-1]-1;
    for (long long kz = iz0; kz <= iz1; ++kz) {
      for (long long ky = iy0; ky <= iy1; ++ky) {
        for (long long kx = ix0; kx <= ix1; ++kx) {
          const long long itbox = box_id(kx, ky, kz, nside);
          const long long ntbox = icntt[itbox-1];
          const long long t0 = istartt[itbox-1]-1;
          long long it = 0;
#if defined(__AVX2__)
          for (; it+3 < ntbox; it += 4) {
            off_box_four<MODE, NORD>(
                srcvals, srcwts, srcsig_s, srcsig_d, iatadr,
                sstart, nsrc_box, txp, typ, tzp, toutp, thsqp,
                tslenp, thsgnp, tscp, tdcp, ntarg, wtab, wptab, nintw,
                delta_inv2, fac_s, fac_d, del, rmax2,
                t0+it, slp, dlp);
          }
#endif
          for (; it < ntbox; ++it) {
            off_box_one<MODE, NORD>(
                srcvals, srcwts, srcsig_s, srcsig_d, iatadr,
                sstart, nsrc_box, txp, typ, tzp, toutp, thsqp,
                tslenp, thsgnp, tscp, tdcp, ntarg, wtab, wptab, nintw,
                delta_inv2, fac_s, fac_d, del, rmax2,
                t0+it, slp, dlp);
          }
        }
      }
    }
  }
}

// off_box for the window order NORD.
template <int MODE, int NORD>
void off_box_ord(const double* delta,
                             const double* srcvals,
                             const double* srcwts,
                             const double* srcsig_s,
                             const double* srcsig_d,
                             const int64_t* ntarg_,
                             const double* targs,
                             const int64_t* itargid,
                             const double* coefs,
                             const double* coefh,
                             const double* hsq,
                             const double* hsgn,
                             const double* rmax2_,
                             const int64_t* iatadr,
                             const int64_t* istart,
                             const int64_t* icnt,
                             const int64_t* iatadrt,
                             const int64_t* istartt,
                             const int64_t* icntt,
                             const int64_t* nside_,
                             const double* wtab,
                             const double* wptab,
                             const int64_t* nintw_,
                             double* slp, double* dlp) {
  off_box<MODE, NORD>(
      delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_,
      targs, itargid, coefs, coefh, hsq, hsgn, rmax2_,
      iatadr, istart, icnt, iatadrt, istartt, icntt, nside_,
      wtab, wptab, nintw_, slp, dlp);
}

// off_box for the window order *nordw_; adds nothing for an order that
// is not listed (l3d_off_box sends only the listed orders).
template <int MODE>
void off_box_nord(const double* delta,
                         const double* srcvals,
                         const double* srcwts,
                         const double* srcsig_s,
                         const double* srcsig_d,
                         const int64_t* ntarg_,
                         const double* targs,
                         const int64_t* itargid,
                         const double* coefs,
                         const double* coefh,
                         const double* hsq,
                         const double* hsgn,
                         const double* rmax2_,
                         const int64_t* iatadr,
                         const int64_t* istart,
                         const int64_t* icnt,
                         const int64_t* iatadrt,
                         const int64_t* istartt,
                         const int64_t* icntt,
                         const int64_t* nside_,
                         const double* wtab,
                         const double* wptab,
                         const int64_t* nordw_,
                         const int64_t* nintw_,
                         double* slp, double* dlp) {
  switch (*nordw_) {
    case 8:
      off_box_ord<MODE, 8>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_,
          targs, itargid, coefs, coefh, hsq, hsgn, rmax2_,
          iatadr, istart, icnt, iatadrt, istartt, icntt, nside_,
          wtab, wptab, nintw_, slp, dlp);
      return;
    case 11:
      off_box_ord<MODE, 11>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_,
          targs, itargid, coefs, coefh, hsq, hsgn, rmax2_,
          iatadr, istart, icnt, iatadrt, istartt, icntt, nside_,
          wtab, wptab, nintw_, slp, dlp);
      return;
    case 13:
      off_box_ord<MODE, 13>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_,
          targs, itargid, coefs, coefh, hsq, hsgn, rmax2_,
          iatadr, istart, icnt, iatadrt, istartt, icntt, nside_,
          wtab, wptab, nintw_, slp, dlp);
      return;
    case 14:
      off_box_ord<MODE, 14>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_,
          targs, itargid, coefs, coefh, hsq, hsgn, rmax2_,
          iatadr, istart, icnt, iatadrt, istartt, icntt, nside_,
          wtab, wptab, nintw_, slp, dlp);
      return;
    case 15:
      off_box_ord<MODE, 15>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_,
          targs, itargid, coefs, coefh, hsq, hsgn, rmax2_,
          iatadr, istart, icnt, iatadrt, istartt, icntt, nside_,
          wtab, wptab, nintw_, slp, dlp);
      return;
    case 16:
      off_box_ord<MODE, 16>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_,
          targs, itargid, coefs, coefh, hsq, hsgn, rmax2_,
          iatadr, istart, icnt, iatadrt, istartt, icntt, nside_,
          wtab, wptab, nintw_, slp, dlp);
      return;
    case 21:
      off_box_ord<MODE, 21>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_,
          targs, itargid, coefs, coefh, hsq, hsgn, rmax2_,
          iatadr, istart, icnt, iatadrt, istartt, icntt, nside_,
          wtab, wptab, nintw_, slp, dlp);
      return;
    case 24:
      off_box_ord<MODE, 24>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_,
          targs, itargid, coefs, coefh, hsq, hsgn, rmax2_,
          iatadr, istart, icnt, iatadrt, istartt, icntt, nside_,
          wtab, wptab, nintw_, slp, dlp);
      return;
    case 32:
      off_box_ord<MODE, 32>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_,
          targs, itargid, coefs, coefh, hsq, hsgn, rmax2_,
          iatadr, istart, icnt, iatadrt, istartt, icntt, nside_,
          wtab, wptab, nintw_, slp, dlp);
      return;
    case 40:
      off_box_ord<MODE, 40>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_,
          targs, itargid, coefs, coefh, hsq, hsgn, rmax2_,
          iatadr, istart, icnt, iatadrt, istartt, icntt, nside_,
          wtab, wptab, nintw_, slp, dlp);
      return;
    case 48:
      off_box_ord<MODE, 48>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_,
          targs, itargid, coefs, coefh, hsq, hsgn, rmax2_,
          iatadr, istart, icnt, iatadrt, istartt, icntt, nside_,
          wtab, wptab, nintw_, slp, dlp);
      return;
    case 56:
      off_box_ord<MODE, 56>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_,
          targs, itargid, coefs, coefh, hsq, hsgn, rmax2_,
          iatadr, istart, icnt, iatadrt, istartt, icntt, nside_,
          wtab, wptab, nintw_, slp, dlp);
      return;
    case 64:
      off_box_ord<MODE, 64>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_,
          targs, itargid, coefs, coefh, hsq, hsgn, rmax2_,
          iatadr, istart, icnt, iatadrt, istartt, icntt, nside_,
          wtab, wptab, nintw_, slp, dlp);
      return;
    default:  // not listed: nothing is added
      return;
  }
}

// Adds at the target ipos the tabulated kernel of a table of nint
// intervals for one source, with the weights sw (single layer) and dw
// (double layer) and the unit normal (snx, sny, snz).  The targets are
// in box order, with their positions in slp and dlp in tout.
template <int MODE, int NORD>
inline void loc_pw_one(const double* tx,
                            const double* ty,
                            const double* tz,
                            const int64_t* tout,
                            const double* tab,
                            long long nint, double rbinscale,
                            double rmax2, long long ipos,
                            double sx, double sy, double sz,
                            double snx, double sny, double snz,
                            double sw, double dw,
                            double* slp, double* dlp) {
  const double dx = tx[ipos] - sx;
  const double dy = ty[ipos] - sy;
  const double dz = tz[ipos] - sz;
  const double r2 = dx*dx + dy*dy + dz*dz;
  if (r2 >= rmax2) return;

  const double uscal = r2*rbinscale;
  long long iint = static_cast<long long>(uscal);
  if (iint >= nint) iint = nint - 1;
  const double x = 2.0*(uscal - static_cast<double>(iint)) - 1.0;
  const long long ituse = tout[ipos];

  if constexpr (MODE == kSlp || MODE == kBoth) {
    const double val_s = eval_poly<NORD>(
        tab, nint, iint, 0, x);
    slp[ituse] += val_s*sw;
  }
  if constexpr (MODE == kDlp || MODE == kBoth) {
    const double val_d = eval_poly<NORD>(
        tab, nint, iint, 1, x);
    const double dot = snx*dx + sny*dy + snz*dz;
    dlp[ituse] += dot*val_d*dw;
  }
}

#if defined(__AVX2__)
// loc_pw_one at the four targets t0+it,...,t0+it+3.
template <int MODE, int NORD>
inline void loc_pw_four(const double* tx,
                              const double* ty,
                              const double* tz,
                              const int64_t* tout,
                              const double* tab,
                              long long nint,
                              double rbinscale,
                              double rmax2, long long t0,
                              long long it,
                              double sx, double sy, double sz,
                              double snx, double sny, double snz,
                              double sw, double dw,
                              double* slp, double* dlp) {
  const long long ipos = t0 + it;
  const __m256d txv = _mm256_loadu_pd(tx+ipos);
  const __m256d tyv = _mm256_loadu_pd(ty+ipos);
  const __m256d tzv = _mm256_loadu_pd(tz+ipos);
  const __m256d sxv = _mm256_set1_pd(sx);
  const __m256d syv = _mm256_set1_pd(sy);
  const __m256d szv = _mm256_set1_pd(sz);
  const __m256d dx = _mm256_sub_pd(txv, sxv);
  const __m256d dy = _mm256_sub_pd(tyv, syv);
  const __m256d dz = _mm256_sub_pd(tzv, szv);
  __m256d r2 = _mm256_mul_pd(dx, dx);
  r2 = _mm256_fmadd_pd(dy, dy, r2);
  r2 = _mm256_fmadd_pd(dz, dz, r2);

  const __m256d mask = _mm256_cmp_pd(r2, _mm256_set1_pd(rmax2),
                                     _CMP_LT_OQ);
  const int imask = _mm256_movemask_pd(mask);
  if (imask == 0) return;

  const __m256d uscal = _mm256_mul_pd(r2, _mm256_set1_pd(rbinscale));
  __m128i iint = _mm256_cvttpd_epi32(uscal);
  iint = _mm_min_epi32(iint, _mm_set1_epi32(
                       static_cast<int>(nint-1)));
  const __m256d iintd = _mm256_cvtepi32_pd(iint);
  const __m256d x = _mm256_sub_pd(
      _mm256_mul_pd(_mm256_sub_pd(uscal, iintd),
                    _mm256_set1_pd(2.0)),
      _mm256_set1_pd(1.0));

  alignas(32) double inc[4];
  if constexpr (MODE == kSlp || MODE == kBoth) {
    __m256d val_s = eval_poly_vec<NORD>(
        tab, nint, iint, 0, x);
    val_s = _mm256_mul_pd(val_s, _mm256_set1_pd(sw));
    val_s = _mm256_and_pd(val_s, mask);
    _mm256_store_pd(inc, val_s);
    if (imask & 1) slp[tout[ipos+0]] += inc[0];
    if (imask & 2) slp[tout[ipos+1]] += inc[1];
    if (imask & 4) slp[tout[ipos+2]] += inc[2];
    if (imask & 8) slp[tout[ipos+3]] += inc[3];
  }
  if constexpr (MODE == kDlp || MODE == kBoth) {
    __m256d val_d = eval_poly_vec<NORD>(
        tab, nint, iint, 1, x);
    __m256d dot = _mm256_mul_pd(_mm256_set1_pd(snx), dx);
    dot = _mm256_fmadd_pd(_mm256_set1_pd(sny), dy, dot);
    dot = _mm256_fmadd_pd(_mm256_set1_pd(snz), dz, dot);
    val_d = _mm256_mul_pd(val_d, dot);
    val_d = _mm256_mul_pd(val_d, _mm256_set1_pd(dw));
    val_d = _mm256_and_pd(val_d, mask);
    _mm256_store_pd(inc, val_d);
    if (imask & 1) dlp[tout[ipos+0]] += inc[0];
    if (imask & 2) dlp[tout[ipos+1]] += inc[1];
    if (imask & 4) dlp[tout[ipos+2]] += inc[2];
    if (imask & 8) dlp[tout[ipos+3]] += inc[3];
  }
}
#endif

// Box kernel of a tabulated radial kernel with a table of more than
// one interval: each source of a box is summed at the targets of the
// box and of its neighbors, four targets at a time.
template <int MODE, int NORD>
void loc_box_pw(const double* delta, const double* srcvals,
                    const double* srcwts,
                    const double* srcsig_s,
                    const double* srcsig_d,
                    const int64_t* ntarg_,
                    const double* targs,
                    const int64_t* itargid,
                    const double* rmax2_,
                    const int64_t* iatadr,
                    const int64_t* istart,
                    const int64_t* icnt,
                    const int64_t* iatadrt,
                    const int64_t* istartt,
                    const int64_t* icntt,
                    const int64_t* nside_,
                    const double* tab,
                    const int64_t* nint_,
                    const double* smax_,
                    double* slp, double* dlp) {
  const long long nside = *nside_;
  const long long nboxes = nside*nside*nside;
  const long long ntarg = *ntarg_;
  const long long nint = *nint_;
  const double del = *delta;
  const double rmax2 = *rmax2_;
  const double rbinscale = nint/((*smax_)*(*smax_)*del*del);
  const double fac_s = 1.0/del;
  const double fac_d = 1.0/(del*del*del);

  static thread_local std::vector<double> tx;
  static thread_local std::vector<double> ty;
  static thread_local std::vector<double> tz;
  static thread_local std::vector<int64_t> tout;
  tx.resize(ntarg);
  ty.resize(ntarg);
  tz.resize(ntarg);
  tout.resize(ntarg);

  for (long long ib = 1; ib <= nboxes; ++ib) {
    const long long ntbox = icntt[ib-1];
    const long long t0 = istartt[ib-1] - 1;
    for (long long it = 0; it < ntbox; ++it) {
      const long long ipos = t0 + it;
      const long long itarg = iatadrt[ipos] - 1;
      tx[ipos] = targs[3*itarg+0];
      ty[ipos] = targs[3*itarg+1];
      tz[ipos] = targs[3*itarg+2];
      tout[ipos] = itargid[itarg] - 1;
    }
  }

  const double* txp = tx.data();
  const double* typ = ty.data();
  const double* tzp = tz.data();
  const int64_t* toutp = tout.data();

  for (long long isbox = 1; isbox <= nboxes; ++isbox) {
    const long long nsrc_box = icnt[isbox-1];
    if (nsrc_box <= 0) continue;

    long long ix, iy, iz;
    box_ijk(isbox, nside, ix, iy, iz);
    const long long ix0 = ix > 0 ? ix-1 : ix;
    const long long iy0 = iy > 0 ? iy-1 : iy;
    const long long iz0 = iz > 0 ? iz-1 : iz;
    const long long ix1 = ix+1 < nside ? ix+1 : ix;
    const long long iy1 = iy+1 < nside ? iy+1 : iy;
    const long long iz1 = iz+1 < nside ? iz+1 : iz;

    for (long long js = 0; js < nsrc_box; ++js) {
      const long long jsrc = iatadr[istart[isbox-1]-1+js] - 1;
      const double sx = srcvals[12*jsrc+0];
      const double sy = srcvals[12*jsrc+1];
      const double sz = srcvals[12*jsrc+2];
      const double sw = fac_s*srcsig_s[jsrc]*srcwts[jsrc];
      const double dw = fac_d*srcsig_d[jsrc]*srcwts[jsrc];
      const double snx = srcvals[12*jsrc+9];
      const double sny = srcvals[12*jsrc+10];
      const double snz = srcvals[12*jsrc+11];

      for (long long kz = iz0; kz <= iz1; ++kz) {
        for (long long ky = iy0; ky <= iy1; ++ky) {
          for (long long kx = ix0; kx <= ix1; ++kx) {
            const long long itbox = box_id(kx, ky, kz, nside);
            const long long ntbox = icntt[itbox-1];
            const long long t0 = istartt[itbox-1] - 1;
            long long it = 0;
#if defined(__AVX2__)
            for (; it+3 < ntbox; it += 4) {
              loc_pw_four<MODE, NORD>(
                  txp, typ, tzp, toutp, tab, nint,
                  rbinscale, rmax2, t0, it, sx, sy, sz,
                  snx, sny, snz, sw, dw, slp, dlp);
            }
#endif
            for (; it < ntbox; ++it) {
              loc_pw_one<MODE, NORD>(
                  txp, typ, tzp, toutp, tab, nint,
                  rbinscale, rmax2, t0+it, sx, sy, sz,
                  snx, sny, snz, sw, dw, slp, dlp);
            }
          }
        }
      }
    }
  }
}

// Adds at the target ipos the tabulated kernel of a table of one
// interval, summed over the sources of one box.
template <int MODE, int NORD>
inline void loc_poly_one(const double* srcvals,
                                         const double* srcwts,
                                         const double* srcsig_s,
                                         const double* srcsig_d,
                                         const int64_t* iatadr,
                                         long long sstart,
                                         long long nsrc_box,
                                         const double* tx,
                                         const double* ty,
                                         const double* tz,
                                         const int64_t* tout,
                                         const double* tab,
                                         long long nint,
                                         double rbinscale,
                                         double rmax2,
                                         double fac_s,
                                         double fac_d,
                                         long long ipos,
                                         double* slp,
                                         double* dlp) {
  const double tx0 = tx[ipos];
  const double ty0 = ty[ipos];
  const double tz0 = tz[ipos];
  double acc_s = 0.0;
  double acc_d = 0.0;

  for (long long js = 0; js < nsrc_box; ++js) {
    const long long jsrc = iatadr[sstart+js] - 1;
    const double sx = srcvals[12*jsrc+0];
    const double sy = srcvals[12*jsrc+1];
    const double sz = srcvals[12*jsrc+2];
    const double dx = tx0 - sx;
    const double dy = ty0 - sy;
    const double dz = tz0 - sz;
    const double r2 = dx*dx + dy*dy + dz*dz;
    if (r2 >= rmax2) continue;

    const double x = 2.0*r2*rbinscale - 1.0;
    if constexpr (MODE == kSlp || MODE == kBoth) {
      const double sw = fac_s*srcsig_s[jsrc]*srcwts[jsrc];
      const double val_s = eval_poly_global<NORD>(
          tab, nint, 0, x);
      acc_s += val_s*sw;
    }
    if constexpr (MODE == kDlp || MODE == kBoth) {
      const double dw = fac_d*srcsig_d[jsrc]*srcwts[jsrc];
      const double snx = srcvals[12*jsrc+9];
      const double sny = srcvals[12*jsrc+10];
      const double snz = srcvals[12*jsrc+11];
      const double dot = snx*dx + sny*dy + snz*dz;
      const double val_d = eval_poly_global<NORD>(
          tab, nint, 1, x);
      acc_d += dot*val_d*dw;
    }
  }

  const long long ituse = tout[ipos];
  if constexpr (MODE == kSlp || MODE == kBoth) slp[ituse] += acc_s;
  if constexpr (MODE == kDlp || MODE == kBoth) dlp[ituse] += acc_d;
}

#if defined(__AVX2__)
// loc_poly_one at the four targets t0+it,...,t0+it+3.
template <int MODE, int NORD>
inline void loc_poly_four(const double* srcvals,
                                           const double* srcwts,
                                           const double* srcsig_s,
                                           const double* srcsig_d,
                                           const int64_t* iatadr,
                                           long long sstart,
                                           long long nsrc_box,
                                           const double* tx,
                                           const double* ty,
                                           const double* tz,
                                           const int64_t* tout,
                                           const double* tab,
                                           long long nint,
                                           double rbinscale,
                                           double rmax2,
                                           double fac_s,
                                           double fac_d,
                                           long long t0,
                                           long long it,
                                           double* slp,
                                           double* dlp) {
  const long long ipos = t0 + it;
  const __m256d txv = _mm256_loadu_pd(tx+ipos);
  const __m256d tyv = _mm256_loadu_pd(ty+ipos);
  const __m256d tzv = _mm256_loadu_pd(tz+ipos);
  const __m256d rmax2v = _mm256_set1_pd(rmax2);
  const __m256d rbinscalev = _mm256_set1_pd(rbinscale);
  __m256d acc_s = _mm256_setzero_pd();
  __m256d acc_d = _mm256_setzero_pd();

  for (long long js = 0; js < nsrc_box; ++js) {
    const long long jsrc = iatadr[sstart+js] - 1;
    const __m256d sxv = _mm256_set1_pd(srcvals[12*jsrc+0]);
    const __m256d syv = _mm256_set1_pd(srcvals[12*jsrc+1]);
    const __m256d szv = _mm256_set1_pd(srcvals[12*jsrc+2]);
    const __m256d dx = _mm256_sub_pd(txv, sxv);
    const __m256d dy = _mm256_sub_pd(tyv, syv);
    const __m256d dz = _mm256_sub_pd(tzv, szv);
    __m256d r2 = _mm256_mul_pd(dx, dx);
    r2 = _mm256_fmadd_pd(dy, dy, r2);
    r2 = _mm256_fmadd_pd(dz, dz, r2);

    const __m256d mask = _mm256_cmp_pd(r2, rmax2v, _CMP_LT_OQ);
    if (_mm256_movemask_pd(mask) == 0) continue;

    const __m256d uscal = _mm256_mul_pd(r2, rbinscalev);
    const __m256d x = _mm256_sub_pd(
        _mm256_mul_pd(uscal, _mm256_set1_pd(2.0)),
        _mm256_set1_pd(1.0));
    if constexpr (MODE == kSlp || MODE == kBoth) {
      const __m256d swv = _mm256_set1_pd(
          fac_s*srcsig_s[jsrc]*srcwts[jsrc]);
      __m256d val_s = eval_poly_global_vec<NORD>(
          tab, nint, 0, x);
      val_s = _mm256_mul_pd(val_s, swv);
      val_s = _mm256_and_pd(val_s, mask);
      acc_s = _mm256_add_pd(acc_s, val_s);
    }
    if constexpr (MODE == kDlp || MODE == kBoth) {
      __m256d dot = _mm256_mul_pd(
          _mm256_set1_pd(srcvals[12*jsrc+9]), dx);
      dot = _mm256_fmadd_pd(_mm256_set1_pd(srcvals[12*jsrc+10]),
                            dy, dot);
      dot = _mm256_fmadd_pd(_mm256_set1_pd(srcvals[12*jsrc+11]),
                            dz, dot);
      const __m256d dwv = _mm256_set1_pd(
          fac_d*srcsig_d[jsrc]*srcwts[jsrc]);
      __m256d val_d = eval_poly_global_vec<NORD>(
          tab, nint, 1, x);
      val_d = _mm256_mul_pd(val_d, dot);
      val_d = _mm256_mul_pd(val_d, dwv);
      val_d = _mm256_and_pd(val_d, mask);
      acc_d = _mm256_add_pd(acc_d, val_d);
    }
  }

  alignas(32) double inc[4];
  if constexpr (MODE == kSlp || MODE == kBoth) {
    _mm256_store_pd(inc, acc_s);
    slp[tout[ipos+0]] += inc[0];
    slp[tout[ipos+1]] += inc[1];
    slp[tout[ipos+2]] += inc[2];
    slp[tout[ipos+3]] += inc[3];
  }
  if constexpr (MODE == kDlp || MODE == kBoth) {
    _mm256_store_pd(inc, acc_d);
    dlp[tout[ipos+0]] += inc[0];
    dlp[tout[ipos+1]] += inc[1];
    dlp[tout[ipos+2]] += inc[2];
    dlp[tout[ipos+3]] += inc[3];
  }
}
#endif

// Box kernel of a tabulated radial kernel with a table of one
// interval: the sources of a box are summed at the targets of the box
// and of its neighbors, four targets at a time.
template <int MODE, int NORD>
void loc_box_poly(const double* delta,
                                 const double* srcvals,
                                 const double* srcwts,
                                 const double* srcsig_s,
                                 const double* srcsig_d,
                                 const int64_t* ntarg_,
                                 const double* targs,
                                 const int64_t* itargid,
                                 const double* rmax2_,
                                 const int64_t* iatadr,
                                 const int64_t* istart,
                                 const int64_t* icnt,
                                 const int64_t* iatadrt,
                                 const int64_t* istartt,
                                 const int64_t* icntt,
                                 const int64_t* nside_,
                                 const double* tab,
                                 const int64_t* nint_,
                                 const double* smax_,
                                 double* slp, double* dlp) {
  const long long nside = *nside_;
  const long long nboxes = nside*nside*nside;
  const long long ntarg = *ntarg_;
  const long long nint = *nint_;
  const double del = *delta;
  const double rmax2 = *rmax2_;
  const double rbinscale = nint/((*smax_)*(*smax_)*del*del);
  const double fac_s = 1.0/del;
  const double fac_d = 1.0/(del*del*del);

  static thread_local std::vector<double> tx;
  static thread_local std::vector<double> ty;
  static thread_local std::vector<double> tz;
  static thread_local std::vector<int64_t> tout;
  tx.resize(ntarg);
  ty.resize(ntarg);
  tz.resize(ntarg);
  tout.resize(ntarg);

  for (long long ib = 1; ib <= nboxes; ++ib) {
    const long long ntbox = icntt[ib-1];
    const long long t0 = istartt[ib-1] - 1;
    for (long long it = 0; it < ntbox; ++it) {
      const long long ipos = t0 + it;
      const long long itarg = iatadrt[ipos] - 1;
      tx[ipos] = targs[3*itarg+0];
      ty[ipos] = targs[3*itarg+1];
      tz[ipos] = targs[3*itarg+2];
      tout[ipos] = itargid[itarg] - 1;
    }
  }

  const double* txp = tx.data();
  const double* typ = ty.data();
  const double* tzp = tz.data();
  const int64_t* toutp = tout.data();

  for (long long isbox = 1; isbox <= nboxes; ++isbox) {
    const long long nsrc_box = icnt[isbox-1];
    if (nsrc_box <= 0) continue;
    const long long sstart = istart[isbox-1] - 1;

    long long ix, iy, iz;
    box_ijk(isbox, nside, ix, iy, iz);
    const long long ix0 = ix > 0 ? ix-1 : ix;
    const long long iy0 = iy > 0 ? iy-1 : iy;
    const long long iz0 = iz > 0 ? iz-1 : iz;
    const long long ix1 = ix+1 < nside ? ix+1 : ix;
    const long long iy1 = iy+1 < nside ? iy+1 : iy;
    const long long iz1 = iz+1 < nside ? iz+1 : iz;

    for (long long kz = iz0; kz <= iz1; ++kz) {
      for (long long ky = iy0; ky <= iy1; ++ky) {
        for (long long kx = ix0; kx <= ix1; ++kx) {
          const long long itbox = box_id(kx, ky, kz, nside);
          const long long ntbox = icntt[itbox-1];
          if (ntbox <= 0) continue;
          const long long t0 = istartt[itbox-1] - 1;
          long long it = 0;
#if defined(__AVX2__)
          for (; it+3 < ntbox; it += 4) {
            loc_poly_four<MODE, NORD>(
                srcvals, srcwts, srcsig_s, srcsig_d, iatadr,
                sstart, nsrc_box, txp, typ, tzp, toutp, tab,
                nint, rbinscale, rmax2, fac_s, fac_d, t0, it,
                slp, dlp);
          }
#endif
          for (; it < ntbox; ++it) {
            loc_poly_one<MODE, NORD>(
                srcvals, srcwts, srcsig_s, srcsig_d, iatadr,
                sstart, nsrc_box, txp, typ, tzp, toutp, tab,
                nint, rbinscale, rmax2, fac_s, fac_d, t0+it,
                slp, dlp);
          }
        }
      }
    }
  }
}

// Box kernel of a tabulated radial kernel: loc_box_poly for a table of
// one interval and loc_box_pw otherwise.
template <int MODE, int NORD>
void loc_box(const double* delta, const double* srcvals,
                       const double* srcwts,
                       const double* srcsig_s,
                       const double* srcsig_d,
                       const int64_t* ntarg_,
                       const double* targs,
                       const int64_t* itargid,
                       const double* rmax2_,
                       const int64_t* iatadr,
                       const int64_t* istart,
                       const int64_t* icnt,
                       const int64_t* iatadrt,
                       const int64_t* istartt,
                       const int64_t* icntt,
                       const int64_t* nside_,
                       const double* tab,
                       const int64_t* nint_,
                       const double* smax_,
                       double* slp, double* dlp) {
  if (*nint_ == 1) {
    loc_box_poly<MODE, NORD>(
        delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_, targs,
        itargid, rmax2_, iatadr, istart, icnt, iatadrt, istartt,
        icntt, nside_, tab, nint_, smax_, slp, dlp);
  } else {
    loc_box_pw<MODE, NORD>(
        delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_, targs,
        itargid, rmax2_, iatadr, istart, icnt, iatadrt, istartt,
        icntt, nside_, tab, nint_, smax_, slp, dlp);
  }
}

// loc_box for the table order *nord_; adds nothing for an order that is
// not listed.  The cases are the orders listed in l3d_loc_box.
template <int MODE>
void loc_box_nord(const double* delta, const double* srcvals,
                   const double* srcwts,
                   const double* srcsig_s,
                   const double* srcsig_d,
                   const int64_t* ntarg_,
                   const double* targs,
                   const int64_t* itargid,
                   const double* rmax2_,
                   const int64_t* iatadr,
                   const int64_t* istart,
                   const int64_t* icnt,
                   const int64_t* iatadrt,
                   const int64_t* istartt,
                   const int64_t* icntt,
                   const int64_t* nside_,
                   const double* tab,
                   const int64_t* nord_,
                   const int64_t* nint_,
                   const double* smax_,
                   double* slp, double* dlp) {
  switch (*nord_) {
    case 3:
      loc_box<MODE, 3>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_, targs,
          itargid, rmax2_, iatadr, istart, icnt, iatadrt, istartt,
          icntt, nside_, tab, nint_, smax_, slp, dlp);
      return;
    case 4:
      loc_box<MODE, 4>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_, targs,
          itargid, rmax2_, iatadr, istart, icnt, iatadrt, istartt,
          icntt, nside_, tab, nint_, smax_, slp, dlp);
      return;
    case 5:
      loc_box<MODE, 5>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_, targs,
          itargid, rmax2_, iatadr, istart, icnt, iatadrt, istartt,
          icntt, nside_, tab, nint_, smax_, slp, dlp);
      return;
    case 7:
      loc_box<MODE, 7>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_, targs,
          itargid, rmax2_, iatadr, istart, icnt, iatadrt, istartt,
          icntt, nside_, tab, nint_, smax_, slp, dlp);
      return;
    case 11:
      loc_box<MODE, 11>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_, targs,
          itargid, rmax2_, iatadr, istart, icnt, iatadrt, istartt,
          icntt, nside_, tab, nint_, smax_, slp, dlp);
      return;
    case 13:
      loc_box<MODE, 13>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_, targs,
          itargid, rmax2_, iatadr, istart, icnt, iatadrt, istartt,
          icntt, nside_, tab, nint_, smax_, slp, dlp);
      return;
    case 16:
      loc_box<MODE, 16>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_, targs,
          itargid, rmax2_, iatadr, istart, icnt, iatadrt, istartt,
          icntt, nside_, tab, nint_, smax_, slp, dlp);
      return;
    case 21:
      loc_box<MODE, 21>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_, targs,
          itargid, rmax2_, iatadr, istart, icnt, iatadrt, istartt,
          icntt, nside_, tab, nint_, smax_, slp, dlp);
      return;
    case 24:
      loc_box<MODE, 24>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_, targs,
          itargid, rmax2_, iatadr, istart, icnt, iatadrt, istartt,
          icntt, nside_, tab, nint_, smax_, slp, dlp);
      return;
    case 32:
      loc_box<MODE, 32>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_, targs,
          itargid, rmax2_, iatadr, istart, icnt, iatadrt, istartt,
          icntt, nside_, tab, nint_, smax_, slp, dlp);
      return;
    case 36:
      loc_box<MODE, 36>(
          delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_, targs,
          itargid, rmax2_, iatadr, istart, icnt, iatadrt, istartt,
          icntt, nside_, tab, nint_, smax_, slp, dlp);
      return;
    default:  // not listed: nothing is added
      return;
  }
}

// Per-target kernels.  The sources are sorted into cells of side
// rc/kCellsPerCutoff, x varying fastest, so that each row of cells along
// x is contiguous.  For each target, the cells of a row that meet the
// ball of radius rc form one interval, found from the distance of the
// row to the target, and only the sources in those intervals are
// examined: about 1.4 pairs per pair within the cutoff with three cells
// per cutoff.  The rows cost a fixed amount per target, which the box
// kernel shares among four targets; the per-target kernels are used for
// the orders 16 and above, at which they are about as fast or faster.
constexpr long long kCellsPerCutoff = 3;

// Sources sorted into the n[0]*n[1]*n[2] cells of side cs from the
// corner org, x varying fastest: the sources of cell c are
// cstart[c],...,cstart[c+1]-1 of the arrays of their coordinates (x, y,
// z), single layer weights (ws), double layer weights (wd), and unit
// normals times the double layer weights (wdx, wdy, wdz).  The arrays
// are padded with eight entries far from every target.
struct SortedSources {
  double org[3];
  double cs;
  long long n[3];
  std::vector<int64_t> cstart;
  std::vector<double> x, y, z, ws, wd, wdx, wdy, wdz;
};

// Sorts the sources into cells of side rc/kcell, enlarged by factors of
// 1.25 until there are at most max(64, 8 nsrc) cells, with the weights
// fac_s srcsig_s srcwts (if do_s) and fac_d srcsig_d srcwts (if do_d).
inline void sort_sources_into_cells(const double* srcvals,
                                    const double* srcwts,
                                    const double* srcsig_s,
                                    const double* srcsig_d,
                                    long long nsrc, double rc,
                                    long long kcell, double fac_s,
                                    double fac_d, bool do_s, bool do_d,
                                    SortedSources& g) {
  double lo[3], hi[3];
  for (int k = 0; k < 3; ++k) {
    lo[k] = std::numeric_limits<double>::infinity();
    hi[k] = -std::numeric_limits<double>::infinity();
  }
  for (long long j = 0; j < nsrc; ++j) {
    for (int k = 0; k < 3; ++k) {
      lo[k] = std::min(lo[k], srcvals[12*j+k]);
      hi[k] = std::max(hi[k], srcvals[12*j+k]);
    }
  }
  double cs = rc/static_cast<double>(kcell);
  const double maxcells = std::max(64.0, 8.0*static_cast<double>(nsrc));
  for (;;) {
    double ncell = 1.0;
    for (int k = 0; k < 3; ++k) {
      g.n[k] = static_cast<long long>((hi[k]-lo[k])/cs) + 1;
      ncell *= static_cast<double>(g.n[k]);
    }
    if (ncell <= maxcells) break;
    cs *= 1.25;
  }
  g.cs = cs;
  for (int k = 0; k < 3; ++k) g.org[k] = lo[k];
  const long long ncell = g.n[0]*g.n[1]*g.n[2];
  static thread_local std::vector<int64_t> icell;
  icell.resize(nsrc);
  g.cstart.assign(ncell+1, 0);
  const double csinv = 1.0/cs;
  for (long long j = 0; j < nsrc; ++j) {
    long long ic[3];
    for (int k = 0; k < 3; ++k) {
      ic[k] = static_cast<long long>((srcvals[12*j+k]-lo[k])*csinv);
      if (ic[k] >= g.n[k]) ic[k] = g.n[k]-1;
    }
    icell[j] = ic[0] + g.n[0]*(ic[1] + g.n[1]*ic[2]);
    ++g.cstart[icell[j]+1];
  }
  for (long long c = 0; c < ncell; ++c) g.cstart[c+1] += g.cstart[c];
  static thread_local std::vector<int64_t> fill;
  fill.assign(g.cstart.begin(), g.cstart.end()-1);
  const long long npad = nsrc + 8;
  g.x.assign(npad, 1.0e100);
  g.y.assign(npad, 1.0e100);
  g.z.assign(npad, 1.0e100);
  g.ws.assign(do_s ? npad : 0, 0.0);
  g.wd.assign(do_d ? npad : 0, 0.0);
  g.wdx.assign(do_d ? npad : 0, 0.0);
  g.wdy.assign(do_d ? npad : 0, 0.0);
  g.wdz.assign(do_d ? npad : 0, 0.0);
  for (long long j = 0; j < nsrc; ++j) {
    const long long p = fill[icell[j]]++;
    g.x[p] = srcvals[12*j+0];
    g.y[p] = srcvals[12*j+1];
    g.z[p] = srcvals[12*j+2];
    if (do_s) g.ws[p] = fac_s*srcsig_s[j]*srcwts[j];
    if (do_d) {
      const double dw = fac_d*srcsig_d[j]*srcwts[j];
      g.wd[p] = dw;
      g.wdx[p] = dw*srcvals[12*j+9];
      g.wdy[p] = dw*srcvals[12*j+10];
      g.wdz[p] = dw*srcvals[12*j+11];
    }
  }
}

// Calls f(j0, j1) for each interval of sorted sources whose cells meet the
// ball of radius rc about (tx, ty, tz).
template <class F>
inline void for_each_row_interval(const SortedSources& g, double tx,
                                  double ty, double tz, double rc,
                                  F&& f) {
  const double cs = g.cs;
  const double csinv = 1.0/cs;
  const double rc2 = rc*rc;
  const long long n0 = g.n[0], n1 = g.n[1], n2 = g.n[2];
  long long iz0 = static_cast<long long>(std::floor((tz-rc-g.org[2])*csinv));
  long long iz1 = static_cast<long long>(std::floor((tz+rc-g.org[2])*csinv));
  long long iy0 = static_cast<long long>(std::floor((ty-rc-g.org[1])*csinv));
  long long iy1 = static_cast<long long>(std::floor((ty+rc-g.org[1])*csinv));
  iz0 = std::max(iz0, 0LL);
  iz1 = std::min(iz1, n2-1);
  iy0 = std::max(iy0, 0LL);
  iy1 = std::min(iy1, n1-1);
  for (long long iz = iz0; iz <= iz1; ++iz) {
    const double zl = g.org[2] + static_cast<double>(iz)*cs;
    const double dz = std::max(0.0, std::max(zl-tz, tz-zl-cs));
    const double rz = rc2 - dz*dz;
    if (rz <= 0.0) continue;
    for (long long iy = iy0; iy <= iy1; ++iy) {
      const long long row = n0*(iy + n1*iz);
      if (g.cstart[row] == g.cstart[row+n0]) continue;
      const double yl = g.org[1] + static_cast<double>(iy)*cs;
      const double dy = std::max(0.0, std::max(yl-ty, ty-yl-cs));
      const double rem = rz - dy*dy;
      if (rem <= 0.0) continue;
      const double ext = std::sqrt(rem);
      long long ix0 = static_cast<long long>(
          std::floor((tx-ext-g.org[0])*csinv));
      long long ix1 = static_cast<long long>(
          std::floor((tx+ext-g.org[0])*csinv));
      ix0 = std::max(ix0, 0LL);
      ix1 = std::min(ix1, n0-1);
      if (ix0 > ix1) continue;
      const long long j0 = g.cstart[row+ix0];
      const long long j1 = g.cstart[row+ix1+1];
      if (j1 > j0) f(j0, j1);
    }
  }
}

#if defined(__AVX2__)
// From order 27 on, the polynomial is split into four chunks of
// L = ceil(NORD/4) coefficients, p(x) = q0 + y q1 + y^2 q2 + y^3 q3 with
// y = x^L, so that four short Horner chains replace one long one; below
// order 27 the single chain is as fast.  The Horner loops are unrolled
// completely (#pragma GCC unroll), since a partial unrolling slows some
// orders down.
//
// x^L by repeated squaring.
template <int L>
inline __m256d pow_l(__m256d x) {
  if constexpr (L == 1) {
    return x;
  } else if constexpr (L % 2 == 0) {
    const __m256d h = pow_l<L/2>(x);
    return _mm256_mul_pd(h, h);
  } else {
    return _mm256_mul_pd(pow_l<L-1>(x), x);
  }
}

// Horner's rule for sum_{i=LO}^{HI-1} p[i] x^(i-LO).
template <int LO, int HI>
inline __m256d horner_range(const double* p, __m256d x) {
  __m256d v = _mm256_set1_pd(p[HI-1]);
#pragma GCC unroll 64
  for (int i = HI-2; i >= LO; --i) {
    v = _mm256_fmadd_pd(v, x, _mm256_set1_pd(p[i]));
  }
  return v;
}

// Horner's rule for the NORD coefficients p at x, in four chunks for
// NORD >= 27.
template <int NORD>
inline __m256d horner_one(const double* p, __m256d x) {
  if constexpr (NORD < 27) {
    return horner_range<0, NORD>(p, x);
  } else {
    constexpr int L = (NORD+3)/4;
    const __m256d y = pow_l<L>(x);
    const __m256d q0 = horner_range<0, L>(p, x);
    const __m256d q1 = horner_range<L, 2*L>(p, x);
    const __m256d q2 = horner_range<2*L, 3*L>(p, x);
    const __m256d q3 = horner_range<3*L, NORD>(p, x);
    __m256d v = _mm256_fmadd_pd(q3, y, q2);
    v = _mm256_fmadd_pd(v, y, q1);
    return _mm256_fmadd_pd(v, y, q0);
  }
}

// horner_one at the two sets of points x0 and x1.
template <int NORD>
inline void horner_two(const double* p, __m256d x0, __m256d x1,
                       __m256d& v0, __m256d& v1) {
  if constexpr (NORD < 27) {
    v0 = _mm256_set1_pd(p[NORD-1]);
    v1 = v0;
#pragma GCC unroll 64
    for (int i = NORD-2; i >= 0; --i) {
      const __m256d c = _mm256_set1_pd(p[i]);
      v0 = _mm256_fmadd_pd(v0, x0, c);
      v1 = _mm256_fmadd_pd(v1, x1, c);
    }
  } else {
    v0 = horner_one<NORD>(p, x0);
    v1 = horner_one<NORD>(p, x1);
  }
}

// Per-target kernel of a tabulated radial kernel with a table of one
// interval: for each target, the sorted sources in the cells that meet
// its ball of radius rc, eight and then four at a time.  The table is a
// polynomial in x = scale2 r^2 - 1, scale2 = 2/rc^2.
template <int MODE, int NORD>
void loc_targ(const SortedSources& g, long long ntarg,
                            const double* targs, const int64_t* itargid,
                            double rc, const double* ptab_s,
                            const double* ptab_d, double scale2,
                            double* slp, double* dlp) {
  const double rc2 = rc*rc;
  const __m256d rc2v = _mm256_set1_pd(rc2);
  const __m256d scale2v = _mm256_set1_pd(scale2);
  const __m256d onev = _mm256_set1_pd(1.0);
  const __m256d iota = _mm256_set_pd(3.0, 2.0, 1.0, 0.0);
  const double* xs = g.x.data();
  const double* ys = g.y.data();
  const double* zs = g.z.data();
  const double* ws = g.ws.data();
  const double* wdx = g.wdx.data();
  const double* wdy = g.wdy.data();
  const double* wdz = g.wdz.data();
  for (long long it = 0; it < ntarg; ++it) {
    const double tx = targs[3*it+0];
    const double ty = targs[3*it+1];
    const double tz = targs[3*it+2];
    const __m256d txv = _mm256_set1_pd(tx);
    const __m256d tyv = _mm256_set1_pd(ty);
    const __m256d tzv = _mm256_set1_pd(tz);
    __m256d acc_s = _mm256_setzero_pd();
    __m256d acc_d = _mm256_setzero_pd();
    for_each_row_interval(g, tx, ty, tz, rc,
        [&](long long j0, long long j1) {
      long long j = j0;
      for (; j+8 <= j1; j += 8) {
        const __m256d dx0 = _mm256_sub_pd(txv, _mm256_loadu_pd(xs+j));
        const __m256d dy0 = _mm256_sub_pd(tyv, _mm256_loadu_pd(ys+j));
        const __m256d dz0 = _mm256_sub_pd(tzv, _mm256_loadu_pd(zs+j));
        const __m256d dx1 = _mm256_sub_pd(txv, _mm256_loadu_pd(xs+j+4));
        const __m256d dy1 = _mm256_sub_pd(tyv, _mm256_loadu_pd(ys+j+4));
        const __m256d dz1 = _mm256_sub_pd(tzv, _mm256_loadu_pd(zs+j+4));
        __m256d r20 = _mm256_mul_pd(dx0, dx0);
        r20 = _mm256_fmadd_pd(dy0, dy0, r20);
        r20 = _mm256_fmadd_pd(dz0, dz0, r20);
        __m256d r21 = _mm256_mul_pd(dx1, dx1);
        r21 = _mm256_fmadd_pd(dy1, dy1, r21);
        r21 = _mm256_fmadd_pd(dz1, dz1, r21);
        const __m256d m0 = _mm256_cmp_pd(r20, rc2v, _CMP_LT_OQ);
        const __m256d m1 = _mm256_cmp_pd(r21, rc2v, _CMP_LT_OQ);
        if (_mm256_movemask_pd(_mm256_or_pd(m0, m1)) == 0) continue;
        const __m256d x0 = _mm256_fmsub_pd(r20, scale2v, onev);
        const __m256d x1 = _mm256_fmsub_pd(r21, scale2v, onev);
        if constexpr (MODE == kSlp || MODE == kBoth) {
          __m256d v0, v1;
          horner_two<NORD>(ptab_s, x0, x1, v0, v1);
          v0 = _mm256_mul_pd(v0, _mm256_loadu_pd(ws+j));
          v1 = _mm256_mul_pd(v1, _mm256_loadu_pd(ws+j+4));
          acc_s = _mm256_add_pd(acc_s, _mm256_and_pd(v0, m0));
          acc_s = _mm256_add_pd(acc_s, _mm256_and_pd(v1, m1));
        }
        if constexpr (MODE == kDlp || MODE == kBoth) {
          __m256d v0, v1;
          horner_two<NORD>(ptab_d, x0, x1, v0, v1);
          __m256d d0 = _mm256_mul_pd(_mm256_loadu_pd(wdx+j), dx0);
          d0 = _mm256_fmadd_pd(_mm256_loadu_pd(wdy+j), dy0, d0);
          d0 = _mm256_fmadd_pd(_mm256_loadu_pd(wdz+j), dz0, d0);
          __m256d d1 = _mm256_mul_pd(_mm256_loadu_pd(wdx+j+4), dx1);
          d1 = _mm256_fmadd_pd(_mm256_loadu_pd(wdy+j+4), dy1, d1);
          d1 = _mm256_fmadd_pd(_mm256_loadu_pd(wdz+j+4), dz1, d1);
          v0 = _mm256_mul_pd(v0, d0);
          v1 = _mm256_mul_pd(v1, d1);
          acc_d = _mm256_add_pd(acc_d, _mm256_and_pd(v0, m0));
          acc_d = _mm256_add_pd(acc_d, _mm256_and_pd(v1, m1));
        }
      }
      const __m256d j1v = _mm256_set1_pd(static_cast<double>(j1));
      for (; j < j1; j += 4) {
        const __m256d dx = _mm256_sub_pd(txv, _mm256_loadu_pd(xs+j));
        const __m256d dy = _mm256_sub_pd(tyv, _mm256_loadu_pd(ys+j));
        const __m256d dz = _mm256_sub_pd(tzv, _mm256_loadu_pd(zs+j));
        __m256d r2 = _mm256_mul_pd(dx, dx);
        r2 = _mm256_fmadd_pd(dy, dy, r2);
        r2 = _mm256_fmadd_pd(dz, dz, r2);
        const __m256d jv = _mm256_add_pd(
            _mm256_set1_pd(static_cast<double>(j)), iota);
        const __m256d m = _mm256_and_pd(
            _mm256_cmp_pd(r2, rc2v, _CMP_LT_OQ),
            _mm256_cmp_pd(jv, j1v, _CMP_LT_OQ));
        if (_mm256_movemask_pd(m) == 0) continue;
        const __m256d x = _mm256_fmsub_pd(r2, scale2v, onev);
        if constexpr (MODE == kSlp || MODE == kBoth) {
          __m256d v = horner_one<NORD>(ptab_s, x);
          v = _mm256_mul_pd(v, _mm256_loadu_pd(ws+j));
          acc_s = _mm256_add_pd(acc_s, _mm256_and_pd(v, m));
        }
        if constexpr (MODE == kDlp || MODE == kBoth) {
          __m256d v = horner_one<NORD>(ptab_d, x);
          __m256d d = _mm256_mul_pd(_mm256_loadu_pd(wdx+j), dx);
          d = _mm256_fmadd_pd(_mm256_loadu_pd(wdy+j), dy, d);
          d = _mm256_fmadd_pd(_mm256_loadu_pd(wdz+j), dz, d);
          v = _mm256_mul_pd(v, d);
          acc_d = _mm256_add_pd(acc_d, _mm256_and_pd(v, m));
        }
      }
    });
    const long long out = itargid[it] - 1;
    alignas(32) double a[4];
    if constexpr (MODE == kSlp || MODE == kBoth) {
      _mm256_store_pd(a, acc_s);
      slp[out] += (a[0]+a[1]) + (a[2]+a[3]);
    }
    if constexpr (MODE == kDlp || MODE == kBoth) {
      _mm256_store_pd(a, acc_d);
      dlp[out] += (a[0]+a[1]) + (a[2]+a[3]);
    }
  }
}
#endif

#if defined(__AVX2__)
// loc_targ for the table order nord; returns false for an order that is
// not listed.
template <int MODE>
bool loc_targ_nord(long long nord, const SortedSources& g,
                            long long ntarg, const double* targs,
                            const int64_t* itargid, double rc,
                            const double* ptab_s, const double* ptab_d,
                            double scale2, double* slp, double* dlp) {
  switch (nord) {
#define LOC_TARG_CASE(N) \
    case N: \
      loc_targ<MODE, N>(g, ntarg, targs, itargid, rc, \
          ptab_s, ptab_d, scale2, slp, dlp); \
      return true;
    LOC_TARG_CASE(16)
    LOC_TARG_CASE(18)
    LOC_TARG_CASE(20)
    LOC_TARG_CASE(21)
    LOC_TARG_CASE(23)
    LOC_TARG_CASE(24)
    LOC_TARG_CASE(27)
    LOC_TARG_CASE(28)
    LOC_TARG_CASE(30)
    LOC_TARG_CASE(32)
    LOC_TARG_CASE(33)
    LOC_TARG_CASE(36)
#undef LOC_TARG_CASE
    default:
      return false;
  }
}
#endif

// Adds the sums of l3d_loc_box by the per-target kernel and returns
// true, or returns false when this kernel does not apply (tables of more
// than one interval, orders not listed in loc_targ_nord, or no AVX2);
// the caller then uses the box kernel.
inline bool loc_targ_try(const double* delta, const double* srcvals,
                              const double* srcwts,
                              const double* srcsig_s,
                              const double* srcsig_d, long long nsrc,
                              long long ntarg, const double* targs,
                              const int64_t* itargid,
                              const double* tab, long long nord,
                              long long nint, double smax,
                              long long iker, double* slp,
                              double* dlp) {
#if defined(__AVX2__)
  if (nint != 1 || nord < 16) return false;
  if (nsrc <= 0 || ntarg <= 0) return true;
  const double del = *delta;
  const double rc = smax*del;
  const double fac_s = 1.0/del;
  const double fac_d = 1.0/(del*del*del);
  const double scale2 = 2.0/(smax*smax*del*del);
  static thread_local SortedSources g;
  sort_sources_into_cells(srcvals, srcwts, srcsig_s, srcsig_d, nsrc, rc,
                          kCellsPerCutoff, fac_s, fac_d, iker != 2,
                          iker != 1, g);
  const double* ptab_s = tab;
  const double* ptab_d = tab + nord;
  if (iker == 1) {
    return loc_targ_nord<kSlp>(nord, g, ntarg, targs, itargid,
        rc, ptab_s, ptab_d, scale2, slp, dlp);
  } else if (iker == 2) {
    return loc_targ_nord<kDlp>(nord, g, ntarg, targs, itargid,
        rc, ptab_s, ptab_d, scale2, slp, dlp);
  }
  return loc_targ_nord<kBoth>(nord, g, ntarg, targs, itargid,
      rc, ptab_s, ptab_d, scale2, slp, dlp);
#else
  return false;
#endif
}

#if defined(__AVX2__)
// Horner's rule for the N coefficients c at x.
template <int N>
inline __m256d horner_vec(const __m256d* c, __m256d x) {
  __m256d v = c[N-1];
#pragma GCC unroll 64
  for (int i = N-2; i >= 0; --i) v = _mm256_fmadd_pd(v, x, c[i]);
  return v;
}

// Per-target kernel of the local regularized kernels off the surface
// (the sums of l3d_off_box), on the sources sorted as for loc_targ.
// Each target has its coefficients (coefs, coefh, in the shifted
// Legendre polynomials of xi = (u-d^2)/(1-d^2), u = r^2/delta^2, with
// d^2 = hsq) and the sign of its signed distance (hsgn).  The window
// phi(sqrt(u)) and phi'(sqrt(u))/sqrt(u) are single polynomials in 2u-1.
template <int MODE, int NORD>
void off_targ(const SortedSources& g, long long ntarg,
                             const double* targs, const int64_t* itargid,
                             const double* coefs, const double* coefh,
                             const double* hsq, const double* hsgn,
                             double del, const double* wtab,
                             const double* wptab, double* slp,
                             double* dlp) {
  const double rc = del;
  const __m256d rc2v = _mm256_set1_pd(rc*rc);
  const __m256d dinv2v = _mm256_set1_pd(1.0/(del*del));
  const __m256d onev = _mm256_set1_pd(1.0);
  const __m256d twov = _mm256_set1_pd(2.0);
  const __m256d zerov = _mm256_setzero_pd();
  const __m256d iota = _mm256_set_pd(3.0, 2.0, 1.0, 0.0);
  __m256d wc[NORD], wpc[NORD];
  for (int i = 0; i < NORD; ++i) {
    wc[i] = _mm256_set1_pd(wtab[i]);
    wpc[i] = _mm256_set1_pd(wptab[i]);
  }
  const double* xs = g.x.data();
  const double* ys = g.y.data();
  const double* zs = g.z.data();
  const double* ws = g.ws.data();
  const double* wd = g.wd.data();
  const double* wdx = g.wdx.data();
  const double* wdy = g.wdy.data();
  const double* wdz = g.wdz.data();
  for (long long it = 0; it < ntarg; ++it) {
    const long long out = itargid[it] - 1;
    const double a2 = hsq[out];
    const double slen = 1.0 - a2;
    if (slen <= 0.0) continue;
    const double tx = targs[3*it+0];
    const double ty = targs[3*it+1];
    const double tz = targs[3*it+2];
    double sl[6], hl[6], sp[6], hp[6];
    for (int k = 0; k < 6; ++k) {
      sl[k] = coefs[6*out+k];
      hl[k] = coefh[6*out+k];
    }
    shiftleg6_to_power(sl, sp);
    shiftleg6_to_power(hl, hp);
    __m256d sc[6], hc[6], dc[5];
    for (int k = 0; k < 6; ++k) {
      sc[k] = _mm256_set1_pd(sp[k]);
      hc[k] = _mm256_set1_pd(hp[k]);
    }
    for (int k = 0; k < 5; ++k)
      dc[k] = _mm256_set1_pd(2.0*(k+1)*sp[k+1]);
    const __m256d a2v = _mm256_set1_pd(a2);
    const __m256d invslenv = _mm256_set1_pd(1.0/slen);
    const __m256d hfac = _mm256_set1_pd(hsgn[out]*del);
    const __m256d txv = _mm256_set1_pd(tx);
    const __m256d tyv = _mm256_set1_pd(ty);
    const __m256d tzv = _mm256_set1_pd(tz);
    __m256d acc_s = zerov;
    __m256d acc_d = zerov;
    for_each_row_interval(g, tx, ty, tz, rc,
        [&](long long j0, long long j1) {
      const __m256d j1v = _mm256_set1_pd(static_cast<double>(j1));
      for (long long j = j0; j < j1; j += 4) {
        const __m256d dx = _mm256_sub_pd(txv, _mm256_loadu_pd(xs+j));
        const __m256d dy = _mm256_sub_pd(tyv, _mm256_loadu_pd(ys+j));
        const __m256d dz = _mm256_sub_pd(tzv, _mm256_loadu_pd(zs+j));
        __m256d r2 = _mm256_mul_pd(dx, dx);
        r2 = _mm256_fmadd_pd(dy, dy, r2);
        r2 = _mm256_fmadd_pd(dz, dz, r2);
        const __m256d jv = _mm256_add_pd(
            _mm256_set1_pd(static_cast<double>(j)), iota);
        const __m256d m = _mm256_and_pd(
            _mm256_cmp_pd(r2, rc2v, _CMP_LT_OQ),
            _mm256_cmp_pd(jv, j1v, _CMP_LT_OQ));
        if (_mm256_movemask_pd(m) == 0) continue;
        const __m256d u = _mm256_mul_pd(r2, dinv2v);
        const __m256d x = _mm256_fmsub_pd(u, twov, onev);
        __m256d s = _mm256_mul_pd(_mm256_sub_pd(u, a2v), invslenv);
        s = _mm256_min_pd(_mm256_max_pd(s, zerov), onev);
        const __m256d y = _mm256_fmsub_pd(s, twov, onev);
        const __m256d tfac = _mm256_sub_pd(onev, u);
        const __m256d w = horner_vec<NORD>(wc, x);
        const __m256d ps = horner_vec<6>(sc, y);
        if constexpr (MODE == kSlp || MODE == kBoth) {
          __m256d v = _mm256_mul_pd(_mm256_mul_pd(w, tfac), ps);
          v = _mm256_mul_pd(v, _mm256_loadu_pd(ws+j));
          acc_s = _mm256_add_pd(acc_s, _mm256_and_pd(v, m));
        }
        if constexpr (MODE == kDlp || MODE == kBoth) {
          const __m256d wp = horner_vec<NORD>(wpc, x);
          const __m256d dps = horner_vec<5>(dc, y);
          const __m256d hpv = horner_vec<6>(hc, y);
          __m256d dot = _mm256_mul_pd(_mm256_loadu_pd(wdx+j), dx);
          dot = _mm256_fmadd_pd(_mm256_loadu_pd(wdy+j), dy, dot);
          dot = _mm256_fmadd_pd(_mm256_loadu_pd(wdz+j), dz, dot);
          const __m256d dg = _mm256_fmsub_pd(
              _mm256_mul_pd(tfac, dps), invslenv, ps);
          // pd = phi' tfac ps + 2 phi dg = -L_D; both terms are subtracted
          __m256d pd = _mm256_mul_pd(_mm256_mul_pd(wp, tfac), ps);
          pd = _mm256_fmadd_pd(_mm256_mul_pd(twov, w), dg, pd);
          __m256d v = _mm256_mul_pd(dot, pd);
          const __m256d hv = _mm256_mul_pd(
              _mm256_mul_pd(_mm256_mul_pd(hfac, w), tfac),
              _mm256_mul_pd(hpv, _mm256_loadu_pd(wd+j)));
          v = _mm256_add_pd(v, hv);
          acc_d = _mm256_sub_pd(acc_d, _mm256_and_pd(v, m));
        }
      }
    });
    alignas(32) double a[4];
    if constexpr (MODE == kSlp || MODE == kBoth) {
      _mm256_store_pd(a, acc_s);
      slp[out] += (a[0]+a[1]) + (a[2]+a[3]);
    }
    if constexpr (MODE == kDlp || MODE == kBoth) {
      _mm256_store_pd(a, acc_d);
      dlp[out] += (a[0]+a[1]) + (a[2]+a[3]);
    }
  }
}
#endif

// Adds the sums of l3d_off_box by the per-target kernel and returns
// true, or returns false when this kernel does not apply (window tables
// of more than one interval, orders not listed in the switch below, or
// no AVX2); the caller then uses the box kernel.
inline bool off_targ_try(const double* delta, const double* srcvals,
                               const double* srcwts,
                               const double* srcsig_s,
                               const double* srcsig_d, long long nsrc,
                               long long ntarg, const double* targs,
                               const int64_t* itargid,
                               const double* coefs, const double* coefh,
                               const double* hsq,
                               const double* hsgn,
                               const double* wtab, const double* wptab,
                               long long nordw, long long nintw,
                               long long iker, double* slp, double* dlp) {
#if defined(__AVX2__)
  if (nintw != 1 || nordw < 16) return false;
  if (nsrc <= 0 || ntarg <= 0) return true;
  const double del = *delta;
  static thread_local SortedSources g;
  sort_sources_into_cells(srcvals, srcwts, srcsig_s, srcsig_d, nsrc, del,
                          kCellsPerCutoff, 1.0/del,
                          1.0/(del*del*del), iker != 2, iker != 1, g);
  switch (nordw) {
#define OFF_TARG_CASE(N) \
    case N: \
      if (iker == 1) off_targ<kSlp, N>(g, ntarg, targs, \
          itargid, coefs, coefh, hsq, hsgn, del, wtab, wptab, \
          slp, dlp); \
      else if (iker == 2) off_targ<kDlp, N>(g, ntarg, \
          targs, itargid, coefs, coefh, hsq, hsgn, del, wtab, \
          wptab, slp, dlp); \
      else off_targ<kBoth, N>(g, ntarg, targs, itargid, \
          coefs, coefh, hsq, hsgn, del, wtab, wptab, slp, dlp); \
      return true;
    OFF_TARG_CASE(16)
    OFF_TARG_CASE(18)
    OFF_TARG_CASE(20)
    OFF_TARG_CASE(21)
    OFF_TARG_CASE(23)
    OFF_TARG_CASE(24)
    OFF_TARG_CASE(27)
    OFF_TARG_CASE(28)
    OFF_TARG_CASE(30)
    OFF_TARG_CASE(32)
#undef OFF_TARG_CASE
  }
  return false;
#else
  return false;
#endif
}

// The patch-to-target list of drq_near_mem_cpp on this thread.
thread_local std::vector<int64_t> near_ptr;
thread_local std::vector<int64_t> near_targs;

}

// Builds the patch-to-target list in compressed row form, the targets
// within rad_near(j) of cms(:,j) for each patch j, keeps it for
// drq_near_copy_cpp, and returns its length.  The targets are sorted
// into boxes of side about the largest rad_near.
//
// Input arguments:
//   - cms: real *8 (3,npatches)
//       patch centers
//   - npatches_: integer *8
//       number of patches
//   - rad_near: real *8 (npatches)
//       radius about the center of each patch that holds its targets
//   - targs: real *8 (3,ntarg)
//       the targets
//   - ntarg_: integer *8
//       number of targets
//
// Output arguments:
//   - nnz: integer *8
//       number of patch-target pairs
//   - ier: integer *8
//       error code: 0 on success, 4 if no rad_near is positive
extern "C" void drq_near_mem_cpp_(
    const double* cms, const int64_t* npatches_, const double* rad_near,
    const double* targs, const int64_t* ntarg_, int64_t* nnz,
    int64_t* ier) {
  const long long npatches = *npatches_;
  const long long ntarg = *ntarg_;
  *ier = 0;
  *nnz = 0;
  near_ptr.assign(static_cast<std::size_t>(npatches+1), 1);
  near_targs.clear();
  if (npatches <= 0 || ntarg <= 0) return;

  double rmax = 0.0;
  double lo[3] = {std::numeric_limits<double>::infinity(),
                  std::numeric_limits<double>::infinity(),
                  std::numeric_limits<double>::infinity()};
  double hi[3] = {-std::numeric_limits<double>::infinity(),
                  -std::numeric_limits<double>::infinity(),
                  -std::numeric_limits<double>::infinity()};
  for (long long ip = 0; ip < npatches; ++ip) {
    rmax = std::max(rmax, rad_near[ip]);
    for (long long k = 0; k < 3; ++k) {
      lo[k] = std::min(lo[k], cms[3*ip+k]);
      hi[k] = std::max(hi[k], cms[3*ip+k]);
    }
  }
  for (long long it = 0; it < ntarg; ++it) {
    for (long long k = 0; k < 3; ++k) {
      lo[k] = std::min(lo[k], targs[3*it+k]);
      hi[k] = std::max(hi[k], targs[3*it+k]);
    }
  }
  if (!(rmax > 0.0)) {
    *ier = 4;
    return;
  }
  double span = 0.0;
  for (long long k = 0; k < 3; ++k) span = std::max(span, hi[k]-lo[k]);
  span += 2.0*rmax;
  for (long long k = 0; k < 3; ++k) lo[k] -= rmax;
  // Boxes of side about rmax: a dense array of boxes when there are at
  // most 2e7 of them, otherwise only the occupied boxes, in a hash map
  // (patches of one fine level spread over a large domain).
  const long long nside = std::max(1LL, std::min(2000000LL,
      static_cast<long long>(span/rmax)));
  const double cell = span/static_cast<double>(nside);
  const bool dense = nside <= 271;
  auto point_ijk = [lo, cell, nside](const double* x, long long* ijk) {
    for (int k = 0; k < 3; ++k) {
      const long long i = static_cast<long long>((x[k]-lo[k])/cell);
      ijk[k] = std::max(0LL, std::min(nside-1, i));
    }
  };
  auto box_key = [nside](long long ix, long long iy, long long iz) {
    return ix + nside*(iy+nside*iz);
  };

  std::vector<int64_t> start, sorted(static_cast<std::size_t>(ntarg));
  std::unordered_map<long long, std::pair<int64_t,int64_t>> occupied;
  if (dense) {
    const long long nboxes = nside*nside*nside;
    std::vector<int64_t> count(static_cast<std::size_t>(nboxes), 0);
    long long ijk[3];
    for (long long it = 0; it < ntarg; ++it) {
      point_ijk(targs+3*it, ijk);
      ++count[box_key(ijk[0], ijk[1], ijk[2])];
    }
    start.assign(static_cast<std::size_t>(nboxes+1), 0);
    for (long long ib = 0; ib < nboxes; ++ib) start[ib+1] = start[ib]+count[ib];
    std::vector<int64_t> next = start;
    for (long long it = 0; it < ntarg; ++it) {
      point_ijk(targs+3*it, ijk);
      sorted[next[box_key(ijk[0], ijk[1], ijk[2])]++] = it;
    }
  } else {
    std::vector<std::pair<long long,int64_t>> keyed(
        static_cast<std::size_t>(ntarg));
    long long ijk[3];
    for (long long it = 0; it < ntarg; ++it) {
      point_ijk(targs+3*it, ijk);
      keyed[it] = {box_key(ijk[0], ijk[1], ijk[2]), it};
    }
    std::sort(keyed.begin(), keyed.end());
    occupied.reserve(static_cast<std::size_t>(ntarg));
    for (long long j = 0; j < ntarg; ++j) {
      sorted[j] = keyed[j].second;
      auto& r = occupied[keyed[j].first];
      if (j == 0 || keyed[j-1].first != keyed[j].first) r.first = j;
      r.second = j+1;
    }
  }
  auto box_range = [&](long long jb, int64_t& j0, int64_t& j1) {
    if (dense) {
      j0 = start[jb];
      j1 = start[jb+1];
      return;
    }
    auto f = occupied.find(jb);
    if (f == occupied.end()) {
      j0 = j1 = 0;
    } else {
      j0 = f->second.first;
      j1 = f->second.second;
    }
  };

  near_targs.reserve(static_cast<std::size_t>(ntarg*8));
  near_ptr[0] = 1;
  for (long long ip = 0; ip < npatches; ++ip) {
    long long ijk[3];
    point_ijk(cms+3*ip, ijk);
    const long long ix = ijk[0], iy = ijk[1], iz = ijk[2];
    const long long reach = std::max(
        1LL, static_cast<long long>(std::ceil(rad_near[ip]/cell)));
    const double r2max = rad_near[ip]*rad_near[ip];
    for (long long kz = std::max(0LL,iz-reach);
         kz <= std::min(nside-1,iz+reach); ++kz) {
      for (long long ky = std::max(0LL,iy-reach);
           ky <= std::min(nside-1,iy+reach); ++ky) {
        for (long long kx = std::max(0LL,ix-reach);
             kx <= std::min(nside-1,ix+reach); ++kx) {
          int64_t j0, j1;
          box_range(box_key(kx, ky, kz), j0, j1);
          for (int64_t jj = j0; jj < j1; ++jj) {
            const long long it = sorted[jj];
            const double dx = targs[3*it+0]-cms[3*ip+0];
            const double dy = targs[3*it+1]-cms[3*ip+1];
            const double dz = targs[3*it+2]-cms[3*ip+2];
            if (dx*dx+dy*dy+dz*dz <= r2max) {
              near_targs.push_back(it+1);
            }
          }
        }
      }
    }
    near_ptr[ip+1] =
        static_cast<int64_t>(near_targs.size()+1);
  }
  *nnz = static_cast<int64_t>(near_targs.size());
}

// Copies the patch-to-target list built by drq_near_mem_cpp on this
// thread.
//
// Input arguments:
//   - npatches_: integer *8
//       number of patches, as in drq_near_mem_cpp
//   - nnz_: integer *8
//       length of the list, from drq_near_mem_cpp
//
// Output arguments:
//   - ptptr: integer *8 (npatches+1)
//       the targets of patch j are ptlist(ptptr(j):ptptr(j+1)-1)
//   - ptlist: integer *8 (nnz)
//       target numbers
//   - ier: integer *8
//       error code: 0 on success, 4 if npatches or nnz is not that of
//       the list
extern "C" void drq_near_copy_cpp_(
    const int64_t* npatches_, const int64_t* nnz_, int64_t* ptptr,
    int64_t* ptlist, int64_t* ier) {
  const long long npatches = *npatches_;
  const long long nnz = *nnz_;
  *ier = 0;
  if (static_cast<long long>(near_ptr.size()) != npatches+1 ||
      static_cast<long long>(near_targs.size()) != nnz) {
    *ier = 4;
    return;
  }
  std::copy(near_ptr.begin(), near_ptr.end(), ptptr);
  if (nnz > 0) {
    std::copy(near_targs.begin(), near_targs.end(),
              ptlist);
  }
}

// Adds the sums of l3d_loc_box by the per-target kernel, on unsorted
// sources.  The kernel applies to tables of one interval and the orders
// 16, 18, 20, 21, 23, 24, 27, 28, 30, 32, 33, and 36, with AVX2;
// otherwise nothing is added, and the caller sorts the points into
// boxes and calls l3d_loc_box.
//
// Input arguments:
//   - delta: real *8
//       cutoff of the kernels
//   - srcvals: real *8 (12,nsrc)
//       sources: srcvals(1:3,j) the node and srcvals(10:12,j) the unit
//       normal
//   - srcwts: real *8 (nsrc)
//       quadrature weights of the sources
//   - srcsig_s: real *8 (nsrc)
//       single layer density at the sources
//   - srcsig_d: real *8 (nsrc)
//       double layer density at the sources
//   - nsrc_: integer *8
//       number of sources
//   - ntarg_: integer *8
//       number of targets
//   - targs: real *8 (3,ntarg)
//       the targets
//   - itargid: integer *8 (ntarg)
//       position of each target in slp and dlp
//   - tab: real *8 (nord,nint,2)
//       tables of the kernels, as in l3d_loc_box
//   - nord_: integer *8
//       order of the tables
//   - nint_: integer *8
//       number of intervals of the tables
//   - smax_: real *8
//       support radius of the kernels in units of delta
//   - iker_: integer *8
//       1 single layer, 2 double layer, 3 both
//
// Input/output arguments:
//   - slp: real *8 (*)
//       single layer potential, incremented if iker is 1 or 3
//   - dlp: real *8 (*)
//       double layer potential, incremented if iker is 2 or 3
//
// Output arguments:
//   - idone: integer *8
//       1 if the sums were added, 0 otherwise
extern "C" void l3d_loc_targ_cpp_(
    const double* delta, const double* srcvals, const double* srcwts,
    const double* srcsig_s, const double* srcsig_d,
    const int64_t* nsrc_, const int64_t* ntarg_,
    const double* targs, const int64_t* itargid,
    const double* tab, const int64_t* nord_,
    const int64_t* nint_, const double* smax_,
    const int64_t* iker_, double* slp, double* dlp, int64_t* idone) {
  *idone = loc_targ_try(delta, srcvals, srcwts, srcsig_s, srcsig_d,
                             *nsrc_, *ntarg_, targs, itargid, tab,
                             *nord_, *nint_, *smax_, *iker_, slp,
                             dlp) ? 1 : 0;
}

// Adds the sums of l3d_off_box by the per-target kernel, on unsorted
// sources.  The kernel applies to window tables of one interval and the
// orders 16, 18, 20, 21, 23, 24, 27, 28, 30, and 32, with AVX2;
// otherwise nothing is added, and the caller sorts the points into
// boxes and calls l3d_off_box.
//
// Input arguments:
//   - delta: real *8
//       cutoff of the local regularized kernels
//   - srcvals: real *8 (12,nsrc)
//       sources: srcvals(1:3,j) the node and srcvals(10:12,j) the unit
//       normal
//   - srcwts: real *8 (nsrc)
//       quadrature weights of the sources
//   - srcsig_s: real *8 (nsrc)
//       single layer density at the sources
//   - srcsig_d: real *8 (nsrc)
//       double layer density at the sources
//   - nsrc_: integer *8
//       number of sources
//   - ntarg_: integer *8
//       number of targets
//   - targs: real *8 (3,ntarg)
//       the targets
//   - itargid: integer *8 (ntarg)
//       position of each target in slp, dlp, and the coefficient arrays
//   - coefs: real *8 (6,*)
//       coefficients of the local regularized single layer kernel
//   - coefh: real *8 (6,*)
//       coefficients of the height term
//   - hsq: real *8 (*)
//       squared scaled distance d^2 of each target
//   - hsgn: real *8 (*)
//       sign of the signed distance of each target
//   - wtab: real *8 (nordw,nintw)
//       table of the window
//   - wptab: real *8 (nordw,nintw)
//       table of the derivative of the window
//   - nordw_: integer *8
//       order of wtab and wptab
//   - nintw_: integer *8
//       number of intervals of wtab and wptab
//   - iker_: integer *8
//       1 single layer, 2 double layer, 3 both
//
// Input/output arguments:
//   - slp: real *8 (*)
//       single layer potential, incremented if iker is 1 or 3
//   - dlp: real *8 (*)
//       double layer potential, incremented if iker is 2 or 3
//
// Output arguments:
//   - idone: integer *8
//       1 if the sums were added, 0 otherwise
extern "C" void l3d_off_targ_cpp_(
    const double* delta, const double* srcvals, const double* srcwts,
    const double* srcsig_s, const double* srcsig_d,
    const int64_t* nsrc_, const int64_t* ntarg_,
    const double* targs, const int64_t* itargid,
    const double* coefs, const double* coefh,
    const double* hsq, const double* hsgn,
    const double* wtab, const double* wptab,
    const int64_t* nordw_, const int64_t* nintw_, const int64_t* iker_,
    double* slp, double* dlp, int64_t* idone) {
  *idone = off_targ_try(delta, srcvals, srcwts, srcsig_s, srcsig_d,
                              *nsrc_, *ntarg_, targs, itargid, coefs,
                              coefh, hsq, hsgn, wtab, wptab, *nordw_,
                              *nintw_, *iker_, slp, dlp) ? 1 : 0;
}

// Box kernel of a tabulated radial kernel, the sums of l3d_loc_box, for
// the orders listed in loc_box_nord (3, 4, 5, 7, 11, 13, 16, 21, 24, 32,
// and 36); nothing is added for another order.
//
// Input arguments:
//   - delta: real *8
//       cutoff of the kernels
//   - srcvals: real *8 (12,nsrc)
//       sources: srcvals(1:3,j) the node and srcvals(10:12,j) the unit
//       normal
//   - srcwts: real *8 (nsrc)
//       quadrature weights of the sources
//   - srcsig_s: real *8 (nsrc)
//       single layer density at the sources
//   - srcsig_d: real *8 (nsrc)
//       double layer density at the sources
//   - nsrc_: integer *8
//       number of sources (not used)
//   - ntarg_: integer *8
//       number of targets
//   - targs: real *8 (3,ntarg)
//       the targets
//   - itargid: integer *8 (ntarg)
//       position of each target in slp and dlp
//   - rmax2_: real *8
//       square of the largest distance of a source-target pair
//   - ibox: integer *8 (nsrc)
//       box of each source (not used)
//   - iatadr: integer *8 (nsrc)
//       sources sorted by box
//   - istart: integer *8 (*)
//       first position of each box in iatadr
//   - icnt: integer *8 (*)
//       number of sources in each box
//   - iboxt: integer *8 (ntarg)
//       box of each target (not used)
//   - iatadrt: integer *8 (ntarg)
//       targets sorted by box
//   - istartt: integer *8 (*)
//       first position of each box in iatadrt
//   - icntt: integer *8 (*)
//       number of targets in each box
//   - nside_: integer *8
//       number of boxes along each side
//   - tab: real *8 (nord,nint,2)
//       tables of the kernels, as in l3d_loc_box
//   - nord_: integer *8
//       order of the tables
//   - nint_: integer *8
//       number of intervals of the tables
//   - smax_: real *8
//       support radius of the kernels in units of delta
//   - iker_: integer *8
//       1 single layer, 2 double layer, 3 both
//
// Input/output arguments:
//   - slp: real *8 (*)
//       single layer potential, incremented if iker is 1 or 3
//   - dlp: real *8 (*)
//       double layer potential, incremented if iker is 2 or 3
extern "C" void l3d_loc_box_cpp_(
    const double* delta, const double* srcvals, const double* srcwts,
    const double* srcsig_s, const double* srcsig_d,
    const int64_t* nsrc_, const int64_t* ntarg_,
    const double* targs, const int64_t* itargid,
    const double* rmax2_, const int64_t* ibox,
    const int64_t* iatadr, const int64_t* istart,
    const int64_t* icnt, const int64_t* iboxt,
    const int64_t* iatadrt, const int64_t* istartt,
    const int64_t* icntt, const int64_t* nside_,
    const double* tab, const int64_t* nord_,
    const int64_t* nint_, const double* smax_,
  const int64_t* iker_, double* slp, double* dlp) {
  (void)nsrc_;
  (void)ibox;
  (void)iboxt;

  if (*iker_ == 1) {
    loc_box_nord<kSlp>(
        delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_,
        targs, itargid,
        rmax2_, iatadr, istart, icnt, iatadrt, istartt, icntt,
        nside_, tab, nord_, nint_, smax_, slp, dlp);
  } else if (*iker_ == 2) {
    loc_box_nord<kDlp>(
        delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_,
        targs, itargid,
        rmax2_, iatadr, istart, icnt, iatadrt, istartt, icntt,
        nside_, tab, nord_, nint_, smax_, slp, dlp);
  } else if (*iker_ == 3) {
    loc_box_nord<kBoth>(
        delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_,
        targs, itargid,
        rmax2_, iatadr, istart, icnt, iatadrt, istartt, icntt,
        nside_, tab, nord_, nint_, smax_, slp, dlp);
  }
}

// Box kernel of the local regularized kernels off the surface, the sums
// of l3d_off_box, for the window orders listed in off_box_nord (8, 11,
// 13, 14, 15, 16, 21, 24, 32, 40, 48, 56, and 64); nothing is added for
// another order.
//
// Input arguments:
//   - delta: real *8
//       cutoff of the local regularized kernels
//   - srcvals: real *8 (12,nsrc)
//       sources: srcvals(1:3,j) the node and srcvals(10:12,j) the unit
//       normal
//   - srcwts: real *8 (nsrc)
//       quadrature weights of the sources
//   - srcsig_s: real *8 (nsrc)
//       single layer density at the sources
//   - srcsig_d: real *8 (nsrc)
//       double layer density at the sources
//   - nsrc_: integer *8
//       number of sources (not used)
//   - ntarg_: integer *8
//       number of targets
//   - targs: real *8 (3,ntarg)
//       the targets
//   - itargid: integer *8 (ntarg)
//       position of each target in slp, dlp, and the coefficient arrays
//   - coefs: real *8 (6,*)
//       coefficients of the local regularized single layer kernel
//   - coefh: real *8 (6,*)
//       coefficients of the height term
//   - hsq: real *8 (*)
//       squared scaled distance d^2 of each target
//   - hsgn: real *8 (*)
//       sign of the signed distance of each target
//   - rmax2_: real *8
//       square of the largest distance of a source-target pair
//   - ibox: integer *8 (nsrc)
//       box of each source (not used)
//   - iatadr: integer *8 (nsrc)
//       sources sorted by box
//   - istart: integer *8 (*)
//       first position of each box in iatadr
//   - icnt: integer *8 (*)
//       number of sources in each box
//   - iboxt: integer *8 (ntarg)
//       box of each target (not used)
//   - iatadrt: integer *8 (ntarg)
//       targets sorted by box
//   - istartt: integer *8 (*)
//       first position of each box in iatadrt
//   - icntt: integer *8 (*)
//       number of targets in each box
//   - nside_: integer *8
//       number of boxes along each side
//   - wtab: real *8 (nordw,nintw)
//       table of the window
//   - wptab: real *8 (nordw,nintw)
//       table of the derivative of the window
//   - nordw_: integer *8
//       order of wtab and wptab
//   - nintw_: integer *8
//       number of intervals of wtab and wptab
//   - iker_: integer *8
//       1 single layer, 2 double layer, 3 both
//
// Input/output arguments:
//   - slp: real *8 (*)
//       single layer potential, incremented if iker is 1 or 3
//   - dlp: real *8 (*)
//       double layer potential, incremented if iker is 2 or 3
extern "C" void l3d_off_box_cpp_(
    const double* delta, const double* srcvals, const double* srcwts,
    const double* srcsig_s, const double* srcsig_d,
    const int64_t* nsrc_, const int64_t* ntarg_,
    const double* targs, const int64_t* itargid,
    const double* coefs, const double* coefh,
    const double* hsq, const double* hsgn,
    const double* rmax2_, const int64_t* ibox,
    const int64_t* iatadr, const int64_t* istart,
    const int64_t* icnt, const int64_t* iboxt,
    const int64_t* iatadrt, const int64_t* istartt,
    const int64_t* icntt, const int64_t* nside_,
    const double* wtab, const double* wptab,
    const int64_t* nordw_, const int64_t* nintw_, const int64_t* iker_,
    double* slp, double* dlp) {
  (void)nsrc_;
  (void)ibox;
  (void)iboxt;
  if (*iker_ == 1) {
    off_box_nord<kSlp>(
        delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_,
        targs, itargid, coefs, coefh, hsq, hsgn, rmax2_,
        iatadr, istart, icnt, iatadrt, istartt, icntt, nside_,
        wtab, wptab, nordw_, nintw_, slp, dlp);
  } else if (*iker_ == 2) {
    off_box_nord<kDlp>(
        delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_,
        targs, itargid, coefs, coefh, hsq, hsgn, rmax2_,
        iatadr, istart, icnt, iatadrt, istartt, icntt, nside_,
        wtab, wptab, nordw_, nintw_, slp, dlp);
  } else if (*iker_ == 3) {
    off_box_nord<kBoth>(
        delta, srcvals, srcwts, srcsig_s, srcsig_d, ntarg_,
        targs, itargid, coefs, coefh, hsq, hsgn, rmax2_,
        iatadr, istart, icnt, iatadrt, istartt, icntt, nside_,
        wtab, wptab, nordw_, nintw_, slp, dlp);
  }
}
