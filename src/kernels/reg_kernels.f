c
c  This file contains the local regularized kernels of the prolate
c  window on and near the surface, the moment systems that define them,
c  and their tables; the kernels of the Gaussian window are kept for
c  comparisons.
c
c  The window phi and its antiderivative Phi are those of
c  prolate_window.f, u = s = (r/delta)**2, m = iregord is the
c  regularization order, and q = jord = (m-1)/2.  On the surface, the
c  local regularized single and double layer kernels are
c
c    L_S(s) = phi(sqrt(s)) (1-s) P_S(s),   L_D(s) = -2 dL_S/ds,
c
c  for s < 1 and zero for s >= 1, where the polynomial P_S of degree
c  q-1 reproduces the moments of order 0 to q-1 of the residual kernel
c  R_S(t) = (1-Phi(t))/t.  The local parts are
c  S^loc = 1/(4 pi delta) int L_S sigma dS and
c  D^loc = 1/(4 pi delta**3) int n_y.(x-y) L_D mu dS.  Near the
c  surface, at the scaled distance d = |zeta|/delta < 1 (a in the
c  code), P_S is a polynomial in xi = (s-d**2)/(1-d**2) with the
c  coefficients a_l(d) in the shifted Legendre basis
c  P*_l(xi) = P_l(2 xi - 1), and the height term of the double layer
c  potential has the coefficients b_l(d).  Coefficient vectors have six
c  entries, enough for m <= 13; entry l+1 holds the coefficient of
c  index l.
c
c  A table on nint equal intervals in u holds, on interval i, the
c  coefficients of the interpolant at the nord Chebyshev extreme points
c  of the interval: Chebyshev coefficients ctab(k,i) of T_{k-1}(x), or,
c  after drq_cheb2pow (diffker.f), power-basis coefficients ptab(k,i) of
c  x**(k-1), where x in [-1,1] is the variable of the interval.
c
c  Routines in this file:
c    - l3d_reg_tabpars: order and number of intervals of the tables of
c        the local regularized kernels
c    - l3d_prol_win: the window phi(t)
c    - l3d_prol_dwin: phi'(t)/t
c    - l3d_prol_moments: the moments of the window
c    - l3d_reg_coefs: coefficients of P_S on the surface
c    - l3d_prol_wintab: power-basis table of phi(sqrt(u))
c    - l3d_prol_dwintab: power-basis table of phi'(sqrt(u))/sqrt(u)
c    - l3d_regoff_tabpars: dimensions of the off-surface tables
c    - l3d_regoff_tabdom: range of the scaled distance of the
c        off-surface tables
c    - l3d_regoff_momsys: moment system near the surface
c    - l3d_regoff_scoefs: coefficients a(d) of the single layer kernel
c    - l3d_regoff_hcoefs: coefficients b(d) of the height term
c    - l3d_regoff_chebtab: Chebyshev tables of the moment systems
c    - l3d_regoff_tabcoefs: a(d) and b(d) from the tables
c    - drq_shiftleg_pols: shifted Legendre polynomials
c    - drq_shiftleg_exev: shifted Legendre expansion
c    - drq_shiftleg_fder: shifted Legendre expansion and its derivative
c    - drq_zero6: zero a six-by-six system
c    - drq_solve6: solve a system of order at most six
c    - drq_solve6q: Gaussian elimination in quadruple precision
c    - drq_lu6: LU factorization of order at most six
c    - drq_lusolve6: solve with the factors of drq_lu6
c    - l3d_reg_slp: the kernel L_S on the surface
c    - l3d_reg_dlp: the kernel L_D on the surface
c    - l3d_reg_slptab: power-basis table of L_S
c    - l3d_reg_dlptab: power-basis table of L_D
c    - l3d_gauss_slptab: power-basis table of L_S of the Gaussian window
c    - l3d_gauss_dlptab: power-basis table of L_D of the Gaussian window
c    - l3d_reg_chebtab: Chebyshev table of one of these four kernels
c    - l3d_gauss_poly: polynomial of the Gaussian-window kernels
c    - l3d_gauss_slp: the kernel L_S of the Gaussian window
c    - l3d_gauss_dlp: the kernel L_D of the Gaussian window
c    - l3d_simd_order: the smallest table order with SIMD kernels
c
      subroutine l3d_reg_tabpars(eps,iregord,smax,nord,
     1   nintervals)
c
c  The order and the number of intervals of the tables of the local
c  regularized kernels on [0,smax**2] in u.  For smax <= 1, as for the
c  prolate window, the tables are single polynomials: nord is the
c  lowest order whose error is below eps/2 of the kernel's maximum
c  (tests/kernels/test_reg_tables.f90) for eps rounded down to a power
c  of ten from 1e-4 to 1e-13 and m = 7, 9, 11, 13 (m = 3 and 5 use the
c  orders of m = 7), rounded up by l3d_simd_order.  The tables of the
c  window for the off-surface local part (l3d_prol_wintab,
c  l3d_prol_dwintab) use the same order and are accurate to below eps/2
c  of their maximum.  For smax > 1, as for the Gaussian window, the
c  tables are piecewise polynomials of order 16 to 32 on at least 16
c  intervals of length at most 0.08 to 0.03 in u, depending on eps.
c
c  Input arguments:
c    - eps: real *8
c        the accuracy
c    - iregord: integer *8
c        the regularization order m
c    - smax: real *8
c        the tables cover 0 <= u <= smax**2
c
c  Output arguments:
c    - nord: integer *8
c        the number of coefficients on each interval
c    - nintervals: integer *8
c        the number of intervals
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 iregord,nord,nintervals
      real *8 eps,smax,h
      integer *8 ncorr(4,4:13),l3d_simd_order
c     lowest orders for m = 7, 9, 11, 13 and eps = 10**(-4) to 10**(-13)
      data ncorr/11,11,12,13, 12,13,14,15, 14,15,16,17, 16,17,18,19,
     1   18,19,20,21, 20,21,22,23, 21,22,24,24, 23,24,25,26,
     2   25,26,27,28, 27,28,29,30/

      if (smax.le.1.000001d0) then
         nintervals = 1
         id = ceiling(-log10(eps)-1.0d-6)
         id = min(max(id,4),13)
         im = (min(max(iregord,7_8),13_8)-7)/2 + 1
         nord = l3d_simd_order(ncorr(im,id))
      else
         if (eps.ge.1.0d-4) then
            nord = 16
            h = 0.08d0
         else if (eps.ge.1.0d-6) then
            nord = 20
            h = 0.06d0
         else if (eps.ge.1.0d-8) then
            nord = 24
            h = 0.04d0
         else
            nord = 32
            h = 0.03d0
         endif
         nintervals = int(smax*smax/h)
         if (dble(nintervals)*h.lt.smax*smax) then
            nintervals = nintervals + 1
         endif
         if (nintervals.lt.16) nintervals = 16
      endif

      return
      end
c
c
c
      subroutine l3d_prol_win(t,wval)
c
c  The window phi(t) for 0 < t < 1; it is zero for t >= 1, and phi(0)
c  for t <= 0.
c
c  Input arguments:
c    - t: real *8
c        r/delta
c
c  Output arguments:
c    - wval: real *8
c        phi(t)
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      real *8 t,wval,res,resp

      if (t.ge.1.0d0) then
         wval = 0.0d0
         return
      endif
      if (t.le.0.0d0) then
         call l3d_prol_win0(wval)
         return
      endif

      call l3d_prol_resid(t,res,resp)
      wval = -resp

      return
      end
c
c
c
      subroutine l3d_prol_dwin(t,wpt)
c
c  phi'(t)/t, the factor phi'(sqrt(s))/sqrt(s) of L_D, for t < 1; it
c  is zero for t >= 1, and the limit phi''(0) for |t| <= 1e-10.
c
c  Input arguments:
c    - t: real *8
c        r/delta
c
c  Output arguments:
c    - wpt: real *8
c        phi'(t)/t
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 lwm,ncm,nterms,ipinit
      parameter (lwm=200000,ncm=2000)
      real *8 t,wpt,epsold,beta,cden,chi0,chi2,fmid
      real *8 wprol(lwm),chcoef(ncm),intcoef(ncm+2)
      real *8 chi,chider
      integer *8 ier
      integer iord1
      common /l3d_prol_r/ epsold,beta,cden,chi0,chi2,
     1   fmid,wprol,chcoef,intcoef
      common /l3d_prol_i/ nterms,ipinit
      save /l3d_prol_r/,/l3d_prol_i/

      wpt = 0.0d0
      if (ipinit.ne.1) call l3d_prol_ensure(ier)
      if (t.ge.1.0d0) return
      if (dabs(t).le.1.0d-10) then
         wpt = chi2/cden
         return
      endif

      iord1 = int(nterms-1)
      call drq_legefder(t,chi,chider,chcoef,int(iord1))
      wpt = chider/(cden*t)

      return
      end
c
c
c
      subroutine l3d_prol_moments(nu,ier)
c
c  The moments of the window, nu(k) = int_0^1 phi(t) t**k dt for
c  k = 0..24, by the 2400-point Gauss-Legendre rule on [0,1].
c
c  Output arguments:
c    - nu: real *8 (0:24)
c        the moments
c    - ier: integer *8
c        error code: 0 on success, otherwise that of l3d_prol_init
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 ier
      integer *8 nquad,mmax
      parameter (nquad=2400,mmax=24)
      real *8 nu(0:mmax)
      real *8 xs(nquad),whts(nquad),umat(1),vmat(1)
      real *8 t,wt,wden,tpow

      ier = 0
      do m = 0,mmax
         nu(m) = 0.0d0
      enddo

      call l3d_prol_ensure(ier)
      if (ier.ne.0) return
      call drq_legeexps(1,int(nquad),xs,umat,vmat,whts)

      do i = 1,nquad
         t = 0.5d0*(xs(i) + 1.0d0)
         wt = 0.5d0*whts(i)
         call l3d_prol_win(t,wden)
         tpow = 1.0d0
         do m = 0,mmax
            nu(m) = nu(m) + wt*wden*tpow
            tpow = tpow*t
         enddo
      enddo

      return
      end
c
c
c
      subroutine l3d_reg_coefs(iregord,acoef,bcoef,
     1   na,nb,ier)
c
c  The coefficients acoef, in the monomial basis, of the local
c  regularized single layer kernel on the surface,
c
c    L_S(s) = phi(sqrt(s)) (1-s) P_S(s),
c    P_S(s) = sum_{i=1}^{q} acoef(i) s**(i-1).
c
c  They solve the moment conditions
c  int_0^1 L_S(t**2) t**(2j+1) dt = int_0^1 R_S(t) t**(2j+1) dt,
c  j = 0..q-1, which in terms of the moments nu(k) of the window
c  (l3d_prol_moments) read
c
c    sum_{l=0}^{q-1} (nu(2j+2l+1) - nu(2j+2l+3)) acoef(l+1)
c      = nu(2j+1)/(2j+1).
c
c  The coefficients of all orders are computed once for each window
c  and saved.
c
c  Input arguments:
c    - iregord: integer *8
c        the regularization order m = 3, 5, 7, 9, 11, or 13
c
c  Output arguments:
c    - acoef: real *8 (6)
c        the coefficients; entries beyond q are zero
c    - bcoef: real *8 (6)
c        a copy of acoef
c    - na: integer *8
c        the number q of coefficients
c    - nb: integer *8
c        a copy of na
c    - ier: integer *8
c        error code: 0 on success, 4 if iregord is not one of the
c        orders above; other values come from l3d_prol_init and
c        drq_solve6
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 iregord,na,nb,ier
      integer *8 MAXJ,MAXM,lwm,ncm,nterms,ipinit,ell
      parameter (MAXJ=6,MAXM=24,lwm=200000,ncm=2000)
      real *8 acoef(MAXJ),bcoef(MAXJ),nu(0:MAXM)
      real *8 amat(MAXJ,MAXJ),rhs(MAXJ),x(MAXJ)
      real *8 epsold,beta,cden,chi0,chi2,fmid
      real *8 wprol(lwm),chcoef(ncm),intcoef(ncm+2)
      real *8 epssave,betasave,asave(MAXJ,MAXJ),bsave(MAXJ,MAXJ)
      integer *8 ifsave
      common /l3d_prol_r/ epsold,beta,cden,chi0,chi2,
     1   fmid,wprol,chcoef,intcoef
      common /l3d_prol_i/ nterms,ipinit
      save /l3d_prol_r/,/l3d_prol_i/
      save ifsave,epssave,betasave,asave,bsave
      data ifsave /0/, epssave /-1.0d0/, betasave /-1.0d0/

      ier = 0
      if (iregord.ne.3 .and. iregord.ne.5
     1   .and. iregord.ne.7 .and. iregord.ne.9
     2   .and. iregord.ne.11 .and. iregord.ne.13) then
         ier = 4
         return
      endif
      jord = (iregord-1)/2

      call l3d_prol_ensure(ier)
      if (ier.ne.0) return

      if (ifsave.eq.0 .or. beta.ne.betasave .or.
     1   dabs(epsold-epssave).gt.1.0d-14*max(1.0d0,epsold)) then
         call l3d_prol_moments(nu,ier)
         if (ier.ne.0) return

         do i = 1,MAXJ
            do j = 1,MAXJ
               asave(j,i) = 0.0d0
               bsave(j,i) = 0.0d0
            enddo
         enddo

c        moment systems for q = 1..6, that is, m = 3, 5, ..., 13
         do jjord = 1,MAXJ
            call drq_zero6(amat,rhs)
            do j = 1,jjord
               jj = j - 1
               rhs(j) = nu(2*jj+1)/dble(2*jj+1)
               do ell = 1,jjord
                  ll = ell - 1
                  amat(j,ell) = nu(2*jj+2*ll+1) - nu(2*jj+2*ll+3)
               enddo
            enddo
            call drq_solve6(jjord,amat,rhs,x,ier)
            if (ier.ne.0) return
            do i = 1,jjord
               asave(i,jjord) = x(i)
               bsave(i,jjord) = x(i)
            enddo
         enddo

         epssave = epsold
         betasave = beta
         ifsave = 1
      endif

      do i = 1,MAXJ
         acoef(i) = 0.0d0
         bcoef(i) = 0.0d0
      enddo
      na = jord
      nb = jord
      do i = 1,jord
         acoef(i) = asave(i,jord)
         bcoef(i) = bsave(i,jord)
      enddo

      return
      end
c
c
c
      subroutine l3d_prol_wintab(nord,nint,ptab)
c
c  Power-basis table of the window phi(sqrt(u)) on nint equal intervals
c  of [0,1] in u, for the off-surface local part.
c
c  Input arguments:
c    - nord: integer *8
c        the number of coefficients on each interval
c    - nint: integer *8
c        the number of intervals
c
c  Output arguments:
c    - ptab: real *8 (nord,nint)
c        the power-basis coefficients
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 nord,nint
      real *8 ptab(nord,nint)
      real *8, allocatable :: ctab(:,:)
      real *8 pi,binsize,a,theta,x,u,t,wden,sum,coef,wj

      allocate(ctab(nord,nint))
      pi = 4.0d0*datan(1.0d0)
      binsize = 1.0d0/dble(nint)
      ncheb = nord - 1
      do i = 1,nint
         a = dble(i-1)*binsize
         do k = 1,nord
            sum = 0.0d0
            do j = 1,nord
               theta = dble(j-1)*pi/dble(ncheb)
               x = dcos(theta)
               u = a + 0.5d0*binsize*(x+1.0d0)
               if (u.lt.0.0d0) u = 0.0d0
c              the window vanishes for t >= 1; the node at u = 1 takes
c              the limit from the left
               if (u.ge.1.0d0) u = 1.0d0 - 1.0d-14
               t = dsqrt(u)
               call l3d_prol_win(t,wden)
               wj = 1.0d0
               if (j.eq.1 .or. j.eq.nord) wj = 0.5d0
               sum = sum + wj*wden*dcos(dble(k-1)*theta)
            enddo
            coef = 2.0d0*sum/dble(ncheb)
            if (k.eq.1 .or. k.eq.nord) coef = 0.5d0*coef
            ctab(k,i) = coef
         enddo
      enddo
      call drq_cheb2pow(nord,nint,ctab,ptab)
      deallocate(ctab)

      return
      end
c
c
c
      subroutine l3d_prol_dwintab(nord,
     1   nint,ptab)
c
c  Power-basis table of phi'(sqrt(u))/sqrt(u) (l3d_prol_dwin) on nint
c  equal intervals of [0,1] in u, for the off-surface local part.
c
c  Input arguments:
c    - nord: integer *8
c        the number of coefficients on each interval
c    - nint: integer *8
c        the number of intervals
c
c  Output arguments:
c    - ptab: real *8 (nord,nint)
c        the power-basis coefficients
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 nord,nint
      real *8 ptab(nord,nint)
      real *8, allocatable :: ctab(:,:)
      real *8 pi,binsize,a,theta,x,u,t,wpt,sum,coef,wj

      allocate(ctab(nord,nint))
      pi = 4.0d0*datan(1.0d0)
      binsize = 1.0d0/dble(nint)
      ncheb = nord - 1
      do i = 1,nint
         a = dble(i-1)*binsize
         do k = 1,nord
            sum = 0.0d0
            do j = 1,nord
               theta = dble(j-1)*pi/dble(ncheb)
               x = dcos(theta)
               u = a + 0.5d0*binsize*(x+1.0d0)
               if (u.lt.0.0d0) u = 0.0d0
c              the window vanishes for t >= 1; the node at u = 1 takes
c              the limit from the left
               if (u.ge.1.0d0) u = 1.0d0 - 1.0d-14
               t = dsqrt(u)
               call l3d_prol_dwin(t,wpt)
               wj = 1.0d0
               if (j.eq.1 .or. j.eq.nord) wj = 0.5d0
               sum = sum + wj*wpt*dcos(dble(k-1)*theta)
            enddo
            coef = 2.0d0*sum/dble(ncheb)
            if (k.eq.1 .or. k.eq.nord) coef = 0.5d0*coef
            ctab(k,i) = coef
         enddo
      enddo
      call drq_cheb2pow(nord,nint,ctab,ptab)
      deallocate(ctab)

      return
      end
c
c
c
      subroutine l3d_regoff_tabpars(nfun,nord,
     1   nintervals)
c
c  The dimensions of the off-surface tables (l3d_regoff_chebtab):
c  nfun = 29 tabulated functions, enough for m = 13, nord = 16
c  Chebyshev coefficients on each of nintervals = 32 intervals in
c  v = -log(1-a).
c
c  Output arguments:
c    - nfun: integer *8
c        the number of tabulated functions
c    - nord: integer *8
c        the number of Chebyshev coefficients on each interval
c    - nintervals: integer *8
c        the number of intervals
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 nfun,nord,nintervals

      nfun = 29
      nord = 16
      nintervals = 32

      return
      end
c
c
c
      subroutine l3d_regoff_tabdom(amin,amax)
c
c  The range amin = 1e-3 <= a <= amax = 0.99 of the scaled distance
c  covered by the off-surface tables.  Targets with a < amin use the
c  moment systems directly, and targets with a >= amax have no
c  off-surface local part.  For a unit density on a plane, omitting it
c  changes the double layer potential by (1-Phi(a))/2, and
c  1-Phi(0.99) <= 0.16 eps for the windows of drq_params with eps
c  from 1e-4 to 1e-12.
c
c  Output arguments:
c    - amin: real *8
c        the lower end of the tables
c    - amax: real *8
c        the upper end of the tables
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      real *8 amin,amax

      amin = 1.0d-3
      amax = 0.99d0

      return
      end
c
c
c
      subroutine l3d_regoff_momsys(jord,a,amat,rhs,
     1   ier)
c
c  The moment system of the local regularized single layer kernel near
c  the surface at the scaled distance d = a, 0 <= a < 1: for
c  j,l = 1..jord,
c
c    amat(j,l) = int_a^1 t phi(t) (1-t**2) P*_{j-1}(xi) P*_{l-1}(xi) dt,
c    rhs(j)    = int_a^1 (1-Phi(t)) P*_{j-1}(xi) dt,
c
c  with xi = (t**2-a**2)/(1-a**2).  These are (1-a**2)/2 times the
c  matrix M(d) and the right-hand side beta(d) of the moment conditions
c  near the surface in the paper.  The integrals use the 300-point
c  Gauss-Legendre rule on [a,1].
c
c  Input arguments:
c    - jord: integer *8
c        the number q of coefficients, 1 <= q <= 6
c    - a: real *8
c        the scaled distance, 0 <= a < 1
c
c  Output arguments:
c    - amat: real *8 (6,6)
c        the matrix in its leading jord-by-jord block, zero elsewhere
c    - rhs: real *8 (6)
c        the right-hand side in its first jord entries, zero elsewhere
c    - ier: integer *8
c        error code: 0 on success, otherwise that of l3d_prol_init
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 jord,ier
      integer *8 nquad,nquadmax
      integer *8, save :: nqsave
      parameter (nquadmax=2400)
      real *8 a,amat(6,6),rhs(6)
      real *8 pleg(6)
      real *8, save :: xs(nquadmax),whts(nquadmax)
      real *8 umat(1),vmat(1)
      real *8 t,wt,wden,res,resp,z,xx,alen,fac,tfac
      real *8 slen,sbase
      data nqsave /-1/

      ier = 0
      call drq_zero6(amat,rhs)
      slen = 1.0d0 - a*a
      alen = 1.0d0 - a

      call l3d_prol_ensure(ier)
      if (ier.ne.0) return
      nquad = 300
      if (nquad.ne.nqsave) then
         call drq_legeexps(1,int(nquad),xs,umat,vmat,whts)
         nqsave = nquad
      endif

      do iq = 1,nquad
         t = a + 0.5d0*alen*(xs(iq)+1.0d0)
         wt = 0.5d0*alen*whts(iq)
         z = t*t
         xx = (z-a*a)/slen
         call l3d_prol_win(t,wden)
         call l3d_prol_resid(t,res,resp)
         sbase = xx
         call drq_shiftleg_pols(jord,sbase,pleg)
         do j = 1,jord
            rhs(j) = rhs(j) + wt*res*pleg(j)
            do l = 1,jord
               tfac = 1.0d0-z
               fac = wt*t*wden*tfac*pleg(j)*pleg(l)
               amat(j,l) = amat(j,l) + fac
            enddo
         enddo
      enddo

      return
      end
c
c
c
      subroutine l3d_regoff_scoefs(
     1   iregord,a,acoef,na,ier)
c
c  The coefficients a(d) of the local regularized single layer kernel
c  near the surface,
c
c    L_S(s,d) = phi(sqrt(s)) (1-s) sum_{l=0}^{q-1} a_l(d) P*_l(xi),
c
c  at the scaled distance d = |a|: the solution of the moment system
c  of l3d_regoff_momsys, which reproduces the moments of order 0 to
c  q-1 of the residual kernel R_S on [d,1].  For d >= 0.999999999999
c  the coefficients are zero.
c
c  Input arguments:
c    - iregord: integer *8
c        the regularization order m = 3, 5, ..., 13
c    - a: real *8
c        the scaled distance |zeta|/delta; its absolute value is used
c
c  Output arguments:
c    - acoef: real *8 (6)
c        a_l(d) in entry l+1, l = 0..q-1; other entries are zero
c    - na: integer *8
c        the number q of coefficients
c    - ier: integer *8
c        error code: 0 on success, 4 if iregord is invalid; other values
c        come from l3d_regoff_momsys and drq_solve6
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 iregord,na,ier
      real *8 a,acoef(6)
      real *8 amat(6,6),rhs(6)
      real *8 csol(6)
      real *8 aa

      ier = 0
      do i = 1,6
         acoef(i) = 0.0d0
      enddo
      if (iregord.ne.3 .and. iregord.ne.5
     1   .and. iregord.ne.7 .and. iregord.ne.9
     2   .and. iregord.ne.11 .and. iregord.ne.13) then
         ier = 4
         return
      endif
      jord = (iregord-1)/2
      na = jord
      aa = dabs(a)
      if (aa.ge.0.999999999999d0) return

      call l3d_regoff_momsys(jord,aa,amat,rhs,ier)
      if (ier.ne.0) return

      call drq_solve6(jord,amat,rhs,csol,ier)
      if (ier.ne.0) return
      do i = 1,jord
         acoef(i) = csol(i)
      enddo

      return
      end
c
c
c
      subroutine l3d_regoff_hcoefs(
     1   iregord,a,acoef,hcoef,na,ier)
c
c  The coefficients b(d) of the height term of the local regularized
c  double layer kernel near the surface at the scaled distance d = |a|:
c  the derivative of L_S(s,d) in d is
c
c    H(s,d) = phi(sqrt(s)) (1-s) sum_{l=0}^{q-1} b_l(d) P*_l(xi).
c
c  Differentiating the moment conditions of L_S in d gives, for every
c  polynomial p of degree less than q,
c
c    int_d^1 t H(t**2,d) p(xi) dt = -E_S(d,d) p(0),
c
c  with E_S(d,d) = 1 - Phi(d) - d L_S(d**2,d).  Thus b(d) solves the
c  system of l3d_regoff_momsys, with the same matrix and the
c  right-hand side -E_S(d,d) P*_{j-1}(0).  For d >= 0.999999999999 the
c  coefficients are zero.
c
c  Input arguments:
c    - iregord: integer *8
c        the regularization order m = 3, 5, ..., 13
c    - a: real *8
c        the scaled distance |zeta|/delta; its absolute value is used
c    - acoef: real *8 (6)
c        the coefficients a(d) of l3d_regoff_scoefs at the same a
c
c  Output arguments:
c    - hcoef: real *8 (6)
c        b_l(d) in entry l+1, l = 0..q-1; other entries are zero
c    - na: integer *8
c        the number q of coefficients
c    - ier: integer *8
c        error code: 0 on success, 4 if iregord is invalid; other values
c        come from l3d_prol_init and drq_solve6
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 iregord,na,ier
      integer *8 nquad,nquadmax
      integer *8, save :: nqsave
      parameter (nquadmax=2400)
      real *8 a,acoef(6),hcoef(6)
      real *8 amat(6,6),rhs(6)
      real *8 pleg(6),csol(6)
      real *8, save :: xs(nquadmax),whts(nquadmax)
      real *8 umat(1),vmat(1)
      real *8 aa,slen,t,wt,wden,res,resp,z,tfac,xx,alen
      real *8 sbase,ps,elow
      data nqsave /-1/

      ier = 0
      do i = 1,6
         hcoef(i) = 0.0d0
      enddo
      if (iregord.ne.3 .and. iregord.ne.5
     1   .and. iregord.ne.7 .and. iregord.ne.9
     2   .and. iregord.ne.11 .and. iregord.ne.13) then
         ier = 4
         return
      endif
      jord = (iregord-1)/2
      na = jord
      aa = dabs(a)
      if (aa.ge.0.999999999999d0) return
      slen = 1.0d0 - aa*aa
      alen = 1.0d0 - aa

      call l3d_prol_ensure(ier)
      if (ier.ne.0) return
      nquad = 300
      if (nquad.ne.nqsave) then
         call drq_legeexps(1,int(nquad),xs,umat,vmat,whts)
         nqsave = nquad
      endif
      call drq_zero6(amat,rhs)

c     right-hand side -E_S(a,a) P*_{j-1}(0)
      call l3d_prol_resid(aa,res,resp)
      call l3d_prol_win(aa,wden)
      call drq_shiftleg_exev(jord,0.0d0,acoef,ps)
      tfac = 1.0d0-aa*aa
      elow = res - aa*wden*tfac*ps
      call drq_shiftleg_pols(jord,0.0d0,pleg)
      do j = 1,jord
         rhs(j) = -elow*pleg(j)
      enddo

      do iq = 1,nquad
         t = aa + 0.5d0*alen*(xs(iq)+1.0d0)
         wt = 0.5d0*alen*whts(iq)
         z = t*t
         xx = (z-aa*aa)/slen
         call l3d_prol_win(t,wden)
         sbase = xx
         tfac = 1.0d0-z
         call drq_shiftleg_pols(jord,sbase,pleg)
         do j = 1,jord
            do l = 1,jord
               amat(j,l) = amat(j,l)
     1            + wt*t*wden*tfac*pleg(l)*pleg(j)
            enddo
         enddo
      enddo

      call drq_solve6(jord,amat,rhs,csol,ier)
      if (ier.ne.0) return
      do k = 1,jord
         hcoef(k) = csol(k)
      enddo

      return
      end
c
c
c
      subroutine l3d_regoff_chebtab(
     1   iregord,nfun,nord,nint,ctab,ier)
c
c  Chebyshev tables of the moment systems near the surface on nint
c  equal intervals of v = -log(1-a) for amin <= a <= amax
c  (l3d_regoff_tabdom).  At each a, the nsys = q(q+1)/2 + q + 2
c  tabulated functions are the upper triangle of the matrix of
c  l3d_regoff_momsys by columns, its q right-hand sides, 1 - Phi(a),
c  and a phi(a) (1-a**2), the last two for the right-hand side of
c  l3d_regoff_hcoefs; functions nsys+1..nfun are zero.  The systems,
c  not their solutions, are tabulated: the matrix is ill-conditioned
c  (condition numbers up to about 1e8 at eps = 1e-12), so the computed
c  solutions carry rounding errors that vary irregularly with a, and
c  their interpolants would violate the moment conditions.
c  l3d_regoff_tabcoefs solves the interpolated systems.
c
c  Input arguments:
c    - iregord: integer *8
c        the regularization order m = 3, 5, ..., 13
c    - nfun: integer *8
c        the number of tabulated functions, at least nsys
c    - nord: integer *8
c        the number of Chebyshev coefficients on each interval, at
c        least 2
c    - nint: integer *8
c        the number of intervals
c
c  Output arguments:
c    - ctab: real *8 (nfun,nord,nint)
c        ctab(i,k,j) is the coefficient of T_{k-1} of function i on
c        interval j, in the variable of the interval mapped to [-1,1]
c    - ier: integer *8
c        error code: 0 on success, 4 if iregord or the dimensions are
c        invalid; other values come from l3d_regoff_momsys
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 iregord,nfun,nord,nint,ier
      real *8 ctab(nfun,nord,nint)
      real *8, allocatable :: samples(:,:)
      real *8 amat(6,6),rhs(6)
      real *8 pi,binsize,v0,v,aa,theta,amin,amax,arange
      real *8 aminp,amaxp
      real *8 res,resp,wden,fac,wj

      ier = 0
      jord = (iregord-1)/2
      if (iregord.ne.3 .and. iregord.ne.5
     1   .and. iregord.ne.7 .and. iregord.ne.9
     2   .and. iregord.ne.11 .and. iregord.ne.13) then
         ier = 4
         return
      endif
      nsys = jord*(jord+1)/2 + jord + 2
      if (nord.lt.2 .or. nint.lt.1 .or. nfun.lt.nsys) then
         ier = 4
         return
      endif
      allocate(samples(nfun,nord))

      pi = 4.0d0*datan(1.0d0)
      call l3d_regoff_tabdom(amin,amax)
      aminp = -dlog(1.0d0-amin)
      amaxp = -dlog(1.0d0-amax)
      arange = amaxp - aminp
      binsize = arange/dble(nint)
      ncheb = nord - 1
      do iint = 1,nint
         v0 = aminp + dble(iint-1)*binsize
         do j = 1,nord
            theta = dble(j-1)*pi/dble(ncheb)
            v = v0 + 0.5d0*binsize*(dcos(theta)+1.0d0)
            if (v.lt.aminp) v = aminp
            if (v.gt.amaxp) v = amaxp
            aa = 1.0d0-dexp(-v)
            call l3d_regoff_momsys(jord,aa,amat,rhs,
     1         ier)
            if (ier.ne.0) goto 900
            do ic = 1,nfun
               samples(ic,j) = 0.0d0
            enddo
            ic = 0
            do l = 1,jord
               do i = 1,l
                  ic = ic + 1
                  samples(ic,j) = amat(i,l)
               enddo
            enddo
            do i = 1,jord
               samples(ic+i,j) = rhs(i)
            enddo
            call l3d_prol_resid(aa,res,resp)
            call l3d_prol_win(aa,wden)
            samples(ic+jord+1,j) = res
            samples(ic+jord+2,j) = aa*wden*(1.0d0-aa*aa)
         enddo

         do k = 1,nord
            do ic = 1,nfun
               ctab(ic,k,iint) = 0.0d0
            enddo
            do j = 1,nord
               theta = dble(j-1)*pi/dble(ncheb)
               wj = 1.0d0
               if (j.eq.1 .or. j.eq.nord) wj = 0.5d0
               fac = wj*dcos(dble(k-1)*theta)
               do ic = 1,nfun
                  ctab(ic,k,iint) = ctab(ic,k,iint) + fac*samples(ic,j)
               enddo
            enddo
            fac = 2.0d0/dble(ncheb)
            if (k.eq.1 .or. k.eq.nord) fac = 0.5d0*fac
            do ic = 1,nfun
               ctab(ic,k,iint) = fac*ctab(ic,k,iint)
            enddo
         enddo
      enddo

  900 continue
      deallocate(samples)
      return
      end
c
c
c
      subroutine l3d_regoff_tabcoefs(iregord,a,
     1   nfun,nord,nint,ctab,acoef,hcoef,ifheight,amin,amax,ier)
c
c  The coefficients a(d) and b(d) of the local regularized kernels near
c  the surface at the scaled distance d = |a|, from the tables of
c  l3d_regoff_chebtab.  The interpolated moment system is solved for
c  acoef = a(d), as in l3d_regoff_scoefs, and, if ifheight /= 0, for
c  hcoef = b(d), as in l3d_regoff_hcoefs.  The two systems have the
c  same matrix, so that hcoef = -E_S(d,d) z, where z solves the system
c  with the right-hand side P*_{j-1}(0) and
c
c    E_S(d,d) = 1 - Phi(d) - d phi(d) (1-d**2) sum_l a_l(d) P*_l(0).
c
c  For d outside [amin,amax] both vectors are zero.
c
c  Input arguments:
c    - iregord: integer *8
c        the regularization order m = 3, 5, ..., 13
c    - a: real *8
c        the scaled distance |zeta|/delta; its absolute value is used
c    - nfun: integer *8
c        the first dimension of ctab (l3d_regoff_tabpars)
c    - nord: integer *8
c        the number of Chebyshev coefficients on each interval
c    - nint: integer *8
c        the number of intervals
c    - ctab: real *8 (nfun,nord,nint)
c        the tables of l3d_regoff_chebtab for iregord
c    - ifheight: integer *8
c        1 to compute hcoef, 0 otherwise
c    - amin: real *8
c        the lower end of the tables (l3d_regoff_tabdom)
c    - amax: real *8
c        the upper end of the tables (l3d_regoff_tabdom)
c
c  Output arguments:
c    - acoef: real *8 (6)
c        a_l(d) in entry l+1, l = 0..q-1; other entries are zero
c    - hcoef: real *8 (6)
c        b_l(d) in entry l+1 if ifheight /= 0; other entries are zero
c    - ier: integer *8
c        error code: 0 on success, 16 if the matrix has a zero pivot
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 iregord,nfun,nord,nint,ifheight,ier
      integer *8 nsysmax
      parameter (nsysmax=29)
      integer *8 ipiv(6)
      real *8 a,ctab(nfun,nord,nint),acoef(6),hcoef(6)
      real *8 vals(nsysmax),amat(6,6),p0(6),rhs(6,2)
      real *8 v,uscal,xscal,tm2,tm1,tn,amin,amax,arange
      real *8 aminp,amaxp,vp,ps,elow

      ier = 0
      do ic = 1,6
         acoef(ic) = 0.0d0
         hcoef(ic) = 0.0d0
      enddo
      v = dabs(a)
      if (v.lt.amin .or. v.gt.amax) return
      jord = (iregord-1)/2
      nsys = jord*(jord+1)/2 + jord + 2
      aminp = -dlog(1.0d0-amin)
      amaxp = -dlog(1.0d0-amax)
      vp = -dlog(1.0d0-v)
      arange = amaxp - aminp
      uscal = (vp-aminp)*dble(nint)/arange
      iint = int(uscal) + 1
      if (iint.gt.nint) iint = nint
      xscal = 2.0d0*(uscal-dble(iint-1)) - 1.0d0

      do ic = 1,nsys
         vals(ic) = ctab(ic,1,iint) + ctab(ic,2,iint)*xscal
      enddo
      tm2 = 1.0d0
      tm1 = xscal
      do k = 3,nord
         tn = 2.0d0*xscal*tm1 - tm2
         do ic = 1,nsys
            vals(ic) = vals(ic) + ctab(ic,k,iint)*tn
         enddo
         tm2 = tm1
         tm1 = tn
      enddo

      ic = 0
      do l = 1,jord
         do i = 1,l
            ic = ic + 1
            amat(i,l) = vals(ic)
            amat(l,i) = vals(ic)
         enddo
      enddo
      call drq_shiftleg_pols(jord,0.0d0,p0)
      do i = 1,jord
         rhs(i,1) = vals(ic+i)
         rhs(i,2) = p0(i)
      enddo
      nrhs = 1
      if (ifheight.ne.0) nrhs = 2
      call drq_lu6(jord,amat,ipiv,ier)
      if (ier.ne.0) return
      call drq_lusolve6(jord,amat,ipiv,nrhs,rhs)
      do i = 1,jord
         acoef(i) = rhs(i,1)
      enddo
      if (ifheight.eq.0) return

      ps = 0.0d0
      do i = 1,jord
         ps = ps + acoef(i)*p0(i)
      enddo
      elow = vals(ic+jord+1) - vals(ic+jord+2)*ps
      do i = 1,jord
         hcoef(i) = -elow*rhs(i,2)
      enddo

      return
      end
c
c
c
      subroutine drq_shiftleg_pols(n,x,p)
c
c  The shifted Legendre polynomials P*_l(x) = P_l(2x-1), l = 0..n-1.
c
c  Input arguments:
c    - n: integer *8
c        the number of polynomials, n <= 6
c    - x: real *8
c        the point
c
c  Output arguments:
c    - p: real *8 (6)
c        P*_l(x) in entry l+1; entries beyond n are zero
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 n
      real *8 x,p(6),y

      do i = 1,6
         p(i) = 0.0d0
      enddo
      if (n.le.0) return
      y = 2.0d0*x - 1.0d0
      p(1) = 1.0d0
      if (n.ge.2) p(2) = y
      do k = 2,n-1
         p(k+1) = ((2.0d0*dble(k)-1.0d0)*y*p(k)
     1      - dble(k-1)*p(k-1))/dble(k)
      enddo

      return
      end
c
c
c
      subroutine drq_shiftleg_exev(n,x,c,val)
c
c  The shifted Legendre expansion val = sum_{l=0}^{n-1} c(l+1) P*_l(x).
c
c  Input arguments:
c    - n: integer *8
c        the number of terms, n <= 6
c    - x: real *8
c        the point
c    - c: real *8 (6)
c        the coefficients
c
c  Output arguments:
c    - val: real *8
c        the value of the expansion
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 n
      real *8 x,c(6),val,p(6)

      call drq_shiftleg_pols(n,x,p)
      val = 0.0d0
      do i = 1,n
         val = val + c(i)*p(i)
      enddo

      return
      end
c
c
c
      subroutine drq_shiftleg_fder(n,x,c,val,der)
c
c  The shifted Legendre expansion val = sum_{l=0}^{n-1} c(l+1) P*_l(x)
c  and its derivative in x.
c
c  Input arguments:
c    - n: integer *8
c        the number of terms, n <= 6
c    - x: real *8
c        the point
c    - c: real *8 (6)
c        the coefficients
c
c  Output arguments:
c    - val: real *8
c        the value of the expansion
c    - der: real *8
c        its derivative in x
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 n
      real *8 x,c(6),val,der,p(6),dp(6),y

      do i = 1,6
         p(i) = 0.0d0
         dp(i) = 0.0d0
      enddo
      val = 0.0d0
      der = 0.0d0
      if (n.le.0) return

      y = 2.0d0*x - 1.0d0
      p(1) = 1.0d0
      dp(1) = 0.0d0
      if (n.ge.2) then
         p(2) = y
         dp(2) = 2.0d0
      endif
      do k = 2,n-1
         p(k+1) = ((2.0d0*dble(k)-1.0d0)*y*p(k)
     1      - dble(k-1)*p(k-1))/dble(k)
         dp(k+1) = ((2.0d0*dble(k)-1.0d0)
     1      *(2.0d0*p(k) + y*dp(k))
     2      - dble(k-1)*dp(k-1))/dble(k)
      enddo

      do i = 1,n
         val = val + c(i)*p(i)
         der = der + c(i)*dp(i)
      enddo

      return
      end
c
c
c
      subroutine drq_zero6(a,b)
c
c  Zeros a six-by-six matrix a and a vector b of length six.
c
c  Output arguments:
c    - a: real *8 (6,6)
c        the matrix, set to zero
c    - b: real *8 (6)
c        the vector, set to zero
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      real *8 a(6,6),b(6)

      do i = 1,6
         b(i) = 0.0d0
         do j = 1,6
            a(j,i) = 0.0d0
         enddo
      enddo

      return
      end
c
c
c
      subroutine drq_solve6(n,a,b,x,ier)
c
c  Solves a x = b for the leading n-by-n block of a by Gaussian
c  elimination in quadruple precision (drq_solve6q) and at most three
c  steps of iterative refinement.
c
c  Input arguments:
c    - n: integer *8
c        the order of the system, n <= 6
c    - a: real *8 (6,6)
c        the matrix in its leading n-by-n block; not changed
c    - b: real *8 (6)
c        the right-hand side; not changed
c
c  Output arguments:
c    - x: real *8 (6)
c        the solution; entries beyond n are zero
c    - ier: integer *8
c        error code: 0 on success, 16 if a pivot is zero
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 n,ier
      real *8 a(6,6),b(6),x(6),r(6),dx(6)
      real *8 xnorm,dnorm

      call drq_solve6q(n,a,b,x,ier)
      if (ier.ne.0) return

      do iref = 1,3
         xnorm = 0.0d0
         dnorm = 0.0d0
         do i = 1,n
            r(i) = b(i)
            xnorm = max(xnorm,dabs(x(i)))
            do j = 1,n
               r(i) = r(i) - a(i,j)*x(j)
            enddo
         enddo
         call drq_solve6q(n,a,r,dx,ier)
         if (ier.ne.0) return
         do i = 1,n
            x(i) = x(i) + dx(i)
            dnorm = max(dnorm,dabs(dx(i)))
         enddo
         if (dnorm.le.1.0d-15*max(1.0d0,xnorm)) return
      enddo

      return
      end
c
c
c
      subroutine drq_solve6q(n,a,b,x,ier)
c
c  Solves a x = b for the leading n-by-n block of a by Gaussian
c  elimination with partial pivoting in real *16 on copies of a and b.
c
c  Input arguments:
c    - n: integer *8
c        the order of the system, n <= 6
c    - a: real *8 (6,6)
c        the matrix in its leading n-by-n block; not changed
c    - b: real *8 (6)
c        the right-hand side; not changed
c
c  Output arguments:
c    - x: real *8 (6)
c        the solution rounded to real *8; entries beyond n are zero
c    - ier: integer *8
c        error code: 0 on success, 16 if a pivot is zero
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 n,ier
      real *8 a(6,6),b(6),x(6)
      real *16 aa(6,6),bb(6),xq(6)
      real *16 piv,tmp,fac,amax

      ier = 0
      do i = 1,6
         x(i) = 0.0d0
         xq(i) = 0.0d0
         bb(i) = b(i)
         do j = 1,6
            aa(j,i) = a(j,i)
         enddo
      enddo

      do k = 1,n
         ipiv = k
         amax = abs(aa(k,k))
         do i = k+1,n
            if (abs(aa(i,k)).gt.amax) then
               amax = abs(aa(i,k))
               ipiv = i
            endif
         enddo
         if (amax.le.0.0d0) then
            ier = 16
            return
         endif
         if (ipiv.ne.k) then
            do j = k,n
               tmp = aa(k,j)
               aa(k,j) = aa(ipiv,j)
               aa(ipiv,j) = tmp
            enddo
            tmp = bb(k)
            bb(k) = bb(ipiv)
            bb(ipiv) = tmp
         endif
         piv = aa(k,k)
         do i = k+1,n
            fac = aa(i,k)/piv
            aa(i,k) = 0.0d0
            do j = k+1,n
               aa(i,j) = aa(i,j) - fac*aa(k,j)
            enddo
            bb(i) = bb(i) - fac*bb(k)
         enddo
      enddo

      do i = n,1,-1
         tmp = bb(i)
         do j = i+1,n
            tmp = tmp - aa(i,j)*xq(j)
         enddo
         xq(i) = tmp/aa(i,i)
         x(i) = dble(xq(i))
      enddo

      return
      end
c
c
c
      subroutine drq_lu6(n,a,ipiv,ier)
c
c  LU factorization with partial pivoting of the leading n-by-n block
c  of a, in place.
c
c  Input arguments:
c    - n: integer *8
c        the order of the matrix, n <= 6
c
c  Input/output arguments:
c    - a: real *8 (6,6)
c        on input the matrix; on output the strict lower triangle holds
c        the multipliers, the strict upper triangle that of U, and the
c        diagonal the reciprocals of the pivots
c
c  Output arguments:
c    - ipiv: integer *8 (6)
c        ipiv(k) is the row exchanged with row k
c    - ier: integer *8
c        error code: 0 on success, 16 if a pivot is zero
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 n,ipiv(6),ier
      real *8 a(6,6),amax,tmp,fac,rp

      ier = 0
      do k = 1,n
         ip = k
         amax = dabs(a(k,k))
         do i = k+1,n
            if (dabs(a(i,k)).gt.amax) then
               amax = dabs(a(i,k))
               ip = i
            endif
         enddo
         ipiv(k) = ip
         if (amax.le.0.0d0) then
            ier = 16
            return
         endif
         if (ip.ne.k) then
            do j = 1,n
               tmp = a(k,j)
               a(k,j) = a(ip,j)
               a(ip,j) = tmp
            enddo
         endif
         rp = 1.0d0/a(k,k)
         a(k,k) = rp
         do i = k+1,n
            fac = a(i,k)*rp
            a(i,k) = fac
            do j = k+1,n
               a(i,j) = a(i,j) - fac*a(k,j)
            enddo
         enddo
      enddo

      return
      end
c
c
c
      subroutine drq_lusolve6(n,a,ipiv,nrhs,b)
c
c  Solves A x = b for the nrhs columns of b with the LU factors of A
c  from drq_lu6.
c
c  Input arguments:
c    - n: integer *8
c        the order of the matrix, n <= 6
c    - a: real *8 (6,6)
c        the factors from drq_lu6
c    - ipiv: integer *8 (6)
c        the row exchanges from drq_lu6
c    - nrhs: integer *8
c        the number of right-hand sides
c
c  Input/output arguments:
c    - b: real *8 (6,nrhs)
c        on input the right-hand sides, on output the solutions
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 n,ipiv(6),nrhs
      real *8 a(6,6),b(6,nrhs),tmp

      do k = 1,n
         ip = ipiv(k)
         if (ip.ne.k) then
            do m = 1,nrhs
               tmp = b(k,m)
               b(k,m) = b(ip,m)
               b(ip,m) = tmp
            enddo
         endif
      enddo
      do k = 1,n
         do i = k+1,n
            do m = 1,nrhs
               b(i,m) = b(i,m) - a(i,k)*b(k,m)
            enddo
         enddo
      enddo
      do i = n,1,-1
         do m = 1,nrhs
            tmp = b(i,m)
            do j = i+1,n
               tmp = tmp - a(i,j)*b(j,m)
            enddo
            b(i,m) = tmp*a(i,i)
         enddo
      enddo

      return
      end
c
c
c
      subroutine l3d_reg_slp(iregord,u,val)
c
c  The local regularized single layer kernel on the surface,
c
c    val = L_S(u) = phi(sqrt(u)) (1-u) P_S(u),
c
c  for 0 <= u < 1, with P_S from l3d_reg_coefs; val = 0 for u >= 1 and
c  for an invalid iregord.
c
c  Input arguments:
c    - iregord: integer *8
c        the regularization order m = 3, 5, ..., 13
c    - u: real *8
c        (r/delta)**2
c
c  Output arguments:
c    - val: real *8
c        the kernel
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 iregord,na,nb,ier
      real *8 u,val,t,wden,acoef(6),bcoef(6),poly
      real *8 tfac

      val = 0.0d0
      if (u.ge.1.0d0) return
      t = 0.0d0
      if (u.gt.0.0d0) t = dsqrt(u)
      call l3d_prol_win(t,wden)
      call l3d_reg_coefs(iregord,acoef,bcoef,na,nb,ier)
      if (ier.ne.0) return

      poly = 0.0d0
      do i = na,1,-1
         poly = poly*u + acoef(i)
      enddo
      tfac = 1.0d0-u
      val = wden*tfac*poly

      return
      end
c
c
c
      subroutine l3d_reg_dlp(iregord,u,val)
c
c  The local regularized double layer kernel on the surface,
c
c    val = L_D(u) = -2 dL_S/du
c        = -phi'(sqrt(u))/sqrt(u) (1-u) P_S(u)
c          - 2 phi(sqrt(u)) d/du [(1-u) P_S(u)],
c
c  for 0 <= u < 1; val = 0 for u >= 1 and for an invalid iregord.
c
c  Input arguments:
c    - iregord: integer *8
c        the regularization order m = 3, 5, ..., 13
c    - u: real *8
c        (r/delta)**2
c
c  Output arguments:
c    - val: real *8
c        the kernel
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 iregord,na,nb,ier
      real *8 u,val,t,wden,wpt,acoef(6),bcoef(6)
      real *8 poly,dpoly,g,dg,tfac

      val = 0.0d0
      if (u.ge.1.0d0) return
      t = 0.0d0
      if (u.gt.0.0d0) t = dsqrt(u)
      call l3d_prol_win(t,wden)
      call l3d_prol_dwin(t,wpt)
      call l3d_reg_coefs(iregord,acoef,bcoef,na,nb,ier)
      if (ier.ne.0 .or. na.le.0) return

      poly = 0.0d0
      do i = na,1,-1
         poly = poly*u + acoef(i)
      enddo
      dpoly = 0.0d0
      do i = na,2,-1
         dpoly = dpoly*u + dble(i-1)*acoef(i)
      enddo
      tfac = 1.0d0-u
      g = tfac*poly
      dg = tfac*dpoly - poly
      val = -wpt*g - 2.0d0*wden*dg

      return
      end
c
c
c
      subroutine l3d_reg_slptab(iregord,smax,nord,
     1     nint,ptab)
c
c  Power-basis table of the kernel L_S of l3d_reg_slp on nint equal
c  intervals of [0,smax**2] in u.
c
c  Input arguments:
c    - iregord: integer *8
c        the regularization order m = 3, 5, ..., 13
c    - smax: real *8
c        the table covers 0 <= u <= smax**2
c    - nord: integer *8
c        the number of coefficients on each interval
c    - nint: integer *8
c        the number of intervals
c
c  Output arguments:
c    - ptab: real *8 (nord,nint)
c        the power-basis coefficients
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 iregord,nord,nint
      real *8 smax,ptab(nord,nint)
      real *8, allocatable :: ctab(:,:)

      allocate(ctab(nord,nint))
      call l3d_reg_chebtab(1_8,iregord,smax,nord,nint,ctab)
      call drq_cheb2pow(nord,nint,ctab,ptab)
      deallocate(ctab)

      return
      end
c
c
c
      subroutine l3d_reg_dlptab(iregord,smax,nord,
     1     nint,ptab)
c
c  Power-basis table of the kernel L_D of l3d_reg_dlp on nint equal
c  intervals of [0,smax**2] in u.
c
c  Input arguments:
c    - iregord: integer *8
c        the regularization order m = 3, 5, ..., 13
c    - smax: real *8
c        the table covers 0 <= u <= smax**2
c    - nord: integer *8
c        the number of coefficients on each interval
c    - nint: integer *8
c        the number of intervals
c
c  Output arguments:
c    - ptab: real *8 (nord,nint)
c        the power-basis coefficients
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 iregord,nord,nint
      real *8 smax,ptab(nord,nint)
      real *8, allocatable :: ctab(:,:)

      allocate(ctab(nord,nint))
      call l3d_reg_chebtab(2_8,iregord,smax,nord,nint,ctab)
      call drq_cheb2pow(nord,nint,ctab,ptab)
      deallocate(ctab)

      return
      end
c
c
c
      subroutine l3d_gauss_slptab(iregord,
     1     smax,nord,nint,ptab)
c
c  Power-basis table of the kernel L_S of the Gaussian window
c  (l3d_gauss_slp) on nint equal intervals of [0,smax**2] in u.
c
c  Input arguments:
c    - iregord: integer *8
c        the regularization order m = 3, 5, ..., 11
c    - smax: real *8
c        the table covers 0 <= u <= smax**2
c    - nord: integer *8
c        the number of coefficients on each interval
c    - nint: integer *8
c        the number of intervals
c
c  Output arguments:
c    - ptab: real *8 (nord,nint)
c        the power-basis coefficients
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 iregord,nord,nint
      real *8 smax,ptab(nord,nint)
      real *8, allocatable :: ctab(:,:)

      allocate(ctab(nord,nint))
      call l3d_reg_chebtab(11_8,iregord,smax,nord,nint,ctab)
      call drq_cheb2pow(nord,nint,ctab,ptab)
      deallocate(ctab)

      return
      end
c
c
c
      subroutine l3d_gauss_dlptab(iregord,
     1     smax,nord,nint,ptab)
c
c  Power-basis table of the kernel L_D of the Gaussian window
c  (l3d_gauss_dlp) on nint equal intervals of [0,smax**2] in u.
c
c  Input arguments:
c    - iregord: integer *8
c        the regularization order m = 3, 5, ..., 11
c    - smax: real *8
c        the table covers 0 <= u <= smax**2
c    - nord: integer *8
c        the number of coefficients on each interval
c    - nint: integer *8
c        the number of intervals
c
c  Output arguments:
c    - ptab: real *8 (nord,nint)
c        the power-basis coefficients
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 iregord,nord,nint
      real *8 smax,ptab(nord,nint)
      real *8, allocatable :: ctab(:,:)

      allocate(ctab(nord,nint))
      call l3d_reg_chebtab(12_8,iregord,smax,nord,nint,ctab)
      call drq_cheb2pow(nord,nint,ctab,ptab)
      deallocate(ctab)

      return
      end
c
c
c
      subroutine l3d_reg_chebtab(ikind,iregord,smax,nord,
     1     nint,dtab)
c
c  Chebyshev table of one local regularized kernel on nint equal
c  intervals of [0,smax**2] in u: ikind = 1 for L_S and 2 for L_D of
c  the prolate window, 11 for L_S and 12 for L_D of the Gaussian window;
c  other values of ikind give zeros.  Nothing is done for nord < 2.
c
c  Input arguments:
c    - ikind: integer *8
c        the kernel
c    - iregord: integer *8
c        the regularization order m
c    - smax: real *8
c        the table covers 0 <= u <= smax**2
c    - nord: integer *8
c        the number of coefficients on each interval
c    - nint: integer *8
c        the number of intervals
c
c  Output arguments:
c    - dtab: real *8 (nord,nint)
c        the Chebyshev coefficients
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 ikind,iregord,nord,nint
      real *8 smax,dtab(nord,nint)
      real *8 pi,umax,binsize,a,theta,x,u,fv,sum,coef,wj

      pi = 4.0d0*datan(1.0d0)
      umax = smax*smax
      binsize = umax/nint
      ncheb = nord - 1
      if (ncheb.le.0) return

      do i = 1,nint
         a = (i-1)*binsize
         do k = 1,nord
            sum = 0.0d0
            do j = 1,nord
               theta = (j-1)*pi/ncheb
               x = dcos(theta)
               u = a + 0.5d0*binsize*(x+1.0d0)
c              the prolate kernels vanish for u >= 1, and the double
c              layer jumps there; an interval ending at u = 1 takes
c              the limit from the left
               if (j.eq.1 .and. dabs(u-1.0d0).le.1.0d-12)
     1            u = 1.0d0 - 1.0d-14
               if (ikind.eq.1) then
                  call l3d_reg_slp(iregord,u,fv)
               else if (ikind.eq.2) then
                  call l3d_reg_dlp(iregord,u,fv)
               else if (ikind.eq.11) then
                  call l3d_gauss_slp(
     1               iregord,u,fv)
               else if (ikind.eq.12) then
                  call l3d_gauss_dlp(
     1               iregord,u,fv)
               else
                  fv = 0.0d0
               endif
               wj = 1.0d0
               if (j.eq.1 .or. j.eq.nord) wj = 0.5d0
               sum = sum + wj*fv*dcos((k-1)*theta)
            enddo
            coef = 2.0d0*sum/ncheb
            if (k.eq.1 .or. k.eq.nord) coef = 0.5d0*coef
            dtab(k,i) = coef
         enddo
      enddo

      return
      end
c
c
c
      subroutine l3d_gauss_poly(iregord,u,poly,
     1   dpoly,ier)
c
c  The polynomial p of the local regularized kernels of the Gaussian
c  window, L_S(u) = (2/sqrt(pi)) exp(-u) p(u), and its derivative, in
c  closed form for m = 3, 5, 7, 9, 11.  The kernel reproduces the
c  moments of order 0 to q-1 of the residual kernel erfc(t)/t on
c  [0,infinity).
c
c  Input arguments:
c    - iregord: integer *8
c        the regularization order m = 3, 5, 7, 9, or 11
c    - u: real *8
c        (r/delta)**2
c
c  Output arguments:
c    - poly: real *8
c        p(u)
c    - dpoly: real *8
c        p'(u)
c    - ier: integer *8
c        error code: 0 on success, 4 for other orders (poly = dpoly = 0)
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 iregord,ier
      real *8 u,poly,dpoly

      ier = 0
      if (iregord.eq.3) then
         poly = 1.0d0
         dpoly = 0.0d0
      else if (iregord.eq.5) then
         poly = 5.0d0/3.0d0 - 2.0d0*u/3.0d0
         dpoly = -2.0d0/3.0d0
      else if (iregord.eq.7) then
         poly = 11.0d0/5.0d0 - 26.0d0*u/15.0d0
     1      + 4.0d0*u*u/15.0d0
         dpoly = -26.0d0/15.0d0 + 8.0d0*u/15.0d0
      else if (iregord.eq.9) then
         poly = 93.0d0/35.0d0 - 326.0d0*u/105.0d0
     1      + 20.0d0*u*u/21.0d0 - 8.0d0*u*u*u/105.0d0
         dpoly = -326.0d0/105.0d0 + 40.0d0*u/21.0d0
     1      - 8.0d0*u*u/35.0d0
      else if (iregord.eq.11) then
         poly = 193.0d0/63.0d0 - 298.0d0*u/63.0d0
     1      + 76.0d0*u*u/35.0d0 - 328.0d0*u*u*u/945.0d0
     2      + 16.0d0*u*u*u*u/945.0d0
         dpoly = -298.0d0/63.0d0 + 152.0d0*u/35.0d0
     1      - 328.0d0*u*u/315.0d0
     2      + 64.0d0*u*u*u/945.0d0
      else
         ier = 4
         poly = 0.0d0
         dpoly = 0.0d0
      endif

      return
      end
c
c
c
      subroutine l3d_gauss_slp(iregord,
     1   u,val)
c
c  The local regularized single layer kernel of the Gaussian window,
c  val = (2/sqrt(pi)) exp(-u) p(u) with p from l3d_gauss_poly; val = 0
c  for an invalid iregord.
c
c  Input arguments:
c    - iregord: integer *8
c        the regularization order m = 3, 5, 7, 9, or 11
c    - u: real *8
c        (r/delta)**2
c
c  Output arguments:
c    - val: real *8
c        the kernel
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 iregord,ier
      real *8 u,val,poly,dpoly,pi,wg

      pi = 4.0d0*datan(1.0d0)
      call l3d_gauss_poly(iregord,u,poly,dpoly,ier)
      if (ier.ne.0) then
         val = 0.0d0
         return
      endif
      wg = 2.0d0/dsqrt(pi)*dexp(-u)
      val = wg*poly

      return
      end
c
c
c
      subroutine l3d_gauss_dlp(iregord,
     1   u,val)
c
c  The local regularized double layer kernel of the Gaussian window,
c  -2 times the derivative in u of that of l3d_gauss_slp,
c  val = (2/sqrt(pi)) exp(-u) (2 p(u) - 2 p'(u)); val = 0 for an
c  invalid iregord.
c
c  Input arguments:
c    - iregord: integer *8
c        the regularization order m = 3, 5, 7, 9, or 11
c    - u: real *8
c        (r/delta)**2
c
c  Output arguments:
c    - val: real *8
c        the kernel
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 iregord,ier
      real *8 u,val,poly,dpoly,pi,wg

      pi = 4.0d0*datan(1.0d0)
      call l3d_gauss_poly(iregord,u,poly,dpoly,ier)
      if (ier.ne.0) then
         val = 0.0d0
         return
      endif
      wg = 2.0d0/dsqrt(pi)*dexp(-u)
      val = wg*(2.0d0*poly - 2.0d0*dpoly)

      return
      end
c
c
c
      integer *8 function l3d_simd_order(n)
c
c  The smallest of the table orders 11, 13, 16, 18, 20, 21, 23, 24,
c  27, 28, 30, 32, 33, 36 that is at least n, and 36 if n > 36.  The
c  single-polynomial tables of these orders have SIMD kernels in
c  src/local/direct_simd.cpp.
c
c  Input arguments:
c    - n: integer *8
c        the lowest acceptable order
c
      implicit none
      integer *8 n,i,ns(14)
      data ns/11,13,16,18,20,21,23,24,27,28,30,32,33,36/
      l3d_simd_order = ns(14)
      do i = 1,14
         if (ns(i).ge.n) then
            l3d_simd_order = ns(i)
            return
         endif
      enddo
      return
      end
