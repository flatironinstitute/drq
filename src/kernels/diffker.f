c
c  This file contains the tables of the difference kernels between the
c  cutoffs delta_0 and delta = delta_0/rho (l3d_diffker_slp and
c  l3d_diffker_dlp in prolate_window.f), in u = (r/delta_0)**2 on
c  [0,smax**2], and the conversion of Chebyshev tables to the power
c  basis used by all kernel tables.
c
c  A table on nint equal intervals in u holds, on interval i, the
c  coefficients of the interpolant at the nord Chebyshev extreme points
c  of the interval; on the first interval they include u = 0, where the
c  kernels take their limits.  Chebyshev tables hold the coefficients
c  ctab(k,i) of T_{k-1}(x), power-basis tables the coefficients
c  ptab(k,i) of x**(k-1), where x in [-1,1] is the variable of the
c  interval.
c
c  Routines in this file:
c    - l3d_diffker_tabpars: order and number of intervals of the tables
c    - l3d_diffker_slptab: power-basis table of the single layer
c        difference kernel
c    - l3d_diffker_dlptab: power-basis table of the double layer
c        difference kernel
c    - drq_cheb2pow: Chebyshev to power-basis coefficients
c    - l3d_diffker_chebtab: Chebyshev table of one difference kernel
c
      subroutine l3d_diffker_tabpars(eps,smax,nord,nintervals)
c
c  The order and the number of intervals of the difference-kernel
c  tables on [0,smax**2] in u; the window is built for eps
c  (l3d_prol_seteps).  For smax <= 1 the tables are single
c  polynomials: nord is the lowest order that meets eps/2 of the
c  kernel's maximum (tests/kernels/test_diffker.f90) for eps rounded
c  down to a power of ten from 1e-4 to 1e-12, rounded up by
c  l3d_simd_order.  For a ratio rho > 2 of the cutoffs, 1 - Phi(rho t)
c  varies on a range of u (2/rho)**2 times as long as for rho = 2, and
c  the number of intervals is ceiling((rho/2)**2).  For smax > 1 the
c  tables are piecewise polynomials of order 6 to 12 on intervals of
c  length at most 0.125 to 0.05 in u, depending on eps.
c
c  Input arguments:
c    - eps: real *8
c        the accuracy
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
      integer *8 nord,nintervals
      real *8 eps,smax,umax,h,rho
      integer *8 ndiff(4:12),l3d_simd_order
c     lowest orders for eps = 10**(-4) to 10**(-12)
      data ndiff/13,15,18,21,24,27,30,33,36/

      call l3d_prol_seteps(eps)

      umax = smax*smax
      if (smax.le.1.000001d0) then
         nintervals = 1
         id = ceiling(-log10(eps)-1.0d-6)
         id = min(max(id,4),12)
         nord = l3d_simd_order(ndiff(id))
         call l3d_diffker_getrho(rho)
         if (rho.gt.2.0d0) nintervals = nintervals
     1      *ceiling((rho/2.0d0)**2,8)
      else
         if (eps.ge.1.0d-4) then
            nord = 6
            h = 0.125d0
         else if (eps.ge.1.0d-5) then
            nord = 7
            h = 0.1d0
         else if (eps.ge.1.0d-7) then
            nord = 9
            h = 0.08d0
         else
            nord = 12
            h = 0.05d0
         endif
         nintervals = int(umax/h)
         if (dble(nintervals)*h.lt.umax)
     1      nintervals = nintervals + 1
         if (nintervals.lt.1) nintervals = 1
      endif

      return
      end
c
c
c
      subroutine l3d_diffker_slptab(smax,nord,nint,
     1     ptab)
c
c  Power-basis table of the single layer difference kernel
c  (l3d_diffker_slp) on nint equal intervals of [0,smax**2] in u.
c
c  Input arguments:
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
      integer *8 nord,nint
      real *8 smax,ptab(nord,nint)
      real *8, allocatable :: ctab(:,:)

      allocate(ctab(nord,nint))
      call l3d_diffker_chebtab(1_8,smax,nord,nint,
     1   ctab)
      call drq_cheb2pow(nord,nint,ctab,ptab)
      deallocate(ctab)

      return
      end
c
c
c
      subroutine l3d_diffker_dlptab(smax,nord,nint,
     1     ptab)
c
c  Power-basis table of the radial factor of the double layer
c  difference kernel (l3d_diffker_dlp) on nint equal intervals of
c  [0,smax**2] in u.
c
c  Input arguments:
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
      integer *8 nord,nint
      real *8 smax,ptab(nord,nint)
      real *8, allocatable :: ctab(:,:)

      allocate(ctab(nord,nint))
      call l3d_diffker_chebtab(2_8,smax,nord,nint,
     1   ctab)
      call drq_cheb2pow(nord,nint,ctab,ptab)
      deallocate(ctab)

      return
      end
c
c
c
      subroutine drq_cheb2pow(nord,nint,ctab,ptab)
c
c  Converts on each interval the Chebyshev coefficients ctab(k,i) of
c  T_{k-1}(x) to the power-basis coefficients ptab(k,i) of x**(k-1),
c  by the explicit coefficients of T_0, ..., T_7 for nord <= 8 and by
c  the three-term recurrence for nord > 8.
c
c  Input arguments:
c    - nord: integer *8
c        the number of coefficients on each interval
c    - nint: integer *8
c        the number of intervals
c    - ctab: real *8 (nord,nint)
c        the Chebyshev coefficients
c
c  Output arguments:
c    - ptab: real *8 (nord,nint)
c        the power-basis coefficients
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 nord,nint
      real *8 ctab(nord,nint),ptab(nord,nint)
      real *8, allocatable :: t0(:),t1(:),t2(:)

      if (nord.gt.8) allocate(t0(nord),t1(nord),t2(nord))
      do i = 1,nint
         do j = 1,nord
            ptab(j,i) = 0.0d0
         enddo
         if (nord.gt.8) then
            do j = 1,nord
               t0(j) = 0.0d0
               t1(j) = 0.0d0
               t2(j) = 0.0d0
            enddo
            t0(1) = 1.0d0
            do j = 1,nord
               ptab(j,i) = ptab(j,i) + ctab(1,i)*t0(j)
            enddo
            if (nord.ge.2) then
               t1(2) = 1.0d0
               do j = 1,nord
                  ptab(j,i) = ptab(j,i) + ctab(2,i)*t1(j)
               enddo
            endif
            do k = 3,nord
               do j = 1,nord
                  t2(j) = -t0(j)
               enddo
               do j = 2,nord
                  t2(j) = t2(j) + 2.0d0*t1(j-1)
               enddo
               do j = 1,nord
                  ptab(j,i) = ptab(j,i) + ctab(k,i)*t2(j)
               enddo
               do j = 1,nord
                  t0(j) = t1(j)
                  t1(j) = t2(j)
               enddo
            enddo
            goto 100
         endif
         if (nord.ge.1) then
            ptab(1,i) = ptab(1,i) + ctab(1,i)
         endif
         if (nord.ge.2) then
            ptab(2,i) = ptab(2,i) + ctab(2,i)
         endif
         if (nord.ge.3) then
            ptab(1,i) = ptab(1,i) - ctab(3,i)
            ptab(3,i) = ptab(3,i) + 2.0d0*ctab(3,i)
         endif
         if (nord.ge.4) then
            ptab(2,i) = ptab(2,i) - 3.0d0*ctab(4,i)
            ptab(4,i) = ptab(4,i) + 4.0d0*ctab(4,i)
         endif
         if (nord.ge.5) then
            ptab(1,i) = ptab(1,i) + ctab(5,i)
            ptab(3,i) = ptab(3,i) - 8.0d0*ctab(5,i)
            ptab(5,i) = ptab(5,i) + 8.0d0*ctab(5,i)
         endif
         if (nord.ge.6) then
            ptab(2,i) = ptab(2,i) + 5.0d0*ctab(6,i)
            ptab(4,i) = ptab(4,i) - 20.0d0*ctab(6,i)
            ptab(6,i) = ptab(6,i) + 16.0d0*ctab(6,i)
         endif
         if (nord.ge.7) then
            ptab(1,i) = ptab(1,i) - ctab(7,i)
            ptab(3,i) = ptab(3,i) + 18.0d0*ctab(7,i)
            ptab(5,i) = ptab(5,i) - 48.0d0*ctab(7,i)
            ptab(7,i) = ptab(7,i) + 32.0d0*ctab(7,i)
         endif
         if (nord.ge.8) then
            ptab(2,i) = ptab(2,i) - 7.0d0*ctab(8,i)
            ptab(4,i) = ptab(4,i) + 56.0d0*ctab(8,i)
            ptab(6,i) = ptab(6,i) - 112.0d0*ctab(8,i)
            ptab(8,i) = ptab(8,i) + 64.0d0*ctab(8,i)
         endif
 100     continue
      enddo
      if (nord.gt.8) deallocate(t0,t1,t2)

      return
      end
c
c
c
      subroutine l3d_diffker_chebtab(ikind,smax,
     1   nord,nint,dtab)
c
c  Chebyshev table of one difference kernel on nint equal intervals of
c  [0,smax**2] in u: ikind = 1 for the single layer kernel
c  (l3d_diffker_slp), any other value for the radial factor of the
c  double layer kernel (l3d_diffker_dlp).  Nothing is done for
c  nord < 2.
c
c  Input arguments:
c    - ikind: integer *8
c        the kernel: 1 single layer, 2 double layer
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
      integer *8 ikind,nord,nint,i,j,k,ncheb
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
               if (ikind.eq.1) then
                  call l3d_diffker_slp(u,fv)
               else
                  call l3d_diffker_dlp(u,fv)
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
