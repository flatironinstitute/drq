c
c  This file contains the mollified part with the Gaussian window,
c  evaluated by a direct sum.  It is kept for comparisons with the
c  prolate window only.
c
c  Routines in this file:
c    - l3d_gauss_direct: mollified potentials with the Gaussian window
c
      subroutine l3d_gauss_direct(delta,ntarg,
     1   targs,itargid,npot,nsrc,srcvals,qwts,slpden,dlpden,
     2   iker,pot,timeinfo,ier)
c
c  Add to pot the mollified potentials with the Gaussian window,
c  without the factor 1/(4 pi), at the targets,
c
c    pot(itargid(i)) += sum_j qwts(j) [ slpden(j) erf(r/delta)/r
c         - dlpden(j) n_j.(x_i-y_j) s(r/delta)/r**3 ],
c
c  with x_i = targs(:,i), y_j = srcvals(1:3,j), n_j = srcvals(10:12,j),
c  r = |x_i-y_j|, and s(t) = erf(t) - 2 t exp(-t**2)/sqrt(pi), so that
c  the second term is minus the derivative of the first along n_j at
c  y_j.
c  The sum is direct, at the cost O(ntarg*nsrc).  Targets with
c  itargid(i) outside 1..npot are skipped.
c
c  Input arguments:
c    - delta: real *8
c        the cutoff
c    - ntarg: integer *8
c        number of targets
c    - targs: real *8 (3,ntarg)
c        the targets
c    - itargid: integer *8 (ntarg)
c        index in pot of each target
c    - npot: integer *8
c        length of pot
c    - nsrc: integer *8
c        number of sources
c    - srcvals: real *8 (12,nsrc)
c        the sources in rows 1:3 and their unit normals in rows 10:12
c    - qwts: real *8 (nsrc)
c        quadrature weights of the sources
c    - slpden: real *8 (nsrc)
c        single layer density
c    - dlpden: real *8 (nsrc)
c        double layer density
c    - iker: integer *8
c        1 for the single layer potential, 2 for the double layer
c        potential, 3 for both
c
c  Input/output arguments:
c    - pot: real *8 (npot)
c        incremented by the potentials at the targets
c
c  Output arguments:
c    - timeinfo: real *8 (10)
c        timeinfo(1) is the time of the sum, the other entries are zero
c    - ier: integer *8
c        error code: 0 on success, 4 if delta <= 0, 8 if iker is not
c        1, 2 or 3
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 ntarg,npot,nsrc,iker,ier,itargid(ntarg)
      real *8 delta,targs(3,ntarg),srcvals(12,nsrc)
      real *8 qwts(nsrc),slpden(nsrc),dlpden(nsrc)
      real *8 pot(npot),timeinfo(10)
      real *8 pi,w0,small,acc,dx,dy,dz,r2,r,t,wg,s1,s2
      real *8 dot,ks,dk,t0,t1,sd,drq_wtime

      ier = 0
      do i = 1,10
         timeinfo(i) = 0.0d0
      enddo
      if (delta.le.0.0d0) then
         ier = 4
         return
      endif
      if (iker.lt.1 .or. iker.gt.3) then
         ier = 8
         return
      endif
      t0 = drq_wtime()
      pi = 4.0d0*datan(1.0d0)
      w0 = 2.0d0/dsqrt(pi)
      small = 1.0d-13*delta

C$OMP PARALLEL DO DEFAULT(SHARED)
C$OMP& PRIVATE(it,j,iout,acc,dx,dy,dz,r2,r,t,wg,s1,s2,dot,ks,dk,sd)
      do it = 1,ntarg
         iout = itargid(it)
         if (iout.lt.1 .or. iout.gt.npot) goto 200
         acc = 0.0d0
         do j = 1,nsrc
            dx = targs(1,it) - srcvals(1,j)
            dy = targs(2,it) - srcvals(2,j)
            dz = targs(3,it) - srcvals(3,j)
            r2 = dx*dx + dy*dy + dz*dz
c           the limits of the kernels at r = 0
            if (r2.le.small*small) then
               if (iker.ne.2) then
                  ks = w0/delta
                  acc = acc + slpden(j)*qwts(j)*ks
               endif
               if (iker.ne.1) then
                  dot = srcvals(10,j)*dx + srcvals(11,j)*dy
     1               + srcvals(12,j)*dz
                  dk = dot*(4.0d0/(3.0d0*dsqrt(pi)))
     1               /(delta*delta*delta)
                  sd = dlpden(j)
                  acc = acc - sd*qwts(j)*dk
               endif
            else
               r = dsqrt(r2)
               t = r/delta
               wg = w0*dexp(-t*t)
               s1 = derf(t)
               if (iker.ne.2) then
                  ks = s1/r
                  acc = acc + slpden(j)*qwts(j)*ks
               endif
               if (iker.ne.1) then
                  s2 = s1 - t*wg
                  dot = srcvals(10,j)*dx + srcvals(11,j)*dy
     1               + srcvals(12,j)*dz
                  dk = dot*s2/(r2*r)
                  sd = dlpden(j)
                  acc = acc - sd*qwts(j)*dk
               endif
            endif
         enddo
         pot(iout) = pot(iout) + acc
  200    continue
      enddo
C$OMP END PARALLEL DO

      t1 = drq_wtime()
      timeinfo(1) = t1 - t0

      return
      end
