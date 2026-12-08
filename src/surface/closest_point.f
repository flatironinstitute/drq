c
c  This file contains the closest point to a target xz on a curved
c  triangular patch (iptype = 1) whose chart X(u,v) over the reference
c  triangle T_0 = {(u,v): u >= 0, v >= 0, u+v <= 1} is given by the
c  Koornwinder coefficients srccoefs(1:3,*); srccoefs(4:9,*) hold the
c  coefficients of X_u and X_v.  Newton's method in (u,v) looks for a
c  stationary point of |xz - X(u,v)|**2/2 in T_0.  If it does not
c  converge to one, projected Gauss-Newton on each of the three edges
c
c     edge 1: u + v = 1, parametrized by t -> (t, 1-t)
c     edge 2: u = 0,     parametrized by t -> (0, t)
c     edge 3: v = 0,     parametrized by t -> (t, 0)
c
c  gives a closest point on the boundary of the patch, and the best of
c  the three is taken.  The position of the closest point is returned
c  in info: 0 inside the patch, 1 on an edge, 2 at a corner.
c
c  Routines in this file:
c    - drq_patch_eval_d1: chart and its first derivatives
c    - drq_patch_eval_d2: chart and its first and second derivatives
c    - drq_proj_init_uv: (u,v) of the node of a patch closest to xz
c    - drq_proj_clip_uv: move (u,v) into T_0
c    - drq_proj_newton: Newton's method in T_0
c    - drq_proj_edge: projected Gauss-Newton on an edge of T_0
c    - drq_proj_edge_uv: (u,v) of a point of an edge of T_0
c    - drq_proj_patch: closest point on a patch, from the nearest node
c    - drq_proj_patch_newton: closest point on a patch by Newton's
c        method alone
c    - drq_proj_normal: unit normal, distance and signed distance at
c        the closest point
c    - drq_proj_patch_uv0: closest point on a patch, from a given
c        (u,v)
c
      subroutine drq_patch_eval_d1(norder,npols,srccoefs,uv,
     1     x,xu,xv)
c
c  The chart x = X(u,v) of a patch and its derivatives xu and xv at
c  uv, from the Koornwinder coefficients of x; npols <= 2000.
c
c  Input arguments:
c    - norder: integer *8
c        order of the patch
c    - npols: integer *8
c        number of coefficients, (norder+1)*(norder+2)/2
c    - srccoefs: real *8 (9,npols)
c        Koornwinder coefficients of x, dx/du and dx/dv on the patch
c    - uv: real *8 (2)
c        point (u,v) of the reference triangle
c
c  Output arguments:
c    - x: real *8 (3)
c        X(u,v)
c    - xu: real *8 (3)
c        dX/du at uv
c    - xv: real *8 (3)
c        dX/dv at uv
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 norder,npols
      real *8 srccoefs(9,npols),uv(2),x(3),xu(3),xv(3)
      real *8 pols(2000),ders(2,2000)

      call drq_koorn_ders(uv,norder,npols,pols,ders)
      do m = 1,3
         x(m) = 0.0d0
         xu(m) = 0.0d0
         xv(m) = 0.0d0
         do l = 1,npols
            x(m) = x(m) + srccoefs(m,l)*pols(l)
            xu(m) = xu(m) + srccoefs(m,l)*ders(1,l)
            xv(m) = xv(m) + srccoefs(m,l)*ders(2,l)
         enddo
      enddo

      return
      end

C
C
C
      subroutine drq_patch_eval_d2(norder,npols,srccoefs,uv,
     1     x,xu,xv,xuu,xuv,xvv)
c
c  The chart x = X(u,v) of a patch, its first derivatives xu and xv,
c  and its second derivatives xuu, xuv and xvv at uv.  x, xu and xv
c  come from the expansion of x in srccoefs(1:3,*), the second
c  derivatives from the expansions of dx/du and dx/dv in
c  srccoefs(4:9,*); npols <= 2000.
c
c  Input arguments:
c    - norder: integer *8
c        order of the patch
c    - npols: integer *8
c        number of coefficients, (norder+1)*(norder+2)/2
c    - srccoefs: real *8 (9,npols)
c        Koornwinder coefficients of x, dx/du and dx/dv on the patch
c    - uv: real *8 (2)
c        point (u,v) of the reference triangle
c
c  Output arguments:
c    - x: real *8 (3)
c        X(u,v)
c    - xu: real *8 (3)
c        dX/du at uv
c    - xv: real *8 (3)
c        dX/dv at uv
c    - xuu: real *8 (3)
c        d2X/du2 at uv
c    - xuv: real *8 (3)
c        d2X/dudv at uv
c    - xvv: real *8 (3)
c        d2X/dv2 at uv
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 norder,npols
      real *8 srccoefs(9,npols),uv(2),x(3),xu(3),xv(3)
      real *8 xuu(3),xuv(3),xvv(3)
      real *8 pols(2000),ders(2,2000)

      call drq_koorn_ders(uv,norder,npols,pols,ders)
      do m = 1,3
         x(m) = 0.0d0
         xu(m) = 0.0d0
         xv(m) = 0.0d0
         xuu(m) = 0.0d0
         xuv(m) = 0.0d0
         xvv(m) = 0.0d0
         do l = 1,npols
            x(m) = x(m) + srccoefs(m,l)*pols(l)
            xu(m) = xu(m) + srccoefs(m,l)*ders(1,l)
            xv(m) = xv(m) + srccoefs(m,l)*ders(2,l)
            xuu(m) = xuu(m) + srccoefs(3+m,l)*ders(1,l)
            xuv(m) = xuv(m) + srccoefs(3+m,l)*ders(2,l)
            xvv(m) = xvv(m) + srccoefs(6+m,l)*ders(2,l)
         enddo
      enddo

      return
      end

C
C
C
      subroutine drq_proj_init_uv(xz,norder,npols,srcvals,uv0)
c
c  The starting point of the closest-point iteration: the (u,v) of the
c  node of the patch closest to xz.  The nodes are the
c  Vioreanu-Rokhlin nodes of order norder; npols <= 2000.
c
c  Input arguments:
c    - xz: real *8 (3)
c        target
c    - norder: integer *8
c        order of the patch
c    - npols: integer *8
c        number of nodes of the patch, (norder+1)*(norder+2)/2
c    - srcvals: real *8 (12,npols)
c        nodes of the patch, with derivatives and normals
c
c  Output arguments:
c    - uv0: real *8 (2)
c        (u,v) of the node closest to xz
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 norder,npols
      real *8 xz(3),srcvals(12,npols),uv0(2)
      real *8 uvs(2,2000),dbest,dd

      jbest = 1
      dbest = 1.0d300
      do j = 1,npols
         dd = (xz(1)-srcvals(1,j))**2 + (xz(2)-srcvals(2,j))**2
     1      + (xz(3)-srcvals(3,j))**2
         if (dd.lt.dbest) then
            dbest = dd
            jbest = j
         endif
      enddo
      call drq_vr_nodes(norder,npols,uvs)
      uv0(1) = uvs(1,jbest)
      uv0(2) = uvs(2,jbest)

      return
      end

C
C
C
      subroutine drq_proj_clip_uv(uv)
c
c  Move uv into T_0, for the trial points of the line search:
c  negative coordinates are set to 0; if then u+v > 1, both are
c  reduced by (u+v-1)/2, and if one of them becomes negative, uv is
c  set to the vertex (0,1) or (1,0).
c
c  Input/output arguments:
c    - uv: real *8 (2)
c        point (u,v), moved into T_0
c
      implicit real *8 (a-h,o-z)
      real *8 uv(2),s

      if (uv(1).lt.0.0d0) uv(1) = 0.0d0
      if (uv(2).lt.0.0d0) uv(2) = 0.0d0
      s = uv(1) + uv(2)
      if (s.gt.1.0d0) then
         uv(1) = uv(1) - 0.5d0*(s-1.0d0)
         uv(2) = uv(2) - 0.5d0*(s-1.0d0)
         if (uv(1).lt.0.0d0) then
            uv(1) = 0.0d0
            uv(2) = 1.0d0
         endif
         if (uv(2).lt.0.0d0) then
            uv(1) = 1.0d0
            uv(2) = 0.0d0
         endif
      endif

      return
      end

C
C
C
      subroutine drq_proj_newton(xz,norder,npols,
     1     srccoefs,tol_step,max_iter,uv,x,xu,xv,fval,ok,iconv)
c
c  Newton's method in (u,v) for the minimum over T_0 of
c  f = |xz - X(u,v)|**2/2, with the Gauss-Newton matrix where the
c  Hessian of f is not positive definite.  A backtracking line search,
c  with the trial points moved into T_0 (drq_proj_clip_uv), decreases
c  f, except that moves below 1e-6 are taken without the test.  The
c  iteration stops when the Newton step is below tol_step, when it
c  points out of T_0 from the boundary, when the Gauss-Newton matrix
c  is singular or the line search fails, or after max_iter steps.
c
c  Input arguments:
c    - xz: real *8 (3)
c        target
c    - norder: integer *8
c        order of the patch
c    - npols: integer *8
c        number of coefficients, (norder+1)*(norder+2)/2
c    - srccoefs: real *8 (9,npols)
c        Koornwinder coefficients of x, dx/du and dx/dv on the patch
c    - tol_step: real *8
c        tolerance for the length of the Newton step
c    - max_iter: integer *8
c        largest number of Newton steps
c
c  Input/output arguments:
c    - uv: real *8 (2)
c        starting point in T_0; the final iterate on output
c
c  Output arguments:
c    - x: real *8 (3)
c        X at the final iterate
c    - xu: real *8 (3)
c        dX/du at the final iterate
c    - xv: real *8 (3)
c        dX/dv at the final iterate
c    - fval: real *8
c        f at the final iterate
c    - ok: integer *8
c        1 if the final iterate is in T_0, 0 otherwise
c    - iconv: integer *8
c        1 if the final iterate is a stationary point: the last full
c        step was below tol_step, or below 1e-6 and pointing out of
c        T_0 from its boundary; 0 otherwise
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 norder,npols,max_iter,ok,iconv
      real *8 xz(3),srccoefs(9,npols),uv(2),x(3),xu(3),xv(3)
      real *8 tol_step,fval
      real *8 xuu(3),xuv(3),xvv(3),res(3)
      real *8 g1,g2,h11,h12,h22,det,du,dv,alpha
      real *8 uvtry(2),xtry(3),xutry(3),xvtry(3),ftry,fcur
      real *8 xuutry(3),xuvtry(3),xvvtry(3)

      ok = 0
      iconv = 0
      call drq_patch_eval_d2(norder,npols,srccoefs,uv,x,xu,xv,
     1     xuu,xuv,xvv)
      fcur = 0.0d0
      do m = 1,3
         res(m) = xz(m) - x(m)
         fcur = fcur + res(m)*res(m)
      enddo
      fcur = 0.5d0*fcur

      do iter = 1,max_iter
         g1 = -(xu(1)*res(1) + xu(2)*res(2) + xu(3)*res(3))
         g2 = -(xv(1)*res(1) + xv(2)*res(2) + xv(3)*res(3))
         h11 = xu(1)*xu(1) + xu(2)*xu(2) + xu(3)*xu(3)
         h12 = xu(1)*xv(1) + xu(2)*xv(2) + xu(3)*xv(3)
         h22 = xv(1)*xv(1) + xv(2)*xv(2) + xv(3)*xv(3)
         a11 = h11 - (res(1)*xuu(1) + res(2)*xuu(2) + res(3)*xuu(3))
         a12 = h12 - (res(1)*xuv(1) + res(2)*xuv(2) + res(3)*xuv(3))
         a22 = h22 - (res(1)*xvv(1) + res(2)*xvv(2) + res(3)*xvv(3))
         det = a11*a22 - a12*a12
         if (a11.gt.0.0d0 .and. det.gt.0.0d0) then
            h11 = a11
            h12 = a12
            h22 = a22
         else
            det = h11*h22 - h12*h12
            if (det.le.0.0d0) goto 100
         endif
         du = -(h22*g1 - h12*g2)/det
         dv = -(-h12*g1 + h11*g2)/det
         if (dsqrt(du*du+dv*dv).lt.tol_step) then
            iconv = 1
            goto 100
         endif

C        on the boundary with the step pointing out of T_0: the minimum
C        over the patch is on its boundary, which the edge solves find.
C        A step below 1e-6 means a stationary point on the boundary, as
C        when the closest point lies on an edge shared with a neighbor.
         if (uv(1).le.0.0d0 .or. uv(2).le.0.0d0 .or.
     1        uv(1)+uv(2).ge.1.0d0-1.0d-14) then
            uvtry(1) = uv(1) + du
            uvtry(2) = uv(2) + dv
            if (uvtry(1).lt.0.0d0 .or. uvtry(2).lt.0.0d0 .or.
     1           uvtry(1)+uvtry(2).gt.1.0d0) then
               if (dsqrt(du*du+dv*dv).lt.1.0d-6) iconv = 1
               goto 100
            endif
         endif

         alpha = 1.0d0
         do ils = 1,20
            uvtry(1) = uv(1) + alpha*du
            uvtry(2) = uv(2) + alpha*dv
            call drq_proj_clip_uv(uvtry)
            step = dsqrt((uvtry(1)-uv(1))**2 + (uvtry(2)-uv(2))**2)
C           the step leaves T_0 from a boundary point: stop
            if (step.lt.1.0d-15) goto 100
            call drq_patch_eval_d2(norder,npols,srccoefs,
     1           uvtry,xtry,xutry,xvtry,xuutry,xuvtry,xvvtry)
            ftry = 0.0d0
            do m = 1,3
               ftry = ftry + (xz(m)-xtry(m))**2
            enddo
            ftry = 0.5d0*ftry
C           steps below 1e-6 are taken without the descent test, which
C           rounding can defeat close to the minimum
            if (ftry.le.fcur .or. step.lt.1.0d-6) then
               uv(1) = uvtry(1)
               uv(2) = uvtry(2)
               do m = 1,3
                  x(m) = xtry(m)
                  xu(m) = xutry(m)
                  xv(m) = xvtry(m)
                  xuu(m) = xuutry(m)
                  xuv(m) = xuvtry(m)
                  xvv(m) = xvvtry(m)
                  res(m) = xz(m) - x(m)
               enddo
               fcur = ftry
               goto 50
            endif
            alpha = alpha*0.5d0
         enddo
         goto 100
   50    continue
      enddo
  100 continue

      fval = fcur
      if (uv(1).ge.0.0d0 .and. uv(2).ge.0.0d0
     1     .and. uv(1)+uv(2).le.1.0d0) then
         ok = 1
      else
         ok = 0
      endif

      return
      end

C
C
C
      subroutine drq_proj_edge(xz,norder,npols,srccoefs,
     1     iedge,tol_step,max_iter,tval,uv,x,xu,xv,fval)
c
c  Projected Gauss-Newton for the minimum of f = |xz - X|**2/2 on edge
c  iedge of T_0, parametrized by t in [0,1] (drq_proj_edge_uv): from
c  t = 1/2, t is replaced by t + (xz-X).X_t/|X_t|**2, clipped to
c  [0,1], until it changes by less than tol_step, for at most
c  max_iter steps.
c
c  Input arguments:
c    - xz: real *8 (3)
c        target
c    - norder: integer *8
c        order of the patch
c    - npols: integer *8
c        number of coefficients, (norder+1)*(norder+2)/2
c    - srccoefs: real *8 (9,npols)
c        Koornwinder coefficients of x, dx/du and dx/dv on the patch
c    - iedge: integer *8
c        edge: 1 (u+v = 1), 2 (u = 0), 3 (v = 0)
c    - tol_step: real *8
c        tolerance for the change of t
c    - max_iter: integer *8
c        largest number of steps
c
c  Output arguments:
c    - tval: real *8
c        final t
c    - uv: real *8 (2)
c        (u,v) of the final t
c    - x: real *8 (3)
c        X at uv
c    - xu: real *8 (3)
c        dX/du at uv
c    - xv: real *8 (3)
c        dX/dv at uv
c    - fval: real *8
c        f at uv
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 norder,npols,iedge,max_iter
      real *8 xz(3),srccoefs(9,npols),uv(2),x(3),xu(3),xv(3)
      real *8 tol_step,tval,fval
      real *8 res(3),xt(3),tnumer,tdenom,dt,t,t_new

      t = 0.5d0
      do iter = 1,max_iter
         call drq_proj_edge_uv(iedge,t,uv)
         call drq_patch_eval_d1(norder,npols,srccoefs,uv,
     1        x,xu,xv)
         do m = 1,3
            res(m) = xz(m) - x(m)
         enddo
         if (iedge.eq.1) then
            do m = 1,3
               xt(m) = xu(m) - xv(m)
            enddo
         else if (iedge.eq.2) then
            do m = 1,3
               xt(m) = xv(m)
            enddo
         else
            do m = 1,3
               xt(m) = xu(m)
            enddo
         endif
         tnumer = res(1)*xt(1) + res(2)*xt(2) + res(3)*xt(3)
         tdenom = xt(1)*xt(1) + xt(2)*xt(2) + xt(3)*xt(3)
         if (tdenom.le.0.0d0) goto 200
         dt = tnumer/tdenom
         t_new = t + dt
         if (t_new.lt.0.0d0) t_new = 0.0d0
         if (t_new.gt.1.0d0) t_new = 1.0d0
         if (dabs(t_new-t).lt.tol_step) then
            t = t_new
            goto 200
         endif
         t = t_new
      enddo
  200 continue

      tval = t
      call drq_proj_edge_uv(iedge,t,uv)
      call drq_patch_eval_d1(norder,npols,srccoefs,uv,x,xu,xv)
      fval = 0.0d0
      do m = 1,3
         fval = fval + (xz(m)-x(m))**2
      enddo
      fval = 0.5d0*fval

      return
      end

C
C
C
      subroutine drq_proj_edge_uv(iedge,t,uv)
c
c  The point uv of edge iedge of T_0 with the parameter t in [0,1]:
c  (t,1-t) on edge 1, (0,t) on edge 2, (t,0) on edge 3.
c
c  Input arguments:
c    - iedge: integer *8
c        edge: 1 (u+v = 1), 2 (u = 0), 3 (v = 0)
c    - t: real *8
c        parameter on the edge
c
c  Output arguments:
c    - uv: real *8 (2)
c        point (u,v)
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 iedge
      real *8 t,uv(2)

      if (iedge.eq.1) then
         uv(1) = t
         uv(2) = 1.0d0 - t
      else if (iedge.eq.2) then
         uv(1) = 0.0d0
         uv(2) = t
      else
         uv(1) = t
         uv(2) = 0.0d0
      endif

      return
      end

C
C
C
      subroutine drq_proj_patch(xz,ipatch,npatches,
     1     norders,ixyzs,iptype,npts,srccoefs,srcvals,
     2     tol_step,max_iter,
     3     uv,xstar,normal,dist,zeta,info,ier)
c
c  The closest point xstar to xz on patch ipatch, from the node of the
c  patch closest to xz (drq_proj_init_uv, then drq_proj_patch_uv0):
c  the stationary point found by Newton's method if it converges in
c  T_0, otherwise the best of the three edge solves.  normal is the
c  unit normal at xstar, oriented like the normals in srcvals.
c
c  Input arguments:
c    - xz: real *8 (3)
c        target
c    - ipatch: integer *8
c        patch
c    - npatches: integer *8
c        number of patches
c    - norders: integer *8 (npatches)
c        order of each patch
c    - ixyzs: integer *8 (npatches+1)
c        patch i has the nodes ixyzs(i),...,ixyzs(i+1)-1
c    - iptype: integer *8 (npatches)
c        patch type, must be 1 for patch ipatch
c    - npts: integer *8
c        number of nodes
c    - srccoefs: real *8 (9,npts)
c        Koornwinder coefficients of the nodes and derivatives
c    - srcvals: real *8 (12,npts)
c        node, dx/du, dx/dv and unit normal at each node
c    - tol_step: real *8
c        tolerance for the steps of Newton's method and of the edge
c        solves
c    - max_iter: integer *8
c        largest number of steps of each solve
c
c  Output arguments:
c    - uv: real *8 (2)
c        (u,v) of xstar
c    - xstar: real *8 (3)
c        closest point
c    - normal: real *8 (3)
c        unit normal at xstar
c    - dist: real *8
c        |xz - xstar|
c    - zeta: real *8
c        signed distance (xz - xstar).normal
c    - info: integer *8
c        0 if xstar is inside the patch, 1 on an edge, 2 at a corner
c        (see drq_proj_patch_uv0)
c    - ier: integer *8
c        error code: 0 on success, 4 if ipatch is not in
c        1,...,npatches, 12 if iptype(ipatch) /= 1, 16 if the patch
c        does not have (norder+1)*(norder+2)/2 nodes, 8 if the normal
c        at xstar vanishes
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 ipatch,npatches,npts,max_iter,info,ier
      integer *8 norders(npatches),ixyzs(npatches+1)
      integer *8 iptype(npatches)
      real *8 xz(3),srccoefs(9,npts),srcvals(12,npts),tol_step
      real *8 uv(2),xstar(3),normal(3),dist,zeta
      real *8 uv0(2)

      ier = 0
      if (ipatch.lt.1 .or. ipatch.gt.npatches) then
         ier = 4
         return
      endif
      if (iptype(ipatch).ne.1) then
         ier = 12
         return
      endif
      norder = norders(ipatch)
      npols = (norder+1)*(norder+2)/2
      if (ixyzs(ipatch+1)-ixyzs(ipatch).ne.npols) then
         ier = 16
         return
      endif
      istart = ixyzs(ipatch)

      call drq_proj_init_uv(xz,norder,npols,
     1     srcvals(1,istart),uv0)
      call drq_proj_patch_uv0(xz,ipatch,npatches,
     1     norders,ixyzs,iptype,npts,srccoefs,srcvals,uv0,
     2     tol_step,max_iter,uv,xstar,normal,dist,zeta,info,ier)

      return
      end

C
C
C
      subroutine drq_proj_patch_newton(xz,ipatch,npatches,
     1     norders,ixyzs,iptype,npts,srccoefs,srcvals,tol_step,
     2     max_iter,uv,xstar,normal,dist,zeta,iconv,ier)
c
c  The closest point xstar to xz on patch ipatch by Newton's method
c  alone (drq_proj_newton), from the node of the patch closest to xz.
c  iconv = 1 if the iteration converged to a stationary point of the
c  distance in T_0, which is the closest point of the surface when xz
c  is within the reach of the surface; otherwise xstar, normal, dist
c  and zeta belong to the last iterate.
c
c  Input arguments:
c    - xz: real *8 (3)
c        target
c    - ipatch: integer *8
c        patch
c    - npatches: integer *8
c        number of patches
c    - norders: integer *8 (npatches)
c        order of each patch
c    - ixyzs: integer *8 (npatches+1)
c        patch i has the nodes ixyzs(i),...,ixyzs(i+1)-1
c    - iptype: integer *8 (npatches)
c        patch type, must be 1 for patch ipatch
c    - npts: integer *8
c        number of nodes
c    - srccoefs: real *8 (9,npts)
c        Koornwinder coefficients of the nodes and derivatives
c    - srcvals: real *8 (12,npts)
c        node, dx/du, dx/dv and unit normal at each node
c    - tol_step: real *8
c        tolerance for the Newton step
c    - max_iter: integer *8
c        largest number of Newton steps
c
c  Output arguments:
c    - uv: real *8 (2)
c        (u,v) of xstar
c    - xstar: real *8 (3)
c        final iterate
c    - normal: real *8 (3)
c        unit normal at xstar, as in drq_proj_patch
c    - dist: real *8
c        |xz - xstar|
c    - zeta: real *8
c        signed distance (xz - xstar).normal
c    - iconv: integer *8
c        1 if the iteration converged in T_0, 0 otherwise
c    - ier: integer *8
c        error code: 0 on success, 12 if iptype(ipatch) /= 1, 16 if
c        the patch does not have (norder+1)*(norder+2)/2 nodes, 8 if
c        the normal at xstar vanishes
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 ipatch,npatches,npts,max_iter,iconv,ier
      integer *8 norders(npatches),ixyzs(npatches+1)
      integer *8 iptype(npatches)
      real *8 xz(3),srccoefs(9,npts),srcvals(12,npts),tol_step
      real *8 uv(2),xstar(3),normal(3),dist,zeta
      real *8 xu(3),xv(3),f
      integer *8 ok,norder,npols,istart

      ier = 0
      iconv = 0
      if (iptype(ipatch).ne.1) then
         ier = 12
         return
      endif
      norder = norders(ipatch)
      npols = (norder+1)*(norder+2)/2
      if (ixyzs(ipatch+1)-ixyzs(ipatch).ne.npols) then
         ier = 16
         return
      endif
      istart = ixyzs(ipatch)
      call drq_proj_init_uv(xz,norder,npols,srcvals(1,istart),uv)
      call drq_proj_newton(xz,norder,npols,
     1     srccoefs(1,istart),tol_step,max_iter,uv,xstar,xu,xv,f,ok,
     2     iconv)
      if (ok.eq.0) iconv = 0
      call drq_proj_normal(xz,npols,srcvals(1,istart),xstar,
     1     xu,xv,normal,dist,zeta,ier)

      return
      end

C
C
C
      subroutine drq_proj_normal(xz,npols,srcvals,xstar,xu,
     1     xv,normal,dist,zeta,ier)
c
c  The unit normal at xstar along xu x xv, oriented like the normal
c  srcvals(10:12,*) at the node of the patch closest to xstar (on a
c  left-handed chart xu x xv points inward), and the distance
c  dist = |xz - xstar| and signed distance zeta = (xz - xstar).normal.
c
c  Input arguments:
c    - xz: real *8 (3)
c        target
c    - npols: integer *8
c        number of nodes of the patch
c    - srcvals: real *8 (12,npols)
c        nodes of the patch, with derivatives and normals
c    - xstar: real *8 (3)
c        point of the patch
c    - xu: real *8 (3)
c        dX/du at xstar
c    - xv: real *8 (3)
c        dX/dv at xstar
c
c  Output arguments:
c    - normal: real *8 (3)
c        unit normal at xstar
c    - dist: real *8
c        |xz - xstar|
c    - zeta: real *8
c        (xz - xstar).normal
c    - ier: integer *8
c        error code: 0 on success, 8 if xu x xv vanishes
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 npols,ier
      real *8 xz(3),srcvals(12,npols),xstar(3),xu(3),xv(3)
      real *8 normal(3),dist,zeta
      real *8 nx,ny,nz,nn

      ier = 0
      nx = xu(2)*xv(3) - xu(3)*xv(2)
      ny = xu(3)*xv(1) - xu(1)*xv(3)
      nz = xu(1)*xv(2) - xu(2)*xv(1)
      dmin = 1.0d300
      jbest = 1
      do j = 1,npols
         dd = (xstar(1)-srcvals(1,j))**2 + (xstar(2)-srcvals(2,j))**2
     1      + (xstar(3)-srcvals(3,j))**2
         if (dd.lt.dmin) then
            dmin = dd
            jbest = j
         endif
      enddo
      if (nx*srcvals(10,jbest) + ny*srcvals(11,jbest)
     1     + nz*srcvals(12,jbest) .lt. 0.0d0) then
         nx = -nx
         ny = -ny
         nz = -nz
      endif
      nn = dsqrt(nx*nx + ny*ny + nz*nz)
      if (nn.le.0.0d0) then
         ier = 8
         return
      endif
      normal(1) = nx/nn
      normal(2) = ny/nn
      normal(3) = nz/nn
      dx = xz(1) - xstar(1)
      dy = xz(2) - xstar(2)
      dz = xz(3) - xstar(3)
      dist = dsqrt(dx*dx + dy*dy + dz*dz)
      zeta = dx*normal(1) + dy*normal(2) + dz*normal(3)

      return
      end

C
C
C
      subroutine drq_proj_patch_uv0(xz,ipatch,npatches,
     1     norders,ixyzs,iptype,npts,srccoefs,srcvals,uv0,
     2     tol_step,max_iter,
     3     uv,xstar,normal,dist,zeta,info,ier)
c
c  The closest point xstar to xz on patch ipatch, as in
c  drq_proj_patch but from the starting point uv0.  If Newton's method
c  (drq_proj_newton) converges to a stationary point in T_0, that
c  point is taken; otherwise the best of the three edge solves
c  (drq_proj_edge).  info is 2 if uv lies within max(tol_step,1e-12)
c  of a vertex of T_0, else 1 if it comes from an edge solve or lies
c  that close to an edge, and 0 otherwise.
c
c  Input arguments:
c    - xz: real *8 (3)
c        target
c    - ipatch: integer *8
c        patch
c    - npatches: integer *8
c        number of patches
c    - norders: integer *8 (npatches)
c        order of each patch
c    - ixyzs: integer *8 (npatches+1)
c        patch i has the nodes ixyzs(i),...,ixyzs(i+1)-1
c    - iptype: integer *8 (npatches)
c        patch type, must be 1 for patch ipatch
c    - npts: integer *8
c        number of nodes
c    - srccoefs: real *8 (9,npts)
c        Koornwinder coefficients of the nodes and derivatives
c    - srcvals: real *8 (12,npts)
c        node, dx/du, dx/dv and unit normal at each node
c    - uv0: real *8 (2)
c        starting point (u,v) in T_0
c    - tol_step: real *8
c        tolerance for the steps of Newton's method and of the edge
c        solves
c    - max_iter: integer *8
c        largest number of steps of each solve
c
c  Output arguments:
c    - uv: real *8 (2)
c        (u,v) of xstar
c    - xstar: real *8 (3)
c        closest point
c    - normal: real *8 (3)
c        unit normal at xstar
c    - dist: real *8
c        |xz - xstar|
c    - zeta: real *8
c        signed distance (xz - xstar).normal
c    - info: integer *8
c        0 if xstar is inside the patch, 1 on an edge, 2 at a corner;
c        -1 if ier is 12 or 16
c    - ier: integer *8
c        error code: 0 on success, 12 if iptype(ipatch) /= 1, 16 if
c        the patch does not have (norder+1)*(norder+2)/2 nodes, 8 if
c        the normal at xstar vanishes
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 ipatch,npatches,npts,max_iter,info,ier
      integer *8 norders(npatches),ixyzs(npatches+1)
      integer *8 iptype(npatches)
      real *8 xz(3),srccoefs(9,npts),srcvals(12,npts),uv0(2)
      real *8 tol_step
      real *8 uv(2),xstar(3),normal(3),dist,zeta
      real *8 uv_int(2),x_int(3),xu_int(3),xv_int(3)
      real *8 uv_e(2,3),x_e(3,3),xu_e(3,3),xv_e(3,3)
      real *8 t_e(3),f_e(3),f_int
      real *8 tol_corner
      integer *8 ok_int,iconv,j,iwin,norder,npols,istart

      ier = 0
      info = -1

      if (iptype(ipatch).ne.1) then
         ier = 12
         return
      endif
      norder = norders(ipatch)
      npols = (norder+1)*(norder+2)/2
      if (ixyzs(ipatch+1)-ixyzs(ipatch).ne.npols) then
         ier = 16
         return
      endif
      istart = ixyzs(ipatch)

      uv_int(1) = uv0(1)
      uv_int(2) = uv0(2)

      call drq_proj_newton(xz,norder,npols,
     1     srccoefs(1,istart),tol_step,max_iter,
     2     uv_int,x_int,xu_int,xv_int,f_int,ok_int,iconv)
      if (ok_int.ne.0 .and. iconv.ne.0) then
         iwin = 0
         goto 20
      endif
      if (ok_int.eq.0 .or. iconv.eq.0) f_int = 1.0d300

      do j = 1,3
         call drq_proj_edge(xz,norder,npols,
     1        srccoefs(1,istart),j,tol_step,max_iter,
     2        t_e(j),uv_e(1,j),x_e(1,j),xu_e(1,j),xv_e(1,j),
     3        f_e(j))
      enddo

      iwin = 0
      fbest = f_int
      do j = 1,3
         if (f_e(j).lt.fbest) then
            fbest = f_e(j)
            iwin = j
         endif
      enddo

   20 continue
      if (iwin.eq.0) then
         uv(1) = uv_int(1)
         uv(2) = uv_int(2)
         do m = 1,3
            xstar(m) = x_int(m)
         enddo
         info = 0
         call drq_proj_normal(xz,npols,srcvals(1,istart),
     1        xstar,xu_int,xv_int,normal,dist,zeta,ier)
      else
         uv(1) = uv_e(1,iwin)
         uv(2) = uv_e(2,iwin)
         do m = 1,3
            xstar(m) = x_e(m,iwin)
         enddo
         info = 1
         call drq_proj_normal(xz,npols,srcvals(1,istart),
     1        xstar,xu_e(1,iwin),xv_e(1,iwin),normal,dist,zeta,ier)
      endif
      if (ier.ne.0) return

      tol_corner = max(tol_step,1.0d-12)
      if (uv(1).le.tol_corner .and. uv(2).le.tol_corner) then
         info = 2
      else if (dabs(uv(1)-1.0d0).le.tol_corner .and.
     1        uv(2).le.tol_corner) then
         info = 2
      else if (uv(1).le.tol_corner .and.
     1        dabs(uv(2)-1.0d0).le.tol_corner) then
         info = 2
      else if (info.eq.0 .and. (uv(1).le.tol_corner
     1        .or. uv(2).le.tol_corner
     2        .or. uv(1)+uv(2).ge.1.0d0-tol_corner)) then
         info = 1
      endif

      return
      end
