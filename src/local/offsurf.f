c
c  This file contains the evaluation of the local parts at targets off
c  the surface.  A target x with the closest surface point x*, the
c  signed distance zeta = (x-x*).n(x*), and the scaled distance
c  d = |zeta|/delta < 1 has the local regularized single layer kernel
c
c    L_S(s,d) = phi(sqrt(s)) (1-s) sum_l a_l(d) P*_l(xi),
c    s = |x-y|**2/delta**2,  xi = (s-d**2)/(1-d**2),
c
c  for s < 1, with the window phi and the shifted Legendre polynomials
c  P*_l(x) = P_l(2x-1) on [0,1], l = 0,...,(m-3)/2.  The local part of
c  the double layer potential is the radial term, with the kernel
c  L_D = -2 dL_S/ds, and the height term, with the kernel
c  dL_S/dd = phi(sqrt(s)) (1-s) sum_l b_l(d) P*_l(xi).  The
c  coefficients a_l(d) and b_l(d) solve the moment systems.  As on the
c  surface (onsurf.f), the nodes of the rule of node order p_loc on the
c  patches near each target are formed by interpolation and summed
c  directly.
c
c  Routines in this file:
c    - l3d_off_eval: local parts at targets off the surface
c    - l3d_off_coefs: coefficients of the local regularized kernels at
c        the scaled distance of each target
c    - l3d_off_eval_all: local parts with all surface nodes as sources
c    - l3d_off_eval_list: local parts with a given patch-to-target list
c    - l3d_off_direct: direct sum of the local regularized kernels over
c        the given sources and targets
c    - l3d_off_box: the same for sources and targets sorted into boxes
c
      subroutine l3d_off_eval(delta,isrclev,norder,
     1   iregord,npatches,npts,ixyzs,srccoefs,sigcoef_s,
     2   sigcoef_d,srcvals0,qwts0,sigvals_s,sigvals_d,ntarg,
     3   targs,itargid,zeta,cms,rad_near,ctab,
     4   wtab,wptab,nfunc,nordc,nintc,nordw,nintw,iker,
     5   slp,dlp,timeinfo,nnz,ier)
c
c  This subroutine adds the local parts at the targets x_i off the
c  surface, without the factor 1/(4 pi):
c
c    slp(itargid(i)) += sum_j L_S(s_ij,d_i) sigma(y_j) w_j/delta,
c    dlp(itargid(i)) += sum_j [ L_D(s_ij,d_i) n_j.(x_i-y_j)/delta**3
c                       - sgn(zeta_i) dL_S/dd(s_ij,d_i)/delta**2 ]
c                       mu(y_j) w_j,
c
c  where s_ij = |x_i-y_j|**2/delta**2 < 1 and d_i = |zeta_i|/delta.  The
c  sums run over the nodes y_j, with the weights w_j and the unit
c  normals n_j, of the rule of node order p_loc (drq_get_ploc; default
c  min(21,norder+7), at least norder+1) on the patches (isrclev = 0) or
c  on their four children (isrclev = 1) that come within delta of a
c  target of the patch; the targets of a patch are those within
c  rad_near of its center.  If isrclev = 0 and p_loc = norder+1, the
c  surface nodes srcvals0 of all patches are the sources and no list is
c  built.  A target with d_i >= 0.99 (l3d_regoff_tabdom) gets no local
c  part.
c
c  Input arguments:
c    - delta: real *8
c        cutoff of the local regularized kernels
c    - isrclev: integer *8
c        0: the nodes of the rule on the patches, 1: on their four
c        children
c    - norder: integer *8
c        order of the Koornwinder expansions on the patches
c    - iregord: integer *8
c        regularization order (3, 5, ..., 13)
c    - npatches: integer *8
c        number of patches
c    - npts: integer *8
c        number of surface nodes, npatches*(norder+1)*(norder+2)/2
c    - ixyzs: integer *8 (npatches+1)
c        ixyzs(j) is the first node of patch j
c    - srccoefs: real *8 (9,npts)
c        Koornwinder coefficients of xyz, dxyz/du, dxyz/dv on each patch
c    - sigcoef_s: real *8 (npts)
c        Koornwinder coefficients of the single layer density
c    - sigcoef_d: real *8 (npts)
c        Koornwinder coefficients of the double layer density
c    - srcvals0: real *8 (12,npts)
c        the surface nodes: xyz, dxyz/du, dxyz/dv, and the unit normal
c    - qwts0: real *8 (npts)
c        quadrature weights of the surface nodes
c    - sigvals_s: real *8 (npts)
c        single layer density at the surface nodes
c    - sigvals_d: real *8 (npts)
c        double layer density at the surface nodes
c    - ntarg: integer *8
c        number of targets
c    - targs: real *8 (3,ntarg)
c        the targets
c    - itargid: integer *8 (ntarg)
c        position of each target in slp and dlp, in 1..ntarg
c    - zeta: real *8 (ntarg)
c        signed distance of each target from its closest surface point,
c        positive on the side of the normal
c    - cms: real *8 (3,npatches)
c        patch centers
c    - rad_near: real *8 (npatches)
c        radius about the center of each patch that holds its targets
c        (the patch radius plus delta)
c    - ctab: real *8 (nfunc,nordc,nintc)
c        table of the moment systems in d (l3d_regoff_chebtab)
c    - wtab: real *8 (nordw,nintw)
c        table of phi(sqrt(s)) on 0 <= s <= 1, as the tables of
c        l3d_loc_box
c    - wptab: real *8 (nordw,nintw)
c        table of phi'(sqrt(s))/sqrt(s) in the same form
c    - nfunc: integer *8
c        number of functions in ctab
c    - nordc: integer *8
c        order of ctab
c    - nintc: integer *8
c        number of intervals of ctab
c    - nordw: integer *8
c        order of wtab and wptab
c    - nintw: integer *8
c        number of intervals of wtab and wptab
c    - iker: integer *8
c        1 single layer, 2 double layer, 3 both
c
c  Input/output arguments:
c    - slp: real *8 (*)
c        single layer potential, incremented if iker is 1 or 3
c    - dlp: real *8 (*)
c        double layer potential, incremented if iker is 2 or 3
c    - timeinfo: real *8 (10)
c        timings and counts, incremented as in l3d_loc_eval, except
c        timeinfo(7), which is set to the time of l3d_off_coefs, and
c        timeinfo(10), which is set to p_loc-1
c
c  Output arguments:
c    - nnz: integer *8
c        number of patch-target pairs of the list (npts if no list is
c        built)
c    - ier: integer *8
c        error code: 0 on success, 4 if no rad_near is positive, or the
c        code of l3d_off_coefs, l3d_off_eval_all, or l3d_off_eval_list
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 isrclev,norder,iregord,npatches,npts,ntarg,nordc,nintc
      integer *8 nfunc,nordw,nintw
      integer *8 iker,nnz,ier
      integer *8 ixyzs(npatches+1),itargid(ntarg)
      real *8 delta,srccoefs(9,npts)
      real *8 sigcoef_s(npts),sigcoef_d(npts),targs(3,ntarg)
      real *8 srcvals0(12,npts),qwts0(npts),sigvals_s(npts)
      real *8 sigvals_d(npts)
      real *8 zeta(ntarg),cms(3,npatches)
      real *8 rad_near(npatches),ctab(nfunc,nordc,nintc)
      real *8 wtab(nordw,nintw)
      real *8 wptab(nordw,nintw)
      real *8 slp(*),dlp(*),timeinfo(10)
      integer *8, allocatable :: ptptr(:),ptlist(:)
      real *8, allocatable :: coefs(:,:),coefh(:,:),hsq(:)
      real *8, allocatable :: hsgn(:),deltas(:)
      real *8 t0,t1
      real *8 tcoef0,tcoef1,tcoef,drq_wtime
      external drq_wtime
      integer *8 norderq,ploc
      integer *8 ifsurf

      ier = 0
      nnz = 0
      norderq = min(20_8,norder+6_8)
      call drq_get_ploc(ploc)
      if (ploc.gt.0) norderq = ploc - 1
      if (norderq.lt.norder) norderq = norder
      timeinfo(10) = dble(norderq)
      ifsurf = 0
      if (isrclev.eq.0 .and. norderq.eq.norder) ifsurf = 1
      t0 = drq_wtime()
      if (ifsurf.eq.0) then
         call drq_near_mem_cpp(cms,npatches,rad_near,
     1      targs,ntarg,nnz,ier)
         if (ier.ne.0) goto 900
         allocate(ptptr(npatches+1),ptlist(max(1_8,nnz)))
         call drq_near_copy_cpp(npatches,nnz,ptptr,
     1      ptlist,ier)
      else
         nnz = npts
      endif
      t1 = drq_wtime()
      timeinfo(1) = timeinfo(1) + t1 - t0
      if (ier.ne.0) goto 900

      allocate(coefs(6,ntarg),coefh(6,ntarg),hsq(ntarg))
      allocate(hsgn(ntarg),deltas(ntarg))
      tcoef0 = drq_wtime()
      do it = 1,ntarg
         deltas(it) = delta
      enddo
      call l3d_off_coefs(iregord,iker,ntarg,
     1   itargid,zeta,deltas,ctab,nfunc,nordc,nintc,
     2   coefs,coefh,hsq,
     3   hsgn,ier)
      if (ier.ne.0) goto 900
      tcoef1 = drq_wtime()
      tcoef = tcoef1 - tcoef0

      if (ifsurf.ne.0) then
         call l3d_off_eval_all(delta,npatches,npts,
     1      srcvals0,qwts0,sigvals_s,sigvals_d,ntarg,targs,
     2      itargid,coefs,coefh,hsq,hsgn,wtab,wptab,nordw,
     3      nintw,iker,slp,dlp,timeinfo,ier)
      else
         call l3d_off_eval_list(delta,isrclev,
     1      norder,
     2      npatches,npts,ixyzs,srccoefs,sigcoef_s,sigcoef_d,
     3      ntarg,targs,itargid,coefs,coefh,hsq,
     4      hsgn,ptptr,ptlist,wtab,wptab,nordw,nintw,
     5      iker,slp,dlp,timeinfo,ier)
      endif
      timeinfo(7) = tcoef

  900 continue
      if (allocated(ptptr)) deallocate(ptptr)
      if (allocated(ptlist)) deallocate(ptlist)
      if (allocated(coefs)) deallocate(coefs)
      if (allocated(coefh)) deallocate(coefh)
      if (allocated(hsq)) deallocate(hsq)
      if (allocated(hsgn)) deallocate(hsgn)
      if (allocated(deltas)) deallocate(deltas)
      return
      end

c
c
c
      subroutine l3d_off_coefs(iregord,iker,
     1   ntarg,itargid,zeta,deltas,ctab,nfunc,nordc,nintc,
     2   coefs,coefh,
     3   hsq,hsgn,ier)
c
c  This subroutine computes, for each target it at the scaled distance
c  d = |zeta(it)|/deltas(it), the coefficients a_l(d) of the local
c  regularized single layer kernel and, if iker /= 1, the coefficients
c  b_l(d) of the height term, l = 0,...,(iregord-3)/2 (in the entries
c  l+1), in the shifted Legendre polynomials P*_l of
c  xi = (s-d**2)/(1-d**2) (see the top of this
c  file).  They come from the table ctab for amin <= d < amax and from
c  the moment systems for d < amin (l3d_regoff_tabdom: amin = 0.001,
c  amax = 0.99).  A target with d >= amax gets zero coefficients, and
c  thus no local part.  The outputs of target it are stored at
c  itargid(it).
c
c  Input arguments:
c    - iregord: integer *8
c        regularization order (3, 5, ..., 13)
c    - iker: integer *8
c        1 single layer, 2 double layer, 3 both
c    - ntarg: integer *8
c        number of targets
c    - itargid: integer *8 (ntarg)
c        position of each target in the output arrays
c    - zeta: real *8 (ntarg)
c        signed distance of each target from its closest surface point
c    - deltas: real *8 (ntarg)
c        cutoff of the local regularized kernels at each target
c    - ctab: real *8 (nfunc,nordc,nintc)
c        table of the moment systems in d (l3d_regoff_chebtab)
c    - nfunc: integer *8
c        number of functions in ctab
c    - nordc: integer *8
c        order of ctab
c    - nintc: integer *8
c        number of intervals of ctab
c
c  Output arguments:
c    - coefs: real *8 (6,*)
c        the coefficients a_l(d) in the entries l+1 = 1,...,
c        (iregord-1)/2, zero beyond
c    - coefh: real *8 (6,*)
c        the coefficients b_l(d), zero if iker = 1
c    - hsq: real *8 (*)
c        d**2, zero if d >= amax
c    - hsgn: real *8 (*)
c        the sign of zeta, zero if zeta = 0 or d >= amax
c    - ier: integer *8
c        error code: 0 on success, otherwise that of
c        l3d_regoff_tabcoefs, l3d_regoff_scoefs, or l3d_regoff_hcoefs
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 iregord,iker,ntarg,nfunc,nordc,nintc,ier
      integer *8 itargid(ntarg)
      real *8 zeta(ntarg),deltas(ntarg)
      real *8 ctab(nfunc,nordc,nintc)
      real *8 coefs(6,*),coefh(6,*)
      real *8 hsq(*),hsgn(*)
      real *8 a,atabmin,atabmax,cs(6),ch(6)
      integer *8 ifcoefh

      ier = 0
      call l3d_regoff_tabdom(atabmin,atabmax)
      ifcoefh = 0
      if (iker.ne.1) ifcoefh = 1
      do it = 1,ntarg
         ituse = itargid(it)
         hsq(ituse) = 0.0d0
         hsgn(ituse) = 0.0d0
         do k = 1,6
            coefs(k,ituse) = 0.0d0
            coefh(k,ituse) = 0.0d0
         enddo
         a = dabs(zeta(it))/deltas(it)
         if (a.ge.atabmax) goto 420
         do k = 1,6
            cs(k) = 0.0d0
            ch(k) = 0.0d0
         enddo
         if (a.ge.atabmin) then
            call l3d_regoff_tabcoefs(iregord,a,
     1         nfunc,nordc,nintc,ctab,cs,ch,
     2         ifcoefh,atabmin,atabmax,ier)
            if (ier.ne.0) return
         else
            call l3d_regoff_scoefs(
     1         iregord,a,cs,na,ier)
            if (ier.ne.0) return
            if (iker.ne.1) then
               call l3d_regoff_hcoefs(
     1            iregord,a,cs,ch,na,ier)
               if (ier.ne.0) return
            endif
         endif
         hsq(ituse) = a*a
         if (dabs(zeta(it)).gt.0.0d0) then
            hsgn(ituse) = zeta(it)/dabs(zeta(it))
         endif
         do k = 1,6
            coefs(k,ituse) = cs(k)
            coefh(k,ituse) = ch(k)
         enddo
  420    continue
      enddo
      return
      end

c
c
c
      subroutine l3d_off_eval_all(delta,npatches,npts,
     1   srcvals,srcwts,sigs,sigd,ntarg,targs,itargid,coefs,coefh,
     2   hsq,hsgn,wtab,wptab,nordw,nintw,iker,
     3   slp,dlp,timeinfo,ier)
c
c  This subroutine adds the local parts off the surface, as
c  l3d_off_eval, with all surface nodes as the sources; l3d_off_direct
c  skips the pairs farther apart than delta.
c
c  Input arguments:
c    - delta: real *8
c        cutoff of the local regularized kernels
c    - npatches: integer *8
c        number of patches
c    - npts: integer *8
c        number of surface nodes
c    - srcvals: real *8 (12,npts)
c        the surface nodes: xyz, dxyz/du, dxyz/dv, and the unit normal
c    - srcwts: real *8 (npts)
c        quadrature weights of the surface nodes
c    - sigs: real *8 (npts)
c        single layer density at the surface nodes
c    - sigd: real *8 (npts)
c        double layer density at the surface nodes
c    - ntarg: integer *8
c        number of targets
c    - targs: real *8 (3,ntarg)
c        the targets
c    - itargid: integer *8 (ntarg)
c        position of each target in slp, dlp, and the coefficient arrays
c    - coefs: real *8 (6,ntarg)
c        coefficients of the local regularized single layer kernel
c        (l3d_off_coefs)
c    - coefh: real *8 (6,ntarg)
c        coefficients of the height term
c    - hsq: real *8 (ntarg)
c        squared scaled distance d**2 of each target
c    - hsgn: real *8 (ntarg)
c        sign of the signed distance of each target
c    - wtab: real *8 (nordw,nintw)
c        table of the window (l3d_off_eval)
c    - wptab: real *8 (nordw,nintw)
c        table of the derivative of the window (l3d_off_eval)
c    - nordw: integer *8
c        order of wtab and wptab
c    - nintw: integer *8
c        number of intervals of wtab and wptab
c    - iker: integer *8
c        1 single layer, 2 double layer, 3 both
c
c  Input/output arguments:
c    - slp: real *8 (*)
c        single layer potential, incremented if iker is 1 or 3
c    - dlp: real *8 (*)
c        double layer potential, incremented if iker is 2 or 3
c    - timeinfo: real *8 (10)
c        timings and counts, incremented as in l3d_loc_eval
c
c  Output arguments:
c    - ier: integer *8
c        error code: 0 on success, otherwise that of l3d_off_direct
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 npatches,npts,ntarg,nordw,nintw,iker,ier
      integer *8 itargid(ntarg)
      real *8 delta,srcvals(12,npts),srcwts(npts),sigs(npts)
      real *8 sigd(npts),targs(3,ntarg),coefs(6,ntarg)
      real *8 coefh(6,ntarg),hsq(ntarg),hsgn(ntarg)
      real *8 wtab(nordw,nintw),wptab(nordw,nintw)
      real *8 slp(*),dlp(*),timeinfo(10)
      real *8, allocatable :: srcpts(:,:)

      ier = 0
      t0 = drq_wtime()
      allocate(srcpts(3,npts))
      do i = 1,npts
         do k = 1,3
            srcpts(k,i) = srcvals(k,i)
         enddo
      enddo
      t1 = drq_wtime()
      timeinfo(2) = timeinfo(2) + t1-t0
      timeinfo(5) = timeinfo(5) + dble(npatches)
      timeinfo(6) = timeinfo(6) + dble(npts)

      t0 = drq_wtime()
      call l3d_off_direct(delta,npts,
     1   srcvals,srcpts,srcwts,sigs,sigd,ntarg,targs,itargid,
     2   coefs,coefh,
     3   hsq,hsgn,wtab,nordw,nintw,
     4   wptab,iker,slp,dlp,timeinfo,ier)
      t1 = drq_wtime()
      timeinfo(9) = timeinfo(9) + t1-t0

      deallocate(srcpts)
      return
      end

c
c
c
      subroutine l3d_off_eval_list(delta,isrclev,
     1   norder,npatches,npts,ixyzs,srccoefs,sigcoef_s,
     2   sigcoef_d,ntarg,targs,itargid,coefs,coefh,
     3   hsq,hsgn,ptptr,ptlist,wtab,wptab,nordw,nintw,
     4   iker,slp,dlp,timeinfo,ier)
c
c  This subroutine adds the local parts off the surface, as
c  l3d_off_eval, for a given patch-to-target list.  The patches are
c  sorted into boxes of side delta by their centers.  For the patches of
c  a box, the nodes of the rule of node order p_loc on the patches or
c  their children (isrclev) that come within delta of a target of the
c  patch are formed by interpolation (drq_src_append or
c  drq_src_append_q) and summed at the union of the targets of the
c  patches in one call of l3d_off_direct, which skips the pairs farther
c  apart than delta.
c
c  Input arguments:
c    - delta: real *8
c        cutoff of the local regularized kernels
c    - isrclev: integer *8
c        0: the nodes of the rule on the patches, 1: on their four
c        children
c    - norder: integer *8
c        order of the Koornwinder expansions on the patches
c    - npatches: integer *8
c        number of patches
c    - npts: integer *8
c        number of surface nodes, npatches*(norder+1)*(norder+2)/2
c    - ixyzs: integer *8 (npatches+1)
c        ixyzs(j) is the first node of patch j
c    - srccoefs: real *8 (9,npts)
c        Koornwinder coefficients of xyz, dxyz/du, dxyz/dv on each patch
c    - sigcoef_s: real *8 (npts)
c        Koornwinder coefficients of the single layer density
c    - sigcoef_d: real *8 (npts)
c        Koornwinder coefficients of the double layer density
c    - ntarg: integer *8
c        number of targets
c    - targs: real *8 (3,ntarg)
c        the targets
c    - itargid: integer *8 (ntarg)
c        position of each target in slp, dlp, and the coefficient arrays
c    - coefs: real *8 (6,ntarg)
c        coefficients of the local regularized single layer kernel
c        (l3d_off_coefs)
c    - coefh: real *8 (6,ntarg)
c        coefficients of the height term
c    - hsq: real *8 (ntarg)
c        squared scaled distance d**2 of each target
c    - hsgn: real *8 (ntarg)
c        sign of the signed distance of each target
c    - ptptr: integer *8 (npatches+1)
c        the targets of patch j are ptlist(ptptr(j):ptptr(j+1)-1)
c    - ptlist: integer *8 (*)
c        target numbers, in 1..ntarg
c    - wtab: real *8 (nordw,nintw)
c        table of the window (l3d_off_eval)
c    - wptab: real *8 (nordw,nintw)
c        table of the derivative of the window (l3d_off_eval)
c    - nordw: integer *8
c        order of wtab and wptab
c    - nintw: integer *8
c        number of intervals of wtab and wptab
c    - iker: integer *8
c        1 single layer, 2 double layer, 3 both
c
c  Input/output arguments:
c    - slp: real *8 (*)
c        single layer potential, incremented if iker is 1 or 3
c    - dlp: real *8 (*)
c        double layer potential, incremented if iker is 2 or 3
c    - timeinfo: real *8 (10)
c        timings and counts, incremented as in l3d_loc_eval;
c        timeinfo(10) is set to p_loc-1
c
c  Output arguments:
c    - ier: integer *8
c        error code: 0 on success, 4 if delta <= 0 or isrclev is not
c        0 or 1, 5 if iker is not 1, 2, or 3, 8 if npts is wrong, 9 if
c        norder > 20, 16 if the arrays of the subtriangles would be too
c        large, or the code of a routine called
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 isrclev,norder,npatches,npts,ntarg
      integer *8 iker,ier
      integer *8 norderq,npolsq,ploc
      integer *8 ixyzs(npatches+1),itargid(ntarg)
      integer *8 ptptr(npatches+1),ptlist(*)
      real *8 delta,srccoefs(9,npts)
      real *8 sigcoef_s(npts),sigcoef_d(npts),targs(3,ntarg)
      real *8 coefs(6,ntarg),coefh(6,ntarg)
      real *8 hsq(ntarg),hsgn(ntarg)
      real *8 wtab(nordw,nintw),wptab(nordw,nintw)
      real *8 slp(*),dlp(*),timeinfo(10)
      integer *8, allocatable :: trilev(:)
      real *8, allocatable :: vertsall(:,:,:),areas(:)
      real *8, allocatable :: uvs(:,:),wts(:),uvsq(:,:),wtsq(:)
      real *8, allocatable :: rat1(:,:),rat2(:,:,:),rsc1(:,:)
      real *8, allocatable :: polhit(:,:,:),polsrc(:,:,:)
      integer *8, allocatable :: pbox(:),ipaddr(:),pstart(:)
      integer *8, allocatable :: pcnt(:),mark(:),tboxid(:)
      real *8, allocatable :: tpatch(:,:),tbox(:,:),pcen(:,:)
      real *8, allocatable :: srcvals(:,:)
      real *8, allocatable :: srcpts(:,:),srcwts(:),sigs(:),sigd(:)
      real *8 t0,t1,ctr(3),boxsize,cellsize0

      ier = 0
      ifsort = 0
      ifsrcalloc = 0
      if (delta.le.0.0d0 .or. isrclev.lt.0
     1   .or. isrclev.gt.1) then
         ier = 4
         return
      endif
      if (iker.lt.1 .or. iker.gt.3) then
         ier = 5
         return
      endif
      npols = (norder+1)*(norder+2)/2
      if (npts.ne.npatches*npols) then
         ier = 8
         return
      endif
      norderq = min(20_8,norder+6_8)
      call drq_get_ploc(ploc)
      if (ploc.gt.0) norderq = ploc - 1
      if (norderq.lt.norder) norderq = norder
      if (norder.gt.20) then
         ier = 9
         return
      endif
      timeinfo(10) = dble(norderq)
      call drq_tri_rule_mem(norderq,
     1   npolsq,ier)
      if (ier.ne.0) return
      maxlev = isrclev
      ntreemax = 1
      npow = 1
      do ilev = 1,maxlev
         npow = 4*npow
         ntreemax = ntreemax + npow
      enddo
      memd = ntreemax*npols*npols
      if (memd.gt.80000000) then
         ier = 16
         return
      endif
      allocate(trilev(ntreemax))
      allocate(vertsall(2,3,ntreemax))
      allocate(areas(maxlev+1))
      allocate(uvs(2,npols),wts(npols))
      allocate(uvsq(2,npolsq),wtsq(npolsq))
      allocate(rat1(2,0:norder),rat2(3,0:norder,0:norder))
      allocate(rsc1(0:norder,0:norder))
      allocate(polhit(npols,4,ntreemax))
      allocate(polsrc(npols,npols,ntreemax))
      allocate(tpatch(3,ntarg),tbox(3,ntarg),pcen(3,npatches))
      allocate(mark(ntarg),tboxid(ntarg))

      call drq_vr_nodes_wts(norder,npols,uvs,wts)
      call drq_tri_rule(norderq,npolsq,
     1   uvsq,wtsq,ier)
      if (ier.ne.0) goto 900
      call drq_koornf_init(norder,rat1,rat2,rsc1)
      call drq_tri_tree(maxlev,norder,npols,uvs,
     1   ntreemax,ntree,trilev,vertsall,polhit,polsrc,rat1,
     2   rat2,rsc1,ier)
      if (ier.ne.0) goto 900
      areas(1) = 1.0d0
      do ilev = 1,maxlev
         areas(ilev+1) = 0.25d0*areas(ilev)
      enddo
      call drq_patch_centers(npatches,npols,npts,
     1   ixyzs,srccoefs,polhit(1,4,1),pcen)
      cellsize0 = delta
      call drq_bbox(pcen,npatches,targs,ntarg,
     1   cellsize0,ctr,boxsize)
      nside0 = int(boxsize/cellsize0)
      if (nside0.lt.1) nside0 = 1
c     larger boxes only make the groups of patches larger
      do while (nside0*nside0*nside0.gt.2000000)
         nside0 = (nside0+1)/2
      enddo
      nboxes0 = nside0*nside0*nside0
      allocate(pbox(npatches),ipaddr(npatches))
      allocate(pstart(nboxes0),pcnt(nboxes0))
      ifsort = 1
      call drq_patch_binsort(pcen,npatches,ctr,boxsize,nside0,
     1   pbox,ipaddr,pstart,pcnt)
      do itarg = 1,ntarg
         mark(itarg) = 0
      enddo

      t0 = drq_wtime()
      do isbox = 1,nboxes0
         if (pcnt(isbox).le.0) goto 400
         ntbox = 0
         do jp = 1,pcnt(isbox)
            ipatch = ipaddr(pstart(isbox)+jp-1)
            do k = ptptr(ipatch),ptptr(ipatch+1)-1
               itarg = ptlist(k)
               if (mark(itarg).ne.isbox) then
                  mark(itarg) = isbox
                  ntbox = ntbox + 1
                  tboxid(ntbox) = itargid(itarg)
                  do m = 1,3
                     tbox(m,ntbox) = targs(m,itarg)
                  enddo
               endif
            enddo
         enddo
         if (ntbox.le.0) goto 400

         nsrcmax = 0
         do jp = 1,pcnt(isbox)
            ipatch = ipaddr(pstart(isbox)+jp-1)
            ntloc = ptptr(ipatch+1) - ptptr(ipatch)
            if (ntloc.le.0) goto 150
            do k = 1,ntloc
               itarg = ptlist(ptptr(ipatch)+k-1)
               do m = 1,3
                  tpatch(m,k) = targs(m,itarg)
               enddo
            enddo
            call drq_src_count(ipatch,isrclev,
     1      npols,npts,ixyzs,srccoefs,ntloc,tpatch,
     2      delta,ntree,trilev,polhit,polsrc,nsrcadd,
     3      ier)
            if (ier.ne.0) goto 900
            if (npolsq.ne.npols) nsrcadd = (nsrcadd/npols)
     1         *npolsq
            nsrcmax = nsrcmax + nsrcadd
 150        continue
         enddo
         if (nsrcmax.le.0) goto 300
         allocate(srcvals(12,nsrcmax),srcpts(3,nsrcmax))
         allocate(srcwts(nsrcmax),sigs(nsrcmax),sigd(nsrcmax))
         ifsrcalloc = 1
         nsrc = 0
         do jp = 1,pcnt(isbox)
            ipatch = ipaddr(pstart(isbox)+jp-1)
            ntloc = ptptr(ipatch+1) - ptptr(ipatch)
            if (ntloc.le.0) goto 200
            do k = 1,ntloc
               itarg = ptlist(ptptr(ipatch)+k-1)
               do m = 1,3
                  tpatch(m,k) = targs(m,itarg)
               enddo
            enddo
            if (npolsq.eq.npols) then
               call drq_src_append(ipatch,isrclev,
     1         npols,npts,ixyzs,srccoefs,sigcoef_s,
     2         sigcoef_d,ntloc,tpatch,delta,ntree,trilev,
     3         polhit,polsrc,areas(isrclev+1),wts,nsrcmax,
     4         srcvals,srcpts,srcwts,sigs,sigd,nsrc,
     5         timeinfo,ier)
            else
               call drq_src_append_q(ipatch,
     1         isrclev,norder,npols,npts,ixyzs,srccoefs,
     2         sigcoef_s,sigcoef_d,ntloc,tpatch,delta,
     3         ntree,trilev,vertsall,polhit,polsrc,
     4         areas(isrclev+1),npolsq,uvsq,wtsq,
     5         rat1,rat2,rsc1,nsrcmax,srcvals,srcpts,
     6         srcwts,sigs,sigd,nsrc,timeinfo,ier)
            endif
            if (ier.ne.0) goto 850
 200        continue
         enddo
         if (nsrc.le.0) goto 300
         call l3d_off_direct(
     1      delta,nsrc,srcvals,srcpts,srcwts,sigs,
     2      sigd,ntbox,tbox,tboxid,coefs,
     3      coefh,hsq,
     4      hsgn,wtab,nordw,nintw,wptab,iker,slp,dlp,
     5      timeinfo,ier)
         if (ier.ne.0) goto 850
 300     continue
         if (ifsrcalloc.eq.1) then
            deallocate(srcvals,srcpts,srcwts,sigs,sigd)
            ifsrcalloc = 0
         endif
 400     continue
      enddo
      t1 = drq_wtime()
      timeinfo(9) = timeinfo(9) + t1-t0

      goto 900
 850  continue
      if (ifsrcalloc.eq.1) then
         deallocate(srcvals,srcpts,srcwts,sigs,sigd)
         ifsrcalloc = 0
      endif
 900  continue
      if (allocated(trilev)) deallocate(trilev)
      if (allocated(vertsall)) deallocate(vertsall)
      if (allocated(areas)) deallocate(areas)
      if (allocated(uvs)) deallocate(uvs)
      if (allocated(wts)) deallocate(wts)
      if (allocated(uvsq)) deallocate(uvsq)
      if (allocated(wtsq)) deallocate(wtsq)
      if (allocated(rat1)) deallocate(rat1)
      if (allocated(rat2)) deallocate(rat2)
      if (allocated(rsc1)) deallocate(rsc1)
      if (allocated(polhit)) deallocate(polhit)
      if (allocated(polsrc)) deallocate(polsrc)
      if (allocated(tpatch)) deallocate(tpatch)
      if (allocated(tbox)) deallocate(tbox)
      if (allocated(pcen)) deallocate(pcen)
      if (allocated(mark)) deallocate(mark)
      if (allocated(tboxid)) deallocate(tboxid)
      if (ifsort.eq.1) deallocate(pbox,ipaddr,pstart,pcnt)
      if (ifsrcalloc.eq.1) deallocate(srcvals,srcpts,srcwts,
     1   sigs,sigd)
      return
      end

c
c
c
      subroutine l3d_off_direct(
     1   delta,nsrc,srcvals,srcpts,srcwts,sigs,sigd,ntarg,targs,
     2   itargid,coefs,coefh,
     3   hsq,hsgn,wtab,nordw,nintw,
     4   wptab,iker,slp,dlp,timeinfo,ier)
c
c  This subroutine adds the local regularized kernels off the surface
c  (the sums of l3d_off_eval) at the targets, over the given sources
c  within the distance delta.  Unless the option irefk is set
c  (drq_set_refker), the per-target kernel l3d_off_targ_cpp is used if
c  it applies (window tables of one interval and the orders of
c  off_targ_try in direct_simd.cpp, 16 to 32, with AVX2); otherwise the
c  sources and the targets are sorted into boxes of side delta and
c  summed by l3d_off_box.
c
c  Input arguments:
c    - delta: real *8
c        cutoff of the local regularized kernels
c    - nsrc: integer *8
c        number of sources
c    - srcvals: real *8 (12,nsrc)
c        sources: srcvals(1:3,j) the node and srcvals(10:12,j) the unit
c        normal
c    - srcpts: real *8 (3,nsrc)
c        the source nodes
c    - srcwts: real *8 (nsrc)
c        quadrature weights of the sources
c    - sigs: real *8 (nsrc)
c        single layer density at the sources
c    - sigd: real *8 (nsrc)
c        double layer density at the sources
c    - ntarg: integer *8
c        number of targets
c    - targs: real *8 (3,ntarg)
c        the targets
c    - itargid: integer *8 (ntarg)
c        position of each target in slp, dlp, and the coefficient arrays
c    - coefs: real *8 (6,*)
c        coefficients of the local regularized single layer kernel
c        (l3d_off_coefs)
c    - coefh: real *8 (6,*)
c        coefficients of the height term
c    - hsq: real *8 (*)
c        squared scaled distance d**2 of each target
c    - hsgn: real *8 (*)
c        sign of the signed distance of each target
c    - wtab: real *8 (nordw,nintw)
c        table of the window (l3d_off_eval)
c    - nordw: integer *8
c        order of wtab and wptab
c    - nintw: integer *8
c        number of intervals of wtab and wptab
c    - wptab: real *8 (nordw,nintw)
c        table of the derivative of the window (l3d_off_eval)
c    - iker: integer *8
c        1 single layer, 2 double layer, 3 both
c
c  Input/output arguments:
c    - slp: real *8 (*)
c        single layer potential, incremented if iker is 1 or 3
c    - dlp: real *8 (*)
c        double layer potential, incremented if iker is 2 or 3
c    - timeinfo: real *8 (10)
c        timeinfo(3), the time of the binning, timeinfo(4), the time of
c        the sums, and timeinfo(8), the number of calls with sources
c        and targets, incremented
c
c  Output arguments:
c    - ier: integer *8
c        error code: 0 on success, 24 if there would be more than 2e7
c        boxes
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 nsrc,ntarg,itargid(ntarg),nordw,nintw,iker
      integer *8 ier
      real *8 delta,srcvals(12,nsrc),srcpts(3,nsrc)
      real *8 srcwts(nsrc),sigs(nsrc),sigd(nsrc),targs(3,ntarg)
      real *8 coefs(6,*),coefh(6,*)
      real *8 hsq(*)
      real *8 hsgn(*)
      real *8 wtab(nordw,nintw),wptab(nordw,nintw)
      real *8 slp(*),dlp(*)
      real *8 timeinfo(10),ctr(3),boxsize
      integer *8, allocatable :: ibox(:),iatadr(:),iboxt(:)
      integer *8, allocatable :: iatadrt(:),istart(:),icnt(:)
      integer *8, allocatable :: istartt(:),icntt(:)

      ier = 0
      if (nsrc.le.0 .or. ntarg.le.0) return
      timeinfo(8) = timeinfo(8) + 1.0d0
      call drq_get_refker(irefk)
      if (irefk.eq.0) then
         t0 = drq_wtime()
         call l3d_off_targ_cpp(delta,srcvals,
     1      srcwts,sigs,sigd,nsrc,ntarg,targs,itargid,
     2      coefs,coefh,
     3      hsq,hsgn,wtab,wptab,nordw,
     4      nintw,iker,slp,dlp,idone)
         t1 = drq_wtime()
         if (idone.eq.1) then
            timeinfo(4) = timeinfo(4) + t1-t0
            return
         endif
      endif
      cellsize = delta
      call drq_bbox(srcpts,nsrc,targs,ntarg,
     1   cellsize,ctr,boxsize)
      nside = int(boxsize/cellsize)
      if (nside.lt.1) nside = 1
      nboxes = nside*nside*nside
      if (nboxes.gt.20000000) then
         ier = 24
         return
      endif

      allocate(ibox(nsrc),iatadr(nsrc),iboxt(ntarg),iatadrt(ntarg))
      allocate(istart(nboxes),icnt(nboxes),istartt(nboxes))
      allocate(icntt(nboxes))

      t0 = drq_wtime()
      call binsort3d(srcpts,nsrc,targs,ntarg,
     1   ctr,boxsize,nside,ibox,iatadr,istart,icnt,
     2   iboxt,iatadrt,istartt,icntt)
      t1 = drq_wtime()
      timeinfo(3) = timeinfo(3) + t1-t0

      rmax2 = delta*delta
      t0 = drq_wtime()
      call l3d_off_box(delta,srcvals,srcwts,
     1   sigs,sigd,coefs,coefh,
     2   hsq,hsgn,nsrc,ntarg,targs,
     3   itargid,rmax2,ibox,iatadr,istart,icnt,iboxt,iatadrt,
     4   istartt,icntt,nside,wtab,wptab,nordw,nintw,iker,slp,dlp)
      t1 = drq_wtime()
      timeinfo(4) = timeinfo(4) + t1-t0

      deallocate(ibox,iatadr,iboxt,iatadrt)
      deallocate(istart,icnt,istartt,icntt)
      return
      end

c
c
c
      subroutine l3d_off_box(delta,srcvals,srcwts,
     1   srcsig_s,srcsig_d,coefs,coefh,
     2   hsq,hsgn,nsrc,ntarg,targs,
     3   itargid,rmax2,ibox,iatadr,istart,icnt,iboxt,iatadrt,
     4   istartt,icntt,nside,wtab,wptab,nordw,nintw,iker,slp,dlp)
c
c  This subroutine adds the local regularized kernels off the surface
c  (the sums of l3d_off_eval) at the targets, over the sources within
c  the distance sqrt(rmax2) (at every call rmax2 = delta**2).  The
c  sources and the targets are sorted into the same nside**3 boxes
c  (binsort3d) of side at least delta, and the sources of a box are
c  summed at the targets of the box and of its neighbors.  The orders
c  listed below are summed by the SIMD kernels of l3d_off_box_cpp
c  (direct_simd.cpp); the other orders, and all orders when the option
c  irefk is set (drq_set_refker), by the loop here.
c
c  Input arguments:
c    - delta: real *8
c        cutoff of the local regularized kernels
c    - srcvals: real *8 (12,nsrc)
c        sources: srcvals(1:3,j) the node and srcvals(10:12,j) the unit
c        normal
c    - srcwts: real *8 (nsrc)
c        quadrature weights of the sources
c    - srcsig_s: real *8 (nsrc)
c        single layer density at the sources
c    - srcsig_d: real *8 (nsrc)
c        double layer density at the sources
c    - coefs: real *8 (6,*)
c        coefficients of the local regularized single layer kernel
c        (l3d_off_coefs)
c    - coefh: real *8 (6,*)
c        coefficients of the height term
c    - hsq: real *8 (*)
c        squared scaled distance d**2 of each target
c    - hsgn: real *8 (*)
c        sign of the signed distance of each target
c    - nsrc: integer *8
c        number of sources
c    - ntarg: integer *8
c        number of targets
c    - targs: real *8 (3,ntarg)
c        the targets
c    - itargid: integer *8 (ntarg)
c        position of each target in slp, dlp, and the coefficient arrays
c    - rmax2: real *8
c        square of the largest distance of a source-target pair
c    - ibox: integer *8 (nsrc)
c        box of each source (not used)
c    - iatadr: integer *8 (nsrc)
c        sources sorted by box
c    - istart: integer *8 (*)
c        first position of each box in iatadr
c    - icnt: integer *8 (*)
c        number of sources in each box
c    - iboxt: integer *8 (ntarg)
c        box of each target (not used)
c    - iatadrt: integer *8 (ntarg)
c        targets sorted by box
c    - istartt: integer *8 (*)
c        first position of each box in iatadrt
c    - icntt: integer *8 (*)
c        number of targets in each box
c    - nside: integer *8
c        number of boxes along each side
c    - wtab: real *8 (nordw,nintw)
c        table of the window (l3d_off_eval)
c    - wptab: real *8 (nordw,nintw)
c        table of the derivative of the window (l3d_off_eval)
c    - nordw: integer *8
c        order of wtab and wptab
c    - nintw: integer *8
c        number of intervals of wtab and wptab
c    - iker: integer *8
c        1 single layer, 2 double layer, 3 both
c
c  Input/output arguments:
c    - slp: real *8 (*)
c        single layer potential, incremented if iker is 1 or 3
c    - dlp: real *8 (*)
c        double layer potential, incremented if iker is 2 or 3
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 nsrc,ntarg,nside,nordw,nintw,iker
      integer *8 itargid(ntarg),ibox(nsrc),iatadr(nsrc)
      integer *8 iboxt(ntarg),iatadrt(ntarg)
      integer *8 istart(*),icnt(*),istartt(*),icntt(*)
      real *8 delta,srcvals(12,nsrc),srcwts(nsrc)
      real *8 srcsig_s(nsrc),srcsig_d(nsrc)
      real *8 coefs(6,*),coefh(6,*)
      real *8 hsq(*),hsgn(*)
      real *8 targs(3,ntarg)
      real *8 wtab(nordw,nintw),wptab(nordw,nintw)
      real *8 rmax2,slp(*),dlp(*)
      integer *8 nbors(27),nnbors,nboxes,isbox,js,jnbor
      integer *8 itbox,it,jsrc,itarg,ituse,do_s,do_d
      integer *8 irefk
      real *8 dx,dy,dz,r2,u,ubase,wden,wpt,fac_s,fac_d,dot
      real *8 ps,pd,dps,g,dg,wsrc,sigs,sigd,sw,dw,sx,sy,sz
      real *8 snx,sny,snz,delta_inv2,uscal,xscal,tfac
      real *8 slen,sbase

      delta_inv2 = 1.0d0/(delta*delta)
      fac_s = 1.0d0/delta
      fac_d = fac_s*delta_inv2
      nboxes = nside*nside*nside
      do_s = 0
      do_d = 0
      if (iker.ne.2) do_s = 1
      if (iker.ne.1) do_d = 1
c     the orders listed must be cases of off_box_nord in
c     direct_simd.cpp, which adds nothing for an order it does not list
      call drq_get_refker(irefk)
      if (irefk.eq.0 .and. (nordw.eq.8 .or. nordw.eq.11 .or.
     1   nordw.eq.13 .or.
     1   nordw.eq.14 .or. nordw.eq.15 .or. nordw.eq.16 .or.
     2   nordw.eq.21 .or.
     2   nordw.eq.24 .or. nordw.eq.32 .or. nordw.eq.40 .or.
     3   nordw.eq.48 .or. nordw.eq.56 .or. nordw.eq.64)) then
         call l3d_off_box_cpp(delta,srcvals,srcwts,
     1      srcsig_s,srcsig_d,nsrc,ntarg,targs,itargid,coefs,coefh,
     2      hsq,hsgn,rmax2,ibox,iatadr,istart,icnt,iboxt,
     3      iatadrt,istartt,icntt,nside,wtab,wptab,nordw,nintw,
     4      iker,slp,dlp)
         return
      endif

      do isbox = 1,nboxes
         if (icnt(isbox).le.0) goto 100
         call mknbor3d(isbox,nside,nbors,nnbors)
         do js = 1,icnt(isbox)
            jsrc = iatadr(istart(isbox)+js-1)
            sx = srcvals(1,jsrc)
            sy = srcvals(2,jsrc)
            sz = srcvals(3,jsrc)
            wsrc = srcwts(jsrc)
            sigs = srcsig_s(jsrc)
            sigd = srcsig_d(jsrc)
            sw = fac_s*sigs*wsrc
            dw = fac_d*wsrc
            if (do_d.eq.1) then
               snx = srcvals(10,jsrc)
               sny = srcvals(11,jsrc)
               snz = srcvals(12,jsrc)
            else
               snx = 0.0d0
               sny = 0.0d0
               snz = 0.0d0
            endif
            do jnbor = 1,nnbors
               itbox = nbors(jnbor)
               do it = 1,icntt(itbox)
                  itarg = iatadrt(istartt(itbox)+it-1)
                  dx = targs(1,itarg) - sx
                  dy = targs(2,itarg) - sy
                  dz = targs(3,itarg) - sz
                  r2 = dx*dx + dy*dy + dz*dz
                  if (r2.ge.rmax2) goto 50
                  u = r2*delta_inv2
                  if (u.ge.1.0d0) goto 50
                  uscal = u*dble(nintw)
                  iint = int(uscal) + 1
                  if (iint.gt.nintw) iint = nintw
                  xscal = 2.0d0*(uscal-dble(iint-1)) - 1.0d0
                  wden = wtab(nordw,iint)
                  do iord = nordw-1,1,-1
                     wden = wden*xscal + wtab(iord,iint)
                  enddo
                  ituse = itargid(itarg)
                  ubase = u - hsq(ituse)
                  if (ubase.lt.0.0d0) ubase = 0.0d0
                  slen = 1.0d0 - hsq(ituse)
                  if (slen.le.0.0d0) goto 50
                  sbase = ubase/slen
                  if (sbase.lt.0.0d0) sbase = 0.0d0
                  if (sbase.gt.1.0d0) sbase = 1.0d0
                  if (do_s.eq.1) then
                     call drq_shiftleg_exev(6_8,sbase,
     1                  coefs(1,ituse),ps)
                     tfac = 1.0d0-u
                     g = tfac*ps
                     slp(ituse) = slp(ituse) + wden*g*sw
                  endif
                  if (do_d.eq.1) then
                     dot = snx*dx + sny*dy + snz*dz
                     wpt = wptab(nordw,iint)
                     do iord = nordw-1,1,-1
                        wpt = wpt*xscal + wptab(iord,iint)
                     enddo
                     call drq_shiftleg_fder(6_8,sbase,
     1                     coefs(1,ituse),ps,dps)
                     tfac = 1.0d0-u
                     g = tfac*ps
                     dg = tfac*dps/slen - ps
                     pd = -wpt*g - 2.0d0*wden*dg
                     dlp(ituse) = dlp(ituse) + dot*pd*dw*sigd
                     call drq_shiftleg_exev(6_8,sbase,
     1                     coefh(1,ituse),ps)
                     dlp(ituse) = dlp(ituse)
     1                     - hsgn(ituse)*delta*wden*tfac
     2                     *ps*dw*sigd
                  endif
   50             continue
               enddo
            enddo
         enddo
  100    continue
      enddo

      return
      end
