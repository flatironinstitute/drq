!
!  This file contains the program lap_green, which tests the single and
!  double layer potentials S and D computed by DRQ (drq_onsurf_guru at
!  the surface nodes, drq_offsurf_guru at targets off the surface) with
!  exact layer potentials on the unit sphere and with Green's identities
!  on the other test surfaces of ex_geom, and times S and D separately.
!  S and D have the kernel 1/(4 pi |x-y|) and the outward normal n, and
!  D at a surface node is the principal value.
!
!  Tests:
!    sphere       u = 0.7 Re[(x+iy)^8] + z Im[(x+iy)^7] is harmonic and
!                 homogeneous of degree 8, and with r = |x|,
!                 S[u] = u/17, D[u] = -u/34 on the sphere,
!                 S[u] = u/17, D[u] = -9u/17 inside,
!                 S[u] = u/(17 r^17), D[u] = 8u/(17 r^17) outside.
!    stellarator  the interior Green's identity S[du/dn] - D[u] = u/2
!                 at the surface nodes for u = exp(x/2) cos(y/2).
!    torus, cushion, iltori, wobbly
!                 the exterior Green's identity for the field u of the
!                 point sources of geom_sources, which lie inside the
!                 surface: D[u] - S[du/dn] is u/2 at the surface nodes,
!                 u at exterior points, and 0 at interior points.
!  With adapt=d > 0 (torus only), the mesh is the adaptive mesh of
!  geom_torus_adaptive, refined toward one unit point source at
!  distance d inside the surface, and u is the field of that source.
!  For wobbly, the mesh is the adaptive mesh of the torus with pins read
!  from the .go3 file given by file= (geom_go3), sampled at node order p;
!  n is not used.
!
!  Usage:
!    lap_green geom p n [eps=1e-12] [m] [eta] [rho=0] [nqnear]
!      [nqsmooth] [transfer] [nqdiff] [ratio=2] [window=2] [cband=0]
!      [ngrid=0] [reps=1] [adapt=0] [alpha=1] [nqref=0] [file=path]
!      [mesh=path]
!  geom, p and n come first; the other arguments are key=value pairs:
!    geom       sphere, torus, cushion, stellarator, iltori or wobbly
!    p          node order (patch order p-1)
!    n          mesh parameter of geom_build
!    eps        requested accuracy: the accuracy of DMK and of the
!               tables; it also selects the prolate bandlimit unless
!               cband > 0
!    m          regularization order (3, 5, ..., 13)
!    eta        delta_0/h, with delta_0 the cutoff of the patches of
!               level 0 and h the mesh size (field h)
!    rho        if rho > 0, eta = rho/smax, so that the radius
!               smax*delta_0 of the residual kernel (the correction
!               radius of the paper) is rho*h
!    nqnear     node order p_loc of the rule for the local part
!    nqsmooth   node order p_sm of the rule for the sources of DMK (0:
!               the surface nodes)
!    transfer   1: the local part acts at the cutoff delta =
!               delta_0/ratio, and the difference kernel between delta_0
!               and delta is summed directly; 0: the local part acts at
!               delta_0
!    nqdiff     node order p_diff of the rule for the difference kernel
!               (transfer=1 needs nqdiff > 0)
!    ratio      the ratio delta_0/delta of the two cutoffs
!    window     2: the prolate window; 1: the Gaussian window, for
!               comparisons only (on the surface, a mesh of one level
!               and one component, transfer=0; the mollified part is
!               summed directly)
!    cband      prolate bandlimit c (0: chosen from eps)
!    ngrid      if ngrid > 0, S and D are also evaluated at the points
!               off the surface of the ngrid^3 grid on the box of
!               geom_box (not for stellarator and wobbly)
!    reps       number of runs of the evaluations at the surface nodes
!    adapt      distance d of the point source of the adaptive mesh (0:
!               the mesh of geom_build)
!    alpha      refinement factor of geom_torus_adaptive
!    nqref      if nqref > 0, S and D at the surface nodes are evaluated
!               again with the rule of node order nqref for the sources
!               of DMK (field err_sm)
!    file       the .go3 file of wobbly
!    mesh       if given, the corners and the level of every patch are
!               written to this file, one patch per line, and the
!               program stops
!  m, eta, nqnear, nqsmooth, transfer and nqdiff that are not given are
!  those of drq_params for p and eps.  With them, the local part
!  acts at delta = delta_0/2 = 0.4h.
!
!  Output: a line 'RESULT geom=...' and indented lines of name=value
!  fields (times in seconds, wall clock):
!    geom, p, n, m, eps, eta, nqnear, nqsmooth, window, transfer,
!    nqdiff, ratio
!               the parameters of the run, defaults included
!    npatches   number of patches
!    h          mesh size: the mean over the patches j of 2^l_j times
!               twice the largest distance from a vertex of patch j to
!               the centroid of its vertices, l_j the level of patch j
!    delta      the cutoff delta_0 = eta*h of the patches of level 0
!    smax       radius of the residual kernel in units of delta_0
!               (drq_smax; 1 for the prolate window)
!    rho        smax*eta, the radius of the residual kernel in units of h
!    npts       number of surface nodes
!    tS, tD     times of S and of D at the surface nodes (medians of
!               reps runs)
!    tS_smooth, tD_smooth
!               times of their mollified parts
!    tS_local, tD_local
!               times of their local parts (closest points excluded)
!    rateS, rateD
!               npts/tS and npts/tD, in surface nodes per second
!    tS_interp, tS_dmk, tS_diff
!               the steps of the mollified part of S: the density
!               coefficients and the oversampling to the sources of DMK,
!               DMK, and the difference kernel; likewise for D
!    tS_tables, tS_search, tS_coef, tS_quad
!               the steps of the local part of S: the tables, the search
!               for the patches near each target, the coefficients of
!               the local regularized kernels at targets off the surface
!               (or off another component), and the quadrature; likewise
!               for D
!    err        error at the surface nodes: max(errS, errD) on the
!               sphere, max|S[du/dn] - D[u] - u/2|/max|du/dn| on the
!               stellarator, and max|D[u] - S[du/dn] - u/2|/max|u|
!               otherwise
!    errS, errD
!               on the sphere, max|S[u] - u/17|/max|u/17| and
!               max|D[u] + u/34|/max|u/34| at the surface nodes; -1
!               otherwise
!    nqref, err_sm
!               (nqref > 0) the largest change of S[du/dn] - D[u]
!               (S[u] - D[u] on the sphere) at the surface nodes when the
!               rule of node order nqsmooth for the sources of DMK is
!               replaced by that of node order nqref, relative to
!               max|du/dn| on the stellarator and max|u| otherwise: the
!               quadrature error of the mollified part
!    hmin, hmax, hworst
!               twice the largest distance from a vertex to the centroid
!               of the vertices, smallest and largest over the patches,
!               and for the patch of the node with the largest error
!    adapt, alpha, maxlev, levworst
!               (adapt > 0) the distance of the source, the refinement
!               factor, the finest level, and the level of the patch of
!               the node with the largest error
!    npatches_file, maxlev, levworst, nlev0
!               (wobbly) the number of patches of the file, the finest
!               level, the level of the patch of the node with the
!               largest error, and the number of patches of level 0
!    xworst     (wobbly) the node with the largest error
!    err_gauss  (wobbly) max|D[1] + 1/2|/(1/2) at the surface nodes
!               (Gauss's law; untimed), followed by the node at which it
!               is largest
!    ntarg      (ngrid > 0) number of targets: the grid points except
!               those on the sphere or within 1e-6 inside the other
!               surfaces
!    errS_off, errD_off
!               (sphere) max|S[u] - S_exact|/max|S_exact| and
!               max|D[u] - D_exact|/max|D_exact| over the grid points
!    err_rrq    (sphere) the test of the RRQ study: max|8 S[u] - D[u]|
!               over the exterior grid points relative to max|u| there,
!               where 8 S[u] - D[u] = S[du/dn] - D[u] = 0 since
!               du/dn = 8u on the sphere (sphere_umax gives the factor
!               to the normalization of the RRQ study)
!    err_ext, err_int
!               (not sphere) max|D[u] - S[du/dn] - u| over the exterior
!               grid points and max|D[u] - S[du/dn]| over the interior
!               ones, both relative to max|u| over the exterior grid
!               points
!    worst x    the grid point with the largest error
!    dnode, dnode/delta
!               its distance from the nearest surface node, and that
!               distance over delta_0
!    ntarg_close
!               number of grid points that receive a local part
!    toffS, toffS_smooth, toffS_local, toffS_close
!               times of S at the grid points (one run): the total, the
!               mollified part, the local part without the closest
!               points, and the closest points; likewise toffD...
!    toffS_interp, ..., toffS_diff
!               the steps as for tS_...; likewise toffD_...
!
!  Studies of examples/cases/studies.py that run lap_green: stellarator,
!  offsurf, green, window, near, smooth, radius, order, adaptive,
!  adaptive_near and adaptive_conv.  The throughputs of the paper's
!  tables are npts divided by tS, tS_smooth and tS_local on the surface;
!  off the surface, they are ntarg divided by toffS and toffS_smooth,
!  and ntarg_close divided by toffS_local + toffS_close (likewise for
!  D).  The mesh drawn by examples/plots/plot_wobbly_geometry.m is
!  written by
!    lap_green wobbly 7 0 file=examples/data/wobbly.go3
!      mesh=examples/data/wobbly_mesh.dat
!
!  Internal routines:
!    - harmonic: the density u of the test and its gradient
!    - median: the median of an array
!    - read_args: reads the command line
!    - fail: prints an error code and stops
!
program lap_green
  use ex_geom
  implicit none
  character(len=32) :: geom
  character(len=512) :: fname, fmesh
  integer(8) :: p, n, m, nqnear, nqsmooth, iwindow, ngrid, reps, itransfer
  integer(8) :: nqdiff
  real(8) :: eps, eta, cband, rho, smax, ratio, adapt, alpha
  integer(8) :: npatches, npts, ier, i, j, k, l, ir, ntarg, ns, lmax
  integer(8) :: iw, jw, nfile
  integer(8), allocatable :: norders(:), ixyzs(:), iptype(:), icomp(:)
  integer(8), allocatable :: ilevs(:), lev0(:)
  real(8), allocatable :: srcvals(:,:), srccoefs(:,:), u(:), un(:)
  real(8), allocatable :: pots(:), potd(:), exs(:), exd(:)
  real(8), allocatable :: pots2(:), potd2(:), ones(:), d1(:)
  real(8) :: tdum(12)
  integer(8) :: nqref
  real(8) :: err_sm, err_gauss
  integer(8) :: iwg
  integer :: iu
  real(8), allocatable :: cms(:,:), rads(:), cxyz(:,:,:), times(:,:,:)
  real(8), allocatable :: targs(:,:), offs(:), offd(:), offxs(:), offxd(:)
  real(8), allocatable :: res(:), rnode(:)
  logical, allocatable :: ext(:)
  real(8) :: h, delta, dpars(2), ti(12), ts(12), td(12), errs, errd, err
  real(8) :: x(3), r, errs_off, errd_off, grad(3), lo(3), hi(3)
  real(8) :: src(3,4), q(4), pi, umax, err_int, dnode, toff(12,2), err_rrq

  pi = 4*atan(1.0d0)
  call read_args()
  call drq_options(itransfer, iwindow, cband)
  call drq_diffker_rule(nqdiff)
  call drq_diffker_ratio(ratio)
!  the mesh, the levels lev0 of its patches, and the point sources
  nfile = 0
  if (geom == 'wobbly') then
     call geom_go3(trim(fname), p, npatches, norders, ixyzs, iptype, &
          npts, srcvals, srccoefs, icomp, lev0, nfile, ier)
     if (ier /= 0) call fail('geom_go3', ier)
     call geom_sources(geom, ns, src, q)
  else if (adapt > 0) then
     if (geom /= 'torus') call fail('adapt needs geom torus', 1_8)
     call geom_torus_adaptive(p, n, adapt, alpha, npatches, norders, ixyzs, &
          iptype, npts, srcvals, srccoefs, icomp, lev0, src(:,1), ier)
     if (ier /= 0) call fail('geom_torus_adaptive', ier)
     ns = 1
     q(1) = 1
  else
     call geom_build(geom, p, n, npatches, norders, ixyzs, iptype, npts, &
          srcvals, srccoefs, icomp, ier)
     if (ier /= 0) call fail('geom_build', ier)
     call geom_sources(geom, ns, src, q)
     allocate(lev0(npatches))
     lev0 = 0
  endif
!  the corners of the patches and the largest distance rads from a
!  corner to their centroid; with mesh=, write the patches and stop
  allocate(cxyz(3,3,npatches), cms(3,npatches), rads(npatches))
  call drq_patch_corners(npatches, norders, ixyzs, iptype, &
       npts, srcvals, cxyz, ier)
  call drq_centroid_rads(npatches, cxyz, cms, rads, ier)
  if (fmesh /= '') then
     open(newunit=iu, file=trim(fmesh), status='replace', action='write')
     do j = 1, npatches
        write(iu,'(9f10.6,i3)') cxyz(:,:,j), lev0(j)
     enddo
     close(iu)
     stop
  endif
!  the mesh size h, with the patch sizes scaled to level 0, and the
!  cutoff delta_0 = eta*h of the patches of level 0
  h = 2*sum(rads*2.0d0**lev0)/npatches
  call drq_smax(eps, m, smax)
  if (rho > 0) eta = rho/smax
  delta = eta*h
  allocate(ilevs(npatches), u(npts), un(npts), pots(npts), potd(npts))
  allocate(exs(npts), exd(npts), times(12,2,reps))
  ilevs = lev0
!  the density u and its normal derivative un at the nodes
  do i = 1, npts
     call harmonic(srcvals(1:3,i), u(i), grad)
     un(i) = dot_product(srcvals(10:12,i), grad)
  enddo

!  S and D at the nodes, reps times: S[u] on the sphere and S[du/dn]
!  otherwise, and D[u]
  do ir = 1, reps
     dpars = [1.0d0, 0.0d0]
     if (geom == 'sphere') then
        call drq_onsurf_guru(npatches, norders, ixyzs, iptype, npts, &
             srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqnear, &
             nqsmooth, dpars, u, pots, ti, ier)
     else
        call drq_onsurf_guru(npatches, norders, ixyzs, iptype, npts, &
             srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqnear, &
             nqsmooth, dpars, un, pots, ti, ier)
     endif
     if (ier /= 0) call fail('drq_onsurf_guru', ier)
     times(:,1,ir) = ti
     dpars = [0.0d0, 1.0d0]
     call drq_onsurf_guru(npatches, norders, ixyzs, iptype, npts, &
          srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqnear, nqsmooth, &
          dpars, u, potd, ti, ier)
     if (ier /= 0) call fail('drq_onsurf_guru', ier)
     times(:,2,ir) = ti
  enddo
  do k = 1, 12
     ts(k) = median(times(k,1,:))
     td(k) = median(times(k,2,:))
  enddo

!  the errors of the tests at the nodes
  errs = -1
  errd = -1
  if (geom == 'sphere') then
     exs = u/17
     exd = -u/34
     errs = maxval(abs(pots-exs))/maxval(abs(exs))
     errd = maxval(abs(potd-exd))/maxval(abs(exd))
     err = max(errs, errd)
  else if (geom == 'stellarator') then
     err = maxval(abs(pots-potd-u/2))/maxval(abs(un))
  else
     err = maxval(abs(potd-pots-u/2))/maxval(abs(u))
  endif
!  quadrature error of the mollified part: S and D again with the rule
!  of node order nqref for the sources of DMK
  err_sm = -1
  if (nqref > 0) then
     allocate(pots2(npts), potd2(npts))
     dpars = [1.0d0, 0.0d0]
     if (geom == 'sphere') then
        call drq_onsurf_guru(npatches, norders, ixyzs, iptype, npts, &
             srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqnear, &
             nqref, dpars, u, pots2, ti, ier)
     else
        call drq_onsurf_guru(npatches, norders, ixyzs, iptype, npts, &
             srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqnear, &
             nqref, dpars, un, pots2, ti, ier)
     endif
     if (ier /= 0) call fail('drq_onsurf_guru', ier)
     dpars = [0.0d0, 1.0d0]
     call drq_onsurf_guru(npatches, norders, ixyzs, iptype, npts, &
          srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqnear, nqref, &
          dpars, u, potd2, ti, ier)
     if (ier /= 0) call fail('drq_onsurf_guru', ier)
     err_sm = maxval(abs((pots-potd)-(pots2-potd2)))
     if (geom == 'stellarator') then
        err_sm = err_sm/maxval(abs(un))
     else
        err_sm = err_sm/maxval(abs(u))
     endif
  endif
!  the node iw with the largest error and its patch jw
  allocate(rnode(npts))
  if (geom == 'sphere') then
     rnode = max(abs(pots-exs)/maxval(abs(exs)), abs(potd-exd)/maxval(abs(exd)))
  else if (geom == 'stellarator') then
     rnode = abs(pots-potd-u/2)
  else
     rnode = abs(potd-pots-u/2)
  endif
  iw = maxloc(rnode, 1)
  jw = 1
  do j = 1, npatches
     if (ixyzs(j) <= iw .and. iw < ixyzs(j+1)) jw = j
  enddo
!  wobbly: Gauss's law D[1] = -1/2 at the nodes, which holds on a
!  closed surface whatever the sources (untimed)
  err_gauss = -1
  if (geom == 'wobbly') then
     allocate(ones(npts), d1(npts))
     ones = 1
     dpars = [0.0d0, 1.0d0]
     call drq_onsurf_guru(npatches, norders, ixyzs, iptype, npts, &
          srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqnear, nqsmooth, &
          dpars, ones, d1, tdum, ier)
     if (ier /= 0) call fail('drq_onsurf_guru', ier)
     err_gauss = maxval(abs(d1 + 0.5d0))/0.5d0
     iwg = maxloc(abs(d1 + 0.5d0), 1)
     deallocate(ones, d1)
  endif

!  S and D at the points of the grid off the surface
  ntarg = 0
  errs_off = -1
  errd_off = -1
  err_int = -1
  dnode = -1
  if (ngrid > 0 .and. geom /= 'stellarator' .and. geom /= 'wobbly') then
     call geom_box(geom, lo, hi)
     allocate(targs(3,ngrid**3), ext(ngrid**3))
     do k = 0, ngrid-1
        do j = 0, ngrid-1
           do i = 0, ngrid-1
              x = lo + (hi-lo)*[i, j, k]/dble(ngrid-1)
              if (geom == 'sphere') then
                 if (abs(sqrt(sum(x**2))-1) < 1.0d-10) cycle
              endif
!  interior points within 1e-6 of the exact surface are left out:
!  the discretized surface may pass on either side of them
              if (geom /= 'sphere' .and. .not. geom_exterior(geom, x, &
                   1.0d-10) .and. geom_exterior(geom, x, -1.0d-6)) cycle
              ntarg = ntarg + 1
              targs(:,ntarg) = x
              ext(ntarg) = geom_exterior(geom, x, 1.0d-10)
           enddo
        enddo
     enddo
     allocate(offs(ntarg), offd(ntarg), offxs(ntarg), offxd(ntarg))
     allocate(res(ntarg))
     dpars = [1.0d0, 0.0d0]
     if (geom == 'sphere') then
        call drq_offsurf_guru(npatches, norders, ixyzs, iptype, npts, &
             srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqnear, &
             nqsmooth, 3_8, ntarg, targs, dpars, u, offs, toff(:,1), ier)
     else
        call drq_offsurf_guru(npatches, norders, ixyzs, iptype, npts, &
             srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqnear, &
             nqsmooth, 3_8, ntarg, targs, dpars, un, offs, toff(:,1), ier)
     endif
     if (ier /= 0) call fail('drq_offsurf_guru', ier)
     dpars = [0.0d0, 1.0d0]
     call drq_offsurf_guru(npatches, norders, ixyzs, iptype, npts, &
          srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqnear, nqsmooth, &
          3_8, ntarg, targs, dpars, u, offd, toff(:,2), ier)
     if (ier /= 0) call fail('drq_offsurf_guru', ier)
     do l = 1, ntarg
        call harmonic(targs(:,l), offxs(l), grad)
     enddo
!  Near the surface, Green's identity holds for the discretized surface,
!  which differs from the exact one by the error of the surface
!  representation.  A grid point is exterior when the computed D[1],
!  -1 inside the discretized surface and 0 outside it, is above -1/2
!  (untimed).
     if (geom /= 'sphere') then
        allocate(ones(npts), d1(ntarg))
        ones = 1
        call drq_offsurf_guru(npatches, norders, ixyzs, iptype, npts, &
             srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqnear, &
             nqsmooth, 3_8, ntarg, targs, dpars, ones, d1, tdum, ier)
        if (ier /= 0) call fail('drq_offsurf_guru', ier)
        ext(1:ntarg) = d1 > -0.5d0
     endif
     if (geom == 'sphere') then
!  the test of the RRQ study: du/dn = 8u on the sphere, so that
!  S[du/dn] - D[u] = 8 S[u] - D[u] vanishes outside; its maximum
!  relative to max|u| outside
        umax = maxval(abs(offxs), mask=ext(1:ntarg))
        err_rrq = maxval(abs(8*offs-offd), mask=ext(1:ntarg))/umax
        do l = 1, ntarg
           r = sqrt(sum(targs(:,l)**2))
           if (r < 1) then
              offxd(l) = -9*offxs(l)/17
              offxs(l) = offxs(l)/17
           else
              offxs(l) = offxs(l)/(17*r**17)
              offxd(l) = 8*offxs(l)
           endif
        enddo
        errs_off = maxval(abs(offs-offxs))/maxval(abs(offxs))
        errd_off = maxval(abs(offd-offxd))/maxval(abs(offxd))
        res = max(abs(offs-offxs)/maxval(abs(offxs)), &
             abs(offd-offxd)/maxval(abs(offxd)))
     else
!  exterior: D[u] - S[du/dn] = u; interior: 0
        umax = maxval(abs(offxs), mask=ext(1:ntarg))
        do l = 1, ntarg
           res(l) = offd(l) - offs(l)
           if (ext(l)) res(l) = res(l) - offxs(l)
        enddo
        res = abs(res)/umax
        errs_off = maxval(res, mask=ext(1:ntarg))
        err_int = maxval(res, mask=.not.ext(1:ntarg))
     endif
!  distance from the worst target to the nearest surface node
     lmax = maxloc(res, 1)
     dnode = sqrt(minval((srcvals(1,:)-targs(1,lmax))**2 &
          + (srcvals(2,:)-targs(2,lmax))**2 &
          + (srcvals(3,:)-targs(3,lmax))**2))
  endif

  write(*,'(a,a,3(a,i0),a,i0,a,es8.1,a,f7.4,2(a,es10.3),5(a,i0),a,f6.3)') &
       'RESULT geom=', trim(geom), ' p=', p, ' n=', n, ' npatches=', &
       npatches, ' m=', m, ' eps=', eps, ' eta=', eta, ' h=', h, &
       ' delta=', delta, ' nqnear=', nqnear, ' nqsmooth=', nqsmooth, &
       ' window=', iwindow, ' transfer=', itransfer, ' nqdiff=', nqdiff, &
       ' ratio=', ratio
  write(*,'(2(a,f8.4))') '  smax=', smax, ' rho=', smax*eta
  write(*,'(a,i0,4(a,es10.3))') '  npts=', npts, ' tS=', ts(1), &
       ' tS_smooth=', ts(2), ' tS_local=', ts(3), ' rateS=', npts/ts(1)
  write(*,'(4(a,es10.3))') '  tD=', td(1), ' tD_smooth=', td(2), &
       ' tD_local=', td(3), ' rateD=', npts/td(1)
  write(*,'(7(a,es10.3))') '  tS_interp=', ts(6), ' tS_dmk=', ts(7), &
       ' tS_tables=', ts(8), ' tS_search=', ts(9), ' tS_coef=', ts(10), &
       ' tS_quad=', ts(11), ' tS_diff=', ts(12)
  write(*,'(7(a,es10.3))') '  tD_interp=', td(6), ' tD_dmk=', td(7), &
       ' tD_tables=', td(8), ' tD_search=', td(9), ' tD_coef=', td(10), &
       ' tD_quad=', td(11), ' tD_diff=', td(12)
  write(*,'(3(a,es10.3))') '  err=', err, ' errS=', errs, ' errD=', errd
  if (nqref > 0) write(*,'(a,i0,a,es10.3)') '  nqref=', nqref, &
       ' err_sm=', err_sm
  write(*,'(3(a,es10.3))') '  hmin=', 2*minval(rads), ' hmax=', &
       2*maxval(rads), ' hworst=', 2*rads(jw)
  if (adapt > 0) write(*,'(2(a,es10.3),2(a,i0))') '  adapt=', adapt, &
       ' alpha=', alpha, ' maxlev=', maxval(ilevs), ' levworst=', ilevs(jw)
  if (nfile > 0) then
     write(*,'(4(a,i0))') '  npatches_file=', nfile, ' maxlev=', &
          maxval(ilevs), ' levworst=', ilevs(jw), ' nlev0=', count(ilevs == 0)
     write(*,'(a,3f9.5,a,es10.3,a,3f9.5)') '  xworst=', srcvals(1:3,iw), &
          ' err_gauss=', err_gauss, ' at ', srcvals(1:3,iwg)
  endif
  if (ntarg > 0) then
     if (geom == 'sphere') then
        write(*,'(a,i0,3(a,es10.3))') '  ntarg=', ntarg, ' errS_off=', &
             errs_off, ' errD_off=', errd_off, ' err_rrq=', err_rrq
     else
        write(*,'(a,i0,2(a,es10.3))') '  ntarg=', ntarg, ' err_ext=', &
             errs_off, ' err_int=', err_int
     endif
     write(*,'(a,3f9.5,2(a,es10.3))') '  worst x=', targs(:,lmax), &
          ' dnode=', dnode, ' dnode/delta=', dnode/delta
     write(*,'(a,i0,4(a,es10.3))') '  ntarg_close=', nint(toff(5,1),8), &
          ' toffS=', toff(1,1), ' toffS_smooth=', toff(2,1), &
          ' toffS_local=', toff(3,1), ' toffS_close=', toff(4,1)
     write(*,'(4(a,es10.3))') '  toffD=', toff(1,2), ' toffD_smooth=', &
          toff(2,2), ' toffD_local=', toff(3,2), ' toffD_close=', toff(4,2)
     write(*,'(7(a,es10.3))') '  toffS_interp=', toff(6,1), &
          ' toffS_dmk=', toff(7,1), ' toffS_tables=', toff(8,1), &
          ' toffS_search=', toff(9,1), ' toffS_coef=', toff(10,1), &
          ' toffS_quad=', toff(11,1), ' toffS_diff=', toff(12,1)
     write(*,'(7(a,es10.3))') '  toffD_interp=', toff(6,2), &
          ' toffD_dmk=', toff(7,2), ' toffD_tables=', toff(8,2), &
          ' toffD_search=', toff(9,2), ' toffD_coef=', toff(10,2), &
          ' toffD_quad=', toff(11,2), ' toffD_diff=', toff(12,2)
  endif

contains

  subroutine harmonic(y, f, gf)
!
!  This subroutine returns the density u of the test and its gradient
!  at y: the harmonic polynomial of degree 8 on the sphere (whose test
!  needs no gradient, gf = 0), exp(x/2) cos(y/2) on the stellarator,
!  and the field of the point sources src with the strengths q
!  otherwise.
!
!  Input arguments:
!    - y: real *8 (3)
!        the point
!
!  Output arguments:
!    - f: real *8
!        u(y)
!    - gf: real *8 (3)
!        the gradient of u at y
!
    real(8), intent(in) :: y(3)
    real(8), intent(out) :: f, gf(3)
    complex(8) :: w
    real(8) :: dy(3), rr
    integer(8) :: kk
    if (geom == 'sphere') then
       w = cmplx(y(1), y(2), 8)
       f = 0.7d0*real(w**8) + y(3)*aimag(w**7)
       gf = 0
    else if (geom == 'stellarator') then
       f = exp(y(1)/2)*cos(y(2)/2)
       gf = [f/2, -exp(y(1)/2)*sin(y(2)/2)/2, 0.0d0]
    else
       f = 0
       gf = 0
       do kk = 1, ns
          dy = y - src(:,kk)
          rr = sqrt(sum(dy**2))
          f = f + q(kk)/(4*pi*rr)
          gf = gf - q(kk)*dy/(4*pi*rr**3)
       enddo
    endif
  end subroutine harmonic

  real(8) function median(a)
!
!  The median of a: the element of rank (size(a)+1)/2 in increasing
!  order (insertion sort).
!
    real(8), intent(in) :: a(:)
    real(8) :: b(size(a)), t
    integer :: i1, i2
    b = a
    do i1 = 2, size(b)
       t = b(i1)
       i2 = i1 - 1
       do while (i2 >= 1)
          if (b(i2) <= t) exit
          b(i2+1) = b(i2)
          i2 = i2 - 1
       enddo
       b(i2+1) = t
    enddo
    median = b((size(b)+1)/2)
  end function median

  subroutine read_args()
!
!  This subroutine reads geom, p, n and the keywords of the command
!  line (see the header of the file).  The parameters not given take
!  their defaults; md, etad, itrd, qnd, qsd and qdd are those of
!  drq_params.
!
    integer(8) :: md, itrd, qnd, qsd, qdd
    real(8) :: etad
    character(len=512) :: arg, key, val
    integer :: ia, ieq
    if (command_argument_count() < 3) then
       write(*,'(a)') 'usage: lap_green geom p n [eps=1e-12] [m] [eta]' &
            //' [rho=0] [nqnear] [nqsmooth] [transfer] [nqdiff] [ratio=2]' &
            //' [window=2] [cband=0] [ngrid=0] [reps=1] [adapt=0] [alpha=1]' &
            //' [nqref=0] [file=path] [mesh=path]'
       stop 1
    endif
    call get_command_argument(1, geom)
    call get_command_argument(2, arg)
    read(arg,*) p
    call get_command_argument(3, arg)
    read(arg,*) n
    m = -1
    eps = 1.0d-12
    eta = -1
    rho = 0
    nqnear = -1
    nqsmooth = -1
    iwindow = 2
    cband = 0
    ngrid = 0
    reps = 1
    itransfer = -1
    nqdiff = -1
    ratio = 2
    adapt = 0
    alpha = 1
    nqref = 0
    fname = ''
    fmesh = ''
    do ia = 4, command_argument_count()
       call get_command_argument(ia, arg)
       ieq = index(arg, '=')
       key = arg(1:ieq-1)
       val = arg(ieq+1:)
       select case (key)
       case ('m')
          read(val,*) m
       case ('eps')
          read(val,*) eps
       case ('eta')
          read(val,*) eta
       case ('rho')
          read(val,*) rho
       case ('nqnear')
          read(val,*) nqnear
       case ('nqsmooth')
          read(val,*) nqsmooth
       case ('window')
          read(val,*) iwindow
       case ('cband')
          read(val,*) cband
       case ('transfer')
          read(val,*) itransfer
       case ('nqdiff')
          read(val,*) nqdiff
       case ('ratio')
          read(val,*) ratio
       case ('ngrid')
          read(val,*) ngrid
       case ('reps')
          read(val,*) reps
       case ('adapt')
          read(val,*) adapt
       case ('alpha')
          read(val,*) alpha
       case ('nqref')
          read(val,*) nqref
       case ('file')
          fname = val
       case ('mesh')
          fmesh = val
       case default
          write(*,'(2a)') 'unknown argument ', trim(arg)
          stop 1
       end select
    enddo
    call drq_params(p, eps, md, etad, itrd, qnd, qsd, qdd)
    if (m < 0) m = md
    if (eta < 0) eta = etad
    if (itransfer < 0) itransfer = itrd
    if (nqnear < 0) nqnear = qnd
    if (nqsmooth < 0) nqsmooth = qsd
    if (nqdiff < 0) nqdiff = qdd
  end subroutine read_args

  subroutine fail(name, ierr)
!
!  This subroutine prints the name of the routine that failed and its
!  error code ierr, and stops with exit code 2.
!
    character(*), intent(in) :: name
    integer(8), intent(in) :: ierr
    write(*,'(a,a,i0)') name, ': ier=', ierr
    stop 2
  end subroutine fail

end program lap_green
