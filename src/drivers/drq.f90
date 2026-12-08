!
!  This file contains the user-callable routines of DRQ (DMK-accelerated
!  regularized quadrature) for the Laplace single and double layer
!  potentials in three dimensions, and their internal routines.  The
!  routines evaluate
!
!    pot(x) = alpha*S[sigma](x) + beta*D[sigma](x),
!
!    S[sigma](x) = int_Gamma G(x,y) sigma(y) dS_y,
!    D[sigma](x) = int_Gamma n(y).grad_y G(x,y) sigma(y) dS_y,
!    G(x,y) = 1/(4 pi |x-y|),
!
!  at the surface nodes or at targets off the surface, with n the unit
!  outward normal; at a surface node, D is the principal value (no jump
!  term is added).  Each potential is the sum of the mollified part
!  S^moll = S^sm + S^diff and the local part S^loc.  DMK evaluates S^sm
!  with the cutoff delta_0 (the argument delta of the drivers).  S^diff,
!  the difference kernel between the cutoffs delta_0 and delta_0/2, and
!  S^loc, the local regularized kernel with the cutoff delta_0/2, are
!  integrated on the patches near each target.  Without the difference
!  kernel (ifdiff = 0 in drq_options), S^diff = 0 on a quasi-uniform
!  mesh and S^loc has the cutoff delta_0.  On an adaptive mesh, a patch
!  of level l has the cutoff delta_0/2**l.
!
!  drq_onsurf and drq_offsurf choose every parameter from the
!  accuracy eps.  The guru routines drq_onsurf_guru and
!  drq_offsurf_guru take the parameters as arguments; they are
!  combined as follows, with h the mean patch diameter of drq_mesh_size:
!
!    call drq_params(p, eps, m, eta, ifdiff, nqloc, nqsm, nqdiff)
!    call drq_options(ifdiff, 2_8, 0.0d0)
!    call drq_diffker_rule(nqdiff)
!    delta = eta*h
!    call drq_onsurf_guru(npatches, norders, ixyzs, iptype, npts, &
!         srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqloc, nqsm, &
!         dpars, sigma, pot, timeinfo, ier)
!
!  and in the same way drq_offsurf_guru.  The settings of
!  drq_options, drq_diffker_rule and drq_diffker_ratio are
!  kept until they are set again.  For repeated evaluations on one
!  surface, the routines of drq_near.f90 store S^diff and S^loc as
!  sparse matrices.
!
!  User-callable routines:
!    - drq_onsurf: alpha*S[sigma] + beta*D[sigma] at the surface
!        nodes, with the parameters chosen from eps
!    - drq_offsurf: alpha*S[sigma] + beta*D[sigma] at targets off
!        the surface, with the parameters chosen from eps
!    - drq_onsurf_guru: alpha*S[sigma] + beta*D[sigma] at the surface
!        nodes, with the parameters given
!    - drq_offsurf_guru: alpha*S[sigma] + beta*D[sigma] at targets off
!        the surface, with the parameters given
!    - drq_params: suggested parameters for the node order p and
!        the accuracy eps
!    - drq_options: sets the difference kernel, the window and the
!        prolate bandlimit
!    - drq_diffker_rule: sets the rule for the difference kernel
!    - drq_diffker_ratio: sets the ratio of the two cutoffs of the
!        difference kernel
!    - drq_smax: radius of the local part in units of its cutoff
!
!  Internal routines:
!    - drq_offsurf_tabs (module drq_tabs): tables of the
!        off-surface local part, kept between calls
!    - drq_check: input checks shared by the drivers
!    - drq_check_ratio: ratio of the two cutoffs of the difference
!        kernel and its checks
!    - drq_qwts: quadrature weights of the surface nodes
!    - drq_patch_balls: balls that contain the patches
!    - drq_sm: S^sm by DMK
!    - drq_onsurf_loc: S^diff and S^loc at the surface nodes of a
!        quasi-uniform mesh
!    - drq_copy_comp: copies the patches of one component
!    - drq_onsurf_comps: S^diff and S^loc at the surface nodes of a
!        surface of several components
!    - drq_patch_cover: covering radii of the nodes of the patches
!    - drq_closest: signed distance from a point to a component
!    - drq_offsurf_loc: S^diff and S^loc at targets off a
!        quasi-uniform mesh
!    - drq_offsurf_adap: S^diff and S^loc at targets off an adaptive
!        mesh
!

!
!  Tables of the off-surface local part, kept between calls and rebuilt
!  when the regularization order or the prolate window (eps or the
!  bandlimit) changes: ctab, the Chebyshev table of the coefficients of
!  the local regularized kernels in the height (l3d_regoff_chebtab), and
!  wtab and wptab, the window and its derivative.
!
module drq_tabs
  implicit none
  real(8), allocatable :: ctab(:,:,:), wtab(:,:), wptab(:,:)
  integer(8) :: nfunc = 0, nordc = 0, nintc = 0, nordw = 0, nintw = 0
  integer(8) :: iregord0 = -1, nterms0 = -1
  real(8) :: epskey0 = -1, c0 = -1

contains

  subroutine drq_offsurf_tabs(iregord, eps, ier)
!
!  This subroutine builds the tables of the module for the
!  regularization order iregord, the accuracy eps, and the prolate
!  window set by l3d_prol_seteps, unless they are built already.
!
!  Input arguments:
!    - iregord: integer *8
!        regularization order m
!    - eps: real *8
!        accuracy of the tables of the window
!
!  Output arguments:
!    - ier: integer *8
!        error code: 0 on success, otherwise that of l3d_prol_info or
!        l3d_regoff_chebtab
!
    integer(8), intent(in) :: iregord
    real(8), intent(in) :: eps
    integer(8), intent(out) :: ier
    integer(8) :: nf, nc, ni, nw, niw, nterms
    real(8) :: epskey, c

    ier = 0
    call l3d_regoff_tabpars(nf, nc, ni)
    call l3d_reg_tabpars(eps, iregord, 1.0d0, nw, niw)
    call l3d_prol_info(epskey, c, nterms, ier)
    if (ier /= 0) return
    if (allocated(ctab) .and. iregord == iregord0 .and. nf == nfunc .and. &
         nc == nordc .and. ni == nintc .and. nw == nordw .and. &
         niw == nintw .and. nterms == nterms0 .and. epskey == epskey0 .and. &
         c == c0) return

    if (allocated(ctab)) deallocate(ctab, wtab, wptab)
    nfunc = nf
    nordc = nc
    nintc = ni
    nordw = nw
    nintw = niw
    allocate(ctab(nfunc,nordc,nintc))
    allocate(wtab(nordw,nintw), wptab(nordw,nintw))
    call l3d_regoff_chebtab(iregord, nfunc, &
         nordc, nintc, ctab, ier)
    if (ier /= 0) then
       deallocate(ctab, wtab, wptab)
       return
    endif
    call l3d_prol_wintab(nordw, nintw, wtab)
    call l3d_prol_dwintab(nordw, nintw, wptab)
    iregord0 = iregord
    nterms0 = nterms
    epskey0 = epskey
    c0 = c
  end subroutine drq_offsurf_tabs

end module drq_tabs

subroutine drq_onsurf(npatches, norders, ixyzs, iptype, npts, &
     srccoefs, srcvals, icomp, ilevs, eps, dpars, sigma, pot, ier)
!
!  This subroutine evaluates
!
!    pot = alpha*S[sigma] + beta*D[sigma]
!
!  at the surface nodes, with D the principal value, choosing every
!  parameter from the accuracy eps: those of drq_params for the
!  node order norders(1)+1 and eps, and the cutoff delta_0 = eta*h with
!  h the mean patch diameter of drq_mesh_size.  It sets the options of
!  drq_options, drq_diffker_rule and drq_diffker_ratio to
!  these values and calls drq_onsurf_guru.
!
!  Input arguments:
!    - npatches: integer *8
!        number of patches
!    - norders: integer *8 (npatches)
!        order of discretization of each patch; all orders are equal,
!        norder <= 20
!    - ixyzs: integer *8 (npatches+1)
!        ixyzs(j) is the location in srccoefs, srcvals and sigma of the
!        first node of patch j; ixyzs(npatches+1) = npts+1
!    - iptype: integer *8 (npatches)
!        type of each patch, must be 1 (triangular patch discretized
!        with Vioreanu-Rokhlin nodes)
!    - npts: integer *8
!        number of surface nodes
!    - srccoefs: real *8 (9,npts)
!        Koornwinder expansion coefficients of xyz, dxyz/du and dxyz/dv
!        on each patch
!    - srcvals: real *8 (12,npts)
!        xyz, dxyz/du, dxyz/dv and the unit outward normal at the
!        surface nodes
!    - icomp: integer *8 (npatches)
!        connected component of each patch, 1,...,ncomp (all ones for
!        one closed surface)
!    - ilevs: integer *8 (npatches)
!        level of each patch (all zeros on a quasi-uniform mesh); see
!        drq_onsurf_guru
!    - eps: real *8
!        requested accuracy, 1e-12 <= eps <= 1e-4 (see drq_params)
!    - dpars: real *8 (2)
!        dpars(1) = alpha and dpars(2) = beta
!    - sigma: real *8 (npts)
!        density at the surface nodes
!
!  Output arguments:
!    - pot: real *8 (npts)
!        alpha*S[sigma] + beta*D[sigma] at the surface nodes
!    - ier: integer *8
!        error code, 0 on success; see drq_onsurf_guru
!
  implicit none
  integer(8), intent(in) :: npatches, npts
  integer(8), intent(in) :: norders(npatches), ixyzs(npatches+1)
  integer(8), intent(in) :: iptype(npatches), icomp(npatches)
  integer(8), intent(in) :: ilevs(npatches)
  real(8), intent(in) :: srccoefs(9,npts), srcvals(12,npts)
  real(8), intent(in) :: eps, dpars(2), sigma(npts)
  real(8), intent(out) :: pot(npts)
  integer(8), intent(out) :: ier
  integer(8) :: m, ifdiff, nqloc, nqsm, nqdiff, norder, npols, ncomp
  real(8) :: eta, h, timeinfo(12)

  ier = 8
  if (npatches < 1) return
  call drq_params(norders(1)+1, eps, m, eta, ifdiff, nqloc, nqsm, &
       nqdiff)
  call drq_check(npatches, norders, ixyzs, iptype, npts, icomp, eps, m, &
       1.0d0, 2_8, norder, npols, ncomp, ier)
  if (ier /= 0) return
  call drq_options(ifdiff, 2_8, 0.0d0)
  call drq_diffker_rule(nqdiff)
  call drq_diffker_ratio(2.0d0)
  call drq_mesh_size(npatches, norders, ixyzs, iptype, npts, srcvals, &
       ilevs, h, ier)
  if (ier /= 0) return
  call drq_onsurf_guru(npatches, norders, ixyzs, iptype, npts, &
       srccoefs, srcvals, icomp, ilevs, eps, m, eta*h, nqloc, nqsm, dpars, &
       sigma, pot, timeinfo, ier)
end subroutine drq_onsurf

subroutine drq_offsurf(npatches, norders, ixyzs, iptype, npts, &
     srccoefs, srcvals, icomp, ilevs, eps, ndtarg, ntarg, targs, dpars, &
     sigma, pot, ier)
!
!  This subroutine evaluates
!
!    pot = alpha*S[sigma] + beta*D[sigma]
!
!  at targets off the surface, choosing every parameter from the
!  accuracy eps as drq_onsurf does, and calls drq_offsurf_guru.
!  Targets on the surface itself must be evaluated by drq_onsurf.
!
!  Input arguments:
!    - npatches, norders, ixyzs, iptype, npts, srccoefs, srcvals,
!      icomp, ilevs, eps: as in drq_onsurf
!    - ndtarg: integer *8
!        leading dimension of targs, at least 3
!    - ntarg: integer *8
!        number of targets
!    - targs: real *8 (ndtarg,ntarg)
!        targs(1:3,i) is the location of target i
!    - dpars: real *8 (2)
!        dpars(1) = alpha and dpars(2) = beta
!    - sigma: real *8 (npts)
!        density at the surface nodes
!
!  Output arguments:
!    - pot: real *8 (ntarg)
!        alpha*S[sigma] + beta*D[sigma] at the targets
!    - ier: integer *8
!        error code, 0 on success; see drq_offsurf_guru
!
  implicit none
  integer(8), intent(in) :: npatches, npts, ndtarg, ntarg
  integer(8), intent(in) :: norders(npatches), ixyzs(npatches+1)
  integer(8), intent(in) :: iptype(npatches), icomp(npatches)
  integer(8), intent(in) :: ilevs(npatches)
  real(8), intent(in) :: srccoefs(9,npts), srcvals(12,npts)
  real(8), intent(in) :: eps, targs(ndtarg,ntarg), dpars(2), sigma(npts)
  real(8), intent(out) :: pot(ntarg)
  integer(8), intent(out) :: ier
  integer(8) :: m, ifdiff, nqloc, nqsm, nqdiff, norder, npols, ncomp
  real(8) :: eta, h, timeinfo(12)

  ier = 8
  if (npatches < 1) return
  call drq_params(norders(1)+1, eps, m, eta, ifdiff, nqloc, nqsm, &
       nqdiff)
  call drq_check(npatches, norders, ixyzs, iptype, npts, icomp, eps, m, &
       1.0d0, 2_8, norder, npols, ncomp, ier)
  if (ier /= 0) return
  call drq_options(ifdiff, 2_8, 0.0d0)
  call drq_diffker_rule(nqdiff)
  call drq_diffker_ratio(2.0d0)
  call drq_mesh_size(npatches, norders, ixyzs, iptype, npts, srcvals, &
       ilevs, h, ier)
  if (ier /= 0) return
  call drq_offsurf_guru(npatches, norders, ixyzs, iptype, npts, &
       srccoefs, srcvals, icomp, ilevs, eps, m, eta*h, nqloc, nqsm, &
       ndtarg, ntarg, targs, dpars, sigma, pot, timeinfo, ier)
end subroutine drq_offsurf

subroutine drq_options(ifdiff, iwin, cband)
!
!  This subroutine sets the options of drq_onsurf_guru, drq_offsurf_guru
!  and the sparse matrices of drq_near.f90.  They are kept until the
!  next call; without a call, ifdiff = 0, iwin = 2 and cband = 0.
!
!  Input arguments:
!    - ifdiff: integer *8
!        the difference kernel on quasi-uniform meshes
!          * ifdiff = 1: DMK runs at the cutoff delta_0 (the argument
!            delta of the drivers), the difference kernel between
!            delta_0 and delta_0/rho is integrated on the patches near
!            each target, and the local part acts at delta_0/rho
!            (rho = 2 unless drq_diffker_ratio sets it).  It needs
!            the rule of drq_diffker_rule (ier = 34 otherwise).
!          * ifdiff = 0 (default): no difference kernel; the local part
!            acts at delta_0
!        On an adaptive mesh, the local part at a target acts at half
!        the cutoff of the finest patch within half its cutoff of the
!        target with ifdiff = 1, and at the cutoff of the finest patch
!        within its cutoff of the target with ifdiff = 0.  Nonzero
!        values are taken as 1; drq_params returns ifdiff = 1.
!    - iwin: integer *8
!        window of the kernel split
!          * iwin = 2 (default): the prolate spheroidal window
!          * iwin = 1: the Gaussian window, for comparisons only; only
!            drq_onsurf_guru supports it, with one component, all levels
!            zero, and ifdiff = 0 (ier = 34 otherwise), and S^sm is then
!            summed directly instead of by DMK
!        Values other than 1 are taken as 2.
!    - cband: real *8
!        bandlimit c of the prolate window; cband <= 0 (the default 0)
!        selects c from eps
!
  implicit none
  integer(8), intent(in) :: ifdiff, iwin
  real(8), intent(in) :: cband
  call drq_set_opts(ifdiff, iwin, cband)
end subroutine drq_options

subroutine drq_params(p, eps, m, eta, ifdiff, nqloc, &
     nqsm, nqdiff)
!
!  This subroutine returns the suggested parameters of DRQ for patches
!  of node order p and the requested accuracy eps.  They are those of
!  the first row of the table below whose eps is at most the requested
!  eps, or of the last row if eps < 1e-12.  The rows are those of
!  the table of parameters of the article, validated on the stellarator and the tori
!  with the node order p of the row.
!
!       eps     p     m   nqsm  nqdiff  nqloc
!      1e-4     4     7     0      8     14
!      1e-6     6    11     8     14     22
!      1e-8     8    11    12     18     24
!      1e-9    10    13    14     22     33
!      1e-10   12    13    16     22     41
!      1e-12   14    13    18     24     42
!
!  Every row has eta = 0.8 and ifdiff = 1.  The cutoff of the patches of
!  level 0 is then delta_0 = eta*h, where h is the mean patch diameter:
!  the average over the patches of twice the largest distance from a
!  vertex to the centroid of the vertices, times 2**ilevs(j) for patch
!  j.  The local part acts at delta_0/2 = 0.4*h; the article writes
!  delta_0 = 2*eta*h with eta = 0.4.
!
!  The sources of DMK: in the first row, nqsm = 0 (the surface nodes)
!  if p >= 4, and nqsm = 4 if p < 4.  In the other rows, nqsm is that of
!  the row for every p.  The drivers use the surface nodes as the
!  sources of DMK whenever nqsm <= p, and the nodes of the rule of node
!  order nqsm otherwise.
!
!  The parameters are passed on as at the top of this file: m, eta*h,
!  nqloc and nqsm to drq_onsurf_guru or drq_offsurf_guru, ifdiff to
!  drq_options, and nqdiff to drq_diffker_rule.
!
!  Input arguments:
!    - p: integer *8
!        node order of the patches, norder+1 ((norder+1)*(norder+2)/2
!        nodes per patch)
!    - eps: real *8
!        requested accuracy
!
!  Output arguments:
!    - m: integer *8
!        regularization order (the argument iregord of the drivers)
!    - eta: real *8
!        ratio delta_0/h of the cutoff of the patches of level 0 to the
!        mean patch diameter
!    - ifdiff: integer *8
!        1: the difference kernel (an argument of drq_options)
!    - nqloc: integer *8
!        node order of the rule for the local part
!    - nqsm: integer *8
!        node order of the rule for the sources of DMK (0: the surface
!        nodes)
!    - nqdiff: integer *8
!        node order of the rule for the difference kernel (the argument
!        of drq_diffker_rule)
!
  implicit none
  integer(8), intent(in) :: p
  real(8), intent(in) :: eps
  integer(8), intent(out) :: m, ifdiff, nqloc, nqsm, nqdiff
  real(8), intent(out) :: eta
  integer(8), parameter :: nrow = 6
  real(8), parameter :: epsr(nrow) = [1.0d-4, 1.0d-6, 1.0d-8, 1.0d-9, &
       1.0d-10, 1.0d-12]
  integer(8), parameter :: pr(nrow) = [4, 6, 8, 10, 12, 14]
  integer(8), parameter :: mr(nrow) = [7, 11, 11, 13, 13, 13]
  integer(8), parameter :: qloc(nrow) = [14, 22, 24, 33, 41, 42]
  integer(8), parameter :: qsm(nrow) = [0, 8, 12, 14, 16, 18]
  integer(8), parameter :: qdiff(nrow) = [8, 14, 18, 22, 22, 24]
  integer(8) :: i, k

  k = nrow
  do i = 1, nrow
     if (epsr(i) <= eps*(1 + 1.0d-12)) then
        k = i
        exit
     endif
  enddo
  m = mr(k)
  eta = 0.8d0
  ifdiff = 1
  nqloc = qloc(k)
  nqsm = qsm(k)
  if (nqsm == 0 .and. p < pr(k)) nqsm = pr(k)
  nqdiff = qdiff(k)
end subroutine drq_params

subroutine drq_diffker_rule(nqdiff)
!
!  This subroutine sets the node order nqdiff of the rule for the
!  difference kernel, kept until the next call.  With ifdiff = 1
!  (drq_options), the difference kernel is integrated by this rule
!  on the patches near each target, and on an adaptive mesh so are the
!  difference kernels between the levels.  ifdiff = 1 needs nqdiff > 0
!  (ier = 34 otherwise); the default is 0.
!
!  Input arguments:
!    - nqdiff: integer *8
!        node order of the rule: a Vioreanu-Rokhlin rule with
!        nqdiff*(nqdiff+1)/2 nodes up to 21, Stroud's conical product
!        rule with nqdiff**2 nodes above it.  Values below norder+1 are
!        raised to norder+1, and negative values are taken as 0.
!
  implicit none
  integer(8), intent(in) :: nqdiff
  call drq_set_pdiff(nqdiff)
end subroutine drq_diffker_rule

subroutine drq_diffker_ratio(rho)
!
!  This subroutine sets the ratio rho of the two cutoffs of the
!  difference kernel, kept until the next call.  With ifdiff = 1
!  (drq_options), DMK runs at the cutoff delta_0, the difference
!  kernel acts between delta_0 and delta_0/rho, and the local part at
!  delta_0/rho; with ifdiff = 0, rho is not used.  The default is 2.
!  The drivers return ier = 34 if rho <= 1, or if rho is not 2 on an
!  adaptive mesh, and drq_nearquad returns it for the difference
!  kernels if rho > 2.
!
!  Input arguments:
!    - rho: real *8
!        ratio of the two cutoffs, rho > 1
!
  implicit none
  real(8), intent(in) :: rho
  call drq_set_ratio(rho)
end subroutine drq_diffker_ratio

subroutine drq_smax(eps, iregord, smax)
!
!  This subroutine returns the radius smax of the local part in units of
!  its cutoff for the window set by drq_options: smax = 1 for the
!  prolate window.  For the Gaussian window, smax is the smallest s on
!  the grid t = 0, 0.001, ..., 12 such that, at every t >= s of the
!  grid, the residuals of the kernels 1/r and n.(x-y)/r**3 and the
!  polynomial terms of order iregord of the Gaussian regularization,
!  relative to the kernels,
!
!    erfc(t) + t g(t),  t g(t) |P(t**2)|,  t**3 g(t) |2P(t**2) - 2P'(t**2)|,
!
!  are below eps, with g(t) = 2 exp(-t**2)/sqrt(pi) and P the Gaussian
!  regularization polynomial (l3d_gauss_poly).  The polynomial factor
!  puts smax beyond sqrt(log(1/eps)).
!
!  Input arguments:
!    - eps: real *8
!        accuracy
!    - iregord: integer *8
!        regularization order m (used for the Gaussian window)
!
!  Output arguments:
!    - smax: real *8
!        radius of the local part in units of its cutoff
!
  implicit none
  real(8), intent(in) :: eps
  integer(8), intent(in) :: iregord
  real(8), intent(out) :: smax
  real(8), parameter :: dt = 1.0d-3, tmax = 12
  integer(8) :: iwin, i, ier
  real(8) :: t, g, poly, dpoly, r, pi

  call drq_get_window(iwin)
  smax = 1
  if (iwin /= 1) return
  pi = 4*atan(1.0d0)
  smax = 0
  do i = 0, nint(tmax/dt, 8)
     t = i*dt
     call l3d_gauss_poly(iregord, t*t, poly, dpoly, ier)
     g = 2*exp(-t*t)/sqrt(pi)
     r = max(erfc(t) + t*g, t*g*abs(poly), t**3*g*abs(2*poly - 2*dpoly))
     if (r > eps) smax = t + dt
  enddo
end subroutine drq_smax

subroutine drq_onsurf_guru(npatches, norders, ixyzs, iptype, npts, &
     srccoefs, srcvals, icomp, ilevs, eps, iregord, delta, nqloc, &
     nqsm, dpars, sigma, pot, timeinfo, ier)
!
!  This subroutine evaluates
!
!    pot = alpha*S[sigma] + beta*D[sigma]
!
!  at the surface nodes, with D the principal value (see the top of this
!  file), as the sum of S^sm by DMK, the difference kernel S^diff, and
!  the local part S^loc.  The settings of drq_options,
!  drq_diffker_rule and drq_diffker_ratio apply;
!  drq_params returns suggested values of iregord, delta, nqloc,
!  nqsm and the settings.
!
!  The surface may have several components (icomp) or patches of
!  several levels (ilevs), but not both.  On an adaptive mesh, the
!  difference kernels bring the residual kernels of the patches near a
!  target to the cutoff of its local part, on the patches or on their
!  descendants.  If the mesh is 2:1 balanced (patches that touch differ
!  by at most one level), the number of divisions of a patch is bounded
!  independently of the number of levels.
!
!  Input arguments:
!    - npatches: integer *8
!        number of patches, at least 1
!    - norders: integer *8 (npatches)
!        order of discretization of each patch; all orders are equal,
!        norder <= 20
!    - ixyzs: integer *8 (npatches+1)
!        ixyzs(j) is the location in srccoefs, srcvals and sigma of the
!        first node of patch j; ixyzs(1) = 1 and ixyzs(npatches+1) =
!        npts+1
!    - iptype: integer *8 (npatches)
!        type of each patch, must be 1 (triangular patch discretized
!        with Vioreanu-Rokhlin nodes)
!    - npts: integer *8
!        number of surface nodes, npatches*(norder+1)*(norder+2)/2
!    - srccoefs: real *8 (9,npts)
!        Koornwinder expansion coefficients of xyz, dxyz/du and dxyz/dv
!        on each patch
!    - srcvals: real *8 (12,npts)
!        xyz, dxyz/du, dxyz/dv and the normal at the surface nodes
!          * srcvals(1:3,i) - xyz
!          * srcvals(4:6,i) - dxyz/du
!          * srcvals(7:9,i) - dxyz/dv
!          * srcvals(10:12,i) - unit outward normal
!    - icomp: integer *8 (npatches)
!        connected component of each patch, 1,...,ncomp (all ones for
!        one closed surface)
!    - ilevs: integer *8 (npatches)
!        level of each patch, at least 0: 0 for the largest patches and
!        one more each time the patch size is halved.  Patch j has the
!        cutoff delta/2**ilevs(j).  All zeros on a quasi-uniform mesh;
!        nonzero levels need one component.
!    - eps: real *8
!        requested accuracy of DMK and of the one-dimensional tables,
!        at least 1e-14; it also selects the prolate bandlimit unless
!        drq_options sets one
!    - iregord: integer *8
!        regularization order m, odd, 3 <= m <= 13 (m <= 11 with the
!        Gaussian window)
!    - delta: real *8
!        the cutoff delta_0 of the patches of level 0, in the units of
!        srcvals; on a quasi-uniform mesh, the finest scale of DMK.  The
!        local part acts at delta/2 (delta/rho) with the difference
!        kernel (ifdiff = 1) and at delta without it.  drq_params
!        suggests delta = 0.8*h, with h the mean patch diameter.
!    - nqloc: integer *8
!        node order of the rule for the local part: a Vioreanu-Rokhlin
!        rule with nqloc*(nqloc+1)/2 nodes up to 21, Stroud's conical
!        product rule with nqloc**2 nodes above it.  0 selects
!        min(21,norder+7), and values below norder+1 are raised to
!        norder+1.
!    - nqsm: integer *8
!        node order of the rule for the sources of DMK; 0, or any value
!        up to norder+1, selects the surface nodes.  On an adaptive mesh
!        with ifdiff = 0, it is also the rule for the difference kernels.
!    - dpars: real *8 (2)
!        kernel parameters
!          * dpars(1) = alpha, strength of the single layer potential
!          * dpars(2) = beta, strength of the double layer potential
!        If both are zero, pot and timeinfo are zero on return.
!    - sigma: real *8 (npts)
!        density at the surface nodes
!
!  Output arguments:
!    - pot: real *8 (npts)
!        alpha*S[sigma] + beta*D[sigma] at the surface nodes
!    - timeinfo: real *8 (12)
!        wall-clock times in seconds, and a count in timeinfo(5)
!          * timeinfo(1): total
!          * timeinfo(2): mollified part, 6 + 7 + 12
!          * timeinfo(3): local part, 8 + 9 + 10 + 11
!          * timeinfo(4): closest points (several components only)
!          * timeinfo(5): number of targets that receive a local part,
!            npts
!          * timeinfo(6): quadrature weights, density coefficients, and
!            interpolation to the sources of DMK
!          * timeinfo(7): DMK (the direct sum with the Gaussian window)
!          * timeinfo(8): tables of the kernels
!          * timeinfo(9): search for the patches near each target
!          * timeinfo(10): coefficients of the off-surface local part
!            (several components only)
!          * timeinfo(11): quadrature of the local part; on an adaptive
!            mesh, all of 3 but 8 and 9
!          * timeinfo(12): difference kernel
!    - ier: integer *8
!        error code
!          * ier = 0, success
!          * ier = 4, invalid iregord
!          * ier = 8, npatches < 1, delta <= 0 or eps <= 0
!          * ier = 16, ixyzs does not match npts
!          * ier = 18, a negative level, or eps < 1e-14 (from DMK)
!          * ier = 20, patches of different orders or of a type other
!            than 1
!          * ier = 24, a patch with a wrong number of nodes
!          * ier = 26, icomp(j) < 1
!          * ier = 34, unsupported combination of options: nonzero
!            levels with several components; ifdiff = 1 without the
!            rule of drq_diffker_rule, or with rho <= 1; rho other
!            than 2 on an adaptive mesh; the Gaussian window with
!            nonzero levels, several components, or ifdiff = 1
!          * ier = 40, no closest point found (several components)
!          * other values are passed on from the called routines
!
  implicit none
  integer(8), intent(in) :: npatches, npts, iregord, nqloc, nqsm
  integer(8), intent(in) :: norders(npatches), ixyzs(npatches+1)
  integer(8), intent(in) :: iptype(npatches), icomp(npatches)
  integer(8), intent(in) :: ilevs(npatches)
  real(8), intent(in) :: srccoefs(9,npts), srcvals(12,npts)
  real(8), intent(in) :: eps, delta, dpars(2), sigma(npts)
  real(8), intent(out) :: pot(npts), timeinfo(12)
  integer(8), intent(out) :: ier

  integer(8) :: ifdiff, iwin, norder, npols, ncomp, iker, iadapt, idtab
  integer(8) :: i, j, nordr, nintr, nordd, nintd, nnz
  real(8) :: alpha, beta, smax, pi, t0, t1, tt0, tclose, tdmk, tstep(4)
  real(8) :: rho
  real(8) :: dum(11), dumtab(6)
  real(8), allocatable :: wts(:), sigcoef(:), cs(:), cd(:), ss(:), sd(:)
  real(8), allocatable :: targs(:,:), potsm(:), locs(:), locd(:)
  real(8), allocatable :: cms(:,:), rads(:), radnear(:)
  real(8), allocatable :: tabr(:,:,:), dtab(:,:,:)
  integer(8), allocatable :: itargid(:)
  real(8), external :: drq_wtime

  ier = 0
  timeinfo(1:12) = 0
  pot(1:npts) = 0
  tt0 = drq_wtime()
  alpha = dpars(1)
  beta = dpars(2)
  if (alpha == 0 .and. beta == 0) return
  iker = 3
  if (beta == 0) iker = 1
  if (alpha == 0) iker = 2

  call drq_get_ifdiff(ifdiff)
  call drq_get_window(iwin)
  call drq_check(npatches, norders, ixyzs, iptype, npts, icomp, &
       eps, iregord, delta, iwin, norder, npols, ncomp, ier)
  if (ier /= 0) return
  iadapt = 0
  do j = 1, npatches
     if (ilevs(j) < 0) ier = 18
     if (ilevs(j) > 0) iadapt = 1
  enddo
  if (iadapt == 1 .and. ncomp > 1) ier = 34
  if (iwin == 1 .and. (iadapt == 1 .or. ncomp > 1 .or. ifdiff == 1)) ier = 34
  call drq_check_ratio(ifdiff, iadapt, rho, ier)
  if (ier /= 0) return
!  idtab = 1 if the tables of the difference kernel are needed: with the
!  difference kernel (ifdiff = 1) or on an adaptive mesh
  idtab = 0
  if (ifdiff == 1 .or. iadapt == 1) idtab = 1
  call drq_set_ploc(nqloc)
  call drq_set_psm(nqsm)
  call drq_smax(eps, iregord, smax)

  allocate(wts(npts), sigcoef(npts), cs(npts), cd(npts), ss(npts), sd(npts))
  allocate(targs(3,npts), itargid(npts), potsm(npts), locs(npts), locd(npts))
  do i = 1, npts
     targs(1:3,i) = srcvals(1:3,i)
     itargid(i) = i
     potsm(i) = 0
     locs(i) = 0
     locd(i) = 0
  enddo

!  S^sm: density coefficients, interpolation and DMK
  t0 = drq_wtime()
  call drq_qwts(npatches, norder, npols, npts, srcvals, wts)
  call drq_vals_to_coefs(norder, npatches, npts, ixyzs, sigma, &
       sigcoef, ier)
  if (ier /= 0) return
  do i = 1, npts
     cs(i) = alpha*sigcoef(i)
     cd(i) = beta*sigcoef(i)
     ss(i) = alpha*sigma(i)
     sd(i) = beta*sigma(i)
  enddo
  call drq_sm(npatches, norder, npols, npts, ixyzs, srccoefs, &
       srcvals, wts, sigma, sigcoef, ilevs, iadapt, iwin, eps, delta, &
       nqsm, alpha, beta, iker, npts, targs, potsm, tdmk, ier)
  timeinfo(2) = drq_wtime() - t0
  timeinfo(7) = tdmk
  timeinfo(6) = timeinfo(2) - tdmk
  if (ier /= 0) return

!  search, tables, difference kernel and local part; tstep accumulates
!  the times of the tables, the search, the coefficients and the
!  difference kernel
  t0 = drq_wtime()
  tstep = 0
  allocate(cms(3,npatches), rads(npatches), radnear(npatches))
  call drq_patch_balls(npatches, norders, ixyzs, iptype, npts, &
       srcvals, srccoefs, cms, rads, ier)
  if (ier /= 0) return
  t1 = drq_wtime()
  tstep(2) = t1 - t0
  if (iwin == 2) call l3d_prol_seteps(eps)
  call l3d_reg_tabpars(eps, iregord, smax, nordr, nintr)
  allocate(tabr(nordr,nintr,2))
  tabr = 0
  if (iwin == 1) then
     if (iker /= 2) call l3d_gauss_slptab(iregord, &
          smax, nordr, nintr, tabr(1,1,1))
     if (iker /= 1) call l3d_gauss_dlptab(iregord, &
          smax, nordr, nintr, tabr(1,1,2))
  else
     if (iker /= 2) call l3d_reg_slptab(iregord, smax, &
          nordr, nintr, tabr(1,1,1))
     if (iker /= 1) call l3d_reg_dlptab(iregord, smax, &
          nordr, nintr, tabr(1,1,2))
  endif
  nordd = 1
  nintd = 1
  call l3d_diffker_setrho(rho)
  if (idtab == 1) call l3d_diffker_tabpars(eps, smax, nordd, nintd)
  allocate(dtab(nordd,nintd,2))
  dtab = 0
  if (idtab == 1) then
     call l3d_diffker_slptab(smax, nordd, nintd, dtab(1,1,1))
     call l3d_diffker_dlptab(smax, nordd, nintd, dtab(1,1,2))
  endif
  tstep(1) = drq_wtime() - t1

  tclose = 0
  dum = 0
  if (iadapt == 1) then
     do j = 1, npatches
        radnear(j) = rads(j) + smax*delta/2.0d0**ilevs(j)
     enddo
     call l3d_adap_eval(delta, ilevs, 0_8, norder, &
          npatches, npts, ixyzs, srccoefs, cs, cd, npts, targs, itargid, &
          dumtab, 0_8, iregord, cms, radnear, dtab, nordd, nintd, tabr, &
          nordr, nintr, dumtab, 1_8, 1_8, 1_8, dumtab, dumtab, 1_8, 1_8, &
          smax, iker, locs, locd, dum, nnz, ier)
  else if (ncomp == 1) then
     call drq_onsurf_loc(delta, ifdiff, norder, npatches, npts, &
          ixyzs, srccoefs, cs, cd, npts, targs, itargid, cms, rads, tabr, &
          nordr, nintr, dtab, nordd, nintd, smax, iker, locs, locd, tstep, ier)
  else
     call drq_onsurf_comps(npatches, norders, ixyzs, npts, &
          srccoefs, srcvals, wts, icomp, ncomp, eps, iregord, delta, &
          ifdiff, cs, cd, ss, sd, cms, rads, tabr, nordr, nintr, dtab, nordd, &
          nintd, iker, locs, locd, tclose, tstep, ier)
  endif
  if (ier /= 0) return
  if (iadapt == 1) tstep(4) = dum(11)
  timeinfo(4) = tclose
  timeinfo(12) = tstep(4)
  timeinfo(2) = timeinfo(2) + tstep(4)
  timeinfo(3) = drq_wtime() - t0 - tclose - tstep(4)
  timeinfo(8:10) = tstep(1:3)
  timeinfo(11) = timeinfo(3) - sum(tstep(1:3))

  pi = 4*atan(1.0d0)
  do i = 1, npts
     pot(i) = (potsm(i) + locs(i) + locd(i))/(4*pi)
  enddo
  timeinfo(5) = npts
  timeinfo(1) = drq_wtime() - tt0
end subroutine drq_onsurf_guru

subroutine drq_offsurf_guru(npatches, norders, ixyzs, iptype, npts, &
     srccoefs, srcvals, icomp, ilevs, eps, iregord, delta, nqloc, &
     nqsm, ndtarg, ntarg, targs, dpars, sigma, pot, timeinfo, ier)
!
!  This subroutine evaluates
!
!    pot = alpha*S[sigma] + beta*D[sigma]
!
!  at targets off the surface (see the top of this file), as the sum of
!  S^sm by DMK, the difference kernel S^diff, and the local part S^loc.
!  The local regularized kernel at a target depends on its signed
!  distance from the surface: for every component, the closest point on
!  the discretized surface is computed for the targets within the cutoff
!  of the local part, and the side of the surface follows from the
!  outward normal at the closest point.  Targets on the surface itself
!  should be evaluated with drq_onsurf_guru.  The settings of
!  drq_options, drq_diffker_rule and drq_diffker_ratio
!  apply, and the window must be the prolate one.  The surface may have
!  several components or patches of several levels, but not both.
!
!  Input arguments:
!    - npatches: integer *8
!        number of patches, at least 1
!    - norders: integer *8 (npatches)
!        order of discretization of each patch; all orders are equal,
!        norder <= 20
!    - ixyzs: integer *8 (npatches+1)
!        ixyzs(j) is the location in srccoefs, srcvals and sigma of the
!        first node of patch j; ixyzs(1) = 1 and ixyzs(npatches+1) =
!        npts+1
!    - iptype: integer *8 (npatches)
!        type of each patch, must be 1 (triangular patch discretized
!        with Vioreanu-Rokhlin nodes)
!    - npts: integer *8
!        number of surface nodes, npatches*(norder+1)*(norder+2)/2
!    - srccoefs: real *8 (9,npts)
!        Koornwinder expansion coefficients of xyz, dxyz/du and dxyz/dv
!        on each patch
!    - srcvals: real *8 (12,npts)
!        xyz, dxyz/du, dxyz/dv and the normal at the surface nodes
!          * srcvals(1:3,i) - xyz
!          * srcvals(4:6,i) - dxyz/du
!          * srcvals(7:9,i) - dxyz/dv
!          * srcvals(10:12,i) - unit outward normal
!    - icomp: integer *8 (npatches)
!        connected component of each patch, 1,...,ncomp (all ones for
!        one closed surface)
!    - ilevs: integer *8 (npatches)
!        level of each patch, at least 0, as in drq_onsurf_guru; patch j
!        has the cutoff delta/2**ilevs(j).  Nonzero levels need one
!        component.
!    - eps: real *8
!        requested accuracy of DMK and of the one-dimensional tables,
!        at least 1e-14; it also selects the prolate bandlimit unless
!        drq_options sets one
!    - iregord: integer *8
!        regularization order m, odd, 3 <= m <= 13
!    - delta: real *8
!        the cutoff delta_0 of the patches of level 0, in the units of
!        srcvals; on a quasi-uniform mesh, the finest scale of DMK.  The
!        local part acts at delta/2 (delta/rho) with the difference
!        kernel (ifdiff = 1) and at delta without it.  drq_params
!        suggests delta = 0.8*h, with h the mean patch diameter.
!    - nqloc: integer *8
!        node order of the rule for the local part: a Vioreanu-Rokhlin
!        rule with nqloc*(nqloc+1)/2 nodes up to 21, Stroud's conical
!        product rule with nqloc**2 nodes above it.  0 selects
!        min(21,norder+7), and values below norder+1 are raised to
!        norder+1.
!    - nqsm: integer *8
!        node order of the rule for the sources of DMK; 0, or any value
!        up to norder+1, selects the surface nodes.  On an adaptive mesh
!        with ifdiff = 0, it is also the rule for the difference kernels.
!    - ndtarg: integer *8
!        leading dimension of targs, at least 3
!    - ntarg: integer *8
!        number of targets
!    - targs: real *8 (ndtarg,ntarg)
!        targets; targs(1:3,i) are the coordinates of target i
!    - dpars: real *8 (2)
!        kernel parameters
!          * dpars(1) = alpha, strength of the single layer potential
!          * dpars(2) = beta, strength of the double layer potential
!        If both are zero, pot and timeinfo are zero on return.
!    - sigma: real *8 (npts)
!        density at the surface nodes
!
!  Output arguments:
!    - pot: real *8 (ntarg)
!        alpha*S[sigma] + beta*D[sigma] at the targets
!    - timeinfo: real *8 (12)
!        wall-clock times in seconds, and a count in timeinfo(5)
!          * timeinfo(1): total
!          * timeinfo(2): mollified part, 6 + 7 + 12
!          * timeinfo(3): local part, 8 + 9 + 10 + 11
!          * timeinfo(4): closest points, with the search for the
!            targets near each component
!          * timeinfo(5): number of targets that receive a local part,
!            that is, within the cutoff of the local part of the surface
!          * timeinfo(6): quadrature weights, density coefficients, and
!            interpolation to the sources of DMK
!          * timeinfo(7): DMK
!          * timeinfo(8): tables of the kernels
!          * timeinfo(9): search for the patches near each target
!          * timeinfo(10): coefficients of the local regularized
!            kernels, which depend on the height of the target
!          * timeinfo(11): quadrature of the local part; on an adaptive
!            mesh, all of 3 but 8 and 9
!          * timeinfo(12): difference kernel
!    - ier: integer *8
!        error code
!          * ier = 0, success
!          * ier = 4, invalid iregord
!          * ier = 8, ndtarg < 3, npatches < 1, delta <= 0 or eps <= 0
!          * ier = 16, ixyzs does not match npts
!          * ier = 18, a negative level, or eps < 1e-14 (from DMK)
!          * ier = 20, patches of different orders or of a type other
!            than 1
!          * ier = 24, a patch with a wrong number of nodes
!          * ier = 26, icomp(j) < 1
!          * ier = 34, unsupported combination of options: the Gaussian
!            window; nonzero levels with several components; ifdiff = 1
!            without the rule of drq_diffker_rule, or with
!            rho <= 1; rho other than 2 on an adaptive mesh
!          * ier = 40, no closest point found for a target
!          * other values are passed on from the called routines
!
  implicit none
  integer(8), intent(in) :: npatches, npts, iregord, nqloc, nqsm
  integer(8), intent(in) :: ndtarg, ntarg
  integer(8), intent(in) :: norders(npatches), ixyzs(npatches+1)
  integer(8), intent(in) :: iptype(npatches), icomp(npatches)
  integer(8), intent(in) :: ilevs(npatches)
  real(8), intent(in) :: srccoefs(9,npts), srcvals(12,npts)
  real(8), intent(in) :: eps, delta, dpars(2), sigma(npts)
  real(8), intent(in) :: targs(ndtarg,ntarg)
  real(8), intent(out) :: pot(ntarg), timeinfo(12)
  integer(8), intent(out) :: ier

  integer(8) :: ifdiff, iwin, norder, npols, ncomp, iker, i, j, nordd, nintd
  integer(8) :: inone(1), ncorr, iadapt
  real(8) :: rho
  real(8) :: alpha, beta, pi, t0, t1, tt0, tclose, tdmk, tstep(4)
  real(8), allocatable :: wts(:), sigcoef(:), cs(:), cd(:), ss(:), sd(:)
  real(8), allocatable :: xyz(:,:), potsm(:), locs(:), locd(:)
  real(8), allocatable :: cms(:,:), rads(:), dtab(:,:,:)
  real(8), external :: drq_wtime

  ier = 0
  timeinfo(1:12) = 0
  pot(1:ntarg) = 0
  tt0 = drq_wtime()
  alpha = dpars(1)
  beta = dpars(2)
  if (alpha == 0 .and. beta == 0) return
  iker = 3
  if (beta == 0) iker = 1
  if (alpha == 0) iker = 2

  call drq_get_ifdiff(ifdiff)
  call drq_get_window(iwin)
  if (ndtarg < 3) then
     ier = 8
     return
  endif
  call drq_check(npatches, norders, ixyzs, iptype, npts, icomp, &
       eps, iregord, delta, iwin, norder, npols, ncomp, ier)
  if (ier /= 0) return
  if (iwin == 1) then
     ier = 34
     return
  endif
  iadapt = 0
  do j = 1, npatches
     if (ilevs(j) < 0) ier = 18
     if (ilevs(j) > 0) iadapt = 1
  enddo
  if (iadapt == 1 .and. ncomp > 1) ier = 34
  call drq_check_ratio(ifdiff, iadapt, rho, ier)
  if (ier /= 0) return
  call drq_set_ploc(nqloc)
  call drq_set_psm(nqsm)

  allocate(wts(npts), sigcoef(npts), cs(npts), cd(npts), ss(npts), sd(npts))
  allocate(xyz(3,ntarg), potsm(ntarg), locs(ntarg), locd(ntarg))
  do i = 1, ntarg
     xyz(1:3,i) = targs(1:3,i)
     potsm(i) = 0
     locs(i) = 0
     locd(i) = 0
  enddo

!  S^sm: density coefficients, interpolation and DMK
  t0 = drq_wtime()
  call drq_qwts(npatches, norder, npols, npts, srcvals, wts)
  call drq_vals_to_coefs(norder, npatches, npts, ixyzs, sigma, &
       sigcoef, ier)
  if (ier /= 0) return
  do i = 1, npts
     cs(i) = alpha*sigcoef(i)
     cd(i) = beta*sigcoef(i)
     ss(i) = alpha*sigma(i)
     sd(i) = beta*sigma(i)
  enddo
  call drq_sm(npatches, norder, npols, npts, ixyzs, srccoefs, &
       srcvals, wts, sigma, sigcoef, ilevs, iadapt, iwin, eps, delta, &
       nqsm, alpha, beta, iker, ntarg, xyz, potsm, tdmk, ier)
  timeinfo(2) = drq_wtime() - t0
  timeinfo(7) = tdmk
  timeinfo(6) = timeinfo(2) - tdmk
  if (ier /= 0) return

!  search, tables, closest points, difference kernel and local part;
!  tstep accumulates the times of the tables, the search, the
!  coefficients and the difference kernel
  t0 = drq_wtime()
  tstep = 0
  allocate(cms(3,npatches), rads(npatches))
  call drq_patch_balls(npatches, norders, ixyzs, iptype, npts, &
       srcvals, srccoefs, cms, rads, ier)
  if (ier /= 0) return
  t1 = drq_wtime()
  tstep(2) = t1 - t0
  call l3d_prol_seteps(eps)
  tstep(1) = drq_wtime() - t1
  tclose = 0
  if (iadapt == 1) then
     call drq_offsurf_adap(npatches, norders, ixyzs, iptype, &
          npts, srccoefs, srcvals, ilevs, eps, iregord, delta, cs, cd, cms, &
          rads, iker, ntarg, xyz, locs, locd, tclose, tstep(4), ncorr, ier)
  else
     t1 = drq_wtime()
     nordd = 1
     nintd = 1
     call l3d_diffker_setrho(rho)
     if (ifdiff == 1) call l3d_diffker_tabpars(eps, 1.0d0, nordd, nintd)
     allocate(dtab(nordd,nintd,2))
     dtab = 0
     if (ifdiff == 1) then
        call l3d_diffker_slptab(1.0d0, nordd, nintd, &
             dtab(1,1,1))
        call l3d_diffker_dlptab(1.0d0, nordd, nintd, &
             dtab(1,1,2))
     endif
     tstep(1) = tstep(1) + drq_wtime() - t1
     inone(1) = 0
     call drq_offsurf_loc(npatches, norders, ixyzs, npts, &
          srccoefs, srcvals, wts, icomp, ncomp, eps, iregord, delta, ifdiff, &
          cs, cd, ss, sd, cms, rads, dtab, nordd, nintd, iker, ntarg, xyz, &
          0_8, inone, locs, locd, tclose, tstep, ncorr, ier)
  endif
  if (ier /= 0) return
  timeinfo(4) = tclose
  timeinfo(12) = tstep(4)
  timeinfo(2) = timeinfo(2) + tstep(4)
  timeinfo(3) = drq_wtime() - t0 - tclose - tstep(4)
  timeinfo(5) = ncorr
  timeinfo(8:10) = tstep(1:3)
  timeinfo(11) = timeinfo(3) - sum(tstep(1:3))

  pi = 4*atan(1.0d0)
  do i = 1, ntarg
     pot(i) = (potsm(i) + locs(i) + locd(i))/(4*pi)
  enddo
  timeinfo(1) = drq_wtime() - tt0
end subroutine drq_offsurf_guru

subroutine drq_check(npatches, norders, ixyzs, iptype, npts, icomp, &
     eps, iregord, delta, iwin, norder, npols, ncomp, ier)
!
!  This subroutine checks the input shared by the drivers and returns
!  the order of the patches, their number of nodes, and the number of
!  components.
!
!  Input arguments:
!    - npatches, norders, ixyzs, iptype, npts, icomp, eps, iregord,
!      delta:
!        as in drq_onsurf_guru
!    - iwin: integer *8
!        window, as in drq_options
!
!  Output arguments:
!    - norder: integer *8
!        order of the patches
!    - npols: integer *8
!        number of nodes of a patch, (norder+1)*(norder+2)/2
!    - ncomp: integer *8
!        number of components, the largest icomp(j)
!    - ier: integer *8
!        error code: 0, 4, 8, 16, 20, 24 or 26, as in drq_onsurf_guru
!
  implicit none
  integer(8), intent(in) :: npatches, npts, iregord, iwin
  integer(8), intent(in) :: norders(npatches), ixyzs(npatches+1)
  integer(8), intent(in) :: iptype(npatches), icomp(npatches)
  real(8), intent(in) :: eps, delta
  integer(8), intent(out) :: norder, npols, ncomp, ier
  integer(8) :: j

  ier = 0
  norder = 0
  npols = 0
  ncomp = 0
  if (iregord < 3 .or. iregord > 13 .or. mod(iregord,2_8) /= 1 .or. &
       (iwin == 1 .and. iregord == 13)) then
     ier = 4
     return
  endif
  if (npatches < 1 .or. delta <= 0 .or. eps <= 0) then
     ier = 8
     return
  endif
  if (ixyzs(1) /= 1 .or. ixyzs(npatches+1)-1 /= npts) then
     ier = 16
     return
  endif
  norder = norders(1)
  npols = (norder+1)*(norder+2)/2
  do j = 1, npatches
     if (norders(j) /= norder .or. iptype(j) /= 1) then
        ier = 20
        return
     endif
     if (ixyzs(j+1)-ixyzs(j) /= npols) then
        ier = 24
        return
     endif
     if (icomp(j) < 1) then
        ier = 26
        return
     endif
     ncomp = max(ncomp, icomp(j))
  enddo
end subroutine drq_check

subroutine drq_check_ratio(ifdiff, iadapt, rho, ier)
!
!  This subroutine returns the ratio rho of the two cutoffs of the
!  difference kernel (2 if ifdiff = 0).  If ifdiff = 1, it sets
!  ier = 34 if no rule for the difference kernel is set, if rho <= 1,
!  or if rho /= 2 on an adaptive mesh.
!
!  Input arguments:
!    - ifdiff: integer *8
!        1 for the difference kernel, as in drq_options
!    - iadapt: integer *8
!        1 on an adaptive mesh (nonzero levels), 0 otherwise
!
!  Output arguments:
!    - rho: real *8
!        ratio of the two cutoffs
!
!  Input/output arguments:
!    - ier: integer *8
!        error code, set to 34 as above and unchanged otherwise
!
  implicit none
  integer(8), intent(in) :: ifdiff, iadapt
  real(8), intent(out) :: rho
  integer(8), intent(inout) :: ier
  integer(8) :: pdif
  rho = 2
  if (ifdiff /= 1) return
  call drq_get_ratio(rho)
  call drq_get_pdiff(pdif)
  if (pdif <= 0 .or. rho <= 1) ier = 34
  if (rho /= 2 .and. iadapt == 1) ier = 34
end subroutine drq_check_ratio

subroutine drq_qwts(npatches, norder, npols, npts, srcvals, wts)
!
!  This subroutine returns the quadrature weights of the surface nodes:
!  the Vioreanu-Rokhlin weights times the surface Jacobian
!  |dx/du x dx/dv|.
!
!  Input arguments:
!    - npatches: integer *8
!        number of patches
!    - norder: integer *8
!        order of the patches
!    - npols: integer *8
!        number of nodes of a patch, (norder+1)*(norder+2)/2
!    - npts: integer *8
!        number of surface nodes
!    - srcvals: real *8 (12,npts)
!        the surface nodes, as in drq_onsurf_guru
!
!  Output arguments:
!    - wts: real *8 (npts)
!        quadrature weights
!
  implicit none
  integer(8), intent(in) :: npatches, norder, npols, npts
  real(8), intent(in) :: srcvals(12,npts)
  real(8), intent(out) :: wts(npts)
  real(8), allocatable :: wvr(:)
  real(8) :: a(3)
  integer(8) :: i, j, l

  allocate(wvr(npols))
  call drq_vr_wts(norder, npols, wvr)
  do j = 1, npatches
     do l = 1, npols
        i = (j-1)*npols + l
        a(1) = srcvals(5,i)*srcvals(9,i) - srcvals(6,i)*srcvals(8,i)
        a(2) = srcvals(6,i)*srcvals(7,i) - srcvals(4,i)*srcvals(9,i)
        a(3) = srcvals(4,i)*srcvals(8,i) - srcvals(5,i)*srcvals(7,i)
        wts(i) = wvr(l)*sqrt(a(1)**2 + a(2)**2 + a(3)**2)
     enddo
  enddo
end subroutine drq_qwts

subroutine drq_patch_balls(npatches, norders, ixyzs, iptype, npts, &
     srcvals, srccoefs, cms, rads, ier)
!
!  This subroutine returns balls that contain the patches.  The center
!  of a patch is the centroid of its vertices, and its radius is the
!  largest distance from the center to the vertices and to the nodes of
!  a finer rule on the patch, enlarged by 1% (drq_bound_rads).
!
!  Input arguments:
!    - npatches, norders, ixyzs, iptype, npts, srcvals, srccoefs:
!        the surface, as in drq_onsurf_guru
!
!  Output arguments:
!    - cms: real *8 (3,npatches)
!        centers of the balls
!    - rads: real *8 (npatches)
!        radii of the balls
!    - ier: integer *8
!        error code: 0 on success, otherwise that of drq_patch_corners,
!        drq_centroid_rads or drq_bound_rads
!
  implicit none
  integer(8), intent(in) :: npatches, npts
  integer(8), intent(in) :: norders(npatches), ixyzs(npatches+1)
  integer(8), intent(in) :: iptype(npatches)
  real(8), intent(in) :: srcvals(12,npts), srccoefs(9,npts)
  real(8), intent(out) :: cms(3,npatches), rads(npatches)
  integer(8), intent(out) :: ier
  real(8), allocatable :: cxyz(:,:,:)

  allocate(cxyz(3,3,npatches))
  call drq_patch_corners(npatches, norders, ixyzs, iptype, &
       npts, srcvals, cxyz, ier)
  if (ier /= 0) return
  call drq_centroid_rads(npatches, cxyz, cms, rads, ier)
  if (ier /= 0) return
  call drq_bound_rads(npatches, norders, ixyzs, iptype, &
       npts, srccoefs, cms, rads, ier)
end subroutine drq_patch_balls

subroutine drq_sm(npatches, norder, npols, npts, ixyzs, srccoefs, &
     srcvals, wts, sigma, sigcoef, ilevs, iadapt, iwin, eps, delta, &
     nqsm, alpha, beta, iker, ntarg, targs, pot, tdmk, ier)
!
!  This subroutine adds 4 pi (alpha*S^sm[sigma] + beta*D^sm[sigma]),
!  that is, S^sm and D^sm with the kernel 1/r, to pot at the targets.
!  The sources are the surface nodes if nqsm <= norder+1, and otherwise
!  the nodes of the rule of node order nqsm on every patch, with the
!  geometry and the density interpolated to them.  On an adaptive mesh
!  (iadapt = 1), the sources on patch j have the cutoff
!  delta/2**ilevs(j).  DMK evaluates the sum; with the Gaussian window
!  (iwin = 1), it is summed directly.
!
!  Input arguments:
!    - npatches: integer *8
!        number of patches
!    - norder: integer *8
!        order of the patches
!    - npols: integer *8
!        number of nodes of a patch, (norder+1)*(norder+2)/2
!    - npts, ixyzs, srccoefs, srcvals:
!        the surface, as in drq_onsurf_guru
!    - wts: real *8 (npts)
!        quadrature weights of the surface nodes (drq_qwts)
!    - sigma: real *8 (npts)
!        density at the surface nodes
!    - sigcoef: real *8 (npts)
!        Koornwinder coefficients of the density on each patch
!    - ilevs: integer *8 (*)
!        levels of the patches, used if iadapt = 1
!    - iadapt: integer *8
!        1 on an adaptive mesh, 0 otherwise
!    - iwin: integer *8
!        window, as in drq_options
!    - eps, delta, nqsm:
!        as in drq_onsurf_guru
!    - alpha, beta: real *8
!        strengths of the single and double layer potentials
!    - iker: integer *8
!        1 for S only, 2 for D only, 3 for both
!    - ntarg: integer *8
!        number of targets
!    - targs: real *8 (3,ntarg)
!        targets
!
!  Input/output arguments:
!    - pot: real *8 (ntarg)
!        values at the targets, incremented
!
!  Output arguments:
!    - tdmk: real *8
!        wall-clock time of DMK, or of the direct sum
!    - ier: integer *8
!        error code: 0 on success, otherwise that of the rule, the
!        interpolation, or DMK
!
  implicit none
  integer(8), intent(in) :: npatches, norder, npols, npts, iadapt, iwin
  integer(8), intent(in) :: nqsm, iker, ntarg
  integer(8), intent(in) :: ixyzs(npatches+1), ilevs(*)
  real(8), intent(in) :: srccoefs(9,npts), srcvals(12,npts), wts(npts)
  real(8), intent(in) :: sigma(npts), sigcoef(npts), eps, delta
  real(8), intent(in) :: alpha, beta, targs(3,ntarg)
  real(8), intent(inout) :: pot(ntarg)
  real(8), intent(out) :: tdmk
  integer(8), intent(out) :: ier
  integer(8) :: nqs, nsm, i, j
  integer(8), allocatable :: itargid(:), ksrc(:)
  real(8), allocatable :: smvals(:,:), smwts(:), smden(:)
  real(8), allocatable :: slden(:), dlden(:)
  real(8) :: dum(10), t0
  real(8), external :: drq_wtime

  ier = 0
  tdmk = 0
!  nqs nodes per patch, nsm sources in all
  nqs = npols
  if (nqsm > norder+1) then
     call drq_tri_rule_mem(nqsm-1, nqs, ier)
     if (ier /= 0) return
  endif
  nsm = nqs*npatches
  allocate(smvals(12,nsm), smwts(nsm), smden(nsm), slden(nsm), dlden(nsm))
  if (nqsm > norder+1) then
     call drq_oversample(norder, npatches, npts, ixyzs, &
          srccoefs, sigcoef, nqsm-1, nsm, smvals, smwts, smden, ier)
     if (ier /= 0) return
  else
     smvals = srcvals
     smwts = wts
     smden = sigma
  endif
!  DMK and the direct sum return S[slden] - D[dlden]
  do i = 1, nsm
     slden(i) = alpha*smden(i)
     dlden(i) = -beta*smden(i)
  enddo
  allocate(itargid(ntarg))
  do i = 1, ntarg
     itargid(i) = i
  enddo
  if (iwin /= 1 .and. iadapt /= 0) then
     allocate(ksrc(nsm))
     do j = 1, npatches
        do i = (j-1)*nqs+1, j*nqs
           ksrc(i) = ilevs(j)
        enddo
     enddo
  endif
  t0 = drq_wtime()
  if (iwin == 1) then
     call l3d_gauss_direct(delta, ntarg, targs, itargid, &
          ntarg, nsm, smvals, smwts, slden, dlden, iker, pot, dum, ier)
  else if (iadapt == 0) then
     call l3d_dmk_uniform(delta, eps, ntarg, targs, itargid, &
          ntarg, nsm, smvals, smwts, slden, dlden, iker, pot, dum, ier)
  else
     call l3d_dmk_adaptive(delta, ksrc, eps, ntarg, targs, &
          itargid, ntarg, nsm, smvals, smwts, slden, dlden, iker, pot, &
          dum, ier)
  endif
  tdmk = drq_wtime() - t0
end subroutine drq_sm

subroutine drq_onsurf_loc(delta, ifdiff, norder, npatches, npts, &
     ixyzs, srccoefs, cs, cd, ntarg, targs, itargid, cms, rads, tabr, nordr, &
     nintr, dtab, nordd, nintd, smax, iker, locs, locd, tstep, ier)
!
!  This subroutine adds the local part, and with ifdiff = 1 the
!  difference kernel, at targets on the surface of a quasi-uniform mesh
!  to locs and locd at itargid, with the kernels 1/r and
!  n.(x-y)/r**3.  With ifdiff = 0, the local regularized kernel has the
!  cutoff delta.  With ifdiff = 1, the difference kernel between delta
!  and delta/rho (drq_diffker_ratio, default rho = 2) is integrated
!  on the patches by the rule of node order pdiff
!  (drq_diffker_rule), and the local regularized kernel with the
!  cutoff delta/rho by the rule of node order ploc (the argument nqloc
!  of the drivers).
!
!  Input arguments:
!    - delta: real *8
!        cutoff delta_0 of the patches
!    - ifdiff: integer *8
!        1 for the difference kernel, as in drq_options
!    - norder: integer *8
!        order of the patches
!    - npatches, npts, ixyzs, srccoefs:
!        the surface, as in drq_onsurf_guru
!    - cs, cd: real *8 (npts)
!        Koornwinder coefficients of alpha*sigma and beta*sigma on each
!        patch
!    - ntarg: integer *8
!        number of targets
!    - targs: real *8 (3,ntarg)
!        targets
!    - itargid: integer *8 (ntarg)
!        locations of the targets in locs and locd
!    - cms, rads: real *8 (3,npatches), real *8 (npatches)
!        balls that contain the patches (drq_patch_balls)
!    - tabr, nordr, nintr: real *8 (nordr,nintr,2), integer *8,
!      integer *8
!        tables of the local regularized kernels of S (tabr(:,:,1)) and
!        D (tabr(:,:,2)), of order nordr on nintr intervals
!    - dtab, nordd, nintd:
!        tables of the difference kernel, in the same form
!    - smax: real *8
!        radius of the local part in units of its cutoff (drq_smax)
!    - iker: integer *8
!        1 for S only, 2 for D only, 3 for both
!
!  Input/output arguments:
!    - locs, locd: real *8 (*)
!        the parts of S and D at the targets, incremented
!    - tstep: real *8 (4)
!        times, incremented: tstep(2) by the search, and tstep(4) by the
!        difference kernel
!
!  Output arguments:
!    - ier: integer *8
!        error code: 0 on success, otherwise that of l3d_loc_eval
!
  implicit none
  integer(8), intent(in) :: ifdiff, norder, npatches, npts, ntarg
  integer(8), intent(in) :: nordr, nintr, nordd, nintd, iker
  integer(8), intent(in) :: ixyzs(npatches+1), itargid(ntarg)
  real(8), intent(in) :: delta, srccoefs(9,npts), cs(npts), cd(npts)
  real(8), intent(in) :: targs(3,ntarg), cms(3,npatches), rads(npatches)
  real(8), intent(in) :: tabr(nordr,nintr,2), dtab(nordd,nintd,2), smax
  real(8), intent(inout) :: locs(*), locd(*), tstep(4)
  integer(8), intent(out) :: ier
  real(8), allocatable :: radnear(:)
  real(8) :: dum(10), rho, td0
  real(8), external :: drq_wtime
  integer(8) :: nnz, ploc, pdif

  dum = 0
  allocate(radnear(npatches))
  radnear = rads + smax*delta
  if (ifdiff == 0) then
     call l3d_loc_eval(delta, 0_8, norder, npatches, npts, &
          ixyzs, srccoefs, cs, cd, ntarg, targs, itargid, cms, radnear, &
          tabr, nordr, nintr, smax, iker, locs, locd, dum, nnz, ier)
  else
!  the difference kernel by the rule of node order pdiff, then the
!  local part by the rule of node order ploc, both on the patches
     call drq_get_ploc(ploc)
     call drq_get_pdiff(pdif)
     call drq_set_ploc(pdif)
     td0 = drq_wtime()
     call l3d_loc_eval(delta, 0_8, norder, npatches, npts, &
          ixyzs, srccoefs, cs, cd, ntarg, targs, itargid, cms, radnear, &
          dtab, nordd, nintd, smax, iker, locs, locd, dum, nnz, ier)
     tstep(4) = tstep(4) + drq_wtime() - td0 - dum(1)
     call drq_set_ploc(ploc)
     if (ier /= 0) return
     call drq_get_ratio(rho)
     radnear = rads + smax*delta/rho
     call l3d_loc_eval(delta/rho, 0_8, norder, npatches, npts, &
          ixyzs, srccoefs, cs, cd, ntarg, targs, itargid, cms, radnear, &
          tabr, nordr, nintr, smax, iker, locs, locd, dum, nnz, ier)
  endif
  tstep(2) = tstep(2) + dum(1)
end subroutine drq_onsurf_loc

subroutine drq_copy_comp(npatches, ixyzs, npts, srccoefs, srcvals, &
     wts, cs, cd, ss, sd, cms, rads, icomp, l, npl, nptl, ixyzsl, &
     srccoefsl, srcvalsl, wtsl, csl, cdl, ssl, sdl, cmsl, radsl, inode)
!
!  This subroutine copies the patches of component l, and the arrays on
!  their nodes, into contiguous arrays (with the suffix l); inode maps
!  the copied nodes to the original ones.
!
!  Input arguments:
!    - npatches, ixyzs, npts, srccoefs, srcvals:
!        the surface, as in drq_onsurf_guru
!    - wts: real *8 (npts)
!        quadrature weights of the surface nodes
!    - cs, cd: real *8 (npts)
!        Koornwinder coefficients of alpha*sigma and beta*sigma
!    - ss, sd: real *8 (npts)
!        alpha*sigma and beta*sigma at the surface nodes
!    - cms, rads: real *8 (3,npatches), real *8 (npatches)
!        balls that contain the patches
!    - icomp: integer *8 (npatches)
!        component of each patch
!    - l: integer *8
!        the component to copy
!    - npl, nptl: integer *8
!        number of patches and of nodes of component l
!
!  Output arguments:
!    - ixyzsl, srccoefsl, srcvalsl, wtsl, csl, cdl, ssl, sdl, cmsl,
!      radsl:
!        the arrays above on component l
!    - inode: integer *8 (nptl)
!        location of each copied node in the original arrays
!
  implicit none
  integer(8), intent(in) :: npatches, npts, l, npl, nptl
  integer(8), intent(in) :: ixyzs(npatches+1), icomp(npatches)
  real(8), intent(in) :: srccoefs(9,npts), srcvals(12,npts), wts(npts)
  real(8), intent(in) :: cs(npts), cd(npts), ss(npts), sd(npts)
  real(8), intent(in) :: cms(3,npatches), rads(npatches)
  integer(8), intent(out) :: ixyzsl(npl+1), inode(nptl)
  real(8), intent(out) :: srccoefsl(9,nptl), srcvalsl(12,nptl), wtsl(nptl)
  real(8), intent(out) :: csl(nptl), cdl(nptl), ssl(nptl), sdl(nptl)
  real(8), intent(out) :: cmsl(3,npl), radsl(npl)
  integer(8) :: i, j, jl, il

  jl = 0
  il = 0
  ixyzsl(1) = 1
  do j = 1, npatches
     if (icomp(j) /= l) cycle
     jl = jl + 1
     cmsl(1:3,jl) = cms(1:3,j)
     radsl(jl) = rads(j)
     do i = ixyzs(j), ixyzs(j+1)-1
        il = il + 1
        inode(il) = i
        srccoefsl(1:9,il) = srccoefs(1:9,i)
        srcvalsl(1:12,il) = srcvals(1:12,i)
        wtsl(il) = wts(i)
        csl(il) = cs(i)
        cdl(il) = cd(i)
        ssl(il) = ss(i)
        sdl(il) = sd(i)
     enddo
     ixyzsl(jl+1) = il + 1
  enddo
end subroutine drq_copy_comp

subroutine drq_onsurf_comps(npatches, norders, ixyzs, npts, &
     srccoefs, srcvals, wts, icomp, ncomp, eps, iregord, delta, ifdiff, &
     cs, cd, ss, sd, cms, rads, tabr, nordr, nintr, dtab, nordd, nintd, iker, &
     locs, locd, tclose, tstep, ier)
!
!  This subroutine adds the local part, and with ifdiff = 1 the
!  difference kernel, at the surface nodes of a surface of several
!  components to locs and locd: the on-surface terms from the component
!  of each node (drq_onsurf_loc), then the off-surface terms from
!  every other component (drq_offsurf_loc).
!
!  Input arguments:
!    - npatches, norders, ixyzs, npts, srccoefs, srcvals:
!        the surface, as in drq_onsurf_guru
!    - wts: real *8 (npts)
!        quadrature weights of the surface nodes
!    - icomp: integer *8 (npatches)
!        component of each patch
!    - ncomp: integer *8
!        number of components
!    - eps, iregord, delta:
!        as in drq_onsurf_guru
!    - ifdiff: integer *8
!        1 for the difference kernel, as in drq_options
!    - cs, cd: real *8 (npts)
!        Koornwinder coefficients of alpha*sigma and beta*sigma
!    - ss, sd: real *8 (npts)
!        alpha*sigma and beta*sigma at the surface nodes
!    - cms, rads: real *8 (3,npatches), real *8 (npatches)
!        balls that contain the patches
!    - tabr, nordr, nintr, dtab, nordd, nintd:
!        tables of the local regularized kernels and of the difference
!        kernel, as in drq_onsurf_loc
!    - iker: integer *8
!        1 for S only, 2 for D only, 3 for both
!
!  Input/output arguments:
!    - locs, locd: real *8 (npts)
!        the parts of S and D at the surface nodes, incremented
!    - tclose: real *8
!        time of the closest points, incremented
!    - tstep: real *8 (4)
!        times of the tables, the search, the coefficients and the
!        difference kernel, incremented
!
!  Output arguments:
!    - ier: integer *8
!        error code: 0 on success, otherwise that of drq_onsurf_loc
!        or drq_offsurf_loc
!
  implicit none
  integer(8), intent(in) :: npatches, npts, ncomp, iregord, ifdiff, iker
  integer(8), intent(in) :: nordr, nintr, nordd, nintd
  integer(8), intent(in) :: norders(npatches), ixyzs(npatches+1)
  integer(8), intent(in) :: icomp(npatches)
  real(8), intent(in) :: srccoefs(9,npts), srcvals(12,npts), wts(npts)
  real(8), intent(in) :: eps, delta, cs(npts), cd(npts), ss(npts), sd(npts)
  real(8), intent(in) :: cms(3,npatches), rads(npatches)
  real(8), intent(in) :: tabr(nordr,nintr,2), dtab(nordd,nintd,2)
  real(8), intent(inout) :: locs(npts), locd(npts), tclose, tstep(4)
  integer(8), intent(out) :: ier

  integer(8) :: l, i, j, npl, nptl, npols, norder, ncorr
  integer(8), allocatable :: ixyzsl(:), inode(:), itcomp(:)
  real(8), allocatable :: srccoefsl(:,:), srcvalsl(:,:), wtsl(:)
  real(8), allocatable :: csl(:), cdl(:), ssl(:), sdl(:), cmsl(:,:)
  real(8), allocatable :: radsl(:), tl(:,:), xyz(:,:)

  ier = 0
  norder = norders(1)
  npols = (norder+1)*(norder+2)/2

  do l = 1, ncomp
     npl = count(icomp == l)
     if (npl == 0) cycle
     nptl = npl*npols
     allocate(ixyzsl(npl+1), inode(nptl), srccoefsl(9,nptl))
     allocate(srcvalsl(12,nptl), wtsl(nptl), csl(nptl), cdl(nptl))
     allocate(ssl(nptl), sdl(nptl), cmsl(3,npl), radsl(npl), tl(3,nptl))
     call drq_copy_comp(npatches, ixyzs, npts, srccoefs, srcvals, &
          wts, cs, cd, ss, sd, cms, rads, icomp, l, npl, nptl, ixyzsl, &
          srccoefsl, srcvalsl, wtsl, csl, cdl, ssl, sdl, cmsl, radsl, inode)
     do i = 1, nptl
        tl(1:3,i) = srcvalsl(1:3,i)
     enddo
     call drq_onsurf_loc(delta, ifdiff, norder, npl, nptl, ixyzsl, &
          srccoefsl, csl, cdl, nptl, tl, inode, cmsl, radsl, tabr, nordr, &
          nintr, dtab, nordd, nintd, 1.0d0, iker, locs, locd, tstep, ier)
     deallocate(ixyzsl, inode, srccoefsl, srcvalsl, wtsl, csl, cdl, ssl, &
          sdl, cmsl, radsl, tl)
     if (ier /= 0) return
  enddo

  allocate(itcomp(npts), xyz(3,npts))
  do j = 1, npatches
     do i = ixyzs(j), ixyzs(j+1)-1
        itcomp(i) = icomp(j)
        xyz(1:3,i) = srcvals(1:3,i)
     enddo
  enddo
  call drq_offsurf_loc(npatches, norders, ixyzs, npts, srccoefs, &
       srcvals, wts, icomp, ncomp, eps, iregord, delta, ifdiff, cs, cd, ss, &
       sd, cms, rads, dtab, nordd, nintd, iker, npts, xyz, 1_8, itcomp, &
       locs, locd, tclose, tstep, ncorr, ier)
end subroutine drq_onsurf_comps

subroutine drq_patch_cover(npl, norder, npols, nptl, srccoefsl, &
     srcvalsl, covl)
!
!  This subroutine returns the covering radius of the nodes of every
!  patch: 1.5 times the largest distance from a point of the uniform
!  grid of order 2*norder on the patch to the nearest node of the patch.
!  The distance from x to patch j is then at least the distance from x
!  to the nearest node of patch j minus covl(j).
!
!  Input arguments:
!    - npl: integer *8
!        number of patches
!    - norder: integer *8
!        order of the patches
!    - npols: integer *8
!        number of nodes of a patch, (norder+1)*(norder+2)/2
!    - nptl: integer *8
!        number of nodes, npl*npols
!    - srccoefsl, srcvalsl: real *8 (9,nptl), real *8 (12,nptl)
!        the patches, as srccoefs and srcvals in drq_onsurf_guru
!
!  Output arguments:
!    - covl: real *8 (npl)
!        covering radii
!
  implicit none
  integer(8), intent(in) :: npl, norder, npols, nptl
  real(8), intent(in) :: srccoefsl(9,nptl), srcvalsl(12,nptl)
  real(8), intent(out) :: covl(npl)
  integer(8) :: m, ns, i, j, k, l, np0
  real(8), allocatable :: pols(:,:), y(:,:)
  real(8) :: uv(2), d, dmin

  m = 2*norder
  ns = (m+1)*(m+2)/2
  allocate(pols(npols,ns), y(3,ns))
  k = 0
  do j = 0, m
     do i = 0, m-j
        k = k + 1
        uv = [dble(i), dble(j)]/m
        call drq_koorn_pols(uv, norder, np0, pols(1,k))
     enddo
  enddo
!$omp parallel do default(shared) private(j,k,l,y,d,dmin)
  do j = 1, npl
     y = matmul(srccoefsl(1:3,(j-1)*npols+1:j*npols), pols)
     covl(j) = 0
     do k = 1, ns
        dmin = huge(1.0d0)
        do l = (j-1)*npols+1, j*npols
           d = (y(1,k)-srcvalsl(1,l))**2 + (y(2,k)-srcvalsl(2,l))**2 &
                + (y(3,k)-srcvalsl(3,l))**2
           dmin = min(dmin, d)
        enddo
        covl(j) = max(covl(j), sqrt(dmin))
     enddo
     covl(j) = 1.5d0*covl(j)
  enddo
!$omp end parallel do
end subroutine drq_patch_cover

subroutine drq_closest(x, npl, norl, ixyzsl, iptl, nptl, srccoefsl, &
     srcvalsl, cmsl, radsl, covl, ncand, icand, delta, dist, zeta, ier)
!
!  This subroutine returns the signed distance zeta from x to the
!  patches icand(1:ncand) of a component, positive on the side of the
!  outward normal, and dist = |zeta|; they are needed only when
!  dist < delta.  The candidates are visited in increasing order of the
!  distance from x to their nearest node, and a patch is skipped when a
!  lower bound for the distance to it reaches min(dist,delta).  The
!  bound is the larger of |x-cmsl|-radsl and the distance to the nearest
!  node minus the covering radius covl.  Newton's method alone is used
!  first, and the search stops at the first stationary point of the
!  distance, which is the closest point when x is within the reach of
!  the surface.  (Near dist = delta, where this may fail, the local part
!  nearly vanishes.)  If Newton's method converges on no patch, the
!  patches are projected again with the edge solves.  On return,
!  dist >= delta means only that x is at least delta from the patches.
!
!  Input arguments:
!    - x: real *8 (3)
!        the point
!    - npl, norl, ixyzsl, iptl, nptl, srccoefsl, srcvalsl:
!        the patches of the component, as npatches, norders, ixyzs,
!        iptype, npts, srccoefs and srcvals in drq_onsurf_guru
!    - cmsl, radsl: real *8 (3,npl), real *8 (npl)
!        balls that contain the patches
!    - covl: real *8 (npl)
!        covering radii of the nodes of the patches (drq_patch_cover)
!    - ncand: integer *8
!        number of candidate patches
!    - icand: integer *8 (ncand)
!        the candidate patches
!    - delta: real *8
!        largest distance of interest
!
!  Output arguments:
!    - dist: real *8
!        distance from x to the patches (meaningful if dist < delta)
!    - zeta: real *8
!        signed distance
!    - ier: integer *8
!        error code: 0 on success, 40 if no projection succeeds
!
  implicit none
  integer(8), intent(in) :: npl, nptl, ncand, icand(ncand)
  integer(8), intent(in) :: norl(npl), ixyzsl(npl+1), iptl(npl)
  real(8), intent(in) :: x(3), srccoefsl(9,nptl), srcvalsl(12,nptl)
  real(8), intent(in) :: cmsl(3,npl), radsl(npl), covl(npl), delta
  real(8), intent(out) :: dist, zeta
  integer(8), intent(out) :: ier
  integer(8) :: k, j, jt, ip, i0, info, iconv, ierq, ifound, ntry
  integer(8) :: ic(ncand)
  real(8) :: key(ncand), b(ncand), kt, bt, dq, zq
  real(8) :: uv(2), xstar(3), unrm(3)

  do k = 1, ncand
     ip = icand(k)
     ic(k) = ip
     b(k) = sqrt(sum((x-cmsl(:,ip))**2)) - radsl(ip)
     key(k) = huge(1.0d0)
     do i0 = ixyzsl(ip), ixyzsl(ip+1)-1
        key(k) = min(key(k), (srcvalsl(1,i0)-x(1))**2 &
             + (srcvalsl(2,i0)-x(2))**2 + (srcvalsl(3,i0)-x(3))**2)
     enddo
     key(k) = sqrt(key(k))
     b(k) = max(b(k), key(k)-covl(ip))
  enddo
  do k = 2, ncand
     kt = key(k)
     bt = b(k)
     jt = ic(k)
     j = k - 1
     do while (j >= 1)
        if (key(j) <= kt) exit
        key(j+1) = key(j)
        b(j+1) = b(j)
        ic(j+1) = ic(j)
        j = j - 1
     enddo
     key(j+1) = kt
     b(j+1) = bt
     ic(j+1) = jt
  enddo

  ier = 0
  ntry = 0
  dist = 2*delta
  zeta = 0
  do k = 1, ncand
     if (b(k) >= min(dist, delta)) cycle
     ntry = ntry + 1
     call drq_proj_patch_newton(x, ic(k), npl, norl, ixyzsl, iptl, &
          nptl, srccoefsl, srcvalsl, 1.0d-10, 40_8, uv, xstar, unrm, dq, zq, &
          iconv, ierq)
     if (ierq /= 0) cycle
     if (iconv == 1) then
        dist = dq
        zeta = zq
        return
     endif
     dist = min(dist, dq)
  enddo
!  no patch within delta, by the lower bounds
  if (ntry == 0) return

!  Newton's method converged on no patch: project with the edge solves
  ifound = 0
  dist = 2*delta
  zeta = 0
  do k = 1, ncand
     if (b(k) >= min(dist, delta)) cycle
     call drq_proj_patch(x, ic(k), npl, norl, ixyzsl, iptl, &
          nptl, srccoefsl, srcvalsl, 1.0d-10, 40_8, uv, xstar, unrm, dq, zq, &
          info, ierq)
     if (ierq /= 0 .or. info < 0) cycle
     ifound = 1
     if (dq < dist) then
        dist = dq
        zeta = zq
     endif
  enddo
  if (ifound == 0) ier = 40
end subroutine drq_closest

subroutine drq_offsurf_loc(npatches, norders, ixyzs, npts, &
     srccoefs, srcvals, wts, icomp, ncomp, eps, iregord, delta, ifdiff, cs, &
     cd, ss, sd, cms, rads, dtab, nordd, nintd, iker, ntarg, xyz, ion, &
     itcomp, locs, locd, tclose, tstep, ncorr, ier)
!
!  This subroutine adds the local part, and with ifdiff = 1 the
!  difference kernel, at targets off a quasi-uniform mesh to locs and
!  locd, with the kernels 1/r and n.(x-y)/r**3.  For every component l,
!  the targets within the cutoff of the local part of l (delta, or
!  delta/rho with ifdiff = 1), other than the targets on l itself when
!  ion = 1, receive the local regularized kernel about their closest
!  point on l, whose coefficients depend on their signed distance zeta.
!  With ifdiff = 1, the targets within delta of l also receive the
!  difference kernel, which needs no closest point.
!
!  Input arguments:
!    - npatches, norders, ixyzs, npts, srccoefs, srcvals:
!        the surface, as in drq_onsurf_guru
!    - wts: real *8 (npts)
!        quadrature weights of the surface nodes
!    - icomp: integer *8 (npatches)
!        component of each patch
!    - ncomp: integer *8
!        number of components
!    - eps, iregord, delta:
!        as in drq_onsurf_guru
!    - ifdiff: integer *8
!        1 for the difference kernel, as in drq_options
!    - cs, cd: real *8 (npts)
!        Koornwinder coefficients of alpha*sigma and beta*sigma
!    - ss, sd: real *8 (npts)
!        alpha*sigma and beta*sigma at the surface nodes
!    - cms, rads: real *8 (3,npatches), real *8 (npatches)
!        balls that contain the patches
!    - dtab, nordd, nintd: real *8 (nordd,nintd,2), integer *8,
!      integer *8
!        tables of the difference kernel, as in drq_onsurf_loc
!    - iker: integer *8
!        1 for S only, 2 for D only, 3 for both
!    - ntarg: integer *8
!        number of targets
!    - xyz: real *8 (3,ntarg)
!        targets
!    - ion: integer *8
!        1 if the targets are surface nodes (then skipped on their own
!        component), 0 otherwise
!    - itcomp: integer *8 (*)
!        component of each target, used if ion = 1
!
!  Input/output arguments:
!    - locs, locd: real *8 (ntarg)
!        the parts of S and D at the targets, incremented
!    - tclose: real *8
!        time of the closest points, incremented
!    - tstep: real *8 (4)
!        times of the tables, the search, the coefficients and the
!        difference kernel, incremented
!
!  Output arguments:
!    - ncorr: integer *8
!        number of targets that receive a local part
!    - ier: integer *8
!        error code: 0 on success, 40 if no closest point is found for
!        a target, otherwise that of the called routines
!
  use drq_tabs
  implicit none
  integer(8), intent(in) :: npatches, npts, ncomp, iregord, ifdiff, iker
  integer(8), intent(in) :: nordd, nintd, ntarg, ion
  integer(8), intent(in) :: norders(npatches), ixyzs(npatches+1)
  integer(8), intent(in) :: icomp(npatches), itcomp(*)
  real(8), intent(in) :: srccoefs(9,npts), srcvals(12,npts), wts(npts)
  real(8), intent(in) :: eps, delta, cs(npts), cd(npts), ss(npts), sd(npts)
  real(8), intent(in) :: cms(3,npatches), rads(npatches)
  real(8), intent(in) :: dtab(nordd,nintd,2), xyz(3,ntarg)
  real(8), intent(inout) :: locs(ntarg), locd(ntarg), tclose, tstep(4)
  integer(8), intent(out) :: ncorr, ier

  integer(8) :: l, i, k, npl, nptl, npols, norder, nnear, nc, nnz, ntl
  integer(8) :: ierp, ploc, pdif, ndk, j
  integer(8), allocatable :: ixyzsl(:), inode(:), norl(:), iptl(:)
  integer(8), allocatable :: row_ptr(:), col_ind(:), itc(:), idc(:), itl(:)
  integer(8), allocatable :: itdk(:), rowc(:), colc(:)
  integer(8), allocatable :: ptptr(:), ptlist(:), kdk(:), dkptr(:), dklist(:)
  real(8), allocatable :: srccoefsl(:,:), srcvalsl(:,:), wtsl(:)
  real(8), allocatable :: csl(:), cdl(:), ssl(:), sdl(:), cmsl(:,:)
  real(8), allocatable :: radsl(:), radnear(:), covl(:), dist(:), zeta(:)
  real(8), allocatable :: tc(:,:), zc(:), sc(:), dc(:), xyzl(:,:)
  real(8), allocatable :: tdk(:,:), sdk(:), ddk(:)
  real(8) :: blo(3), bhi(3)
  logical, allocatable :: near(:)
  real(8) :: deltat, t0, dum(10), rho, td0
  real(8), external :: drq_wtime

  ier = 0
  norder = norders(1)
  npols = (norder+1)*(norder+2)/2
  t0 = drq_wtime()
  call drq_offsurf_tabs(iregord, eps, ier)
  tstep(1) = tstep(1) + drq_wtime() - t0
  if (ier /= 0) return
!  deltat is the cutoff of the local part
  deltat = delta
  if (ifdiff == 1) then
     call drq_get_ratio(rho)
     deltat = delta/rho
  endif
  call drq_get_pdiff(pdif)
  allocate(dist(ntarg), zeta(ntarg), near(ntarg))
  near = .false.
  ncorr = 0

  do l = 1, ncomp
     npl = count(icomp == l)
     if (npl == 0) cycle
     nptl = npl*npols
     allocate(ixyzsl(npl+1), inode(nptl), norl(npl), iptl(npl))
     allocate(srccoefsl(9,nptl), srcvalsl(12,nptl), wtsl(nptl))
     allocate(csl(nptl), cdl(nptl), ssl(nptl), sdl(nptl))
     allocate(cmsl(3,npl), radsl(npl), radnear(npl), covl(npl))
     call drq_copy_comp(npatches, ixyzs, npts, srccoefs, srcvals, &
          wts, cs, cd, ss, sd, cms, rads, icomp, l, npl, nptl, ixyzsl, &
          srccoefsl, srcvalsl, wtsl, csl, cdl, ssl, sdl, cmsl, radsl, inode)
     norl = norder
     iptl = 1

!  candidates within delta of component l: only the ntl targets in the
!  bounding box of the balls about its patches can be within delta of
!  it.  Closest points are needed only within deltat.
     t0 = drq_wtime()
     call drq_patch_cover(npl, norder, npols, nptl, srccoefsl, &
          srcvalsl, covl)
     radnear = radsl + delta
     do k = 1, 3
        blo(k) = minval(cmsl(k,1:npl) - radnear(1:npl))
        bhi(k) = maxval(cmsl(k,1:npl) + radnear(1:npl))
     enddo
     ntl = 0
     do i = 1, ntarg
        dist(i) = 2*delta
        zeta(i) = 0
        if (all(xyz(1:3,i) >= blo) .and. all(xyz(1:3,i) <= bhi)) &
             ntl = ntl + 1
     enddo
     allocate(itl(max(1_8,ntl)), xyzl(3,max(1_8,ntl)))
     k = 0
     do i = 1, ntarg
        if (all(xyz(1:3,i) >= blo) .and. all(xyz(1:3,i) <= bhi)) then
           k = k + 1
           itl(k) = i
           xyzl(1:3,k) = xyz(1:3,i)
        endif
     enddo
!  the patches within delta of each candidate, built once by patch and
!  transposed by target; the difference kernel uses the list by patch
     nnear = 0
     allocate(ptptr(npl+1))
     ptptr = 1
     if (ntl > 0) then
        call drq_near_mem_cpp(cmsl, npl, radnear, xyzl, &
             ntl, nnear, ier)
        if (ier /= 0) return
     endif
     allocate(ptlist(max(1_8,nnear)))
     if (ntl > 0) then
        call drq_near_copy_cpp(npl, nnear, ptptr, ptlist, ier)
        if (ier /= 0) return
     endif
     allocate(row_ptr(ntl+1), col_ind(max(1_8,nnear)))
     row_ptr = 1
     if (ntl > 0) then
        call drq_list_transpose(npl, ntl, ptptr, ptlist, row_ptr, &
             col_ind, ier)
        if (ier /= 0) return
     endif
!  the candidates for the closest points: the patches whose balls come
!  within deltat of the target
     allocate(rowc(ntl+1), colc(max(1_8,nnear)))
     rowc(1) = 1
     do k = 1, ntl
        rowc(k+1) = rowc(k)
        do j = row_ptr(k), row_ptr(k+1)-1
           if (sqrt(sum((xyzl(1:3,k)-cmsl(1:3,col_ind(j)))**2)) &
                - radsl(col_ind(j)) < deltat) then
              colc(rowc(k+1)) = col_ind(j)
              rowc(k+1) = rowc(k+1) + 1
           endif
        enddo
     enddo
!$omp parallel do default(shared) schedule(dynamic,64) private(k,i,ierp)
     do k = 1, ntl
        if (rowc(k+1) == rowc(k)) cycle
        i = itl(k)
        if (ion == 1) then
           if (itcomp(i) == l) cycle
        endif
        call drq_closest(xyz(1,i), npl, norl, ixyzsl, iptl, nptl, &
             srccoefsl, srcvalsl, cmsl, radsl, covl, rowc(k+1)-rowc(k), &
             colc(rowc(k)), deltat, dist(i), zeta(i), ierp)
        if (ierp /= 0) dist(i) = -1
     enddo
!$omp end parallel do
     deallocate(rowc, colc)
!  with ifdiff = 1, every candidate receives the difference kernel; kdk
!  numbers them among the candidates
     ndk = 0
     if (ifdiff == 1) then
        allocate(kdk(max(1_8,ntl)))
        kdk = 0
        do k = 1, ntl
           if (row_ptr(k+1) == row_ptr(k)) cycle
           if (ion == 1) then
              if (itcomp(itl(k)) == l) cycle
           endif
           ndk = ndk + 1
           kdk(k) = ndk
        enddo
        allocate(tdk(3,max(1_8,ndk)), itdk(max(1_8,ndk)), idc(max(1_8,ndk)))
        allocate(sdk(max(1_8,ndk)), ddk(max(1_8,ndk)))
        ndk = 0
        do k = 1, ntl
           if (row_ptr(k+1) == row_ptr(k)) cycle
           i = itl(k)
           if (ion == 1) then
              if (itcomp(i) == l) cycle
           endif
           ndk = ndk + 1
           tdk(1:3,ndk) = xyz(1:3,i)
           itdk(ndk) = i
           idc(ndk) = ndk
           sdk(ndk) = 0
           ddk(ndk) = 0
        enddo
        allocate(dkptr(npl+1), dklist(max(1_8,nnear)))
        dkptr(1) = 1
        do j = 1, npl
           dkptr(j+1) = dkptr(j)
           do i = ptptr(j), ptptr(j+1)-1
              if (kdk(ptlist(i)) == 0) cycle
              dklist(dkptr(j+1)) = kdk(ptlist(i))
              dkptr(j+1) = dkptr(j+1) + 1
           enddo
        enddo
        deallocate(kdk)
     endif
     deallocate(row_ptr, col_ind, itl, xyzl, ptptr, ptlist)
     nc = 0
     do i = 1, ntarg
        if (dist(i) < 0) ier = 40
        if (dist(i) < deltat) then
           nc = nc + 1
           near(i) = .true.
        endif
     enddo
     tclose = tclose + drq_wtime() - t0
     if (ier /= 0) return

!  the difference kernel by the rule of node order pdiff, on the patches
     if (ifdiff == 1) then
        if (ndk > 0) then
           dum = 0
           call drq_get_ploc(ploc)
           call drq_set_ploc(pdif)
           td0 = drq_wtime()
           call l3d_loc_eval_list(delta, 0_8, &
                norder, npl, nptl, ixyzsl, srccoefsl, csl, cdl, ndk, tdk, &
                idc, dkptr, dklist, dtab, nordd, nintd, 1.0d0, iker, sdk, &
                ddk, dum, ier)
           tstep(4) = tstep(4) + drq_wtime() - td0 - dum(1)
           call drq_set_ploc(ploc)
           if (ier /= 0) return
           tstep(2) = tstep(2) + dum(1)
           do k = 1, ndk
              locs(itdk(k)) = locs(itdk(k)) + sdk(k)
              locd(itdk(k)) = locd(itdk(k)) + ddk(k)
           enddo
        endif
        deallocate(tdk, itdk, idc, sdk, ddk, dkptr, dklist)
        radnear = radsl + deltat
     endif

!  the local part at the nc targets within deltat of component l
     if (nc > 0) then
        allocate(tc(3,nc), zc(nc), itc(nc), idc(nc), sc(nc), dc(nc))
        k = 0
        do i = 1, ntarg
           if (dist(i) >= deltat) cycle
           k = k + 1
           tc(1:3,k) = xyz(1:3,i)
           zc(k) = zeta(i)
           itc(k) = i
           idc(k) = k
           sc(k) = 0
           dc(k) = 0
        enddo
        dum = 0
        call l3d_off_eval(deltat, 0_8, norder, iregord, &
             npl, nptl, ixyzsl, srccoefsl, csl, cdl, srcvalsl, wtsl, ssl, &
             sdl, nc, tc, idc, zc, cmsl, radnear, ctab, wtab, wptab, &
             nfunc, nordc, nintc, nordw, nintw, iker, sc, dc, dum, nnz, ier)
        if (ier /= 0) return
        tstep(2) = tstep(2) + dum(1)
        tstep(3) = tstep(3) + dum(7)
        do k = 1, nc
           locs(itc(k)) = locs(itc(k)) + sc(k)
           locd(itc(k)) = locd(itc(k)) + dc(k)
        enddo
        deallocate(tc, zc, itc, idc, sc, dc)
     endif
     deallocate(ixyzsl, inode, norl, iptl, srccoefsl, srcvalsl, wtsl)
     deallocate(csl, cdl, ssl, sdl, cmsl, radsl, radnear, covl)
  enddo
  ncorr = count(near)
end subroutine drq_offsurf_loc

subroutine drq_offsurf_adap(npatches, norders, ixyzs, iptype, &
     npts, srccoefs, srcvals, ilevs, eps, iregord, delta, cs, cd, cms, &
     rads, iker, ntarg, xyz, locs, locd, tclose, tdiff, ncorr, ier)
!
!  This subroutine adds the local part and the difference kernels at
!  targets off an adaptive mesh of one component to locs and locd, with
!  the kernels 1/r and n.(x-y)/r**3.  It computes the closest points of
!  the targets within the cutoff of their local part from the surface,
!  and then calls l3d_adap_eval, whose local regularized kernels depend
!  on the signed distance of the target.
!
!  Input arguments:
!    - npatches, norders, ixyzs, iptype, npts, srccoefs, srcvals, ilevs,
!      eps, iregord, delta:
!        as in drq_offsurf_guru
!    - cs, cd: real *8 (npts)
!        Koornwinder coefficients of alpha*sigma and beta*sigma
!    - cms, rads: real *8 (3,npatches), real *8 (npatches)
!        balls that contain the patches
!    - iker: integer *8
!        1 for S only, 2 for D only, 3 for both
!    - ntarg: integer *8
!        number of targets
!    - xyz: real *8 (3,ntarg)
!        targets
!
!  Input/output arguments:
!    - locs, locd: real *8 (ntarg)
!        the parts of S and D at the targets, incremented
!    - tclose: real *8
!        time of the closest points, incremented
!    - tdiff: real *8
!        time of the difference kernels, incremented
!
!  Output arguments:
!    - ncorr: integer *8
!        number of targets within the cutoff of their local part from
!        the surface
!    - ier: integer *8
!        error code: 0 on success, 40 if no closest point is found for
!        a target, otherwise that of the called routines
!
  use drq_tabs
  implicit none
  integer(8), intent(in) :: npatches, npts, iregord, iker, ntarg
  integer(8), intent(in) :: norders(npatches), ixyzs(npatches+1)
  integer(8), intent(in) :: iptype(npatches), ilevs(npatches)
  real(8), intent(in) :: srccoefs(9,npts), srcvals(12,npts), eps, delta
  real(8), intent(in) :: cs(npts), cd(npts), cms(3,npatches)
  real(8), intent(in) :: rads(npatches), xyz(3,ntarg)
  real(8), intent(inout) :: locs(ntarg), locd(ntarg), tclose, tdiff
  integer(8), intent(out) :: ncorr, ier

  integer(8) :: i, j, k, norder, npols, nnear, nordd, nintd, nnz, ierp
  integer(8) :: nt, ifdiff, lev, nl, npair
  integer(8), allocatable :: row_ptr(:), col_ind(:), itc(:), idc(:)
  integer(8), allocatable :: pp(:), pl(:), pj(:), pt(:), idx(:), lmt(:)
  integer(8), allocatable :: lmh(:)
  integer(8), allocatable :: cnt(:)
  real(8), allocatable :: xl(:,:)
  interface
     subroutine drq_near_list(npatches, kpatch, cms, radnear, &
          ntarg, targs, nnz, ptptr, ptlist, ier)
       integer(8) :: npatches, ntarg, nnz, ier, kpatch(npatches)
       real(8) :: cms(3,npatches), radnear(npatches), targs(3,ntarg)
       integer(8), allocatable :: ptptr(:), ptlist(:)
     end subroutine drq_near_list
  end interface
  real(8), allocatable :: covl(:), radnear(:), dist(:), zeta(:), dsm(:)
  real(8), allocatable :: tc(:,:), zc(:), sc(:), dc(:), dtab(:,:,:)
  real(8) :: t0, dum(11), dumtab(6)
  real(8), external :: drq_wtime

  ier = 0
  ncorr = 0
  norder = norders(1)
  npols = (norder+1)*(norder+2)/2
  call drq_offsurf_tabs(iregord, eps, ier)
  if (ier /= 0) return
  call l3d_diffker_setrho(2.0d0)
  call l3d_diffker_tabpars(eps, 1.0d0, nordd, nintd)
  allocate(dtab(nordd,nintd,2))
  call l3d_diffker_slptab(1.0d0, nordd, nintd, dtab(1,1,1))
  call l3d_diffker_dlptab(1.0d0, nordd, nintd, dtab(1,1,2))

!  The targets within the cutoff of some patch, that is, within
!  rads + delta/2**ilevs of its center, receive the local part and the
!  difference kernels of l3d_adap_eval.  Of these, only the targets
!  within the cutoff delta/2**(lmax+ifdiff) of their local part from the
!  surface need the closest point, where lmax is the finest level of the
!  patches within their cutoff of the target or, with ifdiff = 1, of
!  those within half their cutoff, if any (as in l3d_adap_eval).  The
!  candidates for the closest point are the patches whose balls come
!  within that cutoff.
  t0 = drq_wtime()
  call drq_get_ifdiff(ifdiff)
  if (ifdiff /= 1) ifdiff = 0
  allocate(covl(npatches), radnear(npatches), dist(ntarg), zeta(ntarg))
  allocate(dsm(ntarg), lmt(ntarg), lmh(ntarg), cnt(ntarg+1))
  call drq_patch_cover(npatches, norder, npols, npts, srccoefs, &
       srcvals, covl)
!  the finest level lmax of the patches within their cutoff of each
!  target (lmt) and of those within half their cutoff (lmh)
  do j = 1, npatches
     radnear(j) = rads(j) + delta/2.0d0**ilevs(j)
  enddo
  call drq_near_list(npatches, ilevs, cms, radnear, ntarg, xyz, &
       nnear, pp, pl, ier)
  if (ier /= 0) return
  lmt = -1
  lmh = -1
  do j = 1, npatches
     do k = pp(j), pp(j+1)-1
        i = pl(k)
        lmt(i) = max(lmt(i), ilevs(j))
        if (sqrt(sum((xyz(1:3,i)-cms(1:3,j))**2)) - rads(j) < &
             delta/2.0d0**(ilevs(j)+1)) lmh(i) = max(lmh(i), ilevs(j))
     enddo
  enddo
  if (ifdiff == 1) then
     where (lmh >= 0) lmt = lmh
  endif
  deallocate(pp, pl)
!  dsm is the cutoff of the local part of each target (0 if none)
  dsm = 0
  do i = 1, ntarg
     if (lmt(i) >= 0) dsm(i) = delta/2.0d0**(lmt(i)+ifdiff)
  enddo
!  candidates for the closest points: for the targets of each lmax, the
!  patches whose balls come within that cutoff; the pairs are collected
!  and sorted by target
  npair = 0
  allocate(pj(1024), pt(1024))
  allocate(idx(ntarg), xl(3,ntarg))
  do lev = 0, maxval(lmt)
     nl = 0
     do i = 1, ntarg
        if (lmt(i) == lev) then
           nl = nl + 1
           idx(nl) = i
           xl(1:3,nl) = xyz(1:3,i)
        endif
     enddo
     if (nl == 0) cycle
     radnear = rads + delta/2.0d0**(lev+ifdiff)
     call drq_near_list(npatches, ilevs, cms, radnear, nl, xl, &
          nnear, pp, pl, ier)
     if (ier /= 0) return
     if (npair + nnear > size(pj)) then
        call grow_pairs(pj, pt, npair, max(2*size(pj), npair+nnear))
     endif
     do j = 1, npatches
        do k = pp(j), pp(j+1)-1
           npair = npair + 1
           pj(npair) = j
           pt(npair) = idx(pl(k))
        enddo
     enddo
     deallocate(pp, pl)
  enddo
  allocate(row_ptr(ntarg+1), col_ind(max(1_8,npair)))
  cnt = 0
  do k = 1, npair
     cnt(pt(k)) = cnt(pt(k)) + 1
  enddo
  row_ptr(1) = 1
  do i = 1, ntarg
     row_ptr(i+1) = row_ptr(i) + cnt(i)
     cnt(i) = row_ptr(i)
  enddo
  do k = 1, npair
     col_ind(cnt(pt(k))) = pj(k)
     cnt(pt(k)) = cnt(pt(k)) + 1
  enddo
  deallocate(pj, pt, idx, xl)
!$omp parallel do default(shared) schedule(dynamic,64) private(i,ierp)
  do i = 1, ntarg
     dist(i) = 4*delta
     zeta(i) = 4*delta
     if (row_ptr(i+1) == row_ptr(i)) cycle
     call drq_closest(xyz(1,i), npatches, norders, ixyzs, iptype, &
          npts, srccoefs, srcvals, cms, rads, covl, &
          row_ptr(i+1)-row_ptr(i), col_ind(row_ptr(i)), dsm(i), dist(i), &
          zeta(i), ierp)
     if (ierp /= 0) dist(i) = -1
     if (dist(i) >= dsm(i)) zeta(i) = 4*delta
  enddo
!$omp end parallel do
  tclose = tclose + drq_wtime() - t0
  if (any(dist < 0)) then
     ier = 40
     return
  endif

!  the local part and the difference kernels at the nt targets within
!  the cutoff of some patch
  ncorr = count(dist < dsm)
  nt = count(dsm > 0)
  if (nt == 0) return
  allocate(tc(3,nt), zc(nt), itc(nt), idc(nt))
  allocate(sc(nt), dc(nt))
  k = 0
  do i = 1, ntarg
     if (dsm(i) <= 0) cycle
     k = k + 1
     tc(1:3,k) = xyz(1:3,i)
     zc(k) = zeta(i)
     itc(k) = i
     idc(k) = k
  enddo
  sc = 0
  dc = 0
  do j = 1, npatches
     radnear(j) = rads(j) + delta/2.0d0**ilevs(j)
  enddo
  dum = 0
  dumtab = 0
  call l3d_adap_eval(delta, ilevs, 0_8, norder, npatches, &
       npts, ixyzs, srccoefs, cs, cd, nt, tc, idc, zc, 1_8, iregord, &
       cms, radnear, dtab, nordd, nintd, dumtab, 1_8, 1_8, ctab, nfunc, &
       nordc, nintc, wtab, wptab, nordw, nintw, 1.0d0, iker, sc, dc, dum, &
       nnz, ier)
  if (ier /= 0) return
  tdiff = tdiff + dum(11)
  do k = 1, nt
     locs(itc(k)) = locs(itc(k)) + sc(k)
     locd(itc(k)) = locd(itc(k)) + dc(k)
  enddo
contains

  subroutine grow_pairs(a, b, n, m)
!
!  Enlarges the arrays a and b to length m, keeping a(1:n) and b(1:n).
!
    integer(8), allocatable, intent(inout) :: a(:), b(:)
    integer(8), intent(in) :: n, m
    integer(8), allocatable :: c(:)
    allocate(c(m))
    c(1:n) = a(1:n)
    call move_alloc(c, a)
    allocate(c(m))
    c(1:n) = b(1:n)
    call move_alloc(c, b)
  end subroutine grow_pairs
end subroutine drq_offsurf_adap
