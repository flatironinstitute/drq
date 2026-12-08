!
!  This file contains the test of drq_onsurf_guru and drq_offsurf_guru on
!  the unit sphere, on an adaptive mesh of the unit sphere, and on two
!  nearby unit spheres, with the density sigma = n_1 (the first component
!  of the outward normal) on every sphere and the exact potentials as the
!  reference.  For a unit sphere centered at c, with r = |x-c| and
!  u = (x-c)_1,
!
!    on the sphere:  S = u/3,  D = -u/6 (principal value),
!    inside:         S = u/3,  D = -2u/3,
!    outside:        S = D = u/(3 r**3).
!
!  The patches have order p = 9 (norder = 8), the regularization order
!  is m = 9, and eps = 1e-10.  With the prolate window (bandlimit
!  c = 26.4), delta is one patch diameter; with the Gaussian window,
!  delta is 0.384 patch diameters (2.6 times smaller).  The targets are
!  the surface nodes, 4000 points at heights from -3 delta to 3 delta,
!  and 4000 points in the gap between the spheres.  The cases are the
!  plain evaluation, the difference kernel (ratios 1.5, 2, and 3 of the
!  two cutoffs), the plain evaluation repeated after the options are
!  reset, adaptive meshes (levels 0 and 1 on the two hemispheres;
!  levels 0, 1, and 2 in bands of z), targets in batches, and the
!  Gaussian window.
!
!  The error is max|pot-ref|/max|ref| over the targets: below 2e-6
!  against the exact potentials, below 1e-8 for all levels 1 with the
!  cutoff 2 delta of level 0 against the evaluation with levels 0, and
!  below 1e-9 for repeated and batched evaluations against the first
!  one.  An entry of pot or ref that is not finite fails the check.  The
!  difference kernel without a rule for it must give ier = 34.
!
!  Run time: long (about 13 s on one core).
!
!  Internal routines:
!    - onsurf: drq_onsurf_guru on the unit sphere
!    - offsurf: drq_offsurf_guru with all levels 0
!    - offsurf_lev: drq_offsurf_guru on the unit sphere with levels
!    - exact_on: exact potentials at the surface nodes
!    - exact_off: exact potentials at targets off the surface
!    - sph_targs: targets at several heights above and below the sphere
!    - gap_targs: targets in the gap between the two spheres
!    - frac: fractional part
!    - check: count a check and print its error and tolerance
!    - check_ier: count a check of an error code
!    - stop_ier: print the error code of a failed call and stop
!    - finite: whether a number is finite
!
program test_drq
  use sphere_meshes, only: drq_unit_sphere, drq_sphere_adap
  implicit none

  integer(8), parameter :: norder = 8, nmesh = 4, iregord = 9
!  orders of the rules for the difference kernel and for the local part
!  for the ratios 2 and 3 of the two cutoffs (the local part at delta/2
!  and delta/3); nqloc is the order of the local rule of the helpers
!  below (0: the default)
  integer(8), parameter :: nqdiff2 = 17, nqloc2 = 22
  integer(8), parameter :: nqdiff3 = 21, nqloc3 = 28
  integer(8) :: nqloc = 0
  real(8), parameter :: eps = 1.0d-10
  real(8), parameter :: tol = 2.0d-6, eta = 1.0d0, etag = 0.384d0

  integer(8) :: npatches, npts, ier, j, ntarg, np2, npt2
  integer(8) :: nchk = 0, npass = 0
  integer(8), allocatable :: norders(:), ixyzs(:), iptype(:), icomp(:)
  integer(8), allocatable :: ilevs(:), norders2(:), ixyzs2(:), iptype2(:)
  integer(8), allocatable :: icomp2(:), ilevs2(:)
  real(8), allocatable :: srcvals(:,:), srccoefs(:,:), qwts(:), sigma(:)
  real(8), allocatable :: srcvals2(:,:), srccoefs2(:,:), sigma2(:)
  real(8), allocatable :: pot(:), ex(:), targs(:,:), pot2(:), ex2(:)
  real(8), allocatable :: pot3(:), potb(:)
  real(8), allocatable :: ref(:)
  real(8) :: diam, delta, dpars(2), timeinfo(12), cen(3,2), gap, dmg
  integer(8) :: ng, ngpt
  integer(8), allocatable :: nog(:), ixg(:), ipg(:), icg(:), ilg(:)
  real(8), allocatable :: svg(:,:), scg(:,:), sgg(:), potg(:), exg(:)

  call drq_unit_sphere(norder, nmesh, npatches, npts, norders, &
       ixyzs, iptype, srcvals, qwts, diam, ier)
  if (ier /= 0) call stop_ier('drq_unit_sphere', ier)
  allocate(srccoefs(9,npts))
  call drq_srccoefs(npatches, norders, ixyzs, iptype, &
       npts, srcvals, srccoefs, ier)
  if (ier /= 0) call stop_ier('drq_srccoefs', ier)
  allocate(icomp(npatches), ilevs(npatches), sigma(npts), pot(npts))
  allocate(ex(npts), ref(npts))
  icomp = 1
  ilevs = 0
  sigma = srcvals(10,:)
  delta = eta*diam
  cen = 0
  write(*,'(a,i0,a,i0,a,es10.3,a,i0)') 'unit sphere: npatches=', npatches, &
       ' npts=', npts, ' delta=', delta, ' m=', iregord

!  on the surface
  dpars = [1.0d0, 0.0d0]
  call onsurf(dpars, ilevs, delta, 0_8, pot)
  call exact_on(1_8, npts, srcvals, cen, icomp, dpars, ex)
  call check('onsurf S', pot, ex, tol)
  dpars = [0.0d0, 1.0d0]
  call onsurf(dpars, ilevs, delta, 0_8, pot)
  call exact_on(1_8, npts, srcvals, cen, icomp, dpars, ex)
  call check('onsurf D', pot, ex, tol)
  dpars = [0.7d0, -1.3d0]
  call onsurf(dpars, ilevs, delta, 0_8, pot)
  ref = pot
  call exact_on(1_8, npts, srcvals, cen, icomp, dpars, ex)
  call check('onsurf 0.7S-1.3D', pot, ex, tol)

!  a rule of higher order for the mollified part
  call onsurf(dpars, ilevs, delta, norder+3, pot)
  call check('onsurf, nqsm = norder+3', pot, ex, tol)

!  the difference kernel: without a rule for it, ier = 34
  call drq_options(1_8, 2_8, 0.0d0)
  call drq_onsurf_guru(npatches, norders, ixyzs, iptype, npts, &
       srccoefs, srcvals, icomp, ilevs, eps, iregord, delta, nqloc, 0_8, &
       dpars, sigma, pot, timeinfo, ier)
  call check_ier('onsurf, difference kernel without a rule', ier, 34_8)
  call drq_diffker_rule(nqdiff2)
  nqloc = nqloc2
  call onsurf(dpars, ilevs, delta, 0_8, pot)
  call check('onsurf, difference kernel', pot, ex, tol)
!  ratios 1.5 and 3 of the two cutoffs
  call drq_diffker_ratio(1.5d0)
  call onsurf(dpars, ilevs, delta, 0_8, pot)
  call check('onsurf, difference kernel, ratio 1.5', pot, ex, tol)
  call drq_diffker_ratio(3.0d0)
  call drq_diffker_rule(nqdiff3)
  nqloc = nqloc3
  call onsurf(dpars, ilevs, delta, 0_8, pot)
  call check('onsurf, difference kernel, ratio 3', pot, ex, tol)
  call drq_diffker_ratio(2.0d0)
  nqloc = 0
  call drq_diffker_rule(0_8)
  call drq_options(0_8, 2_8, 0.0d0)

!  the first evaluation of 0.7S-1.3D again, after the options of the
!  difference kernel are reset
  call onsurf(dpars, ilevs, delta, 0_8, pot)
  call check('onsurf, repeat after resetting the options', pot, ref, 1.0d-9)

!  adaptive meshes: levels 0 and 1 on the two hemispheres with the
!  cutoff 2 delta of level 0
  do j = 1, npatches
     ilevs(j) = 0
     if (sum(srcvals(3,ixyzs(j):ixyzs(j+1)-1)) > 0) ilevs(j) = 1
  enddo
  call onsurf(dpars, ilevs, 2*delta, 0_8, pot)
  call check('onsurf, levels 0/1', pot, ex, tol)
!  the same with the targets in three batches after the source phase
  allocate(potb(npts))
  call l3d_dmk_set_batch(npts/3+1)
  call onsurf(dpars, ilevs, 2*delta, 0_8, potb)
  call l3d_dmk_set_batch(2000000_8)
  call check('onsurf, levels 0/1, batches vs joint', potb, pot, 1.0d-9)
  deallocate(potb)
  ilevs = 0
!  the same with the difference kernel: all levels 1 with the cutoff
!  2 delta of level 0 against levels 0 with delta, and levels 0/1
!  against the exact potentials
  call drq_options(1_8, 2_8, 0.0d0)
  call drq_diffker_rule(nqdiff2)
  nqloc = nqloc2
  call onsurf(dpars, ilevs, delta, 0_8, ref)
  ilevs = 1
  call onsurf(dpars, ilevs, 2*delta, 0_8, pot)
  call check('onsurf, difference kernel, levels 1 vs 0', pot, ref, 1.0d-8)
  do j = 1, npatches
     ilevs(j) = 0
     if (sum(srcvals(3,ixyzs(j):ixyzs(j+1)-1)) > 0) ilevs(j) = 1
  enddo
  call onsurf(dpars, ilevs, 2*delta, 0_8, pot)
  call check('onsurf, difference kernel, levels 0/1', pot, ex, tol)
  ilevs = 0
  nqloc = 0
  call drq_diffker_rule(0_8)
  call drq_options(0_8, 2_8, 0.0d0)

!  the Gaussian window (the mollified part by direct summation)
  call drq_options(0_8, 1_8, 0.0d0)
  dpars = [0.7d0, -1.3d0]
  call onsurf(dpars, ilevs, etag*diam, 0_8, pot)
  call check('onsurf, Gaussian window', pot, ex, tol)
  call drq_options(0_8, 2_8, 0.0d0)

!  off the surface, at heights -3 delta,...,3 delta
  ntarg = 4000
  allocate(targs(3,ntarg), pot2(ntarg), ex2(ntarg))
  call sph_targs(ntarg, delta, cen(:,1), targs)
  dpars = [1.0d0, 0.0d0]
  call offsurf(npatches, npts, norders, ixyzs, iptype, srccoefs, srcvals, &
       icomp, sigma, dpars, ntarg, targs, pot2)
  call exact_off(1_8, ntarg, targs, cen, dpars, ex2)
  call check('offsurf S', pot2, ex2, tol)
  dpars = [0.0d0, 1.0d0]
  call offsurf(npatches, npts, norders, ixyzs, iptype, srccoefs, srcvals, &
       icomp, sigma, dpars, ntarg, targs, pot2)
  call exact_off(1_8, ntarg, targs, cen, dpars, ex2)
  call check('offsurf D', pot2, ex2, tol)
  dpars = [0.7d0, -1.3d0]
  call offsurf(npatches, npts, norders, ixyzs, iptype, srccoefs, srcvals, &
       icomp, sigma, dpars, ntarg, targs, pot2)
  call exact_off(1_8, ntarg, targs, cen, dpars, ex2)
  call check('offsurf 0.7S-1.3D', pot2, ex2, tol)

!  adaptive meshes off the surface: all levels 1 with the cutoff
!  2 delta of level 0 against levels 0 with delta, and levels 0/1
!  against the exact potentials
  allocate(pot3(ntarg))
  ilevs = 1
  call offsurf_lev(ilevs, 2*delta, dpars, ntarg, targs, pot3)
  call check('offsurf, levels 1 vs 0', pot3, pot2, 1.0d-8)
  do j = 1, npatches
     ilevs(j) = 0
     if (sum(srcvals(3,ixyzs(j):ixyzs(j+1)-1)) > 0) ilevs(j) = 1
  enddo
  call offsurf_lev(ilevs, 2*delta, dpars, ntarg, targs, pot3)
  call check('offsurf, levels 0/1', pot3, ex2, tol)
  allocate(potb(ntarg))
  call l3d_dmk_set_batch(ntarg/3+1)
  call offsurf_lev(ilevs, 2*delta, dpars, ntarg, targs, potb)
  call l3d_dmk_set_batch(2000000_8)
  call check('offsurf, levels 0/1, batches vs joint', potb, pot3, 1.0d-9)
  deallocate(potb)
  ilevs = 0
!  the same with the difference kernel, and the ratio 3
  call drq_options(1_8, 2_8, 0.0d0)
  call drq_diffker_rule(nqdiff2)
  nqloc = nqloc2
  call offsurf(npatches, npts, norders, ixyzs, iptype, srccoefs, srcvals, &
       icomp, sigma, dpars, ntarg, targs, pot2)
  call check('offsurf, difference kernel', pot2, ex2, tol)
  ilevs = 1
  call offsurf_lev(ilevs, 2*delta, dpars, ntarg, targs, pot3)
  call check('offsurf, difference kernel, levels 1 vs 0', pot3, pot2, &
       1.0d-8)
  do j = 1, npatches
     ilevs(j) = 0
     if (sum(srcvals(3,ixyzs(j):ixyzs(j+1)-1)) > 0) ilevs(j) = 1
  enddo
  call offsurf_lev(ilevs, 2*delta, dpars, ntarg, targs, pot3)
  call check('offsurf, difference kernel, levels 0/1', pot3, ex2, tol)
  ilevs = 0
  call drq_diffker_ratio(3.0d0)
  call drq_diffker_rule(nqdiff3)
  nqloc = nqloc3
  call offsurf(npatches, npts, norders, ixyzs, iptype, srccoefs, srcvals, &
       icomp, sigma, dpars, ntarg, targs, pot2)
  call check('offsurf, difference kernel, ratio 3', pot2, ex2, tol)
  call drq_diffker_ratio(2.0d0)
  nqloc = 0
  call drq_diffker_rule(0_8)
  call drq_options(0_8, 2_8, 0.0d0)

!  an adaptive mesh of the sphere with the levels 0, 1, and 2 in bands
!  of z, the band of level 1 about one patch wide: the patches of level
!  0 near the targets of level 2 are divided twice.  The cutoff of level
!  0 is delta, as on the uniform mesh with the difference kernel.
  call drq_sphere_adap(norder, nmesh, 0.5d0*diam, ng, &
       ngpt, nog, ixg, ipg, svg, ilg, dmg, ier)
  if (ier /= 0) call stop_ier('drq_sphere_adap', ier)
  allocate(scg(9,ngpt), icg(ng), sgg(ngpt), potg(ngpt), exg(ngpt))
  call drq_srccoefs(ng, nog, ixg, ipg, ngpt, svg, scg, ier)
  if (ier /= 0) call stop_ier('drq_srccoefs', ier)
  icg = 1
  sgg = svg(10,:)
  write(*,'(a,i0,a,3(1x,i0))') 'adaptive mesh: npatches=', ng, &
       ', per level', count(ilg == 0), count(ilg == 1), count(ilg == 2)
  call drq_options(1_8, 2_8, 0.0d0)
  call drq_diffker_rule(nqdiff2)
  dpars = [0.7d0, -1.3d0]
  call drq_onsurf_guru(ng, nog, ixg, ipg, ngpt, scg, svg, icg, ilg, &
       eps, iregord, delta, nqloc2, 0_8, dpars, sgg, potg, timeinfo, ier)
  if (ier /= 0) call stop_ier('drq_onsurf_guru', ier)
  exg = (dpars(1)/3 - dpars(2)/6)*svg(1,:)
  call check('adaptive mesh, onsurf, levels 0/1/2', potg, exg, tol)
  call drq_offsurf_guru(ng, nog, ixg, ipg, ngpt, scg, svg, icg, ilg, &
       eps, iregord, delta, nqloc2, 0_8, 3_8, ntarg, targs, dpars, sgg, &
       pot3, timeinfo, ier)
  if (ier /= 0) call stop_ier('drq_offsurf_guru', ier)
  call exact_off(1_8, ntarg, targs, cen, dpars, ex2)
  call check('adaptive mesh, offsurf, levels 0/1/2', pot3, ex2, tol)
  call drq_diffker_rule(0_8)
  call drq_options(0_8, 2_8, 0.0d0)

!  two unit spheres with the gap delta/2
  gap = delta/2
  np2 = 2*npatches
  npt2 = 2*npts
  allocate(norders2(np2), ixyzs2(np2+1), iptype2(np2), icomp2(np2))
  allocate(ilevs2(np2), srcvals2(12,npt2), srccoefs2(9,npt2), sigma2(npt2))
  norders2 = norder
  iptype2 = 1
  ilevs2 = 0
  do j = 1, np2+1
     ixyzs2(j) = (j-1)*(ixyzs(2)-ixyzs(1)) + 1
  enddo
  icomp2(1:npatches) = 1
  icomp2(npatches+1:np2) = 2
  cen(:,2) = [2+gap, 0.0d0, 0.0d0]
  srcvals2(:,1:npts) = srcvals
  srcvals2(:,npts+1:npt2) = srcvals
  srcvals2(1,npts+1:npt2) = srcvals(1,:) + cen(1,2)
  call drq_srccoefs(np2, norders2, ixyzs2, iptype2, npt2, &
       srcvals2, srccoefs2, ier)
  if (ier /= 0) call stop_ier('drq_srccoefs', ier)
  sigma2(1:npts) = sigma
  sigma2(npts+1:npt2) = sigma
  write(*,'(a,es10.3)') 'two spheres: gap=', gap

  deallocate(pot, ex)
  allocate(pot(npt2), ex(npt2))
  dpars = [0.7d0, -1.3d0]
  call drq_onsurf_guru(np2, norders2, ixyzs2, iptype2, npt2, &
       srccoefs2, srcvals2, icomp2, ilevs2, eps, iregord, delta, 0_8, 0_8, &
       dpars, sigma2, pot, timeinfo, ier)
  if (ier /= 0) call stop_ier('drq_onsurf_guru', ier)
  call exact_on(2_8, npt2, srcvals2, cen, icomp2, dpars, ex)
  call check('two spheres, onsurf 0.7S-1.3D', pot, ex, tol)
  call drq_options(1_8, 2_8, 0.0d0)
  call drq_diffker_rule(nqdiff2)
  call drq_onsurf_guru(np2, norders2, ixyzs2, iptype2, npt2, &
       srccoefs2, srcvals2, icomp2, ilevs2, eps, iregord, delta, nqloc2, &
       0_8, dpars, sigma2, pot, timeinfo, ier)
  if (ier /= 0) call stop_ier('drq_onsurf_guru', ier)
  call check('two spheres, onsurf, difference kernel', pot, ex, tol)
  call drq_diffker_rule(0_8)
  call drq_options(0_8, 2_8, 0.0d0)

  call gap_targs(ntarg, gap, delta, targs)
  call offsurf(np2, npt2, norders2, ixyzs2, iptype2, srccoefs2, srcvals2, &
       icomp2, sigma2, dpars, ntarg, targs, pot2)
  call exact_off(2_8, ntarg, targs, cen, dpars, ex2)
  call check('two spheres, offsurf 0.7S-1.3D', pot2, ex2, tol)

  write(*,'(a,i0,a,i0,a)') 'test_drq: ', npass, ' of ', nchk, &
       ' checks passed'
  if (npass < nchk) stop 1

contains

  subroutine onsurf(dp, lev, del, nqsm, p)
!
!  drq_onsurf_guru on the unit sphere, with the levels lev, the cutoff
!  del of level 0, the order nqsm of the rule for the mollified part,
!  and the order nqloc of the local rule.
!
    real(8), intent(in) :: dp(2), del
    integer(8), intent(in) :: lev(*), nqsm
    real(8), intent(out) :: p(*)
    call drq_onsurf_guru(npatches, norders, ixyzs, iptype, npts, &
         srccoefs, srcvals, icomp, lev, eps, iregord, del, nqloc, &
         nqsm, dp, sigma, p, timeinfo, ier)
    if (ier /= 0) call stop_ier('drq_onsurf_guru', ier)
  end subroutine onsurf

  subroutine offsurf(np, npt, nors, ixy, ipt, scoefs, svals, icmp, sig, &
       dp, nt, tg, p)
!
!  drq_offsurf_guru on the given surface, with all levels 0, the cutoff
!  delta, and the order nqloc of the local rule.
!
    integer(8), intent(in) :: np, npt, nors(np), ixy(np+1), ipt(np)
    integer(8), intent(in) :: icmp(np), nt
    real(8), intent(in) :: scoefs(9,npt), svals(12,npt), sig(npt), dp(2)
    real(8), intent(in) :: tg(3,nt)
    real(8), intent(out) :: p(nt)
    integer(8) :: lz(np)
    lz = 0
    call drq_offsurf_guru(np, nors, ixy, ipt, npt, scoefs, svals, &
         icmp, lz, eps, iregord, delta, nqloc, 0_8, 3_8, nt, tg, dp, sig, &
         p, timeinfo, ier)
    if (ier /= 0) call stop_ier('drq_offsurf_guru', ier)
  end subroutine offsurf

  subroutine offsurf_lev(lev, del0, dp, nt, tg, p)
!
!  drq_offsurf_guru on the unit sphere, with the levels lev, the cutoff
!  del0 of level 0, and the order nqloc of the local rule.
!
    integer(8), intent(in) :: lev(*), nt
    real(8), intent(in) :: del0, dp(2), tg(3,nt)
    real(8), intent(out) :: p(nt)
    call drq_offsurf_guru(npatches, norders, ixyzs, iptype, npts, &
         srccoefs, srcvals, icomp, lev, eps, iregord, del0, nqloc, 0_8, &
         3_8, nt, tg, dp, sigma, p, timeinfo, ier)
    if (ier /= 0) call stop_ier('drq_offsurf_guru', ier)
  end subroutine offsurf_lev

  subroutine exact_on(ns, n, sv, c, icmp, dp, e)
!
!  Exact values of dp(1) S + dp(2) D at the surface nodes sv of ns
!  spheres with the centers c: the sphere of the node plus the others.
!
    integer(8), intent(in) :: ns, n, icmp(*)
    real(8), intent(in) :: sv(12,n), c(3,*), dp(2)
    real(8), intent(out) :: e(n)
    integer(8) :: i, k, kown, npl
    real(8) :: x(3), r, u
    npl = (norder+1)*(norder+2)/2
    do i = 1, n
       kown = icmp((i-1)/npl+1)
       x = sv(1:3,i)
       e(i) = 0
       do k = 1, ns
          u = x(1) - c(1,k)
          if (k == kown) then
             e(i) = e(i) + dp(1)*u/3 - dp(2)*u/6
          else
             r = sqrt(sum((x-c(:,k))**2))
             e(i) = e(i) + (dp(1)+dp(2))*u/(3*r**3)
          endif
       enddo
    enddo
  end subroutine exact_on

  subroutine exact_off(ns, n, tg, c, dp, e)
!
!  Exact values of dp(1) S + dp(2) D at the targets tg off the surfaces
!  of ns spheres with the centers c.
!
    integer(8), intent(in) :: ns, n
    real(8), intent(in) :: tg(3,n), c(3,*), dp(2)
    real(8), intent(out) :: e(n)
    integer(8) :: i, k
    real(8) :: r, u
    do i = 1, n
       e(i) = 0
       do k = 1, ns
          u = tg(1,i) - c(1,k)
          r = sqrt(sum((tg(:,i)-c(:,k))**2))
          if (r < 1) then
             e(i) = e(i) + dp(1)*u/3 - dp(2)*2*u/3
          else
             e(i) = e(i) + (dp(1)+dp(2))*u/(3*r**3)
          endif
       enddo
    enddo
  end subroutine exact_off

  subroutine sph_targs(n, del, c, tg)
!
!  n targets in Fibonacci directions about the unit sphere centered at
!  c, at the heights h = s*del, s in {+-0.001, +-0.01, +-0.1, +-0.3,
!  +-0.6, +-0.9, +-1.5, +-3}.
!
    integer(8), intent(in) :: n
    real(8), intent(in) :: del, c(3)
    real(8), intent(out) :: tg(3,n)
    real(8), parameter :: s(16) = [0.001d0, -0.001d0, 0.01d0, -0.01d0, &
         0.1d0, -0.1d0, 0.3d0, -0.3d0, 0.6d0, -0.6d0, 0.9d0, -0.9d0, &
         1.5d0, -1.5d0, 3.0d0, -3.0d0]
    real(8) :: z, phi, rho, ga, r
    integer(8) :: k
    ga = 4*atan(1.0d0)*(3-sqrt(5.0d0))
    do k = 1, n
       z = 1 - (2*k-1)/dble(n)
       rho = sqrt(1-z*z)
       phi = k*ga
       r = 1 + s(mod(k,16_8)+1)*del
       tg(:,k) = c + r*[rho*cos(phi), rho*sin(phi), z]
    enddo
  end subroutine sph_targs

  subroutine gap_targs(n, g, del, tg)
!
!  n targets near the gap of width g between the spheres:
!  x in (1-del, 1+g+del), |y|,|z| < del, without the points within
!  1e-3*del of either sphere.
!
    integer(8), intent(in) :: n
    real(8), intent(in) :: g, del
    real(8), intent(out) :: tg(3,n)
    real(8) :: q(3), r1, r2
    integer(8) :: k, m
    m = 0
    k = 0
    do while (m < n)
       k = k + 1
       q = [frac(k*0.7548776662466927d0), frac(k*0.5698402909980532d0), &
            frac(k*0.3247179572447460d0)]
       q(1) = 1 - del + q(1)*(g+2*del)
       q(2) = (2*q(2)-1)*del
       q(3) = (2*q(3)-1)*del
       r1 = sqrt(sum(q**2))
       r2 = sqrt((q(1)-2-g)**2 + q(2)**2 + q(3)**2)
       if (abs(r1-1) < 1.0d-3*del .or. abs(r2-1) < 1.0d-3*del) cycle
       m = m + 1
       tg(:,m) = q
    enddo
  end subroutine gap_targs

  real(8) function frac(x)
!
!  The fractional part of x.
!
    real(8), intent(in) :: x
    frac = x - floor(x)
  end function frac

  subroutine check(name, p, e, tl)
!
!  Count a check of p against e, which passes if
!  max|p-e|/max|e| <= tl, and print its name, error, and tolerance.
!  The error is huge(1d0) if an entry of p or e is not finite.
!
    character(*), intent(in) :: name
    real(8), intent(in) :: p(:), e(:), tl
    real(8) :: err
    logical :: ok
    err = huge(1.0d0)
    if (all(finite(p)) .and. all(finite(e))) &
         err = maxval(abs(p-e))/maxval(abs(e))
    ok = finite(err) .and. err <= tl
    nchk = nchk + 1
    if (ok) npass = npass + 1
    write(*,'(2x,2a,a,es9.2,a,es8.1,a)') name, &
         repeat(' ', max(1, 44-len(name))), 'err ', err, '  tol ', tl, &
         merge('        ', '  FAILED', ok)
  end subroutine check

  subroutine check_ier(name, ierr, iexp)
!
!  Count a check, which passes if the error code ierr of a call is
!  iexp, and print its name and the code.
!
    character(*), intent(in) :: name
    integer(8), intent(in) :: ierr, iexp
    nchk = nchk + 1
    if (ierr == iexp) npass = npass + 1
    write(*,'(2x,2a,a,i0,a,i0,2a)') name, &
         repeat(' ', max(1, 44-len(name))), 'ier ', ierr, ' (expected ', &
         iexp, ')', merge('        ', '  FAILED', ierr == iexp)
  end subroutine check_ier

  subroutine stop_ier(name, ierr)
!
!  Print the error code of a failed call and stop.
!
    character(*), intent(in) :: name
    integer(8), intent(in) :: ierr
    write(*,'(3a,i0)') 'test_drq: ', name, ' returned ier = ', ierr
    stop 2
  end subroutine stop_ier

  elemental logical function finite(x)
!
!  Whether x is finite (not NaN or infinite): its exponent bits are not
!  all ones.  The test reads the bits, so that no floating-point option
!  (such as -ffast-math) can remove it.
!
    real(8), intent(in) :: x
    finite = ibits(transfer(x, 0_8), 52, 11) /= 2047
  end function finite

end program test_drq
