!
!  This file contains the test of DMK for the mollified part on point
!  sets: l3d_dmk_uniform_pts, with one cutoff delta for all sources, and
!  l3d_dmk_adaptive_pts, with the cutoff delta0/2**k of each source
!  (k = 0, 1, 2 in three slabs of x), against the direct sums of the
!  mollified kernels (l3d_moll_slp, l3d_moll_dlp).
!
!  The sources lie on a perturbed sphere, at quasi-random positions,
!  with smooth charges (S), dipoles (D), or both (S+D).  The targets are
!  the sources, points near them along the normals, or points of another
!  perturbed sphere (mixed).  Eight cases with one cutoff and three with
!  adaptive cutoffs vary the numbers of points (96 to 1400), the cutoff,
!  and eps (1e-4 to 1e-8).  For each case and kernel:
!    - the relative L2 error against the direct sum, below tol = 100 eps;
!    - with the targets in three batches after one source phase, the
!      relative L2 error, below tol, and max|batches - joint|/max|ref|,
!      below max(1e-12, 10 eps).
!  An entry of a potential or of the direct sum that is not finite fails
!  the check.
!
!  Run time: long (about 13 s on one core).
!
!  Internal routines:
!    - run_case: one case with one cutoff
!    - run_adapt: one case with adaptive cutoffs
!    - fill_sources: sources, normals, charges, and dipoles
!    - fill_targets: targets for the three kinds of cases
!    - setup_root: center and size of the root box
!    - dense_ref: direct sum of the mollified kernels with one cutoff
!    - rel_l2: relative L2 error
!    - rel_max: largest difference relative to the largest reference
!    - frac: fractional part
!    - check: count a check and print its error and tolerance
!    - stop_ier: print the error code of a failed call and stop
!    - finite: whether a number is finite
!
program test_dmk
  implicit none

  integer :: nchk = 0, npass = 0

  call run_case('small-boundary', 96, 96, 0.52d0, 1.0d-4, 1)
  call run_case('small-off', 128, 160, 0.46d0, 1.0d-6, 2)
  call run_case('root-only-mixed', 180, 140, 0.90d0, 1.0d-5, 3)
  call run_case('strict-eps-mixed', 240, 260, 0.38d0, 1.0d-8, 3)
  call run_case('medium-boundary', 420, 420, 0.30d0, 1.0d-5, 1)
  call run_case('deep-delta-off', 360, 300, 0.11d0, 1.0d-6, 2)
  call run_case('medium-off', 640, 520, 0.24d0, 1.0d-6, 2)
  call run_case('large-mixed', 1400, 1100, 0.20d0, 1.0d-5, 3)
  call run_adapt('adaptive-boundary', 900, 700, 0.40d0, 1.0d-6, 1)
  call run_adapt('adaptive-off', 1200, 1000, 0.30d0, 1.0d-8, 2)
  call run_adapt('adaptive-mixed', 1400, 1100, 0.36d0, 1.0d-6, 3)

  write(*,'(a,i0,a,i0,a)') 'test_dmk: ', npass, ' of ', nchk, &
       ' checks passed'
  if (npass < nchk) stop 1

contains

  subroutine run_case(label, ns, nt, delta, eps, imode)
!
!  One case of l3d_dmk_uniform_pts with the cutoff delta: ns sources,
!  nt targets of the kind imode (1: the sources, 2: near the sources,
!  3: mixed), for S, D, and S+D, joint and in batches, against the
!  direct sum.
!
    character(len=*), intent(in) :: label
    integer, intent(in) :: ns, nt, imode
    real(8), intent(in) :: delta, eps

    integer, parameter :: nd = 1, dim = 3
    character(len=3), parameter :: kers(3) = ['S  ', 'D  ', 'S+D']
    integer :: iker, ifcharge, ifdipole, nbase, ier
    real(8) :: cen0(3), bs0, rpars(10), tinfo(10), tol, rel, relb, difb
    real(8), allocatable :: sources(:,:), targ(:,:), rnormal(:,:)
    real(8), allocatable :: charge(:,:), dipstr(:,:)
    real(8), allocatable :: ref(:,:), pot(:,:), potb(:,:)
    character(len=48) :: pre

    allocate(sources(3,ns), targ(3,nt), rnormal(3,ns))
    allocate(charge(1,ns), dipstr(1,ns))
    allocate(ref(1,nt), pot(1,nt), potb(1,nt))

    call fill_sources(ns, sources, rnormal, charge, dipstr)
    call fill_targets(nt, ns, sources, rnormal, delta, imode, targ)
    call setup_root(ns, sources, nt, targ, delta, cen0, bs0, nbase)
    write(*,'(2a,i0,a,i0,a,es9.2,a,es8.1,a,i0)') label, ': ns=', ns, &
         ' nt=', nt, ' delta=', delta, ' eps=', eps, ' nbase=', nbase

    rpars = 0.0d0
    tol = 100.0d0*eps

    do iker = 1,3
       ifcharge = 0
       ifdipole = 0
       if (iker .ne. 2) ifcharge = 1
       if (iker .ne. 1) ifdipole = 1
       pre = label//', '//trim(kers(iker))

       call dense_ref(eps, delta, iker, ns, sources, rnormal, charge, &
            dipstr, nt, targ, ref)

       pot = 0.0d0
       tinfo = 0.0d0
       ier = 0
       call l3d_dmk_uniform_pts(nd, dim, eps, 1, rpars, ns, &
            sources, ifcharge, charge, ifdipole, rnormal, dipstr, &
            nt, targ, cen0, bs0, nbase, delta, pot, tinfo, ier)
       if (ier .ne. 0) call stop_ier('l3d_dmk_uniform_pts', ier)
       rel = rel_l2(nt, pot, ref)
       call check(trim(pre)//': vs direct sum', rel, tol)

!  the same targets in batches against the saved source phase, with
!  the neighbor-completed source tree
       potb = 0.0d0
       call l3d_dmk_set_batch(int(max(1,nt/3),8))
       call l3d_dmk_uniform_pts(nd, dim, eps, 1, rpars, ns, &
            sources, ifcharge, charge, ifdipole, rnormal, dipstr, &
            nt, targ, cen0, bs0, nbase, delta, potb, tinfo, ier)
       call l3d_dmk_set_batch(2000000_8)
       if (ier .ne. 0) call stop_ier('l3d_dmk_uniform_pts', ier)
       relb = rel_l2(nt, potb, ref)
       difb = rel_max(nt, potb, pot, ref)
       call check(trim(pre)//': batches vs direct sum', relb, tol)
       call check(trim(pre)//': batches vs joint', difb, &
            max(1.0d-12, 10.0d0*eps))
    enddo

    deallocate(sources, targ, rnormal, charge, dipstr)
    deallocate(ref, pot, potb)
  end subroutine run_case

  subroutine run_adapt(label, ns, nt, delta0, eps, imode)
!
!  As run_case for l3d_dmk_adaptive_pts: source j has the cutoff
!  delta0/2**ksrc(j), with ksrc = 0, 1, 2 for x < -0.35, x < 0.35, and
!  x >= 0.35.
!
    character(len=*), intent(in) :: label
    integer, intent(in) :: ns, nt, imode
    real(8), intent(in) :: delta0, eps

    integer, parameter :: nd = 1, dim = 3
    character(len=3), parameter :: kers(3) = ['S  ', 'D  ', 'S+D']
    integer :: iker, ifcharge, ifdipole, nbase, ier, j, i
    integer, allocatable :: ksrc(:)
    real(8) :: cen0(3), bs0, rpars(10), tinfo(10), tol, rel, relb, difb
    real(8) :: dx, dy, dz, r, val, dot, dj
    real(8), allocatable :: sources(:,:), targ(:,:), rnormal(:,:)
    real(8), allocatable :: charge(:,:), dipstr(:,:)
    real(8), allocatable :: ref(:,:), pot(:,:), potb(:,:)
    character(len=48) :: pre

    allocate(sources(3,ns), targ(3,nt), rnormal(3,ns), ksrc(ns))
    allocate(charge(1,ns), dipstr(1,ns))
    allocate(ref(1,nt), pot(1,nt), potb(1,nt))

    call fill_sources(ns, sources, rnormal, charge, dipstr)
    call fill_targets(nt, ns, sources, rnormal, delta0/4, imode, targ)
    call setup_root(ns, sources, nt, targ, delta0, cen0, bs0, nbase)
    do j = 1,ns
       ksrc(j) = 0
       if (sources(1,j) .ge. -0.35d0) ksrc(j) = 1
       if (sources(1,j) .ge. 0.35d0) ksrc(j) = 2
    enddo
    write(*,'(2a,i0,a,i0,a,es9.2,a,es8.1,a,i0)') label, ': ns=', ns, &
         ' nt=', nt, ' delta0=', delta0, ' eps=', eps, ' nbase=', nbase

    rpars = 0.0d0
    tol = 100.0d0*eps
    call l3d_prol_seteps(eps)

    do iker = 1,3
       ifcharge = 0
       ifdipole = 0
       if (iker .ne. 2) ifcharge = 1
       if (iker .ne. 1) ifdipole = 1
       pre = label//', '//trim(kers(iker))

       ref = 0.0d0
       do i = 1,nt
          do j = 1,ns
             dj = delta0/2.0d0**ksrc(j)
             dx = targ(1,i) - sources(1,j)
             dy = targ(2,i) - sources(2,j)
             dz = targ(3,i) - sources(3,j)
             r = dsqrt(dx*dx + dy*dy + dz*dz)
             if (iker .ne. 2) then
                call l3d_moll_slp(r, dj, val)
                ref(1,i) = ref(1,i) + charge(1,j)*val
             endif
             if (iker .ne. 1) then
                call l3d_moll_dlp(r, dj, val)
                dot = dx*rnormal(1,j) + dy*rnormal(2,j) + dz*rnormal(3,j)
                ref(1,i) = ref(1,i) + dipstr(1,j)*dot*val
             endif
          enddo
       enddo

       pot = 0.0d0
       call l3d_dmk_adaptive_pts(nd, dim, eps, 1, rpars, ns, &
            sources, ifcharge, charge, ifdipole, rnormal, dipstr, &
            ksrc, nt, targ, cen0, bs0, nbase, pot, tinfo, ier)
       if (ier .ne. 0) call stop_ier('l3d_dmk_adaptive_pts', ier)
       rel = rel_l2(nt, pot, ref)
       call check(trim(pre)//': vs direct sum', rel, tol)

       potb = 0.0d0
       call l3d_dmk_set_batch(int(max(1,nt/3),8))
       call l3d_dmk_adaptive_pts(nd, dim, eps, 1, rpars, ns, &
            sources, ifcharge, charge, ifdipole, rnormal, dipstr, &
            ksrc, nt, targ, cen0, bs0, nbase, potb, tinfo, ier)
       call l3d_dmk_set_batch(2000000_8)
       if (ier .ne. 0) call stop_ier('l3d_dmk_adaptive_pts', ier)
       relb = rel_l2(nt, potb, ref)
       difb = rel_max(nt, potb, pot, ref)
       call check(trim(pre)//': batches vs direct sum', relb, tol)
       call check(trim(pre)//': batches vs joint', difb, &
            max(1.0d-12, 10.0d0*eps))
    enddo

    deallocate(sources, targ, rnormal, ksrc, charge, dipstr)
    deallocate(ref, pot, potb)
  end subroutine run_adapt

  subroutine fill_sources(ns, sources, rnormal, charge, dipstr)
!
!  ns sources at quasi-random points of a perturbed sphere, with unit
!  vectors rnormal near the normals, and smooth charges and dipole
!  strengths times quadrature-like weights.
!
    integer, intent(in) :: ns
    real(8), intent(out) :: sources(3,ns), rnormal(3,ns)
    real(8), intent(out) :: charge(1,ns), dipstr(1,ns)

    integer :: j
    real(8) :: pi, a, b, theta, z, rho, rad, x, y, rr
    real(8) :: w, slpden, dlpden, nrm

    pi = 4.0d0*datan(1.0d0)
    do j = 1,ns
       a = frac(0.7548776662466927d0*dble(j) + 0.123d0)
       b = frac(0.5698402909980532d0*dble(j) + 0.371d0)
       theta = 2.0d0*pi*a
       z = 2.0d0*b - 1.0d0
       rho = dsqrt(max(0.0d0, 1.0d0 - z*z))
       rad = 1.0d0 + 0.12d0*dsin(3.0d0*theta + 1.7d0*z)
       x = rad*rho*dcos(theta)
       y = rad*rho*dsin(theta)
       rr = rad*z + 0.08d0*dcos(2.0d0*theta)

       sources(1,j) = x
       sources(2,j) = y
       sources(3,j) = rr

       rnormal(1,j) = x + 0.11d0*dsin(theta + rr)
       rnormal(2,j) = y + 0.07d0*dcos(2.0d0*theta - rr)
       rnormal(3,j) = rr + 0.09d0*dsin(theta - y)
       nrm = dsqrt(rnormal(1,j)**2 + rnormal(2,j)**2 + &
            rnormal(3,j)**2)
       rnormal(:,j) = rnormal(:,j)/nrm

       w = 4.0d0*pi/dble(ns)*(1.0d0 + 0.18d0*dsin(5.0d0*theta + z))
       slpden = 0.7d0 + dsin(1.3d0*x - 0.8d0*y + 0.5d0*rr) &
            + 0.25d0*dcos(2.0d0*x + rr)
       dlpden = -0.4d0 + dcos(1.1d0*x + 1.5d0*y - 0.9d0*rr) &
            + 0.35d0*dsin(theta + 2.0d0*rr)

       charge(1,j) = w*slpden
       dipstr(1,j) = -w*dlpden
    enddo
  end subroutine fill_sources

  subroutine fill_targets(nt, ns, sources, rnormal, delta, imode, targ)
!
!  nt targets: for imode = 1 the sources, for imode = 2 points at
!  distances of about 0.2 delta from the sources, mostly along rnormal,
!  and for imode = 3 quasi-random points of another perturbed sphere.
!
    integer, intent(in) :: nt, ns, imode
    real(8), intent(in) :: sources(3,ns), rnormal(3,ns), delta
    real(8), intent(out) :: targ(3,nt)

    integer :: i, j
    real(8) :: pi, a, b, theta, z, rho, rad, shift

    pi = 4.0d0*datan(1.0d0)
    do i = 1,nt
       j = 1 + mod(37*i - 1, ns)
       if (imode .eq. 1) then
          targ(:,i) = sources(:,j)
       else if (imode .eq. 2) then
          shift = 0.19d0*delta*(1.0d0 + 0.2d0*dsin(dble(i)))
          targ(:,i) = sources(:,j) + shift*rnormal(:,j)
          targ(1,i) = targ(1,i) + 0.031d0*delta*dsin(0.7d0*dble(i))
          targ(2,i) = targ(2,i) + 0.027d0*delta*dcos(0.5d0*dble(i))
          targ(3,i) = targ(3,i) + 0.019d0*delta*dsin(0.3d0*dble(i))
       else
          a = frac(0.3819660112501051d0*dble(i) + 0.211d0)
          b = frac(0.6180339887498949d0*dble(i) + 0.477d0)
          theta = 2.0d0*pi*a
          z = 2.0d0*b - 1.0d0
          rho = dsqrt(max(0.0d0, 1.0d0 - z*z))
          rad = 1.05d0 + 0.09d0*dcos(4.0d0*theta - z)
          targ(1,i) = rad*rho*dcos(theta) + 0.08d0
          targ(2,i) = rad*rho*dsin(theta) - 0.05d0
          targ(3,i) = rad*z + 0.04d0*dsin(3.0d0*theta)
       endif
    enddo
  end subroutine fill_targets

  subroutine setup_root(ns, sources, nt, targ, delta, cen0, bs0, nbase)
!
!  The root box of DMK: center cen0 of the bounding box of the points,
!  and size bs0 = delta*2**nbase, the smallest such size larger than
!  the bounding box with a small margin.
!
    integer, intent(in) :: ns, nt
    real(8), intent(in) :: sources(3,ns), targ(3,nt), delta
    real(8), intent(out) :: cen0(3), bs0
    integer, intent(out) :: nbase

    integer :: i, j, k
    real(8) :: bmin(3), bmax(3), span, margin

    bmin = 1.0d300
    bmax = -1.0d300
    do j = 1,ns
       do k = 1,3
          bmin(k) = min(bmin(k), sources(k,j))
          bmax(k) = max(bmax(k), sources(k,j))
       enddo
    enddo
    do i = 1,nt
       do k = 1,3
          bmin(k) = min(bmin(k), targ(k,i))
          bmax(k) = max(bmax(k), targ(k,i))
       enddo
    enddo

    span = 0.0d0
    do k = 1,3
       span = max(span, bmax(k)-bmin(k))
    enddo
    margin = max(1.0d-10*max(1.0d0, span), 1.0d-8*delta)
    span = span + 2.0d0*margin
    bs0 = delta
    nbase = 0
    do while (bs0 .le. span)
       bs0 = 2.0d0*bs0
       nbase = nbase + 1
    enddo
    cen0 = 0.5d0*(bmin+bmax)
  end subroutine setup_root

  subroutine dense_ref(eps, delta, iker, ns, sources, rnormal, charge, &
       dipstr, nt, targ, pot)
!
!  Direct sum of the mollified kernels with the cutoff delta: charges
!  for iker = 1, dipoles for iker = 2, both for iker = 3.
!
    integer, intent(in) :: iker, ns, nt
    real(8), intent(in) :: eps, delta
    real(8), intent(in) :: sources(3,ns), rnormal(3,ns)
    real(8), intent(in) :: charge(1,ns), dipstr(1,ns), targ(3,nt)
    real(8), intent(out) :: pot(1,nt)

    integer :: i, j
    real(8) :: dx, dy, dz, r, val, dot

    call l3d_prol_seteps(eps)
    pot = 0.0d0
    do i = 1,nt
       do j = 1,ns
          dx = targ(1,i) - sources(1,j)
          dy = targ(2,i) - sources(2,j)
          dz = targ(3,i) - sources(3,j)
          r = dsqrt(dx*dx + dy*dy + dz*dz)
          if (iker .ne. 2) then
             call l3d_moll_slp(r, delta, val)
             pot(1,i) = pot(1,i) + charge(1,j)*val
          endif
          if (iker .ne. 1) then
             call l3d_moll_dlp(r, delta, val)
             dot = dx*rnormal(1,j) + dy*rnormal(2,j) + dz*rnormal(3,j)
             pot(1,i) = pot(1,i) + dipstr(1,j)*dot*val
          endif
       enddo
    enddo
  end subroutine dense_ref

  real(8) function rel_l2(nt, pot, ref)
!
!  The relative L2 error of pot against ref, or huge(1d0) if an entry of
!  pot or ref is not finite.
!
    integer, intent(in) :: nt
    real(8), intent(in) :: pot(1,nt), ref(1,nt)

    integer :: i
    real(8) :: num, den, err

    rel_l2 = huge(1.0d0)
    if (.not. (all(finite(pot)) .and. all(finite(ref)))) return
    num = 0.0d0
    den = 0.0d0
    do i = 1,nt
       err = pot(1,i) - ref(1,i)
       num = num + err*err
       den = den + ref(1,i)*ref(1,i)
    enddo
    rel_l2 = dsqrt(num/max(den, 1.0d-300))
  end function rel_l2

  real(8) function rel_max(nt, a, b, ref)
!
!  max|a-b|/max|ref|, or huge(1d0) if an entry of a, b, or ref is not
!  finite.
!
    integer, intent(in) :: nt
    real(8), intent(in) :: a(1,nt), b(1,nt), ref(1,nt)
    rel_max = huge(1.0d0)
    if (all(finite(a)) .and. all(finite(b)) .and. all(finite(ref))) &
         rel_max = maxval(abs(a-b))/maxval(abs(ref))
  end function rel_max

  real(8) function frac(x)
!
!  The fractional part of x >= 0.
!
    real(8), intent(in) :: x
    frac = x - dble(int(x))
  end function frac

  subroutine check(name, err, tol)
!
!  Count a check, which passes if err is finite and err <= tol, and
!  print its name, error, and tolerance.
!
    character(*), intent(in) :: name
    real(8), intent(in) :: err, tol
    logical :: ok
    ok = finite(err) .and. err <= tol
    nchk = nchk + 1
    if (ok) npass = npass + 1
    write(*,'(2x,2a,a,es9.2,a,es8.1,a)') name, &
         repeat(' ', max(1, 46-len(name))), 'err ', err, '  tol ', tol, &
         merge('        ', '  FAILED', ok)
  end subroutine check

  subroutine stop_ier(name, ier)
!
!  Print the error code of a failed call and stop.
!
    character(*), intent(in) :: name
    integer, intent(in) :: ier
    write(*,'(3a,i0)') 'test_dmk: ', name, ' returned ier = ', ier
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

end program test_dmk
