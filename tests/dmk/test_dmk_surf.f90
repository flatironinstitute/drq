!
!  This file contains the test of l3d_dmk_uniform, the DMK evaluation of
!  the mollified part of S for surface nodes with quadrature weights,
!  against the direct sum of the mollified kernel (l3d_moll_slp).
!
!  The 192 sources lie at quasi-random points of a perturbed sphere with
!  a smooth density; of the 160 targets, half are sources and half are
!  points of another perturbed sphere.  delta = 0.34 and eps = 1e-6.
!  The checks are
!    - the relative L2 error and the largest error relative to max|ref|,
!      below tol = 100 eps = 1e-4;
!    - with the targets in batches of 37 after one source phase, the
!      relative L2 error and max|batches - joint|/max|ref|, below tol.
!  An entry of a potential or of the direct sum that is not finite fails
!  the check.
!
!  Run time: short (well under 1 s).
!
!  Internal routines:
!    - fill_sources: sources, normals, weights, and densities
!    - fill_targets: targets on and off the source surface
!    - dense_ref: direct sum of the mollified kernel
!    - rel_l2: relative L2 error
!    - rel_max: largest difference relative to the largest reference
!    - frac: fractional part
!    - check: count a check and print its error and tolerance
!    - stop_ier: print the error code of a failed call and stop
!    - finite: whether a number is finite
!
program test_dmk_surf
  implicit none

  integer*8, parameter :: ns = 192_8, nt = 160_8, npot = nt
  integer*8 :: itargid(nt), iker, ier, i
  integer*8 :: nchk = 0, npass = 0
  real*8 :: delta, eps, tol, timeinfo(10)
  real*8 :: srcvals(12,ns), srcwts(ns), slpden(ns), dlpden(ns)
  real*8 :: targs(3,nt), pot(nt), pref(nt), pot2(nt)

  delta = 0.34d0
  eps = 1.0d-6
  tol = 100.0d0*eps
  iker = 1

  call fill_sources(ns,srcvals,srcwts,slpden,dlpden)
  call fill_targets(ns,srcvals,nt,targs)
  do i = 1,nt
     itargid(i) = i
     pot(i) = 0.0d0
  enddo

  call l3d_dmk_uniform(delta,eps,nt,targs,itargid,npot,ns, &
       srcvals,srcwts,slpden,dlpden,iker,pot,timeinfo,ier)
  if (ier.ne.0) call stop_ier('l3d_dmk_uniform',ier)

  call dense_ref(delta,eps,ns,srcvals,srcwts,slpden,nt,targs,pref)
  call check('S, relative L2 error',rel_l2(pot,pref),tol)
  call check('S, relative largest error',rel_max(pot,pref,pref),tol)

!  the same targets in batches of 37 against the saved source phase
  call l3d_dmk_set_batch(37_8)
  do i = 1,nt
     pot2(i) = 0.0d0
  enddo
  call l3d_dmk_uniform(delta,eps,nt,targs,itargid,npot,ns, &
       srcvals,srcwts,slpden,dlpden,iker,pot2,timeinfo,ier)
  call l3d_dmk_set_batch(2000000_8)
  if (ier.ne.0) call stop_ier('l3d_dmk_uniform',ier)
  call check('S, batches, relative L2 error',rel_l2(pot2,pref),tol)
  call check('S, batches vs joint',rel_max(pot2,pot,pref),tol)

  write(*,'(a,i0,a,i0,a)') 'test_dmk_surf: ', npass, ' of ', nchk, &
       ' checks passed'
  if (npass < nchk) stop 1

contains

  subroutine fill_sources(ns,srcvals,srcwts,slpden,dlpden)
!
!  ns sources at quasi-random points of a perturbed sphere, with unit
!  vectors near the normals in srcvals(10:12,:), weights, a smooth
!  density slpden, and dlpden = 0.
!
    integer*8 ns
    real*8 srcvals(12,ns),srcwts(ns),slpden(ns),dlpden(ns)
    integer*8 j,k
    real*8 pi,a,b,theta,z,rho,rad,x,y,zz,nrm

    pi = 4.0d0*datan(1.0d0)
    do j = 1,ns
       a = frac(0.7548776662466927d0*dble(j) + 0.123d0)
       b = frac(0.5698402909980532d0*dble(j) + 0.371d0)
       theta = 2.0d0*pi*a
       z = 2.0d0*b - 1.0d0
       rho = dsqrt(max(0.0d0,1.0d0-z*z))
       rad = 1.0d0 + 0.10d0*dsin(3.0d0*theta + 1.4d0*z)
       x = rad*rho*dcos(theta)
       y = rad*rho*dsin(theta)
       zz = rad*z + 0.06d0*dcos(2.0d0*theta)
       do k = 1,12
          srcvals(k,j) = 0.0d0
       enddo
       srcvals(1,j) = x
       srcvals(2,j) = y
       srcvals(3,j) = zz
       srcvals(10,j) = x + 0.05d0*dsin(theta)
       srcvals(11,j) = y + 0.04d0*dcos(theta)
       srcvals(12,j) = zz + 0.03d0*dsin(2.0d0*theta)
       nrm = dsqrt(srcvals(10,j)**2 + srcvals(11,j)**2 + &
            srcvals(12,j)**2)
       srcvals(10,j) = srcvals(10,j)/nrm
       srcvals(11,j) = srcvals(11,j)/nrm
       srcvals(12,j) = srcvals(12,j)/nrm
       srcwts(j) = 4.0d0*pi/dble(ns)* &
            (1.0d0 + 0.12d0*dsin(5.0d0*theta + z))
       slpden(j) = 0.6d0 + dsin(1.2d0*x - 0.7d0*y + 0.4d0*zz) &
            + 0.2d0*dcos(2.0d0*x + zz)
       dlpden(j) = 0.0d0
    enddo
  end subroutine fill_sources

  subroutine fill_targets(ns,srcvals,nt,targs)
!
!  nt targets: the first nt/2 are sources, the others quasi-random
!  points of another perturbed sphere.
!
    integer*8 ns,nt
    real*8 srcvals(12,ns),targs(3,nt)
    integer*8 i,j
    real*8 pi,a,b,theta,z,rho,rad

    pi = 4.0d0*datan(1.0d0)
    do i = 1,nt
       if (i.le.nt/2) then
          j = 1 + mod(13*i-1,ns)
          targs(1,i) = srcvals(1,j)
          targs(2,i) = srcvals(2,j)
          targs(3,i) = srcvals(3,j)
       else
          a = frac(0.3819660112501051d0*dble(i) + 0.211d0)
          b = frac(0.6180339887498949d0*dble(i) + 0.477d0)
          theta = 2.0d0*pi*a
          z = 2.0d0*b - 1.0d0
          rho = dsqrt(max(0.0d0,1.0d0-z*z))
          rad = 1.05d0 + 0.08d0*dcos(4.0d0*theta - z)
          targs(1,i) = rad*rho*dcos(theta) + 0.03d0
          targs(2,i) = rad*rho*dsin(theta) - 0.02d0
          targs(3,i) = rad*z + 0.04d0*dsin(3.0d0*theta)
       endif
    enddo
  end subroutine fill_targets

  subroutine dense_ref(delta,eps,ns,srcvals,srcwts,slpden, &
       nt,targs,pref)
!
!  Direct sum of the mollified kernel of S with the cutoff delta.
!
    integer*8 ns,nt
    real*8 delta,eps,srcvals(12,ns),srcwts(ns),slpden(ns)
    real*8 targs(3,nt),pref(nt)
    integer*8 i,j
    real*8 dx,dy,dz,r,val

    call l3d_prol_seteps(eps)
    do i = 1,nt
       pref(i) = 0.0d0
       do j = 1,ns
          dx = targs(1,i)-srcvals(1,j)
          dy = targs(2,i)-srcvals(2,j)
          dz = targs(3,i)-srcvals(3,j)
          r = dsqrt(dx*dx + dy*dy + dz*dz)
          call l3d_moll_slp(r,delta,val)
          pref(i) = pref(i) + srcwts(j)*slpden(j)*val
       enddo
    enddo
  end subroutine dense_ref

  real*8 function rel_l2(a, ref)
!
!  The relative L2 error of a against ref, or huge(1d0) if an entry of a
!  or ref is not finite.
!
    real*8, intent(in) :: a(:), ref(:)
    rel_l2 = huge(1.0d0)
    if (all(finite(a)) .and. all(finite(ref))) &
         rel_l2 = dsqrt(sum((a-ref)**2)/max(1.0d-300,sum(ref**2)))
  end function rel_l2

  real*8 function rel_max(a, b, ref)
!
!  max|a-b|/max|ref|, or huge(1d0) if an entry of a, b, or ref is not
!  finite.
!
    real*8, intent(in) :: a(:), b(:), ref(:)
    rel_max = huge(1.0d0)
    if (all(finite(a)) .and. all(finite(b)) .and. all(finite(ref))) &
         rel_max = maxval(dabs(a-b))/maxval(dabs(ref))
  end function rel_max

  real*8 function frac(x)
!
!  The fractional part of x.
!
    real*8 x
    frac = x - floor(x)
  end function frac

  subroutine check(name, err, tol)
!
!  Count a check, which passes if err is finite and err <= tol, and
!  print its name, error, and tolerance.
!
    character(*), intent(in) :: name
    real*8, intent(in) :: err, tol
    logical :: ok
    ok = finite(err) .and. err <= tol
    nchk = nchk + 1
    if (ok) npass = npass + 1
    write(*,'(2x,2a,a,es9.2,a,es8.1,a)') name, &
         repeat(' ', max(1, 36-len(name))), 'err ', err, '  tol ', tol, &
         merge('        ', '  FAILED', ok)
  end subroutine check

  subroutine stop_ier(name, ierr)
!
!  Print the error code of a failed call and stop.
!
    character(*), intent(in) :: name
    integer*8, intent(in) :: ierr
    write(*,'(3a,i0)') 'test_dmk_surf: ', name, ' returned ier = ', ierr
    stop 2
  end subroutine stop_ier

  elemental logical function finite(x)
!
!  Whether x is finite (not NaN or infinite): its exponent bits are not
!  all ones.  The test reads the bits, so that no floating-point option
!  (such as -ffast-math) can remove it.
!
    real*8, intent(in) :: x
    finite = ibits(transfer(x, 0_8), 52, 11) /= 2047
  end function finite

end program test_dmk_surf
