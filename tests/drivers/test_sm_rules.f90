!
!  This file contains the test of the rules for the mollified part in
!  drq_onsurf_guru, on the unit sphere with the density sigma = x_1, for
!  which S = x_1/3 and D = -x_1/6 (principal value) at the surface.
!
!  The patches have order p = 12 (norder = 11), m = 13, eps = 1e-12, the
!  prolate bandlimit c = 31.179, delta = 0.384 patch diameters, and the
!  local rule has the order 28.  The rule for the mollified part has the
!  order nqsm = 12 (the surface nodes), 20 (a VR rule), or 22 (Stroud's
!  conical product rule).  The errors are relative L2 errors over the
!  surface nodes:
!
!    - against the exact values, for S and D: below 1e-7 for nqsm = 20
!      and below 1e-8 for nqsm = 22;
!    - the errors for nqsm = 20 and 22 against that for nqsm = 12: their
!      ratio below 1e-2, so that the test resolves the error of the
!      surface nodes;
!    - nqsm = 20 against nqsm = 22, for S and D: below 1e-7;
!    - S with all levels 1 and the cutoff 2 delta of level 0 against S
!      with all levels 0 and delta, both with nqsm = 22: below 1e-9.
!
!  The potentials must be finite, and the time of the mollified part
!  must be positive and at most the total time.
!
!  Run time: medium (about 9 s on one core).
!
!  Internal routines:
!    - relative_l2: relative L2 error over the surface nodes
!    - check: count a check and print its error and tolerance
!    - stop_ier: print the error code of a failed call and stop
!    - finite: whether a number is finite
!
program test_sm_rules
  use sphere_meshes, only: drq_unit_sphere
  implicit none

  integer(8), parameter :: norder = 11_8, nmesh = 4_8, iregord = 13_8
  integer(8), parameter :: nqloc = 28_8
  integer(8), parameter :: nqs(3) = [12_8, 20_8, 22_8]
  real(8), parameter :: eps = 1.0d-12, cband = 31.179d0
  real(8), parameter :: accuracy(2) = [1.0d-7, 1.0d-8]
  character(len=1), parameter :: lnames(2) = ['S', 'D']
  integer(8) :: npatches, npts, ier, layer, rule
  integer(8) :: nchk = 0, npass = 0
  integer(8), allocatable :: orders(:), offsets(:), types(:)
  integer(8), allocatable :: icomp(:), levels(:)
  real(8), allocatable :: surface(:,:), coefs(:,:), weights(:), density(:)
  real(8), allocatable :: potentials(:,:,:), exact(:), adaptive(:)
  real(8) :: diameter, delta, dpars(2), timeinfo(12)
  real(8) :: errors(2,3), errlev
  character(len=40) :: name

  call drq_unit_sphere(norder, nmesh, npatches, npts, &
       orders, offsets, types, surface, weights, diameter, ier)
  if (ier /= 0) call stop_ier('drq_unit_sphere', ier)
  allocate(coefs(9,npts))
  call drq_srccoefs(npatches, orders, offsets, types, &
       npts, surface, coefs, ier)
  if (ier /= 0) call stop_ier('drq_srccoefs', ier)
  allocate(density(npts), potentials(npts,2,3), exact(npts), adaptive(npts))
  allocate(icomp(npatches), levels(npatches))
  icomp = 1_8
  levels = 0_8
  density = surface(1,:)
  delta = 0.384d0 * diameter
  call drq_options(0_8, 2_8, cband)

!  S and D for the three rules, with the same geometry, targets, density,
!  and local rule
  do rule = 1_8, size(nqs, kind=8)
     do layer = 1_8, 2_8
        dpars = 0.0d0
        dpars(layer) = 1.0d0
        call drq_onsurf_guru(npatches, orders, offsets, types, npts, &
             coefs, surface, icomp, levels, eps, iregord, delta, nqloc, &
             nqs(rule), dpars, density, potentials(:,layer,rule), &
             timeinfo, ier)
        if (ier /= 0) call stop_ier('drq_onsurf_guru', ier)
        if (.not. all(finite(potentials(:,layer,rule)))) then
           write(*,'(a)') 'test_sm_rules: potentials not finite'
           stop 2
        endif
        if (timeinfo(2) <= 0.0d0 .or. timeinfo(1) < timeinfo(2)) then
           write(*,'(a)') 'test_sm_rules: time of the mollified part ' &
                //'out of range'
           stop 2
        endif
        exact = density/3.0d0
        if (layer == 2_8) exact = -density/6.0d0
        errors(layer,rule) = relative_l2(potentials(:,layer,rule), exact)
     enddo
  enddo

!  each operator separately, so that a cancellation between S and D
!  cannot hide an error of either
  do rule = 2_8, 3_8
     do layer = 1_8, 2_8
        write(name,'(2a,i0)') lnames(layer), ', nqsm = ', nqs(rule)
        call check(trim(name), errors(layer,rule), accuracy(rule-1_8))
     enddo
  enddo
  do layer = 1_8, 2_8
     write(name,'(2a)') lnames(layer), ', nqsm = 20, 22 vs 12 (ratio)'
     call check(trim(name), maxval(errors(layer,2:3))/errors(layer,1), &
          1.0d-2)
  enddo
  do layer = 1_8, 2_8
     write(name,'(2a)') lnames(layer), ', nqsm = 20 vs 22'
     call check(trim(name), relative_l2(potentials(:,layer,2), &
          potentials(:,layer,3)), maxval(accuracy))
  enddo

!  all levels 1 with the cutoff 2 delta of level 0 against the uniform
!  evaluation, both with nqsm = 22
  levels = 1_8
  dpars = [1.0d0, 0.0d0]
  call drq_onsurf_guru(npatches, orders, offsets, types, npts, &
       coefs, surface, icomp, levels, eps, iregord, 2.0d0*delta, nqloc, &
       nqs(3), dpars, density, adaptive, timeinfo, ier)
  if (ier /= 0) call stop_ier('drq_onsurf_guru', ier)
  errlev = relative_l2(adaptive, potentials(:,1,3))
  call check('S, levels 1 vs 0, nqsm = 22', errlev, 1.0d-9)
  call drq_options(0_8, 2_8, 0.0d0)

  write(*,'(a,i0,a,i0,a)') 'test_sm_rules: ', npass, ' of ', nchk, &
       ' checks passed'
  if (npass < nchk) stop 1

contains

  real(8) function relative_l2(values, reference)
!
!  The relative L2 error of values against reference over the surface
!  nodes, with the quadrature weights of the nodes, or huge(1d0) if an
!  entry of values or reference is not finite.
!
    real(8), intent(in) :: values(:), reference(:)
    relative_l2 = huge(1.0d0)
    if (all(finite(values)) .and. all(finite(reference))) &
         relative_l2 = sqrt(sum(weights*(values-reference)**2) / &
         max(sum(weights*reference**2), 1.0d-300))
  end function relative_l2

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
         repeat(' ', max(1, 44-len(name))), 'err ', err, '  tol ', tol, &
         merge('        ', '  FAILED', ok)
  end subroutine check

  subroutine stop_ier(name, ierr)
!
!  Print the error code of a failed call and stop.
!
    character(*), intent(in) :: name
    integer(8), intent(in) :: ierr
    write(*,'(3a,i0)') 'test_sm_rules: ', name, ' returned ier = ', ierr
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

end program test_sm_rules
