!
!  This file contains the test of the triangle rules of the local part
!  (drq_tri_rule_mem, drq_tri_rule), the Vioreanu-Rokhlin (VR) rules up
!  to the order 21 and Stroud's conical product rule above it, and of the
!  values of a patch at the nodes of such a rule (drq_oversample).
!
!  For the rules of the orders p = 1, 4, 14, 21 (VR) and 22, 28, 36
!  (conical product rule):
!    - p(p+1)/2 or p**2 nodes, all in the triangle, and positive
!      weights: no violations;
!    - the sum of the weights against 1/2: error below 2e-14;
!    - for p <= 21, the nodes and weights against those of
!      drq_vr_nodes_wts: equal;
!    - the integrals of the monomials u**a v**b, a+b <= d, against
!      a! b!/(a+b+2)!, with d = p-1 for the VR rules and d = 2p-2 for the
!      conical product rules: relative error below 3e-12.
!  A quadratic patch, the paraboloid z = (x**2+y**2)/4 over the triangle
!  given at the 6 VR nodes of order 3, with the density
!  1 + 2x - 3y + xy, is evaluated at the nodes of the rules of the orders
!  20 and 22: the points, the unit normals, the area elements, and the
!  density against the exact values, error below 5e-13.  A node, weight,
!  or value that is not finite fails the check.
!
!  Run time: short (well under 1 s).
!
!  Internal routines:
!    - check_patch: the values of the quadratic patch at the nodes
!    - check: count a check and print its error and tolerance
!    - stop_ier: print the error code of a failed call and stop
!    - finite: whether a number is finite
!
program test_rules
  implicit none
  integer(8), parameter :: orders(7) = [0_8,3_8,13_8,20_8,21_8,27_8,35_8]
  integer(8) :: norder, nquad, nexp, nbad, ier, icase, a, b, degree
  integer(8) :: nchk = 0, npass = 0
  real(8), allocatable :: uvs(:,:), wts(:), vr_uvs(:,:), vr_wts(:)
  real(8) :: moment, reference, relerr, errmax, err
  character(len=48) :: name

  do icase = 1, size(orders)
    norder = orders(icase)
    call drq_tri_rule_mem(norder, nquad, ier)
    if (ier /= 0) call stop_ier('drq_tri_rule_mem', ier)
    if (norder <= 20) then
      nexp = (norder+1)*(norder+2)/2
    else
      nexp = (norder+1)**2
    endif
    allocate(uvs(2,nquad), wts(nquad))
    call drq_tri_rule(norder, nquad, uvs, wts, ier)
    if (ier /= 0) call stop_ier('drq_tri_rule', ier)
    nbad = count(wts <= 0d0) + count(uvs(1,:) < 0d0 .or. uvs(2,:) < 0d0 &
         .or. sum(uvs, dim=1) > 1d0)
    nbad = nbad + count(.not. finite(wts)) + count(.not. finite(uvs))
    if (nquad /= nexp) nbad = nbad + 1
    write(name,'(a,i0,a,i0,a)') 'p = ', norder+1, ': n = ', nquad, &
         ', nodes in triangle, w > 0'
    call check(trim(name), dble(nbad), 0d0)
    write(name,'(a,i0,a)') 'p = ', norder+1, ': sum of the weights'
    call check(trim(name), abs(sum(wts)-0.5d0), 2d-14)

    if (norder <= 20) then
      allocate(vr_uvs(2,nquad), vr_wts(nquad))
      call drq_vr_nodes_wts(norder, nquad, vr_uvs, vr_wts)
      write(name,'(a,i0,a)') 'p = ', norder+1, ': VR nodes and weights'
      err = max(maxval(abs(uvs-vr_uvs)), maxval(abs(wts-vr_wts)))
      if (.not. (all(finite(uvs)) .and. all(finite(vr_uvs)) .and. &
           all(finite(wts)) .and. all(finite(vr_wts)))) err = huge(1d0)
      call check(trim(name), err, 0d0)
      deallocate(vr_uvs, vr_wts)
      degree = norder
    else
!  the Duffy Jacobian raises the degree in x by one, so that the
!  conical product rule with n-point Gauss rules integrates every
!  monomial of total degree at most 2n-2 exactly
      degree = 2*norder
    endif
    errmax = 0d0
    do a = 0, degree
      do b = 0, degree-a
        moment = sum(wts*uvs(1,:)**a*uvs(2,:)**b)
        reference = exp(log_gamma(dble(a+1)) + log_gamma(dble(b+1)) &
             - log_gamma(dble(a+b+3)))
        relerr = abs(moment-reference)/reference
        if (.not. finite(relerr)) relerr = huge(1d0)
        errmax = max(errmax, relerr)
      enddo
    enddo
    write(name,'(a,i0,a,i0)') 'p = ', norder+1, ': monomials to degree ', &
         degree
    call check(trim(name), errmax, 3d-12)
    deallocate(uvs, wts)
  enddo
  call check_patch()

  write(*,'(a,i0,a,i0,a)') 'test_rules: ', npass, ' of ', nchk, &
       ' checks passed'
  if (npass < nchk) stop 1

contains

  subroutine check_patch()
!
!  The quadratic patch z = (x**2+y**2)/4 with the density
!  1 + 2x - 3y + xy at the nodes of the rules of the orders 20 and 22,
!  against the exact points, unit normals, area elements, and density.
!
    integer(8), parameter :: norder = 2_8, npols = 6_8, npatches = 1_8
    integer(8), parameter :: qorders(2) = [19_8, 21_8]
    integer(8) :: norders(1), ixyzs(2), iptype(1), nquad, ier, i, iq
    real(8) :: uv(2,npols), w(npols), sv(12,npols), sig(npols)
    real(8) :: sc(9,npols), dc(npols), x, y, z, jac, err
    real(8), allocatable :: uq(:,:), wq(:), svq(:,:), qw(:), dq(:)
    character(len=48) :: name
    norders = norder
    ixyzs = [1_8, npols+1]
    iptype = 1_8
    call drq_vr_nodes_wts(norder, npols, uv, w)
    sv = 0d0
    do i = 1, npols
      x = uv(1,i)
      y = uv(2,i)
      sv(1:3,i) = [x, y, 0.25d0*(x*x+y*y)]
      sv(4:6,i) = [1d0, 0d0, 0.5d0*x]
      sv(7:9,i) = [0d0, 1d0, 0.5d0*y]
      jac = sqrt(1d0+0.25d0*(x*x+y*y))
      sv(10:12,i) = [-0.5d0*x, -0.5d0*y, 1d0]/jac
      sig(i) = 1d0 + 2d0*x - 3d0*y + x*y
    enddo
    call drq_srccoefs(npatches, norders, ixyzs, iptype, npols, sv, sc, ier)
    if (ier /= 0) call stop_ier('drq_srccoefs', ier)
    call drq_vals_to_coefs(norder, npatches, npols, ixyzs, sig, dc, ier)
    if (ier /= 0) call stop_ier('drq_vals_to_coefs', ier)
    do iq = 1, size(qorders)
      call drq_tri_rule_mem(qorders(iq), nquad, ier)
      if (ier /= 0) call stop_ier('drq_tri_rule_mem', ier)
      allocate(uq(2,nquad), wq(nquad), svq(12,nquad), qw(nquad), dq(nquad))
      call drq_tri_rule(qorders(iq), nquad, uq, wq, ier)
      if (ier /= 0) call stop_ier('drq_tri_rule', ier)
      call drq_oversample(norder, npatches, npols, ixyzs, sc, dc, &
           qorders(iq), nquad, svq, qw, dq, ier)
      if (ier /= 0) call stop_ier('drq_oversample', ier)
      err = 0d0
      do i = 1, nquad
        x = uq(1,i)
        y = uq(2,i)
        z = 0.25d0*(x*x+y*y)
        jac = sqrt(1d0+0.25d0*(x*x+y*y))
        err = max(err, maxval(abs(svq(1:3,i)-[x,y,z])))
        err = max(err, maxval(abs(svq(10:12,i)-[-0.5d0*x,-0.5d0*y,1d0]/jac)))
        err = max(err, abs(qw(i)/wq(i)-jac))
        err = max(err, abs(dq(i)-(1d0+2d0*x-3d0*y+x*y)))
      enddo
      if (.not. (all(finite(uq)) .and. all(finite(wq)) .and. &
           all(finite(svq)) .and. all(finite(qw)) .and. all(finite(dq)))) &
           err = huge(1d0)
      write(name,'(a,i0)') 'quadratic patch on the rule of order ', &
           qorders(iq)+1
      call check(trim(name), err, 5d-13)
      deallocate(uq, wq, svq, qw, dq)
    enddo
  end subroutine check_patch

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
    write(*,'(3a,i0)') 'test_rules: ', name, ' returned ier = ', ierr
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

end program test_rules
