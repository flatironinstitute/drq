!
!  This file contains the test of the tables of the difference kernels
!  (l3d_diffker_slptab, l3d_diffker_dlptab) for the prolate window, the
!  ratios rho = 2, 1.5, 3, 4 of the two cutoffs, and eps = 1e-4, 1e-6,
!  1e-8, 1e-9, 1e-10, 1e-11, 1e-12.
!
!  The tables are piecewise polynomials in u = t**2.  They are evaluated
!  by Horner's rule in the interval variable, as the kernels evaluate
!  them, and compared with the formulas of the difference kernels of S,
!  (R(t)-R(rho*t))/t, and of D (l3d_diffker_slp, l3d_diffker_dlp) at
!  50001 points of [0.01/rho**2,1).  Near u = 0 the formulas lose digits
!  by cancellation and are not used as the reference.  The error of each
!  kernel is the maximum error relative to its maximum; for each rho and
!  eps, the larger of the two errors must be below eps/2, and a value of
!  a table or a formula that is not finite fails the check.  The kernels
!  of D jump at u = 1/rho**2 and u = 1 by amounts proportional to the
!  window value at 1, about eps times its value at 0, which bounds their
!  table error below by a small multiple of eps.
!
!  Run time: short (about 0.8 s on one core).
!
!  Internal routines:
!    - horner: value of a polynomial in x
!    - check: count a check and print its error and tolerance
!    - finite: whether a number is finite
!
program test_diffker
  implicit none
  real(8), parameter :: epss(7) = [1d-4, 1d-6, 1d-8, 1d-9, 1d-10, 1d-11, &
       1d-12]
  real(8), parameter :: rhos(4) = [2d0, 1.5d0, 3d0, 4d0]
  integer(8), parameter :: npt = 50001
  integer(8) :: nord, nint, i, k, iint, j, nbad
  integer(8) :: nchk = 0, npass = 0
  real(8) :: eps, u, x, vs, vd, fs, fd, es, ed, fsmax, fdmax, uscal, rho
  real(8) :: umin, err
  real(8), allocatable :: ts(:,:), td(:,:)
  character(len=64) :: name

  do j = 1, size(rhos)
     rho = rhos(j)
     umin = 1.0d-2/rho**2
     call l3d_diffker_setrho(rho)
     do k = 1, size(epss)
        eps = epss(k)
        call l3d_diffker_tabpars(eps, 1.0d0, nord, nint)
        allocate(ts(nord,nint), td(nord,nint))
        call l3d_diffker_slptab(1.0d0, nord, nint, ts)
        call l3d_diffker_dlptab(1.0d0, nord, nint, td)
        es = 0
        ed = 0
        fsmax = 0
        fdmax = 0
        nbad = 0
        do i = 0, npt-1
           u = umin + (1.0d0 - umin)*dble(i)/dble(npt)
           uscal = u*dble(nint)
           iint = min(int(uscal, 8) + 1, nint)
           x = 2.0d0*(uscal - dble(iint-1)) - 1.0d0
           vs = horner(ts(:,iint), nord, x)
           vd = horner(td(:,iint), nord, x)
           call l3d_diffker_slp(u, fs)
           call l3d_diffker_dlp(u, fd)
           es = max(es, abs(vs-fs))
           ed = max(ed, abs(vd-fd))
           fsmax = max(fsmax, abs(fs))
           fdmax = max(fdmax, abs(fd))
           if (.not. all(finite([vs, vd, fs, fd]))) nbad = nbad + 1
        enddo
        es = es/fsmax
        ed = ed/fdmax
        err = max(es, ed)
        if (nbad > 0) err = huge(1.0d0)
        write(name,'(a,f3.1,a,es7.1,a,i0,a,i0)') 'rho = ', rho, &
             ', eps = ', eps, ', nord = ', nord, ', nint = ', nint
        call check(trim(name), err, 0.5d0*eps)
        deallocate(ts, td)
     enddo
  enddo
  call l3d_diffker_setrho(2.0d0)

  write(*,'(a,i0,a,i0,a)') 'test_diffker: ', npass, ' of ', nchk, &
       ' checks passed'
  if (npass < nchk) stop 1

contains

  real(8) function horner(c, n, x)
!
!  The polynomial c(1) + c(2) x + ... + c(n) x**(n-1).
!
    integer(8) :: n, j
    real(8) :: c(n), x
    horner = c(n)
    do j = n-1, 1, -1
       horner = horner*x + c(j)
    enddo
  end function horner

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
         repeat(' ', max(1, 48-len(name))), 'err ', err, '  tol ', tol, &
         merge('        ', '  FAILED', ok)
  end subroutine check

  elemental logical function finite(x)
!
!  Whether x is finite (not NaN or infinite): its exponent bits are not
!  all ones.  The test reads the bits, so that no floating-point option
!  (such as -ffast-math) can remove it.
!
    real(8), intent(in) :: x
    finite = ibits(transfer(x, 0_8), 52, 11) /= 2047
  end function finite

end program test_diffker
