!
!  This file contains the test of the tables of the local regularized
!  kernels on the surface and of the window (l3d_reg_slptab,
!  l3d_reg_dlptab, l3d_prol_wintab, l3d_prol_dwintab), for the prolate
!  window, eps = 1e-4, 1e-6, 1e-8, 1e-9, 1e-10, 1e-12, and the
!  regularization orders m = 7, 9, 11, 13, at the orders that
!  l3d_reg_tabpars selects for smax = 1.
!
!  The tables are polynomials in u = t**2 on [0,1].  They are evaluated
!  by Horner's rule, as the kernels evaluate them, and compared with the
!  formulas (l3d_reg_slp, l3d_reg_dlp, and l3d_prol_win, l3d_prol_dwin
!  for W(t) and W'(t)/t) at 20000 points of [0,1).  The error of each
!  function is the maximum error relative to its maximum; for each eps
!  and m, the largest of the four errors must be below eps/2, and a
!  value of a table or a formula that is not finite fails the check.
!  The kernels and the window vanish for u >= 1, and the kernel of D
!  jumps there; the tables interpolate the limit from the left.
!
!  Run time: short (about 0.5 s on one core).
!
!  Internal routines:
!    - horner: value of a polynomial in x
!    - check: count a check and print its error and tolerance
!    - finite: whether a number is finite
!
program test_reg_tables
  implicit none
  real(8), parameter :: epss(6) = [1d-4, 1d-6, 1d-8, 1d-9, 1d-10, 1d-12]
  integer(8), parameter :: ms(4) = [7_8, 9_8, 11_8, 13_8]
  integer(8), parameter :: npt = 20000
  integer(8) :: nord, nint, i, k, j, m, nbad
  integer(8) :: nchk = 0, npass = 0
  real(8) :: eps, u, x, f(4), v(4), e(4), fmax(4), err
  real(8), allocatable :: ts(:), td(:), tw(:), twp(:)
  character(len=40) :: name

  do k = 1, size(epss)
     eps = epss(k)
     call l3d_prol_seteps(eps)
     do j = 1, size(ms)
        m = ms(j)
        call l3d_reg_tabpars(eps, m, 1.0d0, nord, nint)
        allocate(ts(nord), td(nord), tw(nord), twp(nord))
        call l3d_prol_wintab(nord, 1_8, tw)
        call l3d_prol_dwintab(nord, 1_8, twp)
        call l3d_reg_slptab(m, 1.0d0, nord, 1_8, ts)
        call l3d_reg_dlptab(m, 1.0d0, nord, 1_8, td)
        e = 0
        fmax = 0
        nbad = 0
        do i = 0, npt-1
           u = dble(i)/dble(npt)
           x = 2.0d0*u - 1.0d0
           call l3d_reg_slp(m, u, f(1))
           call l3d_reg_dlp(m, u, f(2))
           call l3d_prol_win(sqrt(u), f(3))
           call l3d_prol_dwin(sqrt(u), f(4))
           v(1) = horner(ts, nord, x)
           v(2) = horner(td, nord, x)
           v(3) = horner(tw, nord, x)
           v(4) = horner(twp, nord, x)
           e = max(e, abs(v-f))
           fmax = max(fmax, abs(f))
           if (.not. (all(finite(v)) .and. all(finite(f)))) nbad = nbad + 1
        enddo
        e = e/fmax
        err = maxval(e)
        if (nbad > 0) err = huge(1.0d0)
        write(name,'(a,es7.1,a,i0,a,i0)') 'eps = ', eps, ', m = ', m, &
             ', nord = ', nord
        call check(trim(name), err, 0.5d0*eps)
        deallocate(ts, td, tw, twp)
     enddo
  enddo

  write(*,'(a,i0,a,i0,a)') 'test_reg_tables: ', npass, ' of ', nchk, &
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
         repeat(' ', max(1, 44-len(name))), 'err ', err, '  tol ', tol, &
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

end program test_reg_tables
