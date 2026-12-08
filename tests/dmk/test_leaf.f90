!
!  This file contains the test of l3d_dmk_leaf_eval, which evaluates a
!  local expansion of DMK (a tensor-product Chebyshev series on a box)
!  at the targets of a leaf box, against the full evaluation
!  (pdmk_ortho_evalt_3d), and of the truncation order of
!  l3d_dmk_cube_order.
!
!  The coefficients c(i,j,k) are random numbers in [-1,1] (with a fixed
!  seed) times rho**(i+j+k-3), with rho = 0.35 (fast decay), 0.7 (slow
!  decay), or 1 (no decay).  The boxes have 1 to 30000 random targets,
!  so that the boxes with many targets are split down several levels.
!  The checks are
!    - the largest error divided by sum|c|, below eps (1e-8 for the fast
!      decay, 1e-10 for the slow decay, 1e-4 without decay), since
!      l3d_dmk_leaf_eval has the tolerance eps*sum|c|; a value of either
!      evaluation that is not finite fails the check;
!    - for the fast decay, the order m after truncation below the order
!      n of the series; the printed error is max(0, m-n+1).
!
!  Run time: short (well under 1 s).
!
!  Internal routines:
!    - run_case: one series on one box
!    - check: count a check and print its error and tolerance
!    - finite: whether a number is finite
!
program test_leaf
  implicit none
  integer :: nchk = 0, npass = 0
  integer :: nseed, i
  integer, allocatable :: seed(:)

  call random_seed(size=nseed)
  allocate(seed(nseed))
  seed = [(20261208 + 7919*i, i = 1, nseed)]
  call random_seed(put=seed)

  call run_case('decaying, many targets', 24, 0.35d0, 20000, 1.0d-8)
  call run_case('decaying, few targets', 24, 0.35d0, 300, 1.0d-8)
  call run_case('slow decay, many targets', 29, 0.7d0, 30000, 1.0d-10)
  call run_case('no decay, many targets', 14, 1.0d0, 5000, 1.0d-4)
  call run_case('one target', 26, 0.35d0, 1, 1.0d-8)

  write(*,'(a,i0,a,i0,a)') 'test_leaf: ', npass, ' of ', nchk, &
       ' checks passed'
  if (npass < nchk) stop 1

contains

  subroutine run_case(name, n, rho, nt, eps)
!
!  A series of order n with the decay rho on a box with nt random
!  targets, evaluated with the tolerance eps*sum|c|.
!
    character(*), intent(in) :: name
    integer, intent(in) :: n, nt
    real(8), intent(in) :: rho, eps
    real(8), allocatable :: c(:,:,:), targ(:,:), p0(:), p1(:)
    real(8) :: cen(3), bsize, tol, err, csum
    integer :: i, j, k, m
    character(len=48) :: lab

    allocate(c(n,n,n), targ(3,nt), p0(nt), p1(nt))
    call random_number(c)
    do k = 1, n
       do j = 1, n
          do i = 1, n
             c(i,j,k) = (2*c(i,j,k) - 1)*rho**(i+j+k-3)
          end do
       end do
    end do
    cen = [0.3d0, -0.2d0, 0.1d0]
    bsize = 1.7d0
    call random_number(targ)
    do i = 1, nt
       targ(:,i) = cen + (targ(:,i) - 0.5d0)*bsize
    end do
    csum = sum(abs(c))
    tol = eps*csum

    p0 = 0
    call pdmk_ortho_evalt_3d(1, n, c, nt, targ, cen, 2/bsize, p0)
    p1 = 0
    call l3d_dmk_leaf_eval(n, c, cen, bsize, tol, nt, targ, p1)
    err = huge(1.0d0)
    if (all(finite(p0)) .and. all(finite(p1))) &
         err = maxval(abs(p1 - p0))/csum
    call l3d_dmk_cube_order(n, c, tol, m)

    call check(name, err, eps)
    if (rho <= 0.4d0) then
       write(lab,'(2a,i0,a,i0)') name, ': order ', n, ' -> ', m
       call check(trim(lab), dble(max(0, m-n+1)), 0.0d0)
    endif
    deallocate(c, targ, p0, p1)
  end subroutine run_case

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

end program test_leaf
