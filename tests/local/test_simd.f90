!
!  This file contains the test of the SIMD kernels of the local part
!  (l3d_loc_eval with drq_set_refker(0)) against the plain Fortran loops
!  (drq_set_refker(1)), on the stellarator of the paper with patches of
!  order p = 8 (nuv = 36 x 108 intervals in the two angles), the
!  harmonic function u = exp(x/2) cos(y/2) as the density of D, and its
!  normal derivative as the density of S.
!
!  The 64 targets are surface nodes: four coincident copies of each of 8
!  nodes, which fill the SIMD target blocks, and 32 other nodes, which
!  exercise the scalar tails.  The outputs start from nonzero values,
!  and the targets are permuted.  delta is 0.4 mean patch diameters, the
!  local rule has the order 28, and the tables of the local regularized
!  kernels of order m = 11 have 24 coefficients (eps = 1e-8) or 32 or 36
!  coefficients (eps = 1e-12) on one or two intervals.  The SIMD side
!  sums tables of one interval by the per-target kernel
!  (l3d_loc_targ_cpp, with AVX2) and tables of two intervals by the box
!  kernel (l3d_loc_box_cpp).  The three orders are cases of both kernels
!  and are in the order list of l3d_loc_box, so that no case runs the
!  loops on both sides.  For S, D, and S+D:
!    - the SIMD kernels against the loops: maximum difference relative to
!      the larger of 1 and the largest output, below 5e-13;
!    - for S alone (D alone), the output of D (S) unchanged: exactly;
!    - for S+D, the outputs against those of S and D alone: below 5e-13.
!  An output that is not finite fails the check.
!
!  Run time: medium (about 2 s on one core).
!
!  Internal routines:
!    - maxdiff: max|a-b|/s, or huge(1d0) if an entry is not finite
!    - check: count a check and print its error and tolerance
!    - stop_ier: print the error code of a failed call and stop
!    - finite: whether a number is finite
!
program test_simd
  implicit none
  integer(8), parameter :: norder = 7_8, ntarg = 64_8, m = 11_8
  character(len=3), parameter :: lays(3) = ['S  ', 'D  ', 'S+D']
  integer(8) :: nuv(2), npatches, npts, nflip, ier, nnz, nord, i, mode
  integer(8) :: itab, j, ninterval
  integer(8) :: nchk = 0, npass = 0
  integer(8), allocatable :: norders(:), ixyzs(:), iptype(:), ids(:)
  real(8), allocatable :: sv(:,:), w(:), u(:), dun(:), sc(:,:), cs(:), cd(:)
  real(8), allocatable :: corners(:,:,:), cms(:,:), rads(:), radnear(:)
  real(8), allocatable :: table(:,:,:)
  real(8) :: targets(3,ntarg), sref(ntarg), dref(ntarg), svec(ntarg)
  real(8) :: dvec(ntarg), sboth(ntarg), dboth(ntarg), sseed(ntarg)
  real(8) :: dseed(ntarg)
  real(8) :: delta, rnmax, rnmean, ex, cy, sy, times(10), err, scale
  character(len=48) :: pre

  nuv = [36_8, 108_8]
  call drq_stellarator_mem(nuv, norder, npatches, npts)
  allocate(norders(npatches), ixyzs(npatches+1), iptype(npatches))
  allocate(sv(12,npts), w(npts), u(npts), dun(npts), sc(9,npts), cs(npts))
  allocate(cd(npts))
  call drq_stellarator(nuv, norder, npatches, npts, norders, ixyzs, &
       iptype, sv, w, ier)
  if (ier /= 0) call stop_ier('drq_stellarator', ier)
  call drq_interp_derivs(npatches, norders, ixyzs, iptype, npts, &
       sv, nflip, rnmax, rnmean, ier)
  if (ier /= 0) call stop_ier('drq_interp_derivs', ier)
  do i = 1, npts
     ex = exp(0.5d0*sv(1,i))
     cy = cos(0.5d0*sv(2,i))
     sy = sin(0.5d0*sv(2,i))
     u(i) = ex*cy
     dun(i) = 0.5d0*ex*(sv(10,i)*cy - sv(11,i)*sy)
  enddo
  call drq_srccoefs(npatches, norders, ixyzs, iptype, npts, sv, sc, ier)
  if (ier /= 0) call stop_ier('drq_srccoefs', ier)
  call drq_vals_to_coefs(norder, npatches, npts, ixyzs, dun, cs, ier)
  if (ier /= 0) call stop_ier('drq_vals_to_coefs', ier)
  call drq_vals_to_coefs(norder, npatches, npts, ixyzs, u, cd, ier)
  if (ier /= 0) call stop_ier('drq_vals_to_coefs', ier)
  allocate(corners(3,3,npatches), cms(3,npatches), rads(npatches))
  allocate(radnear(npatches))
  call drq_patch_corners(npatches, norders, ixyzs, iptype, npts, sv, &
       corners, ier)
  if (ier /= 0) call stop_ier('drq_patch_corners', ier)
  call drq_centroid_rads(npatches, corners, cms, rads, ier)
  if (ier /= 0) call stop_ier('drq_centroid_rads', ier)
  delta = 0.4d0*2d0*sum(rads)/dble(npatches)
  call drq_bound_rads(npatches, norders, ixyzs, iptype, npts, sc, cms, &
       rads, ier)
  if (ier /= 0) call stop_ier('drq_bound_rads', ier)
  call drq_near_rads(npatches, rads, delta, 1d0, radnear, ier)
  if (ier /= 0) call stop_ier('drq_near_rads', ier)
  allocate(ids(ntarg))
  do i = 1, ntarg
     if (i <= 32) then
        j = 1 + ((i-1)/4)*(npts-1)/7
     else
        j = 1 + (i-33)*(npts-1)/31
     endif
     targets(:,i) = sv(1:3,j)
     ids(i) = 1 + mod(17_8*(i-1), ntarg)
     sseed(i) = 0.2d0 + 0.001d0*dble(i)
     dseed(i) = -0.1d0 + 0.001d0*dble(i)
  enddo
  call drq_set_ploc(28_8)

  do itab = 1, 3
     if (itab == 1) then
        nord = 24
        call l3d_prol_seteps(1d-8)
     else if (itab == 2) then
        nord = 32
        call l3d_prol_seteps(1d-12)
     else
        nord = 36
        call l3d_prol_seteps(1d-12)
     endif
     do ninterval = 1, 2
        allocate(table(nord,ninterval,2))
        call l3d_reg_slptab(m, 1d0, nord, ninterval, table(:,:,1))
        call l3d_reg_dlptab(m, 1d0, nord, ninterval, table(:,:,2))
        do mode = 1, 3
           write(pre,'(a,i0,a,i0,2a)') 'nord = ', nord, ', nint = ', &
                ninterval, ', ', trim(lays(mode))
           sref = sseed
           dref = dseed
           times = 0d0
           call drq_set_refker(1_8)
           call l3d_loc_eval(delta, 0_8, norder, npatches, npts, ixyzs, &
                sc, cs, cd, ntarg, targets, ids, cms, radnear, table, nord, &
                ninterval, 1d0, mode, sref, dref, times, nnz, ier)
           if (ier /= 0) call stop_ier('l3d_loc_eval', ier)
           svec = sseed
           dvec = dseed
           times = 0d0
           call drq_set_refker(0_8)
           call l3d_loc_eval(delta, 0_8, norder, npatches, npts, ixyzs, &
                sc, cs, cd, ntarg, targets, ids, cms, radnear, table, nord, &
                ninterval, 1d0, mode, svec, dvec, times, nnz, ier)
           if (ier /= 0) call stop_ier('l3d_loc_eval', ier)
           scale = max(1d0, maxval(abs(sref)), maxval(abs(dref)))
           err = max(maxdiff(svec, sref, scale), maxdiff(dvec, dref, scale))
           call check(trim(pre)//': SIMD vs loops', err, 5d-13)
           if (mode == 1) then
              sboth = svec
              call check(trim(pre)//': D output unchanged', &
                   maxdiff(dvec, dseed, 1d0), 0d0)
           else if (mode == 2) then
              dboth = dvec
              call check(trim(pre)//': S output unchanged', &
                   maxdiff(svec, sseed, 1d0), 0d0)
           else
              err = max(maxdiff(svec, sboth, scale), &
                   maxdiff(dvec, dboth, scale))
              call check(trim(pre)//': vs S and D alone', err, 5d-13)
           endif
        enddo
        deallocate(table)
     enddo
  enddo
  call drq_set_ploc(0_8)

  write(*,'(a,i0,a,i0,a)') 'test_simd: ', npass, ' of ', nchk, &
       ' checks passed'
  if (npass < nchk) stop 1

contains

  real(8) function maxdiff(a, b, s)
!
!  max|a-b|/s, or huge(1d0) if an entry of a or b is not finite.
!
    real(8), intent(in) :: a(:), b(:), s
    maxdiff = huge(1d0)
    if (all(finite(a)) .and. all(finite(b))) maxdiff = maxval(abs(a-b))/s
  end function maxdiff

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

  subroutine stop_ier(name, ierr)
!
!  Print the error code of a failed call and stop.
!
    character(*), intent(in) :: name
    integer(8), intent(in) :: ierr
    write(*,'(3a,i0)') 'test_simd: ', name, ' returned ier = ', ierr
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

end program test_simd
