!
!  This file contains the test of the sparse matrices of the local parts
!  and of the difference kernels (drq_nearquad_mem,
!  drq_nearquad) and of the evaluation with them
!  (drq_lpcomp), on the unit sphere with the density sigma = n_1,
!  for which S = u/3 and D = -u/6 (principal value) at the surface,
!  u = x_1.
!
!  The patches have order p = 6, eps = 1e-6, and the other parameters
!  are those of drq_params.  For S, D, and 0.7S-1.3D,
!  drq_lpcomp is compared with drq_onsurf_guru, to rounding error
!  (max|pot-ref|/max|ref| below 1e-12), and with the exact values, to
!  the accuracy of the method (below 1e-4; the error is about 5e-5 for D
!  on this mesh).  The cases are the uniform mesh with and without the
!  difference kernel (ifdiff = 1 or 0), the levels 0 and 1 on the two
!  hemispheres (without the difference kernel, the targets near the
!  equator then have patches finer than the level at which they are
!  regularized), and an adaptive mesh with the levels 0, 1, and 2 in
!  bands of z, where the patches of level 0 near the targets of level 2
!  are divided twice.  An entry of pot or ref that is not finite fails
!  the check.  The matrix routines must return ier = 34 for the
!  difference kernels with ifdiff = 0 on a mesh of one level and for two
!  components, and ier = 44 for a wrong number of pairs.
!
!  Run time: medium (about 8 s on one core).
!
!  Internal routines:
!    - build_mats: the sparse matrices of the local parts and of the
!        difference kernels
!    - compare: drq_lpcomp against drq_onsurf_guru and the exact
!        values
!    - relerr: max|a-b|/max|b|, or huge(1d0) if an entry is not finite
!    - check: count a check and print its error and tolerance
!    - check_ier: count a check of an error code
!    - stop_ier: print the error code of a failed call and stop
!    - finite: whether a number is finite
!
program test_drq_near
  use sphere_meshes, only: drq_unit_sphere, drq_sphere_adap
  implicit none

  integer(8), parameter :: p = 6, nmesh = 6
  real(8), parameter :: eps = 1.0d-6, tolref = 1.0d-12, tolex = 1.0d-4

  integer(8) :: npatches, npts, ier, norder, npols, k, j
  integer(8) :: m, ifdiff, nqloc, nqsm, nqdiff
  integer(8) :: nnzl, nnzd, nquadl, nquadd
  integer(8) :: nchk = 0, npass = 0
  integer(8), allocatable :: norders(:), ixyzs(:), iptype(:), icomp(:)
  integer(8), allocatable :: ilevs(:)
  integer(8), allocatable :: row_ptrl(:), col_indl(:), iquadl(:)
  integer(8), allocatable :: row_ptrd(:), col_indd(:), iquadd(:)
  real(8), allocatable :: srcvals(:,:), srccoefs(:,:), qwts(:), sigma(:)
  real(8), allocatable :: wnearl(:), wneard(:), pot(:), ref(:), ex(:)
  real(8) :: diam, eta, delta, dpars(2,3), ti(12), tl(3), dmg
  integer(8) :: ng, ngpt
  integer(8), allocatable :: nog(:), ixg(:), ipg(:), ilg(:)
  real(8), allocatable :: svg(:,:)
  character(len=9), parameter :: ops(3) = ['S        ', 'D        ', &
       '0.7S-1.3D']

  norder = p - 1
  npols = p*(p+1)/2
  call drq_unit_sphere(norder, nmesh, npatches, npts, norders, &
       ixyzs, iptype, srcvals, qwts, diam, ier)
  if (ier /= 0) call stop_ier('drq_unit_sphere', ier)
  allocate(srccoefs(9,npts))
  call drq_srccoefs(npatches, norders, ixyzs, iptype, &
       npts, srcvals, srccoefs, ier)
  if (ier /= 0) call stop_ier('drq_srccoefs', ier)
  allocate(icomp(npatches), ilevs(npatches), sigma(npts))
  allocate(pot(npts), ref(npts), ex(npts))
  icomp = 1
  ilevs = 0
  sigma = srcvals(10,:)
  dpars(:,1) = [1.0d0, 0.0d0]
  dpars(:,2) = [0.0d0, 1.0d0]
  dpars(:,3) = [0.7d0, -1.3d0]
  call drq_params(p, eps, m, eta, ifdiff, nqloc, nqsm, nqdiff)
  delta = eta*diam
  write(*,'(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0)') 'unit sphere: npatches=', &
       npatches, ' npts=', npts, ' p=', p, ' m=', m, ' nqloc=', nqloc, &
       ' nqdiff=', nqdiff

!  with the difference kernel, as in drq_params
  call drq_options(ifdiff, 2_8, 0.0d0)
  call drq_diffker_rule(nqdiff)
  do k = 1, 3
     call build_mats(1_8, dpars(:,k))
     call compare(dpars(:,k), 'ifdiff=1, '//trim(ops(k)))
  enddo

!  without the difference kernel: the local regularized kernels at delta
  call drq_options(0_8, 2_8, 0.0d0)
  call drq_diffker_rule(0_8)
  do k = 1, 3
     call build_mats(0_8, dpars(:,k))
     call compare(dpars(:,k), 'ifdiff=0, '//trim(ops(k)))
  enddo

!  levels 0 and 1 with the cutoff 2 delta of level 0, with and without
!  the difference kernel
  do j = 1, npatches
     if (sum(srcvals(3,ixyzs(j):ixyzs(j+1)-1)) > 0) ilevs(j) = 1
  enddo
  delta = 2*delta
  call build_mats(0_8, dpars(:,3))
  call compare(dpars(:,3), 'levels 0/1, ifdiff=0, '//trim(ops(3)))
  call drq_options(ifdiff, 2_8, 0.0d0)
  call drq_diffker_rule(nqdiff)
  call build_mats(1_8, dpars(:,3))
  call compare(dpars(:,3), 'levels 0/1, ifdiff=1, '//trim(ops(3)))
  ilevs = 0
  delta = delta/2
  call drq_options(0_8, 2_8, 0.0d0)
  call drq_diffker_rule(0_8)

!  error codes: the difference kernels with ifdiff = 0 and all levels 0,
!  a wrong number of pairs, and two components
  call drq_nearquad_mem(2_8, npatches, norders, ixyzs, iptype, &
       npts, srccoefs, srcvals, icomp, ilevs, delta, nqdiff, nnzd, ier)
  call check_ier('difference kernels, ifdiff=0, levels 0', ier, 34_8)
  call drq_nearquad(1_8, npatches, norders, ixyzs, iptype, npts, &
       srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqloc, dpars(:,1), &
       nnzl-1, row_ptrl, col_indl, iquadl, (nnzl-1)*npols, wnearl, ier)
  call check_ier('local parts, wrong number of pairs', ier, 44_8)
  icomp(1) = 2
  call drq_nearquad_mem(1_8, npatches, norders, ixyzs, iptype, &
       npts, srccoefs, srcvals, icomp, ilevs, delta, nqloc, nnzl, ier)
  call check_ier('local parts, two components', ier, 34_8)
  icomp(1) = 1

!  the adaptive mesh, with the cutoff delta of level 0 as on the uniform
!  mesh
  call drq_sphere_adap(norder, nmesh, 0.5d0*diam, &
       ng, ngpt, nog, ixg, ipg, svg, ilg, dmg, ier)
  if (ier /= 0) call stop_ier('drq_sphere_adap', ier)
  npatches = ng
  npts = ngpt
  call move_alloc(nog, norders)
  call move_alloc(ixg, ixyzs)
  call move_alloc(ipg, iptype)
  call move_alloc(svg, srcvals)
  call move_alloc(ilg, ilevs)
  deallocate(srccoefs, icomp, sigma, pot, ref, ex)
  allocate(srccoefs(9,npts), icomp(npatches), sigma(npts))
  allocate(pot(npts), ref(npts), ex(npts))
  call drq_srccoefs(npatches, norders, ixyzs, iptype, &
       npts, srcvals, srccoefs, ier)
  if (ier /= 0) call stop_ier('drq_srccoefs', ier)
  icomp = 1
  sigma = srcvals(10,:)
  write(*,'(a,i0,a,3(1x,i0))') 'adaptive mesh: npatches=', npatches, &
       ', per level', count(ilevs == 0), count(ilevs == 1), &
       count(ilevs == 2)
  call drq_options(ifdiff, 2_8, 0.0d0)
  call drq_diffker_rule(nqdiff)
  call build_mats(1_8, dpars(:,3))
  call compare(dpars(:,3), 'adaptive mesh, ifdiff=1, '//trim(ops(3)))

  write(*,'(a,i0,a,i0,a)') 'test_drq_near: ', npass, ' of ', nchk, &
       ' checks passed'
  if (npass < nchk) stop 1

contains

  subroutine build_mats(idf, dp)
!
!  The sparse matrices of the local parts and, with the difference
!  kernel between delta and delta/2 (idf = 1) or with nonzero levels,
!  of the difference kernels, for dp(1) S + dp(2) D.  The rule of the
!  difference kernels has the order nqdiff with idf = 1 and nqsm
!  otherwise, as in drq_onsurf_guru.
!
    integer(8), intent(in) :: idf
    real(8), intent(in) :: dp(2)
    integer(8) :: idiff, nqd
    idiff = 0
    if (idf == 1 .or. any(ilevs > 0)) idiff = 1
    nqd = nqsm
    if (idf == 1) nqd = nqdiff
    if (allocated(row_ptrl)) deallocate(row_ptrl, col_indl, iquadl, wnearl)
    if (allocated(row_ptrd)) deallocate(row_ptrd, col_indd, iquadd, wneard)
    call drq_nearquad_mem(1_8, npatches, norders, ixyzs, iptype, &
         npts, srccoefs, srcvals, icomp, ilevs, delta, nqloc, nnzl, ier)
    if (ier /= 0) call stop_ier('drq_nearquad_mem', ier)
    nquadl = nnzl*npols
    allocate(row_ptrl(npts+1), col_indl(nnzl), iquadl(nnzl+1))
    allocate(wnearl(nquadl))
    call drq_nearquad(1_8, npatches, norders, ixyzs, iptype, &
         npts, srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqloc, dp, &
         nnzl, row_ptrl, col_indl, iquadl, nquadl, wnearl, ier)
    if (ier /= 0) call stop_ier('drq_nearquad', ier)
    nnzd = 0
    if (idiff == 1) then
       call drq_nearquad_mem(2_8, npatches, norders, ixyzs, &
            iptype, npts, srccoefs, srcvals, icomp, ilevs, delta, nqd, &
            nnzd, ier)
       if (ier /= 0) call stop_ier('drq_nearquad_mem', ier)
    endif
    nquadd = nnzd*npols
    allocate(row_ptrd(npts+1), col_indd(max(nnzd,1_8)))
    allocate(iquadd(nnzd+1), wneard(max(nquadd,1_8)))
    if (idiff == 1) then
       call drq_nearquad(2_8, npatches, norders, ixyzs, iptype, &
            npts, srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqd, &
            dp, nnzd, row_ptrd, col_indd, iquadd, nquadd, wneard, ier)
       if (ier /= 0) call stop_ier('drq_nearquad', ier)
    endif
    write(*,'(a,i0,a,f6.2,a,f6.2,a)') 'matrices, ifdiff=', idf, &
         ': pairs per target', dble(nnzl)/npts, ' (local parts),', &
         dble(nnzd)/npts, ' (difference kernels)'
  end subroutine build_mats

  subroutine compare(dp, label)
!
!  drq_lpcomp against drq_onsurf_guru and against the exact values.
!
    real(8), intent(in) :: dp(2)
    character(*), intent(in) :: label
    call drq_onsurf_guru(npatches, norders, ixyzs, iptype, npts, &
         srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqloc, nqsm, &
         dp, sigma, ref, ti, ier)
    if (ier /= 0) call stop_ier('drq_onsurf_guru', ier)
    call drq_lpcomp(npatches, norders, ixyzs, iptype, npts, &
         srccoefs, srcvals, icomp, ilevs, eps, delta, nqsm, dp, nnzl, &
         row_ptrl, col_indl, iquadl, nquadl, wnearl, nnzd, row_ptrd, &
         col_indd, iquadd, nquadd, wneard, sigma, pot, tl, ier)
    if (ier /= 0) call stop_ier('drq_lpcomp', ier)
    ex = dp(1)*srcvals(1,:)/3 - dp(2)*srcvals(1,:)/6
    call check(label//', vs onsurf', relerr(pot, ref), tolref)
    call check(label//', vs exact', relerr(pot, ex), tolex)
  end subroutine compare

  real(8) function relerr(a, b)
!
!  max|a-b|/max|b|, or huge(1d0) if an entry of a or b is not finite.
!
    real(8), intent(in) :: a(:), b(:)
    relerr = huge(1.0d0)
    if (all(finite(a)) .and. all(finite(b))) &
         relerr = maxval(abs(a-b))/maxval(abs(b))
  end function relerr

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
         repeat(' ', max(1, 50-len(name))), 'err ', err, '  tol ', tol, &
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
         repeat(' ', max(1, 50-len(name))), 'ier ', ierr, ' (expected ', &
         iexp, ')', merge('        ', '  FAILED', ierr == iexp)
  end subroutine check_ier

  subroutine stop_ier(name, ierr)
!
!  Print the error code of a failed call and stop.
!
    character(*), intent(in) :: name
    integer(8), intent(in) :: ierr
    write(*,'(3a,i0)') 'test_drq_near: ', name, ' returned ier = ', &
         ierr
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

end program test_drq_near
