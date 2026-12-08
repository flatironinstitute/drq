!
!  Example: the Laplace single and double layer potentials of a smooth
!  density on the unit sphere, on and off the surface, compared with
!  their exact values.
!
!  The density is the harmonic polynomial u(x) = x_1**3 - 3 x_1 x_2**2,
!  homogeneous of degree l = 3, restricted to the sphere.  With r = |x|,
!
!    on the sphere:  S[u] = u/7,          D[u] = -u/14 (principal value),
!    inside:         S[u] = u(x)/7,       D[u] = -4 u(x)/7,
!    outside:        S[u] = u(x)/(7 r**7), D[u] = 3 u(x)/(7 r**7).
!
!  The mesh has 12*na**2 triangular patches of order norder (node order
!  p = norder+1).  drq_onsurf and drq_offsurf choose every
!  parameter from the tolerance eps.
!
!  Build and run with "make example".
!
program drq_example
  implicit none
  integer(8), parameter :: norder = 7, na = 8, ndir = 50, nrad = 6
  real(8), parameter :: eps = 1.0d-8
  real(8), parameter :: radii(nrad) = [0.5d0, 0.9d0, 0.99d0, 1.01d0, &
       1.1d0, 2.0d0]
  integer(8) :: npatches, npts, ntarg, ier, i, j, k
  integer(8), allocatable :: norders(:), ixyzs(:), iptype(:), icomp(:)
  integer(8), allocatable :: ilevs(:)
  real(8), allocatable :: srcvals(:,:), srccoefs(:,:), qwts(:), sigma(:)
  real(8), allocatable :: pot(:), ex(:), targs(:,:), exs(:), exd(:)
  real(8) :: c0(3), dpars(2), x(3), r, u, fs, fd, t0, t1
  real(8) :: errs, errd
  real(8), external :: drq_wtime

  call drq_sphere_mem(1.0d0, na, norder, npatches, npts)
  allocate(norders(npatches), ixyzs(npatches+1), iptype(npatches))
  allocate(icomp(npatches), ilevs(npatches))
  allocate(srcvals(12,npts), srccoefs(9,npts), qwts(npts))
  allocate(sigma(npts), pot(npts), ex(npts))
  c0 = 0
  call drq_sphere(1.0d0, na, c0, norder, npatches, npts, norders, ixyzs, &
       iptype, srcvals, qwts, ier)
  if (ier /= 0) call fail('drq_sphere', ier)
  call drq_srccoefs(npatches, norders, ixyzs, iptype, npts, srcvals, &
       srccoefs, ier)
  if (ier /= 0) call fail('drq_srccoefs', ier)

! one closed surface, quasi-uniform mesh
  icomp = 1
  ilevs = 0
  do i = 1, npts
     sigma(i) = harm(srcvals(1:3,i))
  enddo
  write(*,'(a,i0,a,i0,a,i0,a,es8.1)') 'unit sphere: ', npatches, &
       ' patches of order ', norder, ', ', npts, ' nodes, eps = ', eps

! on the surface
  t0 = drq_wtime()
  dpars = [1.0d0, 0.0d0]
  call drq_onsurf(npatches, norders, ixyzs, iptype, npts, srccoefs, &
       srcvals, icomp, ilevs, eps, dpars, sigma, pot, ier)
  if (ier /= 0) call fail('drq_onsurf', ier)
  ex = sigma/7
  errs = maxval(abs(pot - ex))/maxval(abs(ex))
  dpars = [0.0d0, 1.0d0]
  call drq_onsurf(npatches, norders, ixyzs, iptype, npts, srccoefs, &
       srcvals, icomp, ilevs, eps, dpars, sigma, pot, ier)
  if (ier /= 0) call fail('drq_onsurf', ier)
  ex = -sigma/14
  errd = maxval(abs(pot - ex))/maxval(abs(ex))
  t1 = drq_wtime()
  write(*,'(a,es9.2,a,es9.2,a,f6.2,a)') 'on the surface:   S error ', errs, &
       ',  D error ', errd, '   (', t1-t0, ' s)'

! off the surface: ndir directions at nrad distances from the center
  ntarg = ndir*nrad
  allocate(targs(3,ntarg), exs(ntarg), exd(ntarg))
  deallocate(pot)
  allocate(pot(ntarg))
  k = 0
  do j = 1, ndir
     x(3) = 1 - (2*j - 1.0d0)/ndir
     x(1) = sqrt(1 - x(3)**2)*cos(2.399963d0*j)
     x(2) = sqrt(1 - x(3)**2)*sin(2.399963d0*j)
     do i = 1, nrad
        k = k + 1
        r = radii(i)
        targs(1:3,k) = r*x
        u = harm(targs(1:3,k))
        if (r < 1) then
           exs(k) = u/7
           exd(k) = -4*u/7
        else
           exs(k) = u/(7*r**7)
           exd(k) = 3*u/(7*r**7)
        endif
     enddo
  enddo
  t0 = drq_wtime()
  dpars = [1.0d0, 0.0d0]
  call drq_offsurf(npatches, norders, ixyzs, iptype, npts, srccoefs, &
       srcvals, icomp, ilevs, eps, 3_8, ntarg, targs, dpars, sigma, pot, &
       ier)
  if (ier /= 0) call fail('drq_offsurf', ier)
  fs = maxval(abs(pot - exs))/maxval(abs(exs))
  dpars = [0.0d0, 1.0d0]
  call drq_offsurf(npatches, norders, ixyzs, iptype, npts, srccoefs, &
       srcvals, icomp, ilevs, eps, 3_8, ntarg, targs, dpars, sigma, pot, &
       ier)
  if (ier /= 0) call fail('drq_offsurf', ier)
  fd = maxval(abs(pot - exd))/maxval(abs(exd))
  t1 = drq_wtime()
  write(*,'(a,es9.2,a,es9.2,a,f6.2,a)') 'off the surface:  S error ', fs, &
       ',  D error ', fd, '   (', t1-t0, ' s)'

contains

  subroutine fail(name, ierr)
!   prints the error code of a routine and stops with exit status 1
    character(len=*), intent(in) :: name
    integer(8), intent(in) :: ierr
    write(*,'(a,a,i0)') name, ' returned ier = ', ierr
    stop 1
  end subroutine fail

  real(8) function harm(y)
!   the density u(y) = y_1**3 - 3 y_1 y_2**2
    real(8), intent(in) :: y(3)
    harm = y(1)**3 - 3*y(1)*y(2)**2
  end function harm

end program drq_example
