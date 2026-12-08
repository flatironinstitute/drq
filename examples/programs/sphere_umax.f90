!
!  This file contains the program sphere_umax, which prints the two
!  normalizations of the off-surface test of lap_green on the sphere.
!  For the density u = 0.7 Re[(x+iy)^8] + z Im[(x+iy)^7] of that test,
!  it prints max|u| at the surface nodes of the mesh of geom_build for
!  the node orders p = 4, 6, ..., 14 and the mesh parameters n = 2, 4,
!  ..., 14, and max|u| at the exterior points of the 102^3 grid on
!  [-1.5,1.5]^3 (lap_green with ngrid=102).  lap_green divides err_rrq
!  by the latter and the RRQ study by the former; the ratio of the two
!  converts err_rrq to the normalization of the RRQ study.
!
!  Usage:
!    sphere_umax > examples/data/green_sphere_umax.csv
!
!  Output: the CSV header 'p,n,npts,umax_surf,umax_grid' and one line
!  for every mesh with the fields
!    p, n       node order and mesh parameter
!    npts       number of surface nodes
!    umax_surf  max|u| at the surface nodes
!    umax_grid  max|u| at the exterior grid points
!
!  No study of examples/cases/studies.py runs sphere_umax; its output
!  serves the off-surface errors of the green study on the sphere.
!
!  Internal routines:
!    - density: the density u of the sphere test
!
program sphere_umax
  use ex_geom
  implicit none
  integer(8) :: p, n, npatches, npts, ier, i, j, k, ngrid
  integer(8), allocatable :: norders(:), ixyzs(:), iptype(:), icomp(:)
  real(8), allocatable :: srcvals(:,:), srccoefs(:,:)
  real(8) :: umax_surf, umax_grid, x(3), lo(3), hi(3)

!  max|u| at the exterior grid points
  ngrid = 102
  call geom_box('sphere', lo, hi)
  umax_grid = 0
  do k = 0, ngrid-1
     do j = 0, ngrid-1
        do i = 0, ngrid-1
           x = lo + (hi-lo)*[i, j, k]/dble(ngrid-1)
           if (geom_exterior('sphere', x, 1.0d-10)) &
                umax_grid = max(umax_grid, abs(density(x)))
        enddo
     enddo
  enddo

!  max|u| at the surface nodes of every mesh
  write(*,'(a)') 'p,n,npts,umax_surf,umax_grid'
  do p = 4, 14, 2
     do n = 2, 14, 2
        call geom_build('sphere', p, n, npatches, norders, ixyzs, iptype, &
             npts, srcvals, srccoefs, icomp, ier)
        if (ier /= 0) then
           write(*,'(a,i0)') 'geom_build returned ier = ', ier
           stop 1
        endif
        umax_surf = 0
        do i = 1, npts
           umax_surf = max(umax_surf, abs(density(srcvals(1:3,i))))
        enddo
        write(*,'(i0,a,i0,a,i0,2(a,es23.16))') p, ',', n, ',', npts, ',', &
             umax_surf, ',', umax_grid
        deallocate(norders, ixyzs, iptype, icomp, srcvals, srccoefs)
     enddo
  enddo

contains

  real(8) function density(y)
!
!  The density 0.7 Re[(y1 + i y2)^8] + y3 Im[(y1 + i y2)^7] of the
!  sphere test at the point y.
!
    real(8), intent(in) :: y(3)
    complex(8) :: w
    w = cmplx(y(1), y(2), 8)
    density = 0.7d0*real(w**8) + y(3)*aimag(w**7)
  end function density

end program sphere_umax
