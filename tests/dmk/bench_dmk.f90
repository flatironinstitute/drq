!
!  This file contains a benchmark of DMK for the mollified part
!  (l3d_dmk_uniform, l3d_dmk_uniform_pair): S, D, and D for two
!  densities at once (nd = 2), with N = 4096, 16384, and 65536 points of
!  a perturbed sphere that are both the sources and the targets,
!  eps = 1e-6, and the cutoff delta = 20/sqrt(N).
!
!  For each run it prints the number of levels (nlev), the number of
!  plane waves (npw), the order of the expansions (nord), the total
!  wall-clock time, the times of the steps of DMK, and the throughput in
!  millions of points per second.  It checks nothing and exits with the
!  status 0.  For timings on one core, run it with OMP_NUM_THREADS=1
!  (make bench builds and runs it).
!
!  Run time: about 10 s on one core.
!
!  Internal routines:
!    - delta_for: the cutoff for N points
!    - header: the header line of a table
!    - run_one: one run of DMK and its line of the table
!    - tree_params: the number of levels and the orders of DMK
!    - fill_geom: points, normals, weights, and densities
!    - frac: fractional part
!
program bench_dmk
  implicit none

  integer*8 :: nlist(3)
  real*8 :: eps
  integer*8 :: ig

  nlist = (/4096_8, 16384_8, 65536_8/)
  eps = 1.0d-6

  write(*,'(A)') '--- S (iker = 1) ---'
  call header()
  do ig = 1,3
     call run_one(1_8, .false., nlist(ig), eps, delta_for(nlist(ig)))
  enddo

  write(*,'(A)') '--- D (iker = 2) ---'
  call header()
  do ig = 1,3
     call run_one(2_8, .false., nlist(ig), eps, delta_for(nlist(ig)))
  enddo

  write(*,'(A)') '--- D, two densities (iker = 2, nd = 2) ---'
  call header()
  do ig = 1,3
     call run_one(2_8, .true., nlist(ig), eps, delta_for(nlist(ig)))
  enddo

contains

  real*8 function delta_for(n)
!
!  The cutoff for n points on a surface: their spacing is about
!  sqrt(area/n), and delta is a few spacings, as one patch diameter is
!  in the solver.
!
    integer*8 n
    delta_for = 20.0d0/dsqrt(dble(n))
  end function delta_for

  subroutine header()
!
!  Print the header line of a table.
!
    write(*,'(A)') &
      '       N      eps   nlev  npw nord     total(s)   '// &
      'setup     upward   pwform   shift    down     eval     Mnode/s'
  end subroutine header

  subroutine run_one(iker, dopair, n, eps, delta)
!
!  One run of DMK for S (iker = 1) or D (iker = 2), for one density or
!  (dopair) for two densities at once, with n points and the cutoff
!  delta, and its line of the table.
!
    integer*8 iker, n
    logical dopair
    real*8 eps, delta
    real*8, allocatable :: srcvals(:,:), srcwts(:), slpden(:), dlpden(:)
    real*8, allocatable :: slp2(:), dlp2(:), targs(:,:)
    real*8, allocatable :: pot(:), pot2(:)
    integer*8, allocatable :: itargid(:)
    real*8 timeinfo(10), t0, t1, thr, twall
    integer*8 i, ier, npot
    integer nlevels, npw, norder
    real*8 omp_get_wtime

    allocate(srcvals(12,n), srcwts(n), slpden(n), dlpden(n))
    allocate(targs(3,n), pot(n), itargid(n))
    call fill_geom(n, srcvals, srcwts, slpden, dlpden)
    do i = 1,n
       targs(1,i) = srcvals(1,i)
       targs(2,i) = srcvals(2,i)
       targs(3,i) = srcvals(3,i)
       itargid(i) = i
       pot(i) = 0.0d0
    enddo
    npot = n

    call tree_params(delta, n, srcvals, targs, nlevels, eps, iker, npw, norder)

    t0 = omp_get_wtime()
    if (.not.dopair) then
       call l3d_dmk_uniform(delta,eps,n,targs,itargid,npot,n, &
            srcvals,srcwts,slpden,dlpden,iker,pot,timeinfo,ier)
    else
       allocate(slp2(n), dlp2(n), pot2(n))
       do i = 1,n
          slp2(i) = slpden(i)
          dlp2(i) = dlpden(i)*0.7d0
          pot2(i) = 0.0d0
       enddo
       call l3d_dmk_uniform_pair(delta,eps,n,targs, &
            itargid,npot,n, &
            srcvals,srcwts,slpden,dlpden,slp2,dlp2,iker,pot,pot2, &
            timeinfo,ier)
       deallocate(slp2, dlp2, pot2)
    endif
    t1 = omp_get_wtime()
    if (ier.ne.0) then
       write(*,'(A,I0)') '  ier=',ier
       deallocate(srcvals,srcwts,slpden,dlpden,targs,pot,itargid)
       return
    endif

    twall = t1 - t0
    thr = dble(n)/max(1.0d-12,twall)/1.0d6
    write(*,'(I9,1X,ES8.1,1X,I4,1X,I4,1X,I4,1X,7(ES9.2,1X),F8.2)') &
       n, eps, nlevels, npw, norder, twall, &
       timeinfo(1), timeinfo(2), timeinfo(3), timeinfo(4), &
       timeinfo(5), timeinfo(6), thr
    deallocate(srcvals,srcwts,slpden,dlpden,targs,pot,itargid)
  end subroutine run_one

  subroutine tree_params(delta, n, srcvals, targs, nlevels, eps, iker, npw, norder)
!
!  The number of levels nlevels of DMK with the cutoff delta, and the
!  number of plane waves npw and the order norder of the expansions,
!  selected as in l3d_dmk_main.
!
    real*8 delta, eps
    integer*8 n, iker
    real*8 srcvals(12,n), targs(3,n)
    integer nlevels, npw, norder
    real*8 bmin(3), bmax(3), span, margin, bs0, beta, epsinfo, epsorder
    integer*8 j, ier8, nterms
    integer k, ikernel4, dim4, ifdipole4
    bmin = 1.0d300; bmax = -1.0d300
    do j = 1,n
       do k = 1,3
          bmin(k) = min(bmin(k),srcvals(k,j))
          bmax(k) = max(bmax(k),srcvals(k,j))
          bmin(k) = min(bmin(k),targs(k,j))
          bmax(k) = max(bmax(k),targs(k,j))
       enddo
    enddo
    span = 0.0d0
    do k = 1,3
       span = max(span,bmax(k)-bmin(k))
    enddo
    margin = max(1.0d-10*max(1.0d0,span),1.0d-8*delta)
    span = span + 2.0d0*margin
    bs0 = delta
    nlevels = 0
    do while (bs0.le.span)
       bs0 = 2.0d0*bs0
       nlevels = nlevels + 1
    enddo
    call l3d_prol_init(eps,ier8)
    call l3d_prol_info(epsinfo,beta,nterms,ier8)
    call l3d_dmk_order_eps(eps,beta,epsorder)
    ikernel4 = 1; dim4 = 3
    ifdipole4 = 0
    if (iker.ne.1) ifdipole4 = 1
    call l3d_dmk_orders(epsorder,ikernel4,dim4,ifdipole4,npw,norder)
  end subroutine tree_params

  subroutine fill_geom(n, srcvals, srcwts, slpden, dlpden)
!
!  n points at quasi-random positions on a perturbed sphere, with unit
!  vectors near the normals in srcvals(10:12,:), equal weights, and
!  smooth densities.
!
    integer*8 n, j, k
    real*8 srcvals(12,n), srcwts(n), slpden(n), dlpden(n)
    real*8 pi,a,b,theta,z,rho,rad,x,y,zz,nrm
    pi = 4.0d0*datan(1.0d0)
    do j = 1,n
       a = frac(0.7548776662466927d0*dble(j) + 0.123d0)
       b = frac(0.5698402909980532d0*dble(j) + 0.371d0)
       theta = 2.0d0*pi*a
       z = 2.0d0*b - 1.0d0
       rho = dsqrt(max(0.0d0,1.0d0-z*z))
       rad = 1.0d0 + 0.30d0*dcos(5.0d0*theta) + 0.15d0*dsin(2.0d0*theta - z)
       x = rad*rho*dcos(theta)
       y = rad*rho*dsin(theta)
       zz = rad*z + 0.06d0*dcos(2.0d0*theta)
       do k = 1,12
          srcvals(k,j) = 0.0d0
       enddo
       srcvals(1,j) = x; srcvals(2,j) = y; srcvals(3,j) = zz
       srcvals(10,j) = x + 0.05d0*dsin(theta)
       srcvals(11,j) = y + 0.04d0*dcos(theta)
       srcvals(12,j) = zz + 0.03d0*dsin(2.0d0*theta)
       nrm = dsqrt(srcvals(10,j)**2 + srcvals(11,j)**2 + srcvals(12,j)**2)
       srcvals(10,j) = srcvals(10,j)/nrm
       srcvals(11,j) = srcvals(11,j)/nrm
       srcvals(12,j) = srcvals(12,j)/nrm
       srcwts(j) = 4.0d0*pi/dble(n)
       slpden(j) = 0.6d0 + dsin(1.2d0*x - 0.7d0*y + 0.4d0*zz)
       dlpden(j) = 0.4d0 + dcos(0.9d0*x + 0.5d0*y - 0.3d0*zz)
    enddo
  end subroutine fill_geom

  real*8 function frac(x)
!
!  The fractional part of x.
!
    real*8 x
    frac = x - floor(x)
  end function frac

end program bench_dmk
