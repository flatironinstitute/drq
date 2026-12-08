!
!  This file contains the program lap_bie, which solves the exterior
!  Dirichlet problem whose data u_ex is the field of point sources
!  inside the surface (geom_sources), on the warped torus, the cushion
!  or the interlocking tori of the RRQ study, or on the adaptive mesh of
!  the torus with pins (geometry wobbly).  With the representation
!  u = (S + D)[sigma], S and D the single and double layer potentials
!  of DRQ, it solves
!
!    sigma/2 + S[sigma] + D[sigma] = u_ex   at the surface nodes
!
!  (D the principal value) by GMRES, evaluates u at exterior targets by
!  drq_offsurf_guru, and reports max|u - u_ex|/max|u_ex| over the
!  targets.  The targets are the exterior points of the ngrid^3 grid on
!  the box of geom_box or, for wobbly, the points y + s delta_l n above
!  every nskip-th surface node y, with n the outward normal, delta_l the
!  cutoff of the patch of y, and s = 0.5 and 2.
!
!  With sparse=1, the local regularized kernels and the difference
!  kernels of S + D are stored as two sparse matrices before the solve
!  (drq_nearquad), and every product is one DMK evaluation and
!  two sparse matrix-vector products (drq_lpcomp).  One product
!  with drq_onsurf_guru, which sums them directly, is then timed after
!  the solve and compared with the sparse product.  With sparse=0, every
!  product is drq_onsurf_guru.
!
!  Usage:
!    lap_bie geom p n [eps=1e-12] [m] [eta] [nqnear] [nqsmooth]
!      [transfer] [nqdiff] [ratio=2] [cband=0] [ngrid=101] [tol=1e-14]
!      [maxit=200] [sparse=1] [nskip=16] [file=path] [slices=FILE]
!  geom, p and n come first; the other arguments are key=value pairs:
!    geom       torus, cushion, iltori or wobbly
!    p, n, eps, m, eta, nqnear, nqsmooth, transfer, nqdiff, ratio,
!    cband, file
!               as in lap_green (n is not used for wobbly); the window
!               is the prolate one
!    ngrid      size of the grid of targets (not for wobbly)
!    tol        relative residual at which GMRES stops
!    maxit      largest number of GMRES iterations
!    sparse     1: the products with the sparse matrices; 0: the
!               products by drq_onsurf_guru
!    nskip      for wobbly, the targets lie above every nskip-th node
!    slices     if given, the grid points on the three coordinate planes
!               through the target with the largest error are written to
!               the file FILE, after three comment lines, as lines
!               'x y z e mask': e is log10(|u - u_ex|/max|u_ex|) (NaN
!               inside the surface), and mask the sum of 1, 2 and 4 for
!               the x, y and z planes that contain the point
!  m, eta, nqnear, nqsmooth, transfer and nqdiff that are not given are
!  those of drq_params for p and eps.
!
!  Output: during the solve, a line '  gmres <iteration> <residual>' for
!  every GMRES iteration; then a line 'RESULT geom=...' and indented
!  lines of name=value fields (times in seconds, wall clock):
!    geom, p, n, m, eps, eta, nqnear, nqsmooth, transfer, nqdiff, ratio
!               the parameters of the run, defaults included
!    npatches, h, delta
!               as in lap_green
!    npts       number of surface nodes
!    niter      number of GMRES iterations
!    rres       relative residual of the last iteration
!    tsolve     time of the solve
!    tmv        mean time of a product in the solve
!    tmv_smooth its mollified part: the oversampling and DMK with
!               sparse=1, and also the difference kernels with sparse=0
!    tmv_local  its local part: the two sparse matrix-vector products
!               with sparse=1, and the local part of drq_onsurf_guru with
!               sparse=0
!    tmv_close  its closest points (sparse=0 and several components;
!               0 otherwise)
!    sparse     the option
!    pairs_loc, pairs_diff
!               the number of target-patch pairs per surface node of the
!               sparse matrices of the local regularized kernels and of
!               the difference kernels (0 with sparse=0)
!    tbuild     time to build the two sparse matrices
!    tmv_otf    (sparse=1) time of the product with drq_onsurf_guru
!    dmv        (sparse=1) the largest difference of that product from
!               the sparse product, relative to its largest value
!    maxlev     the finest level of the mesh
!    tmv_otf_dmk, tmv_otf_direct
!               (sparse=1) the parts of tmv_otf: the oversampling and
!               DMK, and the direct sums of the difference kernels and
!               the local regularized kernels
!    ntarg      number of targets
!    ntarg_close
!               number of targets that receive a local part
!    teval, teval_smooth, teval_local, teval_close
!               times of the evaluation at the targets: the total, the
!               mollified part, the local part without the closest
!               points, and the closest points
!    err        max|u - u_ex|/max|u_ex| over the targets
!    worst x, dnode, dnode/delta
!               the target with the largest error, its distance from
!               the nearest surface node, and that distance over delta_0
!
!  Studies of examples/cases/studies.py that run lap_bie: bie and
!  wobbly.  The throughputs of the paper's table for the torus with pins
!  are npts divided by tmv_smooth (DMK), tmv_otf_direct (direct sums),
!  tbuild (build) and tmv_local (apply).
!
!  Internal routines:
!    - write_slices: writes the errors on three planes of the grid
!    - uexact: the field of the point sources
!    - matvec: the product sigma/2 + (S + D)[sigma]
!    - gmres: GMRES without restart
!    - read_args: reads the command line
!    - fail: prints an error code and stops
!
program lap_bie
  use ex_geom
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  implicit none
  character(len=32) :: geom
  character(len=256) :: slicefile
  character(len=512) :: fname
  integer(8) :: p, n, m, nqnear, nqsmooth, ngrid, maxit, itransfer, nqdiff
  real(8) :: eps, eta, tol, cband, ratio
  integer(8) :: npatches, npts, ier, ns, ntarg, niter, nmv, i, j, k, l, lmax
  integer(8) :: isparse, nnzl, nnzd, nquadl, nquadd, npols, nskip, nfile, nqd
  integer(8), allocatable :: row_ptrl(:), col_indl(:), iquadl(:)
  integer(8), allocatable :: row_ptrd(:), col_indd(:), iquadd(:)
  real(8), allocatable :: wnearl(:), wneard(:)
  integer(8), allocatable :: norders(:), ixyzs(:), iptype(:), icomp(:)
  integer(8), allocatable :: ilevs(:)
  real(8), allocatable :: srcvals(:,:), srccoefs(:,:), rhs(:), sigma(:)
  real(8), allocatable :: targs(:,:), pot(:), uex(:), cms(:,:), rads(:)
  real(8), allocatable :: cxyz(:,:,:)
  real(8) :: src(3,4), q(4), lo(3), hi(3), x(3), h, delta, dpars(2)
  real(8) :: tsolve, tmv(12), teval(12), err, rres, t0, pi, dnode, tbuild
  real(8) :: tmvotf, dmv, tiotf(12)
  real(8), allocatable :: w1(:), w2(:)
  real(8), external :: drq_wtime

  pi = 4*atan(1.0d0)
  call read_args()
  call drq_options(itransfer, 2_8, cband)
  call drq_diffker_rule(nqdiff)
  call drq_diffker_ratio(ratio)
  if (geom == 'wobbly') then
     call geom_go3(trim(fname), p, npatches, norders, ixyzs, iptype, &
          npts, srcvals, srccoefs, icomp, ilevs, nfile, ier)
     if (ier /= 0) call fail('geom_go3', ier)
  else
     call geom_build(geom, p, n, npatches, norders, ixyzs, iptype, npts, &
          srcvals, srccoefs, icomp, ier)
     if (ier /= 0) call fail('geom_build', ier)
     allocate(ilevs(npatches))
     ilevs = 0
  endif
  allocate(cxyz(3,3,npatches), cms(3,npatches), rads(npatches))
  call drq_patch_corners(npatches, norders, ixyzs, iptype, &
       npts, srcvals, cxyz, ier)
  call drq_centroid_rads(npatches, cxyz, cms, rads, ier)
!  the mesh size h and the cutoff delta_0 = eta*h, as in lap_green
  h = 2*sum(rads*2.0d0**ilevs)/npatches
  delta = eta*h
!  the Dirichlet data u_ex at the nodes
  allocate(rhs(npts), sigma(npts))
  call geom_sources(geom, ns, src, q)
  do i = 1, npts
     rhs(i) = uexact(srcvals(1:3,i))
  enddo

!  sparse=1: the sparse matrices of the local regularized kernels
!  (ipart = 1) and of the difference kernels (ipart = 2) of S + D
  dpars = [1.0d0, 1.0d0]
  tbuild = 0
  nnzl = 0
  nnzd = 0
  if (isparse == 1) then
     t0 = drq_wtime()
     npols = p*(p+1)/2
     call drq_nearquad_mem(1_8, npatches, norders, ixyzs, iptype, &
          npts, srccoefs, srcvals, icomp, ilevs, delta, nqnear, nnzl, ier)
     if (ier /= 0) call fail('drq_nearquad_mem', ier)
     nquadl = nnzl*npols
     allocate(row_ptrl(npts+1), col_indl(nnzl), iquadl(nnzl+1))
     allocate(wnearl(nquadl))
     call drq_nearquad(1_8, npatches, norders, ixyzs, iptype, &
          npts, srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqnear, &
          dpars, nnzl, row_ptrl, col_indl, iquadl, nquadl, wnearl, ier)
     if (ier /= 0) call fail('drq_nearquad', ier)
!  the difference kernels: with the transfer, or between the levels of
!  an adaptive mesh (then with the rule of the mollified part)
     nqd = nqdiff
     if (itransfer /= 1) nqd = nqsmooth
     if (itransfer == 1 .or. maxval(ilevs) > 0) then
        call drq_nearquad_mem(2_8, npatches, norders, ixyzs, &
             iptype, npts, srccoefs, srcvals, icomp, ilevs, delta, nqd, &
             nnzd, ier)
        if (ier /= 0) call fail('drq_nearquad_mem', ier)
     endif
     nquadd = nnzd*npols
     allocate(row_ptrd(npts+1), col_indd(max(nnzd,1_8)), iquadd(nnzd+1))
     allocate(wneard(max(nquadd,1_8)))
     if (itransfer == 1 .or. maxval(ilevs) > 0) then
        call drq_nearquad(2_8, npatches, norders, ixyzs, iptype, &
             npts, srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqd, &
             dpars, nnzd, row_ptrd, col_indd, iquadd, nquadd, wneard, ier)
        if (ier /= 0) call fail('drq_nearquad', ier)
     endif
     tbuild = drq_wtime() - t0
  endif

!  the solve; tmv becomes the mean time of a product
  tmv = 0
  nmv = 0
  t0 = drq_wtime()
  call gmres(npts, rhs, sigma, tol, maxit, niter, rres)
  tsolve = drq_wtime() - t0
  tmv = tmv/max(nmv,1_8)

!  sparse=1: one product with drq_onsurf_guru (w1), timed with its steps
!  in tiotf, and one with the sparse matrices (w2); tmv keeps the mean
!  of the solve
  tmvotf = 0
  dmv = 0
  tiotf = 0
  if (isparse == 1) then
     allocate(w1(npts), w2(npts))
     teval = tmv
     isparse = 0
     t0 = drq_wtime()
     call matvec(sigma, w1)
     tmvotf = drq_wtime() - t0
     tiotf = tmv - teval
     isparse = 1
     call matvec(sigma, w2)
     dmv = maxval(abs(w1-w2))/maxval(abs(w1))
     tmv = teval
     deallocate(w1, w2)
  endif

!  the exterior targets: for wobbly, y + s delta_l n with s = 0.5 and 2
!  above every nskip-th node y; otherwise the exterior grid points
  ntarg = 0
  if (geom == 'wobbly') then
     allocate(targs(3,2*(npts/nskip+1)))
     do i = 1, npts, nskip
        j = (i-1)/(p*(p+1)/2) + 1
        do k = 1, 2
           ntarg = ntarg + 1
           targs(:,ntarg) = srcvals(1:3,i) + (0.5d0 + 1.5d0*(k-1)) &
                *delta/2.0d0**ilevs(j)*srcvals(10:12,i)
        enddo
     enddo
  else
     call geom_box(geom, lo, hi)
     allocate(targs(3,ngrid**3))
     do k = 0, ngrid-1
        do j = 0, ngrid-1
           do i = 0, ngrid-1
              x = lo + (hi-lo)*[i, j, k]/dble(ngrid-1)
              if (.not. geom_exterior(geom, x, 1.0d-10)) cycle
              ntarg = ntarg + 1
              targs(:,ntarg) = x
           enddo
        enddo
     enddo
  endif
!  u = (S + D)[sigma] at the targets and its error
  allocate(pot(ntarg), uex(ntarg))
  call drq_offsurf_guru(npatches, norders, ixyzs, iptype, npts, &
       srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqnear, nqsmooth, &
       3_8, ntarg, targs, dpars, sigma, pot, teval, ier)
  if (ier /= 0) call fail('drq_offsurf_guru', ier)
  do l = 1, ntarg
     uex(l) = uexact(targs(:,l))
  enddo
  err = maxval(abs(pot-uex))/maxval(abs(uex))
!  distance from the worst target to the nearest surface node
  lmax = maxloc(abs(pot-uex), 1)
  dnode = sqrt(minval((srcvals(1,:)-targs(1,lmax))**2 &
       + (srcvals(2,:)-targs(2,lmax))**2 + (srcvals(3,:)-targs(3,lmax))**2))

  write(*,'(a,a,3(a,i0),a,i0,a,es8.1,2(a,f7.4),a,es10.3,4(a,i0),a,f6.3)') &
       'RESULT geom=', trim(geom), ' p=', p, ' n=', n, ' npatches=', &
       npatches, ' m=', m, ' eps=', eps, ' eta=', eta, ' h=', h, &
       ' delta=', delta, ' nqnear=', nqnear, ' nqsmooth=', nqsmooth, &
       ' transfer=', itransfer, ' nqdiff=', nqdiff, ' ratio=', ratio
  write(*,'(a,i0,a,i0,a,es9.2,5(a,es10.3))') '  npts=', npts, ' niter=', &
       niter, ' rres=', rres, ' tsolve=', tsolve, ' tmv=', tmv(1), &
       ' tmv_smooth=', tmv(2), ' tmv_local=', tmv(3), ' tmv_close=', tmv(4)
  write(*,'(a,i0,2(a,f7.2),3(a,es10.3),a,i0)') '  sparse=', isparse, &
       ' pairs_loc=', dble(nnzl)/npts, ' pairs_diff=', dble(nnzd)/npts, &
       ' tbuild=', tbuild, ' tmv_otf=', tmvotf, ' dmv=', dmv, &
       ' maxlev=', maxval(ilevs)
!  the parts of the product with drq_onsurf_guru: the oversampling and
!  DMK, and the direct sums of the difference kernels and the local
!  regularized kernels
  write(*,'(2(a,es10.3))') '  tmv_otf_dmk=', tiotf(2) - tiotf(12), &
       ' tmv_otf_direct=', tiotf(3) + tiotf(12)
  write(*,'(a,i0,a,i0,4(a,es10.3),a,es10.3)') '  ntarg=', ntarg, &
       ' ntarg_close=', nint(teval(5),8), ' teval=', &
       teval(1), ' teval_smooth=', teval(2), ' teval_local=', teval(3), &
       ' teval_close=', teval(4), ' err=', err
  write(*,'(a,3f9.5,2(a,es10.3))') '  worst x=', targs(:,lmax), &
       ' dnode=', dnode, ' dnode/delta=', dnode/delta
  if (len_trim(slicefile) > 0) call write_slices()

contains

  subroutine write_slices()
!
!  This subroutine writes log10(|u - u_ex|/max|u_ex|) at the grid points
!  on the three coordinate planes through the target with the largest
!  error to the file slicefile, in the format of the header of the
!  file.  The exterior grid points are visited in the order of the
!  targets.
!
    integer(8) :: iw(3), mask, ll
    integer :: iu
    real(8) :: e, umax
    iw = nint((targs(:,lmax)-lo)/(hi-lo)*(ngrid-1), 8)
    umax = maxval(abs(uex))
    open(newunit=iu, file=trim(slicefile), status='replace', action='write')
    write(iu,'(a)') '# x y z log10(|u-u_ex|/max|u_ex|) plane_mask'
    write(iu,'(a,i0,6(a,es24.16))') '# ngrid=', ngrid, ' xlo=', lo(1), &
         ' xhi=', hi(1), ' ylo=', lo(2), ' yhi=', hi(2), ' zlo=', lo(3), &
         ' zhi=', hi(3)
    write(iu,'(3(a,es24.16))') '# slice_x=', targs(1,lmax), ' slice_y=', &
         targs(2,lmax), ' slice_z=', targs(3,lmax)
    ll = 0
    do k = 0, ngrid-1
       do j = 0, ngrid-1
          do i = 0, ngrid-1
             x = lo + (hi-lo)*[i, j, k]/dble(ngrid-1)
             e = ieee_value(e, ieee_quiet_nan)
             if (geom_exterior(geom, x, 1.0d-10)) then
                ll = ll + 1
                e = log10(max(abs(pot(ll)-uex(ll))/umax, 1.0d-300))
             endif
             mask = 0
             if (i == iw(1)) mask = mask + 1
             if (j == iw(2)) mask = mask + 2
             if (k == iw(3)) mask = mask + 4
             if (mask > 0) write(iu,'(4es24.16,i3)') x, e, mask
          enddo
       enddo
    enddo
    close(iu)
  end subroutine write_slices

  real(8) function uexact(y)
!
!  The field u_ex(y) = sum_k q(k)/(4 pi |y - src(:,k)|) of the point
!  sources.
!
    real(8), intent(in) :: y(3)
    integer(8) :: kk
    uexact = 0
    do kk = 1, ns
       uexact = uexact + q(kk)/(4*pi*sqrt(sum((y-src(:,kk))**2)))
    enddo
  end function uexact

  subroutine matvec(v, w)
!
!  This subroutine computes w = v/2 + (S + D)[v] at the surface nodes,
!  with the sparse matrices (drq_lpcomp) if isparse = 1 and by
!  drq_onsurf_guru otherwise.  It adds the times of the product to tmv
!  and counts the product in nmv.
!
    real(8), intent(in) :: v(npts)
    real(8), intent(out) :: w(npts)
    real(8) :: ti(12)
    ti = 0
    if (isparse == 1) then
       call drq_lpcomp(npatches, norders, ixyzs, iptype, npts, &
            srccoefs, srcvals, icomp, ilevs, eps, delta, nqsmooth, dpars, &
            nnzl, row_ptrl, col_indl, iquadl, nquadl, wnearl, nnzd, &
            row_ptrd, col_indd, iquadd, nquadd, wneard, v, w, ti, ier)
       if (ier /= 0) call fail('drq_lpcomp', ier)
    else
       call drq_onsurf_guru(npatches, norders, ixyzs, iptype, npts, &
            srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqnear, &
            nqsmooth, dpars, v, w, ti, ier)
       if (ier /= 0) call fail('drq_onsurf_guru', ier)
    endif
    w = w + v/2
    tmv = tmv + ti
    nmv = nmv + 1
  end subroutine matvec

  subroutine gmres(nn, b, xs, tl, mx, nit, rr)
!
!  This subroutine solves A xs = b, with A applied by matvec, by GMRES
!  without restart from the initial guess 0, with modified Gram-Schmidt
!  and Givens rotations.  It stops when the residual relative to |b| is
!  below tl, or when it is below 100 tl and has not halved in five
!  iterations (the rounding floor of the products lies near 1e-14).  It
!  prints the residual of every iteration as a line
!  '  gmres <iteration> <residual>'.
!
!  Input arguments:
!    - nn: integer *8
!        number of unknowns
!    - b: real *8 (nn)
!        right-hand side
!    - tl: real *8
!        relative residual at which GMRES stops
!    - mx: integer *8
!        largest number of iterations
!
!  Output arguments:
!    - xs: real *8 (nn)
!        the solution
!    - nit: integer *8
!        number of iterations
!    - rr: real *8
!        relative residual of the last iteration
!
    integer(8), intent(in) :: nn, mx
    real(8), intent(in) :: b(nn), tl
    real(8), intent(out) :: xs(nn), rr
    integer(8), intent(out) :: nit
    real(8), allocatable :: v(:,:), hh(:,:), cs(:), sn(:), g(:), y(:)
    real(8), allocatable :: w(:), vt(:,:), rhist(:)
    real(8) :: bnorm, tmp
    integer(8) :: jj, kk, nv

    nv = min(mx+1, 64_8)
    allocate(v(nn,nv), hh(mx+1,mx), cs(mx), sn(mx), g(mx+1), y(mx), w(nn))
    allocate(rhist(mx))
    hh = 0
    g = 0
    bnorm = norm2(b)
    v(:,1) = b/bnorm
    g(1) = bnorm
    nit = 0
    rr = 1
    do jj = 1, mx
       call matvec(v(:,jj), w)
       do kk = 1, jj
          hh(kk,jj) = dot_product(v(:,kk), w)
          w = w - hh(kk,jj)*v(:,kk)
       enddo
       hh(jj+1,jj) = norm2(w)
       if (jj+1 > nv) then
          allocate(vt(nn,min(2*nv,mx+1)))
          vt(:,1:nv) = v
          call move_alloc(vt, v)
          nv = size(v,2)
       endif
       if (hh(jj+1,jj) > 0) v(:,jj+1) = w/hh(jj+1,jj)
       do kk = 1, jj-1
          tmp = cs(kk)*hh(kk,jj) + sn(kk)*hh(kk+1,jj)
          hh(kk+1,jj) = -sn(kk)*hh(kk,jj) + cs(kk)*hh(kk+1,jj)
          hh(kk,jj) = tmp
       enddo
       tmp = sqrt(hh(jj,jj)**2 + hh(jj+1,jj)**2)
       cs(jj) = hh(jj,jj)/tmp
       sn(jj) = hh(jj+1,jj)/tmp
       hh(jj,jj) = tmp
       hh(jj+1,jj) = 0
       g(jj+1) = -sn(jj)*g(jj)
       g(jj) = cs(jj)*g(jj)
       nit = jj
       rr = abs(g(jj+1))/bnorm
       rhist(jj) = rr
       write(*,'(a,i5,es10.2)') '  gmres', jj, rr
       if (rr < tl) exit
       if (jj > 5) then
          if (rr < 100*tl .and. rr > rhist(jj-5)/2) exit
       endif
    enddo
    do kk = nit, 1, -1
       y(kk) = (g(kk) - dot_product(hh(kk,kk+1:nit), y(kk+1:nit)))/hh(kk,kk)
    enddo
    xs = matmul(v(:,1:nit), y(1:nit))
  end subroutine gmres

  subroutine read_args()
!
!  This subroutine reads geom, p, n and the keywords of the command
!  line (see the header of the file).  The parameters not given take
!  their defaults; md, etad, itrd, qnd, qsd and qdd are those of
!  drq_params.
!
    integer(8) :: md, itrd, qnd, qsd, qdd
    real(8) :: etad
    character(len=300) :: arg, key, val
    integer :: ia, ieq
    if (command_argument_count() < 3) then
       write(*,'(a)') 'usage: lap_bie geom p n [eps=1e-12] [m] [eta]' &
            //' [nqnear] [nqsmooth] [transfer] [nqdiff] [ratio=2] [cband=0]' &
            //' [ngrid=101] [tol=1e-14] [maxit=200] [sparse=1] [nskip=16]' &
            //' [file=path] [slices=FILE]'
       stop 1
    endif
    call get_command_argument(1, geom)
    call get_command_argument(2, arg)
    read(arg,*) p
    call get_command_argument(3, arg)
    read(arg,*) n
    m = -1
    eps = 1.0d-12
    eta = -1
    nqnear = -1
    nqsmooth = -1
    cband = 0
    ngrid = 101
    tol = 1.0d-14
    maxit = 200
    slicefile = ''
    itransfer = -1
    nqdiff = -1
    ratio = 2
    isparse = 1
    nskip = 16
    fname = ''
    do ia = 4, command_argument_count()
       call get_command_argument(ia, arg)
       ieq = index(arg, '=')
       key = arg(1:ieq-1)
       val = arg(ieq+1:)
       select case (key)
       case ('m')
          read(val,*) m
       case ('eps')
          read(val,*) eps
       case ('eta')
          read(val,*) eta
       case ('nqnear')
          read(val,*) nqnear
       case ('nqsmooth')
          read(val,*) nqsmooth
       case ('cband')
          read(val,*) cband
       case ('ngrid')
          read(val,*) ngrid
       case ('tol')
          read(val,*) tol
       case ('maxit')
          read(val,*) maxit
       case ('slices')
          slicefile = val
       case ('transfer')
          read(val,*) itransfer
       case ('nqdiff')
          read(val,*) nqdiff
       case ('ratio')
          read(val,*) ratio
       case ('sparse')
          read(val,*) isparse
       case ('nskip')
          read(val,*) nskip
       case ('file')
          fname = val
       case default
          write(*,'(2a)') 'unknown argument ', trim(arg)
          stop 1
       end select
    enddo
    call drq_params(p, eps, md, etad, itrd, qnd, qsd, qdd)
    if (m < 0) m = md
    if (eta < 0) eta = etad
    if (itransfer < 0) itransfer = itrd
    if (nqnear < 0) nqnear = qnd
    if (nqsmooth < 0) nqsmooth = qsd
    if (nqdiff < 0) nqdiff = qdd
  end subroutine read_args

  subroutine fail(name, ierr)
!
!  This subroutine prints the name of the routine that failed and its
!  error code ierr, and stops with exit code 2.
!
    character(*), intent(in) :: name
    integer(8), intent(in) :: ierr
    write(*,'(a,a,i0)') name, ': ier=', ierr
    stop 2
  end subroutine fail

end program lap_bie
