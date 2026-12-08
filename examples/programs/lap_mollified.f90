!
!  This file contains the program lap_mollified, which measures the
!  quadrature error of a rule for the sources of DMK.  For the harmonic
!  function u = exp(x/2) cos(y/2), it computes the mollified potentials
!  S^sm[du/dn] and D^sm[u], with the mollified kernel Phi(r/delta_0)/r
!  of the prolate window and the cutoff delta_0 = eta*h, at the surface
!  nodes by DMK (drq_sm), once with the nodes of the rule of node
!  order nqsmooth on every patch as the sources and once with those of
!  the reference rule of node order nqref.  It reports the largest
!  differences relative to the largest reference values.
!
!  Usage:
!    lap_mollified geom p n [eps=1e-12] [eta=1] [nqsmooth=0] [nqref=28]
!  geom, p and n come first; the other arguments are key=value pairs:
!    geom, p, n as in lap_green (a mesh of geom_build)
!    eps        accuracy of DMK; it also selects the prolate bandlimit
!    eta        delta_0/h, with h as in lap_green
!    nqsmooth   node order p_sm of the rule tested (0: the surface nodes)
!    nqref      node order of the reference rule
!
!  Output: a line 'RESULT geom=...' and indented lines of name=value
!  fields (times in seconds, wall clock):
!    geom, p, n, eps, eta, nqsmooth, nqref
!               the parameters of the run
!    npatches   number of patches
!    h          mesh size, as in lap_green
!    delta      the cutoff delta_0 = eta*h
!    npts       number of surface nodes
!    errS       max|S^sm - S^sm_ref|/max|S^sm_ref| at the surface nodes
!               for the density du/dn, S^sm_ref computed with the
!               reference rule
!    errD       max|D^sm - D^sm_ref|/max|D^sm_ref| likewise for the
!               density u
!    tS, tD     times of DMK for S^sm and D^sm with the rule tested
!    tS_ref, tD_ref
!               the same with the reference rule
!
!  Study of examples/cases/studies.py that runs lap_mollified:
!  mollified.
!
!  Internal routines:
!    - read_args: reads the command line
!    - fail: prints an error code and stops
!
program lap_mollified
  use ex_geom
  implicit none
  character(len=32) :: geom
  integer(8) :: p, n, nqsmooth, nqref, npatches, npts, ier, i, norder
  integer(8) :: npols, k
  integer(8), allocatable :: norders(:), ixyzs(:), iptype(:), icomp(:)
  integer(8), allocatable :: ilevs(:)
  real(8), allocatable :: srcvals(:,:), srccoefs(:,:), u(:), un(:)
  real(8), allocatable :: ucoef(:), uncoef(:), wts(:), targs(:,:)
  real(8), allocatable :: cms(:,:), rads(:), cxyz(:,:,:), ps(:,:), pd(:,:)
  real(8) :: eps, eta, h, delta, errs, errd, grad(3), ts(2), td(2)
  integer(8) :: nqs(2)

  call read_args()
  call drq_options(0_8, 2_8, 0.0d0)
  call geom_build(geom, p, n, npatches, norders, ixyzs, iptype, npts, &
       srcvals, srccoefs, icomp, ier)
  if (ier /= 0) call fail('geom_build', ier)
!  the mesh size h, as in lap_green, and the cutoff delta_0 = eta*h
  allocate(cxyz(3,3,npatches), cms(3,npatches), rads(npatches))
  call drq_patch_corners(npatches, norders, ixyzs, iptype, &
       npts, srcvals, cxyz, ier)
  call drq_centroid_rads(npatches, cxyz, cms, rads, ier)
  h = 2*sum(rads)/npatches
  delta = eta*h
!  u and du/dn at the nodes, their Koornwinder coefficients, and the
!  quadrature weights
  norder = norders(1)
  npols = (norder+1)*(norder+2)/2
  allocate(u(npts), un(npts), ucoef(npts), uncoef(npts), wts(npts))
  allocate(targs(3,npts), ilevs(npatches), ps(npts,2), pd(npts,2))
  ilevs = 0
  do i = 1, npts
     u(i) = exp(srcvals(1,i)/2)*cos(srcvals(2,i)/2)
     grad = [u(i)/2, -exp(srcvals(1,i)/2)*sin(srcvals(2,i)/2)/2, 0.0d0]
     un(i) = dot_product(srcvals(10:12,i), grad)
     targs(1:3,i) = srcvals(1:3,i)
  enddo
  call drq_qwts(npatches, norder, npols, npts, srcvals, wts)
  call drq_vals_to_coefs(norder, npatches, npts, ixyzs, u, ucoef, ier)
  if (ier /= 0) call fail('drq_vals_to_coefs', ier)
  call drq_vals_to_coefs(norder, npatches, npts, ixyzs, un, uncoef, &
       ier)
  if (ier /= 0) call fail('drq_vals_to_coefs', ier)

!  S^sm[du/dn] and D^sm[u] by DMK with the sources at the nodes of the
!  rule tested (k = 1) and of the reference rule (k = 2)
  nqs = [nqsmooth, nqref]
  do k = 1, 2
     ps(:,k) = 0
     pd(:,k) = 0
     call drq_sm(npatches, norder, npols, npts, ixyzs, srccoefs, &
          srcvals, wts, un, uncoef, ilevs, 0_8, 2_8, eps, delta, nqs(k), &
          1.0d0, 0.0d0, 1_8, npts, targs, ps(:,k), ts(k), ier)
     if (ier /= 0) call fail('drq_sm', ier)
     call drq_sm(npatches, norder, npols, npts, ixyzs, srccoefs, &
          srcvals, wts, u, ucoef, ilevs, 0_8, 2_8, eps, delta, nqs(k), &
          0.0d0, 1.0d0, 2_8, npts, targs, pd(:,k), td(k), ier)
     if (ier /= 0) call fail('drq_sm', ier)
  enddo
  errs = maxval(abs(ps(:,1)-ps(:,2)))/maxval(abs(ps(:,2)))
  errd = maxval(abs(pd(:,1)-pd(:,2)))/maxval(abs(pd(:,2)))

  write(*,'(a,a,3(a,i0),a,es8.1,a,f7.4,2(a,es10.3),2(a,i0))') &
       'RESULT geom=', trim(geom), ' p=', p, ' n=', n, ' npatches=', &
       npatches, ' eps=', eps, ' eta=', eta, ' h=', h, ' delta=', delta, &
       ' nqsmooth=', nqsmooth, ' nqref=', nqref
  write(*,'(a,i0,2(a,es10.3))') '  npts=', npts, ' errS=', errs, &
       ' errD=', errd
  write(*,'(4(a,es10.3))') '  tS=', ts(1), ' tD=', td(1), ' tS_ref=', &
       ts(2), ' tD_ref=', td(2)

contains

  subroutine read_args()
!
!  This subroutine reads geom, p, n and the keywords of the command
!  line (see the header of the file); the parameters not given take
!  their defaults.
!
    character(len=64) :: arg, key, val
    integer :: ia, ieq
    if (command_argument_count() < 3) then
       write(*,'(a)') 'usage: lap_mollified geom p n [eps=1e-12] [eta=1]' &
            //' [nqsmooth=0] [nqref=28]'
       stop 1
    endif
    call get_command_argument(1, geom)
    call get_command_argument(2, arg)
    read(arg,*) p
    call get_command_argument(3, arg)
    read(arg,*) n
    eps = 1.0d-12
    eta = 1.0d0
    nqsmooth = 0
    nqref = 28
    do ia = 4, command_argument_count()
       call get_command_argument(ia, arg)
       ieq = index(arg, '=')
       key = arg(1:ieq-1)
       val = arg(ieq+1:)
       select case (key)
       case ('eps')
          read(val,*) eps
       case ('eta')
          read(val,*) eta
       case ('nqsmooth')
          read(val,*) nqsmooth
       case ('nqref')
          read(val,*) nqref
       case default
          write(*,'(2a)') 'unknown argument ', trim(arg)
          stop 1
       end select
    enddo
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

end program lap_mollified
