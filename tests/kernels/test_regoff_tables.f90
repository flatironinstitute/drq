!
!  This file contains the test of the tables of the local regularized
!  kernels for targets off the surface (l3d_regoff_chebtab,
!  l3d_regoff_tabcoefs), for the prolate window at eps = 1e-12 and the
!  regularization orders m = 3, 5, ..., 13.
!
!  For a target at height a*delta above the surface, with t = r/delta
!  and xi = (t**2-a**2)/(1-a**2), the local regularized kernels are
!
!    K_S = W(t) (1-t**2) P(xi),
!    K_D = -(W'(t)/t) g - 2 W(t) dg/d(t**2) - W(t) (1-t**2) H(xi)/a,
!
!  with W the window, g = (1-t**2) P(xi), and P and H the shifted
!  Legendre series of the coefficients acoef and hcoef.  For each m:
!
!    - K_S and K_D with the coefficients of the tables against K_S and
!      K_D with the coefficients solved directly (l3d_regoff_scoefs,
!      l3d_regoff_hcoefs), at 12 heights a in the table domain and 5
!      values of xi: the maximum error relative to the maximum of |K_S|
!      or |K_D|, below 1e-13, 1e-12, 3e-12, 3e-10, 1e-8, and 1e-7 for
!      m = 3, 5, ..., 13 (the moment systems become ill-conditioned as m
!      grows);
!    - the double layer potential of a unit density on a plane, with
!      the coefficients of the tables, at 200 heights a in the table
!      domain: the maximum error, below 1e-11.
!
!  A value that is not finite fails the check.
!
!  Run time: short (about 1 s on one core).
!
!  Internal routines:
!    - check: count a check and print its error and tolerance
!    - stop_ier: print the error code of a failed call and stop
!    - finite: whether a number is finite
!    - plane_dlp_err: error of the double layer potential of a unit
!        density on a plane
!
program test_regoff_tables
  implicit none
  integer(8), parameter :: orders(6) = [3_8, 5_8, 7_8, 9_8, 11_8, 13_8]
  real(8), parameter :: fracs(12) = [0.017d0, 0.061d0, 0.143d0, &
       0.277d0, 0.411d0, 0.593d0, 0.719d0, 0.847d0, 0.971d0, 0.989d0, &
       0.995d0, 0.998d0]
  real(8), parameter :: utest(5) = [0.031d0, 0.179d0, 0.417d0, &
       0.683d0, 0.931d0]
  real(8), parameter :: tolk(6) = [1.0d-13, 1.0d-12, 3.0d-12, 3.0d-10, &
       1.0d-8, 1.0d-7]
  real(8), parameter :: eps = 1.0d-12, tolp = 1.0d-11
  integer(8) :: io, ia, iu, iregord, jord, nfun, nord, nint, ncoef, ier
  integer(8) :: nchk = 0, npass = 0, nbs, nbd, nbp
  real(8) :: amin, amax, arange, a, u, slen, z, t, w, wpt, tfac
  real(8) :: pref, dref, ptab, dtab, href, htab, gref, gtab, dgref, dgtab
  real(8) :: ksref, kstab, kdref, kdtab, esmax, edmax, ksmax, kdmax
  real(8) :: perr, pmax, err
  real(8) :: acoef(6), hcoef(6), acoefd(6), hcoefd(6)
  real(8), allocatable :: ctab(:,:,:)
  character(len=40) :: name

  call l3d_prol_seteps(eps)
  call l3d_regoff_tabpars(nfun, nord, nint)
  call l3d_regoff_tabdom(amin, amax)
  arange = amax - amin
  allocate(ctab(nfun,nord,nint))

  do io = 1, 6
     iregord = orders(io)
     jord = (iregord - 1)/2
     call l3d_regoff_chebtab(iregord, nfun, nord, nint, ctab, ier)
     if (ier /= 0) call stop_ier('l3d_regoff_chebtab', ier)

!  K_S and K_D with the coefficients of the tables and of the direct
!  solves; nbs and nbd count the values that are not finite
     esmax = 0
     edmax = 0
     ksmax = 0
     kdmax = 0
     nbs = 0
     nbd = 0
     do ia = 1, 12
        a = amin + arange*fracs(ia)
        call l3d_regoff_tabcoefs(iregord, a, nfun, nord, nint, ctab, &
             acoef, hcoef, 1_8, amin, amax, ier)
        if (ier /= 0) call stop_ier('l3d_regoff_tabcoefs', ier)
        call l3d_regoff_scoefs(iregord, a, acoefd, ncoef, ier)
        if (ier /= 0) call stop_ier('l3d_regoff_scoefs', ier)
        call l3d_regoff_hcoefs(iregord, a, acoefd, hcoefd, ncoef, ier)
        if (ier /= 0) call stop_ier('l3d_regoff_hcoefs', ier)
        do iu = 1, 5
           u = utest(iu)
           slen = 1.0d0 - a*a
           z = a*a + slen*u
           t = sqrt(z)
           call l3d_prol_win(t, w)
           call l3d_prol_dwin(t, wpt)
           tfac = 1.0d0 - z
           call drq_shiftleg_fder(jord, u, acoefd, pref, dref)
           call drq_shiftleg_fder(jord, u, acoef, ptab, dtab)
           call drq_shiftleg_exev(jord, u, hcoefd, href)
           call drq_shiftleg_exev(jord, u, hcoef, htab)
           gref = tfac*pref
           gtab = tfac*ptab
           dgref = tfac*dref/slen - pref
           dgtab = tfac*dtab/slen - ptab
           ksref = w*tfac*pref
           kstab = w*tfac*ptab
           kdref = -wpt*gref - 2.0d0*w*dgref - w*tfac*href/a
           kdtab = -wpt*gtab - 2.0d0*w*dgtab - w*tfac*htab/a
           esmax = max(esmax, abs(kstab - ksref))
           edmax = max(edmax, abs(kdtab - kdref))
           ksmax = max(ksmax, abs(ksref))
           kdmax = max(kdmax, abs(kdref))
           if (.not. (finite(kstab) .and. finite(ksref))) nbs = nbs + 1
           if (.not. (finite(kdtab) .and. finite(kdref))) nbd = nbd + 1
        enddo
     enddo
     write(name,'(a,i0)') 'K_S, tables vs direct solves, m = ', iregord
     err = esmax/ksmax
     if (nbs > 0) err = huge(1.0d0)
     call check(trim(name), err, tolk(io))
     write(name,'(a,i0)') 'K_D, tables vs direct solves, m = ', iregord
     err = edmax/kdmax
     if (nbd > 0) err = huge(1.0d0)
     call check(trim(name), err, tolk(io))

!  the double layer potential of a unit density on a plane, at heights
!  clustered toward amin
     pmax = 0
     nbp = 0
     do ia = 1, 200
        a = amin + arange*((dble(ia) - 0.5d0)/200.0d0)**2
        call l3d_regoff_tabcoefs(iregord, a, nfun, nord, nint, ctab, &
             acoef, hcoef, 1_8, amin, amax, ier)
        if (ier /= 0) call stop_ier('l3d_regoff_tabcoefs', ier)
        call plane_dlp_err(a, acoef, hcoef, perr)
        pmax = max(pmax, abs(perr))
        if (.not. finite(perr)) nbp = nbp + 1
     enddo
     err = pmax
     if (nbp > 0) err = huge(1.0d0)
     write(name,'(a,i0)') 'D on a plane, m = ', iregord
     call check(trim(name), err, tolp)
  enddo
  deallocate(ctab)

  write(*,'(a,i0,a,i0,a)') 'test_regoff_tables: ', npass, ' of ', nchk, &
       ' checks passed'
  if (npass < nchk) stop 1

contains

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

  subroutine stop_ier(name, ier)
!
!  Print the error code of a failed call and stop.
!
    character(*), intent(in) :: name
    integer(8), intent(in) :: ier
    write(*,'(3a,i0)') 'test_regoff_tables: ', name, ' returned ier = ', ier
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

end program test_regoff_tables


subroutine plane_dlp_err(a, acoef, hcoef, err)
!
!  Error of the double layer potential of a unit density on a plane, at
!  height a*delta, with the local regularized kernel of the coefficients
!  acoef and hcoef:
!
!    err = -1/2 int_a^1 { a [R_D(t) - K(t)] + H(t) } t dt,
!
!  with R_D = (R(t) + t W(t))/t**3, K = -(W'(t)/t) g - 2 W(t) dg/d(t**2),
!  H = W(t) (1-t**2) sum_l hcoef(l) P_l(xi), g = (1-t**2) times
!  sum_l acoef(l) P_l(xi), and xi = (t**2-a**2)/(1-a**2), as in
!  l3d_off_box.  The integral is computed by 40-point Gauss-Legendre
!  rules on panels that double in length from a up to 0.05 and have the
!  length 0.025 beyond.
!
  implicit none
  integer(8), parameter :: ng = 40
  real(8) :: a, acoef(6), hcoef(6), err
  real(8), save :: xg(ng), wg(ng)
  logical, save :: init = .false.
  real(8) :: umat(1), vmat(1), pl, pr, t, wq, u, res, resp, w, wpt
  real(8) :: xi, slen, ps, dps, g, dg, kd, hh, rd, ph
  integer(8) :: iq

  if (.not. init) then
     call drq_legeexps(1, int(ng), xg, umat, vmat, wg)
     init = .true.
  endif
  err = 0
  slen = 1.0d0 - a*a
  pl = a
  do while (pl < 1.0d0)
     if (pl < 0.05d0) then
        pr = min(2.0d0*pl, 0.05d0)
     else
        pr = min(pl + 0.025d0, 1.0d0)
     endif
     do iq = 1, ng
        t = pl + 0.5d0*(pr - pl)*(xg(iq) + 1.0d0)
        wq = 0.5d0*(pr - pl)*wg(iq)
        u = t*t
        call l3d_prol_resid(t, res, resp)
        w = -resp
        call l3d_prol_dwin(t, wpt)
        xi = (u - a*a)/slen
        call drq_shiftleg_fder(6_8, xi, acoef, ps, dps)
        g = (1.0d0 - u)*ps
        dg = (1.0d0 - u)*dps/slen - ps
        kd = -wpt*g - 2.0d0*w*dg
        call drq_shiftleg_exev(6_8, xi, hcoef, ph)
        hh = w*(1.0d0 - u)*ph
        rd = (res + t*w)/t**3
        err = err - 0.5d0*wq*(a*(rd - kd) + hh)*t
     enddo
     pl = pr
  enddo
end subroutine plane_dlp_err
