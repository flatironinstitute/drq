c
c  This file contains the test of the moment conditions that define the
c  local regularized kernels of the prolate window, at eps = 1e-5 and
c  the regularization orders m = 3, 5, ..., 13 (q = (m-1)/2 conditions
c  for each kernel).
c
c  With t = r/delta, the window W, its moments nu_k = int_0^1 t**k W(t)
c  dt, the residual R(t) = 1 - Phi(t), and the kernels K_S and K_D of
c  the single and double layer potentials, the checks are
c
c    - the normalization nu_0 = 1;
c    - on the surface (coefficients of l3d_reg_coefs, K_D of
c      l3d_reg_dlp), for j = 0, ..., q-1:
c        int_0^1 (t K_S(t) - R(t)) t**(2j) dt = 0,
c        int_0^1 (R(t) + t W(t) - t**3 K_D(t)) t**(2j) dt = 0;
c    - the height coefficients at a = 1e-12 against those at a = 0:
c      their limit at a = 0 is nonzero and is attained continuously;
c    - off the surface, at the heights a*delta, a = 0.0038, 0.034,
c      0.05462131, 0.37, 0.82, with the coefficients solved directly
c      (l3d_regoff_scoefs, l3d_regoff_hcoefs) and with those of the
c      tables (l3d_regoff_tabcoefs), for the shifted Legendre
c      polynomials P_j, j = 0, ..., q-1, and xi = (t**2-a**2)/(1-a**2):
c        int_a^1 (t K_S(t) - R(t)) P_j(xi) dt = 0,
c        int_a^1 (R(t) + t W(t) - t**3 K_D(t)) P_j(xi)/t**2 dt = 0,
c      with K_S and K_D as in test_regoff_tables.
c
c  The errors are relative to the size of the terms (see the routines
c  below), and the tolerance is 1e-4 eps = 1e-9.  An error that is not
c  finite fails the check.  The window must be positive and finite on
c  [0,1).
c
c  Run time: short (under 1 s on one core).
c
c  Internal routines:
c    - chk: count a check and print its error and tolerance
c    - stop_ier: print the error code of a failed call and stop
c    - keep_worst: largest error of a group of checks and its height
c    - mom_slp: moment conditions of K_S on the surface
c    - mom_dlp: moment conditions of K_D on the surface
c    - mom_off: moment conditions of K_S off the surface
c    - mom_hgt: moment conditions of K_D off the surface
c    - finite: whether a number is finite
c
      program test_moments
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      real *8 nu(0:24),acoef(6),bcoef(6),hcoef(6)
      real *8 acoef0(6),acoef1(6),hcoef0(6),hcoef1(6)
      real *8 atest(5),errs(4),aw(4)
      real *8, allocatable :: ctab(:,:,:)
      integer *8 orders(6)
      character *48 name
      character *24 lab(4)
      logical finite

      orders(1) = 3
      orders(2) = 5
      orders(3) = 7
      orders(4) = 9
      orders(5) = 11
      orders(6) = 13
      atest(1) = 0.0038d0
      atest(2) = 0.034d0
      atest(3) = 0.05462131d0
      atest(4) = 0.37d0
      atest(5) = 0.82d0
      lab(1) = 'S off surface, direct, '
      lab(2) = 'D off surface, direct, '
      lab(3) = 'S off surface, tables, '
      lab(4) = 'D off surface, tables, '
      nchk = 0
      npass = 0
      eps = 1.0d-5
      tol = 1.0d-4*eps

      call l3d_prol_seteps(eps)
c     a value that is not finite counts as -1d300
      wmin = 1.0d300
      do i = 0,9999
         t = dble(i)/10000.0d0
         call l3d_prol_win(t,w)
         if (.not.finite(w)) w = -1.0d300
         wmin = min(wmin,w)
      enddo
      if (wmin.le.0.0d0) then
         print *, 'test_moments: the window is not positive and finite',
     1      ' on [0,1), min = ',wmin
         stop 2
      endif
      call l3d_prol_moments(nu,ier)
      if (ier.ne.0) call stop_ier('l3d_prol_moments',ier)
      call chk('nu_0 = 1',dabs(nu(0)-1.0d0),tol,nchk,npass)

      call l3d_regoff_tabpars(nfun,nord,nint)
      call l3d_regoff_tabdom(amin,amax)
      allocate(ctab(nfun,nord,nint))

      do io = 1,6
         iregord = orders(io)
         call l3d_reg_coefs(iregord,acoef,bcoef,na,nb,ier)
         if (ier.ne.0) call stop_ier('l3d_reg_coefs',ier)
         call mom_slp(iregord,nu,acoef,na,err)
         write(name,'(a,i0)') 'S on the surface, m = ',iregord
         call chk(trim(name),err,tol,nchk,npass)
         call mom_dlp(iregord,err)
         write(name,'(a,i0)') 'D on the surface, m = ',iregord
         call chk(trim(name),err,tol,nchk,npass)

c        the height coefficients at a = 0 and a = 1e-12; a vanishing
c        limit or a coefficient that is not finite fails the check
         call l3d_regoff_scoefs(iregord,0.0d0,acoef0,na0,ier)
         if (ier.ne.0) call stop_ier('l3d_regoff_scoefs',ier)
         call l3d_regoff_hcoefs(iregord,0.0d0,acoef0,hcoef0,na0,ier)
         if (ier.ne.0) call stop_ier('l3d_regoff_hcoefs',ier)
         call l3d_regoff_scoefs(iregord,1.0d-12,acoef1,na1,ier)
         if (ier.ne.0) call stop_ier('l3d_regoff_scoefs',ier)
         call l3d_regoff_hcoefs(iregord,1.0d-12,acoef1,hcoef1,na1,ier)
         if (ier.ne.0) call stop_ier('l3d_regoff_hcoefs',ier)
         hscale = 0
         hdiff = 0
         nbad = 0
         do k = 1,(iregord-1)/2
            hscale = max(hscale,dabs(hcoef0(k)))
            hdiff = max(hdiff,dabs(hcoef1(k)-hcoef0(k)))
            if (.not.finite(hcoef0(k)) .or. .not.finite(hcoef1(k)))
     1         nbad = nbad + 1
         enddo
         err = hdiff/max(hscale,1.0d0)
         if (hscale.le.1.0d-8) err = 1
         if (nbad.gt.0) err = huge(1.0d0)
         write(name,'(a,i0)') 'height coefficients at a = 0, m = ',
     1      iregord
         call chk(trim(name),err,tol,nchk,npass)

c        off the surface: the largest error over the heights atest
         do k = 1,4
            errs(k) = 0
            aw(k) = 0
         enddo
         call l3d_regoff_chebtab(iregord,nfun,nord,nint,ctab,ier)
         if (ier.ne.0) call stop_ier('l3d_regoff_chebtab',ier)
         do ia = 1,5
            a = atest(ia)
            call l3d_regoff_scoefs(iregord,a,acoef,na,ier)
            if (ier.ne.0) call stop_ier('l3d_regoff_scoefs',ier)
            call l3d_regoff_hcoefs(iregord,a,acoef,hcoef,na,ier)
            if (ier.ne.0) call stop_ier('l3d_regoff_hcoefs',ier)
            call mom_off(iregord,a,acoef,err)
            call keep_worst(err,a,errs(1),aw(1))
            call mom_hgt(iregord,a,acoef,hcoef,err)
            call keep_worst(err,a,errs(2),aw(2))

            call l3d_regoff_tabcoefs(iregord,a,nfun,nord,nint,ctab,
     1         acoef,hcoef,0_8,amin,amax,ier)
            if (ier.ne.0) call stop_ier('l3d_regoff_tabcoefs',ier)
            call mom_off(iregord,a,acoef,err)
            call keep_worst(err,a,errs(3),aw(3))
            call l3d_regoff_tabcoefs(iregord,a,nfun,nord,nint,ctab,
     1         acoef,hcoef,1_8,amin,amax,ier)
            if (ier.ne.0) call stop_ier('l3d_regoff_tabcoefs',ier)
            call mom_hgt(iregord,a,acoef,hcoef,err)
            call keep_worst(err,a,errs(4),aw(4))
         enddo
         do k = 1,4
            write(name,'(2a,i0,a,f6.4)') trim(lab(k)),' m = ',iregord,
     1         ', a = ',aw(k)
            call chk(trim(name),errs(k),tol,nchk,npass)
         enddo
      enddo
      deallocate(ctab)

      write(*,'(a,i0,a,i0,a)') 'test_moments: ',npass,' of ',nchk,
     1   ' checks passed'
      if (npass.lt.nchk) stop 1
      end

c
c
c
      subroutine chk(name,err,tol,nchk,npass)
c
c  Count a check, which passes if err is finite and err <= tol, and
c  print its name, error, and tolerance.
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      character *(*) name
      character *8 flag
      logical finite

      nchk = nchk + 1
      flag = '  FAILED'
      if (finite(err) .and. err.le.tol) then
         npass = npass + 1
         flag = ' '
      endif
      write(*,'(2x,2a,a,es9.2,a,es8.1,a)') name,
     1   repeat(' ',max(1,48-len(name))),'err ',err,'  tol ',tol,flag

      return
      end

c
c
c
      subroutine stop_ier(name,ier)
c
c  Print the error code of a failed call and stop.
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      character *(*) name

      write(*,'(3a,i0)') 'test_moments: ',name,' returned ier = ',ier
      stop 2
      end

c
c
c
      subroutine keep_worst(err,a,errmax,aworst)
c
c  Keep the largest error errmax and the height aworst at which it
c  occurs.
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)

      if (err.gt.errmax) then
         errmax = err
         aworst = a
      endif

      return
      end

c
c
c
      subroutine mom_slp(iregord,nu,acoef,na,errmax)
c
c  Largest relative error of the moment conditions of the single layer
c  kernel on the surface, K_S(t) = W(t) (1-t**2) sum_l acoef(l+1) t**(2l):
c
c    sum_l acoef(l+1) (nu_{2j+2l+1} - nu_{2j+2l+3}) = nu_{2j+1}/(2j+1),
c
c  j = 0, ..., (iregord-3)/2, relative to the right-hand side.  An
c  error that is not finite counts as huge(1d0).
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      real *8 nu(0:24),acoef(6)
      real *8 lhs
      logical finite

      errmax = 0
      do j = 0,(iregord-1)/2-1
         lhs = 0
         do l = 0,na-1
            k = 2*j + 2*l + 1
            lhs = lhs + acoef(l+1)*(nu(k)-nu(k+2))
         enddo
         rhs = nu(2*j+1)/dble(2*j+1)
         den = max(dabs(rhs),1.0d-300)
         err = dabs(lhs-rhs)/den
         if (.not.finite(err)) err = huge(1.0d0)
         errmax = max(errmax,err)
      enddo

      return
      end

c
c
c
      subroutine mom_dlp(iregord,errmax)
c
c  Largest relative error of the moment conditions of the double layer
c  kernel K_D of l3d_reg_dlp on the surface,
c
c    int_0^1 (R(t) + t W(t) - t**3 K_D(t)) t**(2j) dt = 0,
c
c  j = 0, ..., (iregord-3)/2, relative to int_0^1 |R(t) + t W(t)|
c  t**(2j) dt, by a 2400-point Gauss-Legendre rule.  An error that is
c  not finite counts as huge(1d0).
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      parameter (nquad=2400)
      real *8 xs(nquad),whts(nquad),umat(1),vmat(1)
      logical finite

      errmax = 0
      call drq_legeexps(1,int(nquad),xs,umat,vmat,whts)
      do j = 0,(iregord-1)/2-1
         dmom = 0
         den = 0
         do iq = 1,nquad
            t = 0.5d0*(xs(iq)+1.0d0)
            wt = 0.5d0*whts(iq)
            u = t*t
            call l3d_prol_win(t,w)
            call l3d_prol_resid(t,res,resp)
            call l3d_reg_dlp(iregord,u,fd)
            ed = res + t*w - t*t*t*fd
            dmom = dmom + wt*ed*t**(2*j)
            den = den + wt*dabs(res + t*w)*t**(2*j)
         enddo
         den = max(den,1.0d-300)
         err = dabs(dmom)/den
         if (.not.finite(err)) err = huge(1.0d0)
         errmax = max(errmax,err)
      enddo

      return
      end

c
c
c
      subroutine mom_off(iregord,a,acoef,errmax)
c
c  Largest relative error of the moment conditions of the single layer
c  kernel K_S of the coefficients acoef off the surface, at height
c  a*delta,
c
c    int_a^1 (t K_S(t) - R(t)) P_j(xi) dt = 0,
c
c  j = 0, ..., (iregord-3)/2, relative to the larger of 1e-7 and
c  |int_a^1 R(t) P_j(xi) dt|, by a 2400-point Gauss-Legendre rule.  An
c  error that is not finite counts as huge(1d0).
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      parameter (nquad=2400)
      real *8 acoef(6),xs(nquad),whts(nquad)
      real *8 umat(1),vmat(1),lhs(6),rhs(6),pleg(6)
      logical finite

      errmax = 0
      slen = 1.0d0 - a*a
      if (slen.le.0.0d0) return
      alen = 1.0d0 - a
      nj = (iregord-1)/2
      do j = 1,6
         lhs(j) = 0
         rhs(j) = 0
      enddo
      call drq_legeexps(1,int(nquad),xs,umat,vmat,whts)
      do iq = 1,nquad
         t = a + 0.5d0*alen*(xs(iq)+1.0d0)
         wt = 0.5d0*alen*whts(iq)
         z = t*t
         xi = (z-a*a)/slen
         call l3d_prol_win(t,w)
         call l3d_prol_resid(t,res,resp)
         call drq_shiftleg_pols(nj,xi,pleg)
         call drq_shiftleg_fder(nj,xi,acoef,ps,dps)
         g = (1.0d0-z)*ps
         do j = 1,nj
            rhs(j) = rhs(j) + wt*res*pleg(j)
            lhs(j) = lhs(j) + wt*t*w*g*pleg(j)
         enddo
      enddo
      do j = 1,nj
         den = max(dabs(rhs(j)),1.0d-7)
         err = dabs(lhs(j)-rhs(j))/den
         if (.not.finite(err)) err = huge(1.0d0)
         errmax = max(errmax,err)
      enddo

      return
      end

c
c
c
      subroutine mom_hgt(iregord,a,acoef,hcoef,errmax)
c
c  Largest relative error of the moment conditions of the double layer
c  kernel K_D of the coefficients acoef and hcoef off the surface, at
c  height a*delta,
c
c    int_a^1 (R(t) + t W(t) - t**3 K_D(t)) P_j(xi)/t**2 dt = 0,
c
c  j = 0, ..., (iregord-3)/2, relative to the larger of 1e-7 and
c  int_a^1 (|R(t) + t W(t)| + |t**3 K_D(t)|) |P_j(xi)|/t**2 dt, by a
c  2400-point Gauss-Legendre rule.  errmax = 0 for a = 0 and for
c  a >= 1.  An error that is not finite counts as huge(1d0).
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      parameter (nquad=2400)
      real *8 acoef(6),hcoef(6),xs(nquad),whts(nquad)
      real *8 umat(1),vmat(1),dmom(6),den(6),pleg(6)
      logical finite

      errmax = 0
      aa = dabs(a)
      if (aa.le.1.0d-14 .or. aa.ge.0.999999999999d0) return
      slen = 1.0d0 - aa*aa
      if (slen.le.0.0d0) return
      alen = 1.0d0 - aa
      nj = (iregord-1)/2
      do j = 1,6
         dmom(j) = 0
         den(j) = 0
      enddo
      call drq_legeexps(1,int(nquad),xs,umat,vmat,whts)
      do iq = 1,nquad
         t = aa + 0.5d0*alen*(xs(iq)+1.0d0)
         wt = 0.5d0*alen*whts(iq)
         z = t*t
         xi = (z-aa*aa)/slen
         call l3d_prol_win(t,w)
         call l3d_prol_dwin(t,wpt)
         call l3d_prol_resid(t,res,resp)
         call drq_shiftleg_pols(nj,xi,pleg)
         call drq_shiftleg_fder(nj,xi,acoef,ps,dps)
         call drq_shiftleg_exev(nj,xi,hcoef,hp)
         g = (1.0d0-z)*ps
         dg = (1.0d0-z)*dps/slen - ps
         fd = -wpt*g - 2.0d0*w*dg - w*(1.0d0-z)*hp/aa
         ed = res + t*w - t*t*t*fd
         do j = 1,nj
            dmom(j) = dmom(j) + wt*ed/(t*t)*pleg(j)
            den(j) = den(j)
     1         + wt*(dabs(res+t*w)+dabs(t*t*t*fd))
     2         /(t*t)*dabs(pleg(j))
         enddo
      enddo
      do j = 1,nj
         err = dabs(dmom(j))/max(den(j),1.0d-7)
         if (.not.finite(err)) err = huge(1.0d0)
         errmax = max(errmax,err)
      enddo

      return
      end

c
c
c
      logical function finite(x)
c
c  Whether x is finite (not NaN or infinite): its exponent bits are not
c  all ones.  The test reads the bits, so that no floating-point option
c  (such as -ffast-math) can remove it.
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)

      finite = ibits(transfer(x,0_8),52,11).ne.2047

      return
      end
