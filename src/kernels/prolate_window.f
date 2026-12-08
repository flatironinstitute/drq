c
c  This file contains the prolate window of the kernel split, the
c  mollified kernels, and the difference kernels between two cutoffs.
c
c  The window is phi(t) = psi_0^c(t)/C_0 for 0 <= t <= 1 and zero for
c  t > 1, where psi_0^c is the prolate spheroidal wave function of
c  order zero with the bandlimit c and C_0 = int_0^1 psi_0^c(t) dt.
c  Its antiderivative is Phi(t) = int_0^min(t,1) phi, and
c  Theta(t) = Phi(t) - t phi(t).  With t = r/delta, the mollified
c  single layer kernel is Phi(t)/r and the mollified double layer
c  kernel is n_y.(x-y) Theta(t)/r**3; the residual single layer kernel
c  is R_S(t)/delta with R_S(t) = (1-Phi(t))/t.
c
c  The difference kernels are the differences of the mollified kernels
c  with the cutoffs delta = delta_0/rho and delta_0, which vanish for
c  r >= delta_0.  They are evaluated in u = t**2 with t = r/delta_0;
c  the ratio rho > 1 is 2 unless l3d_diffker_setrho sets it.
c
c  The window is built for an accuracy eps by l3d_prol_init and kept
c  in the common blocks /l3d_prol_r/ and /l3d_prol_i/: chcoef holds
c  the nterms Legendre coefficients of psi_0^c on [-1,1], intcoef
c  those of its integral from -1, fmid = int_{-1}^0 psi_0^c,
c  cden = C_0, chi0 = psi_0^c(0), chi2 = psi_0^c''(0), beta = c,
c  epsold the accuracy, and ipinit = 1 once a window is built.  The
c  routines that need the window build it for eps = 1e-5 if none is
c  built.  The ratio rho is kept in the common block /l3d_diffker_rho/.
c
c  Routines in this file:
c    - l3d_prol_seteps: build the window for the accuracy eps
c    - l3d_moll_slp: the mollified single layer kernel Phi(r/delta)/r
c    - l3d_moll_dlp: the radial factor Theta(r/delta)/r**3 of the
c        mollified double layer kernel
c    - l3d_diffker_setrho: set the ratio rho of the two cutoffs
c    - l3d_diffker_getrho: get the ratio rho of the two cutoffs
c    - l3d_diffker_slp0: the single layer difference kernel at u = 0
c    - l3d_diffker_slp: the single layer difference kernel
c    - l3d_diffker_dlp: the radial factor of the double layer
c        difference kernel
c    - l3d_prol_resid: 1 - Phi(t) and its derivative -phi(t)
c    - l3d_prol_ensure: build the window for eps = 1e-5 if none is built
c    - l3d_prol_win0: phi(0)
c    - l3d_prol_psi2: psi_0^c''(0) and C_0
c    - l3d_prol_psi: psi_0^c(t) and its derivative, for DMK
c    - l3d_prol_psiints: integrals of psi_0^c times powers of t, for DMK
c    - l3d_prol_info: accuracy, bandlimit, and number of Legendre
c        coefficients of the window
c    - l3d_prol_init: build the window for the accuracy eps
c    - l3d_prol_epsgrid: round eps down to the grid of accuracies
c    - l3d_prol_build: Legendre coefficients of psi_0^c
c    - drq_lege_d2at0: second derivative at 0 of a Legendre expansion
c    - l3d_prol_bdata: initial values of the common blocks (block data)
c
      subroutine l3d_prol_seteps(eps)
c
c  Builds the window for the accuracy eps (l3d_prol_init) and ignores
c  its error code.
c
c  Input arguments:
c    - eps: real *8
c        the requested accuracy
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      real *8 eps
      integer *8 ier

      call l3d_prol_init(eps,ier)

      return
      end
c
c
c
      subroutine l3d_moll_slp(r,delta,val)
c
c  The mollified single layer kernel with the cutoff delta, without
c  the factor 1/(4 pi),
c
c    val = Phi(r/delta)/r,
c
c  which is 1/r for r >= delta and phi(0)/delta at r = 0.
c
c  Input arguments:
c    - r: real *8
c        the distance |x-y|
c    - delta: real *8
c        the cutoff
c
c  Output arguments:
c    - val: real *8
c        the kernel
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      real *8 r,delta,val,t,res,resp

      if (r.le.0.0d0) then
         call l3d_prol_win0(val)
         val = val/delta
         return
      endif
      t = r/delta
      if (t.ge.1.0d0) then
         val = 1.0d0/r
      else
         call l3d_prol_resid(t,res,resp)
         val = (1.0d0-res)/r
      endif

      return
      end
c
c
c
      subroutine l3d_moll_dlp(r,delta,val)
c
c  The radial factor of the mollified double layer kernel with the
c  cutoff delta, without the factor 1/(4 pi),
c
c    val = Theta(r/delta)/r**3,
c
c  so that the kernel is n_y.(x-y) val.  It is 1/r**3 for r >= delta,
c  and for r <= 1e-4 delta it is the limit -phi''(0)/(3 delta**3) at
c  r = 0.
c
c  Input arguments:
c    - r: real *8
c        the distance |x-y|
c    - delta: real *8
c        the cutoff
c
c  Output arguments:
c    - val: real *8
c        the radial factor
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      real *8 r,delta,val,t,res,resp,phi,chi2,cden

      if (r.le.0.0d0) then
         call l3d_prol_psi2(chi2,cden)
         val = -chi2/(3.0d0*cden*delta*delta*delta)
         return
      endif
      t = r/delta
c     the limit at t = 0 avoids the cancellation in the sum below
      if (t.le.1.0d-4) then
         call l3d_prol_psi2(chi2,cden)
         val = -chi2/(3.0d0*cden*delta*delta*delta)
         return
      endif
      if (t.ge.1.0d0) then
         val = 1.0d0/(r*r*r)
      else
         call l3d_prol_resid(t,res,resp)
         phi = 1.0d0 - res
         val = phi/(r*r*r) + resp/(delta*r*r)
      endif

      return
      end
c
c
c
      subroutine l3d_diffker_setrho(rho)
c
c  Sets the ratio rho = delta_0/delta > 1 of the two cutoffs of the
c  difference kernels.
c
c  Input arguments:
c    - rho: real *8
c        the ratio delta_0/delta
c
      implicit none
      real *8 rho,rhodk
      common /l3d_diffker_rho/ rhodk
      save /l3d_diffker_rho/
      rhodk = rho
      return
      end
c
c
c
      subroutine l3d_diffker_getrho(rho)
c
c  Returns the ratio rho = delta_0/delta of the two cutoffs of the
c  difference kernels.
c
c  Output arguments:
c    - rho: real *8
c        the ratio delta_0/delta
c
      implicit none
      real *8 rho,rhodk
      common /l3d_diffker_rho/ rhodk
      save /l3d_diffker_rho/
      rho = rhodk
      return
      end
c
c
c
      subroutine l3d_diffker_slp0(val)
c
c  The value val = (rho-1) phi(0) of the single layer difference
c  kernel of l3d_diffker_slp at u = 0.
c
c  Output arguments:
c    - val: real *8
c        the kernel at u = 0 in units of 1/delta_0
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      real *8 val,rho
      integer *8 ier

      call l3d_prol_ensure(ier)
      call l3d_prol_win0(val)
      call l3d_diffker_getrho(rho)
      val = (rho-1.0d0)*val

      return
      end
c
c
c
      subroutine l3d_diffker_slp(u,val)
c
c  The single layer difference kernel between the cutoffs delta_0 and
c  delta = delta_0/rho in units of 1/delta_0: with t = r/delta_0,
c
c    val = (Phi(rho t) - Phi(t))/t,
c
c  so that the kernel Phi(r/delta)/r - Phi(r/delta_0)/r is
c  val/delta_0.  It vanishes for t >= 1, and for u <= 1e-14 it is
c  (rho-1) phi(0).
c
c  Input arguments:
c    - u: real *8
c        (r/delta_0)**2
c
c  Output arguments:
c    - val: real *8
c        the kernel in units of 1/delta_0
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      real *8 u,val,t,r1,rp1,r2,rp2,b,rho
      integer *8 ier

      call l3d_prol_ensure(ier)
      if (u.le.1.0d-14) then
         call l3d_diffker_slp0(val)
         return
      endif

      t = dsqrt(u)
      if (t.ge.1.0d0) then
         val = 0.0d0
         return
      endif

      call l3d_diffker_getrho(rho)
      call l3d_prol_resid(t,r1,rp1)
      call l3d_prol_resid(rho*t,r2,rp2)
      b = r1 - r2
      val = b/t

      return
      end
c
c
c
      subroutine l3d_diffker_dlp(u,val)
c
c  The radial factor of the double layer difference kernel between the
c  cutoffs delta_0 and delta = delta_0/rho: with t = r/delta_0,
c
c    val = (Theta(rho t) - Theta(t))/t**3,
c
c  so that the kernel is n_y.(x-y) val/delta_0**3.  val is -2 times
c  the derivative in u of the single layer kernel of l3d_diffker_slp.
c  It vanishes for t >= 1, and for u <= 1e-10 it is
c  -(rho**3-1) phi''(0)/3.
c
c  Input arguments:
c    - u: real *8
c        (r/delta_0)**2
c
c  Output arguments:
c    - val: real *8
c        the radial factor in units of 1/delta_0**3
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      real *8 u,val,t,r1,rp1,r2,rp2,b,bp
      real *8 chi2,cden,rho
      integer *8 ier

      call l3d_prol_ensure(ier)
      call l3d_diffker_getrho(rho)
c     limit at t = 0, with phi''(0) = chi2/cden
      if (u.le.1.0d-10) then
         call l3d_prol_psi2(chi2,cden)
         val = -(rho**3-1.0d0)*chi2/(3.0d0*cden)
         return
      endif

      t = dsqrt(u)
      if (t.ge.1.0d0) then
         val = 0.0d0
         return
      endif

      call l3d_prol_resid(t,r1,rp1)
      call l3d_prol_resid(rho*t,r2,rp2)
      b = r1 - r2
      bp = rp1 - rho*rp2
      val = (b - t*bp)/(t*t*t)

      return
      end
c
c
c
      subroutine l3d_prol_resid(t,res,resp)
c
c  The numerator res = 1 - Phi(t) = t R_S(t) of the residual single
c  layer kernel and its derivative resp = -phi(t).  For t >= 1 both
c  are zero; for t <= 0 they are 1 and -phi(0).
c
c  Input arguments:
c    - t: real *8
c        r/delta
c
c  Output arguments:
c    - res: real *8
c        1 - Phi(t)
c    - resp: real *8
c        -phi(t)
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 lwm,ncm,nterms,ipinit
      parameter (lwm=200000,ncm=2000)
      real *8 t,res,resp,epsold,beta,cden,chi0,chi2
      real *8 fmid,wprol(lwm),chcoef(ncm),intcoef(ncm+2)
      real *8 fint,chi
      integer iord0,iord1
      integer *8 ier
      common /l3d_prol_r/ epsold,beta,cden,chi0,chi2,
     1   fmid,wprol,chcoef,intcoef
      common /l3d_prol_i/ nterms,ipinit
      save /l3d_prol_r/,/l3d_prol_i/

      if (ipinit.ne.1) call l3d_prol_ensure(ier)
      if (t.ge.1.0d0) then
         res = 0.0d0
         resp = 0.0d0
         return
      endif
      if (t.le.0.0d0) then
         res = 1.0d0
         resp = -chi0/cden
         return
      endif

      iord0 = int(nterms)
      iord1 = int(nterms-1)
      call drq_legeexev(t,fint,intcoef,int(iord0))
      call drq_legeexev(t,chi,chcoef,int(iord1))
      res = 1.0d0 - (fint-fmid)/cden
      resp = -chi/cden

      return
      end
c
c
c
      subroutine l3d_prol_ensure(ier)
c
c  Builds the window for eps = 1e-5 (l3d_prol_init) if none is built.
c  ier is the error code of l3d_prol_init, and 0 if nothing is done.
c
c  Output arguments:
c    - ier: integer *8
c        error code: 0 on success, otherwise that of l3d_prol_init
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 lwm,ncm,nterms,ipinit,ier
      parameter (lwm=200000,ncm=2000)
      real *8 epsold,beta,cden,chi0,chi2,fmid
      real *8 wprol(lwm),chcoef(ncm),intcoef(ncm+2)
      common /l3d_prol_r/ epsold,beta,cden,chi0,chi2,
     1   fmid,wprol,chcoef,intcoef
      common /l3d_prol_i/ nterms,ipinit
      save /l3d_prol_r/,/l3d_prol_i/

      ier = 0
      if (ipinit.ne.1) call l3d_prol_init(1.0d-5,ier)

      return
      end
c
c
c
      subroutine l3d_prol_win0(val)
c
c  Returns val = phi(0) = psi_0^c(0)/C_0.
c
c  Output arguments:
c    - val: real *8
c        phi(0)
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 lwm,ncm,nterms,ipinit
      parameter (lwm=200000,ncm=2000)
      real *8 val,epsold,beta,cden,chi0,chi2,fmid
      real *8 wprol(lwm),chcoef(ncm),intcoef(ncm+2)
      integer *8 ier
      common /l3d_prol_r/ epsold,beta,cden,chi0,chi2,
     1   fmid,wprol,chcoef,intcoef
      common /l3d_prol_i/ nterms,ipinit
      save /l3d_prol_r/,/l3d_prol_i/

      if (ipinit.ne.1) call l3d_prol_ensure(ier)
      val = chi0/cden

      return
      end
c
c
c
      subroutine l3d_prol_psi2(val,cval)
c
c  Returns val = psi_0^c''(0) and cval = C_0, so that
c  phi''(0) = val/cval.
c
c  Output arguments:
c    - val: real *8
c        psi_0^c''(0)
c    - cval: real *8
c        C_0
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 lwm,ncm,nterms,ipinit
      parameter (lwm=200000,ncm=2000)
      real *8 val,cval,epsold,beta,cden,chi0,chi2,fmid
      real *8 wprol(lwm),chcoef(ncm),intcoef(ncm+2)
      integer *8 ier
      common /l3d_prol_r/ epsold,beta,cden,chi0,chi2,
     1   fmid,wprol,chcoef,intcoef
      common /l3d_prol_i/ nterms,ipinit
      save /l3d_prol_r/,/l3d_prol_i/

      if (ipinit.ne.1) call l3d_prol_ensure(ier)
      val = chi2
      cval = cden

      return
      end
c
c
c
      subroutine l3d_prol_psi(t,val,der)
c
c  The prolate function psi_0^c and its derivative at t, both zero for
c  |t| > 1.  They are not divided by C_0.  DMK uses them.
c
c  Input arguments:
c    - t: real *8
c        the point
c
c  Output arguments:
c    - val: real *8
c        psi_0^c(t)
c    - der: real *8
c        the derivative of psi_0^c at t
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 lwm,ncm,nterms,ipinit
      parameter (lwm=200000,ncm=2000)
      real *8 t,val,der,epsold,beta,cden,chi0,chi2,fmid
      real *8 wprol(lwm),chcoef(ncm),intcoef(ncm+2)
      integer iord
      integer *8 ier
      common /l3d_prol_r/ epsold,beta,cden,chi0,chi2,
     1   fmid,wprol,chcoef,intcoef
      common /l3d_prol_i/ nterms,ipinit
      save /l3d_prol_r/,/l3d_prol_i/

      if (ipinit.ne.1) call l3d_prol_ensure(ier)
      if (dabs(t).gt.1.0d0) then
         val = 0.0d0
         der = 0.0d0
         return
      endif
      iord = int(nterms-1)
      call drq_legefder(t,val,der,chcoef,int(iord))

      return
      end
c
c
c
      subroutine l3d_prol_psiints(c0,c1,c2,c4)
c
c  Integrals of psi_0^c on [0,1] for DMK, by the 200-point
c  Gauss-Legendre rule.  c2 is the second moment of the window phi.
c
c  Output arguments:
c    - c0: real *8
c        int_0^1 psi_0^c(t) dt
c    - c1: real *8
c        int_0^1 t psi_0^c(t) dt
c    - c2: real *8
c        int_0^1 t**2 psi_0^c(t) dt / c0
c    - c4: real *8
c        int_0^1 t**4 psi_0^c(t) dt
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 lwm,ncm,nterms,ipinit
      parameter (lwm=200000,ncm=2000)
      real *8 c0,c1,c2,c4,epsold,beta,cden,chi0,chi2,fmid
      real *8 wprol(lwm),chcoef(ncm),intcoef(ncm+2)
      real *8 xs(400),whts(400),x,val,der,u,v
      integer itype,nquad
      integer *8 ier
      common /l3d_prol_r/ epsold,beta,cden,chi0,chi2,
     1   fmid,wprol,chcoef,intcoef
      common /l3d_prol_i/ nterms,ipinit
      save /l3d_prol_r/,/l3d_prol_i/

      if (ipinit.ne.1) call l3d_prol_ensure(ier)
      nquad = 200
      itype = 1
      call drq_legeexps(int(itype),int(nquad),xs,u,v,whts)

      c0 = 0.0d0
      c1 = 0.0d0
      c2 = 0.0d0
      c4 = 0.0d0
      do i = 1,nquad
         x = 0.5d0*(xs(i)+1.0d0)
         wt = 0.5d0*whts(i)
         call l3d_prol_psi(x,val,der)
         c0 = c0 + wt*val
         c1 = c1 + wt*x*val
         c2 = c2 + wt*x*x*val
         c4 = c4 + wt*x*x*x*x*val
      enddo
      if (dabs(c0).gt.1.0d-300) c2 = c2/c0

      return
      end
c
c
c
      subroutine l3d_prol_info(eps,c,nterms_out,ier)
c
c  The accuracy, the bandlimit, and the number of Legendre
c  coefficients of the current window.
c
c  Output arguments:
c    - eps: real *8
c        the accuracy of the window, a value of l3d_prol_epsgrid
c    - c: real *8
c        the bandlimit c
c    - nterms_out: integer *8
c        the number of Legendre coefficients of psi_0^c
c    - ier: integer *8
c        error code: 0 on success, otherwise that of l3d_prol_init
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 lwm,ncm,nterms,ipinit,nterms_out,ier
      parameter (lwm=200000,ncm=2000)
      real *8 eps,c,epsold,beta,cden,chi0,chi2,fmid
      real *8 wprol(lwm),chcoef(ncm),intcoef(ncm+2)
      common /l3d_prol_r/ epsold,beta,cden,chi0,chi2,
     1   fmid,wprol,chcoef,intcoef
      common /l3d_prol_i/ nterms,ipinit
      save /l3d_prol_r/,/l3d_prol_i/

      call l3d_prol_ensure(ier)
      if (ier.ne.0) return
      eps = epsold
      c = beta
      nterms_out = nterms

      return
      end
c
c
c
      subroutine l3d_prol_init(eps,ier)
c
c  Builds the window for the accuracy eps.  eps is rounded down to the
c  grid of l3d_prol_epsgrid, and the bandlimit c is that of prolc180,
c  for which psi_0^c(1) is about eps psi_0^c(0), unless the option
c  cband > 0 is set (drq_get_cband).  The Legendre coefficients of
c  psi_0^c are scaled by -1 if needed so that C_0 > 0.  Nothing is
c  done if the window for the same rounded eps and c is built.
c
c  Input arguments:
c    - eps: real *8
c        the requested accuracy
c
c  Output arguments:
c    - ier: integer *8
c        error code: 0 on success, 4 if eps <= 0, 16 if C_0 = 0;
c        other values come from l3d_prol_build
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 lwm,ncm,nterms,ipinit,ier
      parameter (lwm=200000,ncm=2000)
      real *8 eps,epsold,beta,cden,chi0,chi2,fmid
      real *8 wprol(lwm),chcoef(ncm),intcoef(ncm+2)
      real *8 fone,beta_req,ctmp
      integer iord0,iord1
      real *8 epskey
      common /l3d_prol_r/ epsold,beta,cden,chi0,chi2,
     1   fmid,wprol,chcoef,intcoef
      common /l3d_prol_i/ nterms,ipinit
      save /l3d_prol_r/,/l3d_prol_i/

      ier = 0
      if (eps.le.0.0d0) then
         ier = 4
         return
      endif
      call l3d_prol_epsgrid(eps,epskey)
      call prolc180(epskey,beta_req)
      call drq_get_cband(ctmp)
      if (ctmp.gt.0.0d0) beta_req = ctmp
      if (ipinit.eq.1) then
         if (dabs(epskey-epsold).le.1.0d-14*max(1.0d0,epskey)
     1      .and. dabs(beta_req-beta).le.1.0d-14*
     2      max(1.0d0,beta_req)) return
      endif

      beta = beta_req
      call l3d_prol_build(beta,wprol,lwm,ncm,chcoef,nterms,
     1   ier)
      if (ier.ne.0) return
      iord1 = int(nterms-1)
      iord0 = int(nterms)
      call drq_legeinte(chcoef,int(iord1),intcoef)
      call drq_legeexev(0.0d0,fmid,intcoef,int(iord0))
      call drq_legeexev(1.0d0,fone,intcoef,int(iord0))
      cden = fone - fmid
      if (dabs(cden).le.1.0d-300) then
         ier = 16
         return
      endif
      if (cden.lt.0.0d0) then
         do i = 1,nterms
            chcoef(i) = -chcoef(i)
         enddo
         call drq_legeinte(chcoef,int(iord1),intcoef)
         call drq_legeexev(0.0d0,fmid,intcoef,int(iord0))
         call drq_legeexev(1.0d0,fone,intcoef,int(iord0))
         cden = fone - fmid
      endif
      call drq_legeexev(0.0d0,chi0,chcoef,int(iord1))
      call drq_lege_d2at0(chcoef,nterms,chi2)

      epsold = epskey
      ipinit = 1

      return
      end
c
c
c
      subroutine l3d_prol_epsgrid(eps,epsgrid)
c
c  Rounds eps down to epsgrid, the nearest of the accuracies 1e-1,
c  5e-2, 1e-2, 5e-3, ..., 5e-12, 1e-12: eps >= 1e-1 gives 1e-1, and
c  eps < 1e-12 is returned unchanged.
c
c  Input arguments:
c    - eps: real *8
c        the requested accuracy
c
c  Output arguments:
c    - epsgrid: real *8
c        the rounded accuracy
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      real *8 eps,epsgrid,vals(23)
      integer nvals
      data vals /
     1   1.0d-1,5.0d-2,1.0d-2,5.0d-3,1.0d-3,5.0d-4,
     2   1.0d-4,5.0d-5,1.0d-5,5.0d-6,1.0d-6,5.0d-7,
     3   1.0d-7,5.0d-8,1.0d-8,5.0d-9,1.0d-9,5.0d-10,
     4   1.0d-10,5.0d-11,1.0d-11,5.0d-12,1.0d-12 /

      nvals = 23
      if (eps.ge.vals(1)) then
         epsgrid = vals(1)
         return
      endif
      do i = 2,nvals
         if (eps.ge.vals(i)) then
            epsgrid = vals(i)
            return
         endif
      enddo
      epsgrid = eps

      return
      end
c
c
c
      subroutine l3d_prol_build(beta,w,lenw,ncm,chcoef,
     1   nterms,ier)
c
c  The Legendre coefficients on [-1,1] of the prolate spheroidal wave
c  function psi_0^c with the bandlimit c = beta (prolcrea, prolunpk).
c
c  Input arguments:
c    - beta: real *8
c        the bandlimit c
c    - lenw: integer *8
c        the length of w
c    - ncm: integer *8
c        the length of chcoef
c
c  Output arguments:
c    - w: real *8 (lenw)
c        the work array of prolcrea
c    - chcoef: real *8 (ncm)
c        the Legendre coefficients of psi_0^c
c    - nterms: integer *8
c        the number of coefficients
c    - ier: integer *8
c        error code: 0 on success, the error code of prolcrea, or 23
c        if there are more than ncm coefficients
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 lenw,ncm,nterms,ier
      integer *8 nvmax
      parameter (nvmax=512)
      real *8 beta,w(lenw),chcoef(ncm)
      real *8, allocatable :: tmp(:)
      real *8 khi(nvmax),rlams2(nvmax)
      complex *16 rlams(nvmax)
      integer nvects,nhigh,keep,lused,ncoef,kmode
      integer ier4,lenw4

      ier = 0
      lenw4 = int(lenw)
      call prolcrea(ier4,beta,w,lenw4,nvects,nhigh,khi,rlams,
     1   rlams2,keep,lused)
      ier = ier4
      if (ier.ne.0) return

c     prolunpk returns at most lenw coefficients
      allocate(tmp(lenw))
      kmode = 0
      call prolunpk(kmode,w,tmp,ncoef)
      if (ncoef.gt.ncm) then
         ier = 23
         return
      endif
      nterms = ncoef
      do i = 1,nterms
         chcoef(i) = tmp(i)
      enddo

      return
      end
c
c
c
      subroutine drq_lege_d2at0(coefs,ncoefs,val)
c
c  The second derivative at 0 of a Legendre expansion,
c
c    val = sum_{n=0}^{ncoefs-1} coefs(n+1) P_n''(0),
c
c  by the recurrences for P_n(0), P_n'(0), and P_n''(0).
c
c  Input arguments:
c    - coefs: real *8 (ncoefs)
c        the Legendre coefficients
c    - ncoefs: integer *8
c        the number of coefficients
c
c  Output arguments:
c    - val: real *8
c        the second derivative at 0
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 ncoefs
      real *8 coefs(ncoefs),val,p0,p1,p,dp0,dp1,dp
      real *8 ddp0,ddp1,ddp

      val = 0.0d0
      if (ncoefs.le.0) return

      p0 = 1.0d0
      dp0 = 0.0d0
      ddp0 = 0.0d0
      val = val + coefs(1)*ddp0
      if (ncoefs.eq.1) return

      p1 = 0.0d0
      dp1 = 1.0d0
      ddp1 = 0.0d0
      val = val + coefs(2)*ddp1

      do n = 2,ncoefs-1
         p = -dble(n-1)*p0/dble(n)
         dp = (dble(2*n-1)*p1 - dble(n-1)*dp0)/dble(n)
         ddp = (2.0d0*dble(2*n-1)*dp1
     1      - dble(n-1)*ddp0)/dble(n)
         val = val + coefs(n+1)*ddp
         p0 = p1
         p1 = p
         dp0 = dp1
         dp1 = dp
         ddp0 = ddp1
         ddp1 = ddp
      enddo

      return
      end
c
c
c
      block data l3d_prol_bdata
c
c  Initial values: no window is built, and the ratio of the two
c  cutoffs of the difference kernels is 2.
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 lwm,ncm,nterms,ipinit
      parameter (lwm=200000,ncm=2000)
      real *8 epsold,beta,cden,chi0,chi2,fmid
      real *8 wprol(lwm),chcoef(ncm),intcoef(ncm+2)
      common /l3d_prol_r/ epsold,beta,cden,chi0,chi2,
     1   fmid,wprol,chcoef,intcoef
      common /l3d_prol_i/ nterms,ipinit
      real *8 rhodk
      common /l3d_diffker_rho/ rhodk
      data ipinit /0/, nterms /0/, epsold /-1.0d0/
      data rhodk /2.0d0/
      end
