c
c  This file contains the box kernel of the local parts: the direct sum
c  of a tabulated radial kernel (the local regularized kernel on the
c  surface, or a difference kernel at any target) over sources and
c  targets sorted into the same uniform grid of boxes.
c
c  Routines in this file:
c    - l3d_loc_box: adds a tabulated single and double layer kernel at
c        the targets, summed over the sources within the cutoff
c
      subroutine l3d_loc_box(delta,srcvals,srcwts,
     1     srcsig_s,srcsig_d,nsrc,ntarg,targs,itargid,rmax2,
     2     ibox,iatadr,istart,icnt,iboxt,iatadrt,istartt,icntt,
     3     nside,tab,nord,nint,smax,iker,slp,dlp)
c
c  This subroutine adds at the targets x_i the kernels F_S and F_D,
c  tabulated in u = |x-y|**2/delta**2, summed over the sources y_j
c  with |x_i-y_j|**2 < rmax2 (at every call rmax2 = (smax*delta)**2):
c
c    slp(itargid(i)) += sum_j F_S(u_ij) srcsig_s(j) srcwts(j)/delta,
c    dlp(itargid(i)) += sum_j F_D(u_ij) n_j.(x_i-y_j) srcsig_d(j)
c                         srcwts(j)/delta**3,
c
c  where u_ij = |x_i-y_j|**2/delta**2 and n_j is the unit normal at y_j.
c  The double layer sign is that of n_y.grad_y(1/|x-y|) =
c  n_y.(x-y)/|x-y|**3.  The sources and the targets are sorted into the
c  same nside**3 boxes (binsort3d) of side at least smax*delta, and the
c  sources of a box are summed at the targets of the box and of its
c  neighbors.  On each of nint equal intervals of 0 <= u <= smax**2, the
c  table holds a polynomial in power form in the variable -1 <= x <= 1
c  of the interval: F_S(u) = sum_k tab(k,i,1) x**(k-1) on interval i,
c  and F_D(u) the same with tab(k,i,2).  The orders listed below are
c  summed by the SIMD kernels of l3d_loc_box_cpp (direct_simd.cpp); the
c  other orders, and all orders when the option irefk is set
c  (drq_set_refker), by the loop here.
c
c  Input arguments:
c    - delta: real *8
c        cutoff of the kernels
c    - srcvals: real *8 (12,nsrc)
c        sources: srcvals(1:3,j) the node and srcvals(10:12,j) the unit
c        normal
c    - srcwts: real *8 (nsrc)
c        quadrature weights of the sources
c    - srcsig_s: real *8 (nsrc)
c        single layer density at the sources
c    - srcsig_d: real *8 (nsrc)
c        double layer density at the sources
c    - nsrc: integer *8
c        number of sources
c    - ntarg: integer *8
c        number of targets
c    - targs: real *8 (3,ntarg)
c        the targets
c    - itargid: integer *8 (ntarg)
c        position of each target in slp and dlp
c    - rmax2: real *8
c        square of the largest distance of a source-target pair
c    - ibox: integer *8 (nsrc)
c        box of each source (not used)
c    - iatadr: integer *8 (nsrc)
c        sources sorted by box
c    - istart: integer *8 (*)
c        first position of each box in iatadr
c    - icnt: integer *8 (*)
c        number of sources in each box
c    - iboxt: integer *8 (ntarg)
c        box of each target (not used)
c    - iatadrt: integer *8 (ntarg)
c        targets sorted by box
c    - istartt: integer *8 (*)
c        first position of each box in iatadrt
c    - icntt: integer *8 (*)
c        number of targets in each box
c    - nside: integer *8
c        number of boxes along each side
c    - tab: real *8 (nord,nint,2)
c        tables of F_S (tab(:,:,1)) and F_D (tab(:,:,2))
c    - nord: integer *8
c        order of the tables (coefficients per interval)
c    - nint: integer *8
c        number of intervals of the tables
c    - smax: real *8
c        support radius of the kernels in units of delta
c    - iker: integer *8
c        1 single layer, 2 double layer, 3 both
c
c  Input/output arguments:
c    - slp: real *8 (*)
c        single layer potential, incremented if iker is 1 or 3
c    - dlp: real *8 (*)
c        double layer potential, incremented if iker is 2 or 3
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 nsrc,ntarg,nside,nord,nint,iker
      integer *8 itargid(ntarg),ibox(nsrc),iatadr(nsrc)
      integer *8 iboxt(ntarg),iatadrt(ntarg)
      integer *8 istart(*),icnt(*),istartt(*),icntt(*)
      real *8 delta,srcvals(12,nsrc),srcwts(nsrc)
      real *8 srcsig_s(nsrc),srcsig_d(nsrc)
      real *8 targs(3,ntarg),rmax2,smax,slp(*),dlp(*)
      real *8 tab(nord,nint,2)
      integer *8 nbors(27),nnbors,nboxes,isbox,js,jnbor
      integer *8 itbox,it,jsrc,itarg,ituse,iint,iord
      integer *8 do_s,do_d,irefk
      real *8 dx,dy,dz,r2,u,umax,binscale,xscal
      real *8 val_s,val_d,fac_s,fac_d,dot
      real *8 wsrc,sigs,sigd,sw,dw
      real *8 sx,sy,sz,snx,sny,snz,delta_inv2,uscal

      delta_inv2 = 1.0d0/(delta*delta)
      fac_s = 1.0d0/delta
      fac_d = fac_s*delta_inv2

      nboxes = nside*nside*nside
      umax = smax*smax
      binscale = nint/umax

      do_s = 0
      do_d = 0
      if (iker.ne.2) do_s = 1
      if (iker.ne.1) do_d = 1

c     the orders listed must be cases of loc_box_nord in
c     direct_simd.cpp, which adds nothing for an order it does not list
      call drq_get_refker(irefk)
      if (irefk.eq.0 .and.
     1   (nord.eq.3 .or. nord.eq.4 .or. nord.eq.5 .or.
     2   nord.eq.7 .or. nord.eq.11 .or. nord.eq.13 .or. nord.eq.16 .or.
     3   nord.eq.21 .or. nord.eq.24 .or. nord.eq.32 .or.
     4   nord.eq.36)) then
         call l3d_loc_box_cpp(delta,srcvals,srcwts,
     1      srcsig_s,srcsig_d,nsrc,ntarg,targs,itargid,rmax2,
     2      ibox,iatadr,istart,icnt,iboxt,iatadrt,istartt,
     3      icntt,nside,tab,nord,nint,smax,iker,
     4      slp,dlp)
         return
      endif

      do isbox = 1,nboxes
         if (icnt(isbox).le.0) goto 100
         call mknbor3d(isbox,nside,nbors,nnbors)
         do js = 1,icnt(isbox)
            jsrc = iatadr(istart(isbox)+js-1)
            sx = srcvals(1,jsrc)
            sy = srcvals(2,jsrc)
            sz = srcvals(3,jsrc)
            wsrc = srcwts(jsrc)
            sigs = srcsig_s(jsrc)
            sigd = srcsig_d(jsrc)
            sw = fac_s*sigs*wsrc
            dw = fac_d*sigd*wsrc
            if (do_d.eq.1) then
               snx = srcvals(10,jsrc)
               sny = srcvals(11,jsrc)
               snz = srcvals(12,jsrc)
            else
               snx = 0.0d0
               sny = 0.0d0
               snz = 0.0d0
            endif
            do jnbor = 1,nnbors
               itbox = nbors(jnbor)
               do it = 1,icntt(itbox)
                  itarg = iatadrt(istartt(itbox)+it-1)
                  dx = targs(1,itarg) - sx
                  dy = targs(2,itarg) - sy
                  dz = targs(3,itarg) - sz
                  r2 = dx*dx + dy*dy + dz*dz
                  if (r2.gt.rmax2) goto 50
                  u = r2*delta_inv2
                  if (u.ge.umax) goto 50
                  uscal = u*binscale
                  iint = int(uscal) + 1
                  if (iint.gt.nint) iint = nint
                  xscal = 2.0d0*(uscal-dble(iint-1)) - 1.0d0

                  if (do_s.eq.1) then
                     val_s = tab(nord,iint,1)
                     do iord = nord-1,1,-1
                        val_s = val_s*xscal + tab(iord,
     1                     iint,1)
                     enddo
                  endif
                  if (do_d.eq.1) then
                     val_d = tab(nord,iint,2)
                     do iord = nord-1,1,-1
                        val_d = val_d*xscal + tab(iord,
     1                     iint,2)
                     enddo
                  endif
                  ituse = itargid(itarg)
                  if (do_s.eq.1) slp(ituse) = slp(ituse) + val_s*sw
                  if (do_d.eq.1) then
                     dot = snx*dx + sny*dy + snz*dz
                     dlp(ituse) = dlp(ituse) + dot*val_d*dw
                  endif
   50             continue
               enddo
            enddo
         enddo
  100    continue
      enddo

      return
      end
